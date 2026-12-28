// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/itdvp.cpp
//
// Copyright (C) 2021-2023 Jesse Osborne <j.osborne@uqconnect.edu.au>
// Copyright (C) 2023 Ian McCulloch <ian@qusim.net>
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// Research publications making use of this software should include
// appropriate citations and acknowledgements as described in
// the file CITATIONS in the main source directory.
//----------------------------------------------------------------------------
// ENDHEADER

#include "itdvp.h"
#include "lanczos-exponential-new.h"
#include "triangular_mpo_solver.h"
#include "tensor/regularize.h"
#include "tensor/tensor_eigen.h"
#include "linearalgebra/eigen.h"
#include "common/statistics.h"
#include <stdexcept>

std::complex<double> const I(0.0, 1.0);

struct HEff2
{
   HEff2(StateComponent const& E_, StateComponent const& F_)
      : E(E_), F(F_)
   {
   }

   MatrixOperator operator()(MatrixOperator const& x) const
   {
      MatrixOperator R = operator_prod(E, x, herm(F));
      return R;
   }

   StateComponent const& E;
   StateComponent const& F;
};

iTDVP::iTDVP(InfiniteWavefunctionLeft const& Psi_, Hamiltonian const& Ham_, iTDVPSettings Settings_)
   : TDVP(Ham_, Settings_),
     GMRESTol(Settings_.GMRESTol), EvolutionSweeps(Settings_.EvolutionSweeps), NEps(Settings_.NEps)
{
   // Initialize Psi and Ham.
   Time = InitialTime;
   // These environments are used by the first left sweep, also on restart.
   std::complex<double> const dt = Comp.Alpha.front()*Timestep;
   HamMPO = Ham(Time, dt);

   // Make sure that Psi and HamMPO have the same unit cell.
   PsiCanonical = Psi_;
   Canonicalized = true;
   if (PsiCanonical.empty() || HamMPO.size() == 0)
      throw std::runtime_error("iTDVP requires nonempty wavefunction and Hamiltonian unit cells.");
   int const UnitCellSize = statistics::lcm(PsiCanonical.size(), HamMPO.size());

   if (PsiCanonical.size() != UnitCellSize)
   {
      std::cout << "Warning: Extending wavefunction unit cell to " << UnitCellSize << " sites." << '\n';
      PsiCanonical = repeat(PsiCanonical, UnitCellSize / PsiCanonical.size());
   }

   // The MPO may need extending even when the wavefunction already fits.
   // Remember the common length for subsequent time-dependent evaluations.
   Ham.set_size(UnitCellSize);
   if (HamMPO.size() != UnitCellSize)
      HamMPO = Ham(Time, dt);

   QShift = PsiCanonical.qshift();
   LogAmplitude = PsiCanonical.log_amplitude();

   std::tie(Psi, LambdaR) = get_left_canonical(PsiCanonical);

   if (Verbose > 0)
      std::cout << "Constructing Hamiltonian block operators..." << '\n';

   H = HamMPO.begin();

   BlockHamL = Initial_E(HamMPO, Psi.Basis1());
   MatrixOperator Rho = scalar_prod(LambdaR, herm(LambdaR));
   Rho = delta_shift(Rho, QShift);
   InitialE = SolveHamiltonianMPO_Left(BlockHamL, Psi, QShift, HamMPO, Rho, GMRESTol, Verbose-1);
   HamL.push_back(BlockHamL);
   BlockHamL = delta_shift(BlockHamL, adjoint(QShift));

   for (auto const& I : Psi)
   {
      if (Verbose > 1)
         std::cout << "Site " << (HamL.size()) << '\n';
      HamL.push_back(contract_from_left(*H, herm(I), HamL.back(), I));
      MaxStates = std::max(MaxStates, I.Basis2().total_dimension());
      ++H;
   }

   // Calculate initial right Hamiltonian.
   LinearWavefunction PsiR;
   RealDiagonalOperator D;
   std::tie(D, PsiR) = get_right_canonical(PsiCanonical);

   BlockHamR = Initial_F(HamMPO, PsiR.Basis2());
   Rho = scalar_prod(D, herm(D));
   Rho = delta_shift(Rho, adjoint(QShift));
   SolveHamiltonianMPO_Right(BlockHamR, PsiR, QShift, HamMPO, Rho, GMRESTol, Verbose-1);

   HamR.push_front(BlockHamR);
   BlockHamR = delta_shift(BlockHamR, QShift);

   // Initialize to the right-most site.
   HamL.pop_back();
   C = Psi.end();
   --C;
   --H;
   Site = Psi.size() - 1;

   LeftStop = 0;
   RightStop = Psi.size() - 1;
}

InfiniteWavefunctionLeft
iTDVP::Wavefunction()
{
   this->Canonicalize();
   return PsiCanonical;
}

void
iTDVP::Canonicalize()
{
   if (Canonicalized)
      return;

   PsiCanonical = InfiniteWavefunctionLeft::Construct(Psi, QShift, scalar_prod(LambdaR, herm(LambdaR)), Normalize ? 0.0 : LogAmplitude);
   std::complex<double> ScaleLog = ProjectedScaleLog;
   if (Normalize)
      ScaleLog = std::complex<double>(0.0, ScaleLog.imag());
   PsiCanonical.scale_log(ScaleLog);
   Canonicalized = true;
}

void
iTDVP::OrthogonalizeLeftmostSite()
{
   E = inner_prod(HamL.back(), contract_from_right(herm(*H), *C, HamR.front(), herm(*C)));

   int StatesOld = C->Basis1().total_dimension();
   int ExtraStates = (int) std::ceil(PostExpandFactor * StatesOld);

   TruncationInfo Info;
   MatrixOperator X = TruncateExpandBasis1(*C, HamL.back(), *H, HamR.front(), PostExpansionAlgo,
                                           SInfo, {ExtraStates, PostExpandPerSector}, Info, Oversampling);

   if (Verbose > 1)
   {
      std::cout << "Timestep=" << TStep
                << " Site=" << Site
                << " StatesOld=" << StatesOld
                << " StatesTrunc=" << Info.KeptStates()
                << " StatesPostExp=" << C->Basis1().total_dimension()
                << '\n';
   }

   // Calculate SVD of X matrix.
   MatrixOperator U, Vh;
   RealDiagonalOperator D;
   SingularValueDecompositionKeepBasis2(X, U, D, Vh);

   // Incorporate Vh into C.
   *C = Vh * (*C);
   // Save U for this and previous sweep.
   UBoundaryPrev = UBoundary;
   UBoundary = delta_shift(U, adjoint(QShift));
   // Incorporate U into Lambda.
   LambdaR = delta_shift(U*D, adjoint(QShift));

   // Update right block Hamiltonian.
   BlockHamR = contract_from_right(herm(*H), *C, HamR.front(), herm(*C));
   BlockHamR.front() -= E * BlockHamR.back();
   HamR.back() = delta_shift(BlockHamR, adjoint(QShift));
}

void
iTDVP::OrthogonalizeRightmostSite()
{
   E = inner_prod(contract_from_left(*H, herm(*C), HamL.back(), *C), HamR.front());

   // Truncate and post-expand.
   int StatesOld = C->Basis2().total_dimension();
   int ExtraStates = (int) std::ceil(PostExpandFactor * StatesOld);

   TruncationInfo Info;
   MatrixOperator X = TruncateExpandBasis2(*C, HamL.back(), *H, HamR.front(), PostExpansionAlgo,
                                           SInfo, {ExtraStates, PostExpandPerSector}, Info, Oversampling);

   if (Verbose > 1)
   {
      std::cout << "Timestep=" << TStep
                << " Site=" << Site
                << " StatesOld=" << StatesOld
                << " StatesTrunc=" << Info.KeptStates()
                << " StatesPostExp=" << C->Basis2().total_dimension()
                << '\n';
   }

   // Calculate SVD of X matrix.
   MatrixOperator U, Vh;
   RealDiagonalOperator D;
   SingularValueDecompositionKeepBasis1(X, U, D, Vh);

   // Incorporate U into C.
   *C = (*C) * U;
   // Save U for this and previous sweep.
   UBoundaryPrev = UBoundary;
   UBoundary = delta_shift(Vh, QShift);
   // Incorporate Vh into Lambda.
   LambdaR = delta_shift(D*Vh, QShift);

   // Update left block Hamiltonian.
   BlockHamL = contract_from_left(*H, herm(*C), HamL.back(), *C);
   BlockHamL.back() -= E * BlockHamL.front();
   HamL.front() = delta_shift(BlockHamL, QShift);
}

void
iTDVP::EvolveLambdaRRight(std::complex<double> Tau)
{
   int Iter = MaxIter;
   double Err = ErrTol;

   LambdaR = LanczosExponential(LambdaR, HEff2(BlockHamL, HamR.back()), Iter, I*Tau, Err, LogAmplitude);

   if (Verbose > 1)
   {
      std::cout << "Timestep=" << TStep
                << " Site=" << Site
                << " X Iter=" << Iter
                << " Err=" << Err
                << '\n';
   }
}

void
iTDVP::EvolveLambdaRLeft(std::complex<double> Tau)
{
   int Iter = MaxIter;
   double Err = ErrTol;

   LambdaR = LanczosExponential(LambdaR, HEff2(HamL.front(), BlockHamR), Iter, I*Tau, Err, LogAmplitude);

   if (Verbose > 1)
   {
      std::cout << "Timestep=" << TStep
                << " Site=" << Site
                << " X Iter=" << Iter
                << " Err=" << Err
                << '\n';
   }
}

void
iTDVP::EvolveLeft(std::complex<double> Tau)
{
   Canonicalized = false;

   // Save old data.
   PsiOld = Psi;
   LambdaROld = LambdaR;
   HamLOld = HamL;
   double LogAmplitudeOld = LogAmplitude;

   // We keep track of the unit cell and Lambda matrix of the previous sweep.
   LinearWavefunction PsiPrev;
   MatrixOperator LambdaRPrev;

   // Initialize boundary transformation matrix to identity.
   UBoundary = MatrixOperator::make_identity(Psi.get_back().Basis2());

   for (int Sweep = 1; Sweep <= EvolutionSweeps; ++Sweep) {
      // Save previous unit cell.
      PsiPrev = Psi;
      LambdaRPrev = LambdaR;

      // Reset unit cell.
      Psi = PsiOld;
      C = Psi.end();
      --C;
      H = HamMPO.end();
      --H;
      Site = RightStop;

      HamL = HamLOld;
      HamR = std::deque<StateComponent>(1, delta_shift(BlockHamR, adjoint(QShift)));

      // Only need to back-evolve LambdaR after first sweep.
      if (Sweep > 1)
         this->EvolveLambdaRRight(Tau);

      LogAmplitude = LogAmplitudeOld;

      *C = prod(*C, LambdaR);

      this->SweepLeft(Tau);

      this->OrthogonalizeLeftmostSite();

      // The tangent-space projection removes the component parallel to the
      // state, which carries the extensive phase/amplitude density -i E Tau.
      if (Sweep == EvolutionSweeps)
         ProjectedScaleLog += -I * E * Tau;

      if (Verbose > 0)
      {
         if (Sweep > 1)
         {
            // Calculate the fidelity loss compared to the previous sweep (incorporating the full unit cells).
            MatrixOperator Rho = scalar_prod(herm(LambdaRPrev), LambdaR);
            Rho = delta_shift(Rho, QShift);
            Rho = inject_left(Rho, PsiPrev, Psi);

            MatrixOperator U, Vh;
            RealDiagonalOperator D;
            SingularValueDecomposition(Rho, U, D, Vh);

            double FidelityLoss = 1.0 - trace(D);

            std::cout << "Timestep=" << TStep
                      << " SweepL=" << Sweep
                      << " FidelityLoss=" << FidelityLoss
                      << '\n';
         }
         else
         {
            std::cout << "Timestep=" << TStep
                      << " SweepL=" << Sweep
                      << '\n';
         }
      }
   }

   // Update right boundary to match left boundary by multiplying
   // (LambdaRPrev)^-1 LambdaR. (We left-multiply LambdaRPrev by
   // herm(UBoundaryPrev) to make it diagonal before inverting, then
   // right-multiply herm(UBoundaryPrev) back on afterwards.)
   Psi.set_back(Psi.get_back() * (InvertDiagonal(herm(UBoundaryPrev) * LambdaRPrev) * herm(UBoundaryPrev) * LambdaR));

   // Make LambdaR diagonal by left-multiplying herm(UBoundary).
   LambdaR = delta_shift(herm(UBoundary) * LambdaR, QShift);
   // Update HamL accordingly.
   BlockHamL = herm(UBoundary) * BlockHamL * UBoundary;
   HamL = std::deque<StateComponent>(1, delta_shift(BlockHamL, QShift));
}

void
iTDVP::EvolveRight(std::complex<double> Tau)
{
   Canonicalized = false;

   // Save old data.
   PsiOld = Psi;
   LambdaROld = LambdaR;
   HamROld = HamR;
   double LogAmplitudeOld = LogAmplitude;

   // We keep track of the unit cell and Lambda matrix of the previous sweep.
   LinearWavefunction PsiPrev;
   MatrixOperator LambdaRPrev;

   // Initialize boundary transformation matrix to identity.
   UBoundary = MatrixOperator::make_identity(Psi.get_front().Basis1());

   for (int Sweep = 1; Sweep <= EvolutionSweeps; ++Sweep) {
      // Save previous unit cell.
      PsiPrev = Psi;
      LambdaRPrev = LambdaR;

      // Reset unit cell.
      Psi = PsiOld;
      C = Psi.begin();
      H = HamMPO.begin();
      Site = LeftStop;

      HamL = std::deque<StateComponent>(1, delta_shift(BlockHamL, QShift));
      HamR = HamROld;

      // Only need to back-evolve LambdaR after first sweep.
      if (Sweep > 1)
         this->EvolveLambdaRLeft(Tau);

      LogAmplitude = LogAmplitudeOld;

      *C = prod(LambdaR, *C);

      this->SweepRight(Tau);

      this->OrthogonalizeRightmostSite();

      // The tangent-space projection removes the component parallel to the
      // state, which carries the extensive phase/amplitude density -i E Tau.
      if (Sweep == EvolutionSweeps)
         ProjectedScaleLog += -I * E * Tau;

      if (Verbose > 0)
      {
         if (Sweep > 1)
         {
            // Calculate the fidelity loss compared to the previous sweep (incorporating the full unit cells).
            MatrixOperator Rho = scalar_prod(LambdaR, herm(LambdaRPrev));
            Rho = delta_shift(Rho, adjoint(QShift));
            Rho = inject_right(Rho, Psi, PsiPrev);

            MatrixOperator U, Vh;
            RealDiagonalOperator D;
            SingularValueDecomposition(Rho, U, D, Vh);

            double FidelityLoss = 1.0 - trace(D);

            std::cout << "Timestep=" << TStep
                      << " SweepR=" << Sweep
                      << " FidelityLoss=" << FidelityLoss
                      << '\n';
         }
         else
         {
            std::cout << "Timestep=" << TStep
                      << " SweepR=" << Sweep
                      << '\n';
         }
      }
   }

   // Update left boundary to match right boundary by multiplying
   // LambdaR (LambdaRPrev)^-1 (see above note).
   Psi.set_front((LambdaR * herm(UBoundaryPrev) * InvertDiagonal(LambdaRPrev * herm(UBoundaryPrev))) * Psi.get_front());

   // Make LambdaR diagonal by right-multiplying herm(UBoundary).
   LambdaR = delta_shift(LambdaR * herm(UBoundary), adjoint(QShift));
   // Update HamR accordingly.
   BlockHamR = UBoundary * BlockHamR * herm(UBoundary);
   HamR = std::deque<StateComponent>(1, delta_shift(BlockHamR, adjoint(QShift)));
}

void
iTDVP::Evolve(bool Expand)
{
   // Reset MaxStates count for next sweep
   MaxStates = 1;

   Time = InitialTime + ((double) TStep)*Timestep;
   ++TStep;

   std::vector<double>::const_iterator Alpha = Comp.Alpha.cbegin();
   std::vector<double>::const_iterator Beta = Comp.Beta.cbegin();

   while (Alpha != Comp.Alpha.cend())
   {
      // Only the first left sweep can reuse the constructor's environments.
      if (TStep > 1 || Alpha != Comp.Alpha.cbegin())
         this->UpdateHamiltonianLeft(Time, (*Alpha)*Timestep);

      if (Expand)
         this->ExpandBondsLeft();

      this->EvolveLeft((*Alpha)*Timestep);
      Time += (*Alpha)*Timestep;
      ++Alpha;

      this->UpdateHamiltonianRight(Time, (*Beta)*Timestep);

      if (Expand)
         this->ExpandBondsRight();

      this->EvolveRight((*Beta)*Timestep);
      Time += (*Beta)*Timestep;
      ++Beta;
   }

   if (Epsilon)
      this->CalculateEps();
}

void
iTDVP::CalculateEps()
{
   std::deque<StateComponent> X, Y;

   Eps1SqSum = 0.0;
   Eps2SqSum = 0.0;

   // Measure on a copy. The diagnostic SVDs can change the gauge and rank
   // of the tensors and would invalidate the environments for the next sweep.
   LinearWavefunction PsiLocal = Psi;
   auto CLocal = PsiLocal.end();
   for (auto It = C; It != Psi.end(); ++It)
      --CLocal;
   auto HLocal = H;
   StateComponent LeftEnv = HamL.front();
   auto RightEnvs = HamR;
   int SiteLocal = Site;

   *CLocal = prod(*CLocal, LambdaR);

   // Right-orthogonalize the unit cell.
   while (SiteLocal > LeftStop)
   {
      // Perform SVD to right-orthogonalize current site.
      MatrixOperator U;
      RealDiagonalOperator D;

      std::tie(U, D) = OrthogonalizeBasis1(*CLocal);

      // Update the effective Hamiltonian.
      RightEnvs.push_front(contract_from_right(herm(*HLocal), *CLocal, RightEnvs.front(), herm(*CLocal)));

      // Move to the next site.
      --SiteLocal;
      --HLocal;
      --CLocal;

      *CLocal = prod(*CLocal, U*D);
   }

   {
      // Perform SVD to right-orthogonalize current site for NullSpace1.
      StateComponent CRightOrtho = *CLocal;
      OrthogonalizeBasis1(CRightOrtho);

      // Calculate the right half of epsilon_2 for the left end of the unit cell.
      Y.push_back(contract_from_right(herm(*HLocal), NullSpace1(CRightOrtho), RightEnvs.front(), herm(*CLocal)));
   }

   while (SiteLocal < RightStop)
   {
      // Perform SVD to left-orthogonalize current site.
      MatrixOperator Vh;
      RealDiagonalOperator D;

      std::tie(D, Vh) = OrthogonalizeBasis2(*CLocal);

      // Calculate the left half of epsilon_2.
      X.push_back(contract_from_left(*HLocal, herm(NullSpace2(*CLocal)), LeftEnv, *CLocal));

      // Update the effective Hamiltonian.
      LeftEnv = contract_from_left(*HLocal, herm(*CLocal), LeftEnv, *CLocal);

      // Move to the next site.
      ++SiteLocal;
      ++HLocal;
      ++CLocal;

      StateComponent CRightOrtho = prod(Vh, *CLocal);
      *CLocal = prod(D*Vh, *CLocal);

      RightEnvs.pop_front();

      // Calculate the right half of epsilon_2.
      Y.push_back(contract_from_right(herm(*HLocal), NullSpace1(CRightOrtho), RightEnvs.front(), herm(*CLocal)));

      // Calculate error measures epsilon_1 and epsilon_2 and add to sums.
      double Eps1Sq = norm_frob_sq(scalar_prod(LeftEnv, herm(Y.back())));
      double Eps2Sq = norm_frob_sq(scalar_prod(X.back(), herm(Y.back())));
      Eps1SqSum += Eps1Sq;
      Eps2SqSum += Eps2Sq;

      if (Verbose > 1)
      {
         std::cout << "Timestep=" << TStep
                   << " Site=" << SiteLocal
                   << " Eps1Sq=" << Eps1Sq
                   << " Eps2Sq=" << Eps2Sq
                   << '\n';
      }
   }

   // We handle the rightmost site separately.
   auto const Energy = inner_prod(contract_from_left(*HLocal, herm(*CLocal), LeftEnv, *CLocal), RightEnvs.front());

   // Perform SVD to left-orthogonalize the rightmost site.
   auto Vh = OrthogonalizeBasis2(*CLocal).second;
   *CLocal = prod(*CLocal, Vh);

   // Project out the energy contribution at the unit-cell boundary.
   auto BlockLeft = contract_from_left(*HLocal, herm(*CLocal), LeftEnv, *CLocal);
   BlockLeft.back() -= Energy * BlockLeft.front();

   // Calculate the left half of epsilon_2.
   X.push_back(contract_from_left(*HLocal, herm(NullSpace2(*CLocal)), LeftEnv, *CLocal));

   Y.push_back(delta_shift(Y.front(), adjoint(QShift)));
   Y.pop_front();

   // Calculate error measures epsilon_1 and epsilon_2 and add to sums.
   double Eps1Sq = norm_frob_sq(scalar_prod(BlockLeft, herm(Y.back())));
   double Eps2Sq = norm_frob_sq(scalar_prod(X.back(), herm(Y.back())));
   Eps1SqSum += Eps1Sq;
   Eps2SqSum += Eps2Sq;

   if (Verbose > 1)
   {
      std::cout << "Timestep=" << TStep
                << " Site=" << LeftStop
                << " Eps1Sq=" << Eps1Sq
                << " Eps2Sq=" << Eps2Sq
                << '\n';
   }

   if (NEps > 2)
      this->CalculateEpsNForCell(PsiLocal, X, Y);
}

void
iTDVP::CalculateEpsN(std::deque<StateComponent> X, std::deque<StateComponent> Y)
{
   this->CalculateEpsNForCell(Psi, X, Y);
}

void
iTDVP::CalculateEpsNForCell(LinearWavefunction const& PsiLocal,
                           std::deque<StateComponent> const& X, std::deque<StateComponent> const& Y)
{
   EpsNSqSum = std::vector<double>(NEps-2, 0.0);
   // Decrement at the top so the last iteration never steps before begin().
   auto Ci = PsiLocal.end();
   auto Hi = HamMPO.end();
   auto Xi = X.end();
   auto Yi = Y.end();
   for (int Pos = RightStop; Pos >= LeftStop; --Pos)
   {
      --Ci;
      --Hi;
      --Xi;
      --Yi;
      auto CiLocal = Ci;
      auto HLocal = Hi;
      auto XiLocal = Xi;
      StateComponent YLocal = *Yi;
      int SiteLocal = Pos;
      int NShifts = 0;

      if (Verbose > 1)
      {
         std::cout << "Timestep=" << TStep
                   << " Site=" << Pos;
      }

      for (int i = 0; i < NEps-2; ++i)
      {
         StateComponent CLocal = *CiLocal;
         for (int j = 0; j < NShifts; ++j)
            CLocal = delta_shift(CLocal, QShift);

         StateComponent I = StateComponent::ConstructFullBasis1((CLocal).LocalBasis(), YLocal.Basis1());
         YLocal = contract_from_right(herm(*HLocal), I, YLocal, herm(CLocal));

         if (SiteLocal == LeftStop)
         {
            CiLocal = PsiLocal.end();
            HLocal = HamMPO.end();
            XiLocal = X.end();
            SiteLocal = RightStop+1;
            ++NShifts;
         }
         --CiLocal, --HLocal, --XiLocal, --SiteLocal;

         StateComponent XLocal = *XiLocal;
         for (int j = 0; j < NShifts; ++j)
            XLocal = delta_shift(XLocal, QShift);

         double EpsNSq = norm_frob_sq(scalar_prod(XLocal, herm(YLocal)));
         EpsNSqSum[i] += EpsNSq;

         if (Verbose > 1)
            std::cout << " Eps" << i+3 << "Sq=" << EpsNSq;
      }

      if (Verbose > 1)
         std::cout << '\n';
   }
}

void
iTDVP::ExpandBondsLeft()
{
   MaxStates = 0;

   HamLOld = HamL;
   HamLOld.push_front(delta_shift(HamLOld.back(), QShift));
   HamLOld.pop_back();
   HamL = std::deque<StateComponent>();

   HamROld = HamR;

   CCenter = prod(*C, LambdaR);

   while (Site > LeftStop)
   {
      this->ExpandLeft();
      --C, --H, --Site;
   }

   // Handle leftmost site separately.
   this->ExpandLeft();

   // Move back to the right end of the unit cell.
   C = Psi.end();
   --C;
   H = HamMPO.end();
   --H;
   Site = RightStop;

   // Update the left block Hamiltonian.
   BlockHamL = delta_shift(HamL.front(), adjoint(QShift));
}

void
iTDVP::ExpandLeft()
{
   int StatesOld = CCenter.Basis1().total_dimension();
   int ExtraStates = (int) std::ceil(PreExpandFactor * StatesOld);

   auto L = C;
   // Shift to the end of the unit cell if we are at the beginning.
   if (L == Psi.begin())
      L = Psi.end();
   --L;

   auto HL = H;
   if (HL == HamMPO.begin())
      HL = HamMPO.end();
   --HL;

   StateComponent LShift = *L;
   if (Site == LeftStop)
      LShift = delta_shift(LShift, QShift);

#if 0
   // Perform truncation before expansion.
   CMatSVD SVD(ExpandBasis1(CCenter));
   TruncationInfo Info;
   auto Cutoff = TruncateFixTruncationErrorRelative(SVD.begin(), SVD.end(), SInfo, Info);

   MatrixOperator U, Vh;
   RealDiagonalOperator D;
   SVD.ConstructMatrices(SVD.begin(), Cutoff, U, D, Vh);

   LShift = LShift * U;
   CCenter = (D*Vh) * CCenter;
#else
   MatrixOperator U, Vh;
   RealDiagonalOperator D;
#endif

   // Pre-expansion.
   StateComponent LExpand = PreExpandBasis1(LShift, CCenter, HamLOld.back(), *HL, *H, HamROld.front(), PreExpansionAlgo,
                                            ExtraStates, PreExpandPerSector, Oversampling, ProjectTwoSiteTangent);

   StateComponent LNew = tensor_row_sum(LShift, LExpand);
   OrthogonalizeBasis2_QR(LNew);

   CCenter = scalar_prod(herm(LNew), LShift) * CCenter;

   int StatesNew = CCenter.Basis1().total_dimension();
   MaxStates = std::max(MaxStates, StatesNew);

   if (Verbose > 1)
   {
      std::cout << "Timestep=" << TStep
                << " Site=" << Site
                << " StatesOld=" << StatesOld
                //<< " StatesTrunc=" << Info.KeptStates()
                << " StatesPreExp=" << StatesNew
                << '\n';
   }

   // Save copy of centre site and left-orthogonalize.
   *C = CCenter;
   std::tie(std::ignore, Vh) = OrthogonalizeBasis2(*C);
   *C = *C * Vh;

   // Right-orthogonalize centre site.
   std::tie(U, D) = OrthogonalizeBasis1(CCenter);
   CCenter = U * CCenter;

   // Calculate F matrix using new right-orthogonal A matrix.
   HamROld.push_front(contract_from_right(herm(*H), CCenter, HamROld.front(), herm(CCenter)));

   // Calculate updated E matrix with added states.
   HamL.push_front(contract_from_left(*HL, herm(LNew), HamLOld.back(), LNew));

   if (Site == RightStop)
      HamLOld.front() = delta_shift(HamL.front(), QShift);

   HamLOld.pop_back();

   if (Site == LeftStop)
   {
      *L = delta_shift(LNew, adjoint(QShift));

      // Save the block Hamiltonian.
      BlockHamR = HamROld.front();
      BlockHamR.front() -= E * BlockHamR.back();
      HamR.back() = delta_shift(BlockHamR, adjoint(QShift));

      LambdaR = delta_shift(U*D*herm(U), adjoint(QShift));
   }
   else
   {
      *L = LNew;

      // Move the orthgonality center.
      CCenter = prod(LNew, U*D*herm(U));
   }
}

void
iTDVP::ExpandBondsRight()
{
   MaxStates = 0;

   HamROld = HamR;
   HamROld.push_back(delta_shift(HamROld.front(), adjoint(QShift)));
   HamROld.pop_front();
   HamR = std::deque<StateComponent>();

   HamLOld = HamL;

   CCenter = prod(LambdaR, *C);

   while (Site < RightStop)
   {
      this->ExpandRight();
      ++C, ++H, ++Site;
   }

   // Handle rightmost site separately.
   this->ExpandRight();

   // Move back to the left end of the unit cell.
   C = Psi.begin();
   H = HamMPO.begin();
   Site = LeftStop;

   // Update the right block Hamiltonian.
   BlockHamR = delta_shift(HamR.back(), QShift);
}

void
iTDVP::ExpandRight()
{
   int StatesOld = CCenter.Basis2().total_dimension();
   int ExtraStates = (int) std::ceil(PreExpandFactor * StatesOld);

   auto R = C;
   ++R;
   // Shift to the beginning of the unit cell if we are at the end.
   if (R == Psi.end())
      R = Psi.begin();

   auto HR = H;
   ++HR;
   if (HR == HamMPO.end())
      HR = HamMPO.begin();

   StateComponent RShift  = *R;
   if (Site == RightStop)
      RShift = delta_shift(RShift, adjoint(QShift));

#if 0
   // Perform truncation before expansion.
   CMatSVD SVD(ExpandBasis2(CCenter));
   TruncationInfo Info;
   auto Cutoff = TruncateFixTruncationErrorRelative(SVD.begin(), SVD.end(), SInfo, Info);

   MatrixOperator U, Vh;
   RealDiagonalOperator D;
   SVD.ConstructMatrices(SVD.begin(), Cutoff, U, D, Vh);

   CCenter = CCenter * (U*D);
   RShift = Vh * RShift;
#else
   MatrixOperator U, Vh;
   RealDiagonalOperator D;
#endif

   // Pre-expansion.
   StateComponent RExpand = PreExpandBasis2(CCenter, RShift, HamLOld.back(), *H, *HR, HamROld.front(), PreExpansionAlgo,
                                            ExtraStates, PreExpandPerSector, Oversampling, ProjectTwoSiteTangent);

   StateComponent RNew = tensor_col_sum(RShift, RExpand);
   OrthogonalizeBasis1_LQ(RNew);

   CCenter = CCenter * scalar_prod(RShift, herm(RNew));

   int StatesNew = CCenter.Basis2().total_dimension();
   MaxStates = std::max(MaxStates, StatesNew);

   if (Verbose > 1)
   {
      std::cout << "Timestep=" << TStep
                << " Site=" << Site
                << " StatesOld=" << StatesOld
                //<< " StatesTrunc=" << Info.KeptStates()
                << " StatesPreExp=" << StatesNew
                << '\n';
   }

   // Save copy of centre site and right-orthogonalize.
   *C = CCenter;
   std::tie(U, std::ignore) = OrthogonalizeBasis1(*C);
   *C = U * (*C);

   // Left-orthogonalize centre site.
   std::tie(D, Vh) = OrthogonalizeBasis2(CCenter);
   CCenter = CCenter * Vh;

   // Calculate E matrix using new left-orthogonal A matrix.
   HamLOld.push_back(contract_from_left(*H, herm(CCenter), HamLOld.back(), CCenter));

   // Calculate updated F matrix with added states.
   HamR.push_back(contract_from_right(herm(*HR), RNew, HamROld.front(), herm(RNew)));

   if (Site == LeftStop)
      HamROld.back() = delta_shift(HamR.back(), adjoint(QShift));

   HamROld.pop_front();

   if (Site == RightStop)
   {
      *R = delta_shift(RNew, QShift);

      // Save the block Hamiltonian.
      BlockHamL = HamLOld.back();
      BlockHamL.back() -= E * BlockHamL.front();
      HamL.front() = delta_shift(BlockHamL, QShift);

      LambdaR = delta_shift(herm(Vh)*(D*Vh), QShift);
   }
   else
   {
      *R = RNew;

      // Move the orthgonality center.
      CCenter = prod(herm(Vh)*(D*Vh), RNew);
   }
}

void
iTDVP::UpdateHamiltonianLeft(std::complex<double> t, std::complex<double> dt)
{
   if (!Ham.is_time_dependent())
      return;

   HamMPO = Ham(t, dt);
   H = HamMPO.end();
   --H;

   this->Canonicalize();

   std::tie(Psi, LambdaR) = get_left_canonical(PsiCanonical);
   LogAmplitude = PsiCanonical.log_amplitude();
   // The projected scale has now been embedded back into Psi via PsiCanonical.
   ProjectedScaleLog = 0.0;
   C = Psi.end();
   --C;

   if (Verbose > 1)
      std::cout << "Recalculating Hamiltonian environments (left)..." << '\n';

   // Left environment

   MatrixOperator RhoL = scalar_prod(LambdaR, herm(LambdaR));
   RhoL = delta_shift(RhoL, QShift);

   BlockHamL = Initial_E(HamMPO, Psi.Basis1());

   SolveHamiltonianMPO_Left(BlockHamL, Psi, QShift, HamMPO, RhoL, GMRESTol, Verbose-1);
   HamL = std::deque<StateComponent>(1, BlockHamL);
   BlockHamL = delta_shift(BlockHamL, adjoint(QShift));

   LinearWavefunction::iterator CLocal = Psi.begin();
   BasicTriangularMPO::const_iterator HLocal = HamMPO.begin();
   int SiteLocal = LeftStop;

   while (SiteLocal < RightStop)
   {
      if (Verbose > 1)
         std::cout << "Site " << SiteLocal << '\n';
      HamL.push_back(contract_from_left(*HLocal, herm(*CLocal), HamL.back(), *CLocal));
      ++HLocal, ++CLocal, ++SiteLocal;
   }

   // Right environment

   LinearWavefunction PsiR;
   RealDiagonalOperator D;
   std::tie(D, PsiR) = get_right_canonical(PsiCanonical);

   MatrixOperator RhoR = scalar_prod(D, herm(D));
   RhoR = delta_shift(RhoR, adjoint(QShift));

   BlockHamR = Initial_F(HamMPO, PsiR.Basis2());

   SolveHamiltonianMPO_Right(BlockHamR, PsiR, QShift, HamMPO, RhoR, GMRESTol, Verbose-1);
   HamR = std::deque<StateComponent>(1, BlockHamR);
   BlockHamR = delta_shift(BlockHamR, QShift);
}

void
iTDVP::UpdateHamiltonianRight(std::complex<double> t, std::complex<double> dt)
{
   if (!Ham.is_time_dependent())
      return;

   HamMPO = Ham(t, dt);
   H = HamMPO.begin();

   this->Canonicalize();

   std::tie(LambdaR, Psi) = get_right_canonical(PsiCanonical);
   LogAmplitude = PsiCanonical.log_amplitude();
   // The projected scale has now been embedded back into Psi via PsiCanonical.
   ProjectedScaleLog = 0.0;
   C = Psi.begin();

   if (Verbose > 1)
      std::cout << "Recalculating Hamiltonian environments (right)..." << '\n';

   // Right environment

   MatrixOperator RhoR = scalar_prod(LambdaR, herm(LambdaR));
   RhoR = delta_shift(RhoR, adjoint(QShift));

   BlockHamR = Initial_F(HamMPO, Psi.Basis2());

   SolveHamiltonianMPO_Right(BlockHamR, Psi, QShift, HamMPO, RhoR, GMRESTol, Verbose-1);
   HamR = std::deque<StateComponent>(1, BlockHamR);
   BlockHamR = delta_shift(BlockHamR, QShift);

   LinearWavefunction::iterator CLocal = Psi.end();
   BasicTriangularMPO::const_iterator HLocal = HamMPO.end();
   int SiteLocal = RightStop + 1;

   while (SiteLocal > LeftStop + 1)
   {
      --HLocal, --CLocal, --SiteLocal;
      if (Verbose > 1)
         std::cout << "Site " << SiteLocal << '\n';
      HamR.push_front(contract_from_right(herm(*HLocal), *CLocal, HamR.front(), herm(*CLocal)));
   }

   // Left environment

   LinearWavefunction PsiL;
   RealDiagonalOperator D;
   std::tie(PsiL, D) = get_left_canonical(PsiCanonical);

   MatrixOperator RhoL = scalar_prod(D, herm(D));
   RhoL = delta_shift(RhoL, QShift);

   BlockHamL = Initial_E(HamMPO, PsiL.Basis1());

   SolveHamiltonianMPO_Left(BlockHamL, PsiL, QShift, HamMPO, RhoL, GMRESTol, Verbose-1);
   HamL = std::deque<StateComponent>(1, BlockHamL);
   BlockHamL = delta_shift(BlockHamL, adjoint(QShift));
}
