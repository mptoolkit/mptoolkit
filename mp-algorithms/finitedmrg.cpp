// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/finitedmrg.cpp
//
// Copyright (C) 2004-2024 Ian McCulloch <ian@qusim.net>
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
// $Id$

#include "finitedmrg.h"
#include "linearalgebra/eigen.h"
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
// A left canonical chain with the scalar boundary amplitude omitted has
// unit norm, also for non-scalar total spin. Use the same convention as DMRG.
LinearWavefunction UnitState(FiniteWavefunctionLeft const& x)
{
   return LinearWavefunction(x.GetSymmetryList(), x.base_begin(), x.base_end());
}
}

FiniteDMRG::FiniteDMRG(FiniteWavefunctionLeft const& Psi_, BasicTriangularMPO const& Ham_, int Verbose_)
   : DMRG(Verbose_)
{
   this->InitializeLeftOrtho(UnitState(Psi_), Ham_, Initial_E(Ham_, Psi_.Basis1()), Initial_F(Ham_, Psi_.Basis2()));

   SweepC = *C;

   this->debug_check_structure();
}

void
FiniteDMRG::Reference::UpdateLeft(int i, StateComponent const& A)
{
   Env[i+1] = new MatrixOperator(operator_prod(herm(A), *Env[i].lock(), State[i]));
}

void
FiniteDMRG::Reference::UpdateRight(int i, StateComponent const& A)
{
   Env[i] = new MatrixOperator(operator_prod(State[i], *Env[i+1].lock(), herm(A)));
}

StateComponent
FiniteDMRG::Reference::Project(int First, int Last) const
{
   StateComponent X = State[First];
   if (Last != First)
      X = local_tensor_prod(X, State[Last]);
   return prod(prod(*Env[First].lock(), X), *Env[Last+1].lock());
}

void
FiniteDMRG::AddOrthogonalState(FiniteWavefunctionLeft const& x)
{
   AddReference(Orthogonal, x, "--orthogonal");
}

void
FiniteDMRG::AddPenaltyState(FiniteWavefunctionLeft const& x, double Weight)
{
   if (!std::isfinite(Weight) || Weight <= 0)
      throw std::runtime_error("--penalty-weight must be finite and positive");
   if (PenaltyWeight != 0 && PenaltyWeight != Weight)
      throw std::runtime_error("The penalty reference span requires a common weight");
   AddReference(Penalty, x, "--penalty");
   PenaltyWeight = Weight;
}

void
FiniteDMRG::AddReference(ReferenceSet& Set, FiniteWavefunctionLeft const& x, char const* Option)
{
   PRECONDITION(TotalNumSweeps == 0);
   if (x.size() != size() || x.GetSymmetryList() != Psi.GetSymmetryList()
       || ExtractLocalBasis(x) != ExtractLocalBasis(Psi))
      throw std::runtime_error(std::string("Incompatible length, symmetry list or local basis for ") + Option);
   double Norm = norm_2(x);
   if (!std::isfinite(Norm) || Norm == 0)
      throw std::runtime_error(std::string("Invalid or zero norm for ") + Option);
   if (x.TransformsAs() != Psi.TransformsAs())
   {
      std::cout << "Skipping " << Option << " state in a different symmetry sector.\n";
      return;
   }

   Reference Ref{x, {}};
   Ref.Env.resize(size()+1);
   Ref.Env.front() = new MatrixOperator(MatrixOperator::make_identity(x.Basis1()));
   Ref.Env.back() = new MatrixOperator(MatrixOperator::make_identity(x.Basis2()));
   auto A = Psi.cbegin();
   for (int i = 0; i < Site(); ++i, ++A)
      Ref.UpdateLeft(i, *A);
   A = Psi.cend();
   for (int i = size()-1; i > Site(); --i)
      Ref.UpdateRight(i, *--A);
   Set.References.push_back(std::move(Ref));
}

void
FiniteDMRG::ReferenceSet::BuildReferenceBasis()
{
   // Orthogonalize each span globally once. Repeated references must not
   // change the penalty or the minimum-overlap problem at a boundary.
   int const n = References.size();
   if (n == 0)
      return;
   LinearAlgebra::Matrix<std::complex<double>> G(n, n);
   for (int i = 0; i < n; ++i)
   {
      G(i,i) = 1.0;
      for (int j = 0; j < i; ++j)
      {
         G(i,j) = overlap(UnitState(References[i].State), UnitState(References[j].State));
         G(j,i) = std::conj(G(i,j));
      }
   }
   // DiagonalizeHermitian returns the adjoint eigenvectors as rows.
   auto Values = DiagonalizeHermitian(G);
   double Cutoff = 64 * n * std::numeric_limits<double>::epsilon() * Values[n-1];
   int Start = 0;
   while (Start < n && Values[Start] <= Cutoff)
      ++Start;
   if (Start == n || !std::isfinite(Values[n-1]))
      throw std::runtime_error("Invalid reference Gram matrix");
   ReferenceBasis = LinearAlgebra::Matrix<std::complex<double>>(n-Start, n);
   for (int i = Start; i < n; ++i)
      for (int j = 0; j < n; ++j)
         ReferenceBasis(i-Start,j) = std::conj(G(i,j)) / std::sqrt(Values[i]);
}

LocalDMRGConstraints
FiniteDMRG::LocalConstraints(int First, int Last) const
{
   DEBUG_CHECK(First <= Site() && Site() <= Last && Last - First <= 1);
   return {Orthogonal.LocalVectors(First, Last), Penalty.LocalVectors(First, Last),
           PenaltyWeight, TotalNumSweeps == 1};
}

std::vector<StateComponent>
FiniteDMRG::ReferenceSet::LocalVectors(int First, int Last) const
{
   std::vector<StateComponent> F;
   for (auto const& Ref : References)
      F.push_back(Ref.Project(First, Last));
   if (F.size() < 2)
      return F;

   std::vector<StateComponent> B;
   for (unsigned i = 0; i < ReferenceBasis.size1(); ++i)
   {
      StateComponent X = ReferenceBasis(i,0) * F[0];
      for (unsigned j = 1; j < F.size(); ++j)
         X += ReferenceBasis(i,j) * F[j];
      B.push_back(std::move(X));
   }
   return B;
}

double
FiniteDMRG::ReferenceSet::SubspaceOverlap(LinearAlgebra::Vector<std::complex<double>> const& b) const
{
   double Weight = 0;
   for (unsigned i = 0; i < ReferenceBasis.size1(); ++i)
      Weight += std::norm(inner_prod(ReferenceBasis(i, LinearAlgebra::all), b));
   return std::sqrt(Weight);
}

double
FiniteDMRG::CurrentOverlap(ReferenceSet const& Set) const
{
   LinearAlgebra::Vector<std::complex<double>> b(Set.References.size());
   for (unsigned j = 0; j < Set.References.size(); ++j)
      b[j] = inner_prod(Set.References[j].Project(Site(), Site()), *C);
   return Set.SubspaceOverlap(b) / norm_frob(*C);
}

void
FiniteDMRG::CheckOverlaps(FiniteWavefunctionLeft const& Result, double Tolerance) const
{
   if (Orthogonal.References.empty() && Penalty.References.empty())
      return;
   if (TotalNumSweeps == 0)
      throw std::runtime_error("DMRG references require at least one sweep");
   // Recontract the final canonical state independently of the sweep caches.
   auto Y = UnitState(Result);
   auto Measure = [&](ReferenceSet const& Set, char const* Name)
   {
      LinearAlgebra::Vector<std::complex<double>> b(Set.References.size());
      double MaxOverlap = 0;
      for (unsigned j = 0; j < Set.References.size(); ++j)
      {
         auto const& Ref = Set.References[j];
         b[j] = overlap(UnitState(Ref.State), Y);
         DEBUG_CHECK(std::abs(inner_prod(Ref.Project(Site(), Site()), *C)
                              / norm_frob(*C) - b[j]) < 1e-9);
         std::cout << Name << " state " << j+1 << " overlap=" << std::abs(b[j]) << '\n';
         MaxOverlap = std::max(MaxOverlap, std::abs(b[j]));
      }
      return std::make_pair(Set.SubspaceOverlap(b), MaxOverlap);
   };
   if (!Orthogonal.References.empty())
   {
      auto [Residual, MaxOverlap] = Measure(Orthogonal, "Orthogonal");
      std::cout << "Final reference subspace overlap=" << Residual << '\n';
      if (!(Residual <= Tolerance && MaxOverlap <= Tolerance))
         throw std::runtime_error("Orthogonality tolerance exceeded. Try more sweeps or a larger bond dimension.");
   }
   if (!Penalty.References.empty())
   {
      double const Residual = Measure(Penalty, "Penalty").first;
      double const Cost = PenaltyWeight * Residual * Residual;
      double const Norm = norm_2(Result);
      double const Energy = real(expectation(Result, Hamiltonian.as_finite())) / (Norm * Norm);
      if (!std::isfinite(Energy + Cost))
         throw std::runtime_error("Non-finite final penalized energy");
      std::cout << "Final penalty subspace overlap=" << Residual << '\n'
                << "Final energy=" << Energy << '\n'
                << "Final penalty=" << Cost << '\n'
                << "Final penalized energy=" << Energy + Cost << '\n';
   }
}

FiniteWavefunctionLeft
FiniteDMRG::Wavefunction() const
{
   return FiniteWavefunctionLeft::Construct(Psi);
}

void
FiniteDMRG::StartSweep()
{
   if (TotalNumSweeps == 0)
   {
      Orthogonal.BuildReferenceBasis();
      Penalty.BuildReferenceBasis();
   }
   this->DMRG::StartSweep();

   // Reset the wavefunction for the per-sweep fidelity
   SweepC = *C;
}

void
FiniteDMRG::EndSweep()
{
   LastSweepFidelity = norm_frob(inner_prod(*C, SweepC));
   if (!Orthogonal.References.empty())
      std::cout << "Sweep reference subspace overlap=" << CurrentOverlap(Orthogonal) << '\n';
   if (!Penalty.References.empty())
      std::cout << "Sweep penalty subspace overlap=" << CurrentOverlap(Penalty) << '\n';
   this->DMRG::EndSweep();
}

void
FiniteDMRG::EndIteration()
{
   if (Verbose > 1 && !Orthogonal.References.empty())
      std::cerr << "Post-truncation reference subspace overlap=" << CurrentOverlap(Orthogonal) << '\n';
   if (Verbose > 1 && !Penalty.References.empty())
      std::cerr << "Local penalty=" << Solver_.LastPenalty()
                << " penalized energy=" << Solver_.LastEnergyReal() + Solver_.LastPenalty()
                << " post-truncation penalty subspace overlap=" << CurrentOverlap(Penalty) << '\n';
   this->DMRG::EndIteration();
}

void
FiniteDMRG::UpdateLeftOverlaps(int i, StateComponent const& A)
{
   for (auto* Set : {&Orthogonal, &Penalty})
      for (auto& Ref : Set->References)
         Ref.UpdateLeft(i, A);
}

void
FiniteDMRG::UpdateRightOverlaps(int i, StateComponent const& A)
{
   for (auto* Set : {&Orthogonal, &Penalty})
      for (auto& Ref : Set->References)
         Ref.UpdateRight(i, A);
}

void
FiniteDMRG::ModifyLeftBasis(MatrixOperator const& U)
{
   this->DMRG::ModifyLeftBasis(U);
   SweepC = U * SweepC;
   // Expansion introduces new directions whose overlaps are absent from U.
   if (!Orthogonal.References.empty() || !Penalty.References.empty())
   {
      auto L = C;
      UpdateLeftOverlaps(Site()-1, *--L);
   }
}

void
FiniteDMRG::ModifyRightBasis(MatrixOperator const& U)
{
   this->DMRG::ModifyRightBasis(U);
   SweepC = SweepC * U;
   if (!Orthogonal.References.empty() || !Penalty.References.empty())
   {
      auto R = C;
      UpdateRightOverlaps(Site()+1, *++R);
   }
}

void
FiniteDMRG::check_structure() const
{
   this->DMRG::check_structure();

   CHECK_EQUAL(C->LocalBasis(), SweepC.LocalBasis());
   CHECK_EQUAL(C->Basis1(), SweepC.Basis1());
   CHECK_EQUAL(C->Basis2(), SweepC.Basis2());
}

void
FiniteDMRG::ShiftLeft(MatrixOperator const& Lambda)
{
   // The projection operator that maps from the SweepC basis to the new basis
   auto L = C;
   --L;
   MatrixOperator P = scalar_prod(SweepC, herm(*C));
   SweepC = prod(*L, P);
   UpdateRightOverlaps(Site(), *C);
   this->DMRG::ShiftLeft(Lambda);
}

void
FiniteDMRG::ShiftRight(MatrixOperator const& Lambda)
{
   // The projection operator that maps from the SweepC basis to the new basis
   auto R = C;
   ++R;
   MatrixOperator P = scalar_prod(herm(*C), SweepC);
   SweepC = prod(P, *R);
   UpdateLeftOverlaps(Site(), *C);
   this->DMRG::ShiftRight(Lambda);
}
