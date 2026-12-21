// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "mp-algorithms/triangular_mpo_solver.h"
#include "mp-algorithms/triangular_mpo_solver_helpers.h"
#include "interface/inittemp.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

void CheckNonnormalCondition();
void CheckTriangularPrecision();

static void CheckMaskedDiagonals()
{
   SymmetryList Sym("Null:Null");
   QuantumNumber Q(Sym);
   BasisList Site(Q), Aux(Q);
   Aux.push_back(Q);
   Aux.push_back(Q);
   auto Middle = Aux;
   Middle.push_back(Q);
   auto Id = SimpleOperator::make_identity(Site);

   // Across the cell the three rows are (1,2,0), (0,x,3), (0,0,1).
   // The middle channel changes index inside the cell. Its local (1,1)
   // entry on the second site feeds the source even when x is zero.
   BasicTriangularMPO Op(2);
   Op[0] = OperatorComponent(Site, Aux, Middle);
   Op[1] = OperatorComponent(Site, Middle, Aux);
   Op[0](0,0) = Id;
   Op[0](0,1) = 2.0 * Id;
   Op[0](1,2) = Id;
   Op[0](2,3) = Id;
   Op[1](0,0) = Id;
   Op[1](1,1) = Id;
   Op[1](2,2) = 3.0 * Id;
   Op[1](3,2) = Id;

   VectorBasis Bond(Sym);
   Bond.push_back(Q, 1);
   auto I = MatrixOperator::make_identity(Bond);
   StateComponent A(Site, Bond, Bond);
   A[0] = I;
   LinearWavefunction Cell(Sym);
   Cell.push_back(A);
   Cell.push_back(A);

   // The excitation source adds n to the phase-weighted injection.
   // A zero diagonal gives C(n-1), so the constant term includes -1.
   std::vector<KMatrixPolyType> Left(1), Right(1), Source(3);
   std::complex<double> const Phase(0,1);
   Left[0][1.0][0] = Right[0][1.0][0] = I;
   Source[1][1.0][1] = I;
   SolveMPO_EA_Left(Left, Source, Cell, Cell, Q, Op, I, I, Phase, 0, DefaultTol, DefaultEigenUnityEpsilon, false);
   SolveMPO_EA_Right(Right, Source, Cell, Cell, Q, Op, I, I, Phase, 0, DefaultTol, DefaultEigenUnityEpsilon, false);
   if (!(norm_frob(Left[1][1.0][0] - (2.0*Phase-1.0)*I) < 1e-12 &&
         norm_frob(Right[1][1.0][0] - (3.0*Phase-1.0)*I) < 1e-12))
      throw std::runtime_error("Lost the excitation phase or polynomial shift");

   for (double x : {0.0, 0.5})
   {
      if (x != 0)
         Op[1](2,1) = x * Id;
      for (auto const& Mask : {mask_column(Op, 1), mask_row(Op, 1)})
      {
         auto Diag = TriangularSolve::MaskedDiagonal(Op, 1, Mask);
         auto const Class = classify(Diag);
         if (x == 0 && (Diag.size() != 0 || !Class.is_null()))
            throw std::runtime_error("Extracted an unreachable diagonal");
         if (x != 0 && (!Class.is_prop_identity() || Class.factor() != x))
            throw std::runtime_error("Lost a returning diagonal path");
      }

      std::vector<MatrixPolyType> E, F;
      SolveSimpleMPO_Left(E, Cell, Q, Op, I, I, 1.0, false, 0, DefaultTol, DefaultEigenUnityEpsilon, 0);
      SolveSimpleMPO_Right(F, Cell, Q, Op, I, I, 1.0, false, 0, DefaultTol, DefaultEigenUnityEpsilon, 0);
      if (!(norm_frob(E[1][0] - (2.0/(1-x))*I) < 1e-12 && norm_frob(F[1][0] - (3.0/(1-x))*I) < 1e-12))
         throw std::runtime_error("Incorrect off-diagonal source or geometric sum");
   }
}

static void CheckInitialEnvironments(double Amplitude, bool Limited)
{
   // On diagonal matrices T is the average of identity and a cyclic shift.
   // The projected local source excites all 31 nonconstant Fourier modes,
   // so a single 30-direction GMRES cycle cannot reach the tolerance.
   constexpr int N = 32;
   constexpr double Tol = 1e-11;
   SymmetryList Sym("Null:Null");
   QuantumNumber Q(Sym);
   BasisList Site(Sym), Aux(Sym);
   for (int i = 0; i < 3; ++i)
      Site.push_back(Q);
   Aux.push_back(Q);
   Aux.push_back(Q);
   VectorBasis Bond(Sym);
   Bond.push_back(Q, N);
   auto I = MatrixOperator::make_identity(Bond);
   auto Shift = I;
   auto P = I;
   for (int i = 0; i < N; ++i)
   {
      Shift(0,0)(i,i) = 0;
      Shift(0,0)(i,(i+1)%N) = 1;
      P(0,0)(i,i) = i == 0 ? 1 : 0;
   }
   StateComponent A(Site, Bond, Bond);
   A[0] = std::sqrt(0.5) * Shift;
   A[1] = std::sqrt(0.5) * P;
   A[2] = std::sqrt(0.5) * (I - P);
   LinearWavefunction Cell(Sym);
   Cell.push_back(A);

   SimpleOperator H(Site, Site);
   H(1,1) = Amplitude;
   OperatorComponent W(Site, Aux, Aux);
   W(0,0) = SimpleOperator::make_identity(Site);
   W(0,1) = H;
   W(1,1) = SimpleOperator::make_identity(Site);
   BasicTriangularMPO Ham(W);
   MatrixOperator Rho = (1.0/N) * I;
   MatrixOperator Source = (0.5 * Amplitude) * (P - Rho);

   if (Limited)
   {
      // The same projected equation is needed as an intermediate column
      // of H^2. A partial solution would silently contaminate the variance.
      std::vector<KMatrixPolyType> E;
      bool Failed = false;
      try
      {
         SolveMPO_Left(E, Cell, Q, Ham*Ham, I, Rho, false, 2, Tol,
                       DefaultEigenUnityEpsilon, 0, TriangularSolve::ResidualPolicy::WarnOnRoundoff);
      }
      catch (std::runtime_error const& e)
      {
         if (std::string(e.what()).find("did not converge after 30 iterations") == std::string::npos)
            throw;
         Failed = true;
      }
      if (!Failed)
         throw std::runtime_error("Accepted an incomplete intermediate column");
   }
   else if (Amplitude == 1.0)
   {
      // A marked stay has probability p = 1/(2N). The centred Poisson
      // solution (I-shift) X = P-I/N has X(0,0) = (N-1)/(2N). Thus
      // Var(H)/L = p - p^2 + 2 p X(0,0) in the infinite chain.
      std::vector<KMatrixPolyType> E;
      SolveMPO_Left(E, Cell, Q, Ham*Ham, I, Rho, false, 2, Tol);
      auto Moment = ExtractOverlap(E.back()[1.0], Rho);
      double const Mean = 0.5/N;
      double const Variance = (4.0*N-3)/(4*N*N);
      if (!(std::abs(Moment[1]-Variance) < Tol && std::abs(Moment[2]-Mean*Mean) < Tol))
      {
         std::cerr << "Error in linear coefficient of second moment: " << Moment[1]-Variance << '\n';
         throw std::runtime_error("Inaccurate second moment");
      }
   }

   for (bool Rightward : {false, true})
   {
      auto Env = Rightward ? Initial_E(Ham, Bond) : Initial_F(Ham, Bond);
      auto Energy = Rightward ? SolveHamiltonianMPO_Left(Env, Cell, Q, Ham, Rho, Tol)
                              : SolveHamiltonianMPO_Right(Env, Cell, Q, Ham, Rho, Tol);
      auto const& X = Env[Rightward ? 1 : 0];
      auto TX = Rightward ? inject_left(X, Cell) : inject_right(X, Cell);
      double Relative = norm_frob(Source + TX - X) / norm_frob(Source);
      // At the cap the last improving iterate must still be available
      // to start a sweep. The zero starting guess has residual one.
      bool const Good = Limited ? (Relative > Tol && Relative < 0.1) : Relative < 1.01 * Tol;
      if (!(std::abs(Energy / Amplitude - 0.5/N) < Tol && Good))
      {
         std::cerr << (Rightward ? "Left" : "Right") << " energy " << Energy
                   << ", relative residual " << Relative << ", target " << Tol << '\n';
         throw std::runtime_error("Inaccurate Hamiltonian environment");
      }
   }
}

int main(int argc, char** argv)
{
   try
   {
      mp_pheap::InitializeTempPHeap();
      bool const Limited = argc == 2 && std::string(argv[1]) == "limited";
      CheckInitialEnvironments(1.0, Limited);
      // A small Hamiltonian still has a resolvable relative residual.
      if (!Limited)
      {
         CheckMaskedDiagonals();
         CheckInitialEnvironments(0x1p-48, false);
         CheckNonnormalCondition();
         CheckTriangularPrecision();
      }
      pheap::Shutdown();
   }
   catch (std::exception const& e)
   {
      pheap::Cleanup();
      std::cerr << e.what() << '\n';
      return 1;
   }
}
