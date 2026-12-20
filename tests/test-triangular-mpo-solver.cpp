// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "mp-algorithms/triangular_mpo_solver.h"
#include "interface/inittemp.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

void CheckNonnormalCondition();
void CheckTriangularPrecision();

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
