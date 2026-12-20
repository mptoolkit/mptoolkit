// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "mp-algorithms/triangular_mpo_residual.h"
#include "mp-algorithms/triangular_mpo_solver.h"
#include "wavefunction/operator_actions.h"
#include <complex>
#include <limits>
#include <stdexcept>
#include <string>

void CheckTriangularPrecision()
{
   SymmetryList Charge("N:U(1)");
   BasisList Local(QuantumNumber(Charge, "0"));
   Local.push_back(QuantumNumber(Charge, "1"));
   BasicFiniteMPO ChargedId(1);
   ChargedId[0] = OperatorComponent::make_identity(Local);
   if (TriangularSolve::IdentityFactor(ChargedId) != TriangularSolve::WideScalar(1))
      throw std::runtime_error("Rejected identity on a site with multiple charges");

   SymmetryList Sym("Null:Null");
   QuantumNumber Q(Sym);
   BasisList Site(Sym), Aux(Sym);
   for (int i = 0; i < 6; ++i)
      Site.push_back(Q);
   Aux.push_back(Q);
   Aux.push_back(Q);
   SimpleOperator H(Site, Site);
   H(2,4) = H(4,2) = 12.8;
   OperatorComponent W(Site, Aux, Aux);
   W(0,0) = SimpleOperator::make_identity(Site);
   W(0,1) = H;
   W(1,1) = SimpleOperator::make_identity(Site);
   BasicTriangularMPO Ham(W);
   auto const Id = Ham(0,0);
   for (auto Scale : {std::complex<double>(1), std::complex<double>(1 + 0x1p-48),
                      std::complex<double>(0,1)})
   {
      auto Factor = TriangularSolve::IdentityFactor(Scale * Id);
      if (!Factor || *Factor != TriangularSolve::WideScalar(Scale))
         throw std::runtime_error("Lost the scalar factor of a transfer channel");
   }
   if (TriangularSolve::IdentityFactor(Ham(0,1)))
      throw std::runtime_error("Accepted a nonidentity transfer channel");

   if (std::numeric_limits<long double>::digits < 64)
      return;

   VectorBasis Bond(Sym);
   Bond.push_back(Q, 2);
   auto I = MatrixOperator::make_identity(Bond);
   auto X = I;
   X(0,0)(0,0) = X(0,0)(1,1) = 0;
   X(0,0)(0,1) = X(0,0)(1,0) = 1;
   auto Z = I;
   Z(0,0)(1,1) = -1;
   StateComponent A(Site, Bond, Bond);
   A[0] = (31.0/32) * I;
   A[1] = (6.0/32) * I;
   A[2] = (4.0/32) * I;
   A[3] = (3.0/32) * I;
   A[4] = (1.0/32) * X;
   A[5] = (1.0/32) * Z;
   LinearWavefunction Cell(Sym);
   Cell.push_back(A);

   // T(X) = (511/512) X and b = 2 * 12.8 * 4/1024 X. The solution
   // 51.2 X loses precision when subtracting two nearby FP64 entries.
   constexpr double Tol = 1e-14;
   MatrixOperator Rho = 0.5 * I;
   MatrixOperator b = 0.1 * X;
   auto Phase = std::complex<double>(0,1) * Id;
   for (bool Left : {true, false})
   {
      // Compare with the actual FP64 operator in a case without cancellation.
      // The two contractions use opposite complex phases.
      auto Trial = MatrixOperator(X + I);
      auto Ax = Left ? OneMinusTransferLeft_Ortho(Cell, Q, Phase, Cell, I, Rho, true)(Trial)
                     : OneMinusTransferRight_Ortho(Cell, Q, Phase, Cell, I, Rho, true)(Trial);
      auto Wide = TriangularSolve::ExtendedResidual(Cell, Q, Left, Rho, I, b, Trial,
                                                    *TriangularSolve::IdentityFactor(Phase));
      if (!(norm_frob(Wide - (b - Ax)) < 1e-15))
         throw std::runtime_error("Inconsistent projected transfer residual with a phase");

      auto Env = Left ? Initial_E(Ham, Bond) : Initial_F(Ham, Bond);
      if (Left)
         SolveHamiltonianMPO_Left(Env, Cell, Q, Ham, Rho, Tol);
      else
         SolveHamiltonianMPO_Right(Env, Cell, Q, Ham, Rho, Tol);
      auto const& Y = Env[Left ? 1 : 0];
      auto r = TriangularSolve::ExtendedResidual(Cell, Q, Left, Rho, I, b, Y, 1);
      if (!(norm_frob(r) <= Tol * norm_frob(b) &&
            norm_frob(Y - 512.0 * b) <= 2 * Tol * norm_frob(Y)))
         throw std::runtime_error(Left ? "Inaccurate left environment" : "Inaccurate right environment");
   }

   // An incomplete intermediate solve would abort the moment calculation.
   // <H_i^2> = 12.8^2 * 17/1024 and the two tails contribute 2 * 0.1 * 51.2.
   std::vector<KMatrixPolyType> E;
   SolveMPO_Left(E, Cell, Q, Ham*Ham, I, Rho, false, 2, Tol);
   auto Moment = ExtractOverlap(E.back()[1.0], Rho);
   if (!(std::abs(Moment[1] - 12.96) < 1e-11))
      throw std::runtime_error("Inaccurate second moment after refinement");

   // A perturbation of T(X) smaller than an FP64 ulp can disappear in
   // the contraction. With a dyadic source the FP64 residual can even
   // vanish while the stored solution misses the requested tolerance.
   A[3] = (3.0/32 + 0x1p-52) * I;
   Cell.set_front(A);
   H(2,4) = H(4,2) = 16;
   W(0,1) = H;
   BasicTriangularMPO Perturbed(W);
   auto Env = Initial_E(Perturbed, Bond);
   SolveHamiltonianMPO_Left(Env, Cell, Q, Perturbed, Rho, Tol);
   b = 0.125 * X;
   auto r = TriangularSolve::ExtendedResidual(Cell, Q, true, Rho, I, b, Env[1], 1);
   if (!(norm_frob(r) <= Tol * norm_frob(b)))
      throw std::runtime_error("Cancellation masked an inaccurate projected solution");

   // T(S) = (1-2^-12) S and T(U) = 0 for S = X+Z, U = X-Z.
   // b = 0.75 S + 2^-44 U requires x = 3072 S + 2^-44 U. The U
   // component lies between representable values at this scale, so
   // even a perfect wide solve misses 1e-14 once x is stored in FP64.
   A[0] = 0.5 * (X + Z);
   A[1] = (1.0/128) * (X - Z);
   A[2] = (64.0/128) * I;
   A[3] = (63.0/128) * I;
   A[4] = (11.0/128) * I;
   A[5] = (2.0/128) * I;
   Cell.set_front(A);
   SimpleOperator Field(Site, Site);
   Field(0,2) = Field(2,0) = 1.5;
   Field(1,2) = Field(2,1) = 0x1p-37;
   using TriangularSolve::ResidualPolicy;
   auto SolveMoment = [&](ResidualPolicy Policy) {
      W(0,1) = Field;
      BasicTriangularMPO FloorHam(W);
      E.clear();
      try
      {
         SolveMPO_Left(E, Cell, Q, FloorHam*FloorHam, I, Rho, false, 2, Tol,
                       DefaultEigenUnityEpsilon, 0, Policy);
      }
      catch (std::runtime_error const& e)
      {
         if (std::string(e.what()).find("Projected triangular MPO solve did not converge") == std::string::npos)
            throw;
         return false;
      }
      return true;
   };
   if (SolveMoment(ResidualPolicy::Strict))
      throw std::runtime_error("Strict solve accepted an unrepresentable solution");
   if (!SolveMoment(ResidualPolicy::WarnOnRoundoff))
      throw std::runtime_error("Rejected a measurement at the storage precision limit");
   Moment = ExtractOverlap(E.back()[1.0], Rho);
   // On-site contribution 1.5^2 * 0.75, plus 2 <b,x> = 4 * 0.75 * 3072.
   if (!(std::abs(Moment[1] - 9217.6875) < 1e-9))
      throw std::runtime_error("Inaccurate second moment at the storage precision limit");

   // Increase the amplification to 2^16. Now x = 49152 S + 2^-40 U,
   // with a residual floor of 1.21e-12. The absolute ceiling must win
   // even though this is well inside the estimated roundoff allowance.
   A[1] = (1.0/512) * (X - Z);
   A[3] = (255.0/512) * I;
   A[4] = (22.0/512) * I;
   A[5] = (5.0/512) * I;
   Cell.set_front(A);
   Field(1,2) = Field(2,1) = 0x1p-31;
   if (SolveMoment(ResidualPolicy::WarnOnRoundoff))
      throw std::runtime_error("Accepted a residual above the measurement ceiling");
}
