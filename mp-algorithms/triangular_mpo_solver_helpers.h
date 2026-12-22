// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/triangular_mpo_solver_helpers.h
//
// Copyright (C) 2009-2022 Ian McCulloch <ian@qusim.net>
// Copyright (C) 2022-2023 Jesse Osborne <j.osborne@uqconnect.edu.au>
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

#if !defined(MPTOOLKIT_MP_ALGORITHMS_TRIANGULAR_MPO_HELPERS_H)
#define MPTOOLKIT_MP_ALGORITHMS_TRIANGULAR_MPO_HELPERS_H

#include "wavefunction/operator_actions.h"
#include "mp-algorithms/arnoldi.h"
#include "mp-algorithms/gmres.h"
#include "mp-algorithms/triangular_mpo_residual.h"
#include "mp-algorithms/triangular_mpo_solver.h"
#include "common/environment.h"
#include "tensor/tensor_eigen.h"
#include "wavefunction/momentum_operations.h"
#include <type_traits>

// Binomial coefficient
long Binomial(int n, int k);

void CheckTriangularSolve(int Status, int Iter, double Achieved, double Target,
                          int Verbose, bool Projected, bool AllowIncomplete, double RoundoffLimit = 0);

template <typename Func>
MatrixOperator
LinearSolve(Func F, MatrixOperator const& Rhs, double Tol = 1E-14, int Verbose = 0)
{
   MatrixOperator Guess = MakeRandomMatrixOperator(Rhs.Basis1(), Rhs.Basis2(), Rhs.TransformsAs());
   LinearSolve(Guess, F, Rhs, Tol, Verbose);
   return Guess;
}

template <typename Func>
void
LinearSolve(MatrixOperator& x, Func F, MatrixOperator const& Rhs, double Tol = 1E-14, int Verbose = 0)
{
   int Iter = getenv_or_default("MP_GMRES_MAXITER", 10000);
   double Achieved = Tol;
   int const Ret = GmResRefine(x, F, Rhs, 30, Iter, Achieved, LinearAlgebra::Identity<MatrixOperator>(), Verbose);
   CheckTriangularSolve(Ret, Iter, Achieved, Tol, Verbose, false, false);
}

// Re-evaluate the stored iterate before spending any more Arnoldi steps.
// Keep the source, iterates and correction solves in double precision.
template <typename Func>
void
RefineIdentityTransfer(MatrixOperator& x, MatrixOperator const& Weight, MatrixOperator const& Unit,
                       Func const& F, MatrixOperator const& b, int MaxIter, double Tol, int Verbose,
                       int& Iter, double& Achieved, TriangularSolve::WideScalar Factor)
{
   constexpr bool Left = std::is_same_v<Func, OneMinusTransferLeft_Ortho>;
   auto Defect = [&](MatrixOperator const& y) {
      return TriangularSolve::ExtendedResidual(F.Psi1_, F.QShift_, Left, Weight, Unit, b, y, Factor);
   };
   double const Scale = norm_frob(b);
   if (!(Scale > 0))
      return;
   int const Start = Iter;
   double const Original = Achieved;
   auto r = Defect(x);
   Achieved = norm_frob(r) / Scale;
   double const First = Achieved;
   int Accepted = 0;

   // Bound the cost of dense extended-precision contractions. Each extra
   // cycle uses at most one restart and respects the remaining step budget.
   while (Accepted < 2 && Iter < MaxIter && std::isfinite(Achieved) && Achieved > Tol)
   {
      double const Norm = norm_frob(r);
      if (!(Norm > 0 && std::isfinite(1.0 / Norm)))
         break;
      MatrixOperator rhs = (1.0 / Norm) * r;
      MatrixOperator delta(x.Basis1(), x.Basis2(), x.TransformsAs());
      int Steps = std::min(30, MaxIter - Iter);
      double InnerTol = std::min(0.25, 0.5 * Tol / Achieved);
      GmResRefineOrtho(delta, Weight, Unit, F, 1., rhs, 30, Steps, InnerTol,
                       LinearAlgebra::Identity<MatrixOperator>());
      Iter += Steps;
      if (Steps == 0 || !std::isfinite(InnerTol))
         break;
      MatrixOperator next = x + Norm * delta;
      next -= inner_prod(Weight, next) * Unit;
      next -= inner_prod(Weight, next) * Unit;
      auto defect = Defect(next);
      double const Relative = norm_frob(defect) / Scale;
      if (!(Relative < Achieved))
         break;
      x = std::move(next);
      r = std::move(defect);
      Achieved = Relative;
      ++Accepted;
   }
   if (Verbose > 0)
      std::cerr << "Extended GMRES residual: FP64=" << Original << ", extended=" << First
                << ", final=" << Achieved << ", corrections=" << Accepted
                << ", extra iterations=" << Iter - Start << '\n';
}

template <typename Func>
void
LinearSolveOrtho(MatrixOperator& x, MatrixOperator const& OrthoLeft, MatrixOperator const& OrthoRight,
                 Func F, double Fcond, MatrixOperator const& Rhs, double Tol = 1E-14, int Verbose = 0,
                 bool AllowIncomplete = false,
                 TriangularSolve::ResidualPolicy Policy = TriangularSolve::ResidualPolicy::Strict)
{
   int const MaxIter = getenv_or_default("MP_GMRES_MAXITER", 10000);
   int Iter = MaxIter;
   double Achieved = Tol;
   GmResDiagnostics Info;
   int Ret = GmResRefineOrtho(x, OrthoLeft, OrthoRight, F, Fcond, Rhs, 30, Iter, Achieved,
                              LinearAlgebra::Identity<MatrixOperator>(), Verbose, &Info);
   double RoundoffLimit = 0;
   if constexpr (std::is_same_v<Func, OneMinusTransferLeft_Ortho> ||
                 std::is_same_v<Func, OneMinusTransferRight_Ortho>)
   {
      // Even apparent convergence can be spurious when x and T(x)
      // nearly cancel. Verify before deciding whether to warn.
      constexpr bool Wider = std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits;
      double constexpr Eps = std::numeric_limits<double>::epsilon();
      if (Fcond == 1 && Iter > 0 && &F.Psi1_ == &F.Psi2_ && F.Orthogonalize_ && is_scalar(x.TransformsAs()) &&
          ((Info.Stagnated && Iter < MaxIter) ||
           (Wider && Ret == 0 && 2 * Eps * norm_frob(x) >= Tol * norm_frob(Rhs))))
      {
         if (auto Factor = TriangularSolve::IdentityFactor(F.Op_))
         {
            if constexpr (Wider)
            {
               RefineIdentityTransfer(x, OrthoLeft, OrthoRight, F, Rhs, MaxIter, Tol, Verbose, Iter, Achieved, *Factor);
               Ret = Achieved <= Tol ? 0 : 1;
            }
            // Rounding the stored x perturbs (1-T)x on the scale of eps ||x||.
            // This is a source-specific estimate, not a bound on forward error.
            // Never excuse an iteration cap, even during refinement.
            if (Ret != 0 && Iter < MaxIter && Policy == TriangularSolve::ResidualPolicy::WarnOnRoundoff)
            {
               double const Scale = 4 * Eps * norm_frob(x) / norm_frob(Rhs);
               if (std::isfinite(Scale))
                  RoundoffLimit = std::min(Scale, TriangularSolve::MeasurementResidualLimit);
            }
         }
      }
   }
   if (Verbose > 1 && std::isfinite(Info.Smallest) && norm_frob(Rhs) > 0)
      std::cerr << "GMRES sampled condition=" << Info.SampledCondition()
                << ", sigma_min=" << Info.Smallest << ", sigma_max=" << Info.Largest
                << ", ||x||/||b||=" << norm_frob(x) / norm_frob(Rhs) << '\n';
   CheckTriangularSolve(Ret, Iter, Achieved * Fcond, Tol * Fcond, Verbose, true, AllowIncomplete, RoundoffLimit);
}


// Calculate the (complex) eigenvalue that is closest to 1.0
// using Arnoldi.
// **DEPRECATED**
template <typename T>
std::complex<double>
FindClosestUnitEigenvalue(MatrixOperator& M, T Func, double tol, int Verbose)
{
   int Iterations = 20;
   double Tol = tol;
   std::complex<double> EtaL;
   EtaL = LinearSolvers::Arnoldi(M, Func, Iterations, Tol, LinearSolvers::LargestMagnitude, false, Verbose);
   while (Iterations == 20)
   {
      Tol = tol;
      EtaL = LinearSolvers::Arnoldi(M, Func, Iterations, Tol, LinearSolvers::LargestMagnitude, false, Verbose);
   }
   return EtaL;
}


// Given a matrix polynomial C, extract the components proportional to the
// UnitMatrixLeft into a c-number polynomial
ComplexPolyType
FindParallelParts(MatrixPolyType& C, MatrixOperator const& Identity, MatrixOperator const& Rho, int MaxDegree);

// Update the components of the E polynomial, given CParallel
ComplexPolyType
UpdateParallelParts(ComplexPolyType const& CParallel, std::complex<double> MomentumFactor = 1.0);

// Extract the parallel parts of C, and return the corresponding E
ComplexPolyType
DecomposeParallelParts(MatrixPolyType& C,
                       MatrixOperator const& Identity,
                       MatrixOperator const& Rho, double UnityEpsilon, int Degree);

// Extract the parallel parts of C, and return the corresponding E, with momentum.
// The Identity and Rho matrices can be any left/right eigenpair.
KComplexPolyType
DecomposeParallelPartsWithMomentum(KMatrixPolyType& C,
                                   std::complex<double> Factor,
                                   MatrixOperator const& Identity,
                                   MatrixOperator const& Rho, double UnityEpsilon, int Degree);

// Decompose the perpendicular parts at momentum K
// The Identity and Rho matrices can be any left/right eigenpair.
MatrixPolyType
DecomposePerpendicularPartsLeft(MatrixPolyType const& C, std::complex<double> K,
                               BasicFiniteMPO const& Diag,
                               MatrixOperator const& UnitMatrixLeft,
                               MatrixOperator const& UnitMatrixRight,
                               LinearWavefunction const& Psi1,
                               LinearWavefunction const& Psi2,
                               QuantumNumber const& QShift,
                               double TCond,
                               bool HasEigenvalue1,
                               double Tol,
                               int Verbose, bool AllowIncomplete = false,
                               TriangularSolve::ResidualPolicy Policy = TriangularSolve::ResidualPolicy::Strict);

KMatrixPolyType
DecomposePerpendicularPartsLeft(KMatrixPolyType const& C,
                                BasicFiniteMPO const& Diag,
                                MatrixOperator const& UnitMatrixLeft,
                                MatrixOperator const& UnitMatrixRight,
                                LinearWavefunction const& Psi1,
                                LinearWavefunction const& Psi2,
                                QuantumNumber const& QShift,
                                double TCond,
                                bool HasEigenvalue1,
                                double Tol,
                                int Verbose,
                                TriangularSolve::ResidualPolicy Policy = TriangularSolve::ResidualPolicy::Strict);

// Decompose components perpendicular to the identity, in the right basis.
// Identity and Rho can be any right/left eigenpair
MatrixPolyType
DecomposePerpendicularPartsRight(MatrixPolyType const& C, std::complex<double> K,
                                 BasicFiniteMPO const& Diag,
                                 MatrixOperator const& Identity,
                                 MatrixOperator const& Rho,
                                 LinearWavefunction const& Psi1,
                                 LinearWavefunction const& Psi2,
                                 QuantumNumber const& QShift,
                                 double TCond,
                                 bool HasEigenvalue1,
                                 double Tol,
                                 int Verbose, bool AllowIncomplete = false);

KMatrixPolyType
DecomposePerpendicularPartsRight(KMatrixPolyType const& C,
                                 BasicFiniteMPO const& Diag,
                                 MatrixOperator const& UnitMatrixLeft,
                                 MatrixOperator const& UnitMatrixRight,
                                 LinearWavefunction const& Psi1,
                                 LinearWavefunction const& Psi2,
                                 QuantumNumber const& QShift,
                                 double TCond,
                                 bool HasEigenvalue1,
                                 double Tol,
                                 int Verbose);

namespace TriangularSolve
{
   // A mask for column or row i can only contain an i -> i path if i
   // survives at both ends of the cell. Otherwise classify the empty MPO
   // as zero without copying and projecting Op. Other paths still feed C.
   inline BasicFiniteMPO MaskedDiagonal(BasicTriangularMPO const& Op, int i, MPOMaskType const& Mask)
   {
      if (!Mask.front()[i] || !Mask.back()[i])
         return {};
      return Op(i, i);
   }
}

// Solve the components for the case where the diagonal operator is zero
KMatrixPolyType
SolveZeroDiagonal(KMatrixPolyType const& C);

// Solve components for the case where the diagonal operator is zero, at momentum K
MatrixPolyType
SolveZeroDiagonal(MatrixPolyType const& C, std::complex<double> K = 1.0);


struct SubProductLeftProject
{
   typedef MatrixOperator result_type;
   typedef MatrixOperator argument_type;

   SubProductLeftProject(LinearWavefunction const& Psi_, QuantumNumber const& QShift_,
                         MatrixOperator const& Proj_, MatrixOperator const& Ident_)
      : Psi(Psi_), QShift(QShift_), Proj(Proj_),
        Ident(Ident_)
   {
   }

   MatrixOperator operator()(MatrixOperator const& In) const
   {
      MatrixOperator Result = In; //delta_shift(In, QShift);
      for (LinearWavefunction::const_iterator I = Psi.begin(); I != Psi.end(); ++I)
       {
          Result = operator_prod(herm(*I), Result, *I);
       }
      Result = In - delta_shift(Result, QShift);
      //Result = 0.5 * (Result + adjoint(Result));
      Result -= inner_prod(Proj, Result) * Ident;
      return Result;
   }

   LinearWavefunction const& Psi;
   QuantumNumber QShift;
   MatrixOperator Proj;
   MatrixOperator Ident;
};

struct SubProductRightProject
{
   typedef MatrixOperator result_type;
   typedef MatrixOperator argument_type;

   SubProductRightProject(LinearWavefunction const& Psi_, QuantumNumber const& QShift_,
                          MatrixOperator const& Proj_, MatrixOperator const& Ident_)
      : Psi(Psi_), QShift(QShift_), Proj(Proj_), Ident(Ident_)
   {
   }

   MatrixOperator operator()(MatrixOperator const& In) const
   {
      MatrixOperator Result = In;
      LinearWavefunction::const_iterator I = Psi.end();
      while (I != Psi.begin())
      {
         --I;
         Result = operator_prod(*I, Result, herm(*I));
      }
      Result = delta_shift(Result, adjoint(QShift));
      Result = In - Result;
      //Result = 0.5 * (Result + adjoint(Result));
      Result -= inner_prod(Proj, Result) * Ident;
      return Result;
   }

   LinearWavefunction const& Psi;
   QuantumNumber QShift;
   MatrixOperator const& Proj;
   MatrixOperator const& Ident;
};

#endif
