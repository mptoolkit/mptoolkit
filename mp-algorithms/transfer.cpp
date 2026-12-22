// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/transfer.cpp
//
// Copyright (C) 2015-2024 Ian McCulloch <ian@qusim.net>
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

#include "transfer.h"
#include "mps/packunpack.h"
#include "mp-algorithms/arnoldi.h"
#include "common/statistics.h"
#include "wavefunction/operator_actions.h"
#include "linearalgebra/arpack_wrapper.h"
#include <limits>
#include <optional>
#include <stdexcept>

// utility functions

typedef std::complex<double> complex;

void swap_vectors(int n, std::complex<double>* x, std::complex<double>* y)
{
   std::vector<std::complex<double>> Temp(x, x+n);
   LinearAlgebra::fast_copy(y, y+n, x);
   LinearAlgebra::fast_copy(&Temp[0], &Temp[0]+n, y);
}

void
MatchEigenvectors(int n,
                  LinearAlgebra::Vector<std::complex<double>>& LeftValues,
                  std::vector<std::complex<double>>& LeftVectors,
                  LinearAlgebra::Vector<std::complex<double>>& RightValues,
                  std::vector<std::complex<double>>& RightVectors, double tol, bool IgnoreFinalMismatch)
{
   CHECK_EQUAL(LeftValues.size(), RightValues.size());

   for (unsigned i = 0; i < LeftValues.size(); ++i)
   {
      // find the right eigenvalue closest to LeftValues[i]
      unsigned Pos = i;
      double Dist = norm_frob(LeftValues[i] - RightValues[Pos]);
      for (unsigned j = i+1; j < RightValues.size(); ++j)
      {
         double jDist = norm_frob(LeftValues[i] - RightValues[j]);
         if (jDist < Dist)
         {
            Pos = j;
            Dist = jDist;
         }
      }
      if (Dist > tol && (i < LeftValues.size()-1 || !IgnoreFinalMismatch))
         std::cerr << "MatchEigenvalues: warning: left & right eigenvalues differ by > tol.  Left="
                   << LeftValues[i] << ", Right=" << RightValues[Pos] << ", delta=" << Dist << '\n';
      std::swap(RightValues[i], RightValues[Pos]);
      swap_vectors(n, &RightVectors[n*i], &RightVectors[n*Pos]);
   }
}

template <typename Func>
struct PackApplyFunc
{
   PackApplyFunc(PackStateComponent const& Pack_, Func f_) : Pack(Pack_), f(f_) {}

   void operator()(std::complex<double> const* In, std::complex<double>* Out) const
   {
      StateComponent x = Pack.unpack(In);
      x = f(x);
      Pack.pack(x, Out);
   }
   PackStateComponent const& Pack;
   Func f;
};

template <typename Func>
PackApplyFunc<Func>
MakePackApplyFunc(PackStateComponent const& Pack_, Func f_)
{
   return PackApplyFunc<Func>(Pack_, f_);
}

template <typename Func>
struct PackApplyFuncMatrix
{
   PackApplyFuncMatrix(PackMatrixOperator const& Pack_, Func f_) : Pack(Pack_), f(f_) {}

   void operator()(std::complex<double> const* In, std::complex<double>* Out) const
   {
      MatrixOperator x = Pack.unpack(In);
      x = f(x);
      Pack.pack(x, Out);
   }
   PackMatrixOperator const& Pack;
   Func f;
};

template <typename Func>
PackApplyFuncMatrix<Func>
MakePackApplyFunc(PackMatrixOperator const& Pack_, Func f_)
{
   return PackApplyFuncMatrix<Func>(Pack_, f_);
}

namespace
{
// A positive iteration limit makes an optional solve recoverable. Keep
// the usual ARPACK limit for both the seeded solve and any tight retry.
constexpr int TryMaxIterations = 10000;

template <typename Multiply>
std::tuple<complex, MatrixOperator>
solve_transfer_vector(PackStateComponent const& Pack, Multiply const& Mult,
                      MatrixOperator const* InitialGuess, double tol, int Verbose,
                      int TryIterations = 0)
{
   std::vector<complex> Initial;
   if (InitialGuess)
   {
      Initial.resize(Pack.size());
      PackMatrixOperator(*InitialGuess).pack(*InitialGuess, Initial.data());
   }

   std::vector<complex> OutVec;
   auto const Eigen = LinearAlgebra::DiagonalizeARPACK(
      MakePackApplyFunc(Pack, Mult), Pack.size(), 1, LinearAlgebra::WhichEigenvalues::LargestMagnitude,
      InitialGuess ? Initial.data() : nullptr, tol, &OutVec, 0, false, Verbose, TryIterations);
   if (Eigen.size() == 0)
      return {};

   StateComponent const Vector = Pack.unpack(OutVec.data());
   return std::make_tuple(Eigen[0], Vector[0]);
}

std::tuple<complex, MatrixOperator>
solve_left_transfer(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2,
                    QuantumNumber const& QShift, ProductMPO const& StringOp,
                    MatrixOperator const* InitialGuess, double tol, int Verbose, int TryIterations = 0)
{
   CHECK_EQUAL(Psi1.size(), Psi2.size());
   CHECK_EQUAL(Psi1.size() % StringOp.size(), 0);
   PackStateComponent Pack(StringOp.Basis1(), Psi1.Basis1(), Psi2.Basis1());
   LeftMultiplyOperator Mult(Psi1, QShift, StringOp, Psi2, QShift, Psi1.size(), Verbose-1);
   return solve_transfer_vector(Pack, Mult, InitialGuess, tol, Verbose, TryIterations);
}
}

std::tuple<std::complex<double>, MatrixOperator>
get_left_transfer_eigenvector(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, ProductMPO const& StringOp, double tol, int Verbose)
{
   return solve_left_transfer(Psi1, Psi2, QShift, StringOp, nullptr, tol, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator>
get_left_transfer_eigenvector(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, ProductMPO const& StringOp, MatrixOperator InitialGuess, double tol, int Verbose)
{
   return solve_left_transfer(Psi1, Psi2, QShift, StringOp, &InitialGuess, tol, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator>
get_left_transfer_eigenvector(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, double tol, int Verbose)
{
   QuantumNumbers::QuantumNumber q(Psi1.GetSymmetryList());
   return get_left_transfer_eigenvector(Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1), q), tol, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator>
get_left_transfer_eigenvector(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, MatrixOperator InitialGuess, double tol, int Verbose)
{
   return get_left_transfer_eigenvector(Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1), InitialGuess.TransformsAs()), InitialGuess, tol, Verbose);
}

std::tuple<std::vector<std::complex<double>>, std::vector<MatrixOperator>>
get_left_transfer_eigenvectors(int N, LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, ProductMPO const& StringOp, double tol, int Verbose)
{
   int ncv = 0;
   CHECK_EQUAL(Psi1.size(), Psi2.size());
   CHECK_EQUAL(Psi1.size() % StringOp.size(), 0);
   PackStateComponent Pack(StringOp.Basis1(), Psi1.Basis1(), Psi2.Basis1());
   int n = Pack.size();
   int NumEigen = N;

   std::vector<std::complex<double>> OutVec;
      LinearAlgebra::Vector<std::complex<double>> LeftEigen =
         LinearAlgebra::DiagonalizeARPACK(MakePackApplyFunc(Pack, LeftMultiplyOperator(Psi1, QShift, StringOp, Psi2, QShift,
            Psi1.size(), Verbose-1)), n, NumEigen, nullptr, tol, &OutVec, ncv, false, Verbose);

   std::vector<MatrixOperator> LeftVectors(N);
   for (int i = 0; i < N; ++i)
   {
      StateComponent C = Pack.unpack(&(OutVec[n*i]));
      LeftVectors[i] = C[0];
   }
   std::vector<std::complex<double>> Eigen(LeftEigen.begin(), LeftEigen.end());
   return std::make_tuple(Eigen, LeftVectors);

}

std::tuple<std::vector<std::complex<double>>, std::vector<MatrixOperator>>
get_left_transfer_eigenvectors(int N, LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, ProductMPO const& StringOp, MatrixOperator InitialGuess, double tol, int Verbose)
{
   int ncv = 0;
   CHECK_EQUAL(InitialGuess.Basis1(), Psi1.Basis1());
   CHECK_EQUAL(InitialGuess.Basis2(), Psi2.Basis1());
   CHECK_EQUAL(InitialGuess.TransformsAs(), StringOp.Basis1()[0]);
   CHECK_EQUAL(Psi1.size(), Psi2.size());
   CHECK_EQUAL(Psi1.size() % StringOp.size(), 0);
   PackStateComponent Pack(StringOp.Basis1(), Psi1.Basis1(), Psi2.Basis1());
   int n = Pack.size();
   int NumEigen = N;
   std::vector<std::complex<double>> Initial(n);
   PackMatrixOperator(InitialGuess).pack(InitialGuess, Initial.data());

   std::vector<std::complex<double>> OutVec;
      LinearAlgebra::Vector<std::complex<double>> LeftEigen =
         LinearAlgebra::DiagonalizeARPACK(MakePackApplyFunc(Pack, LeftMultiplyOperator(Psi1, QShift, StringOp, Psi2, QShift,
            Psi1.size(), Verbose-1)), n, NumEigen, Initial.data(), tol, &OutVec, ncv, false, Verbose);

   std::vector<MatrixOperator> LeftVectors(N);
   for (int i = 0; i < N; ++i)
   {
      StateComponent C = Pack.unpack(&(OutVec[n*i]));
      LeftVectors[i] = C[0];
   }
   std::vector<std::complex<double>> Eigen(LeftEigen.begin(), LeftEigen.end());
   return std::make_tuple(Eigen, LeftVectors);

}

std::tuple<std::vector<std::complex<double>>, std::vector<MatrixOperator>>
get_left_transfer_eigenvectors(int N, LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, double tol, int Verbose)
{
   return get_left_transfer_eigenvectors(N, Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1)), tol, Verbose);
}

std::tuple<std::vector<std::complex<double>>, std::vector<MatrixOperator>>
get_left_transfer_eigenvectors(int N, LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, MatrixOperator InitialGuess, double tol, int Verbose)
{
   return get_left_transfer_eigenvectors(N, Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1), InitialGuess.TransformsAs()), InitialGuess, tol, Verbose);
}


//
// right
//

namespace
{
std::tuple<complex, MatrixOperator>
solve_right_transfer(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2,
                     QuantumNumber const& QShift, ProductMPO const& StringOp,
                     MatrixOperator const* InitialGuess, double tol, int Verbose, int TryIterations = 0)
{
   CHECK_EQUAL(Psi1.size(), Psi2.size());
   CHECK_EQUAL(Psi1.size() % StringOp.size(), 0);
   PackStateComponent Pack(StringOp.Basis1(), Psi1.Basis2(), Psi2.Basis2());
   RightMultiplyOperator Mult(Psi1, QShift, StringOp, Psi2, QShift, Psi1.size(), Verbose-1);
   return solve_transfer_vector(Pack, Mult, InitialGuess, tol, Verbose, TryIterations);
}
}

std::tuple<std::complex<double>, MatrixOperator>
get_right_transfer_eigenvector(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, ProductMPO const& StringOp, MatrixOperator InitialGuess, double tol, int Verbose)
{
   return solve_right_transfer(Psi1, Psi2, QShift, StringOp, &InitialGuess, tol, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator>
get_right_transfer_eigenvector(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, ProductMPO const& StringOp, double tol, int Verbose)
{
   return solve_right_transfer(Psi1, Psi2, QShift, StringOp, nullptr, tol, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator>
get_right_transfer_eigenvector(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, double tol, int Verbose)
{
   return get_right_transfer_eigenvector(Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1)), tol, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator>
get_right_transfer_eigenvector(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, MatrixOperator InitialGuess, double tol, int Verbose)
{
   return get_right_transfer_eigenvector(Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1), InitialGuess.TransformsAs()), InitialGuess, tol, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator, MatrixOperator>
get_transfer_eigenpair(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift,
                       ProductMPO const& StringOp, double tol, int Verbose)
{
   std::complex<double> eLeft, eRight;
   MatrixOperator Left, Right;
   std::tie(eLeft, Left) = get_left_transfer_eigenvector(Psi1, Psi2, QShift, StringOp, tol, Verbose);
   std::tie(eRight, Right) = get_right_transfer_eigenvector(Psi1, Psi2, QShift, StringOp, tol, Verbose);
   CHECK(norm_frob(eLeft-conj(eRight)) < 1E-10)(eLeft)(eRight);
   // normalize
   Right *= 1.0 / norm_frob(Right);
   Left *= 1.0 / inner_prod(delta_shift(Right, QShift), Left);
   return std::make_tuple(eLeft, Left, Right);
}

std::tuple<std::complex<double>, MatrixOperator, MatrixOperator>
get_transfer_eigenpair(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, QuantumNumber const& q, double tol, int Verbose)
{
   return get_transfer_eigenpair(Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1), q), tol, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator, MatrixOperator>
get_transfer_eigenpair(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift, double tol, int Verbose)
{
   return get_transfer_eigenpair(Psi1, Psi2, QShift, QuantumNumbers::QuantumNumber(Psi1.GetSymmetryList()), tol, Verbose);
}

namespace
{
// Test the angle before dividing, independently of the scale of either
// matrix. A small denominator can amplify even roundoff-sized errors.
bool usable_pairing(MatrixOperator const& U, MatrixOperator const& V, complex Overlap)
{
   double const Scale = norm_frob(U) * norm_frob(V);
   return Scale > 0 && std::isfinite(Scale) && std::isfinite(std::abs(Overlap))
      && std::abs(Overlap) > std::sqrt(std::numeric_limits<double>::epsilon()) * Scale;
}

// For T(X) = lambda X, T^dagger(Y) = conj(lambda) Y and U = X + dX,
// V = Y + dY, subtracting lambda leaves only
// <dY, (T - lambda) dX> / <V, U>. All matrices must be at the same cut.
std::optional<complex>
transfer_quotient(MatrixOperator const& U, MatrixOperator const& TU, MatrixOperator const& V)
{
   auto const Overlap = inner_prod(V, U);
   if (!usable_pairing(U, V, Overlap))
      return std::nullopt;
   complex const Value = inner_prod(V, TU) / Overlap;
   if (!std::isfinite(std::abs(Value)))
      return std::nullopt;
   return Value;
}

constexpr double RetryTol = 1E-14;
constexpr double MatchTol = 1E-10;

// Keep the left solution and its transfer product for either an overlap
// estimate or a converged pair. The ARPACK wrapper returns no product.
struct OrdinaryTransfer
{
   OrdinaryTransfer(InfiniteWavefunctionLeft const& Psi1, InfiniteWavefunctionLeft const& Psi2,
                    QuantumNumber const& q)
      : Shift(Psi1.qshift()), Identity(ProductMPO::make_identity(ExtractLocalBasis(Psi1), q))
   {
      CHECK_EQUAL(Shift, Psi2.qshift());
      std::tie(A, DA) = get_left_canonical(Psi1);
      std::tie(B, DB) = get_left_canonical(Psi2);
   }

   bool solve_left(double tol, int Verbose, int TryIterations = 0)
   {
      auto [Eigen, Vector] = solve_left_transfer(A, B, Shift, Identity, nullptr, tol, Verbose, TryIterations);
      if (Vector.is_null())
         return false;
      eLeft = Eigen;
      Left = std::move(Vector);
      // Move the left eigenmatrix to Basis2, the cut used by the right solve.
      U = delta_shift(Left, adjoint(Shift));
      TU = inject_left(Left, A, B);
      Seed = DA * U * DB;
      return true;
   }

   std::optional<complex> check_pair(complex eRight, MatrixOperator const& Right, double tol) const
   {
      // Keep the conjugate-mode test independent of the Arnoldi tolerance.
      if (Right.is_null() || !(std::abs(eLeft - std::conj(eRight)) < MatchTol))
         return std::nullopt;
      // An accurate quotient alone does not certify either eigenmatrix.
      // Allow for roundoff in reapplying T and using a common eigenvalue.
      double const ResidualTol = std::max(1E-12, 10 * tol);
      auto const Value = transfer_quotient(U, TU, Right);
      if (!Value || !(norm_frob(TU - *Value * U) <= ResidualTol * norm_frob(U)))
         return std::nullopt;
      MatrixOperator const TV = delta_shift(inject_right(Right, A, B), adjoint(Shift));
      if (!(norm_frob(TV - std::conj(*Value) * Right) <= ResidualTol * norm_frob(Right)))
         return std::nullopt;
      return Value;
   }

   std::optional<complex> try_seeded(MatrixOperator& Right, double tol, int Verbose) const
   {
      if (!usable_pairing(U, Seed, inner_prod(Seed, U)))
         return std::nullopt;
      // A supplied residual can miss the desired mode or lie in the null space.
      complex eRight;
      std::tie(eRight, Right) = solve_right_transfer(A, B, Shift, Identity, &Seed, tol, Verbose, TryMaxIterations);
      return check_pair(eRight, Right, tol);
   }

   QuantumNumber Shift;
   ProductMPO Identity;
   LinearWavefunction A, B;
   RealDiagonalOperator DA, DB;
   complex eLeft;
   MatrixOperator Left, U, TU, Seed;
};
}

std::complex<double>
get_transfer_overlap(InfiniteWavefunctionLeft const& Psi1, InfiniteWavefunctionLeft const& Psi2,
                     QuantumNumber const& q, double tol, int Verbose)
{
   OrdinaryTransfer T(Psi1, Psi2, q);
   double SolveTol = tol;
   T.solve_left(SolveTol, Verbose);
   for (;;)
   {
      auto const Value = transfer_quotient(T.U, T.TU, T.Seed);
      if (!Value || std::abs(T.eLeft) < std::sqrt(std::numeric_limits<double>::epsilon()))
         return T.eLeft;
      // Reapplying T introduces roundoff even for a converged matrix.
      // Use the default solve accuracy as a floor on the relative test.
      double const Correction = std::abs(*Value - T.eLeft);
      if (Correction <= std::max(tol, RetryTol) * std::abs(T.eLeft))
         return *Value;

      // When the discrepancy is small enough for the mode-matching test,
      // try the seeded adjoint before rerunning the left solve. A cluster
      // may give a tiny residual even for a poorly resolved eigenvalue.
      if (Correction < MatchTol)
      {
         if (Verbose)
            std::cerr << "Checking mixed transfer with the adjoint eigenmatrix\n";
         MatrixOperator Right;
         if (auto Refined = T.try_seeded(Right, SolveTol, Verbose))
            return *Refined;
      }
      if (!(SolveTol > RetryTol))
         return T.eLeft;
      SolveTol = RetryTol;
      if (Verbose)
         std::cerr << "Retrying mixed transfer at tolerance " << SolveTol << '\n';
      if (!T.solve_left(SolveTol, Verbose, TryMaxIterations))
         return T.eLeft;
   }
}

std::tuple<std::complex<double>, MatrixOperator, MatrixOperator>
get_transfer_eigenpair(InfiniteWavefunctionLeft const& Psi1, InfiniteWavefunctionLeft const& Psi2,
                       QuantumNumber const& q, double tol, int Verbose)
{
   OrdinaryTransfer T(Psi1, Psi2, q);
   for (;;)
   {
      T.solve_left(tol, Verbose);
      MatrixOperator Right;
      auto Value = T.try_seeded(Right, tol, Verbose);
      if (!Value)
      {
         complex eRight;
         std::tie(eRight, Right) = get_right_transfer_eigenvector(T.A, T.B, T.Shift, T.Identity, tol, Verbose);
         Value = T.check_pair(eRight, Right, tol);
      }
      if (Value)
      {
         Right *= 1.0 / norm_frob(Right);
         T.Left *= 1.0 / inner_prod(Right, T.U);
         return std::make_tuple(*Value, T.Left, Right);
      }
      if (!(tol > RetryTol))
         throw std::runtime_error("Could not match mixed transfer eigenvectors with small residuals");
      tol = RetryTol;
   }
}

std::tuple<std::complex<double>, MatrixOperator, MatrixOperator>
get_transfer_unit_eigenpair(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift,
                            ProductMPO const& StringOp, double tol, double UnityEpsilon, int Verbose)
{
   std::complex<double> eLeft, eRight;
   MatrixOperator Left, Right;

   std::tie(eLeft, Left) = get_left_transfer_eigenvector(Psi1, Psi2, QShift, StringOp, tol, Verbose);

   // If the norm of the left eigenvalue is less than one, return early.
   if (std::abs(std::abs(eLeft) - 1.0) > UnityEpsilon)
      return std::make_tuple(eLeft, MatrixOperator(), MatrixOperator());

   std::tie(eRight, Right) = get_right_transfer_eigenvector(Psi1, Psi2, QShift, StringOp, tol, Verbose);

   CHECK(norm_frob(eLeft-conj(eRight)) < 1E-10)(eLeft)(eRight);
   // normalize
   Right *= 1.0 / norm_frob(Right);
   Left *= 1.0 / inner_prod(delta_shift(Right, QShift), Left);
   return std::make_tuple(eLeft, Left, Right);
}

std::tuple<std::complex<double>, MatrixOperator, MatrixOperator>
get_transfer_unit_eigenpair(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift,
                            QuantumNumber const& q, double tol, double UnityEpsilon, int Verbose)
{
   return get_transfer_unit_eigenpair(Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1), q), tol, UnityEpsilon, Verbose);
}

std::tuple<std::complex<double>, MatrixOperator, MatrixOperator>
get_transfer_unit_eigenpair(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2, QuantumNumber const& QShift,
                            double tol, double UnityEpsilon, int Verbose)
{
   return get_transfer_unit_eigenpair(Psi1, Psi2, QShift, QuantumNumbers::QuantumNumber(Psi1.GetSymmetryList()), tol, UnityEpsilon, Verbose);
}

LinearAlgebra::Vector<std::complex<double>>
get_transfer_spectrum(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2,
                    QuantumNumber const& QShift,
                    ProductMPO const& StringOp,
                    int NumEigen,
                    LinearAlgebra::Vector<MatrixOperator>* LeftVectors,
                    LinearAlgebra::Vector<MatrixOperator>* RightVectors,
                    double tol, int ncv, int Verbose)
{
   CHECK_EQUAL(Psi1.size(), Psi2.size());
   CHECK_EQUAL(Psi1.size() % StringOp.size(), 0);
   PackStateComponent PackL(StringOp.Basis1(), Psi1.Basis1(), Psi2.Basis1());
   PackStateComponent PackR(StringOp.Basis1(), Psi1.Basis2(), Psi2.Basis2());
   std::size_t n = PackL.size();

   if (Verbose >= 1)
   {
      std::cerr << "Calculating left eigenvalues\n";
   }

   // There is a problem here matching eigenvalues between the left and the right eigenvalues in the case
   // where the last eigenvalue is one of a complex conjugate pair. In that case, it is not uncommon that the final
   // left eigenvalue is the conjugate pair of the final right eigenvalue, and we get a warning that the eigenvalues
   // don't match.  The fix for this is to calculate n+1 eigenvalues, and throw the last one away at the end.
   std::vector<std::complex<double>> LeftVec;
   std::vector<std::complex<double>>* OutVecL
      = LeftVectors ? &LeftVec : NULL;
   LinearAlgebra::Vector<std::complex<double>>  LeftEigen =
   LinearAlgebra::DiagonalizeARPACK(MakePackApplyFunc(PackL, LeftMultiplyOperator(Psi1, QShift, StringOp, Psi2, QShift,
      Psi1.size(), Verbose-1)), n, NumEigen+1, nullptr, tol, OutVecL, ncv, true, Verbose);

   if (RightVectors)
   {
      if (Verbose >= 1)
      {
         std::cerr << "Calculating right eigenvalues\n";
      }
      std::vector<std::complex<double>> RightVec;
      LinearAlgebra::Vector<std::complex<double>> RightEigen =
      LinearAlgebra::DiagonalizeARPACK(MakePackApplyFunc(PackR, RightMultiplyOperator(Psi1, QShift, StringOp, Psi2, QShift,
      Psi1.size(), Verbose-1)), n, NumEigen+1, nullptr, tol, &RightVec, ncv, true, Verbose);

      // The right vectors are the hermitian conjugate, not the transpose.  So conjugate eigenvalues
      RightEigen = conj(RightEigen);
      *RightVectors = LinearAlgebra::Vector<MatrixOperator>(RightEigen.size());

      // If we have both left & right eigenvectors, then match the corresponding eigenvalues
      if (LeftVectors)
         MatchEigenvectors(n, LeftEigen, LeftVec, RightEigen, RightVec, tol*10, true);

      // Unpack the eigenvectors into the output array.
      // note that we do not conjugate the eigenvector, since we want this to be a 'column vector',
      // that we will use on the left-hand side of an inner product (eg inner_prod(left, right)).
      for (unsigned i = 0; i < RightEigen.size(); ++i)
      {
         (*RightVectors)[i] = PackR.unpack(&(RightVec[n*i]))[0];
      }
   }

   // eigenvectors
   if (LeftVectors)
   {
      *LeftVectors = LinearAlgebra::Vector<MatrixOperator>(LeftEigen.size());
      for (unsigned i = 0; i < LeftEigen.size(); ++i)
      {
         (*LeftVectors)[i] = PackL.unpack(&((*OutVecL)[n*i]))[0];
      }
   }

   // If we calculate both sets of eigenvectors, normalize them so that <left|rtight> = 1
   if (LeftVectors && RightVectors)
   {
      // We should have LeftVectors.size() == RightVectors.size(), but maybe not in some obscure case
      int Num = std::min(LeftVectors->size(), RightVectors->size());
      for (unsigned i = 0; i < Num; ++i)
      {
         // We want to ensure inner_prod(LeftVectors[i], RightVectors[i]) == 1.0
         (*RightVectors)[i] *= 1.0 / norm_frob((*RightVectors)[i]);
         (*LeftVectors)[i] *= 1.0 / inner_prod(delta_shift((*RightVectors)[i], QShift), (*LeftVectors)[i]);
      }
   }

   return LeftEigen;
}

LinearAlgebra::Vector<std::complex<double>>
get_transfer_spectrum(LinearWavefunction const& Psi1, LinearWavefunction const& Psi2,
             QuantumNumber const& QShift,
             int NumEigen,
             LinearAlgebra::Vector<MatrixOperator>* LeftVectors,
             LinearAlgebra::Vector<MatrixOperator>* RightVectors,
             double tol, int ncv, int Verbose)
{
   QuantumNumbers::QuantumNumber q(Psi1.GetSymmetryList());
   return get_transfer_spectrum(Psi1, Psi2, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi1), q), NumEigen, LeftVectors, RightVectors, tol, ncv, Verbose);
}

LinearAlgebra::Vector<std::complex<double>>
get_transfer_spectrum(LinearWavefunction const& Psi, QuantumNumber const& QShift,
                    ProductMPO const& StringOp,
                    int NumEigen,
                    LinearAlgebra::Vector<MatrixOperator>* LeftVectors,
                    LinearAlgebra::Vector<MatrixOperator>* RightVectors,
                    double tol, int ncv, int Verbose)
{
   return get_transfer_spectrum(Psi, Psi, QShift, StringOp, NumEigen, LeftVectors, RightVectors, tol, ncv, Verbose);
}

LinearAlgebra::Vector<std::complex<double>>
get_transfer_spectrum(LinearWavefunction const& Psi, QuantumNumber const& QShift,
             int NumEigen,
             LinearAlgebra::Vector<MatrixOperator>* LeftVectors,
             LinearAlgebra::Vector<MatrixOperator>* RightVectors,
             double tol, int ncv, int Verbose)
{
   QuantumNumbers::QuantumNumber q(Psi.GetSymmetryList());
   return get_transfer_spectrum(Psi, QShift, ProductMPO::make_identity(ExtractLocalBasis(Psi), q), NumEigen, LeftVectors, RightVectors, tol, ncv, Verbose);
}

LinearAlgebra::Vector<std::complex<double>>
get_transfer_spectrum(InfiniteWavefunctionLeft const& Psi1, InfiniteWavefunctionLeft const& Psi2,
           QuantumNumber const& q,
           int NumEigen,
           LinearAlgebra::Vector<MatrixOperator>* LeftVectors,
           LinearAlgebra::Vector<MatrixOperator>* RightVectors,
           double tol, int ncv, int Verbose)
{
   return get_transfer_spectrum(get_left_canonical(Psi1).first, get_left_canonical(Psi2).first, Psi1.qshift(), ProductMPO::make_identity(ExtractLocalBasis(Psi1), q), NumEigen, LeftVectors, RightVectors, tol, ncv, Verbose);
}
