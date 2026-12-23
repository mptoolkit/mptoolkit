// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// wavefunction/trace_distance.cpp
//
// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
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

#include "trace_distance.h"
#include "canonical_residuals.h"
#include "mp-algorithms/transfer.h"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>
#include <variant>
#include <vector>

namespace
{
using Infinite = InfiniteWavefunctionLeft;

// A missing isometric column can give different distances in the two
// argument orders, even when the leading eigenvalue rounds to one.
// Check both inputs once on their original cells, before repeating.
void check_canonical(Infinite const& Psi)
{
   constexpr double Tol = 1E-10;
   auto const R = canonical_residuals(Psi);
   if (!(R.BoundaryDensityNorm > 0))
      throw std::invalid_argument("Invalid iMPS boundary density");
   if (R.MaxLeftOrthogonality.Abs > Tol)
      throw std::invalid_argument("iMPS fails left orthogonality, check canonical form");
   // Use the same density scale at every cut, including the shifted boundary.
   if (R.MaxStoredDensity.Abs > Tol * R.BoundaryDensityNorm)
      throw std::invalid_argument("iMPS Schmidt values disagree with the propagated density");
   if (R.RightDensityFixedPoint.Abs > Tol * R.BoundaryDensityNorm)
      throw std::invalid_argument("iMPS density fails to close across the unit-cell shift");
}

// Each mixed transfer step takes a sector into itself up to the difference
// of the two unit-cell shifts. A nonzero eigenvalue requires a closed orbit
// among the finitely many sectors at the cut. For U(1) unequal shifts never
// close, but for a cyclic symmetry a few more cells may suffice.
int orbit_length(QuantumNumber const& Left, QuantumNumber const& Right, std::size_t NumSectors)
{
   auto const Shift = delta_shift(Left, adjoint(Right));
   auto q = Shift;
   for (std::size_t k = 1; k <= NumSectors; ++k)
   {
      if (is_scalar(q))
         return k;
      q = delta_shift(q, Shift);
   }
   return 0;
}

// With A left isometric, Y = A^dagger X B is the orthogonal projection
// coefficient. Form the discarded part X B - A Y *before* taking its norm.
// X need not be a scalar, so couple both terms in the same order (q,s).
double site_residual_sq(StateComponent const& A, StateComponent const& B,
                        MatrixOperator const& X, MatrixOperator const& Y,
                        MatrixOperator const& C)
{
   auto const q = X.TransformsAs();
   double Sum = 0;
   for (int s = 0; s < B.size(); ++s)
   {
      auto const Spin = B.LocalBasis()[s];
      for (auto const& t : transform_targets(q, Spin))
      {
         auto const Phase = conj_phase(t, adjoint(q), Spin);
         MatrixOperator R = prod(X, B[s], t) - Phase * prod(A[s], Y, t);
         Sum += norm_frob_sq(R * C);
      }
   }
   return Sum;
}

// A residual can be unreliable in just one competing sector. Return its
// diagnostic so the caller can still compare the other sectors.
using ResidualResult = std::variant<double, char const*>;

// Weight each residual by B's Schmidt values on the outgoing bond.
// The squared norms telescope to (1 - |lambda|^2) ||X_0 C_0||^2 once
// delta_shift(X_end, QShift) = lambda X_0 closes the mixed eigenvector.
ResidualResult cell_residual_sq(Infinite const& A, Infinite const& B, MatrixOperator const& X0,
                                std::complex<double> Lambda, double Threshold)
{
   double const Weight = norm_frob_sq(X0 * B.lambda_l());
   if (!(Weight > 0) || !std::isfinite(Weight))
      return "Invalid Schmidt weight for mixed transfer eigenvector";
   MatrixOperator X = X0;
   double Sum = 0;
   for (int i = 0; i < A.size(); ++i)
   {
      auto a = A[i];
      auto b = B[i];
      MatrixOperator Y = operator_prod(herm(a), X, b);
      Sum += site_residual_sq(a, b, X, Y, B.lambda(i+1));
      X = std::move(Y);
   }
   double const Error = norm_frob(delta_shift(X, A.qshift()) - Lambda * X0);
   double const DistanceSq = Sum / Weight;
   if (!std::isfinite(Error) || Error > Threshold * norm_frob(X0))
      return "Mixed transfer eigenvector failed the unit-cell closure check";
   if (!(DistanceSq >= 0 && DistanceSq < 1) || std::abs(DistanceSq + std::norm(Lambda) - 1) > Threshold)
      return "Inconsistent iMPS residual, check canonical form and Schmidt values";
   return DistanceSq;
}
}

double trace_distance(Infinite const& Psi1, Infinite const& Psi2, int UnitCellSize, double Tol)
{
   if (Psi1.empty() || Psi2.empty() || !std::isfinite(Psi1.log_amplitude())
       || !std::isfinite(Psi2.log_amplitude()))
      throw std::invalid_argument("Trace distance requires nonempty iMPS with finite log amplitudes");
   if (Psi1.GetSymmetryList() != Psi2.GetSymmetryList())
      throw std::invalid_argument("iMPS symmetry lists differ");
   if (UnitCellSize < 0)
      throw std::invalid_argument("Unit cell size cannot be negative");
   if (!(Tol > 0 && Tol < 1))
      throw std::invalid_argument("Eigensolver tolerance must be between zero and one");

   check_canonical(Psi1);
   check_canonical(Psi2);
   auto const Length = std::lcm<long long>(Psi1.size(), Psi2.size());
   if (Length > std::numeric_limits<int>::max())
      throw std::length_error("Common iMPS unit cell is too long");
   auto A = repeat(Psi1, Length / Psi1.size());
   auto B = repeat(Psi2, Length / Psi2.size());
   if (ExtractLocalBasis(A) != ExtractLocalBasis(B))
      throw std::invalid_argument("iMPS local bases differ");

   // A virtual charge offset can put the dominant eigenvector in a
   // non-scalar sector, even for two representations of the same state.
   // The right cut is unchanged by repeat(). Once the shifts match,
   // the left cut permits exactly these same mixed sectors.
   std::set<QuantumNumber> Sectors;
   auto const Left = QuantumNumbersInBasis(A.Basis2().Basis());
   auto const Right = QuantumNumbersInBasis(B.Basis2().Basis());
   for (auto const& a : Left)
      for (auto const& b : Right)
         transform_targets(adjoint(b), a, std::inserter(Sectors, Sectors.begin()));

   int const Period = orbit_length(A.qshift(), B.qshift(), Sectors.size());
   if (Period == 0)
      return 1;
   if (Length * Period > std::numeric_limits<int>::max())
      throw std::length_error("Extended iMPS unit cell is too long");
   if (Period > 1)
   {
      A = repeat(A, Period);
      B = repeat(B, Period);
   }

   auto const AL = get_left_canonical(A).first;
   auto const BL = get_left_canonical(B).first;
   auto const Basis = ExtractLocalBasis(BL);
   double const Threshold = std::max(1E-10, 10 * Tol);
   double MaxMagnitude = 0;
   // A provisional leader can have zero or tiny Schmidt weight. Defer
   // residuals until we know which sectors are close to the global maximum.
   using Eigenpair = std::pair<std::complex<double>, MatrixOperator>;
   std::vector<Eigenpair> Candidates;
   auto CanWin = [&](std::complex<double> Value) {
      return std::norm(Value) + Threshold >= MaxMagnitude * MaxMagnitude;
   };
   for (auto const& q : Sectors)
   {
      auto StringOp = ProductMPO::make_identity(Basis, q);
      auto [Value, Vector] = get_left_transfer_eigenvector(AL, BL, A.qshift(), StringOp, Tol);
      double const Magnitude = std::abs(Value);
      if (!std::isfinite(Magnitude))
         throw std::runtime_error("Nonfinite mixed transfer eigenvalue");
      if (Magnitude > MaxMagnitude)
      {
         MaxMagnitude = Magnitude;
         std::erase_if(Candidates, [&](Eigenpair const& c) { return !CanWin(c.first); });
      }
      if (Magnitude >= 0.5 && CanWin(Value))
         Candidates.emplace_back(Value, std::move(Vector));
   }
   if (MaxMagnitude == 0)
      return 1;

   // Near unity the raw magnitudes can tie or even reverse order.
   // A tiny weight can amplify roundoff in a single normalized residual.
   // Require at least one reliable residual whenever we take this path.
   std::optional<double> MinDistanceSq;
   char const* Failure = nullptr;
   for (auto const& [Value, Vector] : Candidates)
   {
      auto const Result = cell_residual_sq(A, B, Vector, Value, Threshold);
      if (auto const* DistanceSq = std::get_if<double>(&Result))
      {
         if (!MinDistanceSq || *DistanceSq < *MinDistanceSq)
            MinDistanceSq = *DistanceSq;
      }
      else
         Failure = std::get<char const*>(Result);
   }
   if (!MinDistanceSq && Failure)
      throw std::runtime_error(Failure);

   // The eigenvalues span the full transfer cell, including any extra repetitions
   // needed to close a cyclic shift. Rescale the log fidelity squared before
   // computing the distance, preserving precision at either end of [0,1].
   double const Scale = double(UnitCellSize ? UnitCellSize : Length) / A.size();
   double const LogFidelitySq = MinDistanceSq
      ? std::log1p(-*MinDistanceSq)
      : 2 * std::log(MaxMagnitude);
   return std::sqrt(-std::expm1(Scale * LogFidelitySq));
}
