// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// wavefunction/mixed_canonical.cpp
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

#include "mixed_canonical.h"
#include "tensor/tensor_eigen.h"
#include <algorithm>
#include <cmath>
#include <deque>
#include <stdexcept>
#include <utility>
#include <vector>

namespace
{
using Sites = std::vector<StateComponent>;
using Block = LinearAlgebra::Matrix<std::complex<double>>;

void require(bool ok, char const* message)
{
   if (!ok)
      throw std::runtime_error(message);
}

struct Factors
{
   MatrixOperator U, Vh;
   RealDiagonalOperator D;

   explicit Factors(MatrixOperator M)
   {
      // A missing but symmetry-allowed block is a zero map. Give the SVD
      // a dense zero block so its null-space columns are isometric too.
      for (int i = 0; i < M.Basis1().size(); ++i)
         for (int j = 0; j < M.Basis2().size(); ++j)
            if (M.Basis1()[i] == M.Basis2()[j] && !iterate_at(M.data(), i, j))
               M(i,j) = Block(M.Basis1().dim(i), M.Basis2().dim(j), 0.);
      SingularValueDecomposition(M, U, D, Vh);
   }

   // Avoid squaring unscaled amplitudes, including the overall cell norm.
   double normalize()
   {
      double scale = 0;
      auto const& values = std::as_const(D);
      for (int i = 0; i < D.Basis1().size(); ++i)
         for (int j = 0; j < D.Basis1().dim(i); ++j)
            scale = std::hypot(scale, std::sqrt(double(degree(D.Basis1()[i]))) * values(i,i)(j,j));
      require(scale > 0 && std::isfinite(1. / scale) && std::isfinite(scale),
              "Zero or nonfinite iMPS factor");
      D *= 1. / scale;
      return std::log(scale);
   }

   MatrixOperator positive_left() const { return (U * D) * herm(U); }
   MatrixOperator positive_right() const { return herm(Vh) * (D * Vh); }
};

MatrixOperator normalized(MatrixOperator M)
{
   double n = norm_frob(M);
   require(n > 0 && std::isfinite(n), "Invalid iMPS centre norm");
   M *= 1. / n;
   return M;
}

// The positive factors live in the original virtual bases. The SVD fixes
// the arbitrary unitary of each orthogonalization without dividing by D.
struct Sweep
{
   MatrixOperator Next;
   Sites Isometries;
   double LogScale = 0;
};

Sweep sweep(Sites const& raw, QuantumNumber const& q, MatrixOperator x, bool left)
{
   Sweep result;
   int const n = raw.size();
   result.Isometries.resize(n);
   for (int step = 0; step < n; ++step)
   {
      int const j = left ? step : n-1-step;
      auto const& M = raw[j];
      if (left)
      {
         // x M = a A_L x', A_L is a column isometry on the supported space.
         Factors f(ReshapeBasis1(x * M));
         result.LogScale += f.normalize();
         // Carry D V^dagger through interior cuts. Keeping D on the
         // outside avoids burying small rows in a dense positive matrix.
         bool const seam = j == n-1;
         result.Isometries[j] = ReshapeFromBasis1(seam ? f.U * f.Vh : f.U, M.LocalBasis(), x.Basis1());
         x = seam ? f.positive_right() : f.D * f.Vh;
      }
      else
      {
         // M x = b x' A_R, A_R is a row isometry.
         Factors f(ReshapeBasis2(M * x));
         result.LogScale += f.normalize();
         bool const seam = j == 0;
         result.Isometries[j] = ReshapeFromBasis2(seam ? f.U * f.Vh : f.Vh, M.LocalBasis(), x.Basis2());
         x = seam ? f.positive_left() : f.U * f.D;
      }
   }
   result.Next = delta_shift(x, left ? q : adjoint(q));
   return result;
}

// Short Anderson history. Orthogonalize residual differences and apply
// the same real column operations to their images. This solves the small
// least-squares problem without forming normal equations.
struct Sample
{
   MatrixOperator Image, Error;
};

MatrixOperator extrapolate(Sample const& now, std::deque<Sample> const& history)
{
   MatrixOperator trial = now.Image;
   std::vector<Sample> basis;
   for (auto it = history.rbegin(); it != history.rend(); ++it)
   {
      Sample d{now.Image - it->Image, now.Error - it->Error};
      double const scale = norm_frob(d.Error);
      for (int pass = 0; pass < 2; ++pass)
         for (auto const& b : basis)
         {
            double c = std::real(inner_prod(b.Error, d.Error));
            d.Error -= c * b.Error;
            d.Image -= c * b.Image;
         }
      double const n = norm_frob(d.Error);
      if (n <= std::max(1E-5 * scale, 4 * std::numeric_limits<double>::epsilon()))
         continue;
      d.Error *= 1. / n;
      d.Image *= 1. / n;
      trial -= std::real(inner_prod(d.Error, now.Error)) * d.Image;
      basis.push_back(std::move(d));
   }
   // Restrict large extrapolations and return to the positive gauge.
   auto delta = trial - now.Image;
   double const length = norm_frob(delta);
   double const residual = norm_frob(now.Error);
   // For almost equal growth rates the change in the residual can
   // round to zero while the residual itself still points reliably
   // forward. Try a bounded step, subject to the usual decrease check.
   if (basis.empty() && residual > 1024 * std::numeric_limits<double>::epsilon())
      trial = now.Image + (0.25 / residual) * now.Error;
   // A large backward extrapolation can select a smaller growth rate
   // when two invariant blocks nearly tie. Keep short corrections for
   // oscillatory modes and redirect only large steps along the sweep.
   else if (length > 8 * residual && std::real(inner_prod(delta, now.Error)) < 0)
      trial = now.Image + (std::min(0.25, length) / residual) * now.Error;
   else if (length > 0.5)
      trial = now.Image + (0.5 / length) * delta;
   Factors f(trial);
   f.normalize();
   return f.positive_left();
}

struct Gauge
{
   MatrixOperator Seed;
   Sweep Cell;
   double Error;
   int Steps;
};

// Near closure a tiny direction can still have a large relative error.
// Estimate the contraction ratio along the last displacement and try a
// vector Aitken step, followed by a polar sweep. This operates on changes
// in the whole factor, with no divisions by individual Schmidt values.
// Only accept improvements, even below the requested absolute tolerance.
Gauge refine(Sites const& raw, QuantumNumber const& q, bool left,
             MixedCanonicalOptions const& options, Gauge gauge)
{
   for (int k = 0; k < 16 && gauge.Steps + 3 <= options.MaxSweeps; ++k)
   {
      double const n = gauge.Error;
      if (n*n == 0 || options.History == 0)
         break;
      auto const& x = gauge.Cell.Next;
      auto const r = x - gauge.Seed;
      auto const z = sweep(raw, q, x, left).Next - x;
      double const a = std::real(inner_prod(z, r)) / (n*n);
      auto trial = x;
      if (a > 0 && a < 1. - 1E-6)
         trial += (a / (1. - a)) * r;
      trial = sweep(raw, q, trial, left).Next;
      auto cell = sweep(raw, q, trial, left);
      double const error = norm_frob(cell.Next - trial);
      gauge.Steps += 3;
      if (!(error < n))
         break;
      gauge.Seed = std::move(trial);
      gauge.Cell = std::move(cell);
      gauge.Error = error;
   }
   return gauge;
}

Gauge iterate_gauge(Sites const& raw, QuantumNumber const& q, bool left,
                    MixedCanonicalOptions const& options, bool preliminary)
{
   auto const& bond = left ? raw.front().Basis1() : raw.back().Basis2();
   MatrixOperator seed = normalized(MatrixOperator::make_identity(bond));
   std::deque<Sample> history;
   double previous = 0;
   MatrixOperator fallback;
   bool accelerated = false;
   for (int step = 1; step <= options.MaxSweeps; ++step)
   {
      auto cell = sweep(raw, q, seed, left);
      Sample now{cell.Next, cell.Next - seed};
      double const error = norm_frob(now.Error);
      require(std::isfinite(error), "Nonfinite iMPS gauge residual");
      if (error <= options.Tolerance * 0.03)
         return refine(raw, q, left, options, {seed, std::move(cell), error, step});
      // A nearly singular boundary factor can stagnate in a dense
      // basis. Reorient the cut before demanding the final accuracy.
      if (preliminary && step >= 32 && error < 1E-9)
         return {seed, std::move(cell), error, step};
      if (!preliminary && step >= 32 && error <= options.Tolerance * 0.1)
         return refine(raw, q, left, options, {seed, std::move(cell), error, step});
      if (accelerated && error >= previous)
      {
         seed = fallback;
         history.clear();
         accelerated = false;
         continue;
      }
      accelerated = !history.empty() && step + 2 <= options.MaxSweeps;
      if (accelerated)
      {
         fallback = now.Image;
         previous = error;
         // Compare only positive, normalized factors after a full sweep.
         seed = sweep(raw, q, extrapolate(now, history), left).Next;
         ++step;
      }
      else
         seed = now.Image;
      if (options.History > 0)
      {
         history.push_back(std::move(now));
         if (int(history.size()) > options.History)
            history.pop_front();
      }
   }
   throw std::runtime_error(left ? "Left iMPS gauge did not converge" : "Right iMPS gauge did not converge");
}

// Re-express the input at the seam in the singular basis of a first
// estimate. This lets subsequent sweeps resolve a small row or column
// directly instead of by cancellation between order-one entries.
Gauge solve_gauge(Sites const& raw, QuantumNumber const& q, bool left,
                  MixedCanonicalOptions options)
{
   auto first = iterate_gauge(raw, q, left, options, true);
   Factors f(first.Seed);
   auto const& d = std::as_const(f.D);
   double smallest = 1, largest = 0;
   for (int i = 0; i < d.Basis1().size(); ++i)
      for (int k = 0; k < d.Basis1().dim(i); ++k)
      {
         smallest = std::min(smallest, d(i,i)(k,k));
         largest = std::max(largest, d(i,i)(k,k));
      }
   if (first.Error <= options.Tolerance * 0.03 && smallest >= 1E-4 * largest)
      return first;
   // Transport the same unitary to both cuts. Its action cancels in
   // the original cell, including in the presence of a charge shift.
   auto const& U = f.U;
   auto const ul = left ? U : delta_shift(U, q);
   auto const ur = left ? delta_shift(U, adjoint(q)) : U;
   Sites rotated = raw;
   rotated.front() = herm(ul) * rotated.front();
   rotated.back() = rotated.back() * ur;
   options.MaxSweeps -= first.Steps;
   auto g = iterate_gauge(rotated, q, left, options, false);
   g.Seed = (U * g.Seed) * herm(U);
   auto& A = g.Cell.Isometries;
   A.front() = ul * A.front();
   A.back() = A.back() * herm(ur);
   g.Steps += first.Steps;
   return g;
}

bool same_scale(double x, double y, double tolerance)
{
   return std::abs(x-y) <= tolerance * std::max({1., std::abs(x), std::abs(y)});
}

// A compatible Schmidt matrix can already be a fixed factor, e.g. after
// an on-site unitary. Preserve its weights even when more than one fixed
// point exists. A failed trial must not bias the general solve.
Gauge right_gauge(Sites const& raw, QuantumNumber const& q, double logScale,
                  MixedCanonicalOptions const& options)
{
   if (!options.RightBoundary)
      return solve_gauge(raw, q, false, options);

   auto const& D = *options.RightBoundary;
   if (D.Basis1() != raw.back().Basis2() || D.Basis2() != raw.back().Basis2())
      throw std::invalid_argument("Incompatible right boundary for mixed canonicalization");
   auto seed = normalized(MatrixOperator(D));
   auto cell = sweep(raw, q, seed, false);
   double const error = norm_frob(cell.Next - seed);
   if (error <= options.Tolerance * 0.03 && same_scale(logScale, cell.LogScale, options.Tolerance))
      return {std::move(seed), std::move(cell), error, 1};

   auto remaining = options;
   --remaining.MaxSweeps;
   auto result = solve_gauge(raw, q, false, remaining);
   ++result.Steps;
   return result;
}

// A_L C_j = C_{j-1} A_R. The product of the two boundary gauges
// seeds the fixed point in the correct support, including null spaces.
// Iterate only the mixed transfer, never a density transfer. A small
// transfer residual alone does not imply a small local tensor residual.
std::vector<MatrixOperator>
mixed_centres(Gauge const& left, Gauge const& right, QuantumNumber const& q,
              MixedCanonicalOptions const& options, MixedCanonicalResult& result)
{
   auto const& A = left.Cell.Isometries;
   auto const& B = right.Cell.Isometries;
   std::vector<MatrixOperator> C(A.size() + 1);
   C[0] = normalized(left.Seed * delta_shift(right.Seed, q));
   for (int step = 0; step < options.MaxSweeps; ++step)
   {
      double defect = 0;
      for (std::size_t j = 0; j < A.size(); ++j)
      {
         C[j+1] = operator_prod(herm(A[j]), C[j], B[j]);
         defect = std::hypot(defect, norm_frob(C[j] * B[j] - A[j] * C[j+1]));
      }
      MatrixOperator next = delta_shift(C.back(), q);
      result.MixedIterations = step + 1;
      result.MixedResidual = std::hypot(defect, norm_frob(next - C[0]));
      if (result.MixedResidual <= options.Tolerance)
         return C;
      // Damping avoids cycling on peripheral eigenvalues away from +1.
      C[0] = normalized(C[0] + next);
   }
   throw std::runtime_error("Mixed centre did not close across the unit cell");
}

struct Cut
{
   MatrixOperator U, Vh;
   RealDiagonalOperator Lambda;

   bool reduced() const
   {
      return U.Basis1().total_dimension() != U.Basis2().total_dimension()
          || Vh.Basis1().total_dimension() != Vh.Basis2().total_dimension();
   }
};

Cut schmidt(MatrixOperator const& C, MixedCanonicalOptions const& options,
            MixedCanonicalResult& result)
{
   Factors f(C);
   f.normalize();
   auto const& D = std::as_const(f.D);
   auto const& full = D.Basis1();
   VectorBasis kept(full.GetSymmetryList());
   std::vector<std::pair<int,int>> columns;
   double discarded = 0;
   for (int i = 0; i < full.size(); ++i)
   {
      int n = 0;
      for (int k = 0; k < full.dim(i); ++k)
      {
         double s = D(i,i)(k,k);
         if (s > options.RankTolerance)
            ++n;
         else
            discarded = std::hypot(discarded, std::sqrt(double(degree(full[i]))) * s);
      }
      if (n > 0)
      {
         kept.push_back(full[i], n);
         columns.emplace_back(i, n);
      }
   }
   require(kept.size() && discarded <= options.Tolerance,
           "Removing numerical null directions would exceed the tolerance");
   result.MaxDiscardedNorm = std::max(result.MaxDiscardedNorm, discarded);
   if (kept == full)
      return {f.U, f.Vh, f.D};

   MatrixOperator P(full, kept);
   RealDiagonalOperator Lambda = RealDiagonalOperator::make_identity(kept);
   for (int j = 0; j < kept.size(); ++j)
   {
      auto [i, n] = columns[j];
      Block block(full.dim(i), n, 0.);
      for (int k = 0; k < n; ++k)
      {
         block(k,k) = 1.;
         Lambda(j,j)(k,k) = D(i,i)(k,k);
      }
      P(i,j) = block;
   }
   Lambda *= 1. / norm_frob(MatrixOperator(Lambda));
   return {f.U * P, herm(P) * f.Vh, Lambda};
}

void check_pair(StateComponent const& A, StateComponent const& B, MatrixOperator const& C0,
                MatrixOperator const& C1, MixedCanonicalResult& result)
{
   auto const I = MatrixOperator::make_identity(A.Basis1());
   auto const J = MatrixOperator::make_identity(A.Basis2());
   double const l = norm_frob(operator_prod(herm(A), I, A) - J);
   double const r = norm_frob(operator_prod(B, J, herm(B)) - I);
   double const e = norm_frob(A * C1 - C0 * B);
   require(std::isfinite(l) && std::isfinite(r) && std::isfinite(e), "Nonfinite canonical residual");
   result.MaxIsometryError = std::max({result.MaxIsometryError, l, r});
   result.MaxCentreError = std::max(result.MaxCentreError, e);
}
}

// Store both orientations with the same Schmidt bases. Converting from
// one to the other here would repeat the factorization on tiny modes.
struct MixedCanonicalBuilder
{
   template <typename Wavefunction>
   static void store(Wavefunction& psi, QuantumNumber const& q, double logAmplitude,
                     Sites const& sites, std::vector<Cut> const& cuts)
   {
      psi.QShift = q;
      psi.LogAmplitude = logAmplitude;
      psi.setBasis1(sites.front().Basis1());
      psi.setBasis2(sites.back().Basis2());
      for (auto const& a : sites)
         psi.push_back(a);
      for (auto const& c : cuts)
         psi.push_back_lambda(c.Lambda);
      psi.check_structure();
   }
};

MixedCanonicalResult mixed_canonicalize(LinearWavefunction const& Psi, QuantumNumber const& QShift,
                                        MixedCanonicalOptions const& options)
{
   if (Psi.empty() || QShift.GetSymmetryList() != Psi.GetSymmetryList() || degree(QShift) != 1
       || Psi.Basis1() != delta_shift(Psi.Basis2(), QShift))
      throw std::invalid_argument("Expected a nonempty iMPS with compatible boundary shift");
   if (!(options.Tolerance > 0 && options.Tolerance < 1) || options.MaxSweeps <= 0
       || !(options.RankTolerance >= 0 && options.RankTolerance < 1) || options.History < 0)
      throw std::invalid_argument("Invalid mixed canonicalization options");
   Sites raw;
   for (auto const& a : Psi)
   {
      if (!raw.empty() && raw.back().Basis2() != a.Basis1())
         throw std::invalid_argument("Inconsistent internal iMPS bases");
      // Reject nonfinite entries before passing the first factor to LAPACK.
      for (int s = 0; s < a.size(); ++s)
         for (auto i = iterate(a[s]); i; ++i)
            for (auto j = iterate(i); j; ++j)
               for (std::size_t r = 0; r < (*j).size1(); ++r)
                  for (std::size_t c = 0; c < (*j).size2(); ++c)
                     if (!std::isfinite(std::abs((*j)(r,c))))
                        throw std::invalid_argument("Nonfinite iMPS coefficient");
      raw.push_back(a);
   }
   auto left = solve_gauge(raw, QShift, true, options);
   auto right = right_gauge(raw, QShift, left.Cell.LogScale, options);
   MixedCanonicalResult result;
   result.Sweeps = std::max(left.Steps, right.Steps);
   result.GaugeResidual = std::max(left.Error, right.Error);
   double const logL = left.Cell.LogScale, logR = right.Cell.LogScale;
   require(same_scale(logL, logR, options.Tolerance),
           "Left and right iMPS gauges disagree on the cell amplitude");

   auto C = mixed_centres(left, right, QShift, options, result);
   std::vector<Cut> cuts(C.size());
   for (std::size_t j = 1; j < cuts.size(); ++j)
      cuts[j] = schmidt(C[j], options, result);
   // Use a single SVD at the seam, also for degenerate Schmidt values.
   auto const& edge = cuts.back();
   cuts.front() = {delta_shift(edge.U, QShift), delta_shift(edge.Vh, QShift),
                   delta_shift(edge.Lambda, QShift)};
   auto& A = left.Cell.Isometries;
   auto& B = right.Cell.Isometries;
   for (std::size_t j = 0; j < raw.size(); ++j)
   {
      auto const& l = cuts[j];
      auto const& r = cuts[j+1];
      bool const reduced = l.reduced() || r.reduced();
      StateComponent original;
      if (reduced)
         original = A[j] * C[j+1];
      A[j] = triple_prod(herm(l.U), A[j], r.U);
      B[j] = triple_prod(l.Vh, B[j], herm(r.Vh));
      MatrixOperator C0 = l.Lambda, C1 = r.Lambda;
      if (reduced)
      {
         // Projection onto the retained support can disturb the unweighted
         // isometries. Repair in the centre-weighted norm, with no inverse.
         Factors a(ReshapeBasis1(A[j] * C1)), b(ReshapeBasis2(C0 * B[j]));
         A[j] = ReshapeFromBasis1(a.U * a.Vh, A[j].LocalBasis(), A[j].Basis1());
         B[j] = ReshapeFromBasis2(b.U * b.Vh, B[j].LocalBasis(), B[j].Basis2());
         // Check the projected centre tensor in its original coordinates.
         double change = norm_frob(original - (l.U * (A[j] * C1)) * r.Vh);
         require(change <= options.Tolerance, "Numerical support projection changed the centre tensor");
         result.MaxSupportError = std::max(result.MaxSupportError, change);
      }
      check_pair(A[j], B[j], C0, C1, result);
   }
   require(result.MaxIsometryError <= options.Tolerance && result.MaxCentreError <= options.Tolerance,
           "Mixed canonicalization failed the final isometry or centre check");
   MixedCanonicalBuilder::store(result.Left, QShift, (logL+logR)/2, A, cuts);
   MixedCanonicalBuilder::store(result.Right, QShift, (logL+logR)/2, B, cuts);
   return result;
}
