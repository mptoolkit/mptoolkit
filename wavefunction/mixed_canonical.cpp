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
#include "linearalgebra/arpack_wrapper.h"
#include "mps/packunpack.h"
#include "tensor/tensor_eigen.h"
#include <algorithm>
#include <cmath>
#include <deque>
#include <iostream>
#include <random>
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

// A supplied boundary can be annihilated even when the cell is nonzero.
struct EmptyFactor : std::runtime_error
{
   EmptyFactor() : std::runtime_error("Zero iMPS factor") {}
};

double inverse_scale(double n)
{
   if (n == 0)
      throw EmptyFactor();
   require(n > 0 && std::isfinite(n) && std::isfinite(1. / n), "Invalid iMPS factor scale");
   return 1. / n;
}

struct Factors
{
   enum Vectors { Both, Left, Right };
   MatrixOperator U, Vh;
   RealDiagonalOperator D;

   explicit Factors(MatrixOperator M, Vectors vectors = Both)
   {
      // A missing but symmetry-allowed block is a zero map. Give the SVD
      // a dense zero block so its null-space columns are isometric too.
      for (int i = 0; i < M.Basis1().size(); ++i)
         for (int j = 0; j < M.Basis2().size(); ++j)
            if (M.Basis1()[i] == M.Basis2()[j] && !iterate_at(M.data(), i, j))
               M(i,j) = Block(M.Basis1().dim(i), M.Basis2().dim(j), 0.);
      if (vectors == Left)
         SingularValueDecompositionLeft(M, U, D);
      else if (vectors == Right)
         SingularValueDecompositionRight(M, D, Vh);
      else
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
      D *= inverse_scale(scale);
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
   std::vector<double> SiteScale;
   double MinSingular = 0;
};

// Keep the usual fast norm in the ordinary range. If squaring entries
// would overflow or underflow, accumulate directly in amplitude units.
double normalize_triangular(MatrixOperator& x)
{
   double n = norm_frob(x);
   if (!std::isfinite(n) || n < std::sqrt(std::numeric_limits<double>::min()))
   {
      n = 0;
      for (auto i = iterate(x); i; ++i)
         for (auto j = iterate(i); j; ++j)
         {
            double const weight = std::sqrt(double(degree(x.Basis1()[j.index1()])));
            for (std::size_t k = 0; k < (*j).size1(); ++k)
               for (std::size_t l = 0; l < (*j).size2(); ++l)
                  n = std::hypot(n, weight * std::abs((*j)(k,l)));
         }
   }
   x *= inverse_scale(n);
   return std::log(n);
}

double min_singular(RealDiagonalOperator const& d, VectorBasis const& bond)
{
   if (d.Basis1().total_dimension() != bond.total_dimension())
      return 0.;
   double v = 1;
   for (int i = 0; i < d.Basis1().size(); ++i)
      for (int k = 0; k < d.Basis1().dim(i); ++k)
         v = std::min(v, d(i,i)(k,k));
   return v;
}

Sweep sweep(Sites const& raw, QuantumNumber const& q, MatrixOperator x, bool left,
            bool materialize = false)
{
   Sweep result;
   int const n = raw.size();
   if (materialize)
   {
      result.Isometries.resize(n);
      result.SiteScale.resize(n);
   }
   for (int step = 0; step < n; ++step)
   {
      int const j = left ? step : n-1-step;
      auto const& M = raw[j];
      // In a trial only the outgoing factor matters. An inner change
      // of isometry cancels at the next cut. No Q or Gram is needed.
      if (!materialize && step + 1 < n)
      {
         x = left ? QR_FactorizeR(ReshapeBasis1(x * M)) : LQ_FactorizeL(ReshapeBasis2(M * x));
         result.LogScale += normalize_triangular(x);
         continue;
      }
      if (left)
      {
         // x M = a A_L x', A_L is a column isometry on the supported space.
         Factors f(ReshapeBasis1(x * M), materialize ? Factors::Both : Factors::Right);
         double const scale = f.normalize();
         result.LogScale += scale;
         // Carry D V^dagger through interior cuts. Keeping D on the
         // outside avoids burying small rows in a dense positive matrix.
         bool const seam = j == n-1;
         if (materialize)
         {
            if (seam)
               result.MinSingular = min_singular(f.D, M.Basis2());
            result.SiteScale[j] = std::exp(-scale);
            result.Isometries[j] = ReshapeFromBasis1(seam ? f.U * f.Vh : f.U, M.LocalBasis(), x.Basis1());
         }
         x = seam ? f.positive_right() : f.D * f.Vh;
      }
      else
      {
         // M x = b x' A_R, A_R is a row isometry.
         Factors f(ReshapeBasis2(M * x), materialize ? Factors::Both : Factors::Left);
         double const scale = f.normalize();
         result.LogScale += scale;
         bool const seam = j == 0;
         if (materialize)
         {
            if (seam)
               result.MinSingular = min_singular(f.D, M.Basis1());
            result.SiteScale[j] = std::exp(-scale);
            result.Isometries[j] = ReshapeFromBasis2(seam ? f.U * f.Vh : f.Vh, M.LocalBasis(), x.Basis2());
         }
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

MatrixOperator extrapolate(Sample const& now, std::deque<Sample> const& history,
                           bool slowConvergence)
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
   // In the rotated basis a slow mode can persist below the threshold.
   // Cap the amplification there instead of dividing by a tiny residual.
   double const floor = 1024 * std::numeric_limits<double>::epsilon();
   if (basis.empty() && (residual > floor || slowConvergence))
      trial = now.Image + (0.25 / std::max(floor, residual)) * now.Error;
   // Do not extrapolate backwards past the input of this sweep. That
   // can converge to a subdominant invariant block even with a modest
   // correction if that block has a large multiplicity. For a contractive
   // scalar mode z the correction is z/(1-z) times the residual, whose
   // real coefficient is at least -1/2 even for oscillatory modes.
   else if (double const projection = std::real(inner_prod(delta, now.Error));
            projection < -residual * residual || (length > 8 * residual && projection < 0))
      trial = now.Image + (std::min(0.25, length) / residual) * now.Error;
   else if (length > 0.5)
      trial = now.Image + (0.5 / length) * delta;
   Factors f(trial, Factors::Left);
   f.normalize();
   return f.positive_left();
}

struct Gauge
{
   MatrixOperator Seed;
   Sweep Cell;
   double Error = 0;
   int Steps = 0;
   int Solves = 0;
   int Matvecs = 0;
   bool Slow = false;
};

// Estimate the remaining sweeps from the decrease of the best residual.
// Sample over several Anderson histories and require two slow intervals
// so a transient or a rejected extrapolation cannot decide the switch.
struct GaugeProgress
{
   int LastStep = 0;
   double LastError = 0;
   bool Behind = false;

   bool slow(int step, double best, MixedCanonicalOptions const& options)
   {
      int const elapsed = step - LastStep;
      int const remaining = options.MaxSweeps - step;
      if (elapsed < 16 || remaining < 16)
         return false;
      // A frozen solve costs many transfer applications. Give ordinary
      // sweeps up to 256 further trials in the geometric forecast.
      double const target = 0.1 * options.Tolerance;
      bool const behind = LastStep && best > options.Tolerance &&
         elapsed * (std::log(best) - std::log(target)) >
         std::min(256, remaining) * (std::log(LastError) - std::log(best));
      bool const switchNow = Behind && behind;
      Behind = behind;
      LastStep = step;
      LastError = best;
      return switchNow;
   }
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
      auto image = sweep(raw, q, x, left).Next;
      auto const z = image - x;
      double const a = std::real(inner_prod(z, r)) / (n*n);
      gauge.Steps += 2;
      auto trial = std::move(image);
      if (a > 0 && a < 1. - 1E-6)
      {
         trial = sweep(raw, q, x + (a / (1. - a)) * r, left).Next;
         ++gauge.Steps;
      }
      auto cell = sweep(raw, q, trial, left);
      double const error = norm_frob(cell.Next - trial);
      if (!(error < n))
         break;
      gauge.Seed = std::move(trial);
      gauge.Cell = std::move(cell);
      gauge.Error = error;
   }
   return gauge;
}

Gauge iterate_gauge(Sites const& raw, QuantumNumber const& q, bool left,
                    MixedCanonicalOptions const& options, bool preliminary,
                    MatrixOperator const* initial = nullptr)
{
   auto const& bond = left ? raw.front().Basis1() : raw.back().Basis2();
   auto identity = [&] { return normalized(MatrixOperator::make_identity(bond)); };
   MatrixOperator seed = initial ? normalized(*initial) : identity();
   double checkpoint = std::numeric_limits<double>::infinity();
   int nextCheck = 1;
   std::deque<Sample> history;
   GaugeProgress progress;
   double previous = 0;
   MatrixOperator fallback;
   bool accelerated = false;
   // If the sweep budget expires, reconstruct from the best finite trial.
   MatrixOperator bestSeed = seed;
   double bestError = std::numeric_limits<double>::infinity();
   for (int step = 1; step <= options.MaxSweeps; ++step)
   {
      auto cell = sweep(raw, q, seed, left);
      Sample now{cell.Next, cell.Next - seed};
      double const error = norm_frob(now.Error);
      require(std::isfinite(error), "Nonfinite iMPS gauge residual");
      if (error < bestError)
      {
         bestSeed = seed;
         bestError = error;
      }
      // Large blocks can plateau a few ulps above the target. If an
      // accelerated step no longer improves the residual, try the
      // usual final refinement within the same closure tolerance.
      bool const stalled = accelerated && error >= previous;
      if (error <= options.Tolerance * 0.03 || (stalled && error <= options.Tolerance * 0.1))
      {
         // A change of basis would repeat the refinement sweeps.
         // Wait until polish_gauge has selected the final basis.
         if (preliminary)
            return {seed, std::move(cell), error, step};
         return refine(raw, q, left, options, {seed, std::move(cell), error, step});
      }
      // A nearly singular boundary factor can stagnate in a dense
      // basis. Reorient the cut before demanding the final accuracy.
      if (preliminary && step >= 32 && error < 1E-9)
         return {seed, std::move(cell), error, step};
      if (!preliminary && step >= 32 && error <= options.Tolerance * 0.1)
         return refine(raw, q, left, options, {seed, std::move(cell), error, step});
      if (options.AdaptiveGaugeUpdates && progress.slow(step, bestError, options))
         return {bestSeed, {}, bestError, step, 0, 0, true};
      // A seed already near closure can leave too little signal in
      // consecutive differences to accelerate a very slow direction.
      // Restart at most once, within the same sweep budget.
      if (initial && step >= nextCheck)
      {
         if (error >= checkpoint * 0.5 && error > options.Tolerance * 0.1)
         {
            initial = nullptr;
            seed = identity();
            history.clear();
            accelerated = false;
            continue;
         }
         checkpoint = error;
         nextCheck = step + 12;
      }
      if (stalled)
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
         bool const slow = !preliminary && step >= 32;
         seed = sweep(raw, q, extrapolate(now, history, slow), left).Next;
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
   return {std::move(bestSeed), {}, bestError, options.MaxSweeps};
}

// Reconstruct the isometries only once, using the original SVD sweep
// to resolve weak rows and columns, and recheck the actual closure.
void finish_gauge(Gauge& g, Sites const& raw, QuantumNumber const& q, bool left)
{
   g.Cell = sweep(raw, q, g.Seed, left, true);
   g.Error = norm_frob(g.Cell.Next - g.Seed);
   require(std::isfinite(g.Error) && std::isfinite(g.Cell.LogScale), "Nonfinite reconstructed iMPS gauge");
}

// Re-express the input at the seam in the singular basis of a first
// estimate. This lets subsequent sweeps resolve a small row or column
// directly instead of by cancellation between order-one entries.
Gauge polish_gauge(Sites const& raw, QuantumNumber const& q, bool left,
                   MixedCanonicalOptions options, MatrixOperator const* initial)
{
   auto first = iterate_gauge(raw, q, left, options, true, initial);
   if (first.Slow)
      return first;
   if (first.Steps == options.MaxSweeps)
   {
      finish_gauge(first, raw, q, left);
      return first;
   }
   Factors f(first.Seed, Factors::Left);
   auto const& d = std::as_const(f.D);
   double smallest = 1, largest = 0;
   for (int i = 0; i < d.Basis1().size(); ++i)
      for (int k = 0; k < d.Basis1().dim(i); ++k)
      {
         smallest = std::min(smallest, d(i,i)(k,k));
         largest = std::max(largest, d(i,i)(k,k));
      }
   if (first.Error <= options.Tolerance * 0.1 && smallest >= 1E-4 * largest)
   {
      first = refine(raw, q, left, options, std::move(first));
      finish_gauge(first, raw, q, left);
      return first;
   }
   // Transport the same unitary to both cuts. Its action cancels in
   // the original cell, including in the presence of a charge shift.
   auto const& U = f.U;
   auto const ul = left ? U : delta_shift(U, q);
   auto const ur = left ? delta_shift(U, adjoint(q)) : U;
   Sites rotated = raw;
   rotated.front() = herm(ul) * rotated.front();
   rotated.back() = rotated.back() * ur;
   options.MaxSweeps -= first.Steps;
   // The estimate is positive, so U^dagger Seed U = D. Use D directly
   // to avoid cancellation in the smallest singular directions.
   MatrixOperator warm = d;
   auto g = iterate_gauge(rotated, q, left, options, false, &warm);
   if (g.Slow)
   {
      // Return the latest good seed in the original seam basis.
      g.Seed = (U * g.Seed) * herm(U);
      g.Steps += first.Steps;
      return g;
   }
   finish_gauge(g, rotated, q, left);
   g.Seed = (U * g.Seed) * herm(U);
   auto& A = g.Cell.Isometries;
   A.front() = ul * A.front();
   A.back() = A.back() * herm(ur);
   g.Steps += first.Steps;
   return g;
}

// For a left sweep X M = A X', freeze A and solve A^dagger X M = lambda X.
// The other orientation uses M Y B^dagger = lambda Y. Contract the original
// cell on the unfrozen leg so a stale split cannot change the target state.
std::optional<MatrixOperator>
frozen_gauge(Sites const& raw, QuantumNumber const& q, bool left, Sweep const& trial,
             MatrixOperator const& x, double error, int& matvecs)
{
   auto apply = [&](MatrixOperator y)
   {
      ++matvecs;
      int const n = raw.size();
      for (int step = 0; step < n; ++step)
      {
         int const j = left ? step : n-1-step;
         auto const& a = trial.Isometries[j];
         y = left ? operator_prod(herm(a), y, raw[j]) : operator_prod(raw[j], y, herm(a));
         // Avoid exponentiating a potentially very large cell log amplitude.
         y *= trial.SiteScale[j];
      }
      return delta_shift(y, left ? q : adjoint(q));
   };
   ApplyToPackedOperator op(apply, x);
   std::vector<std::complex<double>> guess(op.pack_size()), vector;
   op.pack(x, guess.data());
   double const tol = std::clamp(0.005 * error, 3E-15, 1E-4);
   auto eigen = LinearAlgebra::DiagonalizeARPACK(
      op, op.pack_size(), 1, LinearAlgebra::WhichEigenvalues::LargestReal, guess.data(),
      tol, &vector, 32, false, 0, 256);
   if (vector.empty() || !(eigen[0].real() > 0) || !std::isfinite(std::abs(eigen[0])))
      return std::nullopt;
   auto y = op.unpack(vector.data());
   double const norm = norm_frob(y);
   if (!(norm > 0 && std::isfinite(norm)))
      return std::nullopt;
   // Remove the arbitrary phase and unitary without ever squaring the factor.
   Factors f(std::move(y), left ? Factors::Right : Factors::Left);
   f.normalize();
   return left ? f.positive_right() : f.positive_left();
}

struct GaugeStart
{
   std::optional<MatrixOperator> Seed;
   int Steps = 0, Solves = 0, Matvecs = 0;
};

bool can_freeze(VectorBasis const& bond)
{
   auto const size = PackMatrixOperator(bond, bond).size();
   return size >= 32 && size <= std::numeric_limits<int>::max() / 32;
}

void prepare_gauge(Sites const& raw, QuantumNumber const& q, bool left,
                   MixedCanonicalOptions const& options, MatrixOperator const* initial,
                   GaugeStart& start, int coldSteps)
{
   auto const& bond = left ? raw.front().Basis1() : raw.back().Basis2();
   auto const& split = left ? options.LeftSplit : options.RightSplit;
   // The ordinary iteration is cheap on small cuts. Also keep enough of
   // the sweep budget for final refinement or a restart from the identity.
   int const limit = options.MaxSweeps / 2;
   if (limit < 8)
      return;
   MatrixOperator x;
   if (split)
   {
      double const norm = norm_frob(*split);
      if (!(norm > 0 && std::isfinite(norm)))
         return;
      Factors f(*split, left ? Factors::Right : Factors::Left);
      f.normalize();
      x = left ? f.positive_right() : f.positive_left();
   }
   if (!can_freeze(bond))
   {
      if (split)
      {
         ++start.Steps;
         auto next = sweep(raw, q, x, left).Next;
         if (norm_frob(next - x) <= options.Tolerance * 0.1)
            start.Seed = std::move(x);
      }
      return;
   }
   if (initial)
      x = normalized(*initial);
   else if (!split)
   {
      x = normalized(MatrixOperator::make_identity(bond));
      for (int i = 0; i < std::min(coldSteps, limit - 2); ++i)
      {
         auto next = sweep(raw, q, x, left).Next;
         ++start.Steps;
         if (norm_frob(next - x) <= options.Tolerance * 0.1)
         {
            start.Seed = std::move(x);
            return;
         }
         x = std::move(next);
      }
   }

   double best = std::numeric_limits<double>::infinity();
   while (start.Steps + 2 <= limit && start.Solves < options.MaxGaugeUpdates)
   {
      auto trial = sweep(raw, q, x, left, true);
      ++start.Steps;
      double const error = norm_frob(trial.Next - x);
      if (error < best)
      {
         best = error;
         start.Seed = x;
      }
      if (error <= options.Tolerance * 0.14)
         return;
      ++start.Solves;
      auto y = frozen_gauge(raw, q, left, trial, x, error, start.Matvecs);
      if (!y)
         return;
      // A frozen eigenvector is only a proposal. Refresh the isometries
      // even after a temporary rise in the nonlinear closure error. Keep
      // the best checked factor in case the outer iteration stalls.
      auto next = sweep(raw, q, *y, left).Next;
      ++start.Steps;
      double const defect = norm_frob(next - *y);
      if (defect < best)
      {
         best = defect;
         start.Seed = *y;
      }
      x = std::move(next);
   }
}

Gauge solve_gauge(Sites const& raw, QuantumNumber const& q, bool left,
                  MixedCanonicalOptions options, MatrixOperator const* initial = nullptr, int coldSteps = 4)
{
   GaugeStart start;
   Gauge early;
   if (options.History && options.MaxGaugeUpdates)
   {
      // Keep explicit splits and growth-check retries on their own paths.
      // Switch at most once per gauge and charge every trial to its budget.
      if (options.AdaptiveGaugeUpdates && !options.LeftSplit && !options.RightSplit &&
          can_freeze(left ? raw.front().Basis1() : raw.back().Basis2()))
      {
         early = polish_gauge(raw, q, left, options, initial);
         if (!early.Slow)
            return early;
         initial = &early.Seed;
         options.MaxSweeps -= early.Steps;
      }
      try
      {
         prepare_gauge(raw, q, left, options, initial, start, coldSteps);
      }
      catch (EmptyFactor const&)
      {
         // A deficient guess can land in an annihilated sector.
         start.Seed.reset();
      }
   }
   options.AdaptiveGaugeUpdates = false;
   options.MaxSweeps -= start.Steps;
   auto g = polish_gauge(raw, q, left, options, start.Seed ? &*start.Seed : initial);
   g.Steps += start.Steps + early.Steps;
   g.Solves = start.Solves;
   g.Matvecs = start.Matvecs;
   return g;
}

// Inspect the raw coefficients directly. Even after site scaling, an
// unreachable block can overflow a squared norm without affecting the cell.
bool finite_coefficients(StateComponent const& a)
{
   for (int s = 0; s < a.size(); ++s)
      for (auto i = iterate(a[s]); i; ++i)
         for (auto j = iterate(i); j; ++j)
            for (std::size_t r = 0; r < (*j).size1(); ++r)
               for (std::size_t c = 0; c < (*j).size2(); ++c)
                  if (!std::isfinite(std::abs((*j)(r,c))))
                     return false;
   return true;
}

// A rank-deficient fixed point can be confined to a weaker block. Estimate
// the growth on the original scalar operator space from a full-support seed.
// The eigenvector is used only for the residual, never for Schmidt weights.
std::optional<double> raw_log_growth(Sites const& raw, QuantumNumber const& q,
                                     Sweep const& cell, int& matvecs)
{
   // Scale each tensor before contracting either leg. The unscaled norm
   // transfer can overflow even for a cell of unit total amplitude.
   Sites scaled;
   scaled.reserve(raw.size());
   for (std::size_t j = 0; j < raw.size(); ++j)
   {
      scaled.push_back(cell.SiteScale[j] * raw[j]);
      if (!finite_coefficients(scaled.back()))
         return std::nullopt;
   }
   auto apply = [&](MatrixOperator y)
   {
      ++matvecs;
      for (auto const& a : scaled)
         y = operator_prod(herm(a), y, a);
      return delta_shift(y, q);
   };
   auto identity = normalized(MatrixOperator::make_identity(raw.front().Basis1()));
   ApplyToPackedOperator op(apply, identity);
   if (op.pack_size() <= 0 || op.pack_size() > std::numeric_limits<int>::max() / 32)
      return std::nullopt;
   std::vector<std::complex<double>> guess(op.pack_size()), vector;
   op.pack(identity, guess.data());
   auto eigen = LinearAlgebra::DiagonalizeARPACK(
      op, op.pack_size(), 1, LinearAlgebra::WhichEigenvalues::LargestReal,
      guess.data(), 1E-14, &vector, 32, false, 0, 128);
   if (eigen.size() != 1 || vector.size() != guess.size())
      return std::nullopt;

   // The Perron root must be real and positive. Reapply the unprojected
   // transfer to check the actual Ritz pair. Neither check proves dominance.
   auto const lambda = eigen[0];
   constexpr double tol = 1E-12;
   if (!(lambda.real() > 0 && std::isfinite(lambda.real()) &&
         std::abs(lambda.imag()) <= tol * lambda.real()))
      return std::nullopt;
   auto const v = op.unpack(vector.data());
   double const n = norm_frob(v);
   if (!(n > 0 && std::isfinite(n) &&
         norm_frob(apply(v) - lambda * v) <= tol * lambda.real() * n))
      return std::nullopt;
   return cell.LogScale + 0.5 * std::log(lambda.real());
}

bool same_scale(double x, double y, double tolerance)
{
   return std::abs(x-y) <= tolerance * std::max({1., std::abs(x), std::abs(y)});
}

// A compatible Schmidt matrix can already be a fixed factor, e.g. after
// an on-site unitary. Preserve its weights even when more than one fixed
// point exists. A stale boundary may omit the dominant sector entirely.
Gauge right_gauge(Sites const& raw, QuantumNumber const& q, double logScale,
                  MixedCanonicalOptions const& options)
{
   if (!options.RightBoundary)
      return solve_gauge(raw, q, false, options);

   auto const& D = *options.RightBoundary;
   if (D.Basis1() != raw.back().Basis2() || D.Basis2() != raw.back().Basis2())
      throw std::invalid_argument("Incompatible right boundary for mixed canonicalization");
   auto remaining = options;
   --remaining.MaxSweeps;
   MatrixOperator seed = D;
   double const seedNorm = norm_frob(seed);
   if (seedNorm == 0)
      return solve_gauge(raw, q, false, options);
   seed *= inverse_scale(seedNorm);
   Sweep cell;
   try
   {
      cell = sweep(raw, q, seed, false);
   }
   catch (EmptyFactor const&)
   {
      auto result = solve_gauge(raw, q, false, remaining);
      ++result.Steps;
      return result;
   }
   double const error = norm_frob(cell.Next - seed);
   if (error <= options.Tolerance * 0.03 && same_scale(logScale, cell.LogScale, options.Tolerance))
   {
      auto result = refine(raw, q, false, options, {std::move(seed), std::move(cell), error, 1});
      finish_gauge(result, raw, q, false);
      return result;
   }

   // A deficient seed can lie wholly in a transient sector. Only
   // continue from a failed trial if the original factor spans the cut.
   bool full = true;
   for (int i = 0; full && i < D.Basis1().size(); ++i)
   {
      full = int(D(i,i).size1()) == D.Basis1().dim(i);
      for (int k = 0; full && k < D.Basis1().dim(i); ++k)
         full = D(i,i)(k,k) > 0;
   }
   int priorSolves = 0, priorMatvecs = 0;
   if (full && error > options.Tolerance * 0.03)
   {
      auto warm = solve_gauge(raw, q, false, remaining, &cell.Next);
      if (same_scale(logScale, warm.Cell.LogScale, options.Tolerance) || warm.Steps == remaining.MaxSweeps)
      {
         ++warm.Steps;
         return warm;
      }
      remaining.MaxSweeps -= warm.Steps;
      priorSolves = warm.Solves;
      priorMatvecs = warm.Matvecs;
      remaining.MaxGaugeUpdates -= priorSolves;
   }
   auto result = solve_gauge(raw, q, false, remaining);
   result.Solves += priorSolves;
   result.Matvecs += priorMatvecs;
   result.Steps += options.MaxSweeps - remaining.MaxSweeps;
   return result;
}

// For a closed left gauge X, the norm transfer fixes X^dagger X up to
// the squared growth. A full-rank X overlaps every positive right fixed
// point, so its growth must be dominant in exact arithmetic. The same
// argument holds in reverse. If both factors nearly lose support, matching
// growth alone is insufficient. Use the seam SVDs as a numerical screen.
bool check_gauge_growth(Sites const& raw, QuantumNumber const& q, MixedCanonicalOptions const& options,
                        Gauge& left, Gauge& right, int& matvecs)
{
   if (!left.Solves && !right.Solves && !options.LeftSplit && !options.RightSplit)
      return true;
   double const tol = options.Tolerance;
   bool const closed = std::max(left.Error, right.Error) <= tol;
   bool const agree = same_scale(left.Cell.LogScale, right.Cell.LogScale, tol);
   bool const disjoint = closed && agree && norm_frob(left.Seed * delta_shift(right.Seed, q)) == 0;
   if (closed && agree && !disjoint &&
       std::max(left.Cell.MinSingular, right.Cell.MinSingular) > std::sqrt(tol))
      return true;

   auto const growth = raw_log_growth(raw, q, left.Cell, matvecs);
   if (!growth)
   {
      std::cerr << "Cannot verify iMPS growth on the original transfer matrix.\n";
      return false;
   }
   // Compare log ratios, allowing for roundoff in a large overall scale.
   // A smaller Ritz root must never displace a stronger closed gauge.
   double const allowance = 8 * (tol + std::numeric_limits<double>::epsilon() * std::abs(*growth));
   auto matches = [&](Gauge const& g)
   {
      return g.Error <= tol && std::abs(g.Cell.LogScale - *growth) <= allowance;
   };
   auto retry = [&](Gauge& g, bool side)
   {
      if (!disjoint && matches(g))
         return;
      // Repeating the original four sweeps can select the same branch.
      // Give transients longer to decay before freezing. Finally try
      // ordinary sweeps alone, always within the original per-side limits.
      for (int delay : {16, 64, 0})
      {
         if (g.Steps >= options.MaxSweeps || (g.Error <= tol && g.Cell.LogScale > *growth + allowance))
            break;
         auto cold = options;
         cold.AdaptiveGaugeUpdates = false;
         cold.MaxSweeps -= g.Steps;
         cold.MaxGaugeUpdates = delay ? options.MaxGaugeUpdates - g.Solves : 0;
         cold.LeftSplit.reset();
         cold.RightSplit.reset();
         cold.RightBoundary.reset();
         auto fresh = solve_gauge(raw, q, side, cold, nullptr, delay);
         fresh.Steps += g.Steps;
         fresh.Solves += g.Solves;
         fresh.Matvecs += g.Matvecs;
         g = std::move(fresh);
         if (matches(g) || !cold.MaxGaugeUpdates)
            break;
      }
   };
   retry(left, true);
   retry(right, false);
   if (!matches(left) || !matches(right) || norm_frob(left.Seed * delta_shift(right.Seed, q)) == 0)
   {
      std::cerr << "Cannot close both gauges on the dominant iMPS support. Estimated log amplitude "
                << *growth << ", left " << left.Cell.LogScale << ", right " << right.Cell.LogScale << '\n';
      return false;
   }
   return true;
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
   std::vector<MatrixOperator> best;
   result.MixedResidual = std::numeric_limits<double>::infinity();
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
      double const residual = std::hypot(defect, norm_frob(next - C[0]));
      require(std::isfinite(residual), "Nonfinite mixed transfer residual");
      if (residual < result.MixedResidual)
      {
         result.MixedResidual = residual;
         if (residual <= options.Tolerance)
            return C;
         best = C;
      }
      if (step + 1 == options.MaxSweeps || norm_frob(C[0] + next) == 0)
         break;
      // Damping avoids cycling on peripheral eigenvalues away from +1.
      C[0] = normalized(C[0] + next);
   }
   return best;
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

std::optional<Cut> schmidt(MatrixOperator const& C, MixedCanonicalOptions const& options,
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
   require(std::isfinite(discarded), "Nonfinite discarded Schmidt norm");
   result.MaxDiscardedNorm = std::max(result.MaxDiscardedNorm, discarded);
   if (!kept.size() || discarded > options.Tolerance)
      return std::nullopt;
   if (kept == full)
      return Cut{f.U, f.Vh, f.D};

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
   return Cut{f.U * P, herm(P) * f.Vh, Lambda};
}

void check_pair(StateComponent& A, StateComponent& B, MatrixOperator const& C0,
                MatrixOperator const& C1, double tolerance, MixedCanonicalResult& result)
{
   auto const I = MatrixOperator::make_identity(A.Basis1());
   auto const J = MatrixOperator::make_identity(A.Basis2());
   auto const left = J - operator_prod(herm(A), I, A);
   auto const right = I - operator_prod(B, J, herm(B));
   double l = norm_frob(left);
   double r = norm_frob(right);
   // On large bonds, roundoff from products of isometries accumulates
   // in the Frobenius norm. One Newton step towards the polar factor
   // squares the defect. Bound its effect in the centre tensor norm.
   double const limit = std::sqrt(std::numeric_limits<double>::epsilon());
   if (l > tolerance && l < limit)
   {
      auto correction = A * (0.5 * left);
      if (norm_frob(correction * C1) <= tolerance)
      {
         A += correction;
         l = norm_frob(operator_prod(herm(A), I, A) - J);
      }
   }
   if (r > tolerance && r < limit)
   {
      auto correction = (0.5 * right) * B;
      if (norm_frob(C0 * correction) <= tolerance)
      {
         B += correction;
         r = norm_frob(operator_prod(B, J, herm(B)) - I);
      }
   }
   double const e = norm_frob(A * C1 - C0 * B);
   require(std::isfinite(l) && std::isfinite(r) && std::isfinite(e), "Nonfinite canonical residual");
   result.MaxIsometryError = std::max({result.MaxIsometryError, l, r});
   result.MaxCentreError = std::max(result.MaxCentreError, e);
}

// On the final column isometries the normalized identity is known exactly
// up to roundoff. Remove it in the scalar operator space. In a basis starting
// with I the transfer is block upper triangular, so the compression to the
// complement retains every other eigenvalue, including a repeated +1.
// In particular this check never multiplies a small branch by its weight.
bool scalar_fixed_point_resolved(Sites const& sites, QuantumNumber const& q)
{
   using Complex = std::complex<double>;
   auto const id = normalized(MatrixOperator::make_identity(sites.front().Basis1()));
   auto project = [&](MatrixOperator x)
   {
      x -= inner_prod(id, x) * id;
      return x;
   };
   auto transfer = [&](MatrixOperator x)
   {
      for (auto const& a : sites)
         x = operator_prod(herm(a), x, a);
      return delta_shift(x, q);
   };
   // Shift the complement by two so the artificial zero on I cannot
   // win even if the only other mode is -1 or the complement is nilpotent.
   auto shifted = [&](MatrixOperator x)
   {
      x = project(std::move(x));
      return project(transfer(x)) + 2. * x;
   };
   ApplyToPackedOperator op(shifted, id);
   int const n = op.pack_size();
   if (n == 1)
      return true;
   if (n <= 0 || n > std::numeric_limits<int>::max() / 48)
      return false;
   double const defect = norm_frob(transfer(id) - id);
   if (!(defect <= 1E-11))
      return false;
   double const roundoff = 128 * std::numeric_limits<double>::epsilon() * std::sqrt(double(sites.size()));

   // A start made from I or the Schmidt weights can miss a whole branch.
   // Use a local generator so this diagnostic does not change DMRG seeds.
   std::mt19937_64 rng(148);
   std::normal_distribution<double> random;
   std::vector<Complex> guess(n), vector;
   for (int ncv : {24, 48})
   {
      for (auto& z : guess)
         z = Complex(random(rng), random(rng));
      op.pack(project(op.unpack(guess.data())), guess.data());
      // A peripheral phase can tie +1 in real part. On retry inspect
      // a cluster and use the root nearest the shifted target 3.
      int const count = ncv == 24 ? 1 : std::min(n, 4);
      auto eigen = LinearAlgebra::DiagonalizeARPACK(
         op, n, count, LinearAlgebra::WhichEigenvalues::LargestReal,
         guess.data(), 1E-14, &vector, ncv, false, 0, 256);
      if (int(eigen.size()) != count || vector.size() != count * guess.size())
         continue;
      int closest = 0;
      double edge = eigen[0].real();
      for (int i = 1; i < count; ++i)
      {
         edge = std::min(edge, eigen[i].real());
         if (std::abs(eigen[i] - 3.) < std::abs(eigen[closest] - 3.))
            closest = i;
      }
      auto x = project(op.unpack(vector.data() + closest * n));
      double const norm = norm_frob(x);
      if (!(norm > 1E-8 && std::isfinite(norm)))
         continue;
      x *= 1. / norm;
      auto const y = transfer(x);
      Complex const lambda = eigen[closest] - 2.;
      double const residual = norm_frob(project(y) - lambda * x);
      if (!(residual <= 1E-11 && std::abs(lambda) <= 1. + 1E-11))
         continue;
      double const gap = std::abs(lambda - 1.);
      // On a raw recovery cell the defect can measure a genuine coupling
      // to I that projection removes. It limits the gap we can resolve,
      // but must never relax the tests for confirming two fixed points.
      double const resolution = std::max({roundoff, 4 * defect, 8 * residual});
      if (gap > resolution && 3. - edge > resolution)
         return true;
      // Both I and the candidate must be fixed by the original transfer.
      if (defect > roundoff || gap > roundoff || !(norm_frob(y - x) <= roundoff))
         continue;

      // A fixed operator on faithful canonical support intertwines the
      // site tensors. A tiny but resolved coupling can give a gap of the
      // order of its square. Check the coupling in amplitude units too.
      double mismatch = 0;
      for (auto const& a : sites)
      {
         auto next = operator_prod(herm(a), x, a);
         mismatch = std::hypot(mismatch, norm_frob(x * a - a * next));
         x = std::move(next);
      }
      if (mismatch <= 8 * roundoff)
         throw DegenerateScalarFixedPoint(
            "Degenerate principal iMPS transfer eigenvalue (second scalar +1 on the retained support). "
            "Cannot save an ambiguous boundary state.");
   }
   return false;
}

void check_scalar_fixed_point(Sites const& sites, QuantumNumber const& q)
{
   if (!scalar_fixed_point_resolved(sites, q))
      std::cerr << "WARNING: could not verify uniqueness of the scalar iMPS fixed point. "
                   "Continuing with the supplied state.\n";
}
}

void check_scalar_fixed_point(InfiniteWavefunctionLeft const& psi)
{
   if (psi.size() == 0)
      throw std::invalid_argument("Expected a nonempty iMPS for the scalar fixed-point check");
   Sites sites;
   sites.reserve(psi.size());
   for (int j = 0; j < psi.size(); ++j)
      sites.push_back(psi[j]);
   check_scalar_fixed_point(sites, psi.qshift());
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

   // An unclosed gauge leaves an extra matrix at the cell boundary.
   // Dropping it changes the state. Preserve every input tensor instead,
   // with normalized identity factors as seeds for a later solve.
   static MixedCanonicalResult recover(Sites const& raw, QuantumNumber const& q,
                                       MixedCanonicalResult result)
   {
      check_scalar_fixed_point(raw, q);
      std::vector<Cut> cuts(raw.size()+1);
      for (std::size_t j = 0; j <= raw.size(); ++j)
      {
         auto const& bond = j == 0 ? raw.front().Basis1() : raw[j-1].Basis2();
         auto& d = cuts[j].Lambda;
         d = RealDiagonalOperator::make_identity(bond);
         d *= inverse_scale(norm_frob(MatrixOperator(d)));
      }
      store(result.Left, q, 0., raw, cuts);
      store(result.Right, q, 0., raw, cuts);
      result.StoredInput = true;
      std::cerr << "WARNING: mixed canonicalization could not preserve the state in canonical form. "
                   "Returning the original cell with provisional bond weights. "
                   "Reorthogonalize before using the weights or truncating.\n";
      return result;
   }
};

MixedCanonicalResult mixed_canonicalize(LinearWavefunction const& Psi, QuantumNumber const& QShift,
                                        MixedCanonicalOptions const& options)
{
   if (Psi.empty() || QShift.GetSymmetryList() != Psi.GetSymmetryList() || degree(QShift) != 1
       || Psi.Basis1() != delta_shift(Psi.Basis2(), QShift))
      throw std::invalid_argument("Expected a nonempty iMPS with compatible boundary shift");
   if (!(options.Tolerance > 0 && options.Tolerance < 1) || options.MaxSweeps <= 0
       || !(options.RankTolerance >= 0 && options.RankTolerance < 1) || options.History < 0
       || options.MaxGaugeUpdates < 0)
      throw std::invalid_argument("Invalid mixed canonicalization options");
   if ((options.LeftSplit && options.RightSplit)
       || (options.RightBoundary && (options.LeftSplit || options.RightSplit))
       || (options.LeftSplit && (options.LeftSplit->Basis2() != Psi.Basis1()
                               || !is_scalar(options.LeftSplit->TransformsAs())))
       || (options.RightSplit && (options.RightSplit->Basis1() != Psi.Basis2()
                                || !is_scalar(options.RightSplit->TransformsAs()))))
      throw std::invalid_argument("Incompatible boundary split for mixed canonicalization");
   Sites raw;
   for (auto const& a : Psi)
   {
      if (!raw.empty() && raw.back().Basis2() != a.Basis1())
         throw std::invalid_argument("Inconsistent internal iMPS bases");
      // Reject nonfinite entries before passing the first factor to LAPACK.
      if (!finite_coefficients(a))
         throw std::invalid_argument("Nonfinite iMPS coefficient");
      raw.push_back(a);
   }
   auto left = solve_gauge(raw, QShift, true, options);
   auto right = right_gauge(raw, QShift, left.Cell.LogScale, options);
   MixedCanonicalResult result;
   bool const validGrowth = check_gauge_growth(raw, QShift, options, left, right, result.GrowthMatvecs);
   result.GaugeSolves = left.Solves + right.Solves;
   result.GaugeMatvecs = left.Matvecs + right.Matvecs;
   result.Sweeps = std::max(left.Steps, right.Steps);
   result.GaugeResidual = std::max(left.Error, right.Error);
   double const logL = left.Cell.LogScale, logR = right.Cell.LogScale;
   if (!validGrowth)
      return MixedCanonicalBuilder::recover(raw, QShift, std::move(result));
   if (result.GaugeResidual > options.Tolerance || !same_scale(logL, logR, options.Tolerance))
   {
      std::cerr << "Gauge residual " << result.GaugeResidual << ", log amplitude difference "
                << std::abs(logL-logR) << ", tolerance " << options.Tolerance << '\n';
      return MixedCanonicalBuilder::recover(raw, QShift, std::move(result));
   }

   auto C = mixed_centres(left, right, QShift, options, result);
   std::vector<Cut> cuts(C.size());
   for (std::size_t j = 1; j < cuts.size(); ++j)
   {
      auto cut = schmidt(C[j], options, result);
      if (!cut)
      {
         std::cerr << "Rank cutoff " << options.RankTolerance << " at bond " << j
                   << " would discard norm " << result.MaxDiscardedNorm
                   << ", tolerance " << options.Tolerance << '\n';
         return MixedCanonicalBuilder::recover(raw, QShift, std::move(result));
      }
      cuts[j] = std::move(*cut);
   }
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
      }
      check_pair(A[j], B[j], C0, C1, options.Tolerance, result);
      if (reduced)
      {
         // Check the projected centre tensor in its original coordinates.
         double change = norm_frob(original - (l.U * (A[j] * C1)) * r.Vh);
         require(std::isfinite(change), "Nonfinite support projection error");
         result.MaxSupportError = std::max(result.MaxSupportError, change);
      }
   }
   if (result.MaxSupportError > options.Tolerance)
   {
      std::cerr << "Discarded norm " << result.MaxDiscardedNorm << ", support error "
                << result.MaxSupportError << ", tolerance " << options.Tolerance << '\n';
      return MixedCanonicalBuilder::recover(raw, QShift, std::move(result));
   }
   check_scalar_fixed_point(A, QShift);
   MixedCanonicalBuilder::store(result.Left, QShift, (logL+logR)/2, A, cuts);
   MixedCanonicalBuilder::store(result.Right, QShift, (logL+logR)/2, B, cuts);
   result.Converged = std::max({result.MixedResidual, result.MaxIsometryError,
                                result.MaxCentreError}) <= options.Tolerance;
   if (!result.Converged)
      std::cerr << "WARNING: mixed canonicalization did not meet tolerance " << options.Tolerance
                << ". Returning an approximate wavefunction. Check with mp-check-ortho.\n"
                << "  Gauge residual " << result.GaugeResidual << ", mixed residual " << result.MixedResidual
                << ", log amplitude difference " << std::abs(logL-logR) << '\n'
                << "  Max isometry error " << result.MaxIsometryError << ", centre error " << result.MaxCentreError
                << ", discarded norm " << result.MaxDiscardedNorm << ", support error " << result.MaxSupportError << '\n';
   return result;
}
