// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//----------------------------------------------------------------------------

#include "wavefunction/mixed_canonical.h"
#include "interface/inittemp.h"
#include "linearalgebra/arpack_wrapper.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <numbers>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

void test_mixed_symmetry();

namespace
{
using Complex = std::complex<double>;
using Block = LinearAlgebra::Matrix<Complex>;

void require(bool ok, char const* text)
{
   if (!ok)
      throw std::runtime_error(text);
}

// P_ij = (1-gap) delta_ij + gap c_i^2 has stationary weights c_i^2.
// A^ij = sqrt(P_ij) |i><j|. Apply a nonunitary change of basis with
// complex off-diagonal entry, so neither isometry is given to the solver.
LinearWavefunction markov(double small, double gap, Complex shear, double scale, double angle = 0.)
{
   SymmetryList sym("Null:Null");
   QuantumNumber q(sym);
   BasisList local(sym);
   for (int i = 0; i < 4; ++i)
      local.push_back(q);
   VectorBasis bond(sym);
   bond.push_back(q, 2);
   StateComponent M(local, bond, bond);
   Complex rows[2][2] = {{1., shear}, {0., 1.}};
   Complex cols[2][2] = {{1., -shear}, {0., 1.}};
   Block U(2,2);
   U(0,0) = U(1,1) = std::cos(angle);
   U(1,0) = std::polar(std::sin(angle), 3. * angle);
   U(0,1) = -std::conj(U(1,0));
   double c[] = {std::sqrt(1. - small*small), small};
   for (int i = 0; i < 2; ++i)
      for (int j = 0; j < 2; ++j)
      {
         double p = gap*c[i]*c[i] + (i == j ? 1. - gap : 0.);
         Block block(2,2);
         for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b)
               block(a,b) = scale*std::sqrt(p)*cols[a][i]*rows[j][b];
         M[2*i+j](0,0) = herm(U) * block * U;
      }
   LinearWavefunction psi(sym);
   psi.push_back(M);
   return psi;
}

void check_markov(double small, double gap, Complex shear, double scale, double angle = 0.)
{
   auto psi = markov(small, gap, shear, scale, angle);
   auto result = mixed_canonicalize(psi, QuantumNumber(psi.GetSymmetryList()));
   require(result.Converged, "Markov state did not converge");
   auto const D = result.Left.lambda_r();
   double measured = D.Basis1().dim(0) == 1 ? 0. : D(0,0)(1,1);
   std::cout << "small=" << small << " gap=" << gap << " shear=" << shear
             << " scale=" << scale << " sweeps=" << result.Sweeps
             << " measured=" << measured << " error=" << std::abs(measured-small)
             << " centre=" << result.MaxCentreError << '\n';
   require(D.Basis1().dim(0) == (small == 0. ? 1 : 2), "Wrong numerical support");
   double const tolerance = small < 1E-8 ? 3E-15 : 3E-14 / gap;
   require(std::abs(measured-small) < tolerance, "Inaccurate Schmidt value");
   require(std::abs(result.Left.log_amplitude() - std::log(scale)) < 1E-12, "Bad log amplitude");
   // Compare each periodic one-site contraction with the raw input.
   for (int i = 0; i < 4; ++i)
   {
      auto exact = trace(psi.get_front()[i]) / scale;
      require(std::abs(trace(result.Left[0][i]) - exact) < 5E-12, "Changed left state");
      require(std::abs(trace(result.Right[0][i]) - exact) < 5E-12, "Changed right state");
   }
}

// Check the input state independently of the convergence diagnostics.
// Six sites wrap twice around the cell, testing the seam and its scale.
template <typename State>
Complex ring_amplitude(State const& psi, int bits, QuantumNumber const& q)
{
   auto x = MatrixOperator::make_identity(psi.Basis1());
   for (int cell = 0; cell < 2; ++cell)
      for (auto const& site : psi)
      {
         x = prod(x, site[bits & 1], q);
         bits >>= 1;
      }
   return trace(x);
}

void test_dense_cell()
{
   SymmetryList sym("Null:Null");
   QuantumNumber q(sym);
   VectorBasis bond(sym);
   bond.push_back(q, 4);
   BasisList local(q);
   local.push_back(q);
   LinearWavefunction psi(sym);
   std::mt19937 gen(17);
   auto sample = [&] { return double(gen()) / gen.max() - 0.5; };
   for (int j = 0; j < 3; ++j)
   {
      StateComponent M(local, bond, bond);
      for (int s = 0; s < 2; ++s)
      {
         Block block(4,4);
         for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
               block(a,b) = Complex{sample(), sample()};
         M[s](0,0) = block;
      }
      psi.push_back(M);
   }
   auto pair = mixed_canonicalize(psi, q);
   require(pair.Converged, "Dense cell did not converge");
   double norm = 0, left = 0, right = 0;
   for (int bits = 0; bits < 64; ++bits)
   {
      auto const x = ring_amplitude(psi, bits, q);
      norm += std::norm(x);
      left += std::norm(x - std::exp(2 * pair.Left.log_amplitude()) * ring_amplitude(pair.Left, bits, q));
      right += std::norm(x - std::exp(2 * pair.Right.log_amplitude()) * ring_amplitude(pair.Right, bits, q));
   }
   require(std::sqrt(left / norm) < 1E-12 && std::sqrt(right / norm) < 1E-12,
           "Dense periodic state changed");
}

void test_scaled_cell()
{
   // The product has unit amplitude, but squaring either triangular
   // factor before normalization would overflow or underflow.
   auto a = markov(0.4, 1., 0., 1E200);
   auto b = markov(0.4, 1., 0., 1E-200);
   a.push_back(b.get_front());
   auto result = mixed_canonicalize(a, QuantumNumber(a.GetSymmetryList()));
   require(result.Converged, "Scaled cell did not converge");
   auto const D = result.Left.lambda_r();
   require(std::abs(D(0,0)(1,1) - 0.4) < 1E-13 &&
           std::abs(result.Left.log_amplitude()) < 1E-12, "Scaled QR/LQ cell changed");
}

struct RestoreCerr
{
   std::streambuf* previous;
   ~RestoreCerr() { std::cerr.rdbuf(previous); }
};

void expect_degenerate(LinearWavefunction const& psi, QuantumNumber const& q,
                       MixedCanonicalOptions const& options = {})
{
   try
   {
      mixed_canonicalize(psi, q, options);
   }
   catch (DegenerateScalarFixedPoint const&)
   {
      return;
   }
   throw std::runtime_error("Accepted a second scalar +1");
}

void test_scalar_fixed_point()
{
   std::ostringstream warning;
   RestoreCerr restore{std::cerr.rdbuf(warning.rdbuf())};
   // The two off-diagonal transitions exchange the virtual basis states.
   // The other scalar eigenvalue is -1. Doubling the cell gives two +1's.
   auto psi = markov(0., 0., 0., 1.);
   QuantumNumber q(psi.GetSymmetryList());
   auto site = psi.get_front();
   for (int i = 0; i < 4; ++i)
      site[i](0,0) = Block(2, 2, 0.);
   site[1](0,0)(0,1) = 1.;
   site[2](0,0)(1,0) = 1.;
   psi.set_front(site);
   auto periodic = mixed_canonicalize(psi, q);
   require(periodic.Converged && periodic.Left.Basis1().dim(0) == 2,
           "A scalar -1 was treated as a second +1");
   psi.push_back(site);
   expect_degenerate(psi, q);

   // The diagonal projectors are fixed. The off-diagonals have phases
   // exp(+-i angle) whose real parts can round to exactly one.
   for (double angle : {2E-8, 1E-8, 5E-9, 1E-9})
   {
      auto phased = markov(0., 0., 0., 1.);
      auto a = phased.get_front();
      a[0](0,0)(1,1) = std::polar(1., angle);
      a[3] *= 0.;
      phased.set_front(a);
      expect_degenerate(phased, q);
   }

   // The symmetric Markov chain has eigenvalues 1, 1-gap, 0, 0.
   auto slow = markov(std::sqrt(0.5), 1E-8, 0., 1.);
   auto resolved = mixed_canonicalize(slow, q);
   require(resolved.Converged && resolved.Left.Basis1().dim(0) == 2,
           "A small resolved scalar gap was treated as degeneracy");
   check_scalar_fixed_point(resolved.Left);
   require(warning.str().empty(), "Inconclusive check on a resolved scalar spectrum");

   // At the precision floor the nonzero transition amplitudes contradict
   // the apparent second fixed point. Report uncertainty and keep the state.
   auto unresolved = mixed_canonicalize(markov(std::sqrt(0.5), 1E-15, 0., 1.), q);
   require(unresolved.Converged &&
           warning.str().find("could not verify uniqueness") != std::string::npos,
           "An inconclusive scalar check must warn and allow saving");
   // A gap below eigenvalue precision can still leave an easily
   // measurable transition amplitude (here about 7e-12).
   warning.str("");
   auto coupled = mixed_canonicalize(markov(std::sqrt(0.5), 1E-22, 0., 1.), q);
   require(coupled.Converged && warning.str().find("could not verify uniqueness") != std::string::npos,
           "A resolved local coupling was mistaken for an exact direct sum");
}

void test_scalar_recovery()
{
   // In the (I, Z) basis the diagonal entries are 1 +/- h^2 and
   // the off-diagonals are g. Projecting off I hides the gap of
   // approximately 2g even though all four matrix units occur.
   constexpr double g = 8E-12, h = 1E-11;
   SymmetryList sym("N:U(1)");
   QuantumNumber zero(sym), one(sym, "1"), minus(sym, "-1");
   VectorBasis bond(sym);
   bond.push_back(zero, 1);
   bond.push_back(one, 1);
   BasisList local(zero);
   local.push_back(zero);
   local.push_back(minus);
   local.push_back(one);
   StateComponent a(local, bond, bond);
   a[0](0,0) = Block(1, 1, std::sqrt(1. + g));
   a[1](1,1) = Block(1, 1, std::sqrt(1. - g));
   a[2](0,1) = a[3](1,0) = Block(1, 1, h);
   LinearWavefunction psi(sym);
   psi.push_back(a);

   std::ostringstream warning;
   RestoreCerr restore{std::cerr.rdbuf(warning.rdbuf())};
   MixedCanonicalOptions opts;
   opts.MaxSweeps = 1;
   auto saved = mixed_canonicalize(psi, zero, opts);
   require(saved.StoredInput && !saved.Converged &&
           norm_frob(saved.Left[0] - a) == 0. && norm_frob(saved.Right[0] - a) == 0.,
           "Failed to preserve the injective cell at the sweep limit");
   require(warning.str().find("could not verify uniqueness") != std::string::npos,
           "Missing scalar uniqueness warning on a noncanonical input");

   warning.str("");
   auto resolved = mixed_canonicalize(psi, zero);
   require(resolved.Converged && !resolved.StoredInput && warning.str().empty(),
           "Failed to resolve the scalar gap after canonicalization");

   // Force recovery by asking to discard both equal Schmidt values.
   // The raw cell is now an exact direct sum and must still be rejected.
   a[0](0,0) = a[1](1,1) = Block(1, 1, 1.);
   a[2] *= 0.;
   a[3] *= 0.;
   psi.set_front(a);
   opts.RankTolerance = 0.99;
   expect_degenerate(psi, zero, opts);
   require(warning.str().find("Rank cutoff") != std::string::npos,
           "Direct sum did not exercise the recovery path");
}

void test_right_boundary()
{
   // Equal-growth branches are ambiguous, even with a supplied split.
   auto psi = markov(0., 0., 0., 1.);
   QuantumNumber q(psi.GetSymmetryList());
   RealDiagonalOperator D = RealDiagonalOperator::make_identity(psi.Basis2());
   D(0,0)(0,0) = 0.6;
   D(0,0)(1,1) = 0.8;
   MixedCanonicalOptions options;
   options.RightBoundary = D;
   expect_degenerate(psi, q, options);
   auto tiny = D;
   tiny(0,0)(0,0) = 1.;
   tiny(0,0)(1,1) = 5E-13;
   MixedCanonicalOptions weak;
   weak.RightBoundary = tiny;
   expect_degenerate(psi, q, weak);  // branch weight 2.5e-25
   tiny(0,0)(1,1) = 0.;
   weak.RightBoundary = tiny;
   auto one = mixed_canonicalize(psi, q, weak);
   require(one.Converged && one.Left.Basis1().dim(0) == 1,
           "A discarded branch was counted on the final support");

   // A small splitting is enough to select one branch in the infinite
   // system, even when consecutive residuals round to the same value.
   for (int weak : {0, 3})
   {
      auto split = psi;
      auto tensor = split.get_front();
      tensor[weak] *= 1. - 1E-9;
      split.set_front(tensor);
      auto selected = mixed_canonicalize(split, q, options);
      require(selected.Converged, "Nearly equal branches did not converge");
      MatrixOperator L = selected.Left.lambda_r();
      require(norm_frob(selected.Left[0][weak] * L) < 1E-12,
              "Nearly equal product branches retained the weaker branch");
   }

   // A nearby but stale factor should converge to the new weights.
   auto changed = mixed_canonicalize(markov(0.4, 1., 0., 1.), q, options);
   require(changed.Converged, "Stale boundary did not converge");
   auto const lambda = changed.Left.lambda_r();
   require(std::abs(lambda(0,0)(1,1) - 0.4) < 1E-13, "Reused a stale boundary");

   // A slow mode can have a small residual and a large relative error.
   D(0,0)(0,0) = 1.;
   D(0,0)(1,1) = 5E-13;
   options.RightBoundary = D;
   auto slow = mixed_canonicalize(markov(1E-12, 1E-3, 0., 1.), q, options);
   require(slow.Converged, "Slow weak direction did not converge");
   auto const spectrum = slow.Left.lambda_r();
   require(spectrum.Basis1().dim(0) == 2 && std::abs(spectrum(0,0)(1,1) - 1E-12) < 3E-15,
           "Accepted a stale weak Schmidt direction");

   // An exact fixed point of the right sweep may lie entirely in the
   // losing block, or the operator may annihilate the seed.
   D(0,0)(1,1) = 0.;
   options.RightBoundary = D;
   for (double factor : {0.99, 0.})
   {
      auto split = psi;
      auto tensor = split.get_front();
      tensor[0] *= factor;
      split.set_front(tensor);
      auto selected = mixed_canonicalize(split, q, options);
      require(selected.Converged, "Stale sector did not converge");
      require(std::abs(trace(selected.Right[0][3]) - 1.) < 1E-13,
              "A stale boundary hid the dominant block");
   }
   D(0,0)(0,0) = 0.;
   options.RightBoundary = D;
   auto restarted = mixed_canonicalize(markov(0.4, 1., 0., 1.), q, options);
   auto const spectrum2 = restarted.Left.lambda_r();
   require(restarted.Converged && std::abs(spectrum2(0,0)(1,1) - 0.4) < 1E-13,
           "Zero boundary guess prevented recovery");
}

void test_gauge_fallback()
{
   // A failed optional solve must not abort, invent an eigenvector or
   // leave the next caller with stale output.
   constexpr int n = 64;
   std::vector<Complex> x(n, 1.), v(n, 1.);
   auto zero = [](Complex const*, Complex* out) { std::fill_n(out, n, Complex{}); };
   auto eigen = LinearAlgebra::DiagonalizeARPACK(zero, n, 1,
      LinearAlgebra::WhichEigenvalues::LargestReal, x.data(), 1E-13, &v, 32, false, 0, 2);
   require(v.empty() && eigen.size() == 0, "Breakdown produced a spurious gauge vector");

   // Eight independent branches on a cut large enough to use ARPACK.
   SymmetryList sym("Null:Null");
   QuantumNumber q(sym);
   constexpr int m = 8;
   VectorBasis bond(sym);
   bond.push_back(q, m);
   BasisList local(sym);
   for (int i = 0; i < m; ++i)
      local.push_back(q);
   StateComponent site(local, bond, bond);
   auto D = RealDiagonalOperator::make_identity(bond);
   for (int i = 0; i < m; ++i)
   {
      site[i](0,0) = Block(m, m, 0.);
      site[i](0,0)(i,i) = 1.;
      D(0,0)(i,i) = std::sqrt(2.*(i+1) / (m*(m+1)));
   }
   LinearWavefunction psi(sym);
   psi.push_back(site);
   MixedCanonicalOptions opts;
   opts.RightBoundary = D;
   expect_degenerate(psi, q, opts);

   // The proposed split now lives entirely in a losing sector. It has
   // zero closure defect, but disagrees with the other side's growth.
   for (int i = 1; i < m; ++i)
      site[i] *= 0.8;
   psi.set_front(site);
   opts = {};
   opts.MaxGaugeUpdates = 0;
   auto fallback = mixed_canonicalize(psi, q, opts);
   require(fallback.Converged && fallback.GaugeSolves == 0 &&
           std::abs(trace(fallback.Left[0][0]) - 1.) < 1E-12,
           "Sweep fallback selected the sevenfold weaker branch");
   MatrixOperator stale(bond, bond);
   stale(0,0) = Block(m, m, 0.);
   stale(0,0)(1,1) = 1.;
   for (bool left : {false, true})
   {
      opts = {};
      (left ? opts.LeftSplit : opts.RightSplit) = stale;
      auto result = mixed_canonicalize(psi, q, opts);
      require(result.Converged && result.Left.Basis1().dim(0) == 1 &&
              std::abs(trace(result.Left[0][0]) - 1.) < 1E-12,
              "A fixed but subdominant split hid the leading sector");
   }
}

// A six-dimensional left isometry plus a weaker product branch. Changing
// the virtual basis can make *both* frozen problems prefer the product.
// On the first block A0 = diag(cos t), A1 = U diag(sin t) with U an
// orthogonal cosine transform. The right density is proportional to
// diag(1/sin^2 t), so the probability of physical index 1 is known.
void test_hidden_dominant_block()
{
   constexpr int n = 6;
   SymmetryList sym("Null:Null");
   QuantumNumber q(sym);
   VectorBasis bond(sym);
   bond.push_back(q, n+1);
   BasisList local(q);
   local.push_back(q);
   for (double g : {0., 3.})
   {
      StateComponent M(local, bond, bond);
      for (int k = 0; k < 2; ++k)
         M[k](0,0) = Block(n+1, n+1, 0.);
      double weight = 0.;
      for (int j = 0; j < n; ++j)
      {
         double const t = 0.8 * (1. + double(j)/n);
         weight += 1. / (std::sin(t) * std::sin(t));
         M[0](0,0)(j,j) = std::cos(t);
         for (int i = 0; i < n; ++i)
         {
            double const u = std::sqrt((i ? 2. : 1.) / n) * std::cos(std::numbers::pi * (j+0.5)*i/n);
            M[1](0,0)(i,j) = u * std::sin(t) * std::exp(g * (i-j)/(n-1));
         }
      }
      M[0](0,0)(n,n) = 0.99;
      LinearWavefunction psi(sym);
      psi.push_back(M);
      auto r = mixed_canonicalize(psi, q);
      require(r.Converged && !r.StoredInput && r.Left.Basis1().dim(0) == n &&
              std::abs(r.Left.log_amplitude()) < 1E-12, "Lost dominant block under similarity");
      require(r.GrowthMatvecs > 1, "Skipped growth check on deficient gauges");
      double const a = norm_frob(r.Left[0][1] * r.Left.lambda_r());
      require(std::abs(a*a - n/weight) < 1E-11, "Wrong local probability on dominant block");

      if (g == 0.)
         continue;
      MixedCanonicalOptions adaptive;
      adaptive.AdaptiveGaugeUpdates = true;
      auto switched = mixed_canonicalize(psi, q, adaptive);
      require(switched.Converged && switched.GaugeSolves > 0 && switched.GrowthMatvecs > 1 &&
              switched.Sweeps >= 48 && switched.Sweeps <= adaptive.MaxSweeps &&
              switched.Left.Basis1().dim(0) == n && std::abs(switched.Left.log_amplitude()) < 1E-12,
              "Adaptive switch failed to recover the dominant block");
      double const b = norm_frob(switched.Left[0][1] * switched.Left.lambda_r());
      require(std::abs(b*b - n/weight) < 1E-11, "Adaptive switch changed the state");

      adaptive.MaxSweeps = 64;
      auto shortRun = mixed_canonicalize(psi, q, adaptive);
      require(shortRun.Sweeps <= adaptive.MaxSweeps &&
              (!shortRun.Converged || shortRun.Left.Basis1().dim(0) == n),
              "Adaptive switch exceeded its budget or selected a weak block");

      MixedCanonicalOptions limited;
      limited.MaxSweeps = 16;
      auto saved = mixed_canonicalize(psi, q, limited);
      require(!saved.Converged && saved.StoredInput && saved.Sweeps <= limited.MaxSweeps &&
              saved.GrowthMatvecs > 1,
              "Accepted a weak block without enough sweeps to retry");
      require(norm_frob(saved.Left[0] - M) == 0. && norm_frob(saved.Right[0] - M) == 0.,
              "Growth check recovery did not preserve the input");
   }
}

void test_support()
{
   // The second block dies away in the thermodynamic limit. Isometries
   // alone would give two identical unit weights if scales were ignored.
   auto psi = markov(0., 0., 0., 1.);
   auto M = psi.get_front();
   M[3] *= 0.8;
   psi.set_front(M);
   QuantumNumber q(psi.GetSymmetryList());
   auto result = mixed_canonicalize(psi, q);
   require(result.Converged, "Transient block did not converge");
   require(result.Left.Basis1().dim(0) == 1 && std::abs(result.Left.log_amplitude()) < 1E-13,
           "Transient block survived canonicalization");
   require(std::abs(trace(result.Right[0][0]) - 1.) < 1E-13, "Wrong block survived");

   // Both blocks separately solve the mixed equation. Even after a
   // nonunitary change of basis the one with larger growth must win.
   for (int weak : {0, 3})
   {
      auto close = markov(0., 0., {0.3, 0.7}, 1., 0.7);
      auto tensor = close.get_front();
      tensor[weak] *= 1. - 1E-5;
      close.set_front(tensor);
      auto pair = mixed_canonicalize(close, q);
      require(pair.Converged, "Nonunitary branches did not converge");
      require(pair.Left.Basis1().dim(0) == 1 && std::abs(pair.Left.log_amplitude()) < 1E-13,
              "Failed to select the dominant block");
      require(std::abs(trace(pair.Right[0][3-weak]) - 1.) < 1E-13,
              "Selected the subdominant block");
   }

   // A caller can lower the numerical support floor or disable acceleration.
   MixedCanonicalOptions opts;
   opts.History = 0;
   opts.RankTolerance = 0;
   auto tiny = mixed_canonicalize(markov(1E-16, 1., 0., 1.), q, opts);
   require(tiny.Converged, "Tiny spectrum did not converge");
   auto const D = tiny.Left.lambda_r();
   require(D.Basis1().dim(0) == 2 && std::abs(D(0,0)(1,1) - 1E-16) < 1E-25,
           "Unexpected cutoff on a resolvable tiny amplitude");
}

void test_sweep_limit()
{
   auto psi = markov(0.4, 0.01, {0.3, 0.7}, 1.);
   QuantumNumber q(psi.GetSymmetryList());
   for (bool seeded : {false, true})
   {
      MixedCanonicalOptions opts;
      opts.MaxSweeps = 1;
      if (seeded)
      {
         auto D = RealDiagonalOperator::make_identity(psi.Basis2());
         D(0,0)(0,0) = 0.6;
         D(0,0)(1,1) = 0.8;
         opts.RightBoundary = D;
      }

      std::ostringstream warning;
      MixedCanonicalResult result;
      {
         RestoreCerr restore{std::cerr.rdbuf(warning.rdbuf())};
         result = mixed_canonicalize(psi, q, opts);
      }
      require(!result.Converged && result.StoredInput && result.Sweeps == 1,
              "Sweep limit was not reported");
      require(warning.str().find("WARNING") != std::string::npos &&
              warning.str().find("mixed canonicalization") != std::string::npos,
              "Missing mixed canonicalization warning");
      require(result.Left.size() == 1 && result.Right.size() == 1 &&
              result.Left.qshift() == q && result.Right.qshift() == q,
              "Missing or invalid cell after sweep limit");
      result.Left.check_structure();
      result.Right.check_structure();
      MatrixOperator L = result.Left.lambda_r(), R = result.Right.lambda_r();
      require(std::abs(norm_frob(L) - 1.) < 1E-12 && norm_frob(L - R) < 1E-12 &&
              std::isfinite(result.Left.log_amplitude()) &&
              result.Left.log_amplitude() == result.Right.log_amplitude(),
              "Inconsistent pair after sweep limit");

      auto [input, seed] = get_left_canonical(result.Left);
      opts.MaxSweeps = MixedCanonicalOptions{}.MaxSweeps;
      opts.RightBoundary = seed;
      auto recovered = mixed_canonicalize(input, q, opts);
      auto const D = recovered.Left.lambda_r();
      require(recovered.Converged && D.Basis1().dim(0) == 2 && std::abs(D(0,0)(1,1) - 0.4) < 3E-12,
              "Did not recover the Markov spectrum with the normal sweep budget");
   }
}

template <typename F>
void reject(F f)
{
   try { f(); }
   catch (std::exception const&) { return; }
   throw std::runtime_error("Invalid input accepted");
}

void test_rejection()
{
   auto psi = markov(0.4, 0.01, {0.3, 0.7}, 1.);
   QuantumNumber q(psi.GetSymmetryList());
   reject([&] { mixed_canonicalize(LinearWavefunction(), q); });
   reject([&] { mixed_canonicalize(markov(0.4, 1., 0., 0.), q); });
   auto bad = psi;
   auto m = bad.get_front();
   m[0](0,0)(0,0) = std::numeric_limits<double>::quiet_NaN();
   bad.set_front(m);
   reject([&] { mixed_canonicalize(bad, q); });
   MixedCanonicalOptions opts;
   opts.MaxSweeps = 0;
   reject([&] { mixed_canonicalize(psi, q, opts); });
   opts = {};
   opts.RankTolerance = 1.;
   reject([&] { mixed_canonicalize(psi, q, opts); });
   opts = {};
   opts.MaxGaugeUpdates = -1;
   reject([&] { mixed_canonicalize(psi, q, opts); });
   opts = {};
   opts.LeftSplit = opts.RightSplit = MatrixOperator::make_identity(psi.Basis1());
   reject([&] { mixed_canonicalize(psi, q, opts); });
}

void test_excessive_cutoff()
{
   auto psi = markov(0.4, 1., 0., 1.);
   QuantumNumber q(psi.GetSymmetryList());
   for (double cutoff : {0.5, 0.99})
   {
      MixedCanonicalOptions opts;
      opts.RankTolerance = cutoff;
      auto saved = mixed_canonicalize(psi, q, opts);
      require(!saved.Converged && saved.StoredInput && saved.MaxDiscardedNorm > 0.39,
              "Excessive cutoff discarded the input state");
      auto recovered = mixed_canonicalize(get_left_canonical(saved.Left).first, q);
      auto const D = recovered.Left.lambda_r();
      require(recovered.Converged && D.Basis1().dim(0) == 2 &&
              std::abs(D(0,0)(1,1) - 0.4) < 1E-13, "Lost a recoverable Schmidt value");
   }
}

void test_neutral()
{
   for (double gap : {1., 0.5, 0.1, 0.01, 0.001})
      for (double small : {0.4, 1E-10, 1E-12})
         check_markov(small, gap, {0.3, 0.7}, 2.);
   for (double angle : {0.3, 0.7, 1.2})
      check_markov(1E-12, 0.001, {0.3, 0.7}, 2., angle);
   // Rotating the preliminary estimate can leave differences between
   // consecutive updates too small for Anderson extrapolation.
   check_markov(1E-10, 0.001, {0.3, 0.7}, 2., 0.766563146);
   check_markov(0., 1., {0.3, 0.7}, 2.);
   check_markov(1E-14, 1., {0., 0.}, 1.);
   check_markov(0.4, 1., {0.3, 0.7}, 1E-150);
   check_markov(0.4, 1., {0.3, 0.7}, 1E150);
}
}

int main()
{
   try
   {
      mp_pheap::InitializeTempPHeap();
      test_mixed_symmetry();
      test_neutral();
      test_dense_cell();
      test_scaled_cell();
      test_scalar_fixed_point();
      test_scalar_recovery();
      test_right_boundary();
      test_gauge_fallback();
      test_hidden_dominant_block();
      test_support();
      test_sweep_limit();
      test_excessive_cutoff();
      test_rejection();
      pheap::Shutdown();
   }
   catch (std::exception const& e)
   {
      std::cerr << e.what() << '\n';
      pheap::Cleanup();
      return 1;
   }
}
