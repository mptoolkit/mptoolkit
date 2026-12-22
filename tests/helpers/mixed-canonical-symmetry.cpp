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
#include "tensor/tensor_eigen.h"
#include <cmath>
#include <complex>
#include <initializer_list>
#include <stdexcept>
#include <utility>

namespace
{
using Complex = std::complex<double>;
using Block = LinearAlgebra::Matrix<Complex>;
constexpr double Tol = 1e-12;

void require(bool condition, char const* message)
{
   if (!condition)
      throw std::runtime_error(message);
}

// For one reduced Schmidt value per charge, compare by charge
// so the test is independent of the sector ordering chosen by the SVD.
void spectrum(RealDiagonalOperator const& C,
              std::initializer_list<std::pair<QuantumNumber, double>> expected)
{
   auto const& basis = C.Basis1();
   require(basis.size() == expected.size(), "Unexpected number of Schmidt sectors");
   MatrixOperator D(basis, basis);
   for (auto const& [q, value] : expected)
   {
      int j = basis.find_first(q);
      require(j >= 0 && basis.dim(j) == 1, "Missing or repeated Schmidt sector");
      D(j,j) = Block(1, 1, value);
   }
   require(norm_frob(MatrixOperator(C) - D) < 2e-14, "Wrong Schmidt spectrum");
}

InfiniteWavefunctionLeft check_cell(LinearWavefunction const& psi, QuantumNumber const& shift,
                                    double scale)
{
   auto const result = mixed_canonicalize(psi, shift);
   require(result.Converged, "Symmetry test did not converge");
   auto const& L = result.Left;
   auto const& R = result.Right;
   require(L.size() == int(psi.size()) && R.size() == L.size(), "Changed unit cell length");
   require(L.qshift() == shift && R.qshift() == shift, "Wrong unit cell shift");
   require(std::abs(L.log_amplitude() - std::log(scale)) < Tol &&
           std::abs(R.log_amplitude() - std::log(scale)) < Tol, "Wrong amplitude per cell");
   require(L.Basis1() == delta_shift(L.Basis2(), shift), "Shifted boundary bases disagree");
   require(norm_frob(MatrixOperator(L.lambda_l()) -
                     MatrixOperator(delta_shift(L.lambda_r(), shift))) < Tol,
           "Shifted Schmidt operators disagree");
   for (int i = 0; i <= L.size(); ++i)
   {
      MatrixOperator C = L.lambda(i);
      MatrixOperator D = R.lambda(i);
      require(C.Basis1() == D.Basis1() && norm_frob(C - D) < Tol, "Left/right spectra disagree");
      require(std::abs(norm_frob(C) - 1) < Tol, "Unnormalized Schmidt spectrum");
      if (i == L.size())
         break;
      auto const a = L[i];
      auto const b = R[i];
      auto const I = MatrixOperator::make_identity(a.Basis1());
      auto const J = MatrixOperator::make_identity(a.Basis2());
      require(norm_frob(operator_prod(herm(a), I, a) - J) < Tol, "Failed left isometry");
      require(norm_frob(operator_prod(b, J, herm(b)) - I) < Tol, "Failed right isometry");
      require(norm_frob(a * L.lambda(i+1) - C * b) < Tol, "Mixed canonical tensors disagree");
   }
   return L;
}

void shifted_dimer(double tiny)
{
   SymmetryList sym("N:U(1)");
   QuantumNumber zero(sym), one(sym, "1"), two(sym, "2"), minus(sym, "-1");
   BasisList first(zero), second(zero);
   first.push_back(one);
   first.push_back(minus);
   second.push_back(one);
   second.push_back(two);
   VectorBasis middle(second);
   StateComponent a(first, VectorBasis(BasisList(one)), middle);
   StateComponent b(second, middle, VectorBasis(BasisList(zero)));
   // 3i |0,1> + 4 |1,0> + 5 tiny |-1,2>, with a nonunitary bond gauge.
   // At tiny = 0 the charge-two block is allowed but absent in both tensors.
   a[0](0,1) = Block(1, 1, Complex(0,6));
   a[1](0,0) = Block(1, 1, 1.);
   b[1](1,0) = Block(1, 1, 0.5);
   b[0](0,0) = Block(1, 1, 4.);
   if (tiny != 0)
   {
      a[2](0,2) = Block(1, 1, 5*tiny);
      b[2](2,0) = Block(1, 1, 1.);
   }
   LinearWavefunction psi(sym);
   psi.push_back(a);
   psi.push_back(b);
   auto L = check_cell(psi, one, 5.);
   spectrum(L.lambda_l(), {{one, 1.}});
   spectrum(L.lambda_r(), {{zero, 1.}});
   if (tiny == 0)
      spectrum(L.lambda(1), {{zero, 0.8}, {one, 0.6}});
   else
      spectrum(L.lambda(1), {{zero, 0.8}, {one, 0.6}, {two, tiny}});
   // The spectrum alone cannot detect conjugating the input amplitudes.
   auto const x = prod(L[0][0], L[1][1], one);
   auto const y = prod(L[0][1], L[1][0], one);
   require(norm_frob(4.*x - Complex(0,3)*y) < Tol, "Changed dimer relative phase");

   // Move the same entanglement across the shifted unit-cell boundary.
   LinearWavefunction rotated(sym);
   rotated.push_back(b);
   rotated.push_back(delta_shift(a, adjoint(one)));
   auto M = check_cell(rotated, one, 5.);
   spectrum(M.lambda(1), {{zero, 1.}});
   if (tiny == 0)
      spectrum(M.lambda_r(), {{minus, 0.8}, {zero, 0.6}});
   else
      spectrum(M.lambda_r(), {{minus, 0.8}, {zero, 0.6}, {one, tiny}});
}

// A one-site charge shift with a slow transfer mode and a nontrivial
// multiplicity at both ends. P_ij = (1-gap) delta_ij + gap c_i^2 is
// column stochastic with stationary weights c_i^2. Conjugating its Kraus
// matrices by diag(d) changes both gauges but leaves the spectrum c.
void shifted_markov()
{
   constexpr int m = 8;
   constexpr double gap = 0.02;
   SymmetryList sym("N:U(1)");
   QuantumNumber zero(sym), one(sym, "1");
   VectorBasis left(sym), right(sym);
   left.push_back(one, m);
   right.push_back(zero, m);
   BasisList local(sym);
   for (int k = 0; k < m*m; ++k)
      local.push_back(one);
   auto c = [](int i) { return std::sqrt(2. * (m-i) / (m*(m+1))); };
   auto run = [&](auto d, MixedCanonicalOptions const& options)
   {
      StateComponent M(local, left, right);
      for (int i = 0; i < m; ++i)
         for (int j = 0; j < m; ++j)
         {
            double p = gap*c(i)*c(i) + (i == j ? 1.-gap : 0.);
            Block block(m, m, 0.);
            block(i,j) = std::sqrt(p) * d(j) / d(i);
            M[m*i+j](0,0) = block;
         }
      LinearWavefunction psi(sym);
      psi.push_back(M);
      auto result = mixed_canonicalize(psi, one, options);
      require(result.Converged && !result.StoredInput, "Shifted Markov cell did not converge");
      require(result.Left.Basis1() == left && result.Left.Basis2() == right &&
              result.Left.qshift() == one, "Changed shifted Markov support");
      auto const L = result.Left.lambda_l();
      auto const R = result.Right.lambda_r();
      for (int i = 0; i < m; ++i)
         require(std::abs(L(0,0)(i,i)-c(i)) < Tol && std::abs(R(0,0)(i,i)-c(i)) < Tol,
                 "Wrong shifted Markov Schmidt weights");
      return result;
   };

   auto gauge = [](int i) { return 1. + 0.25*i; };
   auto cold = run(gauge, {});
   require(cold.GaugeSolves > 0 && cold.GaugeMatvecs > 0, "Cold gauge eigensolve was skipped");
   MixedCanonicalOptions adaptive;
   adaptive.AdaptiveGaugeUpdates = true;
   auto fast = run(gauge, adaptive);
   require(fast.GaugeSolves == 0 && fast.GrowthMatvecs == 0,
           "Adaptive solve interrupted fast ordinary sweeps");

   // d=1 gives column isometries and d=c gives row isometries. A cyclic
   // permutation on the opposite leg distinguishes the two polar factors.
   Block Z(m, m, 0.);
   for (int i = 0; i < m; ++i)
      Z(i,(i+1)%m) = Complex(0., c(i));
   MixedCanonicalOptions forward, backward;
   forward.RightSplit.emplace(right, right);
   (*forward.RightSplit)(0,0) = Z;
   backward.LeftSplit.emplace(left, left);
   (*backward.LeftSplit)(0,0) = herm(Z);
   auto a = run([](int) { return 1.; }, forward);
   auto b = run(c, backward);
   require(a.GaugeSolves == 0 && b.GaugeSolves == 0, "Exact shifted split required a gauge eigensolve");
   require(!cold.GrowthMatvecs && !a.GrowthMatvecs && !b.GrowthMatvecs,
           "Full-support gauges required an extra growth check");
}

// The original norm transfer has a nonzero shift and would overflow on
// the first tensor if we scaled the result after contracting both legs.
void shifted_growth()
{
   SymmetryList sym("N:U(1)");
   QuantumNumber zero(sym), one(sym, "1");
   VectorBasis left(sym), right(sym);
   left.push_back(one, 2);
   right.push_back(zero, 2);
   BasisList local(one);
   local.push_back(one);
   StateComponent a(local, left, right);
   StateComponent b(BasisList(zero), right, right);
   b[0](0,0) = Block(2, 2, 0.);
   for (int i = 0; i < 2; ++i)
   {
      a[i](0,0) = Block(2, 2, 0.);
      a[i](0,0)(i,i) = 1E200;
      b[0](0,0)(i,i) = i == 0 ? 1E-200 : 0.8E-200;
   }
   LinearWavefunction psi(sym);
   psi.push_back(a);
   psi.push_back(b);
   MixedCanonicalOptions opts;
   opts.RightSplit.emplace(right, right);
   (*opts.RightSplit)(0,0) = Block(2, 2, 0.);
   (*opts.RightSplit)(0,0)(1,1) = 1.;
   auto pair = mixed_canonicalize(psi, one, opts);
   require(pair.Converged && pair.GrowthMatvecs > 1 && pair.Left.qshift() == one &&
           pair.Left.Basis1().dim(0) == 1 && std::abs(pair.Left.log_amplitude()) < 1E-12,
           "Incorrect growth of a rescaled, shifted unit cell");
}

// The first site annihilates charge one. Squaring the unreachable entry
// at the second site overflows, even though the cell has unit amplitude.
void unreachable_sector()
{
   SymmetryList sym("N:U(1)");
   QuantumNumber zero(sym), one(sym, "1");
   VectorBasis bond(sym);
   bond.push_back(zero, 1);
   bond.push_back(one, 1);
   StateComponent a(BasisList(zero), bond, bond), b(BasisList(zero), bond, bond);
   a[0](0,0) = Block(1, 1, 1.);
   b[0](0,0) = Block(1, 1, 1.);
   b[0](1,1) = Block(1, 1, 1E160);
   LinearWavefunction psi(sym);
   psi.push_back(a);
   psi.push_back(b);
   MixedCanonicalOptions opts;
   opts.RightSplit.emplace(bond, bond);
   (*opts.RightSplit)(0,0) = Block(1, 1, 1.);
   auto pair = mixed_canonicalize(psi, zero, opts);
   require(pair.Converged && pair.GrowthMatvecs > 1 && std::abs(pair.Left.log_amplitude()) < Tol,
           "Large unreachable block invalidated the growth check");
   spectrum(pair.Left.lambda_r(), {{zero, 1.}});
}

// Both orientations have rectangular blocks, repeated charges and an
// allowed but missing block. Compare the trial factors through their
// Gram matrices, independently of the isometry or singular-vector gauge.
void test_trial_factors()
{
   SymmetryList sym("S:SU(2)");
   QuantumNumber zero(sym), half(sym, "1/2"), one(sym, "1");
   VectorBasis x(sym), y(sym);
   x.push_back(zero, 2);
   x.push_back(half, 1);
   x.push_back(zero, 1);
   x.push_back(one, 1);
   y.push_back(half, 2);
   y.push_back(one, 2);
   y.push_back(zero, 1);
   y.push_back(half, 1);
   MatrixOperator M(x, y);
   M(0,2) = Block(2, 1, Complex(0.2, 0.3));
   M(2,2) = Block(1, 1, 0.4);
   M(1,0) = Block(1, 2, Complex(0.1, -0.2));
   M(1,3) = Block(1, 1, 0.5);
   auto R = QR_FactorizeR(M);
   auto L = LQ_FactorizeL(M);
   require(norm_frob(herm(M)*M - herm(R)*R) < Tol, "Wrong trial QR factor");
   require(norm_frob(M*herm(M) - L*herm(L)) < Tol, "Wrong trial LQ factor");

   M(3,1) = Block(1, 2, 0.);
   MatrixOperator U, Vh;
   RealDiagonalOperator D, E;
   SingularValueDecompositionLeft(M, U, D);
   SingularValueDecompositionRight(M, E, Vh);
   MatrixOperator A = U * D, B = E * Vh;
   require(norm_frob(M*herm(M) - A*herm(A)) < Tol, "Wrong left singular subspace");
   require(norm_frob(herm(M)*M - herm(B)*B) < Tol, "Wrong right singular subspace");
}

void shifted_fixed_points()
{
   // One physical charge per cell. The two virtual sectors close only
   // after the shift and carry independent scalar fixed operators.
   SymmetryList sym("N:U(1)");
   QuantumNumber zero(sym), one(sym, "1"), two(sym, "2");
   VectorBasis left(sym), right(sym);
   left.push_back(one, 1);
   left.push_back(two, 1);
   right.push_back(zero, 1);
   right.push_back(one, 1);
   BasisList local(one);
   local.push_back(one);
   StateComponent a(local, left, right);
   a[0](0,0) = Block(1, 1, 1.);
   a[1](1,1) = Block(1, 1, 1.);
   LinearWavefunction psi(sym);
   psi.push_back(a);
   for (bool fromLeft : {false, true})
   {
      MixedCanonicalOptions opts;
      auto& split = fromLeft ? opts.LeftSplit : opts.RightSplit;
      auto const& bond = fromLeft ? left : right;
      split.emplace(bond, bond);
      (*split)(0,0) = Block(1, 1, 1.);
      (*split)(1,1) = Block(1, 1, 5E-13);
      try
      {
         mixed_canonicalize(psi, one, opts);
      }
      catch (DegenerateScalarFixedPoint const&)
      {
         continue;
      }
      throw std::runtime_error("Missed a shifted scalar fixed point with a tiny split weight");
   }
}

void odd_fixed_point()
{
   // Kraus matrices sqrt(.65) I and sqrt(.35) X. The fixed X is odd.
   // The second scalar eigenvalue is 0.30.
   SymmetryList sym("P:Z2");
   QuantumNumber even(sym), odd(sym, "-1");
   VectorBasis bond(sym);
   bond.push_back(even, 1);
   bond.push_back(odd, 1);
   BasisList local(even);
   local.push_back(odd);
   StateComponent a(local, bond, bond);
   a[0](0,0) = a[0](1,1) = Block(1, 1, std::sqrt(0.65));
   a[1](0,1) = a[1](1,0) = Block(1, 1, std::sqrt(0.35));
   LinearWavefunction psi(sym);
   psi.push_back(a);
   auto l = check_cell(psi, even, 1.);
   require(l.Basis1().size() == 2, "An odd fixed mode changed the support");
}

void spin_examples()
{
   SymmetryList sym("S:SU(2)");
   QuantumNumber zero(sym), half(sym, "1/2"), one(sym, "1");
   VectorBasis singlet{BasisList(zero)}, doublet{BasisList(half)};
   BasisList local(zero);
   local.push_back(half);
   VectorBasis middle(local);
   StateComponent a(local, singlet, middle);
   StateComponent b(local, middle, singlet);
   // Singlets from two spin-zero or two spin-half sites. The doublet
   // carries total weight 9/25 split equally over its two projections.
   a[0](0,0) = Block(1, 1, 4.);
   a[1](0,1) = Block(1, 1, 3.);
   b[0](0,0) = Block(1, 1, 1.);
   b[1](1,0) = Block(1, 1, 1.);
   LinearWavefunction psi(sym);
   psi.push_back(a);
   psi.push_back(b);
   auto L = check_cell(psi, zero, 5.);
   spectrum(L.lambda(1), {{zero, 0.8}, {half, 0.6 / std::sqrt(2.)}});

   StateComponent s(BasisList(one), doublet, doublet);
   s[0](0,0) = Block(1, 1, Complex(0,-2));
   LinearWavefunction aklt(sym);
   aklt.push_back(s);
   spectrum(check_cell(aklt, zero, 2.).lambda_r(), {{half, 1. / std::sqrt(2.)}});
}
}

void test_mixed_symmetry()
{
   test_trial_factors();
   shifted_dimer(0.);
   shifted_dimer(1e-12);
   shifted_markov();
   shifted_growth();
   unreachable_sector();
   shifted_fixed_points();
   odd_fixed_point();
   spin_examples();
}
