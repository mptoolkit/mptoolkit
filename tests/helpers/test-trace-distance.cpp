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

#include "wavefunction/trace_distance.h"
#include "wavefunction/infinitewavefunctionleft.h"
#include "wavefunction/infinitewavefunctionright.h"
#include "interface/inittemp.h"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

void test_finite_distance();

namespace
{
using Block = LinearAlgebra::Matrix<std::complex<double>>;

void check(double actual, double expected)
{
   if (!(std::abs(actual - expected) < 2E-14))
   {
      std::cerr.precision(17);
      std::cerr << "Expected " << expected << ", got " << actual << '\n';
      throw std::runtime_error("Incorrect infinite MPS distance");
   }
}

InfiniteWavefunctionLeft one_site(StateComponent const& A, QuantumNumber const& shift,
                                  RealDiagonalOperator const& lambda)
{
   LinearWavefunction psi(A.GetSymmetryList());
   psi.push_back(A);
   return InfiniteWavefunctionLeft::ConstructFromOrthogonal(psi, shift, lambda);
}

// A_ij = c_i |i><j| with c = (cos(theta), sin(theta)). This entangled
// state has nonuniform Schmidt values c and mixed eigenvalue cos(theta-phi).
InfiniteWavefunctionLeft pairs(double theta)
{
   SymmetryList sym("Null:Null");
   QuantumNumber q(sym);
   BasisList local(sym);
   for (int i = 0; i < 4; ++i)
      local.push_back(q);
   VectorBasis bond(sym);
   bond.push_back(q, 2);
   StateComponent A(local, bond, bond);
   auto lambda = RealDiagonalOperator::make_identity(bond);
   for (int i = 0; i < 2; ++i)
   {
      auto c = i == 0 ? std::cos(theta) : std::sin(theta);
      lambda(0,0)(i,i) = c;
      for (int j = 0; j < 2; ++j)
      {
         Block m(2, 2, 0.);
         m(i,j) = c;
         A[2*i+j](0,0) = m;
      }
   }
   return one_site(A, q, lambda);
}

InfiniteWavefunctionLeft spin_one(char const* spin)
{
   SymmetryList sym("S:SU(2)");
   BasisList local(sym);
   local.push_back(QuantumNumber(sym, "1"));
   VectorBasis bond(sym);
   bond.push_back(QuantumNumber(sym, spin), 1);
   StateComponent A(local, bond, bond);
   A[0](0,0) = Block(1, 1, 1.);
   auto lambda = RealDiagonalOperator::make_identity(bond);
   lambda *= 1. / std::sqrt(double(bond.total_degree()));
   return one_site(A, QuantumNumber(sym), lambda);
}

// Against a product of even states the mixed transfer is sqrt(0.6) times
// a parity flip. The two shifts disagree on one cell and close on two.
void test_cyclic_shift()
{
   SymmetryList sym("P:Z2");
   QuantumNumber even(sym), odd(sym, "-1");
   BasisList local(sym);
   local.push_back(even);
   local.push_back(odd);
   local.push_back(odd);
   VectorBasis bond(sym);
   bond.push_back(even, 1);
   StateComponent A(local, bond, bond);
   A[0](0,0) = Block(1, 1, 1.);
   auto a = one_site(A, even, RealDiagonalOperator::make_identity(bond));

   bond.push_back(odd, 1);
   StateComponent B(local, delta_shift(bond, odd), bond);
   B[0](0,1) = B[0](1,0) = Block(1, 1, std::sqrt(0.6));
   B[1](0,0) = B[2](1,1) = Block(1, 1, std::sqrt(0.4));
   auto lambda = RealDiagonalOperator::make_identity(bond);
   lambda *= 1. / std::sqrt(2.);
   auto b = one_site(B, odd, lambda);
   check(trace_distance(a, b), std::sqrt(0.4));
   check(trace_distance(b, a), std::sqrt(0.4));
   check(trace_distance(a, b, 3), std::sqrt(1. - std::pow(0.6, 3)));
   check(trace_distance(repeat(a, 2), b), 0.8);
   check(trace_distance(repeat(a, 2), b, 1), std::sqrt(0.4));
}

// Kraus matrices I/sqrt(2), X/sqrt(2), t Z, with a common normalization.
// The last term splits the two leading sector eigenvalues below roundoff.
InfiniteWavefunctionLeft parity_pair(double t)
{
   SymmetryList sym("P:Z2");
   QuantumNumber even(sym), odd(sym, "-1");
   BasisList local(sym);
   local.push_back(even);
   local.push_back(odd);
   local.push_back(even);
   VectorBasis bond(sym);
   bond.push_back(even, 1);
   bond.push_back(odd, 1);
   StateComponent A(local, bond, bond);
   double const scale = 1. / std::hypot(1., t);
   A[0](0,0) = A[0](1,1) = Block(1, 1, scale / std::sqrt(2.));
   A[1](0,1) = A[1](1,0) = Block(1, 1, scale / std::sqrt(2.));
   A[2](0,0) = Block(1, 1, scale * t);
   A[2](1,1) = Block(1, 1, -scale * t);
   auto lambda = RealDiagonalOperator::make_identity(bond);
   lambda *= 1. / std::sqrt(2.);
   return one_site(A, even, lambda);
}

void test_close_sectors()
{
   // For t and u, the sector distances are |t +/- u| divided by
   // hypot(1,t) hypot(1,u). Reversing u exchanges the winning sector.
   double const t = 1E-9;
   auto a = parity_pair(t);
   for (double sign : {1., -1.})
   {
      check(trace_distance(a, parity_pair(sign*t)), 0.);
      auto b = parity_pair(sign*2*t);
      check(trace_distance(a, b), t);
      check(trace_distance(b, a, 4), 2*t);
   }
}

// The scalar sector (d) is visited first but has zero or tiny weight.
// The other sector (0.9) connects charge 1 in A to charge 0 in B.
void test_losing_sector()
{
   SymmetryList sym("N:U(1)");
   QuantumNumber zero(sym), one(sym, "1");
   BasisList local(zero);
   local.push_back(zero);
   local.push_back(QuantumNumber(sym, "-1"));
   local.push_back(one);
   VectorBasis bond(sym);
   bond.push_back(one, 1);
   StateComponent A(local, bond, bond);
   A[0](0,0) = Block(1, 1, 1.);
   auto a = one_site(A, zero, RealDiagonalOperator::make_identity(bond));

   VectorBasis both(sym);
   both.push_back(zero, 1);
   both.push_back(one, 1);
   auto competitor = [&](double d, double t)
   {
      // The fixed point has Schmidt ratio t. A roundoff-sized error
      // in the small value spoils the scalar sector's relative residual.
      double const g = std::sqrt(1. - d*d);
      StateComponent B(local, both, both);
      B[0](0,0) = Block(1, 1, 0.9);
      B[0](1,1) = Block(1, 1, d);
      B[1](0,0) = Block(1, 1, std::sqrt(0.19 - g*g*t*t));
      B[2](0,1) = Block(1, 1, g);
      B[3](1,0) = Block(1, 1, g*t);
      auto lambda = RealDiagonalOperator::make_identity(both);
      lambda(1,1)(0,0) = t == 0 ? 0. : t + std::numeric_limits<double>::epsilon();
      return one_site(B, zero, lambda);
   };
   // The nearly tied sector survives eigenvalue pruning.
   for (double d : {0.6, 0.9 - 1E-11})
      for (double t : {1E-9, 0.})
      {
         auto b = competitor(d, t);
         check(trace_distance(a, b), std::sqrt(0.19));
         check(trace_distance(b, a), std::sqrt(0.19));
      }

   // An inconsistent residual on the only leading sector must still fail.
   auto invalid = competitor(0.95, 1E-9);
   try { trace_distance(a, invalid); }
   catch (std::runtime_error const&) { return; }
   throw std::runtime_error("Accepted an inconsistent leading residual");
}

// The same product state occurs at two virtual charges in B, but only
// charge zero has Schmidt weight. Both mixed sectors tie in magnitude.
void test_tied_sectors()
{
   SymmetryList sym("N:U(1)");
   QuantumNumber zero(sym), one(sym, "1");
   BasisList local(zero);
   local.push_back(zero);
   VectorBasis bond(sym);
   bond.push_back(zero, 1);
   StateComponent A(local, bond, bond);
   A[0](0,0) = Block(1, 1, 1.);
   auto a = one_site(A, zero, RealDiagonalOperator::make_identity(bond));

   bond.push_back(one, 1);
   StateComponent B(local, bond, bond);
   B[0](0,0) = B[0](1,1) = Block(1, 1, 1.);
   auto lambda = RealDiagonalOperator::make_identity(bond);
   lambda(1,1)(0,0) = 0.;
   auto b = one_site(B, zero, lambda);
   check(trace_distance(b, b), 0.);
   check(trace_distance(a, b), 0.);

   StateComponent C(local, A.Basis1(), A.Basis2());
   C[0](0,0) = Block(1, 1, std::cos(0.3));
   C[1](0,0) = Block(1, 1, std::sin(0.3));
   auto c = one_site(C, zero, RealDiagonalOperator::make_identity(C.Basis2()));
   check(trace_distance(c, b), std::sin(0.3));
   check(trace_distance(b, c), std::sin(0.3));

   // Only charge one now reaches the maximum. A tiny positive weight
   // still defines a residual, whereas an exact zero does not.
   B[0](0,0) = Block(1, 1, 0.6);
   B[1](0,0) = Block(1, 1, 0.8);
   lambda(1,1)(0,0) = 1E-9;
   check(trace_distance(a, one_site(B, zero, lambda)), 0.);
   lambda(1,1)(0,0) = 0.;
   try { trace_distance(a, one_site(B, zero, lambda)); }
   catch (std::runtime_error const&) { return; }
   throw std::runtime_error("Accepted a leading sector with no Schmidt support");
}

// Z_3 distinguishes the charge on the ket from its dual.
InfiniteWavefunctionLeft clock_product(char const* charge)
{
   SymmetryList sym("P:Z_3");
   QuantumNumber zero(sym);
   BasisList local(sym);
   local.push_back(zero);
   VectorBasis bond(sym);
   bond.push_back(QuantumNumber(sym, charge), 1);
   StateComponent A(local, bond, bond);
   A[0](0,0) = Block(1, 1, 1.);
   return one_site(A, zero, RealDiagonalOperator::make_identity(bond));
}

struct BrokenState : InfiniteWavefunctionLeft
{
   explicit BrokenState(InfiniteWavefunctionLeft const& psi) : InfiniteWavefunctionLeft(psi) {}
   using CanonicalWavefunctionBase::set;
   using CanonicalWavefunctionBase::set_lambda;
};

void reject(InfiniteWavefunctionLeft const& a, InfiniteWavefunctionLeft const& b)
{
   try { trace_distance(a, b); }
   catch (std::invalid_argument const&) { return; }
   throw std::runtime_error("Accepted invalid infinite MPS inputs");
}

void test_infinite_distance()
{
   auto a = pairs(0.3);
   auto b = pairs(0.3 + 1E-12);
   b.scale({0., -3.});
   check(trace_distance(a, a), 0.);
   check(trace_distance(a, b), 1E-12);
   check(trace_distance(repeat(a, 2), repeat(b, 3)), std::sqrt(6.) * 1E-12);
   check(trace_distance(repeat(a, 2), repeat(b, 3), 1), 1E-12);
   check(trace_distance(repeat(a, 2), repeat(b, 3), 4), 2E-12);
   check(trace_distance(a, InfiniteWavefunctionLeft(InfiniteWavefunctionRight(b))), 1E-12);
   check(trace_distance(a, pairs(0.7)), std::sin(0.4));
   // The squared overlap rounds away in 1 - F^2 on this long cell.
   check(trace_distance(a, repeat(pairs(1.4), 32), 1), std::sin(1.1));

   // Physical spin 1, virtual spin 1/2 vs 1. The mixed sectors have
   // eigenvalues sqrt(6)/3 and -sqrt(6)/6, with no scalar sector.
   auto half = spin_one("1/2");
   auto one = spin_one("1");
   check(trace_distance(half, one), 1. / std::sqrt(3.));
   check(trace_distance(one, half), 1. / std::sqrt(3.));
   test_cyclic_shift();
   test_close_sectors();
   test_losing_sector();
   test_tied_sectors();
   check(trace_distance(clock_product("1"), clock_product("1")), 0.);
   check(trace_distance(clock_product("0"), clock_product("1")), 0.);
   check(trace_distance(clock_product("1"), clock_product("0")), 0.);

   reject(a, half);
   reject(a, InfiniteWavefunctionLeft());
   BrokenState bad(a);
   bad.set(0, 2. * a[0]);
   reject(bad, a);
   reject(a, bad);
   BrokenState wrong_density(repeat(a, 2));
   auto lambda = a.lambda_r();
   lambda *= 2.;
   wrong_density.set_lambda(1, lambda);
   reject(a, wrong_density);
}
}

int main()
{
   try
   {
      mp_pheap::InitializeTempPHeap();
      test_finite_distance();
      test_infinite_distance();
      pheap::Shutdown();
   }
   catch (std::exception const& e)
   {
      std::cerr << e.what() << '\n';
      pheap::Cleanup();
      return 1;
   }
}
