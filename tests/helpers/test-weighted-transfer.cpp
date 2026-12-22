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

#include "interface/inittemp.h"
#include "mp-algorithms/transfer.h"
#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{
using Complex = std::complex<double>;
using Block = LinearAlgebra::Matrix<Complex>;

void require(bool ok, char const* message)
{
   if (!ok)
      throw std::runtime_error(message);
}

// A reflecting random walk with stationary weights proportional to 0.7^j.
// The cell carries charge 1. Translating all virtual charges changes the
// mixed sector, and the phase on each link is a diagonal unitary gauge.
InfiniteWavefunctionLeft walk(int n, int offset, double gauge, Complex phase, double rate = 0.3)
{
   SymmetryList sym("N:U(1)");
   QuantumNumber shift(sym, "1");
   BasisList local(sym);
   for (int i = 0; i < 3; ++i)
      local.push_back(QuantumNumber(sym, std::to_string(i)));
   VectorBasis bond(sym);
   for (int j = 0; j < n; ++j)
      bond.push_back(QuantumNumber(sym, std::to_string(offset+j)), 1);
   StateComponent A(local, delta_shift(bond, shift), bond);
   auto D = RealDiagonalOperator::make_identity(bond);
   for (int j = 0; j < n; ++j)
   {
      double const down = j == 0 ? 0 : rate;
      double const up = j == n-1 ? 0 : 0.7 * rate;
      if (j > 0)
         A[0](j-1,j) = Block(1, 1, phase * std::polar(std::sqrt(down), gauge));
      A[1](j,j) = Block(1, 1, phase * std::sqrt(1 - down - up));
      if (j < n-1)
         A[2](j+1,j) = Block(1, 1, phase * std::polar(std::sqrt(up), -gauge));
      // With no hopping every distribution is stationary. Keep one
      // supported charge so we can exercise the zero-seed fallback.
      D(j,j)(0,0) = rate == 0 ? double(j == 0)
         : std::sqrt(0.3 * std::pow(0.7, j) / (1 - std::pow(0.7, n)));
   }
   LinearWavefunction psi(sym);
   psi.push_back(A);
   return InfiniteWavefunctionLeft::ConstructFromOrthogonal(psi, shift, D);
}

InfiniteWavefunctionLeft spin_one(char const* spin)
{
   SymmetryList sym("S:SU(2)");
   VectorBasis bond(sym);
   bond.push_back(QuantumNumber(sym, spin), 1);
   StateComponent A(BasisList(QuantumNumber(sym, "1")), bond, bond);
   A[0](0,0) = Block(1, 1, 1.);
   auto D = RealDiagonalOperator::make_identity(bond);
   D *= 1. / std::sqrt(double(bond.total_degree()));
   LinearWavefunction psi(sym);
   psi.push_back(A);
   return InfiniteWavefunctionLeft::ConstructFromOrthogonal(psi, QuantumNumber(sym), D);
}

// The two walks use orthogonal physical states for the upward hop. The
// scalar mixed transfer is a Jordan block with both diagonal entries 1/2.
InfiniteWavefunctionLeft two_state_walk(int up)
{
   SymmetryList sym("N:U(1)");
   BasisList local(sym);
   for (char const* q : {"-1", "0", "1", "1"})
      local.push_back(QuantumNumber(sym, q));
   VectorBasis bond(sym);
   bond.push_back(QuantumNumber(sym, "0"), 1);
   bond.push_back(QuantumNumber(sym, "1"), 1);
   StateComponent A(local, bond, bond);
   Block const hop(1, 1, std::sqrt(0.5));
   A[0](0,1) = hop;
   A[1](0,0) = hop;
   A[1](1,1) = hop;
   A[up](1,0) = hop;
   auto D = RealDiagonalOperator::make_identity(bond);
   D *= std::sqrt(0.5);
   LinearWavefunction psi(sym);
   psi.push_back(A);
   return InfiniteWavefunctionLeft::ConstructFromOrthogonal(psi, QuantumNumber(sym), D);
}

Complex check_pair(InfiniteWavefunctionLeft const& a, InfiniteWavefunctionLeft const& b,
                   QuantumNumber const& sector, double tol)
{
   auto const [e, L, R] = get_transfer_eigenpair(a, b, sector, tol);
   auto const A = get_left_canonical(a).first;
   auto const B = get_left_canonical(b).first;
   auto const U = delta_shift(L, adjoint(a.qshift()));
   auto const V = delta_shift(R, a.qshift());
   require(std::abs(inner_prod(V, L) - 1.) < 1E-12, "Wrong biorthogonal normalization");
   require(std::abs(norm_frob(R) - 1.) < 1E-12, "Wrong right normalization");
   auto const TU = inject_left(L, A, B);
   auto const TV = inject_right(R, A, B);
   require(norm_frob(TU - e * U) < 10 * tol * norm_frob(L), "Large left residual");
   require(norm_frob(TV - std::conj(e) * V) < 10 * tol, "Large right residual");
   require(std::abs(inner_prod(R, TU) - e) < 1E-12, "Missing two-sided quotient");
   return e;
}

void test_transfer()
{
   Complex const phase(0.6, 0.8);
   auto a = walk(22, 1, 0., 1.);
   auto b = walk(22, 0, 0.43, phase);
   QuantumNumber q(a.GetSymmetryList(), "1");
   // A loose first solve should still give the phase accurately.
   require(std::abs(check_pair(a, b, q, 1E-7) - phase) < 1E-11, "Incorrect phase");
   require(std::abs(get_transfer_overlap(a, b, q, 1E-7) - phase) < 1E-11,
           "Inaccurate Schmidt-weighted overlap");
   require(std::abs(check_pair(b, a, adjoint(q), 1E-13) - std::conj(phase)) < 1E-12,
           "Incorrect reversed phase");

   // A narrower walk also changes the stationary distribution. The
   // weighted matrix is now just a seed. Compare with an independent solve.
   auto c = walk(17, 0, 0.13, phase, 0.2);
   auto const A = get_left_canonical(a).first;
   auto const C = get_left_canonical(c).first;
   auto const I = ProductMPO::make_identity(ExtractLocalBasis(A), q);
   auto const ref = std::get<0>(get_right_transfer_eigenvector(A, C, a.qshift(), I));
   require(std::abs(check_pair(a, c, q, 1E-13) - std::conj(ref)) < 1E-12,
           "Wrong eigenvalue for unequal bonds");

   auto slow = walk(2, 0, 0.37, phase, 1E-8);
   auto other = walk(2, 1, 0., 1., 1E-8);
   require(std::abs(check_pair(other, slow, q, 1E-13) - phase) < 1E-12,
           "Wrong mode for nearly coincident eigenvalues");

   auto single = walk(1, 1, 0., 1.);
   auto padded = walk(2, 0, 0., phase, 0.);
   QuantumNumber scalar(a.GetSymmetryList());
   require(std::abs(check_pair(single, padded, scalar, 1E-13) - phase) < 1E-12,
           "Failed to solve independently without Schmidt support");
   require(std::abs(get_transfer_overlap(single, padded, scalar) - phase) < 1E-12,
           "Failed to preserve the Ritz value without Schmidt support");

   // The eigenvalue exists but the exact eigenmatrices have zero pairing.
   auto x = two_state_walk(2);
   auto y = two_state_walk(3);
   require(std::abs(get_transfer_overlap(x, y, scalar) - 0.5) < 1E-12,
           "Wrong overlap for a defective transfer");
   bool rejected = false;
   try
   {
      get_transfer_eigenpair(x, y, scalar);
   }
   catch (std::runtime_error const&)
   {
      rejected = true;
   }
   require(rejected, "Normalized a defective eigenpair with vanishing pairing");

   auto half = spin_one("1/2");
   auto one = spin_one("1");
   QuantumNumber spin(half.GetSymmetryList(), "1/2");
   require(std::abs(std::abs(check_pair(half, one, spin, 1E-13)) - std::sqrt(2./3.)) < 1E-12,
           "Incorrect SU(2) eigenpair");
}
}

int main()
{
   try
   {
      mp_pheap::InitializeTempPHeap();
      test_transfer();
      pheap::Shutdown();
   }
   catch (std::exception const& e)
   {
      std::cerr << e.what() << '\n';
      pheap::Cleanup();
      return 1;
   }
}
