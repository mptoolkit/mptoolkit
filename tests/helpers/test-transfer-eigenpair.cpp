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

// A reflecting walk on 22 charges has a simple dominant mode and needs
// Arnoldi restarts. Phases on the hops are a diagonal gauge change, so
// the dominant mixed eigenvalue is exactly the common phase factor.
LinearWavefunction walk(double gauge, Complex phase)
{
   SymmetryList sym("N:U(1)");
   BasisList local(sym);
   for (int i = -1; i <= 1; ++i)
      local.push_back(QuantumNumber(sym, std::to_string(i)));
   VectorBasis bond(sym);
   int const n = 22;
   for (int i = 0; i < n; ++i)
      bond.push_back(QuantumNumber(sym, std::to_string(i)), 1);
   StateComponent A(local, bond, bond);
   for (int j = 0; j < n; ++j)
   {
      double const down = j == 0 ? 0 : 0.30;
      double const up = j == n-1 ? 0 : 0.21;
      if (j > 0)
         A[0](j-1,j) = Block(1, 1, phase * std::polar(std::sqrt(down), gauge));
      A[1](j,j) = Block(1, 1, phase * std::sqrt(1 - down - up));
      if (j < n-1)
         A[2](j+1,j) = Block(1, 1, phase * std::polar(std::sqrt(up), -gauge));
   }
   LinearWavefunction psi(sym);
   psi.push_back(A);
   return psi;
}

void test_transfer()
{
   Complex const phase(0.6, 0.8);
   auto a = walk(0., 1.);
   auto b = walk(0.43, phase);
   QuantumNumber shift(a.GetSymmetryList());
   double const tol = 1E-5;

   auto check = [&](auto const& pair)
   {
      auto const& [e, L, R] = pair;
      // Just loosening the matching check would accept the inaccurate
      // first Ritz value for this pair.
      require(std::abs(e - phase) < 1E-10, "Wrong transfer eigenvalue");
      require(std::abs(inner_prod(R, L) - 1.) < 1E-12, "Wrong biorthogonal normalization");
      require(std::abs(norm_frob(R) - 1.) < 1E-12, "Wrong right normalization");
      require(norm_frob(inject_left(L, a, b) - e * L) < tol * norm_frob(L), "Large left residual");
      require(norm_frob(inject_right(R, a, b) - std::conj(e) * R) < tol, "Large right residual");
   };
   check(get_transfer_eigenpair(a, b, shift, tol));
   check(get_transfer_unit_eigenpair(a, b, shift, tol, 1E-4));

   auto c = walk(0.43, 0.5 * phase);
   auto const [e, L, R] = get_transfer_unit_eigenpair(a, c, shift, tol, 1E-4);
   require(std::abs(e - 0.5 * phase) < tol && L.is_null() && R.is_null(),
           "Expected early exit for a subunit eigenvalue");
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
