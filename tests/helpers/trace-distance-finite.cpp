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
#include "wavefunction/finitewavefunctionleft.h"
#include <cmath>
#include <complex>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Block = LinearAlgebra::Matrix<Complex>;

VectorBasis bond(QuantumNumber const& q)
{
   VectorBasis b(q.GetSymmetryList());
   b.push_back(q, 1);
   return b;
}

// One physical vector, possibly carrying a nontrivial total charge.
FiniteWavefunctionLeft single(BasisList const& local, int s, double angle = 0)
{
   auto sym = local.GetSymmetryList();
   StateComponent a(local, bond(local[s]), bond(QuantumNumber(sym)));
   a[s](0,0) = Block(1, 1, std::cos(angle));
   if (angle != 0)
      a[1-s](0,0) = Block(1, 1, Complex(0,std::sin(angle)));
   LinearWavefunction psi(sym);
   psi.push_back(a);
   return FiniteWavefunctionLeft::ConstructFromRightOrthogonal(psi, 1.);
}

// Superpose two singlets built from local spins 0 and 1/2, respectively.
// A spectator spin on the left makes the total irrep nontrivial.
FiniteWavefunctionLeft doublet(double angle)
{
   SymmetryList sym("S:SU(2)");
   QuantumNumber zero(sym), half(sym, "1/2");
   BasisList local(sym);
   local.push_back(zero);
   local.push_back(half);
   auto middle = bond(zero);
   if (angle != 0)
      middle.push_back(half, 1);
   StateComponent s(local, bond(half), bond(zero));
   StateComponent a(local, bond(zero), middle);
   StateComponent b(local, middle, bond(zero));
   s[1](0,0) = Block(1, 1, 1.);
   a[0](0,0) = Block(1, 1, std::cos(angle));
   b[0](0,0) = Block(1, 1, 1.);
   if (angle != 0)
   {
      a[1](0,1) = Block(1, 1, Complex(0,std::sin(angle)));
      b[1](1,0) = Block(1, 1, 1.);
   }
   LinearWavefunction psi(sym);
   psi.push_back(s);
   psi.push_back(a);
   psi.push_back(b);
   return FiniteWavefunctionLeft::ConstructFromRightOrthogonal(psi, 1.);
}

void check(FiniteWavefunctionLeft const& a, FiniteWavefunctionLeft const& b, double expected)
{
   if (!(std::abs(trace_distance(a,b)-expected) < 1e-14 &&
         std::abs(trace_distance(b,a)-expected) < 1e-14))
      throw std::runtime_error("Incorrect finite trace distance");
}

void reject(FiniteWavefunctionLeft const& a, FiniteWavefunctionLeft const& b)
{
   try { trace_distance(a,b); }
   catch (std::invalid_argument const&) { return; }
   throw std::runtime_error("Accepted invalid finite trace distance inputs");
}
}

void test_finite_distance()
{
   SymmetryList sym("Null:Null");
   BasisList local(sym);
   local.push_back(QuantumNumber(sym));
   auto scalar = single(local,0);
   check(scalar,scalar,0.);
   local.push_back(QuantumNumber(sym));
   auto up = single(local,0);
   check(up,single(local,1),1.);
   check(up,single(local,0,1e-12),1e-12);
   check(1e-200*up,1e200*up,0.);
   check(Complex(0,3)*up,-2.*single(local,0,0.4),std::sin(0.4));

   auto psi = doublet(0.3);
   check(doublet(0.),psi,std::sin(0.3));
   check(psi,Complex(-2,1)*psi,0.);
   check(psi,doublet(0.3+1e-12),1e-12);

   SymmetryList charge("N:U(1)");
   BasisList states(charge);
   states.push_back(QuantumNumber(charge));
   states.push_back(QuantumNumber(charge,"1"));
   auto occupied = single(states,1);
   check(single(states,0),occupied,1.);
   reject(up,occupied);
   reject(scalar,up);
   reject(up,psi);
   reject(up,0.*up);
   reject(up,FiniteWavefunctionLeft());
}
