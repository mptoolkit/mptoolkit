// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp/finite-reflection.h
//
// Copyright (C) 2026 Matrix Product Toolkit Developers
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

#ifndef MPTOOLKIT_MP_FINITE_REFLECTION_H
#define MPTOOLKIT_MP_FINITE_REFLECTION_H

#include "lattice/infinitelattice.h"
#include "pheap/pheap.h"
#include "pheap/pvalueptr.h"
#include "wavefunction/finitewavefunctionleft.h"
#include <stdexcept>
#include <string>
#include <vector>

namespace FiniteReflection
{
inline constexpr char Help[] =
   "Finite states use plain site reversal by default. With --lattice, each\n"
   "site also contributes its local R. For R = (-1)^(n(n-1)/2) at fixed N,\n"
   "multiply this result by (-1)^(N(N-1)/2) for Fock-space reflection.\n";

inline void WithLattice(FiniteWavefunctionLeft& Psi, std::string const& Filename)
{
   pvalue_ptr<InfiniteLattice> Lattice = pheap::ImportHeap(Filename);
   auto const& Cell = Lattice->GetUnitCell();
   if (Cell.empty())
      throw std::invalid_argument("The reflection lattice has an empty unit cell");

   std::vector<SimpleOperator> LocalR;
   for (auto const& Site : Cell)
   {
      if (!Site.operator_exists("R"))
         throw std::invalid_argument("Missing local R at lattice site " + std::to_string(LocalR.size()));
      LocalR.push_back(Site["R"]);
   }
   Psi = reflect(Psi, LocalR);
}
}

#endif
