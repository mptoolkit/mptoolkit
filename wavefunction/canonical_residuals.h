// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// wavefunction/canonical_residuals.h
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

#ifndef MPTK_WAVEFUNCTION_CANONICAL_RESIDUALS_H
#define MPTK_WAVEFUNCTION_CANONICAL_RESIDUALS_H

#include <vector>

class InfiniteWavefunctionLeft;

struct CanonicalResiduals
{
   // Absolute Frobenius error and error relative to the reference norm.
   // For a zero reference, Rel is zero for exact agreement and infinity otherwise.
   struct Residual
   {
      double Abs = 0;
      double Rel = 0;
   };

   // Index i denotes site i and the bond immediately to its left.
   std::vector<Residual> LeftOrthogonality;
   std::vector<Residual> StoredDensity;

   // Absolute and relative maxima are taken independently.
   Residual MaxLeftOrthogonality;
   Residual MaxStoredDensity;
   Residual RightDensityFixedPoint;
   double BoundaryDensityNorm = 0;
};

// Measure the stored tensors and Schmidt values without changing gauges,
// applying a tolerance, or including the separate log amplitude.
CanonicalResiduals canonical_residuals(InfiniteWavefunctionLeft const& Psi);

#endif
