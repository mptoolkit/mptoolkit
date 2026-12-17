// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// wavefunction/mixed_canonical.h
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

#ifndef MPTK_WAVEFUNCTION_MIXED_CANONICAL_H
#define MPTK_WAVEFUNCTION_MIXED_CANONICAL_H

#include "infinitewavefunctionleft.h"
#include "infinitewavefunctionright.h"
#include <limits>
#include <optional>

struct MixedCanonicalOptions
{
   double Tolerance = 1E-13;
   int MaxSweeps = 512;
   // Set to zero to retain every nonzero singular value. This is an
   // amplitude cutoff on normalized centres, independent of Tolerance.
   double RankTolerance = 8 * std::numeric_limits<double>::epsilon();
   int History = 5;  // zero disables extrapolation
   // Initial right factor in the input basis. Check the converged
   // growth rate against the independent left iteration.
   std::optional<RealDiagonalOperator> RightBoundary;
};

struct MixedCanonicalResult
{
   InfiniteWavefunctionLeft Left;
   InfiniteWavefunctionRight Right;
   int Sweeps = 0;  // larger trial sweep count, excluding final reconstruction
   int MixedIterations = 0;
   double GaugeResidual = 0;
   double MixedResidual = 0;
   double MaxDiscardedNorm = 0;
   double MaxSupportError = 0;
   // False if a finite pair was recovered outside the requested accuracy.
   bool Converged = false;
   // Both orientations contain the original cell with provisional bond weights.
   bool StoredInput = false;
   double MaxIsometryError = 0;
   double MaxCentreError = 0;
};

// Experimental, for a nonzero iMPS with a simple dominant fixed point.
// Both results carry the same per-cell log amplitude and Schmidt values.
// Warns and returns a recoverable pair if the residual checks fail.
// Invalid input, nonfinite results and empty support remain errors.
MixedCanonicalResult mixed_canonicalize(LinearWavefunction const& Psi,
                                       QuantumNumber const& QShift,
                                       MixedCanonicalOptions const& Options = {});

#endif
