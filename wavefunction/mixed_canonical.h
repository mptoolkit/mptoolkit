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
   // Try an existing right boundary factor in the input basis. Use it
   // only if it closes under the right sweep at the measured cell scale.
   std::optional<RealDiagonalOperator> RightBoundary;
};

struct MixedCanonicalResult
{
   InfiniteWavefunctionLeft Left;
   InfiniteWavefunctionRight Right;
   int Sweeps = 0;  // larger of the two directional sweep counts
   int MixedIterations = 0;
   double GaugeResidual = 0;
   double MixedResidual = 0;
   double MaxDiscardedNorm = 0;
   double MaxSupportError = 0;
   double MaxIsometryError = 0;
   double MaxCentreError = 0;
};

// Experimental, for a nonzero iMPS with a simple dominant fixed point.
// Both results carry the same per-cell log amplitude and Schmidt values.
// Throws on failure to close the gauges or meet the residual checks.
MixedCanonicalResult mixed_canonicalize(LinearWavefunction const& Psi,
                                       QuantumNumber const& QShift,
                                       MixedCanonicalOptions const& Options = {});

#endif
