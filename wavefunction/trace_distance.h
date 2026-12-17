// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// wavefunction/trace_distance.h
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

#ifndef MPTK_WAVEFUNCTION_TRACE_DISTANCE_H
#define MPTK_WAVEFUNCTION_TRACE_DISTANCE_H

class FiniteWavefunctionLeft;
class InfiniteWavefunctionLeft;

// Trace distance between normalized pure states. Overall scales and phases cancel.
double trace_distance(FiniteWavefunctionLeft const& A, FiniteWavefunctionLeft const& B);

// Fidelity-based distance sqrt(1 - |lambda|^2) for the smallest common cell,
// or sqrt(1 - |lambda|^(2/p)) per site for p sites in that cell. Assumes
// canonical, injective iMPS. Tol is the mixed transfer eigensolver tolerance.
double trace_distance(InfiniteWavefunctionLeft const& A, InfiniteWavefunctionLeft const& B,
                      bool PerSite = false, double Tol = 1E-14);

#endif
