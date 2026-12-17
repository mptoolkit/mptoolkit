// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/stateslist.h
//
// Copyright (C) 2001-2023 Ian McCulloch <ian@qusim.net>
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

/*
  stateslist.h

  utility class for parsing the NumStates line.

  Created 2001-04-26 Ian McCulloch
  Heavily modified 2015-04-21

  A StatesList is a sequence of directives separated by whitespace or commas.
  A changing schedule starts at step i = 1. Each step is calculated from N
  and rounded up independently. Write N separately to include step zero.

  N*F..M   multiply by F until reaching M, limiting the last step to M
  N*F^S    take S steps with N * F^i states
  N..M^S   take S geometric steps with N * (M/N)^(i/S) states
  N+I..M   add I until reaching M, limiting the last step to M
  N+IxS    take S steps with N + i*I states
  N..MxS   take S linear steps with N + (M-N)*i/S states
  NxS, N^S repeat N for S sweeps
  N        perform one sweep with N states

  N*F..M and N+I..M accept a trailing xS for S additional sweeps at M.
  A trailing z sets ZeroEnv on all sweeps in a directive, or just the
  additional sweeps if xS follows the target M.

  A single N also accepts w (wait and test for convergence), t (test for
  convergence), s (save) and v (variance). Flag support depends on the driver.
  See docs/dmrg-schedules.md for examples.
*/

#if !defined(MPTOOLKIT_MP_ALGORITHMS_STATESLIST_H)
#define MPTOOLKIT_MP_ALGORITHMS_STATESLIST_H

#include "common/trace.h"
#include "pstream/pstream.h"
#include "mps/density.h"  // for definition of StatesInfo
#include <string>
#include <vector>
#include <iostream>

struct StateParams
{
   // The default constructor initializes the members to the default values
   StateParams();

   int NumStates;
   bool Wait;
   bool Test;
   bool Save;
   bool Variance;
   bool ZeroEnv;

   // Named constructor to continue a sequence of StateParams.
   // Currently this just copies the NumStates and sets everything else false
   static StateParams ContinueFrom(StateParams const& Info);
};

PStream::opstream& operator<<(PStream::opstream& out, StateParams const& Info);
PStream::ipstream& operator>>(PStream::ipstream& in, StateParams& Info);

std::ostream& operator<<(std::ostream& out, StateParams const& Info);

class StatesList
{
   public:
      explicit StatesList(char const* str);

      explicit StatesList(std::string const& str);

      StatesList(int NumSweeps, int NumStates);

      void Append(char const* str);

      void Append(std::string const& s);

      // Repeat the previous sweep n times, including the existing sweep.
      void Repeat(int n);

      // Each consecutive run of z sweeps tapers independently to zero.
      std::vector<double> TaperFactors() const;

      int size() const { return Info.size(); }

      StateParams const& operator[](int i) const { return Info[i]; }

   private:
      void AppendToken(char const* str);

      std::vector<StateParams> Info;

   friend PStream::opstream& operator<<(PStream::opstream& out, StatesList const& s);
   friend PStream::ipstream& operator>>(PStream::ipstream& in, StatesList& s);
};

std::ostream& operator<<(std::ostream& out, StatesList const& States);

#endif
