// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/stateslist.cpp
//
// Copyright (C) 2004-2024 Ian McCulloch <ian@qusim.net>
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

#include "stateslist.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <sstream>
#include <iterator>
#include <iostream>
#include <cmath>

// StateParams

StateParams::StateParams()
   : NumStates(0),
     Wait(false),
     Test(false),
     Save(false),
     Variance(false),
     ZeroEnv(false)
{
}

StateParams
StateParams::ContinueFrom(StateParams const& Other)
{
   StateParams Result;
   Result.NumStates = Other.NumStates;
   return Result;
}

PStream::opstream& operator<<(PStream::opstream& out, StateParams const& Info)
{
   return out << Info.NumStates << Info.Wait << Info.Test << Info.Save << Info.Variance;
}

PStream::ipstream& operator>>(PStream::ipstream& in, StateParams& Info)
{
   return in >> Info.NumStates >> Info.Wait >> Info.Test >> Info.Save >> Info.Variance;
}

std::ostream& operator<<(std::ostream& out, StateParams const& Info)
{
   out << Info.NumStates;
   if (Info.Wait)
      out << 'w';
   if (Info.Test)
      out << 't';
   if (Info.Save)
      out << 's';
   if (Info.Variance)
      out << 'v';
   if (Info.ZeroEnv)
      out << 'z';
   return out;
}

// StatesList

StatesList::StatesList(char const* str)
{
   Append(str);
}

StatesList::StatesList(std::string const& str)
{
   Append(str.c_str());
}

StatesList::StatesList(int NumSweeps, int NumStates)
{
   StateParams i;
   i.NumStates = NumStates;
   Info = std::vector<StateParams>(NumSweeps, i);
}

// integer sign, returns +1, 0, or -1
int sign(int i)
{
   return int(i>0) - int(i<0);
}

// The scheme for rounding the number of states to an integer when using notation such as N*F..M.
// A reasonable choice would be round-nearest.  The CBE paper appears to use round up.
int round_states(double d)
{
   return int(std::ceil(d));
}

static int round_geometric_states(double d)
{
   // A power or a decimal factor can place an exact integer just above
   // its true value (e.g. 100 * 1.1). Remove roundoff before rounding up.
   double const Nearest = std::round(d);
   if (std::abs(d - Nearest) <= 8 * std::numeric_limits<double>::epsilon() * d)
      d = Nearest;
   if (!std::isfinite(d) || d > std::numeric_limits<int>::max())
   {
      PANIC("StatesList format error: scaled state count is too large")(d);
   }
   // A positive count rounds up to at least one, even if pow underflows.
   return std::max(1, round_states(d));
}

void StatesList::AppendToken(char const* s)
{
   // See stateslist.h for the schedule syntax and flag scopes.
   StateParams I;
   if (!Info.empty())
      I = StateParams::ContinueFrom(Info.back());

   int InitialSweepCount = Info.size();  // keep track of the number of sweeps so far, in case we need to go back and add flags

   int InitialStates = 0;
   int NumSweeps = 0;
   int FinalStates = 0;
   int Increment = 0;
   double Factor = 0.0;

   char* p = const_cast<char*>(s);
   // parse the leading number
   InitialStates = std::strtol(s, &p, 10);
   if (p == s)
   {
      PANIC("StatesList format error: number expected")(s);
   }
   s = p;

   if (s[0] == '.' && s[1] == '.')
   {
      // N..MxS or N..M^S
      s += 2;
      // parse the final number
      FinalStates = std::strtol(s, &p, 10);
      if (p == s)
      {
         PANIC("StatesList format error: N.. must be followed by another number")(s);
      }
      // Parse the sweep count following x or ^.
      s = p;
      if (s[0] == 'x')
      {
         ++s;
         NumSweeps = std::strtol(s, &p, 10);
         if (p == s)
         {
            PANIC("StatesList format error: N..Mx must be followed by a number")(s);
         }
         s = p;
         // Compute N + ceil((M-N)*i/S) exactly, widening before subtraction.
         // Division truncates towards zero, which already rounds negative offsets up.
         std::int64_t const Delta = std::int64_t(FinalStates) - InitialStates;
         for (int i = 0; i < NumSweeps; ++i)
         {
            std::int64_t const Numerator = Delta * (i+1);
            std::int64_t const Offset = Numerator / NumSweeps + (Numerator % NumSweeps > 0);
            I.NumStates = int(InitialStates + Offset);
            Info.push_back(I);
         }
      }
      else if (s[0] == '^')
      {
         ++s;
         NumSweeps = std::strtol(s, &p, 10);
         if (p == s)
         {
            PANIC("StatesList format error: N..M^ must be followed by a number")(s);
         }
         s = p;
         if (InitialStates < 1 || FinalStates < 1 || NumSweeps < 1)
         {
            PANIC("StatesList format error: N..M^S requires positive N, M and S");
         }

         // Evaluate the intermediate steps relative to N. Use M exactly
         // for the last step, including a single-sweep schedule.
         double const Ratio = double(FinalStates) / InitialStates;
         for (int i = 1; i < NumSweeps; ++i)
         {
            I.NumStates = round_geometric_states(InitialStates * std::pow(Ratio, double(i) / NumSweeps));
            Info.push_back(I);
         }
         I.NumStates = FinalStates;
         Info.push_back(I);
      }
      else
      {
         PANIC("StatesList format error: N..M must be followed by x<number> or ^<number>")(s);
      }
   }
   else if (s[0] == '+')
   {
      // we have N+IxS or N+I..M notation
      ++s; // skip over the '+'
      // parse the increment
      Increment = std::strtol(s, &p, 10);
      if (p == s)
      {
         PANIC("StatesList format error: N+ must be followed by another number")(s);
      }
      s = p;
      if (s[0] == '.' && s[1] == '.')
      {
         // We have notation N+I..M
         s += 2;
         FinalStates = std::strtol(s, &p, 10);
         if (p == s)
         {
            PANIC("StatesList format error: N+I.. must be followed by another number")(s);
         }
         s = p;
         // we have the form InitialStates+Increment..FinalStates
         // check that Increment and (FinalStates-InitialStates) have the same sign
         int ss = sign(Increment);
         if (sign(FinalStates-InitialStates) != ss)
         {
            PANIC("StatesList format error: In N+I..M, the sign of the increment must match (M-N)")(s);
         }
         I.NumStates = InitialStates + Increment;
         // Take the sign into comparison in the loop.  If Increment is positive, then we want to loop while
         // states < FinalStates.  If Increment is negative, then we want to loop while states > FinalStates.
         while (I.NumStates*ss < FinalStates*ss)
         {
            Info.push_back(I);
            I.NumStates += Increment;
         }
         I.NumStates = FinalStates;
         Info.push_back(I);
         // Extension notation: we allow xS at the end, to keep iterating with the same number of states.
         if (s[0] == 'x')
         {
            // reset the sweep count, so flags only apply to subsequent sweeps
            InitialSweepCount = Info.size();
            ++s;
            NumSweeps = std::strtol(s, &p, 10);
            if (p == s)
            {
               PANIC("StatesList format error: N+I..Mx, expecting a number of sweeps")(s);
            }
            s = p;
            if (NumSweeps < 1)
            {
               PANIC("StatesList format error: number of sweeps must be >= 1");
            }
            for (int i = 0; i < NumSweeps; ++i)
            {
               Info.push_back(I);
            }
         }
      }
      else if (s[0] == 'x')
      {
         // we have notation N+IxS
         ++s; // skip over the 'x'
         NumSweeps = std::strtol(s, &p, 10);
         if (p == s)
         {
            PANIC("StatesList format error: N+Ix must be followed by a number")(s);
         }
         s = p;
         I.NumStates = InitialStates;
         for (int i = 0; i < NumSweeps; ++i)
         {
            I.NumStates += Increment;
            Info.push_back(I);
         }
      }
      else
      {
         PANIC("StatesList format error: N+I must be followed by ..M or xS")(s);
      }
   }
   else if (s[0] == '*')
   {
      // we have N*F^S or N*F..M notation
      ++s; // skip over the '*'
      // parse the factor
      Factor = std::strtod(s, &p);
      if (p == s)
      {
         PANIC("StatesList format error: N* must be followed by another number")(s);
      }
      s = p;
      if (InitialStates < 1 || !std::isfinite(Factor) || Factor <= 0.0)
      {
         PANIC("StatesList format error: N*F requires positive N and a finite positive factor")(s);
      }
      // if the factor is an integer, then the first . will get eaten by the floating point number
      if (s[-1] == '.')
         --s;
      if (s[0] == '.' && s[1] == '.')
      {
         // N*F..M
         s += 2;
         FinalStates = std::strtol(s, &p, 10);
         if (p == s)
         {
            PANIC("StatesList format error: N*F.. must be followed by another number")(s);
         }
         s = p;
         if (FinalStates < 1)
         {
            PANIC("StatesList format error: N*F..M requires positive M");
         }
         if (FinalStates > InitialStates && Factor <= 1.0)
         {
            PANIC("StatesList format error: N*F..M has M>N, but F is not > 1")(s);
         }
         if (FinalStates < InitialStates && Factor >= 1.0)
         {
            PANIC("StatesList format error: N*F..M has M<N, but F is not < 1")(s);
         }

         // Compute each step from N and limit any overshoot before
         // converting to an integer. Equal endpoints give one sweep.
         double const Target = FinalStates;
         for (int n = 1; ; ++n)
         {
            double const Scaled = InitialStates * std::pow(Factor, n);
            double const Limited = Factor > 1 ? std::min(Scaled, Target) : std::max(Scaled, Target);
            I.NumStates = round_geometric_states(Limited);
            Info.push_back(I);
            if (I.NumStates == FinalStates)
               break;
         }
         // Extension notation: we allow xS at the end, to keep iterating with the same number of states.
         if (s[0] == 'x')
         {
            // reset the sweep count, so flags only apply to subsequent sweeps
            InitialSweepCount = Info.size();
            ++s;
            NumSweeps = std::strtol(s, &p, 10);
            if (p == s)
            {
               PANIC("StatesList format error: N*F..Mx, expecting a number of sweeps")(s);
            }
            s = p;
            if (NumSweeps < 1)
            {
               PANIC("StatesList format error: number of sweeps must be >= 1");
            }
            for (int i = 0; i < NumSweeps; ++i)
            {
               Info.push_back(I);
            }
         }
      }
      else if (s[0] == '^')
      {
         // we have notation N*F^S
         ++s; // skip over the '^'
         NumSweeps = std::strtol(s, &p, 10);
         if (p == s)
         {
            PANIC("StatesList format error: N*F^S must be followed by a number")(s);
         }
         s = p;
         if (NumSweeps < 1)
         {
            PANIC("StatesList format error: N*F^S requires positive S");
         }
         for (int i = 0; i < NumSweeps; ++i)
         {
            I.NumStates = round_geometric_states(InitialStates * std::pow(Factor, i+1));
            Info.push_back(I);
         }
      }
      else
      {
         PANIC("StatesList format error: N*F must be followed by ..M or ^S")(s);
      }

   }
   else if (s[0] == 'x' || s[0] == '^')
   {
      // we can have MxS or M^S on its own
      ++s; // skip the character
      NumSweeps = std::strtol(s, &p, 10);
      if (p == s)
      {
         PANIC("StatesList format error: expected a number of states")(s);
      }
      s = p;
      I.NumStates = InitialStates;
      for (int i = 0; i < NumSweeps; ++i)
      {
         Info.push_back(I);
      }
   }
   else
   {
      // Parse any flags - these are only allowed if we have a single sweep
      while (s[0] != '\0')
      {
         switch (s[0])
         {
         case 'w' : I.Wait = true; I.Test = true; break;
         case 't' : I.Test = true;                break;
         case 'v' : I.Variance = true;            break;
         case 's' : I.Save = true;                break;
         case 'z' : I.ZeroEnv = true;             break;
         default  : PANIC("Unknown flag in StatesList")(s);
         }
         ++s;
      }
      I.NumStates = InitialStates;
      Info.push_back(I);
   }

   // Flags that can apply to multiple sweeps
   if (s[0] == 'z')
   {
      ++s;
      // zero the environment; this applies to all sweeps in this block
      for (int i = InitialSweepCount; i < Info.size(); ++i)
      {
         Info[i].ZeroEnv = true;
      }
   }
   if (s[0] != '\0')
   {
      PANIC("StatesList format error: unexpected extra characters")(s);
   }
}

void StatesList::Append(char const* s)
{
   char const* End = s;
   while (End[0] != '\0')
   {
      while (End[0] != '\0' && !isspace(*End) && End[0] != ',')
         ++End;

      // did we find a token?
      if (End != s)
         this->AppendToken(std::string(s,End).c_str());

      // skip the trailing whitespace
      while (isspace(*End) || End[0] == ',')
         ++End;

      // next token
      s = End;
   }
}

void
StatesList::Repeat(int n)
{
   while (n > 1)
   {
      Info.push_back(Info.back());
      --n;
   }
}

std::vector<double>
StatesList::TaperFactors() const
{
   std::vector<double> Factors(size(), 1.0);
   for (int i = 0; i < size(); )
   {
      if (!Info[i].ZeroEnv)
      {
         ++i;
         continue;
      }
      int End = i + 1;
      while (End < size() && Info[End].ZeroEnv)
         ++End;
      int const Length = End - i;
      for (; i < End; ++i)
         Factors[i] = double(End - i - 1) / Length;
   }
   return Factors;
}

std::ostream& operator<<(std::ostream& out, StatesList const& States)
{
   out << "Number of sweeps: " << States.size() << '\n'
       << "Number of states at each sweep: ";
   for (int i = 0; i < States.size(); ++i)
   {
      out << States[i] << ' ';
   }
   out << '\n';
   return out;
}

PStream::opstream& operator<<(PStream::opstream& out, StatesList const& s)
{
   return out << s.Info;
}

PStream::ipstream& operator>>(PStream::ipstream& in, StatesList& s)
{
   return in >> s.Info;
}
