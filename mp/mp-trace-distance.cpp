// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp/mp-trace-distance.cpp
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

#include "wavefunction/mpwavefunction.h"
#include "wavefunction/trace_distance.h"
#include "common/environment.h"
#include "common/terminal.h"
#include "interface/inittemp.h"
#include "mp/copyright.h"
#include <boost/program_options.hpp>
#include <iostream>
#include <stdexcept>

namespace prog_opt = boost::program_options;

namespace
{
InfiniteWavefunctionLeft left_canonical(MPWavefunction const& Psi)
{
   if (Psi.is<InfiniteWavefunctionLeft>())
      return Psi.get<InfiniteWavefunctionLeft>();
   if (Psi.is<InfiniteWavefunctionRight>())
      return InfiniteWavefunctionLeft(Psi.get<InfiniteWavefunctionRight>());
   throw std::invalid_argument("Expected two finite MPS or two infinite MPS");
}
}

int main(int argc, char** argv)
{
   try
   {
      std::string Lhs, Rhs;
      int UnitCellSize = 0;
      double Tol;
      prog_opt::options_description desc("Options", terminal::columns());
      desc.add_options()
         ("help,h", "show this help message")
         ("unitcell,u", prog_opt::value(&UnitCellSize),
          "report the distance per N sites (iMPS only, default smallest common cell)")
         ("tol", prog_opt::value(&Tol)->default_value(1E-14), "mixed transfer eigensolver tolerance (iMPS only)")
         ;
      prog_opt::options_description opt;
      opt.add(desc).add_options()
         ("psi1", prog_opt::value(&Lhs))
         ("psi2", prog_opt::value(&Rhs))
         ;
      prog_opt::positional_options_description pos;
      pos.add("psi1", 1).add("psi2", 1);
      prog_opt::variables_map vm;
      prog_opt::store(prog_opt::command_line_parser(argc, argv).options(opt).positional(pos).run(), vm);
      prog_opt::notify(vm);

      if (vm.count("help") || Lhs.empty() || Rhs.empty())
      {
         print_copyright(std::cerr, "tools", basename(argv[0]));
         std::cerr << "usage: mp-trace-distance [options] <psi1> <psi2>\n"
                   << "Print sqrt(1 - F^2), ignoring overall scales and phases.\n"
                   << "For finite pure states, F is the absolute normalized overlap.\n"
                   << "For canonical iMPS, F is the largest mixed transfer eigenvalue magnitude\n"
                   << "over all allowed sectors in the smallest common unit cell of p sites.\n"
                   << "This measures fidelity loss per cell. The global infinite-chain trace\n"
                   << "distance is generally one. With -u N, use F^(N/p). Use -u 1 for one site.\n"
                   << desc << '\n';
         return vm.count("help") ? 0 : 1;
      }

      if (vm.count("unitcell") && UnitCellSize <= 0)
         throw std::invalid_argument("--unitcell requires a positive number of sites");

      pvalue_ptr<MPWavefunction> A = pheap::OpenPersistent(Lhs, mp_pheap::CacheSize(), true);
      pvalue_ptr<MPWavefunction> B = pheap::ImportHeap(Rhs);
      double Distance;
      if (A->is<FiniteWavefunctionLeft>() && B->is<FiniteWavefunctionLeft>())
      {
         if (UnitCellSize || !vm["tol"].defaulted())
            throw std::invalid_argument("--unitcell and --tol apply only to infinite MPS");
         Distance = trace_distance(A->get<FiniteWavefunctionLeft>(), B->get<FiniteWavefunctionLeft>());
      }
      else
         Distance = trace_distance(left_canonical(*A), left_canonical(*B), UnitCellSize, Tol);

      std::cout.precision(getenv_or_default("MP_PRECISION", 16));
      std::cout << Distance << '\n';
      pheap::Shutdown();
   }
   catch (std::exception const& e)
   {
      std::cerr << "mp-trace-distance: " << e.what() << '\n';
      pheap::Cleanup();
      return 1;
   }
}
