// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp/mp-check-ortho.cpp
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
#include "wavefunction/infinitewavefunctionleft.h"
#include "wavefunction/canonical_residuals.h"
#include "common/environment.h"
#include "common/prog_options.h"
#include "common/terminal.h"
#include "interface/inittemp.h"
#include "mp/copyright.h"
#include <boost/program_options.hpp>
#include <iostream>

namespace prog_opt = boost::program_options;

int main(int argc, char** argv)
{
   try
   {
      std::string PsiStr;
      int Verbose = 0;
      bool Quiet = false;

      prog_opt::options_description desc("Allowed options", terminal::columns());
      desc.add_options()
         ("help", "show this help message")
         ("quiet,q", prog_opt::bool_switch(&Quiet), "only print machine-readable values")
         ("verbose,v", prog_opt_ext::accum_value(&Verbose),
          "show per-site residuals; use twice for extra structure checks")
         ;

      prog_opt::options_description hidden("Hidden options");
      hidden.add_options()
         ("psi", prog_opt::value(&PsiStr), "psi")
         ;

      prog_opt::positional_options_description p;
      p.add("psi", 1);

      prog_opt::options_description opt;
      opt.add(desc).add(hidden);

      prog_opt::variables_map vm;
      prog_opt::store(prog_opt::command_line_parser(argc, argv).
                      options(opt).positional(p).run(), vm);
      prog_opt::notify(vm);

      if (vm.count("help") || vm.count("psi") == 0)
      {
         print_copyright(std::cerr, "tools", basename(argv[0]));
         std::cerr << "usage: " << basename(argv[0]) << " [options] <psi>\n";
         std::cerr << "Report canonical-form residuals of a stored InfiniteWavefunctionLeft without modifying it.\n"
                   << "Columns are Frobenius norms: abs = ||actual-reference||, rel = abs/||reference||.\n"
                   << "max_left_orthogonality: maximum site residual against the identity.\n"
                   << "max_stored_density_bond: maximum mismatch with stored lambda^2 while\n"
                   << "  propagating the right boundary density left through the unit cell.\n"
                   << "right_density_fixed_point: full-cell density residual, including qshift.\n"
                   << "For a zero reference, rel is zero if abs is zero, otherwise infinity.\n"
                   << "Residuals exclude the separate log amplitude; no pass/fail tolerance is applied.\n";
         std::cerr << desc << '\n';
         return 1;
      }

      std::cout.precision(getenv_or_default("MP_PRECISION", 14));
      std::cerr.precision(getenv_or_default("MP_PRECISION", 14));

      pvalue_ptr<MPWavefunction> PsiPtr = pheap::OpenPersistent(PsiStr, mp_pheap::CacheSize(), true);
      if (!PsiPtr->is<InfiniteWavefunctionLeft>())
      {
         std::cerr << "mp-check-ortho: fatal: only InfiniteWavefunctionLeft is currently supported.\n";
         pheap::Shutdown();
         return 1;
      }

      InfiniteWavefunctionLeft Psi = PsiPtr->get<InfiniteWavefunctionLeft>();
      if (Verbose > 1 && !Psi.empty())
         Psi.check_structure();

      auto const R = canonical_residuals(Psi);
      if (Verbose > 0)
      {
         for (int i = 0; i < Psi.size(); ++i)
         {
            auto const& Site = R.LeftOrthogonality[i];
            std::cout << "site " << i
                      << " left_orthogonality_abs " << Site.Abs
                      << " left_orthogonality_rel " << Site.Rel << '\n';
         }
         for (int i = Psi.size() - 1; i >= 0; --i)
         {
            auto const& Bond = R.StoredDensity[i];
            std::cout << "bond " << i
                      << " right_density_abs " << Bond.Abs
                      << " right_density_rel " << Bond.Rel << '\n';
         }
      }

      if (!Quiet)
         std::cout << "#quantity #abs #rel\n";
      std::cout << "max_left_orthogonality " << R.MaxLeftOrthogonality.Abs << ' '
                << R.MaxLeftOrthogonality.Rel << '\n';
      std::cout << "max_stored_density_bond " << R.MaxStoredDensity.Abs << ' '
                << R.MaxStoredDensity.Rel << '\n';
      std::cout << "right_density_fixed_point " << R.RightDensityFixedPoint.Abs << ' '
                << R.RightDensityFixedPoint.Rel << '\n';

      pheap::Shutdown();
   }
   catch (prog_opt::error& e)
   {
      std::cerr << "Exception while processing command line options: " << e.what() << '\n';
      return 1;
   }
   catch (std::exception& e)
   {
      std::cerr << "Exception: " << e.what() << '\n';
      return 1;
   }
   catch (...)
   {
      std::cerr << "Unknown exception!\n";
      return 1;
   }
}
