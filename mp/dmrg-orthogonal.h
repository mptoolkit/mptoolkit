// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp/dmrg-orthogonal.h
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

#ifndef MPTOOLKIT_MP_DMRG_ORTHOGONAL_H
#define MPTOOLKIT_MP_DMRG_ORTHOGONAL_H

#include "common/prog_options.h"
#include "mp-algorithms/finitedmrg.h"
#include "wavefunction/mpwavefunction.h"
#include <filesystem>
#include <stdexcept>

struct DMRGOrthogonalOptions
{
   std::vector<std::string> Files;
   double Tolerance = 1e-10;

   void AddOptions(boost::program_options::options_description& Desc)
   {
      Desc.add_options()
         ("orthogonal", boost::program_options::value(&Files)->composing(),
          "keep the state orthogonal to this finite MPS (repeatable, Lanczos only)")
         ("orthogonal-tol", boost::program_options::value(&Tolerance)->default_value(Tolerance),
          "maximum normalized overlap with the reference subspace when saving");
   }

   void Load(FiniteDMRG& Dmrg, std::string const& Target) const
   {
      if (Files.empty())
         return;
      if (!(Tolerance > 0 && Tolerance < 1))
         throw std::runtime_error("--orthogonal-tol must be between zero and one");
      if (Dmrg.Solver().GetSolver() != LocalEigensolver::Solver::Lanczos || Dmrg.Solver().EvolveDelta != 0)
         throw std::runtime_error("--orthogonal requires Lanczos without --evolve");
      if (Dmrg.size() < 2)
         throw std::runtime_error("--orthogonal requires at least two sites for a sweep");
      for (auto const& File : Files)
      {
         if (!std::filesystem::exists(File))
            throw std::runtime_error("Missing --orthogonal reference: " + File);
         if (std::filesystem::equivalent(File, Target))
            throw std::runtime_error("--orthogonal reference must be distinct from the output wavefunction");
         std::cout << "Loading orthogonal state: " << File << std::endl;
         pvalue_ptr<MPWavefunction> Ref = pheap::ImportHeap(File);
         Dmrg.AddOrthogonalState(Ref->get<FiniteWavefunctionLeft>());
      }
   }
};

#endif
