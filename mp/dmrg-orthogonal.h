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

struct DMRGReferenceOptions
{
   std::vector<std::string> OrthogonalFiles, PenaltyFiles;
   double Tolerance = 1e-10;

   bool empty() const { return OrthogonalFiles.empty() && PenaltyFiles.empty(); }

   void AddOptions(boost::program_options::options_description& Desc)
   {
      Desc.add_options()
         ("orthogonal", boost::program_options::value(&OrthogonalFiles)->composing(),
          "keep the state orthogonal to this finite MPS (repeatable, Lanczos only)")
         ("orthogonal-tol", boost::program_options::value(&Tolerance)->default_value(Tolerance),
          "maximum normalized overlap with the --orthogonal subspace when saving")
         ("penalty", boost::program_options::value(&PenaltyFiles)->composing(),
          "penalize overlap with this finite MPS (repeatable, Lanczos only)")
         ("penalty-weight", boost::program_options::value<double>(),
          "positive energy multiplying the squared overlap with the --penalty span");
   }

   void Load(FiniteDMRG& Dmrg, std::string const& Target,
             boost::program_options::variables_map const& Options) const
   {
      if (!PenaltyFiles.empty() && !Options.count("penalty-weight"))
         throw std::runtime_error("--penalty requires --penalty-weight");
      if (PenaltyFiles.empty() && Options.count("penalty-weight"))
         throw std::runtime_error("--penalty-weight requires --penalty");
      if (empty())
         return;
      if (!OrthogonalFiles.empty() && !(Tolerance > 0 && Tolerance < 1))
         throw std::runtime_error("--orthogonal-tol must be between zero and one");
      if (Dmrg.Solver().GetSolver() != LocalEigensolver::Solver::Lanczos || Dmrg.Solver().EvolveDelta != 0)
         throw std::runtime_error("--orthogonal and --penalty require Lanczos without --evolve");
      if (Dmrg.size() < 2)
         throw std::runtime_error("--orthogonal and --penalty require at least two sites for a sweep");
      auto LoadReference = [&](std::string const& File, std::string const& Option)
      {
         if (!std::filesystem::exists(File))
            throw std::runtime_error("Missing " + Option + " reference: " + File);
         if (std::filesystem::equivalent(File, Target))
            throw std::runtime_error(Option + " reference must be distinct from the output wavefunction");
         std::cout << "Loading " << Option << " state: " << File << std::endl;
         pvalue_ptr<MPWavefunction> Ref = pheap::ImportHeap(File);
         return Ref->get<FiniteWavefunctionLeft>();
      };
      for (auto const& File : OrthogonalFiles)
         Dmrg.AddOrthogonalState(LoadReference(File, "--orthogonal"));
      for (auto const& File : PenaltyFiles)
         Dmrg.AddPenaltyState(LoadReference(File, "--penalty"), Options["penalty-weight"].as<double>());
   }
};

#endif
