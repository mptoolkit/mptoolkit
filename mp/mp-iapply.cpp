// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp/mp-iapply.cpp
//
// Copyright (C) 2015-2022 Ian McCulloch <ian@qusim.net>
// Copyright (C) 2022 Jesse Osborne <j.osborne@uqconnect.edu.au>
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

#include "mp/copyright.h"
#include "wavefunction/mixed_canonical.h"
#include "wavefunction/mpwavefunction.h"
#include "common/environment.h"
#include "common/terminal.h"
#include "common/prog_options.h"
#include "common/prog_opt_accum.h"
#include "common/environment.h"
#include "interface/inittemp.h"
#include "tensor/tensor_eigen.h"
#include "lattice/infinitelattice.h"
#include "lattice/unitcell-parser.h"
#include "lattice/infinite-parser.h"
#include "common/statistics.h"
#include <filesystem>
#include <fstream>
#include <utility>

namespace prog_opt = boost::program_options;


int main(int argc, char** argv)
{
   try
   {
      int Verbose = 0;
      std::string OpStr;
      std::string InputFile;
      std::string OutputFile;
      bool Force = false;
      bool AssumeOrthogonal = false;
      bool MixedCanonical = false;
      bool LegacyCanonical = false;
      MixedCanonicalOptions Options;

      prog_opt::options_description desc("Allowed options", terminal::columns());
      desc.add_options()
         ("help", "show this help message")
         ("assume-orthogonal", prog_opt::bool_switch(&AssumeOrthogonal),
          "skip the orthogonalization step")
         ("mixed-canonical", prog_opt::bool_switch(&MixedCanonical),
          "use mixed canonicalization (default for a simple dominant fixed point)")
         ("legacy-canonical", prog_opt::bool_switch(&LegacyCanonical),
          "use the previous density-matrix orthogonalization")
         ("max-sweeps", prog_opt::value(&Options.MaxSweeps),
          "limit mixed canonicalization sweeps per direction (default 512)")
         ("max-gauge-updates", prog_opt::value(&Options.MaxGaugeUpdates),
          "override automatic switching (0 for sweeps only, positive for immediate frozen solves up to this limit per direction)")
         ("force,f", prog_opt::bool_switch(&Force),
          "allow overwriting the output file, if it already exists")
         ("verbose,v",  prog_opt_ext::accum_value(&Verbose),
          "extra debug output [can be used multiple times]")
         ;

      prog_opt::options_description hidden("Hidden options");
      hidden.add_options()
         ("op", prog_opt::value(&OpStr), "op")
         ("psi1", prog_opt::value(&InputFile), "psi1")
         ("psi2", prog_opt::value(&OutputFile), "psi2")
         ;

      prog_opt::positional_options_description p;
      p.add("op", 1);
      p.add("psi1", 1);
      p.add("psi2", 1);

      prog_opt::options_description opt;
      opt.add(desc).add(hidden);

      prog_opt::variables_map vm;
      prog_opt::store(prog_opt::command_line_parser(argc, argv).
                      options(opt).positional(p).run(), vm);
      prog_opt::notify(vm);

      if (vm.count("help") > 0 || vm.count("psi2") < 1)
      {
         print_copyright(std::cerr, "tools", "mp-iapply");
         std::cerr << "usage: " << basename(argv[0]) << " [options] <operator> <input-psi> <output-psi>\n";
         std::cerr << desc << '\n';
         std::cerr << "This tool calculates the action of an operator on an iMPS.\n";
         std::cerr << "The operator must be of the ProductMPO form.\n";
         std::cerr << "Mixed canonicalization assumes a simple dominant transfer fixed point.\n"
                   << "A confirmed second scalar +1 on the retained support prevents saving.\n"
                   << "Use --assume-orthogonal to skip the sweep if the operator is unitary\n"
                   << "and has one-dimensional, invariant cell boundaries (see mp-show-operator).\n";

         return 1;
      }

      if (int(AssumeOrthogonal) + int(MixedCanonical) + int(LegacyCanonical) > 1)
         throw prog_opt::error("choose only one of --mixed-canonical, --legacy-canonical and --assume-orthogonal");
      if (vm.count("max-sweeps") && (LegacyCanonical || AssumeOrthogonal || Options.MaxSweeps < 1))
         throw prog_opt::error("--max-sweeps requires mixed canonicalization and a positive count");
      Options.AdaptiveGaugeUpdates = !vm.count("max-gauge-updates");
      if (vm.count("max-gauge-updates") &&
          (LegacyCanonical || AssumeOrthogonal || Options.MaxGaugeUpdates < 0))
         throw prog_opt::error("--max-gauge-updates requires mixed canonicalization and a nonnegative count");

      std::cout.precision(getenv_or_default("MP_PRECISION", 14));
      std::cerr.precision(getenv_or_default("MP_PRECISION", 14));

      if (Verbose > 0)
         std::cout << "Loading wavefunction..." << std::endl;

      // Neither scratch pages from an in-place operation nor truncation
      // of a forced destination may reach an existing file before the
      // scalar fixed-point check has accepted the new state.
      bool const InPlace = InputFile == OutputFile;
      bool const Replace = InPlace || (Force && std::filesystem::exists(OutputFile));
      if (InPlace && !std::fstream(InputFile, std::ios::in | std::ios::out | std::ios::binary))
         throw std::runtime_error("Cannot open wavefunction for update: " + InputFile);
      if (Replace)
         mp_pheap::InitializeTempPHeap();
      else
         pheap::Initialize(OutputFile, 1, mp_pheap::PageSize(), mp_pheap::CacheSize());
      pvalue_ptr<MPWavefunction> PsiPtr = pheap::ImportHeap(InputFile);

      InfiniteWavefunctionLeft Psi = PsiPtr->get<InfiniteWavefunctionLeft>();

      InfiniteLattice Lattice;
      ProductMPO StringOp;
      std::tie(StringOp, Lattice) = ParseProductOperatorAndLattice(OpStr);

      if (Psi.size() != StringOp.size())
      {
         int Size = statistics::lcm(Psi.size(), StringOp.size());
         if (Psi.size() < Size)
         {
            std::cerr << "mp-iapply: warning: extending wavefunction size to lowest common multiple, which is "
                      << Size << " sites.\n";
         }
         Psi = repeat(Psi, Size / Psi.size());
         StringOp = repeat(StringOp, Size / StringOp.size());
      }

      LinearWavefunction PsiL = get_left_canonical(Psi).first;

      if (Verbose > 0)
         std::cout << "Applying operator..." << std::endl;

      // apply the string operator
      ProductMPO::const_iterator MI = StringOp.begin();
      for (LinearWavefunction::iterator I = PsiL.begin(); I != PsiL.end(); ++I, ++MI)
      {
         (*I) = aux_tensor_prod(*MI, *I);
      }

      QuantumNumber QShift = delta_shift(Psi.qshift(), StringOp.qshift());

      if (!LegacyCanonical && !AssumeOrthogonal)
      {
         if (StringOp.Basis2().size() == 1 && is_scalar(StringOp.Basis2()[0]) && PsiL.Basis2() == Psi.Basis2())
            Options.RightBoundary = Psi.lambda_r();
         MixedCanonicalResult Result;
         try
         {
            Result = mixed_canonicalize(PsiL, QShift, Options);
         }
         catch (DegenerateScalarFixedPoint const&)
         {
            throw;
         }
         catch (std::runtime_error const& e)
         {
            throw std::runtime_error(std::string(e.what()) + ". Use --legacy-canonical to try density-matrix orthogonalization.");
         }
         if (!Result.Converged)
         {
            std::string warning = Result.StoredInput
               ? "Uncanonicalized applied cell. Reorthogonalize before using the bond weights."
               : "Mixed canonicalization outside tolerance. Check with mp-check-ortho.";
            PsiPtr.mutate()->AppendHistoryNote(warning);
            PsiPtr.mutate()->Attributes()["Canonicalization"] = "WARNING: " + warning;
         }
         else if (PsiPtr->Attributes().count("Canonicalization"))
            PsiPtr.mutate()->Attributes()["Canonicalization"] = "Mixed";
         if (Verbose > 0 && !Result.StoredInput)
            std::cout << "Mixed canonicalization used up to " << Result.Sweeps
                      << " sweeps per direction, mixed transfer iterations " << Result.MixedIterations << '\n'
                      << "Gauge eigensolves " << Result.GaugeSolves
                      << ", transfer applications " << Result.GaugeMatvecs
                      << ", growth check applications " << Result.GrowthMatvecs << '\n'
                      << "Gauge residual " << Result.GaugeResidual
                      << ", mixed residual " << Result.MixedResidual << '\n'
                      << "Max isometry error " << Result.MaxIsometryError
                      << ", max centre error " << Result.MaxCentreError
                      << ", max discarded norm " << Result.MaxDiscardedNorm
                      << ", max support error " << Result.MaxSupportError << '\n';
         // Like Construct, normalize the applied state and retain the input cell amplitude.
         Result.Left.normalize();
         Result.Left.scale_log(Psi.log_amplitude());
         PsiPtr.mutate()->Wavefunction() = std::move(Result.Left);
      }
      else if (AssumeOrthogonal)
      {
         RealDiagonalOperator Lambda = Psi.lambda_r();
         PsiPtr.mutate()->Wavefunction() = InfiniteWavefunctionLeft::ConstructFromOrthogonal(PsiL, QShift, Lambda, Psi.log_amplitude(), Verbose);
      }
      else
      {
         RealDiagonalOperator Lambda = Psi.lambda_r();
         MatrixOperator Rho = Lambda*Lambda;
         PsiPtr.mutate()->Wavefunction() = InfiniteWavefunctionLeft::Construct(PsiL, QShift, Rho, Psi.log_amplitude(), Verbose);
         if (PsiPtr->Attributes().count("Canonicalization"))
            PsiPtr.mutate()->Attributes()["Canonicalization"] = "Legacy";
      }

      if (LegacyCanonical || AssumeOrthogonal)
         check_scalar_fixed_point(PsiPtr->get<InfiniteWavefunctionLeft>());

      PsiPtr.mutate()->AppendHistoryCommand(EscapeCommandline(argc, argv));
      PsiPtr.mutate()->SetDefaultAttributes();

      if (Replace)
      {
         pheap::ExportHeap(OutputFile, PsiPtr);
         pheap::Shutdown();
      }
      else
         pheap::ShutdownPersistent(PsiPtr);

      if (Verbose > 0)
         std::cout << "Finished." << std::endl;
   }
   catch (prog_opt::error& e)
   {
      std::cerr << "Exception while processing command line options: " << e.what() << '\n';
      pheap::Cleanup();
      return 1;
   }
   catch (std::exception& e)
   {
      std::cerr << "Exception: " << e.what() << '\n';
      pheap::Cleanup();
      return 1;
   }
   catch (...)
   {
      std::cerr << "Unknown exception!\n";
      pheap::Cleanup();
      return 1;
   }
}
