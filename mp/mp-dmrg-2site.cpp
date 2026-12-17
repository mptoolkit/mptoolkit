// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp/mp-dmrg-2site.cpp
//
// Copyright (C) 2004-2024 Ian McCulloch <ian@qusim.net>
// Copyright (C) 2023 Jesse Osborne <j.osborne@uqconnect.edu.au>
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

#include "mp-algorithms/finitedmrg.h"
#include "mp/dmrg-orthogonal.h"
#include "wavefunction/mpwavefunction.h"
#include "lattice/infinite-parser.h"
#include "mp-algorithms/stateslist.h"
#include "quantumnumbers/all_symmetries.h"
#include "mp/copyright.h"
#include "common/environment.h"
#include "common/terminal.h"
#include "common/proccontrol.h"
#include "common/prog_options.h"
#include "common/environment.h"
#include "common/statistics.h"
#include "common/formatting.h"
#include "common/prog_opt_accum.h"
#include "interface/inittemp.h"
#include <algorithm>
#include <fstream>

namespace prog_opt = boost::program_options;

std::ofstream PerStepFile(open_bench_file(getenv_or_default("MP_BENCHFILE", "")));
bool PerStep = PerStepFile.good();

bool Flush = false;  // set to true to flush standard output every step

namespace
{

class FiniteDMRG2Site : public FiniteDMRG
{
   public:
      using FiniteDMRG::FiniteDMRG;

      std::pair<std::complex<double>, TruncationInfo> SolveCoarseGrainRight(StatesInfo const& States)
      {
         auto R = C;
         ++R;
         StateComponent Rold = *R;
         auto CoarseGrainBasis = make_product_basis(C->LocalBasis(), R->LocalBasis());
         StateComponent X = local_tensor_prod(*C, *R);

         auto HR = H;
         ++HR;
         OperatorComponent HX = local_tensor_prod(*H, *HR);

         StateComponent SaveF = HamMatrices.right();
         HamMatrices.pop_right();

         Solver_.Solve(X, HamMatrices.left(), HX, HamMatrices.right(), LocalConstraints(Site(), Site()+1));

         IterationEnergy = Solver_.LastEnergy();
         IterationNumMultiplies = Solver_.LastIter();

         AMatSVD DM(X, CoarseGrainBasis);

         TruncationInfo Info;
         auto DMPivot = TruncateFixTruncationErrorRelative(DM.begin(), DM.end(), States, Info);
         RealDiagonalOperator Lambda;
         DM.ConstructMatrices(DM.begin(), DMPivot, *C, Lambda, *R);

         HamMatrices.push_right(SaveF);
         this->ShiftRightTwoSite(Lambda, Rold);

         IterationNumStates = Info.KeptStates();
         IterationTruncation += Info.TruncationError();
         IterationEntropy = Info.KeptEntropy();

         return std::make_pair(IterationEnergy, Info);
      }

      std::pair<std::complex<double>, TruncationInfo> SolveCoarseGrainLeft(StatesInfo const& States)
      {
         auto L = C;
         --L;
         StateComponent Lold = *L;
         auto CoarseGrainBasis = make_product_basis(L->LocalBasis(), C->LocalBasis());
         StateComponent X = local_tensor_prod(*L, *C);

         auto HL = H;
         --HL;
         OperatorComponent HX = local_tensor_prod(*HL, *H);

         StateComponent SaveE = HamMatrices.left();
         HamMatrices.pop_left();

         Solver_.Solve(X, HamMatrices.left(), HX, HamMatrices.right(), LocalConstraints(Site()-1, Site()));

         IterationEnergy = Solver_.LastEnergy();
         IterationNumMultiplies = Solver_.LastIter();

         AMatSVD DM(X, CoarseGrainBasis);

         TruncationInfo Info;
         auto DMPivot = TruncateFixTruncationErrorRelative(DM.begin(), DM.end(), States, Info);
         RealDiagonalOperator Lambda;
         DM.ConstructMatrices(DM.begin(), DMPivot, *L, Lambda, *C);

         HamMatrices.push_left(SaveE);
         this->ShiftLeftTwoSite(Lambda, Lold);

         IterationNumStates = Info.KeptStates();
         IterationTruncation += Info.TruncationError();
         IterationEntropy = Info.KeptEntropy();

         return std::make_pair(IterationEnergy, Info);
      }

   private:
      void ShiftLeftTwoSite(MatrixOperator const& Lambda, StateComponent const& Left)
      {
         auto L = C;
         --L;
         MatrixOperator P = scalar_prod(SweepC, herm(*C));
         CHECK_EQUAL(Left.Basis2(), P.Basis1());
         StateComponent SweepLeft = prod(Left, P);
         // Move the sweep-start state through the new two-site canonical basis
         // as a bond-center matrix, then rebuild the next active center.
         MatrixOperator SweepLambda = scalar_prod(herm(*L), SweepLeft);
         SweepC = prod(*L, SweepLambda);
         UpdateRightOverlaps(Site(), *C);
         this->DMRG::ShiftLeft(Lambda);
      }

      void ShiftRightTwoSite(MatrixOperator const& Lambda, StateComponent const& Right)
      {
         auto R = C;
         ++R;
         MatrixOperator P = scalar_prod(herm(*C), SweepC);
         CHECK_EQUAL(P.Basis2(), Right.Basis1());
         StateComponent SweepRight = prod(P, Right);
         // Move the sweep-start state through the new two-site canonical basis
         // as a bond-center matrix, then rebuild the next active center.
         MatrixOperator SweepLambda = scalar_prod(SweepRight, herm(*R));
         SweepC = prod(SweepLambda, *R);
         UpdateLeftOverlaps(Site(), *C);
         this->DMRG::ShiftRight(Lambda);
      }
};

double FinishSweep(FiniteDMRG2Site& dmrg)
{
   dmrg.EndSweep();
   dmrg.LastSweepFidelity = std::min(dmrg.LastSweepFidelity, 1.0);
   return 1.0 - dmrg.LastSweepFidelity;
}

} // namespace

void SweepRight(FiniteDMRG2Site& dmrg, StatesInfo const& States)
{
   double SweepTruncation = 0;
   dmrg.StartSweep();
   while (dmrg.Site() < dmrg.size()-1)
   {
      dmrg.StartIteration();
      TruncationInfo Info = dmrg.SolveCoarseGrainRight(States).second;
      std::cout << "Sweep=" << dmrg.TotalNumSweeps
         << " Site=" << dmrg.Site()-1  // -1 since we've already moved on to the next site
         << " Energy=" << formatting::format_complex(dmrg.Solver().LastEnergy())
         << " States=" << Info.KeptStates()
         << " Truncrror=" << Info.TruncationError()
         << " FidelityLoss=" << dmrg.Solver().LastFidelityLoss()
         << " Iter=" << dmrg.Solver().LastIter()
         << " Tol=" << dmrg.Solver().LastTol()
         << '\n';
      if (Flush)
         std::cout << std::flush;
      if (PerStep)
         PerStepFile << ProcControl::GetElapsedTime() << ' ' << dmrg.TotalNumSweeps << ' ' << (dmrg.Site()-1) << ' ' << Info.KeptStates() << ' ' << formatting::format_complex(dmrg.Solver().LastEnergy()) << ' ' << Info.TruncationError() << ' ' << dmrg.Solver().LastFidelityLoss() << ' ' << dmrg.Solver().LastIter() << ' ' << dmrg.Solver().LastTol() << '\n';
      dmrg.EndIteration();
   }
   double const SweepFidelityLoss = FinishSweep(dmrg);
   if (PerStep)
      PerStepFile.flush();
   std::cout << "Cumulative truncation error for sweep: " << dmrg.SweepTotalTruncation << '\n';
   std::cout << "Sweep fidelity loss: " << SweepFidelityLoss << '\n';
}

void SweepLeft(FiniteDMRG2Site& dmrg, StatesInfo const& States)
{
   double SweepTruncation = 0;
   dmrg.StartSweep();
   while (dmrg.Site() > 0)
   {
      dmrg.StartIteration();
      TruncationInfo Info = dmrg.SolveCoarseGrainLeft(States).second;
      std::cout << "Sweep=" << dmrg.TotalNumSweeps
         << " Site=" << dmrg.Site()+1       // +1 since we've already moved on to the next site
         << " Energy=" << formatting::format_complex(dmrg.Solver().LastEnergy())
         << " States=" << Info.KeptStates()
         << " Truncrror=" << Info.TruncationError()
         << " FidelityLoss=" << dmrg.Solver().LastFidelityLoss()
         << " Iter=" << dmrg.Solver().LastIter()
         << " Tol=" << dmrg.Solver().LastTol()
         << '\n';
      if (Flush)
         std::cout << std::flush;
      SweepTruncation += Info.TruncationError();
      if (PerStep)
         PerStepFile << ProcControl::GetElapsedTime() << ' ' << dmrg.TotalNumSweeps << ' ' << (dmrg.Site()+1) << ' ' << Info.KeptStates() << ' ' << formatting::format_complex(dmrg.Solver().LastEnergy()) << ' ' << Info.TruncationError() << ' ' << dmrg.Solver().LastFidelityLoss() << ' ' << dmrg.Solver().LastIter() << ' ' << dmrg.Solver().LastTol() << '\n';
      dmrg.EndIteration();
   }
   double const SweepFidelityLoss = FinishSweep(dmrg);
   if (PerStep)
      PerStepFile.flush();
   std::cout << "Cumulative truncation error for sweep: " << dmrg.SweepTotalTruncation << '\n';
   std::cout << "Sweep fidelity loss: " << SweepFidelityLoss << '\n';
}

int main(int argc, char** argv)
{
   try
   {
      int NumIter = 20;
      std::string FName;
      std::string HamStr;
      double FidelityScale = 1.0;
      int MinIter = 4;
      int MaxStates = 100000;
      bool TwoSite = false;
      int NumSweeps = 10;
      double TruncCutoff = -1;
      double EigenCutoff = 1e-30;
      int SubspaceSize = 30;
      bool UsePreconditioning = false;
      std::string Solver = "lanczos";
      bool Quiet = false;
      int Verbose = 0;
      std::complex<double> ShiftInvertEnergy = 0.0;
      double MaxTol = 4E-4;  // never use an eigensolver tolerance larger than this
      double MinTol = 1E-16; // lower bound for the eigensolver tolerance - seems we dont really need it
      std::string StatesString = "100";
      double EvolveDelta = 0.0;
      double InitialFidelity = 1e-7;
      bool ProjectTwoSiteTangent = false;
      OversamplingInfo Oversampling(10, 1.0, 1); // Oversample extra state per sector

      std::cout.precision(14);

      prog_opt::options_description desc("Allowed options", terminal::columns());
      desc.add_options()
         ("help", "show this help message")
         ("Hamiltonian,H", prog_opt::value(&HamStr),
          "operator to use for the Hamiltonian (wavefunction attribute \"Hamiltonian\")")
         ("wavefunction,w", prog_opt::value(&FName),
          "wavefunction to apply DMRG (required)")
         ("states,m", prog_opt::value(&StatesString),
          FormatDefault("number of states, or a StatesList", StatesString).c_str())
         ("max-states", prog_opt::value<int>(&MaxStates),
          FormatDefault("Maximum number of states to keep", MaxStates).c_str())
         ("trunc,r", prog_opt::value<double>(&TruncCutoff),
          FormatDefault("Truncation error cutoff", TruncCutoff).c_str())
         ("eigen-cutoff,d", prog_opt::value(&EigenCutoff),
          FormatDefault("Cutoff threshold for density matrix eigenvalues", EigenCutoff).c_str())
         ("evolve", prog_opt::value(&EvolveDelta),
          "Instead of Lanczos, do imaginary time evolution with this timestep")
         ("maxiter", prog_opt::value<int>(&NumIter),
          FormatDefault("Maximum number of Lanczos iterations per step (Krylov subspace size)", NumIter).c_str())
         ("miniter", prog_opt::value<int>(&MinIter),
          FormatDefault("Minimum number of Lanczos iterations per step", MinIter).c_str())
         ("maxtol", prog_opt::value(&MaxTol),
          FormatDefault("Maximum tolerance of the eigensolver", MaxTol).c_str())
         ("sweeps,s", prog_opt::value(&NumSweeps),
          FormatDefault("Number of half-sweeps to perform", NumSweeps).c_str())
         ("Solver,S", prog_opt::value(&Solver),
          FormatDefault("Eigensolver to use; choices are "
                        + LocalEigensolver::Solver::ListAvailable(), Solver).c_str())
         ("oversample", prog_opt::value(&Oversampling.Scale), FormatDefault("For random SVD, oversample by this factor", Oversampling.Scale).c_str())
         ("oversample-min", prog_opt::value(&Oversampling.Add), FormatDefault("For random SVD, minimum amount of oversampling", Oversampling.Add).c_str())
         ("shift-invert-energy", prog_opt::value(&ShiftInvertEnergy), "For the shift-invert and shift-invert-direct solver, the target energy")
         ("subspacesize", prog_opt::value(&SubspaceSize), FormatDefault("Maximum Krylov subspace size for shift-invert solver", SubspaceSize).c_str())
         ("precondition", prog_opt::bool_switch(&UsePreconditioning), "use diagonal preconditioning in the shift-invert solver")
         ("verbose,v", prog_opt_ext::accum_value(&Verbose), "increase verbosity (can be used more than once)")
         ("flush", prog_opt::bool_switch(&Flush), "Flush terminal output after each line")
          ;

      DMRGReferenceOptions References;
      References.AddOptions(desc);
      prog_opt::options_description opt;
      opt.add(desc);

      prog_opt::variables_map vm;
      prog_opt::store(prog_opt::command_line_parser(argc, argv).
                      options(opt).run(), vm);
      prog_opt::notify(vm);

      if (vm.count("help") || vm.count("wavefunction") == 0)
      {
         print_copyright(std::cerr, "tools", basename(argv[0]));
         std::cerr << "usage: " << basename(argv[0]) << " [options]\n";
         std::cerr << desc << '\n';
         return 1;
      }

      std::cout.precision(getenv_or_default("MP_PRECISION", 14));
      std::cerr.precision(getenv_or_default("MP_PRECISION", 14));
      PerStepFile.precision(getenv_or_default("MP_PRECISION", 14));

      if (!Quiet)
         print_preamble(std::cout, argc, argv);

      if (PerStep)
      {
         print_preamble(PerStepFile, argc, argv);
         PerStepFile << "#Time #SweepNum #Site #States #Energy #Trunc #Fidelity #Iter #Tol\n";
      }

      std::cout << "Starting DMRG...\n";
      std::cout << "Input wavefunction: " << FName << std::endl;

      // Open the wavefunction
      MPWavefunction Wavefunction;
      {
	     pvalue_ptr<MPWavefunction> PsiPtr = pheap::OpenPersistent(FName.c_str(), mp_pheap::CacheSize());
	     Wavefunction = *PsiPtr;
      }
      FiniteWavefunctionLeft Psi = Wavefunction.get<FiniteWavefunctionLeft>();

      // Hamiltonian
      InfiniteLattice Lattice;
      BasicTriangularMPO HamMPO;

      // get the Hamiltonian from the attributes, if it wasn't supplied
      if (HamStr.empty())
      {
         if (Wavefunction.Attributes().count("Hamiltonian") == 0)
         {
            std::cerr << "fatal: no Hamiltonian specified, use -H option or set wavefunction attribute Hamiltonian.\n";
            return 1;
         }
         HamStr = Wavefunction.Attributes()["Hamiltonian"].as<std::string>();
      }
      else
         Wavefunction.Attributes()["Hamiltonian"] = HamStr;

      std::tie(HamMPO, Lattice) = ParseTriangularOperatorAndLattice(HamStr);
      if (HamMPO.size() < Psi.size())
	 HamMPO = repeat(HamMPO, Psi.size() / HamMPO.size());

      // Now we can construct the actual DMRG object
      FiniteDMRG2Site dmrg(Psi, HamMPO, Verbose);

      dmrg.Oversampling = Oversampling;

      dmrg.Solver().SetSolver(Solver);
      dmrg.Solver().MaxTol = MaxTol;
      dmrg.Solver().MinTol = MinTol;
      dmrg.Solver().MinIter = MinIter;
      dmrg.Solver().MaxIter = NumIter;
      dmrg.Solver().FidelityScale = FidelityScale;
      dmrg.Solver().Verbose = Verbose;
      dmrg.Solver().EvolveDelta = EvolveDelta;
      dmrg.Solver().SetShiftInvertEnergy(ShiftInvertEnergy);
      dmrg.Solver().SetSubspaceSize(SubspaceSize);
      dmrg.Solver().SetPreconditioning(UsePreconditioning);
      References.Load(dmrg, FName, vm);
      dmrg.Solver().SetInitialFidelity(1, InitialFidelity);

      EigenSortByWeight = true; // Global variable in density.cpp, to change the eigenvalue sort function

      StatesInfo States;
      States.MinStates = 1;
      States.MaxStates = MaxStates;
      States.TruncationCutoff = TruncCutoff;
      States.EigenvalueCutoff = EigenCutoff;
      std::cout << States << '\n';

      StatesList MyStates(StatesString);
      if (vm.count("sweeps") && MyStates.size() == 1)
      {
         MyStates.Repeat(NumSweeps);
      }
      std::cout << MyStates;
      std::cout << "Number of half-sweeps: " << NumSweeps << std::endl;
      std::cout << "Number of Lanczos iterations: " << NumIter << std::endl;
      std::cout << "Using solver: " << Solver << std::endl;

      int NumStatesKeepNext = MyStates[0].NumStates;
      int ZeroEnvCount = 0;
      double ModFactor = 1.0;
      for (int Sweeps = 0; Sweeps < MyStates.size(); ++Sweeps)
      {
         States.MaxStates = MyStates[Sweeps].NumStates;
         if (Sweeps % 2 == 0)
            SweepLeft(dmrg, States);
         else
            SweepRight(dmrg, States);
      }

      // finished the iterations.
      std::cout << "Orthogonalizing wavefunction...\n";
      Wavefunction.Wavefunction() = dmrg.Wavefunction();
      dmrg.CheckOverlaps(Wavefunction.get<FiniteWavefunctionLeft>(), References.Tolerance);

      // any other attributes?
      Wavefunction.Attributes()["LastEnergy"] = formatting::format_complex(dmrg.Solver().LastEnergy());
      Wavefunction.SetDefaultAttributes();

      // History log
      Wavefunction.AppendHistoryCommand(EscapeCommandline(argc, argv));

      // save wavefunction
      pvalue_ptr<MPWavefunction> P(new MPWavefunction(Wavefunction));
      pheap::ShutdownPersistent(P);

      ProcControl::Shutdown();
   }
   catch (prog_opt::error& e)
   {
      std::cerr << "Exception while processing command line options: " << e.what() << '\n';
      pheap::Cleanup();
      return 1;
   }
   catch (pheap::PHeapCannotCreateFile& e)
   {
      std::cerr << "Exception: " << e.what() << '\n';
      if (e.Why == "File exists")
         std::cerr << "Note: use --force (-f) option to overwrite.\n";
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
