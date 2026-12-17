// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/dmrg.cpp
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
// $Id$

#include "dmrg.h"
#include "lanczos-ortho.h"
#include "davidson.h"
#include "arnoldi.h"
#include "mps/density.h"
#include "mps/truncation.h"
#include "pstream/optional.h"
#include "linearalgebra/matrix_utility.h"
#include "common/statistics.h"
#include "common/environment.h"
#include "tensor/tensor_eigen.h"
#include <cctype>

double const PrefactorEpsilon = 1e-16;

DMRG::DMRG(int Verbose_)
   : ProjectTwoSiteTangent(false),
   TotalNumSweeps(0),
   TotalNumIterations(0),
   TotalNumMultiplies(0),
   LastSweepTime(0),
   LastSweepFidelity(0),
   Verbose(Verbose_)
{
}

void
DMRG::InitializeLeftOrtho(LinearWavefunction Psi_, BasicTriangularMPO const& Ham_, StateComponent const& E, StateComponent const& F)
{
   Hamiltonian = Ham_;
   Psi = std::move(Psi_);

   // construct the HamMatrix elements
   if (Verbose > 0)
      std::cout << "Constructing Hamiltonian block operators..." << std::endl;

   // Initialize the E, F matrices

   HamMatrices.push_left(E);

   H = Hamiltonian.begin();
   C = Psi.begin();
   Site_ = 0;
   for (int i = 0; i < Psi.size()-1; ++i)
   {
      if (Verbose > 1)
         std::cout << "site " << (HamMatrices.size_left()) << std::endl;
      HamMatrices.push_left(contract_from_left(*H, herm(*C), HamMatrices.left(), *C));
      ++H;
      ++C;
      ++Site_;
   }

   HamMatrices.push_right(F);

   // clear the global statistics
   TotalNumSweeps = 0;
   TotalNumIterations = 0;
   TotalNumMultiplies = 0;

   // Call this version, not the virtual function, since derived classes won't have finished their setup yet
   this->DMRG::check_structure();
}

void DMRG::StartIteration()
{
   IterationNumMultiplies = 0;
   IterationNumStates = 0;
   IterationEnergy = 0;
   IterationTruncation = 0;
   IterationEntropy = 0;
}

void DMRG::EndIteration()
{
   ++SweepNumIterations;
   SweepNumMultiplies += IterationNumMultiplies;
   SweepSumStates += IterationNumStates;
   SweepMaxStates = std::max(SweepMaxStates, IterationNumStates);
   SweepMinEnergy = std::min(SweepMinEnergy, IterationEnergy.real());
   SweepTotalTruncation += IterationTruncation;
   SweepMaxEntropy = std::max(SweepMaxEntropy, IterationEntropy);
   SweepEnergyEachIteration.push_back(IterationEnergy);
   SweepEnergyVariance = statistics::variance(SweepEnergyEachIteration.begin(), SweepEnergyEachIteration.end());
}

void DMRG::StartSweep()
{
   ++TotalNumSweeps;

   SweepNumIterations = 0;
   SweepSumStates = 0;
   SweepMaxStates = 0;
   SweepNumMultiplies = 0;
   SweepMinEnergy = 1e100;
   SweepTotalTruncation = 0;
   SweepMaxEntropy = 0;
   SweepStartTime = ProcControl::GetCumulativeElapsedTime();
   SweepEnergyVariance = std::numeric_limits<double>::infinity();
   SweepEnergyEachIteration.clear();
}

void DMRG::EndSweep()
{
   TotalNumIterations += SweepNumIterations;
   TotalNumMultiplies += SweepNumMultiplies;
   LastSweepTime = ProcControl::GetCumulativeElapsedTime() - SweepStartTime;
}

std::complex<double>
DMRG::Energy() const
{
   return inner_prod(HamMatrices.right(), contract_from_left(*H, herm(HamMatrices.left()), *C, HamMatrices.right()));
}

std::complex<double>
DMRG::Solve()
{
   Solver_.Solve(*C, HamMatrices.left(), *H, HamMatrices.right(), LocalConstraints(Site(), Site()));

   // NOTE: *C is typically nearly, but not exactly normalized at this point.
   // There is no point normalizing here, since we need to do it anyway after the truncation.

   IterationEnergy = Solver_.LastEnergy();
   IterationNumMultiplies = Solver_.LastIter();

   return IterationEnergy;
}

int DMRG::ExpandLeftEnvironment(int StatesWanted, int ExtraStatesPerSector)
{
   // Quick return if there is no need to expand the basis
   if (PreExpansionAlgo == PreExpansionAlgorithm::NoExpansion || (StatesWanted <= C->Basis1().total_dimension() && ExtraStatesPerSector <= 0))
      return C->Basis1().total_dimension();

   auto L = C; --L;
   StateComponent E = HamMatrices.left(); // the old E matrices
   HamMatrices.pop_left();
   auto HL = H; --HL;

   StateComponent LExpand = PreExpandBasis1(*L, *C, HamMatrices.left(), *HL, *H, HamMatrices.right(), PreExpansionAlgo, StatesWanted-C->Basis1().total_dimension(), ExtraStatesPerSector, Oversampling, ProjectTwoSiteTangent);

   #if 0
   // Orthogonalize the expansion vectors and add them to the left side
   OrthogonalizeColsAgainst(LExpand, L);
   StateComponent LNew = tensor_row_sum(L, LExpand);
   *CLeft = LNew;

   // Augment the C matrix with zeros
   StateComponent CExpand(CC.LocalBasis(), LExpand.Basis2(), CC.Basis2());
   *C = tensor_col_sum(CC, CExpand);
   SweepC = tensor_col_sum(SweepC, CExpand);

   // Expansion of the E matrices
   // There are 3 components we need to add.  The additional rows for (LExpand, CLeft),
   // the additional columns for (CLeft, LExpand), and the diagonal (LExpand, LExpand).
   // We can add the rows first, and then add the columns (including the diagonal)
   // Alternatively, we can reconstruct the new E matrices from LNew
   StateComponent ERows = contract_from_left(*HLeft, herm(LExpand), HamMatrices.left(), L);
   E = tensor_col_sum(E, ERows);
   StateComponent ECols = contract_from_left(*HLeft, herm(LNew), HamMatrices.left(), LExpand);
   E = tensor_row_sum(E, ECols);
   HamMatrices.push_left(E);

   #else
   StateComponent LNew = tensor_row_sum(*L, LExpand);
   OrthogonalizeBasis2_QR(LNew);

   // The full reconstruction would be:
   HamMatrices.push_left(contract_from_left(*HL, herm(LNew), HamMatrices.left(), LNew));

   // Map from the old basis to the new
   MatrixOperator U = scalar_prod(herm(LNew), *L);

   // Update L and C
   *L = LNew;
   this->ModifyLeftBasis(U);

   #endif

   return C->Basis1().total_dimension();
}

int DMRG::ExpandRightEnvironment(int StatesWanted, int ExtraStatesPerSector)
{
   // Quick return if there is no need to expand the basis
   if (PreExpansionAlgo == PreExpansionAlgorithm::NoExpansion || (StatesWanted <= C->Basis2().total_dimension() && ExtraStatesPerSector <= 0))
      return C->Basis2().total_dimension();

   auto R = C; ++R;
   StateComponent F = HamMatrices.right();  // the old F matrix
   HamMatrices.pop_right();
   auto HR = H; ++HR;

   StateComponent RExpand = PreExpandBasis2(*C, *R, HamMatrices.left(), *H, *HR, HamMatrices.right(), PreExpansionAlgo, StatesWanted-C->Basis2().total_dimension(), ExtraStatesPerSector, Oversampling, ProjectTwoSiteTangent);

   #if 0
   // In theory this code should be faster, but somehow it isn't. Enabling this makes the code slower,
   // and the CPU time per step is rather sporadic.

   // Orthogonalize the expansion vectors and add add them as new rows
   OrthogonalizeRowsAgainst(RExpand, R);
   StateComponent RNew = tensor_col_sum(R, RExpand);
   *CRight = RNew;

   // Augment the C matrix with zeros
   StateComponent CExpand(CC.LocalBasis(), CC.Basis1(), RExpand.Basis1());
   *C = tensor_row_sum(CC, CExpand);
   SweepC = tensor_row_sum(SweepC, CExpand);

   // Expansion of the F matrices
   // There are 3 components we need to add.  The additional rows for (RExpand, CRight),
   // the additional columns for (CRight, RExpand), and the diagonal (RExpand, RExpand).
   // We can add the rows first, and then add the columns (including the diagonal)
   // Alternatively, we can simply reconsruct the new F matrices from RNew
   StateComponent FRows = contract_from_right(herm(*HRight), RExpand, HamMatrices.right(), herm(R));
   F = tensor_col_sum(F, FRows);
   StateComponent FCols = contract_from_right(herm(*HRight), RNew, HamMatrices.right(), herm(RExpand));
   F = tensor_row_sum(F, FCols);
   HamMatrices.push_right(F);

   #else
   StateComponent RNew = tensor_col_sum(*R, RExpand);
   OrthogonalizeBasis1_LQ(RNew);

   // reconstruct the F matrix with the expanded environment
   // if we reconstructed the complete F matrix, it would look like:
   HamMatrices.push_right(contract_from_right(herm(*HR), RNew, HamMatrices.right(), herm(RNew)));

   // Map from the old basis to the new
   MatrixOperator U = scalar_prod(*R, herm(RNew));

   // Update C and R
   *R = RNew;
   this->ModifyRightBasis(U);

   #endif

   return C->Basis2().total_dimension();
}

void
DMRG::ShiftRight(MatrixOperator const& Lambda)
{
   // update blocks
   HamMatrices.push_left(contract_from_left(*H, herm(*C), HamMatrices.left(), *C));
   HamMatrices.pop_right();

   // next site
   ++Site_;
   ++H;
   ++C;

   *C = prod(Lambda, *C);

   // normalize
   *C *= 1.0 / norm_frob(*C);
}

void
DMRG::ShiftLeft(MatrixOperator const& Lambda)
{
   // update blocks
   HamMatrices.push_right(contract_from_right(herm(*H), *C, HamMatrices.right(), herm(*C)));
   HamMatrices.pop_left();

   // Move to the next site
   --Site_;
   --H;
   --C;

   *C = prod(*C, Lambda);

   // normalize
   *C *= 1.0 / norm_frob(*C);
}

void
DMRG::ModifyLeftBasis(MatrixOperator const& U)
{
   *C = prod(U, *C);
}

void
DMRG::ModifyRightBasis(MatrixOperator const& U)
{
   *C = prod(*C, U);
}

TruncationInfo DMRG::TruncateAndShiftLeft(StatesInfo const& States, int ExtraStates, int ExtraStatesPerSector)
{
   TruncationInfo Info;
   MatrixOperator X = TruncateExpandBasis1(*C, HamMatrices.left(), *H, HamMatrices.right(), PostExpansionAlgo,
                                           States, ExtraStates, ExtraStatesPerSector, Info, Oversampling,
                                           States.MaxStates);
   if (Verbose > 1)
   {
      std::cerr << "Truncating left basis, states=" << Info.KeptStates() << '\n';
   }

   this->ShiftLeft(X);

   IterationNumStates = Info.KeptStates();
   IterationTruncation += Info.TruncationError();
   IterationEntropy = std::max(IterationEntropy, Info.KeptEntropy());

   return Info;
}

TruncationInfo DMRG::TruncateAndShiftRight(StatesInfo const& States, int ExtraStates, int ExtraStatesPerSector)
{
   TruncationInfo Info;
   MatrixOperator X = TruncateExpandBasis2(*C, HamMatrices.left(), *H, HamMatrices.right(), PostExpansionAlgo,
                                           States, ExtraStates, ExtraStatesPerSector, Info, Oversampling,
                                           States.MaxStates);
   if (Verbose > 1)
   {
      std::cerr << "Truncating right basis, states=" << Info.KeptStates() << '\n';
   }

   this->ShiftRight(X);

   IterationNumStates = Info.KeptStates();
   IterationTruncation += Info.TruncationError();
   IterationEntropy = std::max(IterationEntropy, Info.KeptEntropy());

   return Info;
}

void DMRG::check_structure() const
{
   CHECK_EQUAL(HamMatrices.left().Basis1(), C->Basis1());
   CHECK_EQUAL(HamMatrices.right().Basis1(), C->Basis2());

   CHECK_EQUAL(HamMatrices.left().Basis2(), C->Basis1());
   CHECK_EQUAL(HamMatrices.right().Basis2(), C->Basis2());

   CHECK_EQUAL(C->LocalBasis(), H->LocalBasis1());
   CHECK_EQUAL(H->LocalBasis1(), H->LocalBasis1());
}
void DMRG::debug_check_structure() const
{
   this->check_structure();
   #if !defined(NDEBUG)
   #endif
}
