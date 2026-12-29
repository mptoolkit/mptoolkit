// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/ibc-tdvp.cpp
//
// Copyright (C) 2021-2023 Jesse Osborne <j.osborne@uqconnect.edu.au>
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

#include "ibc-tdvp.h"
#include "time-dependent-mpo.h"
#include "triangular_mpo_solver.h"
#include "common/gmprational.h"
#include "tensor/regularize.h"
#include "tensor/tensor_eigen.h"
#include "lattice/infinite-parser.h"
#include "lattice/unitcell-parser.h"
#include "linearalgebra/eigen.h"
#include "parser/parser.h"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace
{

std::complex<double> const I(0.0, 1.0);

int
RoundDownMultiple(int n, int m)
{
   // Return the greatest multiple of positive m which is <= n.  For example,
   // RoundDownMultiple(-1, 2) == -2.
   CHECK(m > 0);
   int r = n % m;
   if (r < 0)
      r += m;
   return n - r;
}

int
RoundUpMultiple(int n, int m)
{
   // Return the least multiple of positive m which is >= n.  For example,
   // RoundUpMultiple(-3, 2) == -2, so negative inputs can round to negative
   // multiples.
   CHECK(m > 0);
   int r = n % m;
   if (r < 0)
      r += m;
   return r == 0 ? n : n + (m - r);
}

WavefunctionSectionLeft
ExtendInitialWindow(WavefunctionSectionLeft const& Window,
                    InfiniteWavefunctionLeft const& PsiLeft,
                    InfiniteWavefunctionRight const& PsiRight,
                    int SitesLeft, int SitesRight,
                    int& Offset,
                    int& WindowLeftSites, int& WindowRightSites,
                    QuantumNumber& LeftQShift, QuantumNumber& RightQShift,
                    int Verbose)
{
   LinearWavefunction PsiWindowLinear;
   MatrixOperator Lambda;
   int const InitialWindowSize = Window.size();

   if (InitialWindowSize > 0)
   {
      std::tie(PsiWindowLinear, Lambda) = get_left_canonical(Window);
      PsiWindowLinear.set_back(prod(PsiWindowLinear.get_back(), Lambda));
   }
   else
   {
      PsiWindowLinear = LinearWavefunction();
      Lambda = Window.lambda_r();
      Lambda = Window.LeftU() * Lambda * Window.RightU();
   }

   Offset -= SitesLeft;

   auto CLeft = PsiLeft.end();
   for (int i = 0; i < WindowLeftSites; ++i)
      --CLeft;

   for (int i = 0; i < SitesLeft; ++i)
   {
      if (CLeft == PsiLeft.begin())
      {
         LeftQShift = delta_shift(LeftQShift, PsiLeft.qshift());
         CLeft = PsiLeft.end();
      }
      --CLeft;
      PsiWindowLinear.push_front(delta_shift(*CLeft, LeftQShift));
   }

   if (CLeft == PsiLeft.begin())
      LeftQShift = delta_shift(LeftQShift, PsiLeft.qshift());

   if (SitesLeft > 0 && InitialWindowSize == 0)
      PsiWindowLinear.set_back(prod(PsiWindowLinear.get_back(), Lambda));

   auto CRight = PsiRight.begin();
   for (int i = 0; i < WindowRightSites; ++i)
      ++CRight;

   for (int i = 0; i < SitesRight; ++i)
   {
      if (CRight == PsiRight.end())
      {
         RightQShift = delta_shift(RightQShift, adjoint(PsiRight.qshift()));
         CRight = PsiRight.begin();
      }
      PsiWindowLinear.push_back(delta_shift(*CRight, RightQShift));
      ++CRight;
   }

   if (CRight == PsiRight.end())
      RightQShift = delta_shift(RightQShift, adjoint(PsiRight.qshift()));

   if (SitesLeft == 0 && InitialWindowSize == 0)
      PsiWindowLinear.set_front(prod(Lambda, PsiWindowLinear.get_front()));

   WindowLeftSites = (WindowLeftSites + SitesLeft) % PsiLeft.size();
   WindowRightSites = (WindowRightSites + SitesRight) % PsiRight.size();

   if (PsiWindowLinear.empty())
      return WavefunctionSectionLeft(Lambda);

   MatrixOperator Identity = MatrixOperator::make_identity(PsiWindowLinear.Basis2());
   return WavefunctionSectionLeft::ConstructFromLeftOrthogonal(std::move(PsiWindowLinear),
                                                               Identity,
                                                               std::max(Verbose-1, 0));
}

// The normalized partial trace keeps terms supported on the untraced
// sites. Unlike selecting a single MPO channel it also removes identity
// factors hidden inside sums, e.g. (Z + I) x Z contains an on-site field.
using TraceMatrix = LinearAlgebra::SparseMatrix<std::complex<double>>;
using TraceVector = std::vector<std::complex<double>>;

// A normalized trace must preserve a constant diagonal exactly. Even
// a one-bit error in q can be amplified twice by a geometric tail.
std::optional<std::complex<double>>
CommonDiagonal(SimpleOperator const& Op)
{
   if (Op.size1() == 0 || Op.Basis1() != Op.Basis2())
      return std::nullopt;
   auto const Value = Op(0,0);
   for (int j = 1; j < Op.size1(); ++j)
      if (Op(j,j) != Value)
         return std::nullopt;
   return Value;
}

std::complex<double>
NormalizedTrace(SimpleOperator const& Op)
{
   auto const Common = CommonDiagonal(Op);
   return Common ? *Common : trace(Op) / double(Op.Basis1().total_degree());
}

TraceMatrix
PhysicalTrace(OperatorComponent const& Site)
{
   TraceMatrix Result(Site.size1(), Site.size2());
   QuantumNumber const Scalar(Site.GetSymmetryList());
   for (auto Row = iterate(Site.data()); Row; ++Row)
   {
      for (auto Entry = iterate(Row); Entry; ++Entry)
      {
         // Only the scalar sector contributes to the trace boundaries.
         // Keep the other diagonal sectors for the decay check as well.
         if (Site.Basis1()[Entry.index1()] != Site.Basis2()[Entry.index2()])
            continue;
         auto const Value = NormalizedTrace(project(*Entry, Scalar));
         if (Value != 0.0)
            Result(Entry.index1(), Entry.index2()) = Value;
      }
   }
   return Result;
}

struct TraceBoundaries
{
   std::vector<TraceVector> Left, Right;
};

// Test the squared modulus without rounding it to one first. A rounded
// unit phase has component errors at most eps/4 on [-1,1], contributing
// at most (x+y)*eps/2 to the squared modulus to first order. The inner
// fma adds at most |r|*eps/2. Square the larger component first to keep
// that error small, especially near the real and imaginary axes.
bool
IsRoundedUnitPhase(std::complex<double> z)
{
   auto const [x, y] = std::minmax({std::abs(z.real()), std::abs(z.imag())});
   double const r = std::fma(y, y, -1.0);
   double const Tol = (x + y + std::abs(r)) * (0.5 * std::numeric_limits<double>::epsilon());
   return std::abs(std::fma(x, x, r)) <= Tol;
}

// Non-unit factors can cancel exactly (2 times 1/2) or only after
// rounding. In this ambiguous case the stored doubles are exact binary
// rationals. Test their product without depending on long double width.
bool
ExactIdentityProduct(BasicFiniteMPO const& Diagonal)
{
   gmp::rational Real(1), Imag(0);
   for (auto const& Site : Diagonal)
   {
      std::complex<double> const Factor = Site(0,0).scalar()(0,0);
      gmp::rational const x(Factor.real()), y(Factor.imag());
      auto const NextReal = Real*x - Imag*y;
      Imag = Real*y + Imag*x;
      Real = NextReal;
   }
   return Real == 1 && Imag == 0;
}

// Once classification has established a single path through the cell,
// the trace product uses exactly the common entries checked here.
bool
IsIdentityProduct(BasicFiniteMPO const& Diagonal, double Gap)
{
   bool AllPhases = true;
   for (auto const& Site : Diagonal)
   {
      auto const Factor = CommonDiagonal(Site(0,0).scalar());
      if (!Factor)
         return false;
      AllPhases = AllPhases && IsRoundedUnitPhase(*Factor);
   }
   if (AllPhases)
      return Gap <= 8.0 * Diagonal.size() * std::numeric_limits<double>::epsilon();
   return Gap == 0.0 && ExactIdentityProduct(Diagonal);
}

// The trace and Hamiltonian solvers must agree before dividing by
// 1 - q. The normalized trace used by classify can differ from the
// stored coefficient by enough to cross the solver's unity cutoff.
std::complex<double>
TraceGap(BasicTriangularMPO const& H, int Channel, std::complex<double> q)
{
   if (q == 0.0)
      return 1.0;
   auto const Diagonal = H(Channel, Channel);
   auto const Gap = 1.0 - q;
   if (classify(Diagonal, DefaultEigenUnityEpsilon).is_identity())
   {
      if (IsIdentityProduct(Diagonal, std::abs(Gap)))
         return 0.0;
   }
   else if (Gap == 0.0 || std::abs(Gap) >= DefaultEigenUnityEpsilon)
      return Gap;

   std::ostringstream Msg;
   Msg.precision(15);
   Msg << "IBC TDVP encountered an unresolved MPO decay in channel " << Channel
       << " of the " << H.size() << "-site cell. ";
   if (Gap == 0.0)
      Msg << "The cell trace rounds to one, but the stored factors do not establish an identity.";
   else
      Msg << "The nonzero gap |1 - q| = " << std::abs(Gap) << " is unresolved.";
   Msg << " The Hamiltonian solver's unity tolerance is " << DefaultEigenUnityEpsilon
       << ". The domain-wall energy reference would be unreliable.";
   throw std::runtime_error(Msg.str());
}

TraceBoundaries
TraceEnvironments(BasicTriangularMPO const& H)
{
   // Only the transfer through a complete cell needs to be triangular.
   std::vector<TraceMatrix> T;
   for (auto const& Site : H)
      T.push_back(PhysicalTrace(Site));
   int const N = H.size();
   TraceMatrix Cell = T.front();
   for (int i = 1; i < N; ++i)
      Cell = Cell * T[i];

   TraceBoundaries Out;
   Out.Left.resize(N+1);
   Out.Right.resize(N+1);
   auto& L = Out.Left.front();
   auto& R = Out.Right.back();
   int const Last = Cell.size1()-1;
   L.resize(Last+1);
   R.resize(Last+1);
   L[0] = R[Last] = 1.0;

   // Solve the periodic trace equations for the intermediate channels.
   // An exact identity has a free constant coefficient. A decaying
   // channel has a unique one, even when the Hamiltonian solver would
   // round its diagonal to unity. Reject that ambiguity before either
   // solve, even if the trace source on this side happens to vanish.
   // Check each channel once and use the same gap in both directions.
   TraceVector Gaps(Last);
   for (int i = 1; i < Last; ++i)
      Gaps[i] = TraceGap(H, i, Cell(i,i));
   auto SumTail = [&](int i, std::complex<double> Source)
   {
      return Gaps[i] == 0.0 ? std::complex<double>{} : Source / Gaps[i];
   };
   for (int i = 0; i < Last; ++i)
   {
      if (i > 0)
         L[i] = SumTail(i, L[i]);
      for (auto J = iterate(Cell.vec()[i]); J; ++J)
         if (i < J.index() && J.index() < Last)
            L[J.index()] += L[i] * (*J);
   }
   for (int i = Last-1; i > 0; --i)
   {
      for (auto J = iterate(Cell.vec()[i]); J; ++J)
         if (J.index() > i)
            R[i] += (*J) * R[J.index()];
      R[i] = SumTail(i, R[i]);
   }

   // Propagate those two boundaries to each cut of the cell. These are
   // scalar weights, independent of the MPS bond dimension and state.
   for (int i = 0; i < N; ++i)
   {
      Out.Left[i+1].resize(T[i].size2());
      for (auto Row = iterate(T[i]); Row; ++Row)
         for (auto J = iterate(Row); J; ++J)
            Out.Left[i+1][J.index2()] += Out.Left[i][J.index1()] * (*J);
   }
   for (int i = N-1; i >= 0; --i)
   {
      Out.Right[i].resize(T[i].size1());
      for (auto Row = iterate(T[i]); Row; ++Row)
         for (auto J = iterate(Row); J; ++J)
            Out.Right[i][J.index1()] += (*J) * Out.Right[i+1][J.index2()];
   }
   return Out;
}

enum class BoundarySide { Left, Right };

// Both outer MPO strings are identities over a full cell, but their
// factors at a partial cut can differ. Propagate a scalar correction
// from the cell boundary in the channel that carries the Hamiltonian.
void
ShiftBoundary(std::deque<StateComponent>& Blocks, BasicTriangularMPO const& H,
              BoundarySide Side, std::complex<double> Shift)
{
   if (Shift == 0.0)
      return;
   int const N = H.size();
   DEBUG_CHECK_EQUAL(Blocks.size(), N+1);
   bool const Left = Side == BoundarySide::Left;
   for (int k = 0; k <= N; ++k)
   {
      auto& Block = Blocks[Left ? k : N-k];
      auto& Term = Left ? Block.back() : Block.front();
      // The right environment stores the adjoint of the contraction.
      Term += (Left ? Shift : std::conj(Shift)) * MatrixOperator::make_identity(Block.Basis1());
      if (k < N)
      {
         auto const Factor = Left ? H[k].bottom_right() : H[N-1-k].top_left();
         Shift *= NormalizedTrace(Factor.scalar());
      }
   }
}

// A bulk cell with no excitation must have zero excess energy. This fixes
// the sum of the offsets on its two semi-infinite environments to be the
// energy crossing the cut. Fix their difference by requiring that the
// corrected left and right scalar contributions have the same mean over
// cuts of the cell. This also accounts for nonuniform on-site energies.
template <typename Background>
std::pair<std::complex<double>, std::complex<double>>
StationaryBoundary(std::deque<StateComponent>& Blocks, Background const& Psi,
                   BasicTriangularMPO const& H, TraceBoundaries const& Traces, BoundarySide Side,
                   QuantumNumber const& WindowShift, double Tol, int Verbose)
{
   auto const [A, LambdaR] = get_left_canonical(Psi);
   auto const [LambdaL, B] = get_right_canonical(Psi);
   auto const QShift = Psi.qshift();
   auto E = Initial_E(H, Psi.Basis1());
   auto F = Initial_F(H, Psi.Basis2());
   MatrixOperator const RhoL = delta_shift(LambdaR*LambdaR, QShift);
   MatrixOperator const RhoR = delta_shift(LambdaL*LambdaL, adjoint(QShift));
   bool const Left = Side == BoundarySide::Left;
   std::complex<double> Energy;

   // Only the environment facing the window needs a full Hamiltonian
   // matrix. In the opposite one the scalar cancels in the offset.
   // The part orthogonal to the density has zero expectation at every
   // cut because each subsequent transfer preserves that expectation.
   // Keep the channels crossing the cut and skip the final GMRES solve.
   std::vector<MatrixPolyType> Other;
   if (Left)
   {
      Energy = SolveHamiltonianMPO_Left(E, A, QShift, H, RhoL, Tol, Verbose-1);
      SolveSimpleMPO_Right(Other, B, QShift, H, F.back(), RhoR, 1.0, false, 0, Tol,
                           DefaultEigenUnityEpsilon, Verbose-1);
   }
   else
   {
      Energy = SolveHamiltonianMPO_Right(F, B, QShift, H, RhoR, Tol, Verbose-1);
      SolveSimpleMPO_Left(Other, A, QShift, H, E.front(), RhoL, 1.0, false, 0, Tol,
                          DefaultEigenUnityEpsilon, Verbose-1);
   }
   auto& Opposite = Left ? F : E;
   for (int i = 1; i < Opposite.size()-1; ++i)
      Opposite[i] = Other[i].coefficient(0);

   auto const D = Psi.lambda_l();
   // F represents the adjoint. Take its conjugate in scalar contractions
   // and conjugate the reference when putting it back into F.
   auto const BondEnergy = inner_prod(delta_shift(F, QShift), prod(D, prod(E, D)));

   // Save the contractions needed by the window as we visit the cuts.
   if (Left)
      Blocks.push_back(delta_shift(E, WindowShift));
   else
      Blocks.push_front(delta_shift(F, WindowShift));

   // Average the difference between a prefix and a suffix of equal length.
   // Their contributions from the mean energy density cancel at each k.
   std::complex<double> Difference = 0.0;
   // Close each prefix and suffix with a trace on its complement.
   // The two backgrounds use the same trace reference, including
   // any state-independent scalar terms.
   int const Period = Traces.Left.size()-1;
   auto Prefix = A.begin();
   auto Suffix = B.end();
   int const N = H.size();
   for (int k = 0; k < N; ++k)
   {
      auto const X = Psi.lambda(k);
      auto const Y = Psi.lambda(N-k);
      int const Cut = k % Period;
      MatrixOperator const RhoX(X*X), RhoY(Y*Y);
      for (int i = 0; i < E.size(); ++i)
         if (Traces.Right[Cut][i] != 0.0)
            Difference += Traces.Right[Cut][i] * inner_prod(RhoX, E[i]);
      for (int i = 0; i < F.size(); ++i)
         if (Traces.Left[Period-Cut][i] != 0.0)
            Difference -= Traces.Left[Period-Cut][i] * inner_prod(F[i], RhoY);

      // Only the side used by the window needs the last transfer.
      if (Left || k+1 < N)
      {
         E = contract_from_left(H[k], herm(*Prefix), E, *Prefix);
         ++Prefix;
         if (Left)
            Blocks.push_back(delta_shift(E, WindowShift));
      }
      if (!Left || k+1 < N)
      {
         --Suffix;
         F = contract_from_right(herm(H[N-1-k]), *Suffix, F, herm(*Suffix));
         if (!Left)
            Blocks.push_front(delta_shift(F, WindowShift));
      }
   }
   Difference /= double(N);

   auto const Offset = 0.5 * (Left ? BondEnergy + Difference : BondEnergy - Difference);

   if (Verbose > 0)
   {
      auto const Name = Left ? "Left" : "Right";
      std::cout << Name << " energy = " << Energy << '\n'
                << Name << " bond energy = " << BondEnergy << '\n'
                << Name << " reference offset = " << Offset << '\n';
   }
   return {Energy, Offset};
}

} // namespace

WindowHamiltonian::WindowHamiltonian(std::string HamStrBackground, std::string HamStrWindow,
                                     int Size_, int Verbose_, int MagnusOrder_, std::string TimeVar_,
                                     int MagnusQuadrature_)
   : Hamiltonian(HamStrBackground, Size_, Verbose_, MagnusOrder_, TimeVar_, MagnusQuadrature_)
{
   if (HamStrWindow.empty())
   {
      WindowEmpty = true;
      WindowTimeDependent = false;
   }
   else
   {
      WindowEmpty = false;
      std::tie(WindowOperator, WindowLattice) = ParseOperatorStringAndLattice(HamStrWindow);

      try
      {
         WindowMPO = this->ParseWindowMPO();
         WindowTimeDependent = false;
      }
      catch (Parser::ParserError&)
      {
         if (Verbose > 1)
            std::cerr << "Parser error converting the window Hamiltonian to an MPO - assuming the window Hamiltonian is time-dependent.\n";
         WindowMPO = this->ParseWindowMPO({{TimeVar, 0.0}});
         WindowTimeDependent = true;
      }

      // Cannot do this since operator== is not defined for InfiniteLattice
      // objects: we just assume that this is satified.
      //CHECK_EQUAL(Lattice, LatticeWindow);
   }
}

UnitCellMPO
WindowHamiltonian::ParseWindowMPO(Function::ArgumentList Args) const
{
   for (auto const& Arg : WindowLattice.args())
      if (Args.find(Arg.first) == Args.end())
         Args.insert(Arg);

   return ParseUnitCellOperator(WindowLattice.GetUnitCell(), 0, WindowOperator, Args, &WindowLattice);
}

UnitCellMPO
WindowHamiltonian::WindowMPOForTime(std::complex<double> t, std::complex<double> dt) const
{
   if (!WindowTimeDependent)
      return WindowMPO;

   ValidateMagnusOrder(MagnusOrder);

   if (dt == 0.0)
      return this->ParseWindowMPO({{TimeVar, t}});

   int const QuadratureOrder = ResolveMagnusQuadratureOrder(MagnusOrder, MagnusQuadrature);
   auto const Quadrature = GaussLegendreMagnusQuadrature(QuadratureOrder);

   std::vector<UnitCellMPO> Samples;
   Samples.reserve(QuadratureOrder);
   for (double Node : Quadrature.Nodes)
      Samples.push_back(this->ParseWindowMPO({{TimeVar, t + Node * dt}}));

   UnitCellMPO Result = Quadrature.Weights[0] * Samples[0];
   for (int i = 1; i < QuadratureOrder; ++i)
      Result += Quadrature.Weights[i] * Samples[i];

   if (MagnusOrder >= 4)
   {
      for (int i = 0; i < QuadratureOrder; ++i)
      {
         for (int j = i+1; j < QuadratureOrder; ++j)
         {
            double const Gamma = Quadrature.CommutatorWeights[i][j];
            if (Gamma != 0.0)
               Result += (-I * dt * Gamma) * commutator(Samples[i], Samples[j]);
         }
      }
   }

   return Result;
}

BasicTriangularMPO
WindowHamiltonian::WindowTriangularMPO(int LeftUC, int RightUC,
                                       std::complex<double> t, std::complex<double> dt) const
{
   UnitCellMPO WindowMPO_ = this->WindowMPOForTime(t, dt);
   if (WindowMPO_.is_null())
      return BasicTriangularMPO();

   if ((LeftUC > WindowMPO_.offset())
    || (RightUC < WindowMPO_.offset() + WindowMPO_.size()))
      throw std::runtime_error("WindowHamiltonian: The requested range does not contain the support of the window operators in full unit cells.");

   // We have to put the window MPO in triangular form so it can be added
   // onto the triangular background MPO.
   return make_triangular(ExtendToCover(WindowMPO_, RightUC-LeftUC, LeftUC));
}

BasicTriangularMPO
WindowHamiltonian::operator()(int Left, int Right, std::complex<double> t, std::complex<double> dt) const
{
   // Initialize the background Hamiltonian for the whole unit cells inside the window.
   BasicTriangularMPO BackgroundMPO = this->Hamiltonian::operator()(t, dt);

   int UCSize = BackgroundMPO.size();

   // Find the left and right indices inside the window which are integer
   // multiples of the unit cell size.
   int LeftUC = -numerics::divp(-Left, UCSize).quot;
   int RightUC = numerics::divp(Right, UCSize).quot;
   // The remainders.
   int LeftRem = numerics::divp(-Left, UCSize).rem;
   int RightRem = numerics::divp(Right, UCSize).rem;

   // The background is assembled by repeating whole unit cells, then attaching
   // partial cells at the edges.  That requires at least one whole unit cell in
   // the requested range.
   if (RightUC < LeftUC)
      throw std::runtime_error("WindowHamiltonian: The requested range has no whole background unit cell.");

   // Extend the background Hamiltonian to fill the desired range with respect
   // to full unit cells (the leftover terms for partial unit cells are added
   // later).
   BasicTriangularMPO Result = repeat(BackgroundMPO, RightUC-LeftUC);

   // Add the window Hamiltonian if it exists.
   if (!WindowEmpty)
   {
      BasicTriangularMPO WindowMPO_ = this->WindowTriangularMPO(LeftUC * UCSize, RightUC * UCSize, t, dt);
      if (!WindowMPO_.empty())
         Result = Result + WindowMPO_;
   }

   // Now add the leftover terms to Hamiltonian by partially incorporating unit
   // cells from the left/right boundaries.
   std::vector<OperatorComponent> HamiltonianNew(Result.data().begin(), Result.data().end());

   auto HLeft = BackgroundMPO.end();
   for (int i = 0; i < LeftRem; ++i)
   {
      --HLeft;
      HamiltonianNew.insert(HamiltonianNew.begin(), *HLeft);
   }

   auto HRight = BackgroundMPO.begin();
   for (int i = 0; i < RightRem; ++i)
   {
      HamiltonianNew.insert(HamiltonianNew.end(), *HRight);
      ++HRight;
   }

   Result = BasicTriangularMPO(HamiltonianNew);

   return Result;
}

IBC_TDVP::IBC_TDVP(IBCWavefunction const& Psi_, WindowHamiltonian const& Ham_, IBC_TDVPSettings const& Settings_)
   : TDVP(Ham_, Settings_),
   HamWindow(Ham_), GMRESTol(Settings_.GMRESTol), FidTol(Settings_.FidTol), NExpand(Settings_.NExpand),
   Comoving(Settings_.Comoving), WindowExpansion(Settings_.WindowExpansion), PsiLeft(Psi_.left()), PsiRight(Psi_.right())
{
   // This IBC TDVP algorithm assumes stationary semi-infinite backgrounds.
   // A time-dependent background would evolve those backgrounds too, which is
   // a different algorithm rather than a local environment refresh.  Only the
   // finite window Hamiltonian may be time-dependent here.
   CHECK(Ham.is_time_dependent() == false);

   Time = InitialTime;
   std::complex<double> dt = Comp.Beta.back()*Timestep;

   //-----------------------------------
   // Handle the boundary wavefunctions.
   //-----------------------------------

   LeftQShift = Psi_.left_qshift();
   RightQShift = Psi_.right_qshift();
   WindowLeftSites = Psi_.window_left_sites();
   WindowRightSites = Psi_.window_right_sites();
   Offset = Psi_.window_offset();

   WavefunctionSectionLeft InitialWindow = Psi_.window();
   if (!HamWindow.is_window_empty() && HamWindow.window_size() > 0)
   {
      int const RequiredLeft = RoundDownMultiple(HamWindow.window_offset(), std::ssize(PsiLeft));
      int const RequiredRight = RoundUpMultiple(HamWindow.window_offset() + HamWindow.window_size(),
                                                std::ssize(PsiRight));
      int const SitesLeft = std::max(Offset - RequiredLeft, 0);
      int const SitesRight = std::max(RequiredRight - (Offset + std::ssize(InitialWindow)), 0L);

      if (SitesLeft > 0 || SitesRight > 0)
      {
         if (Verbose > 0)
            std::cout << "Expanding initial window by " << SitesLeft << " sites on the left and "
                      << SitesRight << " sites on the right to cover the window Hamiltonian." << '\n';

         InitialWindow = ExtendInitialWindow(InitialWindow, PsiLeft, PsiRight,
                                             SitesLeft, SitesRight,
                                             Offset, WindowLeftSites, WindowRightSites,
                                             LeftQShift, RightQShift, Verbose);
      }
   }

   if (Verbose > 0)
      std::cout << "Constructing Hamiltonian block operators..." << '\n';

   // Set left/right Hamiltonian sizes to match the unit cell sizes.
   HamiltonianLeft = Ham();
   HamiltonianRight = Ham();
   auto const Traces = TraceEnvironments(HamiltonianLeft);

   if (HamiltonianLeft.size() < PsiLeft.size())
      HamiltonianLeft = repeat(HamiltonianLeft, PsiLeft.size() / HamiltonianLeft.size());
   CHECK_EQUAL(HamiltonianLeft.size(), PsiLeft.size());

   if (HamiltonianRight.size() < PsiRight.size())
      HamiltonianRight = repeat(HamiltonianRight, PsiRight.size() / HamiltonianRight.size());
   CHECK_EQUAL(HamiltonianRight.size(), PsiRight.size());

   // Keep the origin at site 0 as the window grows. The table on the
   // left starts one cell before the cut at Offset + WindowLeftSites.
   std::complex<double> LeftOffset, RightOffset;
   std::tie(LeftEnergy, LeftOffset) = StationaryBoundary(HamLeftUC, PsiLeft, HamiltonianLeft,
                                                       Traces, BoundarySide::Left, LeftQShift, GMRESTol, Verbose);
   double const LeftCells = (double(Offset) + WindowLeftSites) / PsiLeft.size();
   auto const LeftShift = (LeftCells - 1.0) * LeftEnergy - LeftOffset;
   ShiftBoundary(HamLeftUC, HamiltonianLeft, BoundarySide::Left, LeftShift);
   for (auto const& Block : HamLeftUC)
      MaxStates = std::max(MaxStates, Block.Basis1().total_dimension());
   HLeft = HamiltonianLeft.end();
   CLeft = PsiLeft.end();

   // The right table starts one cell beyond the last complete cut. Its
   // Hamiltonian component is the adjoint of the physical operator.
   std::tie(RightEnergy, RightOffset) = StationaryBoundary(HamRightUC, PsiRight, HamiltonianRight,
                                                         Traces, BoundarySide::Right, RightQShift, GMRESTol, Verbose);
   double const RightCells = (double(Offset) + InitialWindow.size() - WindowRightSites) / PsiRight.size();
   auto const RightShift = -(RightCells + 1.0) * RightEnergy - RightOffset;
   ShiftBoundary(HamRightUC, HamiltonianRight, BoundarySide::Right, RightShift);
   for (auto const& Block : HamRightUC)
      MaxStates = std::max(MaxStates, Block.Basis1().total_dimension());
   HRight = HamiltonianRight.begin();
   CRight = PsiRight.begin();

   // Initialize the boundaries for the window Hamiltonian environment.
   HamLeft = HamLeftUC.cend();
   --HamLeft;
   for (int i = 0; i < WindowLeftSites; ++i)
      --CLeft, --HamLeft;

   HamL.push_back(*HamLeft);

   HamRight = HamRightUC.cbegin();
   for (int i = 0; i < WindowRightSites; ++i)
      ++CRight, ++HamRight;

   HamR.push_front(*HamRight);

   ++HamRight;

   //-------------------
   // Handle the window.
   //-------------------

   LeftStop = Settings_.EvolutionWindowLeft;
   RightStop = Settings_.EvolutionWindowRight;
   if (LeftStop == RightStop + 1)
      ++RightStop;
   Site = Offset;

   // Check whether there are any sites in the window, and if not, add some.
   if (InitialWindow.size() == 0)
   {
      // A finite window operator with nonzero support is incorporated into
      // InitialWindow above.  An empty window can only remain here when there
      // is no finite window support to include.
      CHECK(HamWindow.is_window_empty() || HamWindow.window_size() == 0);

      Psi = LinearWavefunction();
      MatrixOperator Lambda = InitialWindow.lambda_r();
      Lambda = InitialWindow.LeftU() * Lambda * InitialWindow.RightU();

      HamiltonianWindow = BasicTriangularMPO();

      if (Verbose > 1)
         std::cout << "Initial window size = 0, adding site to window..." << '\n';

      this->ExpandWindowRight();

      // Incorporate the Lambda matrix into the wavefunction.
      *C = prod(Lambda, *C);

      HamR.pop_front();
   }
   else // Handle windows with > 0 sites.
   {
      MatrixOperator Lambda;
      std::tie(Psi, Lambda) = get_left_canonical(InitialWindow);

      C = Psi.begin();

      // Get the Hamiltonian for the window, being the sum of the background
      // Hamiltonian and the window Hamiltonian.
      HamiltonianWindow = HamWindow(Offset, Offset + std::ssize(Psi), Time-dt, dt);

      // Update iterators for the boundary MPOs to be added into the window when expanding.
      for (int i = 0; i < WindowLeftSites; ++i)
         --HLeft;

      for (int i = 0; i < WindowRightSites; ++i)
         ++HRight;

      H = HamiltonianWindow.begin();

      // Construct the left Hamiltonian environments for the window.
      while (C != Psi.end())
      {
         if (Verbose > 1)
            std::cout << "Site " << Site << '\n';
         HamL.push_back(contract_from_left(*H, herm(*C), HamL.back(), *C));
         MaxStates = std::max(MaxStates, (*C).Basis2().total_dimension());
         ++H, ++C, ++Site;
      }

      --H, --C, --Site;
      *C = prod(*C, Lambda);
      HamL.pop_back();
   }

   // Set the initial LeftStop for a comoving window.
   if (Comoving != 0)
      LeftStop = RightStop - Comoving + 1;

   if (!HamWindow.is_window_empty() && HamWindow.window_size() > 0)
   {
      LeftStop = std::min(LeftStop, HamWindow.window_offset());
      RightStop = std::max(RightStop, HamWindow.window_offset() + HamWindow.window_size() - 1);
   }

   // Ensure that the window contains LeftStop and RightStop.
   while (LeftStop < Offset)
      this->ExpandWindowLeft();

   while (RightStop > Offset + std::ssize(Psi) - 1)
      this->ExpandWindowRight();

   // Keep a guard site outside each edge of the evolution window before the
   // initial orthogonalization passes.  Waiting until after the pass can put
   // the orthogonality centre exactly on a finite-window boundary.
   if (LeftStop == Offset)
      this->ExpandWindowLeft();

   //----------------------------------------------------
   // Initialize the evolution window expansion criteria.
   //----------------------------------------------------

   // Right-orthogonalize the window.
   while (Site > LeftStop)
   {
      // Perform SVD to right-orthogonalize current site.
      MatrixOperator U;
      RealDiagonalOperator D;

      std::tie(U, D) = OrthogonalizeBasis1(*C);

      // Update the effective Hamiltonian.
      HamR.push_front(contract_from_right(herm(*H), *C, HamR.front(), herm(*C)));

      // Move to the next site.
      --Site;
      --H;
      --C;

      *C = prod(*C, U*D);

      HamL.pop_back();
   }

   // Save the left reference A-matrices.
   CRefLeft = *C;
   --C;
   CRefLeft2 = *C;
   ++C;

   if (RightStop == Offset + std::ssize(Psi) - 1)
      this->ExpandWindowRight();

   // Left-orthogonalize the window.
   while (Site < RightStop)
   {
      // Perform SVD to left-orthogonalize current site.
      MatrixOperator Vh;
      RealDiagonalOperator D;

      std::tie(D, Vh) = OrthogonalizeBasis2(*C);

      // Update the effective Hamiltonian.
      HamL.push_back(contract_from_left(*H, herm(*C), HamL.back(), *C));

      // Move to the next site.
      ++Site;
      ++H;
      ++C;

      *C = prod(D*Vh, *C);

      HamR.pop_front();
   }

   // Save the right reference A-matrices.
   CRefRight = *C;
   ++C;
   CRefRight2 = *C;
   --C;
}

IBCWavefunction
IBC_TDVP::Wavefunction() const
{
   MatrixOperator I = MatrixOperator::make_identity(Psi.Basis2());
   WavefunctionSectionLeft PsiWindow = WavefunctionSectionLeft::ConstructFromLeftOrthogonal(std::move(Psi), I, Verbose-1);

   return IBCWavefunction(PsiLeft, PsiWindow, PsiRight, LeftQShift, RightQShift, Offset, WindowLeftSites, WindowRightSites);
}

void
IBC_TDVP::ExpandWindowLeft()
{
   --HLeft, --CLeft, --HamLeft;

   // Add the site to the window.
   Psi.push_front(delta_shift(*CLeft, LeftQShift));

   --Offset;
   ++WindowLeftSites;

   // Add the site's MPO to the window MPO.
   std::vector<OperatorComponent> HamiltonianNew;
   HamiltonianNew.insert(HamiltonianNew.begin(), HamiltonianWindow.data().begin(), HamiltonianWindow.data().end());
   HamiltonianNew.insert(HamiltonianNew.begin(), *HLeft);
   HamiltonianWindow = BasicTriangularMPO(HamiltonianNew);

   // Add the site's E matrix to the deque.
   HamL.push_front(*HamLeft);

   // Reset iterators to previous location.
   C = Psi.begin();
   H = HamiltonianWindow.begin();
   for (int i = Offset; i < Site; ++i)
      ++C, ++H;

   if (CLeft == PsiLeft.begin())
   {
      // Moving the table out by a cell must also remove that cell's energy.
      LeftQShift = delta_shift(LeftQShift, PsiLeft.qshift());

      for (StateComponent& I : HamLeftUC)
         I = delta_shift(I, PsiLeft.qshift());
      ShiftBoundary(HamLeftUC, HamiltonianLeft, BoundarySide::Left, -LeftEnergy);

      HLeft = HamiltonianLeft.end();
      CLeft = PsiLeft.end();
      HamLeft = HamLeftUC.cend();
      --HamLeft;

      WindowLeftSites = 0;
   }
}

void
IBC_TDVP::ExpandWindowRight()
{
   // Add the site to the window.
   Psi.push_back(delta_shift(*CRight, RightQShift));

   ++WindowRightSites;

   // Add the site's MPO to the window MPO.
   std::vector<OperatorComponent> HamiltonianNew;
   HamiltonianNew.insert(HamiltonianNew.begin(), *HRight);
   HamiltonianNew.insert(HamiltonianNew.begin(), HamiltonianWindow.data().begin(), HamiltonianWindow.data().end());
   HamiltonianWindow = BasicTriangularMPO(HamiltonianNew);

   // Add the site's F matrix to the deque.
   HamR.push_back(*HamRight);

   // Reset iterators to previous location.
   C = Psi.end();
   H = HamiltonianWindow.end();
   for (auto i = Offset + std::ssize(Psi) - 1; i >= Site; --i)
      --C, --H;

   ++HRight, ++CRight, ++HamRight;
   if (CRight == PsiRight.end())
   {
      // Moving the table out by a cell must also remove that cell's energy.
      RightQShift = delta_shift(RightQShift, adjoint(PsiRight.qshift()));

      for (StateComponent& I : HamRightUC)
         I = delta_shift(I, adjoint(PsiRight.qshift()));
      ShiftBoundary(HamRightUC, HamiltonianRight, BoundarySide::Right, -RightEnergy);

      HRight = HamiltonianRight.begin();
      CRight = PsiRight.begin();
      HamRight = HamRightUC.cbegin();
      ++HamRight;

      WindowRightSites = 0;
   }
}

void
IBC_TDVP::ExpandEvolutionWindowLeft()
{
   PRECONDITION(Site == LeftStop);

   // Expand the window if needed.
   while (LeftStop <= Offset + 1)
      this->ExpandWindowLeft();

   --LeftStop;

   // Obtain the left reference matrices.
   // We need to incorporate Lambda into CRefLeft, so we get that first.
   StateComponent CRightOrtho = *C;
   MatrixOperator U;
   RealDiagonalOperator D;

   std::tie(U, D) = OrthogonalizeBasis1(CRightOrtho);

   --C;
   CRefLeft = (*C)* U*D;
   --C;
   CRefLeft2 = *C;
   ++C;
   ++C;
}

void
IBC_TDVP::ExpandEvolutionWindowRight()
{
   PRECONDITION(Site == RightStop);

   // Expand the window if needed.
   while (RightStop >= Offset + std::ssize(Psi) - 2)
      this->ExpandWindowRight();

   ++RightStop;

   // For a comoving window, update LeftStop as well.
   // NOTE: This will break CRefLeft(2), but we won't need them anyway,
   // so it should be fine(?)
   if (Comoving != 0)
      ++LeftStop;

   // Obtain the right reference matrices.
   // We need to incorporate Lambda into CRefRight, so we get that first.
   StateComponent CLeftOrtho = *C;
   MatrixOperator Vh;
   RealDiagonalOperator D;

   std::tie(D, Vh) = OrthogonalizeBasis2(CLeftOrtho);

   ++C;
   CRefRight = D*Vh * (*C);
   ++C;
   CRefRight2 = *C;
   --C;
   --C;
}

double
IBC_TDVP::CalculateFidelityLossLeft()
{
   --C;
   MatrixOperator Result = scalar_prod(herm(CRefLeft2), *C);
   ++C;
   Result = operator_prod(herm(CRefLeft), Result, *C);

   // The fidelity is given by the sum of singular values, so we calculate the SVD.
   MatrixOperator U, Vh;
   RealDiagonalOperator D;
   SingularValueDecomposition(Result, U, D, Vh);

   return 1.0 - trace(D);
}

double
IBC_TDVP::CalculateFidelityLossRight()
{
   ++C;
   MatrixOperator Result = scalar_prod(*C, herm(CRefRight2));
   --C;
   Result = operator_prod(*C, Result, herm(CRefRight));

   // The fidelity is given by the sum of singular values, so we calculate the SVD.
   MatrixOperator U, Vh;
   RealDiagonalOperator D;
   SingularValueDecomposition(Result, U, D, Vh);

   return 1.0 - trace(D);
}

void
IBC_TDVP::SweepLeftEW(std::complex<double> Tau, bool Expand)
{
   while (Site > LeftStop)
   {
      if (Expand)
         this->ExpandLeft();
      this->EvolveCurrentSite(Tau);
      this->IterateLeft(Tau);
   }

   if (Expand)
   {
      // Add an extra site to the window if there isn't one.
      // (This shouldn't be able to happen anyway(?), so this is here just in case.)
      if (LeftStop == Offset)
         this->ExpandWindowLeft();
      this->ExpandLeft();
   }
   this->EvolveCurrentSite(Tau);

   // Expand the evolution window until the fidelity loss is below tolerance.
   double FidLoss = this->CalculateFidelityLossLeft();
   while (FidLoss > FidTol)
   {
      if (Verbose > 0)
         std::cout << "FidelityLossLeft=" << FidLoss
                   << ", expanding window..." << '\n';

      this->ExpandEvolutionWindowLeft();

      this->IterateLeft(Tau);

      while (Site > LeftStop)
      {
         if (Expand)
            this->ExpandLeft();
         this->EvolveCurrentSite(Tau);
         this->IterateLeft(Tau);
      }

      if (Expand)
      {
         if (LeftStop == Offset)
            this->ExpandWindowLeft();
         this->ExpandLeft();
      }
      this->EvolveCurrentSite(Tau);

      FidLoss = this->CalculateFidelityLossLeft();
   }

   if (Verbose > 0)
      std::cout << "FidelityLossLeft=" << FidLoss << '\n';
}

void
IBC_TDVP::SweepRightEW(std::complex<double> Tau, bool Expand)
{
   while (Site < RightStop)
   {
      if (Expand)
         this->ExpandRight();
      this->EvolveCurrentSite(Tau);
      this->IterateRight(Tau);
   }

   if (Expand)
   {
      // Add an extra site to the window if there isn't one.
      // (This shouldn't be able to happen anyway(?), so this is here just in case.)
      if (RightStop == Offset + std::ssize(Psi) - 1)
         this->ExpandWindowRight();
      this->ExpandRight();
   }
   this->EvolveCurrentSite(Tau);

   // Expand the evolution window until the fidelity loss is below tolerance.
   double FidLoss = this->CalculateFidelityLossRight();
   while (FidLoss > FidTol)
   {
      if (Verbose > 0)
         std::cout << "FidelityLossRight=" << FidLoss
                   << ", expanding window..." << '\n';

      this->ExpandEvolutionWindowRight();

      this->IterateRight(Tau);

      while (Site < RightStop)
      {
         if (Expand)
            this->ExpandRight();
         this->EvolveCurrentSite(Tau);
         this->IterateRight(Tau);
      }

      if (Expand)
      {
         if (RightStop == Offset + std::ssize(Psi) - 1)
            this->ExpandWindowRight();
         this->ExpandRight();
      }
      this->EvolveCurrentSite(Tau);

      FidLoss = this->CalculateFidelityLossRight();
   }

   if (Verbose > 0)
      std::cout << "FidelityLossRight=" << FidLoss << '\n';
}

void
IBC_TDVP::SweepRightFinalEW(std::complex<double> Tau, bool Expand)
{
   // Add an extra site to the window if there isn't one.
   // (This shouldn't be able to happen anyway(?), so this is here just in case.)
   if (RightStop == Offset + std::ssize(Psi) - 1)
      this->ExpandWindowRight();

   if (Expand)
      this->ExpandRight();
   this->EvolveCurrentSite(Tau);
   this->CalculateEps1();

   while (Site < RightStop)
   {
      this->IterateRight(Tau);
      if (Expand)
         this->ExpandRight();
      this->EvolveCurrentSite(Tau);
      this->CalculateEps12();
   }

   double FidLoss = this->CalculateFidelityLossRight();
   while (FidLoss > FidTol)
   {
      if (Verbose > 0)
         std::cout << "FidelityLossRight=" << FidLoss
                   << ", expanding window..." << '\n';

      this->ExpandEvolutionWindowRight();

      this->IterateRight(Tau);

      while (Site < RightStop)
      {
         if (Expand)
            this->ExpandRight();
         this->EvolveCurrentSite(Tau);
         this->CalculateEps12();
         this->IterateRight(Tau);
      }

      if (Expand)
      {
         if (RightStop == Offset + std::ssize(Psi) - 1)
            this->ExpandWindowRight();
         this->ExpandRight();
      }
      this->EvolveCurrentSite(Tau);
      this->CalculateEps12();

      FidLoss = this->CalculateFidelityLossRight();
   }

   if (Verbose > 0)
      std::cout << "FidelityLossRight=" << FidLoss << '\n';
}

void
IBC_TDVP::UpdateWindowHamiltonian(std::complex<double> t, std::complex<double> dt)
{
   if (!HamWindow.is_window_time_dependent())
      return;

   HamiltonianWindow = HamWindow(Offset, Offset + std::ssize(Psi), t, dt);

   if (Verbose > 1)
      std::cout << "Recalculating window Hamiltonian environment..." << '\n';

   StateComponent LeftBoundary = HamL.front();
   StateComponent RightBoundary = HamR.back();

   HamL = std::deque<StateComponent>();
   HamL.push_back(LeftBoundary);

   LinearWavefunction::iterator CLocal = Psi.begin();
   BasicTriangularMPO::const_iterator HLocal = HamiltonianWindow.begin();
   int SiteLocal = Offset;

   while (SiteLocal < Site)
   {
      if (Verbose > 1)
         std::cout << "Site " << SiteLocal << '\n';
      HamL.push_back(contract_from_left(*HLocal, herm(*CLocal), HamL.back(), *CLocal));
      ++HLocal, ++CLocal, ++SiteLocal;
   }

   HamR = std::deque<StateComponent>();
   HamR.push_front(RightBoundary);

   CLocal = Psi.end();
   HLocal = HamiltonianWindow.end();
   SiteLocal = Offset + std::ssize(Psi);

   while (SiteLocal > Site + 1)
   {
      --HLocal, --CLocal, --SiteLocal;
      if (Verbose > 1)
         std::cout << "Site " << SiteLocal << '\n';
      HamR.push_front(contract_from_right(herm(*HLocal), *CLocal, HamR.front(), herm(*CLocal)));
   }

   C = Psi.begin();
   H = HamiltonianWindow.begin();
   for (int i = Offset; i < Site; ++i)
      ++C, ++H;
}

void
IBC_TDVP::Evolve(bool Expand)
{
   // Reset MaxStates count for next sweep
   MaxStates = 1;

   Time = InitialTime + ((double) TStep)*Timestep;
   ++TStep;
   Eps1SqSum = 0.0;
   Eps2SqSum = 0.0;

   std::vector<double>::const_iterator Alpha = Comp.Alpha.cbegin();
   std::vector<double>::const_iterator Beta = Comp.Beta.cbegin();

   if (NExpand != 0)
      if (TStep % NExpand == 0)
         this->ExpandEvolutionWindowRight();

   this->UpdateWindowHamiltonian(Time, (*Alpha)*Timestep);
   if (Comoving == 0 && WindowExpansion)
      this->SweepLeftEW((*Alpha)*Timestep, Expand);
   else
      this->SweepLeft((*Alpha)*Timestep, Expand);
   Time += (*Alpha)*Timestep;
   ++Alpha;

   if (NExpand != 0 && Comoving == 0)
      if (TStep % NExpand == 0)
         this->ExpandEvolutionWindowLeft();

   while (Alpha != Comp.Alpha.cend())
   {
      this->UpdateWindowHamiltonian(Time, (*Beta)*Timestep);
      if (WindowExpansion)
         this->SweepRightEW((*Beta)*Timestep, Expand);
      else
         this->SweepRight((*Beta)*Timestep, Expand);
      Time += (*Beta)*Timestep;
      ++Beta;

      this->UpdateWindowHamiltonian(Time, (*Alpha)*Timestep);
      if (Comoving == 0 && WindowExpansion)
         this->SweepLeftEW((*Alpha)*Timestep, Expand);
      else
         this->SweepLeft((*Alpha)*Timestep, Expand);
      Time += (*Alpha)*Timestep;
      ++Alpha;
   }

   this->UpdateWindowHamiltonian(Time, (*Beta)*Timestep);
   if (Epsilon)
   {
      if (WindowExpansion)
         this->SweepRightFinalEW((*Beta)*Timestep, Expand);
      else
         this->SweepRightFinal((*Beta)*Timestep, Expand);
   }
   else
   {
      if (WindowExpansion)
         this->SweepRightEW((*Beta)*Timestep, Expand);
      else
         this->SweepRight((*Beta)*Timestep, Expand);
   }
   Time += (*Beta)*Timestep;
}

void
IBC_TDVP::Evolve2()
{
   // Reset MaxStates count for next sweep
   MaxStates = 1;

   Time = InitialTime + ((double) TStep)*Timestep;
   ++TStep;
   TruncErrSum = 0.0;

   std::vector<double>::const_iterator Alpha = Comp.Alpha.cbegin();
   std::vector<double>::const_iterator Beta = Comp.Beta.cbegin();

   if (NExpand != 0)
   {
      if (TStep % NExpand == 0)
      {
         // Expand the window if needed.
         while (RightStop >= Offset + std::ssize(Psi) - 2)
            this->ExpandWindowRight();

         ++RightStop;

         // For a comoving window, update LeftStop as well.
         if (Comoving != 0)
            ++LeftStop;
      }
   }


   this->UpdateWindowHamiltonian(Time, (*Alpha)*Timestep);
   this->SweepLeft2((*Alpha)*Timestep);
   Time += (*Alpha)*Timestep;
   ++Alpha;

   if (NExpand != 0 && Comoving == 0)
   {
      if (TStep % NExpand == 0)
      {
         // Expand the window if needed.
         while (LeftStop <= Offset + 1)
            this->ExpandWindowLeft();

         --LeftStop;
      }
   }

   this->UpdateWindowHamiltonian(Time, (*Beta)*Timestep);
   this->SweepRight2((*Beta)*Timestep);
   Time += (*Beta)*Timestep;
   ++Beta;

   while (Alpha != Comp.Alpha.cend())
   {
      this->UpdateWindowHamiltonian(Time, (*Alpha)*Timestep);
      this->SweepLeft2((*Alpha)*Timestep);
      Time += (*Alpha)*Timestep;
      ++Alpha;

      this->UpdateWindowHamiltonian(Time, (*Beta)*Timestep);
      this->SweepRight2((*Beta)*Timestep);
      Time += (*Beta)*Timestep;
      ++Beta;
   }

   if (Epsilon)
      this->CalculateEps();
}
