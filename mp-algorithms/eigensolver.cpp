// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/eigensolver.cpp
//
// Copyright (C) 2016-2024 Ian McCulloch <ian@qusim.net>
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

#include "eigensolver.h"
#include "mp-algorithms/lanczos.h"
#include "mp-algorithms/arnoldi.h"
#include "mp-algorithms/gmres.h"
#include "mp-algorithms/davidson.h"

#include "mps/packunpack.h"
#include <cmath>
#include <stdexcept>

extern bool DoLogElement;

bool DoLogThisTime = false;

struct MPSMultiply
{
   MPSMultiply(StateComponent const& E_, OperatorComponent const& H_, StateComponent const& F_)
      : E(E_), H(H_), F(F_)
   {
   }

   StateComponent operator()(StateComponent const& Psi) const
   {
      StateComponent R = operator_prod_inner(H, E, Psi, herm(F));
      if (DoLogThisTime) {
         DoLogElement = true;
         DoLogThisTime = false;
      }
      else
         DoLogElement = false;
      return R;
   }

   StateComponent const& E;
   OperatorComponent const& H;
   StateComponent const& F;
};

namespace
{
// Count independent reduced coefficients, including allowed blocks which
// happen to be zero in the guess. Stop as soon as the Krylov budget fits.
int LanczosLimit(VectorBasis const& Left, VectorBasis const& Right,
                 BasisList const& Local, int Budget)
{
   std::size_t Dim = 0;
   for (auto const& q : Local)
      for (unsigned i = 0; i < Left.size(); ++i)
         for (unsigned j = 0; j < Right.size(); ++j)
            if (is_transform_target(Right[j], q, Left[i]))
            {
               Dim += std::size_t(Left.dim(i)) * Right.dim(j);
               if (Dim >= std::size_t(Budget))
                  return Budget;
            }
   if (Dim == 0)
      throw std::runtime_error("Empty local Hilbert space in Lanczos");
   return int(Dim);
}

template <typename MultiplyFunc>
double ProjectedLanczos(StateComponent& C, MultiplyFunc const& Multiply,
                        std::vector<StateComponent> const& Constraints,
                        int& Iterations, double& Tol, int MinIter, int Verbose)
{
   // PackStateComponent incorporates the irrep degree factors in inner_prod.
   // Store B^T row-wise. The rows of V^H in its thin SVD are then the
   // transposed left singular vectors of B, ready to unpack without conjugation.
   PackStateComponent Pack(C);
   int const d = Pack.size();
   if (d == 0)
      throw std::runtime_error("Empty local Hilbert space in projected Lanczos");
   LinearAlgebra::Matrix<std::complex<double>> B(Constraints.size(), d), Vh;
   for (unsigned i = 0; i < Constraints.size(); ++i)
      Pack.pack(Constraints[i], B.data() + i*d);
   LinearAlgebra::Vector<double> Sigma;
   SingularValueDecompositionRight(B, Sigma, Vh);

   // Absolute threshold in units of a normalized global reference. A local
   // vector may vanish at the boundary, so never scale columns individually.
   constexpr double RankTolerance = 1e-12;
   int Rank = 0;
   while (Rank < int(Sigma.size()) && Sigma[Rank] > RankTolerance)
      ++Rank;
   int const Allowed = d - Rank;
   if (Verbose > 1)
      std::cerr << "Orthogonality: dimension=" << d << " rank=" << Rank
                << " allowed=" << Allowed << '\n';
   if (Allowed == 0)
   {
      // No exact solution in this block. Minimize the norm of the global
      // overlap vector and let the next site try to restore feasibility.
      std::cerr << "No orthogonal local direction, minimum overlap=" << Sigma[d-1] << '\n';
      C = Pack.unpack(Vh.data() + (d-1)*d);
   }
   else
   {
      std::vector<StateComponent> Q;
      for (int i = 0; i < Rank; ++i)
      {
         Q.push_back(Pack.unpack(Vh.data() + i*d));
         DEBUG_CHECK(std::abs(norm_frob(Q.back()) - 1.0) < 1e-10);
         for (int j = 0; j < i; ++j)
            DEBUG_CHECK(std::abs(inner_prod(Q[j], Q.back())) < 1e-10);
      }
      auto Project = [&Q](StateComponent& X)
      {
         for (auto const& q : Q)
            X -= inner_prod(q, X) * q;
      };
      Project(C);
      if (norm_frob(C) < RankTolerance)
      {
         C = MakeRandomStateComponent(C.LocalBasis(), C.Basis1(), C.Basis2());
         Project(C);
      }
      Project(C);
      double Norm = norm_frob(C);
      if (!(Norm > 0))
         throw std::runtime_error("Unable to initialize projected Lanczos");
      C *= 1.0 / Norm;
      if (Allowed > 1)
      {
         auto Apply = [&](StateComponent const& X)
         {
            StateComponent Y = Multiply(X);
            Project(Y);
            return Y;
         };
         Iterations = std::min(Iterations, Allowed);
         double Energy = Lanczos(C, Apply, Iterations, Tol, MinIter, Verbose-1, Project);
         Project(C);
         C *= 1.0 / norm_frob(C);
         return Energy;
      }
   }
   // A single feasible ray (or a minimum-overlap fallback) fixes C.
   Iterations = 1;
   Tol = 0;
   return real(inner_prod(C, Multiply(C)));
}
}

struct MPSMultiplyShift
{
   MPSMultiplyShift(StateComponent const& E_, OperatorComponent const& H_, StateComponent const& F_, std::complex<double> Energy_)
      : E(E_), H(H_), F(F_), Energy(Energy_)
   {
   }

   StateComponent operator()(StateComponent const& Psi) const
   {
      StateComponent R = operator_prod_inner(H, E, Psi, herm(F)) - Energy*Psi;
      return R;
   }

   StateComponent const& E;
   OperatorComponent const& H;
   StateComponent const& F;
   std::complex<double> Energy;
};

LocalEigensolver::Solver
LocalEigensolver::SolverFromStr(std::string Str)
{
   return Solver(Str);
}

std::string
LocalEigensolver::SolverStr(LocalEigensolver::Solver s)
{
   return s.Name();
}

std::vector<std::string>
LocalEigensolver::EnumerateSolvers()
{
   return Solver::EnumerateAll();
}

LocalEigensolver::LocalEigensolver(Solver s)
   : FidelityScale(0.1), MaxTol(1e-4), MinTol(1-10), EvolveDelta(0.0), MinIter(2), MaxIter(20), Verbose(0),
     Solver_(s), ShiftInvertEnergy(0), SubspaceSize(30), UsePreconditioning(false)
{
}

LocalEigensolver::LocalEigensolver()
   : LocalEigensolver(Solver::Lanczos)
{
}

void
LocalEigensolver::SetSolver(Solver s)
{
   Solver_ = s;
}

void
LocalEigensolver::SetShiftInvertEnergy(std::complex<double> E)
{
   ShiftInvertEnergy = E;
}

void
LocalEigensolver::SetSubspaceSize(int k)
{
   SubspaceSize = k;
}

void
LocalEigensolver::SetPreconditioning(bool p)
{
   UsePreconditioning = p;
}

void
LocalEigensolver::SetInitialFidelity(int UnitCellSize, double f)
{
   FidelityAv_ = statistics::moving_exponential<double>(exp(log(0.25)/UnitCellSize));
   FidelityAv_.push(f);
}

template <typename Func>
void
LinearSolveDirect(StateComponent& x, Func F, StateComponent const& Rhs, int Verbose = 0)
{
   LinearAlgebra::Matrix<double> HMat = real(ConstructSuperOperator(F, x));

   PackStateComponent Pack(x);
   if (Verbose > 0)
   {
      std::cerr << "Linear solver dimension " << Pack.size() << '\n';
   }

   LinearAlgebra::Vector<std::complex<double>> v(Pack.size());
   Pack.pack(Rhs, v.data());

   LinearAlgebra::Matrix<double> vv(LinearAlgebra::size(v),1);
   vv(LinearAlgebra::all,0) = real(v);
   LinearAlgebra::Vector<std::complex<double>> xx = LinearAlgebra::LinearSolve(HMat, vv)(LinearAlgebra::all, 0);

   x = Pack.unpack(xx.data());
}

template <typename Func, typename Prec>
void
LinearSolve(StateComponent& x, Func F, Prec P, StateComponent const& Rhs, int k, int& MaxIter, double& Tol, int Verbose = 0)
{
   int Ret = GmResRefine(x, F, Rhs, k, MaxIter, Tol, P, Verbose);
   if (Ret != 0)
   {
      Tol = -Tol;
   }
}

struct InverseDiagonalPrecondition
{
   InverseDiagonalPrecondition(StateComponent const& Diag_, std::complex<double> Energy_)
      : Diag(Diag_), Energy(Energy_)
   {
      //      TRACE(Diag);
      for (unsigned i = 0; i < Diag.size(); ++i)
      {
	 for (StateComponent::operator_type::iterator I = iterate(Diag[i]); I;  ++I)
	 {
	    for (StateComponent::operator_type::inner_iterator J = iterate(I); J; ++J)
	    {
	       for (auto II = iterate(*J); II; ++II)
	       {
		  for (auto JJ = iterate(II); JJ; ++JJ)
		  {
		     *JJ = (1.0 / (*JJ - Energy));
		  }
	       }
	    }
	 }
      }
      //TRACE(Diag)(Energy);
   }

   StateComponent operator()(StateComponent const& x) const
   {
      StateComponent Result(x);
      for (unsigned i = 0; i < x.size(); ++i)
      {
	 for (StateComponent::operator_type::iterator I = iterate(Result[i]); I;  ++I)
	 {
	    for (StateComponent::operator_type::inner_iterator J = iterate(I); J; ++J)
	    {
	       StateComponent::operator_type::const_inner_iterator d = iterate_at(Diag[i].data(), J.index1(), J.index2());
	       if (d)
	       {
		  *J = transform(*J, *d, LinearAlgebra::Multiplication<std::complex<double>, std::complex<double>>());
	       }
	    }
	 }
      }
      return Result;
   }

   StateComponent Diag;
   std::complex<double> Energy;

};

std::complex<double>
LocalEigensolver::Solve(StateComponent& C,
                        StateComponent const& LeftBlockHam,
                        OperatorComponent const& H,
                        StateComponent const& RightBlockHam,
                        LocalDMRGConstraints const& Constraints)
{
   DEBUG_CHECK_EQUAL(C.Basis1(), LeftBlockHam.Basis2());
   DEBUG_CHECK_EQUAL(C.Basis2(), RightBlockHam.Basis1());
   DEBUG_CHECK_EQUAL(LeftBlockHam.LocalBasis(), H.Basis1());
   DEBUG_CHECK_EQUAL(RightBlockHam.LocalBasis(), H.Basis2());
   DEBUG_CHECK_EQUAL(C.LocalBasis(), H.LocalBasis2());

   DoLogThisTime = true;

   LastPenalty_ = 0;
   if ((!Constraints.Orthogonal.empty() || !Constraints.Penalty.empty())
       && (Solver_ != Solver::Lanczos || EvolveDelta != 0))
      throw std::runtime_error("DMRG references require Lanczos without imaginary time evolution");

   StateComponent ROld = C;
   double const OldNorm = norm_frob(ROld);
   if (OldNorm == 0.0)
   {
      if (Verbose > 0)
      {
         std::cerr << "eigensolver: initial guess vector is zero, making a new random initial state.\n";
      }
      C = MakeRandomStateComponent(C.LocalBasis(), C.Basis1(), C.Basis2());
   }

   if (EvolveDelta != 0.0)
   {
      C = operator_prod_inner(H, LeftBlockHam, ROld, herm(RightBlockHam));
      LastEnergy_ = inner_prod(ROld, C);

      // We have no way of knowing a priori whether to expect the energy to be real or complex
      if (std::abs(LastEnergy_.imag()) < 1e-14*std::abs(LastEnergy_.real()))
         LastEnergy_ = LastEnergy_.real();

      C = ROld - EvolveDelta * C; // imaginary time evolution step
      C *= 1.0 / norm_frob(C);    // normalize
      LastIter_ = 1;
      LastTol_ = 0.0;
   }
   else
   {
      LastTol_ = std::min(std::sqrt(this->AverageFidelity()) * FidelityScale, MaxTol);
      LastTol_ = std::max(LastTol_, MinTol);
      //LastTol_ = std::min(this->AverageFidelity() * FidelityScale, MaxTol);
      LastIter_ = MaxIter;
      if (Verbose > 2)
      {
         std::cerr << "Starting eigensolver.  Initial guess vector has dimensions "
                   << C.Basis1().total_dimension() << " x " << C.LocalBasis().size()
                   << " x " << C.Basis2().total_dimension() << ", requested Tol=" << LastTol_ << '\n';
      }
      if (Solver_ == Solver::Lanczos)
      {
         MPSMultiply Multiply(LeftBlockHam, H, RightBlockHam);
         auto Apply = [&](StateComponent const& X)
         {
            StateComponent Y = Multiply(X);
            // V^dagger P V is a sum of outer products. Normalizing these
            // local vectors would change the penalty as the basis moves.
            for (auto const& F : Constraints.Penalty)
               Y += (Constraints.PenaltyWeight * inner_prod(F, X)) * F;
            return Y;
         };
         auto Minimize = [&](StateComponent& X, int& Iter, double& Tol)
         {
            if (Constraints.Orthogonal.empty())
            {
               Iter = LanczosLimit(X.Basis1(), X.Basis2(), X.LocalBasis(), Iter);
               return Lanczos(X, Apply, Iter, Tol, MinIter, Verbose-1);
            }
            return ProjectedLanczos(X, Apply, Constraints.Orthogonal, Iter, Tol, MinIter, Verbose);
         };
         double const RequestedTol = LastTol_;
         LastEnergy_ = Minimize(C, LastIter_, LastTol_);
         if (!Constraints.Penalty.empty())
         {
            auto PenaltyCost = [&](StateComponent const& X)
            {
               double Weight = 0;
               for (auto const& F : Constraints.Penalty)
                  Weight += std::norm(inner_prod(F, X));
               return Constraints.PenaltyWeight * (Weight / norm_frob_sq(X));
            };
            LastPenalty_ = PenaltyCost(C);
            // A copied reference can still be an exact eigenvector after
            // shifting it. On first-sweep breakdown inside the penalty span,
            // try a second Krylov space and keep the lower objective.
            if (Constraints.CheckPenaltyGuess && LastIter_ == 1
                && LastPenalty_ >= (1 - 1e-12) * Constraints.PenaltyWeight)
            {
               StateComponent Trial = MakeRandomStateComponent(C.LocalBasis(), C.Basis1(), C.Basis2());
               int Iter = MaxIter;
               double Tol = RequestedTol;
               double Objective = Minimize(Trial, Iter, Tol);
               if (Objective < LastEnergy_.real())
               {
                  C = std::move(Trial);
                  LastEnergy_ = Objective;
                  LastPenalty_ = PenaltyCost(C);
                  LastTol_ = Tol;
               }
               LastIter_ += Iter;
            }
            // Report the physical energy before truncation.
            LastEnergy_ -= LastPenalty_;
         }
      }
      else if (Solver_ == Solver::Arnoldi || Solver_ == Solver::ArnoldiSmallest)
      {
         LastEnergy_ = LinearSolvers::Arnoldi(C, MPSMultiply(LeftBlockHam, H, RightBlockHam),
         			      LastIter_, LastTol_,
         			      LinearSolvers::SmallestMagnitude,
         			      true, Verbose-1);
      }
      else if (Solver_ == Solver::ArnoldiLowest)
      {
         LastEnergy_ = LinearSolvers::Arnoldi(C, MPSMultiply(LeftBlockHam, H, RightBlockHam),
         		      LastIter_, LastTol_,
         		      LinearSolvers::SmallestAlgebraicReal,
         		      true, Verbose-1);
      }
      else if (Solver_ == Solver::ShiftInvert)
      {
         StateComponent RHS = C;
         if (UsePreconditioning)
         {
            if (Verbose > 2)
            {
               std::cerr << "Using diagonal preconditioning\n";
            }
            StateComponent D = operator_prod_inner_diagonal(H, LeftBlockHam, herm(RightBlockHam));

            #if !defined(NDEBUG)
            // debug check the diagonal
            LinearAlgebra::Matrix<std::complex<double>> HMat = ConstructSuperOperator(MPSMultiplyShift(LeftBlockHam, H, RightBlockHam, ShiftInvertEnergy), D);
            PackStateComponent Pack(D);
             LinearAlgebra::Vector<std::complex<double>> v(Pack.size());
            Pack.pack(D, v.data());
            LinearAlgebra::Vector<double> Diag = real(v);
            for (int i = 0; i < LinearAlgebra::size(Diag); ++i)
            {
               if (norm_frob(Diag[i] - HMat(i,i)) > 1E-10)
               {
                  PANIC(i)(Diag[i])(HMat(i,i));
               }
            }
            #endif

            //	    TRACE(D);
            LinearSolve(C, MPSMultiplyShift(LeftBlockHam, H, RightBlockHam, ShiftInvertEnergy),
            InverseDiagonalPrecondition(D, ShiftInvertEnergy),
            RHS, SubspaceSize, LastIter_, LastTol_, Verbose-1);
            //TRACE(C);
         }
         else
         {
          LinearSolve(C, MPSMultiplyShift(LeftBlockHam, H, RightBlockHam, ShiftInvertEnergy),
         	LinearAlgebra::Identity<StateComponent>(),
         	RHS, SubspaceSize, LastIter_, LastTol_, Verbose-1);
         }

         // GMRES can stagnate at its zero starting vector, for example
         // when the first Krylov direction is perpendicular to the RHS.
         double CNorm = norm_frob(C);
         if (CNorm == 0)
         {
            std::cerr << "Warning: shift-invert GMRES returned a zero vector, keeping the input state.\n";
            C = RHS;
            CNorm = norm_frob(C);
         }
         if (!(CNorm > 0 && std::isfinite(CNorm)))
            throw std::runtime_error("Invalid shift-invert GMRES state norm.");
         C *= 1.0 / CNorm;
         LastEnergy_ = inner_prod(C, MPSMultiply(LeftBlockHam, H, RightBlockHam)(C));
      }
      else if (Solver_ == Solver::ShiftInvertDirect)
      {
         StateComponent RHS = C;
         //TRACE(ShiftInvertEnergy);
         LinearSolveDirect(C, MPSMultiplyShift(LeftBlockHam, H, RightBlockHam, ShiftInvertEnergy), RHS, Verbose-1);
         LastTol_ = norm_frob(MPSMultiplyShift(LeftBlockHam, H, RightBlockHam, ShiftInvertEnergy)(C) - RHS);
         // normalization
         double CNorm = norm_frob(C);
         //TRACE(CNorm);
         // Adjust tol by CNorm to give a more realistic estimate
         //LastTol_ /= CNorm;
         C *= 1.0 / CNorm;
         LastEnergy_ = inner_prod(C, MPSMultiply(LeftBlockHam, H, RightBlockHam)(C));
      }
      else if (Solver_ == Solver::DavidsonTarget)
      {
         CHECK(ShiftInvertEnergy.imag() == 0)("Davidson solver requires real energy");
         StateComponent Diagonal = operator_prod_inner_diagonal(H, LeftBlockHam, herm(RightBlockHam));
         LastEnergy_ = LinearSolvers::Davidson(C, Diagonal, MPSMultiply(LeftBlockHam, H, RightBlockHam),
                                               LinearSolvers::DavidsonMode::Target, LastIter_,
                                               Verbose-1, ShiftInvertEnergy.real());
      }
      else if (Solver_ == Solver::DavidsonMaxOverlap)
      {
         StateComponent Diagonal = operator_prod_inner_diagonal(H, LeftBlockHam, herm(RightBlockHam));
         LastEnergy_ = LinearSolvers::Davidson(C, Diagonal, MPSMultiply(LeftBlockHam, H, RightBlockHam),
                                               LinearSolvers::DavidsonMode::MaxOverlap, LastIter_,
                                               Verbose-1, ShiftInvertEnergy.real());
      }
      else
      {
         PANIC("Unsupported solver")(Solver_.Name());
      }
   }

   // For unit vectors, 1 - |<old,new>| is half the squared distance after
   // aligning phases. Subtraction from one loses the small updates that
   // determine the next solver tolerance. Reuse ROld to leave C unchanged.
   double const NewNorm = norm_frob(C);
   auto const Overlap = inner_prod(ROld, C);
   double const AbsOverlap = std::abs(Overlap);
   if (OldNorm == 0.0 || NewNorm == 0.0 || AbsOverlap == 0.0)
      LastFidelityLoss_ = 1.0;
   else
   {
      ROld *= (Overlap / AbsOverlap) / OldNorm;
      ROld -= (1.0 / NewNorm) * C;
      LastFidelityLoss_ = std::min(0.5 * norm_frob_sq(ROld), 1.0);
   }
   FidelityAv_.push(LastFidelityLoss_);
   return LastEnergy_;
}
