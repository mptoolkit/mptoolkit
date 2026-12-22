// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/lanczos.h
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
//
// Simple Lanczos algorithm.
// No restarts, designed for applications where the number of iterations is small.
//
// Note on stopping criteria:
// Lanczos implementations are often fairly sloppy on how exactly to define the stopping criteria.
// The length of the residual vector is r = ||Ax - theta x}}
// This quantity is shift-invariant - ie, we can add a constant to A, and then theta
// will shift by the same constant, leaving r the same.
// However, using simply r < tol isn't a suitable criteria, because r isn't scale invariant.
// If we multiply A by some contant, then r also scales by the same constant.
//
// Often people use the criteria r/theta < tol
// which solves the scale-invariance problem but now the stopping criteria changes
// if a constant is added to the operator.  Bennani and Braconniery
// (Stopping criteria for eigensolvers, Maria Bennani and Thierry Braconniery,
// CERFACS Technical Report TR/PA/94/22) recommend using
// r/A_F < tol, where A_F is the Frobenius norm of A.
// On a shift by a constant k, the Frobenius norm changes by <~ sqrt(k), which only
// partially solves the problem.  Here we use the 'spectral diameter', being
// the difference between largest and smallest Ritz values (as approximating the
// true spectral diameter of the matrix).


#if !defined(LANCZOS_H_H2348975894UFP389P0)
#define LANCZOS_H_H2348975894UFP389P0

#include "linearalgebra/eigen.h"
#include "common/proccontrol.h"
#include <algorithm>
#include <iostream>
#include <cmath>
#include <fstream>
#include <limits>

double const LanczosBetaTol = 1E-14;

template <typename VectorType, typename MultiplyFunctor, typename Projector>
double Lanczos(VectorType& Guess, MultiplyFunctor MatVecMultiply, int& Iterations,
               double& Tol, int MinIter, int Verbose, Projector ProjectResidual)
{
   std::vector<VectorType>     v;          // the Krylov vectors
   std::vector<VectorType>     Hv;         // the Krylov vectors

   LinearAlgebra::Matrix<double> SubH(Iterations+1, Iterations+1, 0.0);

   VectorType w = Guess;

   double Beta = norm_frob(w);
   CHECK(Beta > 0.0);
   CHECK(!std::isnan(Beta));
   // double OrigBeta = Beta;      // original norm, not used
   w *= 1.0 / Beta;
   v.push_back(w);

   w = MatVecMultiply(v[0]);
   Hv.push_back(w);
   auto x = inner_prod(v[0], w);
   SubH(0,0) = real(x);
   w -= x * v[0];

   // iterative refinement; shouldn't be necessary but it certainly is, for MPS vectors
   x = inner_prod(v[0], w);
   SubH(0,0) += real(x);
   w -= x * v[0];


   // Near breakdown even small constraint violations get amplified by 1/Beta.
   ProjectResidual(w);
   Beta = norm_frob(w);
   // Allow a few rounding errors in subtracting the initial Rayleigh
   // quotient. A scalar operator can otherwise generate spurious directions.
   double const Alpha0 = SubH(0,0);
   double BetaThreshold = 4 * std::numeric_limits<double>::epsilon() * std::abs(Alpha0);
   if (Beta <= BetaThreshold)
   {
      if (Verbose > 0)
         std::cerr << "lanczos: immediate return, invariant subspace found, Beta="
                   << Beta << '\n';
      Guess = v[0];
      Iterations = 1;
      Tol = Beta;
      return SubH(0,0);
   }

   // A one-dimensional block already returned above.
   CHECK(Iterations > 1)("Number of iterations must be greater than one")(Iterations);

   for (int i = 1; i < Iterations; ++i)
   {
      SubH(i, i-1) = SubH(i-1, i) = Beta;
      w *= 1.0 / Beta;
      v.push_back(w);
      w = MatVecMultiply(v[i]);
      Hv.push_back(w);
      w -= Beta*v[i-1];
      w -= inner_prod(v[i-1], w) * v[i-1]; // iterative refinement
      x = inner_prod(v[i], w);
      SubH(i,i) = real(x);
      w -= x * v[i];
      x = inner_prod(v[i], w); // iterative refinement
      SubH(i,i) += real(x);
      w -= x * v[i];
      ProjectResidual(w);
      Beta = norm_frob(w);

      // Scale the relative cutoff by the recurrence for H - Alpha0 I.
      // Only previously accepted betas contribute to this scale.
      double const StepScale = std::max(std::abs(SubH(i,i) - Alpha0), SubH(i,i-1));
      BetaThreshold = std::max(BetaThreshold, LanczosBetaTol * StepScale);

      // Check a prospective new vector before normalizing and multiplying it.
      // If the recurrence has lost orthogonality, recover any independent
      // direction and discard the component inside the existing Krylov space.
      if (i+1 < Iterations && Beta > BetaThreshold &&
          std::abs(inner_prod(v[0], w)) > 1E-10 * Beta)
      {
         for (auto const& q : v)
            w -= inner_prod(q, w) * q;
         ProjectResidual(w);
         Beta = norm_frob(w);
      }
      bool const Invariant = Beta <= BetaThreshold;

      // solution of the tridiagonal subproblem
      LinearAlgebra::Matrix<double> M = SubH(LinearAlgebra::range(0,i+1),
                                             LinearAlgebra::range(0,i+1));
      if (std::isnan(M(0,0)))
      {
         std::ofstream Out("lanczos_debug.txt");
         Out << "NAN encountered in Lanczos\n"
             << "Beta=" << Beta << "\n\n"
             << "norm_frob(Guess)=" << norm_frob(Guess) << "\n\n"
             << "Guess=" << Guess << "\n\n"
             << "M=" << "\n\n"
             << "SubH=" << SubH << "\n\n";
         for (unsigned n = 0; n < v.size(); ++n)
         {
            Out << "V[" << n << "]=" << v[n] << "\n\n";
         }
      }

      LinearAlgebra::Vector<double> EValues = DiagonalizeHermitian(M);
      double Theta = EValues[0];    // smallest eigenvalue
      double SpectralDiameter = EValues[i] - EValues[0];  // largest - smallest
      VectorType y = M(0,0) * v[0];
      for (int j = 1; j <= i; ++j)
         y += M(0,j) * v[j];

      // residual = H*y - Theta*y
      VectorType r = (-Theta) * y;
      for (int j = 0; j <=i; ++j)
         r += M(0,j) * Hv[j];

      double ResidNorm = norm_frob(r);

      double const ScaledResidual = SpectralDiameter > 0 ? ResidNorm / SpectralDiameter : ResidNorm;
      if (Invariant || (ResidNorm < fabs(Tol * SpectralDiameter) && i+1 >= MinIter))
      {
         if (Invariant && Verbose > 0)
            std::cerr << "lanczos: invariant subspace after " << i+1 << " iterations, Beta=" << Beta << '\n';
         else if (Verbose > 0)
         {
            // Calculate the exact residual norm
            VectorType Hy = MatVecMultiply(y);
            VectorType Resid = Theta*y - Hy;
            std::cerr << "lanczos: early return, residual norm below threshold, ResidNorm="
                      << ResidNorm << ", Beta=" << Beta << ", SpectralDiameter=" << SpectralDiameter
                      << ", iterations=" << (i+1) << ", ExactResidual=" << norm_frob(Resid) << '\n';
         }
         Iterations = i+1;
         Tol = ScaledResidual;
         Guess = y;

         return Theta;
      }
      else if (Verbose > 2)
      {
         std::cerr << "lanczos: Eigen=" << Theta << ", ResidNorm="
                      << ResidNorm << ", SpectralDiameter=" << SpectralDiameter
                      << ", iterations=" << (i+1) << '\n';
      }

      if (i == Iterations-1) // finished?
      {
         if (Verbose > 1)
         {
            VectorType Hy = MatVecMultiply(y);
            VectorType Resid = Theta*y - Hy;
            std::cerr << "lanczos: normal return. ResidNorm="
                      << ResidNorm << ", Beta=" << Beta << ", SpectralDiameter=" << SpectralDiameter
                      << ", iterations=" << (i+1) << ", ExactResidual=" << norm_frob(Resid) << '\n';

         }
         Guess = y;
         Tol = -ScaledResidual;
         return Theta;
      }
   }

   PANIC("Should never get here");
   return -1.0;
}

template <typename VectorType, typename MultiplyFunctor>
double Lanczos(VectorType& Guess, MultiplyFunctor MatVecMultiply, int& Iterations,
               double& Tol, int MinIter = 2, int Verbose = 0)
{
   return Lanczos(Guess, MatVecMultiply, Iterations, Tol, MinIter, Verbose, [](VectorType&) {});
}

// backwards-compatible version
template <typename VectorType, typename MultiplyFunctor>
double Lanczos(VectorType& Guess, MultiplyFunctor MatVecMultiply, int Iterations)
{
   int Iter = Iterations;
   double Tol = 1E-10;
   return Lanczos(Guess, MatVecMultiply, Iter, Tol);
}

#endif
