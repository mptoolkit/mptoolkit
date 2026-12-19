// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/gmres.h
//
// Copyright (C) 2004-2021 Ian McCulloch <ian@qusim.net>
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

// GMRES solver, with iterative refinement
// Adapted from the Templates book

#if !defined(MPTOOLKIT_MP_ALGORITHMS_GMRES_H)
#define MPTOOLKIT_MP_ALGORITHMS_GMRES_H

#include "linearalgebra/eigen.h"
#include "common/proccontrol.h"
#include "common/numerics.h"
#include <algorithm>
#include <limits>
#include <iostream>
#include <cmath>
#include <stdexcept>
#include <utility>

using LinearAlgebra::range;
using LinearAlgebra::norm_2_sq;
using LinearAlgebra::norm_2;

double const DGKS_Threshold = 1.0 / std::sqrt(2.0); // 1.0; // between 0 and 1.

template <typename Matrix, typename Vector1, typename Vector2, typename Vector3>
void
Update(Vector1& x, int k, Matrix const& h, Vector2 const& s, Vector3 const& v)
{
   Vector2 y(s);

   // Backsolve:
   for (int i = k; i >= 0; i--)
   {
      y[i] /= h(i,i);
      for (int j = i - 1; j >= 0; j--)
         y[j] -= h(j,i) * y[i];
   }

   for (int j = 0; j <= k; j++)
      x += v[j] * y[j];
}

// Generate a plane rotation of a vector (dx, dy) that rotates it into (r, 0)
// Returns {cs, sn}, where the rotation matrix is
// R = ( cs         sn )
//     ( -conj(sn)  cs )
// following the scheme of arxiv:2211.04010
// This results in cs being real, so we can return a tuple of <real, complex>
template <typename Scalar>
auto GeneratePlaneRotation(Scalar dx, Scalar dy) {
   using RealType = decltype(std::real(dx));
   using std::conj;
   using std::sqrt;

   if (dy == Scalar{})
      return std::make_tuple(RealType(1), conj(dy));
   if (dx == Scalar{})
      return std::make_tuple(RealType(0), conj(dy) / std::abs(dy));

   RealType const safmin = numerics::safmin<RealType>();

   RealType x2 = norm_2_sq(dx);
   RealType y2 = norm_2_sq(dy);
   RealType m2 = x2 + y2;

   // Check if m2/x2 could overflow
   if (m2*safmin <= x2)
   {
      RealType c = std::sqrt(x2/m2);
      auto r = dx / c;
      double const rtmin = sqrt(safmin);
      double const rtmax = 1.0 / rtmin;
      if (x2 > rtmin && m2 < rtmax)
      {
         auto s = conj(dy) * (dx / sqrt(x2 * m2));
         return std::make_tuple(c,s);
      }
      // else
      auto s = conj(dy) * (r / m2);
      return std::make_tuple(c,s);
   }
   // else m2/x2 might overflow
   RealType d = sqrt(x2*m2);
   RealType c = x2 / d;
   auto s = conj(dy) * (dx/d);
   return std::make_tuple(c,s);
}

// Apply the plane rotation to a vector (dx,dy)
// The rotation R is a tuple {cs, sn}, where the matrix is
// R = ( cs  sn          )
//     ( -conj(sn)   cs  )
template<typename Real, typename Scalar>
void ApplyPlaneRotation(std::tuple<Real, Scalar> const& R, Scalar &dx, Scalar &dy)
{
   using std::conj;
   Scalar temp = std::get<0>(R)*dx + std::get<1>(R)*dy;
   dy = -conj(std::get<1>(R))*dx + std::get<0>(R)*dy;
   dx = temp;
}

// Singular values of the preconditioned operator restricted to the
// Arnoldi spaces visited so far. Their ratio is a lower bound on the
// full condition number in exact arithmetic. Unvisited modes can be
// much worse. Never use this diagnostic to relax the residual target.
struct GmResDiagnostics
{
   bool Stagnated = false;
   double Smallest = std::numeric_limits<double>::infinity();
   double Largest = 0;

   void Observe(LinearAlgebra::Matrix<std::complex<double>> const& H, int k)
   {
      // The Givens rotations preserve singular values. Copy the entire
      // rectangular map, including the last Arnoldi component.
      LinearAlgebra::Vector<double> d;
      LinearAlgebra::SingularValues(H(range(0,k+1), range(0,k)), d);
      Largest = std::max(Largest, d[0]);
      Smallest = std::min(Smallest, d[k-1]);
   }

   double SampledCondition() const
   {
      return Smallest == 0 ? std::numeric_limits<double>::infinity() : Largest / Smallest;
   }
};

namespace GmResDetail
{
// Solve A x = b with left preconditioning. Form a separate correction
// at each restart so that the sum over the Krylov basis is accumulated
// before adding it to x. The Arnoldi estimate only ends the current cycle.
// Convergence is decided on the projected, stored iterate.
template <typename Vector, typename MultiplyFunc, typename Preconditioner, typename Projection>
int
Solve(Vector& x, MultiplyFunc MatVecMultiply, double normb, Vector const& b,
      int m, int& iter, int max_iter, double& tol, Preconditioner Precondition,
      int Verbose, Projection Project, GmResDiagnostics* Info = nullptr)
{
   typedef std::complex<double> value_type;
   using real_type = value_type::value_type;
   typedef LinearAlgebra::Vector<value_type> VecType;
   if (normb == 0)
      normb = 1;
   if (!(normb > 0 && std::isfinite(normb) && tol >= 0 && std::isfinite(tol)))
      throw std::invalid_argument("GMRES requires a finite residual scale and nonnegative finite tolerance.");
   if (Info)
      *Info = {};
   double const Target = tol;
   Vector r = Precondition(b - MatVecMultiply(x));
   double beta = norm_frob(r);
   tol = beta / normb;
   if (tol <= Target)
      return 0;
   if (!std::isfinite(tol) || iter >= max_iter || m <= 0)
      return 1;

   VecType s(m+1);
   std::vector<std::tuple<real_type, value_type>> R; // the array of plane rotations
   LinearAlgebra::Matrix<value_type> H(m+1, m+1, 0.0);

   while (iter < max_iter)
   {
      double resid = tol;
      R.clear();
      std::vector<Vector> v;  // the krylov vectors
      v.reserve(m+1);
      v.emplace_back((1.0 / beta) * r);
      zero_all(s);
      s[0] = beta;

      int i = 0;
      bool Singular = false;
      while (i < m && iter < max_iter && resid > Target)
      {
         ++iter;
         if (Verbose > 2)
            std::cerr << "GMRES: iteration " << iter << std::endl;

         double NormFrobSqH = 0; // for DGKS correction

         Vector w = Precondition(MatVecMultiply(v[i]));
         for (int k = 0; k <= i; k++)
         {
            H(k, i) = inner_prod(v[k], w);
            w -= H(k, i) * v[k];
            NormFrobSqH += LinearAlgebra::norm_frob_sq(H(k,i));
         }

         // Apply DGKS correction, if necessary
         double NormFrobSqF = norm_frob_sq(w);
         if (NormFrobSqF < DGKS_Threshold * DGKS_Threshold * NormFrobSqH)
         {
            if (Verbose > 2)
               std::cerr << "GMRES: DGKS correction\n";
           //DEBUG_TRACE("DGKS correction in GMRES")(NormFrobSqF / (DGKS_Threshold * DGKS_Threshold * NormFrobSqH));
           for (int k = 0; k <= i; k++)
           {
              value_type z = inner_prod(v[k], w);
              H(k, i) += z;
              w -= z * v[k];
           }
         }

         // An invariant Krylov space can still give an exact solution.
         // Keep the column without trying to normalise a zero vector.
         double const Extension = norm_frob(w);
         if (!std::isfinite(Extension))
            return 1;
         H(i+1, i) = Extension;
         if (Extension > 0)
            v.emplace_back(w * (1.0 / Extension));

         for (int k = 0; k < i; k++)
           ApplyPlaneRotation(R[k], H(k,i), H(k+1,i));

         if (Extension == 0 && H(i,i) == value_type{})
         {
            // No pivot. Only the preceding columns admit a backsolve.
            Singular = true;
            break;
         }
         R.push_back(GeneratePlaneRotation(H(i,i), H(i+1,i)));
         ApplyPlaneRotation(R[i], H(i,i), H(i+1,i));
         ApplyPlaneRotation(R[i], s[i], s[i+1]);

         resid = norm_2(s[i+1]) / normb;

         if (Verbose > 2)
           std::cerr << "GMRES: resid=" << resid << '\n';

         ++i;
         if (Extension == 0)
            break;
      }
      if (Info && Verbose > 1)
         Info->Observe(H, i + int(Singular));
      if (i == 0)
         return 1;
      Vector Delta = x;
      Delta *= 0.0;
      Update(Delta, i-1, H, s, v);
      Vector Candidate = x + Delta;
      Project(Candidate);

      // Reuse the true residual for the next cycle. On stagnation keep
      // the last improving iterate, including when projection made a
      // formally converged correction worse.
      Vector Next = Precondition(b - MatVecMultiply(Candidate));
      beta = norm_frob(Next);
      double const Achieved = beta / normb;
      if (!(Achieved < tol))
      {
         if (Info && std::isfinite(Achieved) && !Singular)
            Info->Stagnated = true;
         return 1;
      }
      x = std::move(Candidate);
      r = std::move(Next);
      tol = Achieved;
      if (tol <= Target)
      {
         if (Verbose > 0)
           std::cerr << "GMRES: finished, iter=" << iter << ", approx resid=" << resid
                     << ", actual resid=" << tol << std::endl;
         return 0;
      }
      if (Singular)
         return 1;
      if (Verbose > 1 && iter < max_iter)
         std::cerr << "GMRES: restarting, iter=" << iter << ", resid=" << tol << '\n';
   }
   return 1;
}

} // namespace GmResDetail

// m is the restart length. iter counts Arnoldi steps cumulatively up to
// max_iter. On return tol is ||P(b-Ax)|| / normb (absolute if normb=0).
// Return zero only if the recomputed residual meets the input tolerance.
template <typename Vector, typename MultiplyFunc, typename Preconditioner>
int
GmRes(Vector& x, MultiplyFunc MatVecMultiply, double normb, Vector const& b,
      int m, int& iter, int max_iter, double& tol, Preconditioner P, int Verbose = 0)
{
   return GmResDetail::Solve(x, MatVecMultiply, normb, b, m, iter, max_iter, tol, P,
                             Verbose, [](Vector&) {});
}

// The remaining interfaces take max_iter as the budget on input and
// return the number of steps used. Scale both norms by the preconditioner.
template <typename Vector, typename MultiplyFunc, typename Preconditioner>
int
GmRes(Vector& x, MultiplyFunc MatVecMultiply, Vector const& b,
      int m, int& max_iter, double& tol, Preconditioner P, int Verbose = 0)
{
   int Iter = 0;
   int Ret = GmRes(x, MatVecMultiply, norm_frob(P(b)), b, m, Iter, max_iter, tol, P, Verbose);
   max_iter = Iter;
   return Ret;
}

template <typename Vector, typename MultiplyFunc, typename Preconditioner>
int
GmResRefineInitial(Vector& x, MultiplyFunc MatVecMultiply, Vector const& b,
                   int m, int& max_iter, double& tol, Preconditioner P, int Verbose = 0)
{
   return GmRes(x, MatVecMultiply, b, m, max_iter, tol, P, Verbose);
}

template <typename Vector, typename MultiplyFunc, typename Preconditioner>
int
GmResRefine(Vector& x, MultiplyFunc MatVecMultiply, Vector const& b,
            int m, int& max_iter, double& tol, Preconditioner P, int Verbose = 0)
{
   x *= 0.0;
   return GmResRefineInitial(x, MatVecMultiply, b, m, max_iter, tol, P, Verbose);
}

// The explicit condition factor scales the denominator of the relative
// residual. Use 1 for a tolerance relative to the preconditioned source.
template <typename Vector, typename MultiplyFunc, typename Preconditioner>
int
GmResRefineOrtho(Vector& x, Vector const& OrthoLeft, Vector const& OrthoRight,
                 MultiplyFunc MatVecMultiply, double cond, Vector const& b, int m,
                 int& max_iter, double& tol, Preconditioner P, int Verbose = 0,
                 GmResDiagnostics* Info = nullptr)
{
   x *= 0.0;
   auto Project = [&](Vector& v) {
      // Reorthogonalize before evaluating the residual. Projecting
      // again after convergence would change the verified solution.
      v -= std::conj(inner_prod(v, OrthoLeft)) * OrthoRight;
      v -= std::conj(inner_prod(v, OrthoLeft)) * OrthoRight;
   };
   int Iter = 0;
   int Ret = GmResDetail::Solve(x, MatVecMultiply, norm_frob(P(b)) * cond, b, m,
                                Iter, max_iter, tol, P, Verbose, Project, Info);
   max_iter = Iter;
   return Ret;
}

#endif
