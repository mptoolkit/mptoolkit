// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// wavefunction/canonical_residuals.cpp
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

#include "canonical_residuals.h"
#include "infinitewavefunctionleft.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Residual = CanonicalResiduals::Residual;

Residual residual(MatrixOperator const& X, MatrixOperator const& Ref)
{
   double const RefNorm = norm_frob(Ref);
   double const Abs = norm_frob(X - Ref);
   if (!std::isfinite(RefNorm) || !std::isfinite(Abs))
      throw std::invalid_argument("non-finite orthogonality residual");
   double const Rel = RefNorm != 0.0 ? Abs / RefNorm
      : (Abs == 0.0 ? 0.0 : std::numeric_limits<double>::infinity());
   return {Abs, Rel};
}

void update_max(Residual& Max, Residual const& R)
{
   Max.Abs = std::max(Max.Abs, R.Abs);
   Max.Rel = std::max(Max.Rel, R.Rel);
}
}

CanonicalResiduals canonical_residuals(InfiniteWavefunctionLeft const& Psi)
{
   if (Psi.empty())
      throw std::invalid_argument("empty wavefunction");

   CanonicalResiduals Result;
   Result.LeftOrthogonality.resize(Psi.size());
   Result.StoredDensity.resize(Psi.size());
   MatrixOperator const Boundary = Psi.density_r();
   Result.BoundaryDensityNorm = norm_frob(Boundary);
   MatrixOperator Rho = Boundary;
   for (int i = Psi.size() - 1; i >= 0; --i)
   {
      auto const A = Psi[i];
      auto const Id = MatrixOperator::make_identity(A.Basis1());
      auto const Gram = operator_prod(herm(A), Id, A);
      Result.LeftOrthogonality[i] = residual(Gram, MatrixOperator::make_identity(A.Basis2()));
      update_max(Result.MaxLeftOrthogonality, Result.LeftOrthogonality[i]);

      // Propagate continuously from the right edge. Restarting with the
      // stored density at each bond would hide errors in the fixed point.
      Rho = operator_prod(A, Rho, herm(A));
      auto const C = Psi.lambda(i);
      Result.StoredDensity[i] = residual(Rho, C * C);
      update_max(Result.MaxStoredDensity, Result.StoredDensity[i]);
   }
   Result.RightDensityFixedPoint = residual(delta_shift(Rho, adjoint(Psi.qshift())), Boundary);
   return Result;
}
