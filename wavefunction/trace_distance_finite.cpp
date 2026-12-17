// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// wavefunction/trace_distance_finite.cpp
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

#include "trace_distance.h"
#include "finitewavefunctionleft.h"
#include "tensor/tensor_eigen.h"
#include <cmath>
#include <stdexcept>
#include <utility>

namespace
{
void check_finite_boundary(FiniteWavefunctionLeft const& Psi)
{
   if (Psi.empty() || Psi.Basis1().size() != 1 || Psi.Basis1().dim(0) != 1
       || !Psi.Basis2().is_vacuum())
      throw std::invalid_argument("Trace distance requires a nonempty finite MPS with irreducible boundaries");

   // The scalar boundary magnitude cancels in the normalised distance.
   // Check it directly, without squaring an unusually small or large scale.
   double scale = trace(Psi.lambda_r());
   if (scale == 0 || !std::isfinite(scale))
      throw std::invalid_argument("Trace distance requires nonzero finite MPS norms");
}
}

double trace_distance(FiniteWavefunctionLeft const& A, FiniteWavefunctionLeft const& B)
{
   check_finite_boundary(A);
   check_finite_boundary(B);
   if (A.size() != B.size())
      throw std::invalid_argument("Finite MPS lengths differ");
   if (A.GetSymmetryList() != B.GetSymmetryList())
      throw std::invalid_argument("Finite MPS symmetry lists differ");

   // Stream a thin QR of the two-column matrix [A B]. ReshapeBasis1
   // includes the irrep degree factors for non-Abelian symmetries.
   // QR_Factorize groups repeated charges in direct-sum order and
   // restores the original column basis, including both final vacua.
   bool const orthogonal = A.TransformsAs() != B.TransformsAs();
   MatrixOperator R;
   for (int i = 0; i < A.size(); ++i)
   {
      auto a = A[i];
      auto b = B[i];
      if (a.LocalBasis() != b.LocalBasis())
         throw std::invalid_argument("Finite MPS local bases differ");
      if (orthogonal)
         continue;

      SumBasis<VectorBasis> right(a.Basis2(), b.Basis2());
      auto site = i == 0
         ? tensor_row_sum(a, b, right)
         : prod(R, tensor_sum(a, b, SumBasis<VectorBasis>(a.Basis1(), b.Basis1()), right));
      R = QR_Factorize(ReshapeBasis1(site)).second;
   }
   if (orthogonal)
      return 1.0;

   // The second column of R holds the component parallel to A and
   // the norm (up to phase) of B's orthogonal residual. A one-row
   // factor leaves no direction for a residual.
   auto const& column = std::as_const(R)(0,1);
   double parallel = std::abs(column(0,0));
   double residual = column.size1() == 1 ? 0 : std::abs(column(1,0));
   return residual / std::hypot(parallel, residual);
}
