// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "mp-algorithms/gmres.h"
#include "mp-algorithms/triangular_mpo_solver.h"
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

void CheckNonnormalCondition()
{
   constexpr int K = 4, N = 1 << K;
   SymmetryList Sym("Null:Null");
   QuantumNumber Q(Sym);
   VectorBasis Bond(Sym);
   Bond.push_back(Q, N);
   BasisList Site(Sym);
   for (int i = 0; i < 8; ++i)
      Site.push_back(Q);

   // T(X) = I₂ ⊗ Tr_last(X)/2. Duplicate each Kraus matrix at
   // amplitude 1/2 to make the entries exactly representable.
   StateComponent A(Site, Bond, Bond);
   for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
      {
         LinearAlgebra::Matrix<std::complex<double>> Block(N, N, 0.0);
         for (int j = 0; j < N/2; ++j)
            Block(2*j+b, a*(N/2)+j) = 0.5;
         A[4*a+2*b](0,0) = Block;
         A[4*a+2*b+1](0,0) = Block;
      }
   LinearWavefunction Cell(Sym);
   Cell.push_back(A);

   // T fixes I and shifts a traceless Pauli Z until it falls off the
   // last bit. The eigenvalue gap is one on this invariant subspace.
   auto I = MatrixOperator::make_identity(Bond);
   MatrixOperator Rho = (1.0/N) * I;
   std::array<MatrixOperator, K+1> Z;
   for (int j = 0; j < K; ++j)
   {
      Z[j] = I;
      for (int i = 0; i < N; ++i)
         Z[j](0,0)(i,i) = i & (N >> (j+1)) ? -1 : 1;
   }
   Z[K] = MatrixOperator(Bond, Bond);
   if (norm_frob(inject_left(I, Cell) - I) != 0)
      throw std::runtime_error("Transfer lost its fixed point");
   for (int j = 0; j < K; ++j)
      if (norm_frob(inject_left(Z[j], Cell) - Z[j+1]) != 0)
         throw std::runtime_error("Incorrect nilpotent transfer chain");

   auto Apply = [&](MatrixOperator const& X) {
      MatrixOperator Y = X - inject_left(X, Cell);
      Y -= std::conj(inner_prod(Y, Rho)) * I;
      return Y;
   };
   MatrixOperator X(Bond, Bond);
   GmResDiagnostics Info;
   int Iter = K;
   double Tol = 1e-13;
   int Status = GmResRefineOrtho(X, Rho, I, Apply, 1.0, Z[0], K, Iter, Tol,
                                 LinearAlgebra::Identity<MatrixOperator>(), 2, &Info);
   if (Status != 0 || Iter != K || !(norm_frob(Apply(X) - Z[0]) < 1e-12))
      throw std::runtime_error("Failed to solve the non-normal transfer equation");

   // On the sampled chain I-T has diagonal 1 and subdiagonal -1.
   double const Angle = std::numbers::pi / (2*K+1);
   double const Condition = std::cos(Angle) / std::sin(Angle/2);
   if (!(std::abs(Info.SampledCondition() - Condition) < 1e-12))
      throw std::runtime_error("Incorrect sampled condition number for the non-normal transfer");
}
