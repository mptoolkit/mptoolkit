// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "mp-algorithms/triangular_mpo_residual.h"

namespace
{
using WideBlock = LinearAlgebra::Matrix<std::complex<long double>>;
using WideOperator = Tensor::IrredTensor<WideBlock, VectorBasis, VectorBasis>;

WideOperator
Promote(MatrixOperator const& X)
{
   WideOperator Result(X.Basis1(), X.Basis2(), X.TransformsAs());
   for (auto I = iterate(X); I; ++I)
      for (auto J = iterate(I); J; ++J)
         Result(J.index1(), J.index2()) = WideBlock(*J);
   return Result;
}

MatrixOperator
Narrow(WideOperator const& X)
{
   MatrixOperator Result(X.Basis1(), X.Basis2(), X.TransformsAs());
   for (auto I = iterate(X); I; ++I)
      for (auto J = iterate(I); J; ++J)
      {
         auto const& B = *J;
         LinearAlgebra::Matrix<std::complex<double>> Block(B.size1(), B.size2());
         for (std::size_t i = 0; i < B.size1(); ++i)
            for (std::size_t j = 0; j < B.size2(); ++j)
               Block(i,j) = std::complex<double>(B(i,j));
         Result(J.index1(), J.index2()) = std::move(Block);
      }
   return Result;
}

// Match inject_left/right, including non-Abelian recoupling factors. Only
// one physical component needs to be widened at a time.
WideOperator
Transfer(StateComponent const& A, WideOperator const& X, bool Rightward)
{
   auto const& Basis = Rightward ? A.Basis2() : A.Basis1();
   WideOperator Result(Basis, Basis, X.TransformsAs());
   for (std::size_t s = 0; s < A.size(); ++s)
   {
      auto M = Promote(A[s]);
      Result += Rightward ? triple_prod(herm(M), X, M) : triple_prod(M, X, herm(M));
   }
   return Result;
}
} // namespace

std::optional<TriangularSolve::WideScalar>
TriangularSolve::IdentityFactor(BasicFiniteMPO const& Op)
{
   // Classification rounds factors near one. Here even the difference
   // between I and (1+epsilon) I can change the requested residual.
   if (Op.empty())
      return std::nullopt;
   WideScalar Factor(1);
   for (auto const& Site : Op)
   {
      if (Site.size1() != 1 || Site.size2() != 1 ||
          !is_scalar(Site.Basis1()[0]) || !is_scalar(Site.Basis2()[0]))
         return std::nullopt;
      auto const X = Site(0,0);
      if (X.Basis1() != X.Basis2() || !is_pure_scalar(X))
         return std::nullopt;
      auto const& M = X.scalar();
      if (M.Basis1().size() == 0)
         return std::nullopt;
      std::complex<double> const Coefficient = M(0,0);
      Factor *= WideScalar(Coefficient);
      for (int i = 0; i < M.Basis1().size(); ++i)
         if (M(i,i) != Coefficient)
            return std::nullopt;
      // Only stored off-diagonal entries can be nonzero. Accessing
      // forbidden pairs of charges through operator() is invalid.
      for (auto I = iterate(M); I; ++I)
         for (auto J = iterate(I); J; ++J)
            if (J.index1() != J.index2() && *J != 0.0)
               return std::nullopt;
   }
   return Factor;
}

MatrixOperator
TriangularSolve::ExtendedResidual(LinearWavefunction const& Cell, QuantumNumber const& QShift,
                                  bool Left, MatrixOperator const& Weight, MatrixOperator const& Unit,
                                  MatrixOperator const& b, MatrixOperator const& X, WideScalar Factor)
{
   auto D = Promote(X);
   if (Left)
   {
      for (auto const& A : Cell)
         D = Transfer(A, D, true);
   }
   else
   {
      auto A = Cell.end();
      while (A != Cell.begin())
         D = Transfer(*--A, D, false);
   }
   D = delta_shift(D, Left ? QShift : adjoint(QShift));
   // The right contraction conjugates the physical MPO coefficient.
   D *= Left ? Factor : std::conj(Factor);
   D -= Promote(X);
   D -= inner_prod(Promote(Weight), D) * Promote(Unit);
   D += Promote(b);
   return Narrow(D);
}
