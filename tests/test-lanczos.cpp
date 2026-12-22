// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "mp-algorithms/eigensolver.h"
#include "mp-algorithms/lanczos.h"
#include <cmath>
#include <complex>
#include <initializer_list>
#include <iostream>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Vector = LinearAlgebra::Vector<Complex>;

// With support on every eigenvalue the Krylov dimension is the number of
// distinct diagonal entries. Check the actual applications, not just Iter.
void CheckDiagonal(std::initializer_list<double> Spectrum, int Dimension,
                   double Scale, double Shift = 0.)
{
   Vector x(Spectrum.size()), diagonal(Spectrum.size());
   int j = 0;
   for (double e : Spectrum)
   {
      x[j] = Complex(1+j, 0.5-0.7*j);
      diagonal[j] = Shift + Scale*e;
      ++j;
   }
   int Count = 0;
   auto Apply = [&](Vector const& v)
   {
      ++Count;
      Vector w(v.size());
      for (unsigned i = 0; i < v.size(); ++i)
         w[i] = diagonal[i]*v[i];
      return w;
   };
   int Iter = 4;
   double Tol = 4e-4;
   double Energy = Lanczos(x, Apply, Iter, Tol, 4);
   if (Count != Dimension || Iter != Count)
      throw std::runtime_error("Wrong number of Lanczos applications");
   double const Error = 1e-12*Scale + 1e-14*std::abs(Shift);
   if (!(std::isfinite(Tol) && std::abs(norm_frob(x)-1) < 1e-12 &&
         std::abs(Energy-diagonal[0]) < Error && norm_frob(Apply(x)-Energy*x) < Error))
      throw std::runtime_error("Incorrect eigenpair after Lanczos breakdown");
}

void CheckReducedSite()
{
   SymmetryList Sym("N:U(1)");
   QuantumNumber Q(Sym), One(Sym,"1");
   VectorBasis Right(Sym);
   Right.push_back(Q, 1);
   auto const I = MatrixOperator::make_identity(Right);
   BasisList Aux(Q);
   StateComponent Env(Aux, Right, Right);
   Env[0] = I;
   LocalEigensolver Solver;
   Solver.MinIter = Solver.MaxIter = 4;
   Solver.SetInitialFidelity(1, 1.);

   // Only the first two site states are allowed. The second is absent from
   // the input tensor but reachable by the Hamiltonian.
   BasisList Site(Q);
   Site.push_back(Q);
   Site.push_back(One);
   StateComponent C(Site, Right, Right);
   C[0] = I;
   SimpleOperator X(Site, Site);
   X(0,1) = 1.;
   X(1,0) = 1.;
   X(2,2) = 3.;
   OperatorComponent H(Site, Aux, Aux);
   H(0,0) = X;
   auto Energy = Solver.Solve(C, Env, H, Env);
   if (!(Solver.LastIter() == 2 && std::abs(Energy+1.) < 1e-12 &&
         norm_frob(C[0]+C[1]) < 1e-12))
      throw std::runtime_error("Incorrect two-dimensional site solve");

   // Changing just the left charge leaves only the third state.
   VectorBasis Left(Sym);
   Left.push_back(One, 1);
   StateComponent LeftEnv(Aux, Left, Left);
   LeftEnv[0] = MatrixOperator::make_identity(Left);
   StateComponent D(Site, Left, Right);
   D[2] = MatrixOperator(Left, Right, One);
   D[2](0,0) = LinearAlgebra::Matrix<Complex>(1, 1, 1.);
   Energy = Solver.Solve(D, LeftEnv, H, Env);
   if (!(Solver.LastIter() == 1 && std::abs(Energy-3.) < 1e-12 &&
         std::abs(norm_frob(D)-1.) < 1e-12))
      throw std::runtime_error("Incorrect one-dimensional site solve");

   // A weak link to a level one unit below the current Ritz minimum
   // must survive an identity shift. Encounter it on step one or two.
   for (int n : {2, 3})
   {
      BasisList Local(Sym);
      for (int i = 0; i < n; ++i)
         Local.push_back(Q);
      for (double Shift : {0., -128.})
      {
         SimpleOperator A(Local, Local);
         for (int i = 0; i < n-1; ++i)
            A(i,i) = Shift;
         if (n == 3)
            A(0,1) = A(1,0) = 1.;
         A(n-2,n-1) = A(n-1,n-2) = 1e-12;
         double const Ground = Shift - (n-1);
         A(n-1,n-1) = Ground;
         OperatorComponent Op(Local, Aux, Aux);
         Op(0,0) = A;
         StateComponent Guess(Local, Right, Right);
         Guess[0] = I;
         auto E = Solver.Solve(Guess, Env, Op, Env);
         if (!(Solver.LastIter() == n && std::abs(E-Ground) < 1e-12 &&
               std::abs(norm_frob(Guess[n-1])-1.) < 1e-12))
            throw std::runtime_error("Lost a weakly coupled ground state after an energy shift");
      }
   }
}
}

int main()
{
   try
   {
      for (double Scale : {1., 1e4, 1e-16})
      {
         CheckDiagonal({0}, 1, Scale);
         CheckDiagonal({-1,2}, 2, Scale);
         CheckDiagonal({-1,2,5}, 3, Scale);
         CheckDiagonal({-1,2,5,8}, 4, Scale);
         CheckDiagonal({1,1,1,1,1}, 1, Scale);
         CheckDiagonal({-1,-1,2,2,2}, 2, Scale);
         CheckDiagonal({-1,-1,2,2,5}, 3, Scale);
      }
      CheckDiagonal({-1,2,5}, 3, 1., 1e9);
      CheckReducedSite();
      CheckDiagonal({-1,1}, 2, 1., 1e14);
   }
   catch (std::exception const& e)
   {
      std::cerr << e.what() << '\n';
      return 1;
   }
}
