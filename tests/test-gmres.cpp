// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "mp-algorithms/gmres.h"
#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>

namespace
{
using Scalar = std::complex<double>;
using Vec = LinearAlgebra::Vector<Scalar>;

Vec Pair(Scalar a, Scalar b)
{
   Vec v(2);
   v[0] = a;
   v[1] = b;
   return v;
}

Vec Identity(Vec const& x) { return x; }
Vec Triangular(Vec const& x) { return Pair(2.*x[0]+x[1], x[1]); }

void Check(bool ok, char const* message)
{
   if (!ok)
      throw std::runtime_error(message);
}

void CheckInitialResidual()
{
   Vec x = Pair(0,0);
   int steps = 4;
   double tol = 0;
   int status = GmRes(x, Identity, Pair(0,0), 2, steps, tol, Identity);
   Check(status == 0 && steps == 0 && tol == 0, "Zero right hand side");

   Vec b = Pair(0,1);
   for (bool exact : {false,true})
   {
      if (exact)
         x = b;
      tol = 1e-14;
      status = GmRes(x, Identity, 1., b, 2, steps, 0, tol, Identity);
      Check((status == 0) == exact && steps == 0, "Zero iteration budget");
      Check(tol == (exact ? 0 : 1), "Initial residual reporting");
   }
}

void CheckBreakdown()
{
   // The first pivot vanishes, the second column closes the Krylov space.
   Vec x = Pair(0,0);
   Vec b = Pair(1,0);
   int steps = 0;
   double tol = 0;
   auto swap = [](Vec const& v) { return Pair(v[1],v[0]); };
   int status = GmRes(x, swap, 1., b, 2, steps, 2, tol, Identity);
   Check(status == 0 && steps == 2 && tol == 0, "Exact invariant space");
   Check(norm_frob(x - Pair(0,1)) == 0, "Wrong solution on exact breakdown");

   // An inconsistent singular problem has only one usable column.
   x = Pair(0,0);
   steps = 4;
   tol = 1e-14;
   auto singular = [](Vec const& v) { return Pair(v[0],v[0]); };
   status = GmRes(x, singular, b, 2, steps, tol, Identity);
   Check(status != 0 && steps == 2 && std::abs(tol - std::sqrt(.5)) < 1e-14,
         "Singular projected system");
   Check(norm_frob(x - Pair(.5,0)) < 1e-14, "Lost usable columns at breakdown");

   auto zero = [](Vec const&) { return Pair(0,0); };
   steps = 10;
   tol = 1e-14;
   status = GmResRefine(x, zero, b, 2, steps, tol, Identity);
   Check(status != 0 && steps == 1 && tol == 1, "Repeated a zero correction after breakdown");
}

void CheckRestart()
{
   // Orthogonal projections onto A*r give steps of length 0.4 and 0.8.
   // The two successive one-column Hessenberg matrices require different rotations.
   Vec x = Pair(0,0);
   Vec b = Pair(1,1);
   int steps = 3;
   double tol = 1e-14;
   int status = GmRes(x, Triangular, norm_frob(b), b, 1, steps, 5, tol, Identity);
   Check(status != 0 && steps == 5, "Cumulative iteration budget");
   Check(norm_frob(x - Pair(.24,.88)) < 1e-14, "Wrong restart rotation");
   Check(std::abs(tol - std::sqrt(.072)) < 1e-14,
         "Restart residual reporting");

   // The initial residual 1-2^54 rounds to -2^54. Arnoldi predicts an exact
   // solution after one step, but adding the correction leaves x = 0.
   for (int budget : {1,2})
   {
      x = Pair(0x1p54,0);
      steps = 0;
      tol = 1e-14;
      status = GmRes(x, Identity, 1., Pair(1,0), 2, steps, budget, tol, Identity);
      Check(steps == budget, "Incorrect iteration count at residual replacement");
      Check((status == 0) == (budget == 2) && tol == (budget == 2 ? 0 : 1),
            "Estimated convergence must be checked against the actual residual");

      // For outer refinement the correction system itself is solved
      // exactly. The loss occurs only on adding it to the working iterate.
      x = Pair(0x1p54,0);
      steps = budget;
      tol = 1e-14;
      status = GmResRefineInitial(x, Identity, Pair(1,0), 2, steps, tol, Identity);
      Check((status == 0) == (budget == 2) && steps == budget && tol == (budget == 2 ? 0 : 1),
            "Refinement must check the accumulated iterate");
   }
}

void CheckRefinementBudget()
{
   Vec x = Pair(0,0);
   Vec b = Pair(1,1);
   int steps = 1;
   double tol = 1e-14;
   int status = GmResRefine(x, Triangular, b, 3, steps, tol, Identity);
   Check(status != 0 && steps == 1 && norm_frob(x - Pair(.4,.4)) < 1e-14,
         "Refinement exceeded its total iteration budget");

   // Rescaling the preconditioner must not make x=0 look converged.
   auto tiny = [](Vec const& v) -> Vec { return 1e-8 * v; };
   steps = 3;
   tol = 1e-6;
   status = GmResRefine(x, Identity, b, 3, steps, tol, tiny);
   Check(status == 0 && steps == 1 && norm_frob(x - b) < 1e-14 && tol < 1e-14,
         "Preconditioned residual scale");

   // Removing the second coordinate leaves only that component of the
   // original residual. Both norms include the preconditioner.
   auto twice = [](Vec const& v) -> Vec { return 2. * v; };
   Vec e = Pair(0,1);
   steps = 1;
   tol = 1e-14;
   status = GmResRefineOrtho(x, e, e, Identity, 4., b, 3, steps, tol, twice);
   Check(status != 0 && steps == 1 && norm_frob(x - Pair(1,0)) < 1e-14 &&
         std::abs(tol - .25/norm_frob(b)) < 1e-14, "Projected correction residual");

   // The exact inner correction can be worse after an oblique projection.
   // A failed solve should retain the original, better iterate.
   steps = 10;
   tol = 1e-14;
   status = GmResRefineOrtho(x, e, Pair(3,1), Identity, 1., e, 3, steps, tol, Identity);
   Check(status != 0 && steps == 1 && norm_frob(x) == 0 && tol == 1,
         "Kept a projected correction that increased the residual");
}
} // namespace

int main()
{
   try
   {
      CheckInitialResidual();
      CheckBreakdown();
      CheckRestart();
      CheckRefinementBudget();
   }
   catch (std::exception const& e)
   {
      std::cerr << e.what() << '\n';
      return 1;
   }
}
