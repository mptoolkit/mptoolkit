// Distributed under the GNU General Public License, version 3 or later.

#include "lattice/infinitelattice.h"
#include "mpo/basic_triangular_mpo.h"
#include <stdexcept>

int main()
{
   SymmetryList sym("Null:Null");
   QuantumNumber q(sym);
   BasisList physical(sym), channels(sym);
   physical.push_back(q);
   physical.push_back(q);
   for (int i = 0; i < 3; ++i)
      channels.push_back(q);

   SimpleOperator sz(physical, physical);
   sz(0,0) = 0.5;
   sz(1,1) = -0.5;
   OperatorComponent w(physical, physical, channels, channels);
   w(0,0) = SimpleOperator::make_identity(physical);
   w(0,1) = sz;
   w(1,2) = sz;
   w(2,2) = SimpleOperator::make_identity(physical);
   BasicTriangularMPO const h(w);

   // A finite seed can contain padding on either side. Translation
   // turns Sz x I + I x Sz into two copies of the same on-site term.
   auto const identity = h(0,0);
   auto const z = h(0,1);
   auto const sum = sum_unit(identity, join(z, identity) + join(identity, z), 1);
   if (!(norm_frob(sum.front()(0, sum.Basis().size()-1) - 2.0*w(0,1)) < 1e-13))
      throw std::runtime_error("A translated sum retained identity padding");

   // No bond fits on one site. Absorbing the two open Sz factors into
   // the first column or last row would put I/16 here, before any solve.
   auto const square = h*h;
   if (!(norm_frob(square.front()(0, square.Basis().size()-1)) < 1e-13))
      throw std::runtime_error("Spurious on-site term in the squared exchange");
   if (square.Basis().size() >= 9)
      throw std::runtime_error("Parallel transient channels were not compressed");

   // Compare the complete dense operators. Multiplication after repeating
   // also exercises interior bonds whose sizes differ from the cell boundary.
   for (int n : {2, 3})
   {
      auto const cell = repeat(h, n);
      auto const dense = coarse_grain(cell.as_finite()).scalar();
      auto const expected = prod(dense, dense, q);
      for (auto const& op : {repeat(square, n), cell*cell})
      {
         auto const actual = coarse_grain(op.as_finite()).scalar();
         if (!(norm_frob(actual-expected) < 1e-13))
            throw std::runtime_error("Compression changed the finite squared exchange");
      }
   }
}
