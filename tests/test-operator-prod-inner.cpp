// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "common/randutil.h"
#include "mpo/operator_component.h"
#include <complex>
#include <initializer_list>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace
{
using Complex = std::complex<double>;

BasisList basis(std::initializer_list<QuantumNumber> charges)
{
   return BasisList(charges.begin(),charges.end());
}

VectorBasis bond(std::initializer_list<std::pair<QuantumNumber,int>> sectors)
{
   VectorBasis v(sectors.begin()->first.GetSymmetryList());
   for (auto const& [q,d] : sectors)
      v.push_back(q,d);
   return v;
}

// Use the generic tensor contraction for each physical matrix element.
// This sums over the MPO channels outside all the virtual sector loops.
StateComponent reference(OperatorComponent const& w, StateComponent const& e,
                         StateComponent const& b, StateComponent const& f)
{
   StateComponent result(w.LocalBasis1(),e.Basis1(),f.Basis1());
   for (auto i = iterate(w.data()); i; ++i)
      for (auto j = iterate(i); j; ++j)
         for (auto const& k : *j)
            for (auto s = iterate(k.data()); s; ++s)
               for (auto t = iterate(s); t; ++t)
                  result[t.index1()] += *t * triple_prod(e[j.index1()],b[t.index2()],
                     herm(f[j.index2()]),k.TransformsAs(),w.LocalBasis1()[t.index1()]);
   return result;
}

void check(std::string const& name, OperatorComponent const& w, StateComponent const& e,
           StateComponent const& b, StateComponent const& f, bool zero = false)
{
   w.check_structure();
   auto expected = reference(w,e,b,f);
   auto actual = operator_prod_inner(w,e,b,herm(f));
   actual.check_structure();
   if (actual.LocalBasis() != w.LocalBasis1() || actual.Basis1() != e.Basis1()
       || actual.Basis2() != f.Basis1())
      throw std::runtime_error(name+" changed the output bases");
   double scale = norm_frob(expected);
   if (zero ? !(scale < 1e-12) : !(scale > 1e-6))
      throw std::runtime_error(name+" unexpected reference norm");
   if (!(norm_frob(actual-expected) < 1e-12*(1+scale)))
      throw std::runtime_error(name+" disagrees with the channel sum");
}

void rectangular()
{
   SymmetryList sym("Null:Null");
   QuantumNumber q(sym);
   auto pin = basis({q,q}), pout = basis({q,q,q});
   auto left = basis({q,q,q}), right = basis({q,q});
   auto b = MakeRandomStateComponent(pin,bond({{q,3}}),bond({{q,5}}));
   auto e = MakeRandomStateComponent(left,bond({{q,2}}),b.Basis1());
   auto f = MakeRandomStateComponent(right,bond({{q,4}}),b.Basis2());
   OperatorComponent w(pout,pin,left,right);
   check("Empty MPO",w,e,b,f,true);
   SimpleOperator op(pout,pin);
   op(0,1) = Complex(.4,.3);
   op(1,1) = Complex(-.2,.7);
   op(1,0) = Complex(.9,-.6);
   w(0,0) = op;
   w(0,1) = -1.*op;
   auto equal = f;
   equal[1] = equal[0];
   check("Cancelling channels",w,e,b,equal,true);
   w(1,1) = Complex(.5,-.6)*op;
   w(2,0) = Complex(-.9,.2)*op;
   check("Complex rectangular tensors",w,e,b,f);
   auto narrow = MakeRandomStateComponent(right,bond({{q,1}}),b.Basis2());
   check("Narrow right probe",w,e,b,narrow);
   // Equal charges at distinct indices must have independent cached products.
   // These blocks select both contraction orders within a single output.
   auto split = MakeRandomStateComponent(pin,bond({{q,1},{q,5}}),bond({{q,4},{q,2}}));
   auto le = MakeRandomStateComponent(left,bond({{q,2}}),split.Basis1());
   auto rf = MakeRandomStateComponent(right,bond({{q,3}}),split.Basis2());
   check("Repeated bond sectors",w,le,split,rf);
   check("Empty right environment",w,e,b,StateComponent(right,f.Basis1(),f.Basis2()),true);
}

void charged()
{
   SymmetryList sym("Sz:U(1)");
   QuantumNumber zero(sym), minus(sym,"-1"), plus(sym,"1");
   auto p = basis({minus,zero,plus});
   auto left = basis({zero,plus,plus}), right = basis({zero,plus});
   auto b = MakeRandomStateComponent(p,bond({{minus,2},{zero,3},{plus,1}}),
                                      bond({{zero,1},{plus,2}}));
   auto e = MakeRandomStateComponent(left,bond({{zero,2},{plus,3}}),b.Basis1());
   auto f = MakeRandomStateComponent(right,bond({{zero,4},{plus,2}}),b.Basis2());
   SimpleOperator raise(p,p,plus), lower(p,p,minus);
   raise(1,0) = Complex(1.,.1);
   raise(2,1) = Complex(.7,-.3);
   lower(0,1) = Complex(-.5,.8);
   OperatorComponent w(p,left,right);
   w(0,0) = SimpleOperator::make_identity(p);
   w(1,0) = raise;
   w(2,0) = Complex(.4,-.1)*raise;
   w(0,1) = lower;
   check("U(1) charge transfer",w,e,b,f);
}

void spin()
{
   SymmetryList sym("S:SU(2)");
   QuantumNumber zero(sym), half(sym,"1/2"), one(sym,"1"), threeHalf(sym,"3/2");
   auto p = basis({half,half}), aux = basis({zero,one});
   auto b = MakeRandomStateComponent(p,bond({{half,3},{threeHalf,1}}),bond({{zero,2},{one,3}}));
   auto e = MakeRandomStateComponent(aux,bond({{half,1},{threeHalf,2}}),b.Basis1());
   auto f = MakeRandomStateComponent(aux,bond({{zero,3},{one,1}}),b.Basis2());
   SimpleOperator spin(p,p,one);
   spin(0,0) = Complex(.7,-.4);
   spin(0,1) = Complex(.3,.6);
   spin(1,0) = -.9;
   OperatorComponent w(p,aux,aux);
   w(0,1) = w(1,0) = spin;
   // Two distinct recoupling coefficients contribute to the same block.
   w(1,1) = spin;
   w(1,1) += Complex(.1,.8)*SimpleOperator::make_identity(p);
   check("SU(2) mixed irreducible ranks",w,e,b,f);
}
}

int main()
{
   try
   {
      randutil::seed(41);
      rectangular();
      charged();
      spin();
   }
   catch (std::exception const& e)
   {
      std::cerr << e.what() << '\n';
      return 1;
   }
}
