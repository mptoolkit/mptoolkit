// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mpo/ef-optim.cpp
//
// Copyright (C) 2015-2016 Ian McCulloch <ian@qusim.net>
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
// Local MPO action between two mixed environments.

#include "mpo/operator_component.h"
#include "common/environment.h"
#include <complex>
#include <fstream>
#include <map>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

// Set by the local eigensolver to record one application.
bool DoLogElement = false;

namespace
{
std::map<std::tuple<int,int,int>, int> ResultMap, AMap, BMap, CMap;
std::vector<std::pair<int,int>> ResultSize, ASize, BSize, CSize;
std::map<std::tuple<int,int,int,int>, std::complex<double>> F;

void StartLogElement()
{
   ResultMap.clear();
   ResultSize.clear();
   AMap.clear();
   ASize.clear();
   BMap.clear();
   BSize.clear();
   CMap.clear();
   CSize.clear();
   F.clear();
}

int AddToMap(std::map<std::tuple<int,int,int>, int>& Map, std::tuple<int,int,int> x, std::vector<std::pair<int,int>>& SizeMap, int n, int m)
{
   auto i = Map.find(x);
   if (i == Map.end())
   {
      int r = Map.size();
      Map[x] = r;
      SizeMap.push_back({n,m});
      return r;
   }
   return i->second;
}

void LogElement(std::complex<double> Factor, std::tuple<int,int,int> R, std::tuple<int,int,int> A, std::tuple<int,int,int> B, std::tuple<int,int,int> C, int S1, int S2, int S3, int S4)
{
   int Ri = AddToMap(ResultMap, R, ResultSize, S1, S4);
   int Ai = AddToMap(AMap, A, ASize, S1, S2);
   int Bi = AddToMap(BMap, B, BSize, S2, S3);
   int Ci = AddToMap(CMap, C, CSize, S3, S4);
   F[{Ri,Ai,Bi,Ci}] = Factor;
}

std::ofstream ElementFile(getenv_or_default("MP_ELEMENTFLE", ""), std::ios::trunc | std::ios::out);

void ShowVec(std::ostream& out, std::vector<std::pair<int,int>> const& v)
{
   int i = 0;
   for (auto const& x : v)
   {
      out << (i++) << ' ' << x.first << ' ' << x.second << '\n';
   }
}

void FinishLogElement()
{
   ElementFile << "\nRSize:\n";
   ShowVec(ElementFile, ResultSize);

   ElementFile << "\nASize:\n";
   ShowVec(ElementFile, ASize);

   ElementFile << "\nBSize:\n";
   ShowVec(ElementFile, BSize);

   ElementFile << "\nCSize:\n";
   ShowVec(ElementFile, CSize);

   ElementFile << "\nF:\n";
   for (auto const& x : F)
   {
      ElementFile << std::get<0>(x.first) << ' ' << std::get<1>(x.first) << ' ' << std::get<2>(x.first) << ' ' << std::get<3>(x.first) << ' '
         << x.second.real() << '\n';
   }
   ElementFile << std::endl;
}

using Scalar = std::complex<double>;
using Block = LinearAlgebra::Matrix<Scalar>;

// For fixed (j',i), form X = B[s](j',j) F[a](i,j)^dagger once per
// (s,a,j). Mix X with the MPO and recoupling coefficients before applying
// E[a'](i',j'). When the left space is narrow, instead group by (i',j)
// and form X = E B first. Only F is conjugated, in either order.
struct BlockContraction
{
   using ProductKey = std::tuple<int,int,int>; // physical input, channel, shared bond
   using SumKey = std::tuple<int,int,int,int>; // output site indices and outer channel

   struct Product
   {
      Product(Block const& first, Block const& second) : First(first), Second(second) {}

      Block const& First;
      Block const& Second;
      std::optional<Block> Value;
      std::size_t Uses = 0;
   };

   struct Sum
   {
      explicit Sum(Block const& outer) : Outer(outer) {}

      Block const& Outer;
      std::vector<std::pair<Scalar, Product*>> Terms;
   };

   // Map nodes keep the Product pointers in Terms stable during assembly.
   std::map<ProductKey, Product> Products;
   std::map<SumKey, Sum> Sums;

   void add(ProductKey productKey, Block const& first, Block const& second,
            SumKey sumKey, Block const& outer, Scalar weight)
   {
      auto& product = Products.try_emplace(productKey,first,second).first->second;
      ++product.Uses;
      auto& sum = Sums.try_emplace(sumKey,outer).first->second;
      sum.Terms.emplace_back(weight,&product);
   }

   void evaluate(StateComponent& result, bool rightFirst)
   {
      // Keep dense storage local to one pair of bond sectors. Drop each
      // intermediate on its last use, including single-use sparse paths.
      for (auto const& [key,sum] : Sums)
      {
         auto const& [sp,ip,i,channel] = key;
         Block mixed;
         bool first = true;
         for (auto const& [weight,x] : sum.Terms)
         {
            if (!x->Value)
            {
               if (rightFirst)
                  x->Value.emplace(x->First * herm(x->Second));
               else
                  x->Value.emplace(x->First * x->Second);
            }
            if (first)
               mixed = weight * (*x->Value);
            else
               mixed += weight * (*x->Value);
            first = false;
            if (--x->Uses == 0)
               x->Value.reset();
         }

         Block value;
         if (rightFirst)
            value = sum.Outer * mixed;
         else
            value = mixed * herm(sum.Outer);
         if (iterate_at(result[sp].data(),ip,i))
            result[sp](ip,i) += value;
         else
            set_element(result[sp].data(),ip,i,value);
      }
   }
};
} // namespace

// Result[s'](i',i) = M(s',s)[a',a] E[a'](i',j') B[s](j',j) herm(F[a](i,j))
StateComponent
operator_prod_inner(OperatorComponent const& M,
                    StateComponent const& E,
                    StateComponent const& B,
                    LinearAlgebra::HermitianProxy<StateComponent> const& F)
{
   DEBUG_PRECONDITION_EQUAL(M.Basis1(), E.LocalBasis());
   DEBUG_PRECONDITION_EQUAL(M.Basis2(), F.base().LocalBasis());
   DEBUG_PRECONDITION_EQUAL(M.LocalBasis2(), B.LocalBasis());

   DEBUG_PRECONDITION_EQUAL(B.Basis2(), F.base().Basis2());
   DEBUG_PRECONDITION_EQUAL(E.Basis2(), B.Basis1());

   bool const log = DoLogElement && ElementFile.is_open();
   if (log) StartLogElement();
   std::map<std::pair<int,int>, BlockContraction> right, left;
   StateComponent Result(M.LocalBasis1(), E.Basis1(), F.base().Basis1());

   // Keep the traversal order used by the eigensolver's diagnostic log.
   for (unsigned sp = 0; sp < M.LocalBasis1().size(); ++sp)
   for (unsigned ip = 0; ip < E.Basis1().size(); ++ip)
   for (unsigned i = 0; i < F.base().Basis1().size(); ++i)
   {
      if (!is_transform_target(F.base().Basis1()[i], M.LocalBasis1()[sp], E.Basis1()[ip]))
         continue;
      for (unsigned a = 0; a < M.Basis2().size(); ++a)
      for (auto f = iterate(F.base()[a].data().vec()[i]); f; ++f)
      {
         int const j = f.index();
         for (unsigned ap = 0; ap < M.Basis1().size(); ++ap)
         {
            auto w = iterate_at(M.data(),ap,a);
            if (!w) continue;
            for (auto const& k : *w)
            for (auto elem = iterate(k.data().vec()[sp]); elem; ++elem)
            {
               int const s = elem.index();
               for (auto e = iterate(E[ap].data().vec()[ip]); e; ++e)
               {
                  int const jp = e.index();
                  auto b = iterate_at(B[s].data(),jp,j);
                  if (!b) continue;

                  double const coeff = tensor_coefficient(
                     B.Basis2()[j], B.LocalBasis()[s], B.Basis1()[jp],
                     M.Basis2()[a], k.TransformsAs(), M.Basis1()[ap],
                     F.base().Basis1()[i], M.LocalBasis1()[sp], E.Basis1()[ip]);
                  if (!(LinearAlgebra::norm_frob(coeff) > 1E-14)) continue;

                  Scalar const weight = coeff * (*elem);
                  // Choose the smaller intermediate for rectangular blocks,
                  // particularly the skinny probes used by post-expansion.
                  if (b->size1()*f->size1() <= e->size1()*b->size2())
                     right[{jp,i}].add({s,a,j}, *b, *f, {sp,ip,i,ap}, *e, weight);
                  else
                     left[{ip,j}].add({s,ap,jp}, *e, *b, {sp,ip,i,a}, *f, weight);
                  if (log)
                     LogElement(weight, {sp,ip,i}, {ap,ip,jp}, {s,jp,j}, {a,i,j},
                                e->size1(),e->size2(),b->size2(),f->size1());
               }
            }
         }
      }
   }

   for (auto& entry : right) entry.second.evaluate(Result,true);
   for (auto& entry : left) entry.second.evaluate(Result,false);
   if (log) FinishLogElement();
   Result.debug_check_structure();
   return Result;
}
