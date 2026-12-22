// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// wavefunction/finitewavefunctionleft.cpp
//
// Copyright (C) 2017 Ian McCulloch <ian@qusim.net>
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

#include "finitewavefunctionleft.h"
#include "tensor/tensor_eigen.h"
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

std::string const FiniteWavefunctionLeft::Type = "FiniteWavefunctionLeft";

FiniteWavefunctionLeft
FiniteWavefunctionLeft::ConstructFromRightOrthogonal(LinearWavefunction Psi,
						     std::complex<double> a,
						     int Verbose,
						     bool RemoveNullStates)
{
   CHECK(Psi.Basis2().is_vacuum());
   CHECK(Psi.Basis1().size() == 1);

   if (Verbose > 0)
      std::cout << "Constructing left ortho matrices..." << std::endl;

   FiniteWavefunctionLeft Result;
   RealDiagonalOperator D(Psi.Basis1());
   double Norm = norm_frob(a);
   D(0,0) = LinearAlgebra::DiagonalMatrix<double>(1,1, Norm);

   Result.push_back_lambda(D);
   Result.setBasis1(D.Basis1());

   MatrixOperator M = D;
   MatrixOperator Vh;
   int n = 0;
   for (LinearWavefunction::const_iterator I = Psi.begin(); I != Psi.end(); ++I, ++n)
   {
      if (Verbose > 1)
	 std::cout << "orthogonalizing site " << n << std::endl;
      StateComponent A = prod(M, *I);
      if (RemoveNullStates)
         std::tie(D, Vh) = TruncateBasis2(A, StatesInfo::NumericalRank());
      else
      {
         MatrixOperator U;
         M = ExpandBasis2(A);
         SingularValueDecomposition(M, U, D, Vh);
         A = prod(A, U);
      }
      Result.push_back(A);
      Result.push_back_lambda(D);
      M = D*Vh;
      ++n;
   }
   // The final Vh is a 1x1 unitary matrix.  To preserve
   // the phase of the wavefunction we need to incorporate it
   // back into the wavefunction.  Also incorporate the phase part of a
   Result.set_back(prod(Result.get_back(), Vh * (a / Norm)));
   Result.setBasis2(D.Basis2());

   if (Verbose > 0)
      std::cout << "Finished constructing canonical wavefunction." << std::endl;

   return Result;
}

FiniteWavefunctionLeft
FiniteWavefunctionLeft::Construct(LinearWavefunction Psi,
				  int Verbose)
{
   CHECK(Psi.Basis2().is_vacuum());
   CHECK(Psi.Basis1().size() == 1);

   if (Verbose > 0)
      std::cout << "Constructing canonical wavefunction..." << std::endl;

   MatrixOperator M = right_orthogonalize(Psi, Verbose-1);

   return ConstructFromRightOrthogonal(Psi, trace(M), Verbose);
}

void
FiniteWavefunctionLeft::SetDefaultAttributes(AttributeList& A) const
{
   A["WavefunctionType"] = "Finite";
   A["Size"] = this->size();
   A["TransformsAs"] = this->TransformsAs();
}


PStream::VersionTag
FiniteWavefunctionLeft::VersionT(1);

PStream::ipstream&
operator>>(PStream::ipstream& in, FiniteWavefunctionLeft& Psi)
{
   int Version = in.read<int>();
   if (Version > 1)
   {
      PANIC("FiniteWavefunctionLeft version is more recent than this program.");
   }

   Psi.CanonicalWavefunctionBase::ReadStream(in);

   return in;
}

PStream::opstream&
operator<<(PStream::opstream& out, FiniteWavefunctionLeft const& Psi)
{
   out << FiniteWavefunctionLeft::VersionT.default_version();
   Psi.CanonicalWavefunctionBase::WriteStream(out);

   return out;
}

std::complex<double>
overlap(FiniteWavefunctionLeft const& Psi1, FiniteWavefunctionLeft const& Psi2)
{
   if (Psi1.empty() || Psi2.empty())
      return 0.0;
   CHECK_EQUAL(Psi1.size(), Psi2.size());
   if (Psi1.TransformsAs() != Psi2.TransformsAs())
      return 0.0;

   MatrixOperator E = scalar_prod(herm(Psi1.lambda_l()), Psi2.lambda_l());
   FiniteWavefunctionLeft::const_mps_iterator I1 = Psi1.begin(), I2 = Psi2.begin();
   while (I1 != Psi1.end())
   {
      E = operator_prod(herm(*I1), E, *I2);
      ++I1;
      ++I2;
   }
   return trace(E);
}

std::complex<double>
overlap_conj(FiniteWavefunctionLeft const& Psi1, FiniteWavefunctionLeft const& Psi2)
{
   if (Psi1.empty() || Psi2.empty())
      return 0.0;
   CHECK_EQUAL(Psi1.size(), Psi2.size());
   if (Psi1.TransformsAs() != Psi2.TransformsAs())
      return 0.0;

   MatrixOperator E = scalar_prod(herm(Psi1.lambda_l()), Psi2.lambda_l());
   FiniteWavefunctionLeft::const_mps_iterator I1 = Psi1.begin(), I2 = Psi2.begin();
   while (I1 != Psi1.end())
   {
      E = operator_prod(herm(*I1), E, conj(*I2));
      ++I1;
      ++I2;
   }
   return trace(E);
}

std::complex<double>
expectation(FiniteWavefunctionLeft const& Psi, BasicFiniteMPO const& M, int Verbose)
{
	if (Psi.empty())
      return 0.0;
   CHECK(M.is_irreducible());
   CHECK_EQUAL(Psi.size(), M.size());

	int m,n;
	std::tie(m,n) = FindNonTrivialSupport(M);
	if (Verbose > 0)
	{
		std::cerr << "non-trivial support is [" << m << "," << n << ")\n";
	}

	auto I = Psi.begin()+m;
	auto Iend = Psi.begin()+n;
	auto MI = M.begin()+m;

	if (Verbose > 1)
		std::cerr << "contracting";
	StateComponent E(MI->Basis1(), I->Basis1(), I->Basis1());
	E[0] = MatrixOperator::make_identity(I->Basis1());
	while (I != Iend)
	{
		E = contract_from_left(*MI, herm(*I), std::move(E), *I);
		++I;
		++MI;
		if (Verbose > 1)
			std::cerr << '.';
	}

	auto lambda = Psi.lambda(n);

	if (Verbose > 1)
		std::cerr << "done\n";

	return trace(E[0] * (lambda*lambda)); // FIXME: inner_prod would be better here, but doesn't currently exist between dense and diagonal operators
}

std::complex<double>
expectation(FiniteWavefunctionLeft const& Psi1,
            BasicFiniteMPO const& M,
            FiniteWavefunctionLeft const& Psi2, int Verbose)
{
   if (Psi1.empty() || Psi2.empty())
      return 0.0;
   CHECK_EQUAL(Psi1.size(), Psi2.size());
   CHECK(M.is_irreducible());
   CHECK_EQUAL(Psi1.size(), M.size());

	if (Verbose > 1)
		std::cerr << "contracting";

   StateComponent E(M.Basis1(), Psi1.Basis1(), Psi2.Basis1());
	E[0] = MatrixOperator(Psi1.Basis1(), Psi2.Basis1(), M.TransformsAs());
	E[0](0,0) = LinearAlgebra::Matrix<double>(1,1, 1.0);
   E[0] = Psi1.lambda_l() * E[0] * Psi2.lambda_l();

   FiniteWavefunctionLeft::const_mps_iterator I1 = Psi1.begin(), I2 = Psi2.begin();
   BasicFiniteMPO::const_iterator I = M.begin();
   while (I1 != Psi1.end())
   {
      E = contract_from_left(*I, herm(*I1), E, *I2);
      ++I1;
      ++I2;
      ++I;
		if (Verbose > 1)
			std::cerr << '.';
   }

	if (Verbose > 1)
		std::cerr << "done\n";

   return trace(E[0]);
}

double norm_2(FiniteWavefunctionLeft const& Psi)
{
   return norm_frob(Psi.lambda_l());
}

double norm_2_sq(FiniteWavefunctionLeft const& Psi)
{
   return norm_frob_sq(Psi.lambda_l());
}

FiniteWavefunctionLeft operator*(double a, FiniteWavefunctionLeft x)
{
   x *= a;
   return x;
}

FiniteWavefunctionLeft operator*(FiniteWavefunctionLeft x, double a)
{
   x *= a;
   return x;
}

FiniteWavefunctionLeft operator*(std::complex<double> a, FiniteWavefunctionLeft x)
{
   x *= a;
   return x;
}

FiniteWavefunctionLeft operator*(FiniteWavefunctionLeft x, std::complex<double> a)
{
   x *= a;
   return x;
}

FiniteWavefunctionLeft& operator*=(FiniteWavefunctionLeft& psi, double a)
{
   for (auto I = psi.lambda_begin_(); I != psi.lambda_end_(); ++I)
   {
      *I *= a;
   }
   return psi;
}

FiniteWavefunctionLeft& operator*=(FiniteWavefunctionLeft& psi, std::complex<double> a)
{
   double aNorm = norm_frob(a);
   psi *= aNorm;
   if (aNorm != 0.0)
      psi.set(0, psi[0] * (a / aNorm));
   return psi;
}

FiniteWavefunctionLeft conj(FiniteWavefunctionLeft Psi)
{
   inplace_conj(Psi);
   return Psi;
}

void inplace_conj(FiniteWavefunctionLeft& Psi)
{
   for (auto I = Psi.begin_(); I != Psi.end_(); ++I)
   {
      *I = conj(*I);
   }
}

FiniteWavefunctionLeft reflect(FiniteWavefunctionLeft const& Psi)
{
   return reflect(Psi, {});
}

FiniteWavefunctionLeft reflect(FiniteWavefunctionLeft const& Psi,
                               std::vector<SimpleOperator> const& LocalR)
{
   if (Psi.empty())
      return Psi;

   if (!LocalR.empty() && Psi.size() % LocalR.size() != 0)
      throw std::invalid_argument("Finite MPS length must be a multiple of the reflection cell size");
   for (auto const& R : LocalR)
   {
      if (!is_scalar(R.TransformsAs()) || R.Basis1() != R.Basis2())
         throw std::invalid_argument("Local R must be a scalar operator on the site basis");
      auto const I = SimpleOperator::make_identity(R.Basis1());
      if (!(norm_frob(herm(R)*R - I) <= 1e-12 * norm_frob(I)))
         throw std::invalid_argument("Local R must be unitary");
   }
   auto ReflectSite = [&](int i) {
      auto A = Psi[i];
      if (LocalR.empty())
         return reflect(A);
      auto const& R = LocalR[i % LocalR.size()];
      if (R.Basis2() != A.LocalBasis())
         throw std::invalid_argument("Local R and finite MPS bases differ at site " + std::to_string(i));
      return reflect(local_prod(R, A));
   };

   auto const Q = Psi.TransformsAs();
   LinearWavefunction Reversed(Psi.GetSymmetryList());
   std::complex<double> Phase = 1.0;
   bool const Recouple = degree(Q) > 1;
   if (!Recouple)
   {
      // Reflection turns left isometries into right isometries.
      // Shift (vacuum, adjoint(Q)) back to (Q, vacuum).
      for (int i = 0; i < Psi.size(); ++i)
      {
         auto B = ReflectSite(i);
         B.delta_shift(Q);
         Reversed.push_front(B);
      }
   }
   else
   {
      // Carry Q across the reflected chain. The identity MPO recouples
      // each bond into Q x adjoint(q), leaving the physical sites alone.
      auto const Identity = BasicFiniteMPO::make_identity(ExtractLocalBasis(Psi), Q);
      MatrixOperator M;
      for (int i = 0; i < Psi.size(); ++i)
      {
         auto B = aux_tensor_prod(Identity[i], ReflectSite(i));
         if (i == 0)
         {
            // Close Q x adjoint(Q) in its unique vacuum channel.
            M = MatrixOperator(B.Basis2(), Psi.Basis2());
            for (int j = 0; j < B.Basis2().size(); ++j)
               if (is_scalar(B.Basis2()[j]))
                  M(j,0) = LinearAlgebra::Matrix<std::complex<double>>(1,1,1.0);
         }
         // Sweep from the new right edge without truncating the state.
         B = prod(B, M);
         M = OrthogonalizeBasis1_LQ(B);
         Reversed.push_front(B);
      }
      // The normalized vacuum coupling and the reflected left isometry
      // each contribute 1/sqrt(degree(Q)). The irrep trace cancels both.
      Phase = trace(M);
   }

   // Recoupling can introduce null channels in Q x adjoint(q). Only on
   // the return sweep are the singular values the Schmidt values.
   auto Result = FiniteWavefunctionLeft::ConstructFromRightOrthogonal(std::move(Reversed), Phase, 0, Recouple);

   // The left boundary stores a single amplitude times the identity on Q.
   // Restore it after canonicalization so even zero scale is well defined.
   Result *= trace(Psi.lambda_l()) / degree(Q);
   return Result;
}

void inplace_reflect(FiniteWavefunctionLeft& Psi)
{
   Psi = reflect(Psi);
}
