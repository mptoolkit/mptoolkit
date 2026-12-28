// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.
#include "mp-algorithms/expansion.h"
#include "mp-algorithms/stateslist.h"
#include <cmath>
#include <forward_list>
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{
int Checks = 0;

void require(bool Condition, std::string const& Message)
{
   ++Checks;
   if (!Condition) throw std::runtime_error(Message);
}

void oversampling_tests()
{
   require(OversamplingInfo(10,1.0)(8) == 18,"additive oversampling must not be capped by a unit factor");
   require(OversamplingInfo(0,2.0)(8) == 16,"multiplicative oversampling must not be capped by zero additive allowance");
   require(OversamplingInfo(3,1.5)(20) == 30,"larger multiplicative allowance");
   require(OversamplingInfo(3,1.5)(3) == 6,"larger additive allowance");
   require(OversamplingInfo(0,1.5)(3) == 5,"multiplicative allowance rounds to the nearest integer");
   require(OversamplingInfo()(8) == 8,"default oversampling leaves the count unchanged");
}

BasisList null_basis(int Size)
{
   SymmetryList SL("Null:Null");
   BasisList B(SL);
   for (int i = 0; i < Size; ++i) B.push_back(QuantumNumber(SL));
   return B;
}

void growth_test(bool Left, PostExpansionAlgorithm Algo, int MaxStates, int Target, int Extra, int Expected)
{
   auto P = null_basis(4), B = null_basis(6);
   VectorBasis V(P.GetSymmetryList());
   V.push_back(QuantumNumber(P.GetSymmetryList()),1);
   StateComponent C(P,V,V), Env(B,V,V);
   C[0] = MatrixOperator::make_identity(V);
   for (int a = 0; a < 6; ++a) Env[a] = MatrixOperator::make_identity(V);
   OperatorComponent H(P,B,B);
   H(0,0) = H(1,1) = H(5,5) = SimpleOperator::make_identity(P);
   // Three independent channels connect the occupied state to its complement.
   for (int a = 1; a < 4; ++a)
   {
      SimpleOperator X(P,P);
      X(a,0) = X(0,a) = 1.;
      H(a+1,a+1) = X;
   }
   auto Original = C;
   StatesInfo States(MaxStates);
   TruncationInfo Info;
   auto Lambda = Left
      ? TruncateExpandBasis1(C,Env,H,Env,Algo,States,{Extra,0,Target},Info,OversamplingInfo(10,1.0))
      : TruncateExpandBasis2(C,Env,H,Env,Algo,States,{Extra,0,Target},Info,OversamplingInfo(10,1.0));
   auto Basis = Left ? C.Basis1() : C.Basis2();
   auto Name = std::string(Left ? "left " : "right ")+Algo.Name()
      +" max="+std::to_string(MaxStates)+" target="+std::to_string(Target)+" extra="+std::to_string(Extra);
   require(Basis.total_dimension() == Expected,
           Name+" expanded dimension="+std::to_string(Basis.total_dimension())+" expected="+std::to_string(Expected));
   require(Info.KeptStates() == 1 && Info.ExtraStates() == Expected-1,Name+" state accounting");
   require(norm_frob((Left ? prod(Lambda,C) : prod(C,Lambda))-Original) < 1e-12,Name+" preserves the input tensor");
   auto Gram = Left ? scalar_prod(C,herm(C)) : scalar_prod(herm(C),C);
   require(norm_frob(Gram-MatrixOperator::make_identity(Basis)) < 1e-12,Name+" orthonormal expanded basis");
}

void single_channel_test(bool Left, PostExpansionAlgorithm Algo)
{
   // Projecting out |0> leaves two output directions. The one active
   // MPO channel maps |0> to |1>, so exactly one extra state is available.
   auto P = null_basis(3), B = null_basis(3);
   VectorBasis V(P.GetSymmetryList());
   V.push_back(QuantumNumber(P.GetSymmetryList()),1);
   StateComponent C(P,V,V), Env(B,V,V);
   C[0] = MatrixOperator::make_identity(V);
   for (int a = 0; a < 3; ++a) Env[a] = MatrixOperator::make_identity(V);
   OperatorComponent H(P,B,B);
   H(0,0) = H(2,2) = SimpleOperator::make_identity(P);
   SimpleOperator X(P,P);
   X(1,0) = X(0,1) = 1.;
   H(1,1) = X;

   auto Original = C;
   TruncationInfo Info;
   auto Lambda = Left
      ? TruncateExpandBasis1(C,Env,H,Env,Algo,StatesInfo(1),{2,0},Info,{10,1.})
      : TruncateExpandBasis2(C,Env,H,Env,Algo,StatesInfo(1),{2,0},Info,{10,1.});
   auto Name = std::string(Left ? "left " : "right ")+Algo.Name()+" single channel";
   require(Info.KeptStates() == 1 && Info.ExtraStates() == 1,Name+" state accounting");
   require(std::abs(norm_frob(C[1])-1.) < 1e-12,Name+" includes the channel direction");
   require(norm_frob((Left ? prod(Lambda,C) : prod(C,Lambda))-Original) < 1e-12,Name+" preserves the input");
}

void projected_residual_test(bool Left, PostExpansionAlgorithm Algo)
{
   auto P = null_basis(4), B = null_basis(6);
   VectorBasis V(P.GetSymmetryList());
   V.push_back(QuantumNumber(P.GetSymmetryList()),1);
   StateComponent C(P,V,V), Env(B,V,V);
   C[2] = MatrixOperator::make_identity(V);
   for (int a = 0; a < 6; ++a) Env[a] = MatrixOperator::make_identity(V);

   // The two active channels map |2> to |0> + 3|2> and 2|1>.
   // After removing the kept |2>, the leading direction must be |1>.
   OperatorComponent H(P,B,B);
   SimpleOperator A(P,P), D(P,P);
   A(0,2) = A(2,0) = 1.;
   A(2,2) = 3.;
   D(1,2) = D(2,1) = 2.;
   H(0,0) = H(5,5) = SimpleOperator::make_identity(P);
   H(1,1) = A;
   H(2,2) = D;

   // Three samples of a rank-two residual require an extra orthogonal
   // direction. QR/LQ can use |2>, which would make the first channel win
   // if its kept component were counted in the small SVD.
   auto Original = C;
   TruncationInfo Info;
   auto Lambda = Left
      ? TruncateExpandBasis1(C,Env,H,Env,Algo,StatesInfo(1),{1,0},Info,{2,1.})
      : TruncateExpandBasis2(C,Env,H,Env,Algo,StatesInfo(1),{1,0},Info,{2,1.});
   auto Name = std::string(Left ? "left" : "right") + " rank-deficient " + Algo.Name();
   require(Info.TruncationError() == 0.,Name+" reports no truncation");
   require(Info.KeptStates() == 1 && Info.ExtraStates() == 1,Name+" state accounting");
   require(norm_frob((Left ? prod(Lambda,C) : prod(C,Lambda))-Original) < 1e-12,Name+" preserves the input");
   require(std::abs(norm_frob(C[1])-1.) < 1e-12,Name+" keeps the leading residual direction");
}

void mixing_scale_test(bool Left, double Scale, double Ratio, double Expected)
{
   // C has Schmidt values Ratio*s and s. Keeping one state leaves weight
   // s^2 for the mixer, directed along |1> + |2>. In the complement
   // the mixed density is s^2 times [[1.5,0.5],[0.5,0.5]] for a resolved
   // tail. For a numerical zero the mixer alone sets the new direction.
   auto P = null_basis(3), B = null_basis(3);
   VectorBasis V(P.GetSymmetryList()), W(P.GetSymmetryList());
   V.push_back(QuantumNumber(P.GetSymmetryList()),1);
   W.push_back(QuantumNumber(P.GetSymmetryList()),2);
   StateComponent C(P,Left ? W : V,Left ? V : W);
   for (int n = 0; n < 2; ++n)
   {
      LinearAlgebra::Matrix<std::complex<double>> Block(Left ? 2 : 1,Left ? 1 : 2,0.);
      Block(Left ? n : 0,Left ? 0 : n) = (n == 0 ? Ratio : 1.)*Scale;
      C[n](0,0) = Block;
   }
   StateComponent E(B,V,V), F(B,W,W);
   E[1] = MatrixOperator::make_identity(V);
   F[1] = MatrixOperator::make_identity(W);
   SimpleOperator X(P,P);
   X(0,1) = X(1,0) = X(0,2) = X(2,0) = 1.;
   OperatorComponent H(P,B,B);
   H(1,1) = X;
   TruncationInfo Info;
   if (Left)
      TruncateExpandBasis1(C,F,H,E,PostExpansionAlgorithm::Mixing,StatesInfo(1),{1,0},Info,{});
   else
      TruncateExpandBasis2(C,E,H,F,PostExpansionAlgorithm::Mixing,StatesInfo(1),{1,0},Info,{});
   require(Info.KeptStates() == 1 && Info.ExtraStates() == 1,"scaled mixing state count");
   require(std::abs(norm_frob(C[1])-Expected) < 1e-11,
           "mixing selects the expected direction for Schmidt ratio " + std::to_string(Ratio));
}

void mixing_channel_test()
{
   auto P = null_basis(3), B = null_basis(5);
   VectorBasis V(P.GetSymmetryList());
   V.push_back(QuantumNumber(P.GetSymmetryList()),1);
   auto I = MatrixOperator::make_identity(V);
   StateComponent C(P,V,V), E(B,V,V), F(B,V,V);
   C[0] = I;
   E[0] = E[1] = E[2] = E[3] = F[4] = I;

   // A Hermitian interaction can have individual MPO channels that are
   // neither Hermitian nor paired. The left partners of these three are
   // A, A^dagger and 2I-A, with A = 2|1><0|. All have expectation one
   // in |+> = (|0>+|1>)/sqrt(2), giving the environment E above.
   OperatorComponent H(P,B,B);
   SimpleOperator Raise(P,P), Lower(P,P), X(P,P);
   Raise(1,0) = Lower(0,1) = X(0,2) = X(2,0) = 1.;
   H(0,0) = H(4,4) = SimpleOperator::make_identity(P);
   H(1,4) = Raise + X;
   H(2,4) = Lower;
   H(3,4) = X;

   // On |0>, the channels give |1>+|2>, zero and |2>. Their Gram
   // matrix on the complement is [[1,1],[1,2]]. Oversample to span
   // both directions, then keep just the leading eigenvector.
   TruncationInfo Info;
   TruncateExpandBasis1(C,E,H,F,PostExpansionAlgorithm::Mixing,StatesInfo(1),
                        {1,0},Info,OversamplingInfo(1,1.));
   require(Info.KeptStates() == 1 && Info.ExtraStates() == 1,"mixing keeps one extra direction");
   StateComponent Target(P,V,V);
   Target[1] = I;
   Target[2] = ((1+std::sqrt(5.))/2)*I;
   require(norm_frob(prod(scalar_prod(Target,herm(C)),C)-Target) < 1e-11,
           "mixing keeps the leading direction of the projected Hamiltonian action");
}

void zero_mixing_test(bool Left, bool Roundoff)
{
   auto P = null_basis(2), B = null_basis(4);
   VectorBasis V(P.GetSymmetryList());
   V.push_back(QuantumNumber(P.GetSymmetryList()),1);
   StateComponent C(P,V,V), Env(B,V,V);
   C[0] = MatrixOperator::make_identity(V);
   for (int a = 0; a < 4; ++a) Env[a] = MatrixOperator::make_identity(V);
   OperatorComponent H(P,B,B);
   H(0,0) = H(3,3) = SimpleOperator::make_identity(P);
   SimpleOperator Project(P,P);
   Project(1,1) = 1.;
   if (Roundoff)
   {
      // A projection error at roundoff level must not be normalized to unit weight.
      Project(0,0) = 1.;
      Project(0,1) = Project(1,0) = 1e-18;
   }
   H(1,1) = H(2,2) = Project;
   auto Original = C;
   TruncationInfo Info;
   auto Lambda = Left
      ? TruncateExpandBasis1(C,Env,H,Env,PostExpansionAlgorithm::Mixing,StatesInfo(1),{1,0},Info,{})
      : TruncateExpandBasis2(C,Env,H,Env,PostExpansionAlgorithm::Mixing,StatesInfo(1),{1,0},Info,{});
   require(Info.ExtraStates() == 0,"zero mixing term adds no states");
   require(norm_frob((Left ? prod(Lambda,C) : prod(C,Lambda))-Original) < 1e-12,
           "zero mixing term preserves the input tensor");
}

void schedule_tests()
{
   // Examples from docs/dmrg-schedules.md, including adjacent z directives
   // and a return to normal growth between two tapers.
   require(StatesList("10*2..40x2z").TaperFactors() == std::vector<double>{1,1,0.5,0},
           "only the extra sweeps at the target taper");
   require(StatesList("100x3z").TaperFactors() == std::vector<double>{2.0/3,1.0/3,0},
           "three-step taper");
   require(StatesList("100z,100z,200,200x2z").TaperFactors() == std::vector<double>{0.5,0,1,0.5,0},
           "independent runs of marked sweeps");

   // The worked example in docs/dmrg-schedules.md. Build a spectrum
   // with 20 dominant weights and vary only the tail and the cutoffs.
   SymmetryList SL("Null:Null");
   QuantumNumber Q(SL);
   StatesInfo States(300);
   PostExpansionRequest Request{30,0,300,100};
   TruncationInfo Info;
   auto count = [&](double r, double d, std::initializer_list<double> Tail)
   {
      States.TruncationCutoff = r;
      States.EigenvalueCutoff = d;
      std::vector<EigenInfo> Spectrum;
      for (int i = 0; i < 20; ++i)
         Spectrum.emplace_back(0.05,0,i,Q);
      for (double Weight : Tail)
         Spectrum.emplace_back(Weight,0,int(Spectrum.size()),Q);
      TruncateFixTruncationErrorRelative(Spectrum.begin(),Spectrum.end(),States,Info);
      require(Info.KeptStates() == 20,"expected 20 retained states");
      return Request.Count(States,Info,false);
   };
   require(count(-1,1e-30,{}) == 410,"exhausted spectrum");
   require(Request.Count(States,Info,true) == 130,"full SVD has no shortfall");
   require(count(1e-6,1e-30,{0}) == 410,"exact zeros leave growth enabled");
   require(count(1e-6,1e-30,{2e-7,2e-7,2e-7,2e-7}) == 30,"total weight goal met");
   require(Request.Count(States,Info,true) == 30,"accuracy goal also suppresses advance growth for full SVD");
   require(count(-1,1e-10,{6e-11}) == 410,"individual cutoff alone permits scheduled growth");
   require(count(1e-12,1e-10,{6e-11}) == 410,"individual cutoff stops before accuracy goal");
   require(count(1e-6,1e-10,{6e-11}) == 30,"both cutoffs met");

   require(count(1e-20,1e-16,{1e-18}) == 410,"unresolved accuracy goal permits growth");
   require(count(2e-18,1e-16,{1e-18}) == 30,"tiny discarded weight meets the accuracy goal");

   // For an unnormalized spectrum the last state weighs exactly one quarter.
   // An accuracy goal met at the count limit still suppresses advance growth.
   std::vector<EigenInfo> Spectrum{{3.0,0,0,Q},{1.0,0,1,Q}};
   States.MaxStates = 1;
   States.EigenvalueCutoff = 0;
   States.TruncationCutoff = 0.25;
   Request.ExpansionTarget = 1;
   TruncateFixTruncationErrorRelative(Spectrum.begin(),Spectrum.end(),States,Info);
   require(Request.Count(States,Info,false) == 30,"accuracy goal met at count limit");
   States.TruncationCutoff = 0.2;
   TruncateFixTruncationErrorRelative(Spectrum.begin(),Spectrum.end(),States,Info);
   require(Request.Count(States,Info,false) == 130,"count limit alone permits advance growth");
}

void basis_truncation_test(bool Left, double Scale)
{
   // The weak singular value is resolved by a direct SVD even though
   // its weight is below machine precision. Only the last is roundoff.
   auto P = null_basis(3);
   VectorBasis V(P.GetSymmetryList()), W(P.GetSymmetryList());
   V.push_back(QuantumNumber(P.GetSymmetryList()),1);
   W.push_back(QuantumNumber(P.GetSymmetryList()),3);
   StateComponent C(P,Left ? W : V,Left ? V : W);
   double const Singular[] = {1.,1e-9,1e-16};
   for (int i = 0; i < 3; ++i)
   {
      LinearAlgebra::Matrix<std::complex<double>> Block(Left ? 3 : 1,Left ? 1 : 3,0.);
      Block(Left ? i : 0,Left ? 0 : i) = Scale*Singular[i];
      C[i](0,0) = Block;
   }
   auto Raw = C;
   if (Left)
   {
      TruncateBasis1(C);
      TruncateBasis1(Raw,StatesInfo());
   }
   else
   {
      TruncateBasis2(C);
      TruncateBasis2(Raw,StatesInfo());
   }
   require((Left ? C.Basis1() : C.Basis2()).total_dimension() == 2,
           "default basis truncation keeps the numerical rank");
   require((Left ? Raw.Basis1() : Raw.Basis2()).total_dimension() == 3,
           "explicit zero cutoffs retain all positive singular values");
}

void truncation_tests()
{
   for (bool Left : {false,true})
      for (double Scale : {1e-9,1.,1e6})
         basis_truncation_test(Left,Scale);

   SymmetryList SL("S:SU(2)");
   QuantumNumber Singlet(SL), Triplet(SL,"1");
   TruncationInfo Info;
   for (double Scale : {1.0, 1e-20, 1e10})
   {
      std::vector<EigenInfo> V{{Scale,0,0,Singlet}, {Scale*1e-18,1,0,Triplet},
                               {Scale*1e-20,0,1,Singlet}, {0,0,2,Singlet}};
      std::forward_list<EigenInfo> F(V.begin(),V.end());
      for (bool Relative : {false,true})
      {
         auto check = [&](int Min, int Max, double Tail, double Threshold, int Rank, double Loss)
         {
            StatesInfo States(Max);
            States.MinStates = Min;
            States.TruncateRelative = Relative;
            States.TruncationCutoff = Tail * (Relative ? 1 : Scale);
            States.EigenvalueCutoff = Threshold * (Relative ? 1 : Scale);
            auto select = [&](auto const& Spectrum)
            {
               auto Cut = TruncateFixTruncationError(Spectrum.begin(),Spectrum.end(),States,Info);
               require(std::distance(Spectrum.begin(),Cut) == Rank && Info.KeptStates() == Rank,
                       "wrong truncation rank");
               require(std::abs(Info.TruncationError()-Loss) <= 1e-13*Loss,
                       "wrong normalized discarded weight");
               require(std::abs(Info.DiscardedWeight()-Scale*Loss) <= 1e-13*Scale*Loss,
                       "wrong absolute discarded weight");
            };
            select(V);
            select(F);
         };
         check(1,4,0,1e-24,3,0);
         check(1,4,0,2e-18,2,1e-20); // the triplet weighs three times its eigenvalue
         check(1,4,2e-18,0,2,1e-20);
         check(1,4,4e-18,0,1,3.01e-18);
         check(1,4,1e-22,0,3,0);
         check(1,1,0,0,1,3.01e-18);
         check(2,4,4e-18,0,2,1e-20);
         check(1,4,-1,-1,4,0);
         check(1,4,0,-1,3,0);
      }
   }

   // Density matrix roundoff must not mask a positive discarded weight.
   std::vector<EigenInfo> Noisy{{1,0,0,Singlet},{1e-18,0,1,Singlet},{-1e-17,0,2,Singlet}};
   TruncateFixTruncationError(Noisy.begin(),Noisy.end(),StatesInfo(1),Info);
   require(Info.TruncationError() == 1e-18,"negative eigenvalue cancelled the loss");

   // A zero spectrum has no relative scale. Only two disabled cutoffs
   // explicitly request its null states beyond the minimum.
   StatesInfo States(2);
   States.TruncateRelative = true;
   States.MinStates = 0;
   States.EigenvalueCutoff = -1;
   std::vector<EigenInfo> Null{{0,0,0,Singlet},{0,0,1,Singlet}};
   TruncateFixTruncationError(Null.begin(),Null.end(),States,Info);
   require(Info.KeptStates() == 0 && Info.TruncationError() == 0,"zero weight budget");
   States.TruncationCutoff = -1;
   TruncateFixTruncationError(Null.begin(),Null.end(),States,Info);
   require(Info.KeptStates() == 2 && Info.TruncationError() == 0,"explicit zero retention");

   // Restoring the triplet must leave the much smaller singlet loss visible.
   VectorBasis Basis(SL);
   Basis.push_back(Singlet,2);
   Basis.push_back(Triplet,1);
   std::list<EigenInfo> Spectrum{{1,0,0,Singlet},{1e-18,1,0,Triplet},{1e-40,0,1,Singlet}};
   auto Kept = TruncateFixEigenDimensions({{Singlet,1}},Basis,0,Spectrum.begin(),Spectrum.end(),Info);
   require(Info.TruncationError() == 3*1e-18,"sector truncation lost the triplet weight");
   Spectrum.pop_front();
   KeepListType Required{Triplet};
   UpdateKeepList(Required,{Singlet},Basis,Kept,Spectrum,Info);
   require(Info.KeptStates() == 2 && Info.TruncationError() == 1e-40,
           "forced retention lost the remaining tail");
}

void growth_tests()
{
   truncation_tests();
   schedule_tests();
   mixing_channel_test();
   for (bool Left : {false,true})
   {
      projected_residual_test(Left,PostExpansionAlgorithm::RSVD);
      projected_residual_test(Left,PostExpansionAlgorithm::Mixing);
      double const CosPiOver8 = std::sqrt(0.5 + std::sqrt(2.)/4.);
      for (double Scale : {1., 1e-4, 1e-10})
         mixing_scale_test(Left,Scale,2.,CosPiOver8);
      // This discarded weight is lost in TotalWeight - KeptWeight.
      mixing_scale_test(Left,1e-9,1e9,CosPiOver8);
      // A nonzero singular value at roundoff must behave like an exact
      // zero. The added vector is then (|1> + |2>)/sqrt(2) at either scale.
      for (double Scale : {1., 1e6})
         mixing_scale_test(Left,Scale*1e-16,1e16,std::sqrt(0.5));
      zero_mixing_test(Left,false);
      zero_mixing_test(Left,true);
      for (auto Algo : {PostExpansionAlgorithm::RSVD,PostExpansionAlgorithm::RangeFinding,PostExpansionAlgorithm::Mixing})
      {
         single_channel_test(Left,Algo);
         // DMRG supplies the current sweep target, subject to the available space.
         growth_test(Left,Algo,3,3,1,4);
         growth_test(Left,Algo,1,1,1,2);
         growth_test(Left,Algo,8,8,1,4);
         growth_test(Left,Algo,3,3,0,1);
         growth_test(Left,Algo,8,2,1,3);
         // TDVP requests just one extra state, even with a loose ceiling.
         growth_test(Left,Algo,StatesInfo::DefaultMaxStates,0,1,2);
         growth_test(Left,Algo,1000,0,1,2);
      }
      growth_test(Left,PostExpansionAlgorithm::NoExpansion,3,3,1,1);
   }
}
}

int main(int argc, char** argv)
{
   try
   {
      if (argc != 2) throw std::runtime_error("Expected oversampling or growth");
      std::string Mode(argv[1]);
      if (Mode == "oversampling") oversampling_tests();
      else if (Mode == "growth") growth_tests();
      else throw std::runtime_error("Unknown expansion test mode");
      std::cout << "PASS " << Checks << " " << Mode << " checks\n";
   }
   catch (std::exception const& Error)
   {
      std::cerr << "FAIL: " << Error.what() << '\n';
      return 1;
   }
}
