// -*- C++ -*-
//----------------------------------------------------------------------------
// Matrix Product Toolkit http://mptoolkit.qusim.net/
//
// mp-algorithms/finitedmrg.h
//
// Copyright (C) 2004-2024 Ian McCulloch <ian@qusim.net>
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

#if !defined(MPTOOLKIT_MP_ALGORITHMS_FINITEDMRG_H)
#define MPTOOLKIT_MP_ALGORITHMS_FINITEDMRG_H

#include "mp-algorithms/dmrg.h"
#include "wavefunction/finitewavefunctionleft.h"

class FiniteDMRG : public DMRG
{
   public:
      FiniteDMRG(FiniteWavefunctionLeft const& Psi_, BasicTriangularMPO const& Ham_, int Verbose_);

      // Add a fixed reference before the first sweep.
      void AddOrthogonalState(FiniteWavefunctionLeft const& x);
      void AddPenaltyState(FiniteWavefunctionLeft const& x, double Weight);
      LocalDMRGConstraints LocalConstraints(int First, int Last) const override;
      void CheckOverlaps(FiniteWavefunctionLeft const& Result, double Tolerance) const;

      // get the current wavefunction
      FiniteWavefunctionLeft Wavefunction() const;

      virtual void StartSweep();
      virtual void EndSweep();
      void EndIteration() override;

      virtual void ShiftLeft(MatrixOperator const& Lambda);
      virtual void ShiftRight(MatrixOperator const& Lambda);

      virtual void ModifyLeftBasis(MatrixOperator const& U);
      virtual void ModifyRightBasis(MatrixOperator const& U);

      virtual void check_structure() const;

      // The wavefunction from the start of the sweep, projected into the basis of C.
      StateComponent SweepC;

   protected:
      void UpdateLeftOverlaps(int Site, StateComponent const& A);
      void UpdateRightOverlaps(int Site, StateComponent const& A);

   private:
      struct Reference
      {
         FiniteWavefunctionLeft State;
         // Cut i contains <trial|ref> on the left of the centre (i <= Site()),
         // and <trial|ref> with reversed bond indices on the right.
         std::vector<pvalue_handle<MatrixOperator>> Env;

         void UpdateLeft(int i, StateComponent const& A);
         void UpdateRight(int i, StateComponent const& A);
         StateComponent Project(int First, int Last) const;
      };

      struct ReferenceSet
      {
         std::vector<Reference> References;
         // Rows are coefficients of an orthonormal basis of the global reference span.
         LinearAlgebra::Matrix<std::complex<double>> ReferenceBasis;
         void BuildReferenceBasis();
         std::vector<StateComponent> LocalVectors(int First, int Last) const;
         double SubspaceOverlap(LinearAlgebra::Vector<std::complex<double>> const& b) const;
      };

      void AddReference(ReferenceSet& Set, FiniteWavefunctionLeft const& x, char const* Option);
      double CurrentOverlap(ReferenceSet const& Set) const;
      ReferenceSet Orthogonal, Penalty;
      double PenaltyWeight = 0;
};

#endif
