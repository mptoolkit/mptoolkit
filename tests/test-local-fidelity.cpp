// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#include "common/randutil.h"
#include "mp-algorithms/eigensolver.h"
#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <string>

int main()
{
   try
   {
      SymmetryList sym("Null:Null");
      QuantumNumber q(sym);
      BasisList site(sym), aux(sym);
      site.push_back(q);
      site.push_back(q);
      aux.push_back(q);
      VectorBasis bond(sym);
      bond.push_back(q,1);
      auto unit = MatrixOperator::make_identity(bond);
      StateComponent env(aux,bond,bond);
      env[0] = unit;

      auto check = [&](std::string const& name, SimpleOperator const& op, StateComponent guess,
                       double step, double expected, double tolerance)
      {
         OperatorComponent h(site,aux,aux);
         h(0,0) = op;
         LocalEigensolver solver;
         solver.EvolveDelta = step;
         solver.MinTol = 1e-16;
         solver.SetInitialFidelity(1,0.);
         solver.Solve(guess,env,h,env);
         if (!(std::abs(solver.LastFidelityLoss()-expected) < tolerance))
            throw std::runtime_error(name+" gave the wrong fidelity loss");
         // The zero initial sample carries weight 1/4 after one update.
         if (!(std::abs(solver.AverageFidelity()-expected/1.25) < tolerance))
            throw std::runtime_error(name+" gave the wrong adaptive average");
         return guess;
      };

      // Lanczos removes the excited component. The exact loss is
      // 1 - 1/sqrt(1+eps^2), which rounds to zero by direct subtraction.
      SimpleOperator excited(site,site);
      excited(1,1) = 1.;
      StateComponent c(site,bond,bond);
      double const eps = 1e-10;
      c[0] = unit;
      c[1] = std::complex<double>(0.,eps)*unit;
      check("Tiny update",excited,c,0.,0.5*eps*eps,1e-25);

      c[0] = std::complex<double>(-3.,4.)*unit;
      c[1] = 12.*unit;
      check("Scaled guess",excited,c,0.,1.-5./13.,1e-13);

      // The explicit evolution branch applies I-H at step one. This
      // produces a known complex phase independently of Lanczos conventions.
      SimpleOperator phase = std::complex<double>(1.,-1.)*SimpleOperator::make_identity(site);
      auto evolved = check("Global phase",phase,c,1.,0.,1e-28);
      if (!(norm_frob(evolved - std::complex<double>(0.,1./13.)*c) < 1e-14))
         throw std::runtime_error("Fidelity measurement changed the returned state");

      StateComponent basis(site,bond,bond);
      basis[0] = unit;
      SimpleOperator flip = SimpleOperator::make_identity(site);
      flip(1,0) = flip(0,1) = 1.;
      check("Orthogonal update",flip,basis,1.,1.,1e-14);

      // A single shift-invert step on a swap matrix gives a zero
      // correction. The local solver must still return a normalized state.
      OperatorComponent h(site,aux,aux);
      flip(0,0) = flip(1,1) = 0.;
      h(0,0) = flip;
      LocalEigensolver solver(LocalEigensolver::Solver::ShiftInvert);
      solver.EvolveDelta = 0.;
      solver.MinTol = 1e-14;
      solver.MaxIter = 1;
      solver.SetInitialFidelity(1,1.);
      StateComponent guess = 2. * basis;
      auto energy = solver.Solve(guess,env,h,env);
      if (!(norm_frob(guess-basis) < 1e-14 && std::abs(energy) < 1e-14 && solver.LastTol() < 0))
         throw std::runtime_error("Invalid state after shift-invert stagnation");

      randutil::seed(41);
      check("Zero guess",excited,StateComponent(site,bond,bond),0.,1.,1e-14);
   }
   catch (std::exception const& e)
   {
      std::cerr << e.what() << '\n';
      return 1;
   }
}
