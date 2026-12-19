// Copyright (C) 2026 Ian McCulloch <ian@qusim.net>
// Distributed under the GNU General Public License, version 3 or later.

#ifndef MPTOOLKIT_MP_ALGORITHMS_TRIANGULAR_MPO_RESIDUAL_H
#define MPTOOLKIT_MP_ALGORITHMS_TRIANGULAR_MPO_RESIDUAL_H

#include "mpo/basic_finite_mpo.h"
#include "wavefunction/linearwavefunction.h"
#include <optional>

namespace TriangularSolve
{
// Recognize exact products of scalar multiples of the identity. Keep
// their actual factors, even when classification rounds them to unity.
using WideScalar = std::complex<long double>;
std::optional<WideScalar> IdentityFactor(BasicFiniteMPO const& Op);

// Re-evaluate b - P(X - T(X)) for the stored tensors. The source b is
// already projected. Use the same left and right eigenmatrices as in FP64.
MatrixOperator ExtendedResidual(LinearWavefunction const& Cell, QuantumNumber const& QShift,
                                bool Left, MatrixOperator const& Weight, MatrixOperator const& Unit,
                                MatrixOperator const& b, MatrixOperator const& X, WideScalar Factor);
}

#endif
