#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_WEIGHTING_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_WEIGHTING_H

#include "ctrlpp/sysid/detail/n4sid_projection.h"

#include "ctrlpp/sysid/sysid_types.h"

#include "ctrlpp/expected.h"

#include <Eigen/Dense>

#include <limits>
#include <utility>

namespace ctrlpp::detail
{

// matrix holds W1 O_i W2 in the coordinates of the LQ factor's orthonormal basis, which keeps its singular
// values and left singular vectors; w1_inverse maps those vectors back to the observability matrix.
template <typename Scalar>
struct weighted_projection
{
    Eigen::MatrixX<Scalar> matrix;
    Eigen::MatrixX<Scalar> w1_inverse;
};

// @cite vanoverscheedemoor1996 -- Table 4.1, p. 112 (W1 = I for the N4SID and MOESP weightings)
template <typename Scalar>
weighted_projection<Scalar> unit_weighted(Eigen::MatrixX<Scalar> matrix)
{
    auto const rows = matrix.rows();
    return {std::move(matrix), Eigen::MatrixX<Scalar>::Identity(rows, rows)};
}

// @cite vanoverscheedemoor1996 -- Sec. 4.3.3, pp. 114-115 (CVA: W1 = (L32 L32' + L33 L33')^(-1/2) applied to L32)
template <typename Scalar>
expected<weighted_projection<Scalar>, sysid_error> cva_weighted(const n4sid_blocks<Scalar>& blocks)
{
    auto const future = blocks.L.block(blocks.r1 + blocks.r2, blocks.r1, blocks.r3, blocks.r2 + blocks.r3);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixX<Scalar>> eig(future * future.transpose());
    auto const& e = eig.eigenvalues();
    // The book states no threshold for W1 to exist; noise-free future outputs leave this product singular.
    if(e(0) <= static_cast<Scalar>(blocks.r3) * std::numeric_limits<Scalar>::epsilon() * e(e.size() - 1))
        return unexpected(sysid_error::weighting_not_invertible);

    auto const& V = eig.eigenvectors();
    Eigen::VectorX<Scalar> const root = e.cwiseSqrt();
    Eigen::MatrixX<Scalar> matrix = V * root.cwiseInverse().asDiagonal() * V.transpose() * future.leftCols(blocks.r2);
    Eigen::MatrixX<Scalar> w1_inverse = V * root.asDiagonal() * V.transpose();
    return weighted_projection<Scalar>{std::move(matrix), std::move(w1_inverse)};
}

}

#endif
