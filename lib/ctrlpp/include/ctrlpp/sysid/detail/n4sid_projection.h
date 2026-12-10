#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_PROJECTION_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_PROJECTION_H

#include "ctrlpp/sysid/detail/subspace_lq.h"

#include <Eigen/Dense>

#include <cmath>
#include <utility>

namespace ctrlpp::detail
{

// The LQ factor of [U_f; U_p; Y_p; Y_f] / sqrt(j), partitioned into row blocks of r1 = m i, r2 = (m + l) i
// and r3 = l i rows.
template <typename Scalar>
struct n4sid_blocks
{
    Eigen::Index r1;
    Eigen::Index r2;
    Eigen::Index r3;
    Eigen::MatrixX<Scalar> L;
};

// @cite vanoverscheedemoor1996 -- Sec. 6.1.1, p. 162 (H scaled by 1/sqrt(j) before the factorization)
template <typename Derived1, typename Derived2>
n4sid_blocks<typename Derived1::Scalar> factor_n4sid_blocks(const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U, Eigen::Index i)
{
    using Scalar = typename Derived1::Scalar;

    auto lq = factor_subspace_lq(Y, U, i);
    lq.L /= std::sqrt(static_cast<Scalar>(lq.j));
    return {lq.r1, lq.r2, lq.r3, std::move(lq.L)};
}

// @cite vanoverscheedemoor1996 -- eq. (4.24), p. 107 (O_i = Y_f /_{U_f} W_p); in the LQ factor of eq. (4.40), p. 113,
// it is L32 L22^+ [L21 L22]
template <typename Scalar>
Eigen::MatrixX<Scalar> oblique_projection(const n4sid_blocks<Scalar>& blocks)
{
    auto const& L = blocks.L;
    auto const L22 = L.block(blocks.r1, blocks.r1, blocks.r2, blocks.r2);
    auto const L32 = L.block(blocks.r1 + blocks.r2, blocks.r1, blocks.r3, blocks.r2);

    // L22 is rank deficient on noise-free records; the minimum-norm solve stands in for its pseudo-inverse.
    Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixX<Scalar>> cod(L22.transpose());
    Eigen::MatrixX<Scalar> const L_p = cod.solve(L32.transpose()).transpose();
    return L_p * L.block(blocks.r1, 0, blocks.r2, blocks.r1 + blocks.r2);
}

}

#endif
