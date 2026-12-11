#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_STATE_FIT_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_STATE_FIT_H

#include "ctrlpp/sysid/detail/n4sid_weighting.h"
#include "ctrlpp/sysid/detail/n4sid_projection.h"

#include "ctrlpp/sysid/sysid_types.h"

#include "ctrlpp/types.h"
#include "ctrlpp/expected.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <utility>

namespace ctrlpp::detail
{

// Rows of the LQ factor over its first r1 + r2 + l columns, which span U_f, W_p and Y_(i|i).
template <typename Scalar>
struct n4sid_regressors
{
    Eigen::MatrixX<Scalar> U_f;
    Eigen::MatrixX<Scalar> Z_i;
    Eigen::MatrixX<Scalar> Y_ii;
    Eigen::MatrixX<Scalar> Z_next;
};

// @cite vanoverscheedemoor1996 -- Fig. 6.1 step 4, p. 169 (T_l and T_r in the R factor). Z_i is zero in its last
// l columns, as p. 165 and Fig. 4.8 define it; this departs from the index R_[5:6],[1:5] that Fig. 6.1 prints.
template <typename Scalar>
n4sid_regressors<Scalar> split_regressors(const n4sid_blocks<Scalar>& blocks, Eigen::Index outputs)
{
    auto const& L = blocks.L;
    auto const past = blocks.r1 + blocks.r2;
    auto const cols = past + outputs;

    n4sid_regressors<Scalar> regressors;
    regressors.U_f = Eigen::MatrixX<Scalar>::Zero(blocks.r1, cols);
    regressors.U_f.leftCols(blocks.r1) = L.topLeftCorner(blocks.r1, blocks.r1);
    regressors.Z_i = Eigen::MatrixX<Scalar>::Zero(blocks.r3, cols);
    regressors.Z_i.leftCols(past) = L.block(past, 0, blocks.r3, past);
    regressors.Y_ii = L.block(past, 0, outputs, cols);
    regressors.Z_next = L.block(past + outputs, 0, blocks.r3 - outputs, cols);
    return regressors;
}

template <typename Scalar>
Eigen::MatrixX<Scalar> pseudo_inverse(const Eigen::MatrixX<Scalar>& M)
{
    return Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixX<Scalar>>(M).pseudoInverse();
}

template <typename Scalar>
struct n4sid_subspace
{
    Scalar condition_number;
    Eigen::MatrixX<Scalar> gamma;
    Eigen::VectorX<Scalar> singular_values;
};

// @cite vanoverscheedemoor1996 -- eq. (4.29), p. 108 and Fig. 4.6 step 4, p. 121 (Gamma_i = W1^-1 U1 S1^(1/2))
template <std::size_t NX, typename Scalar>
expected<n4sid_subspace<Scalar>, sysid_error> observability_from_svd(const weighted_projection<Scalar>& weighted)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    Eigen::BDCSVD<Eigen::MatrixX<Scalar>> svd(weighted.matrix, Eigen::ComputeThinU);
    if(svd.info() != Eigen::Success)
        return unexpected(sysid_error::model_not_identified);
    auto const& sv = svd.singularValues();

    Scalar const cond = sv(0) / sv(nx - 1);
    if(!std::isfinite(cond))
        return unexpected(sysid_error::model_not_identified);

    Eigen::MatrixX<Scalar> gamma = weighted.w1_inverse * svd.matrixU().leftCols(nx) * sv.head(nx).cwiseSqrt().asDiagonal();
    return n4sid_subspace<Scalar>{cond, std::move(gamma), sv};
}

// [Q S; S^T R] of Fig. 6.1 step 6, p. 169: the residual of the A and C fit, before Gamma is recomputed.
// output_power is tr(Y_(i|i) Y_(i|i)^T), the output's mean square over the window.
template <typename Scalar, std::size_t NX, std::size_t NY>
struct residual_covariance
{
    Matrix<Scalar, NX, NX> Q;
    Matrix<Scalar, NX, NY> S;
    Matrix<Scalar, NY, NY> R;
    Scalar output_power;
};

template <typename Scalar, std::size_t NX, std::size_t NY>
struct n4sid_state
{
    Matrix<Scalar, NX, NX> A;
    Matrix<Scalar, NY, NX> C;
    residual_covariance<Scalar, NX, NY> covariance;
};

template <std::size_t NX, std::size_t NY, typename Scalar>
residual_covariance<Scalar, NX, NY> split_residual_covariance(const Eigen::MatrixX<Scalar>& residual, const Eigen::MatrixX<Scalar>& Y_ii)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    static constexpr auto ny = static_cast<Eigen::Index>(NY);
    Eigen::MatrixX<Scalar> const covariance = residual * residual.transpose();

    residual_covariance<Scalar, NX, NY> blocks;
    blocks.Q = covariance.topLeftCorner(nx, nx);
    blocks.S = covariance.topRightCorner(nx, ny);
    blocks.R = covariance.bottomRightCorner(ny, ny);
    blocks.output_power = Y_ii.squaredNorm();
    return blocks;
}

// @cite vanoverscheedemoor1996 -- Fig. 4.8 step 5, p. 131 and Fig. 6.1 step 4, p. 169 (A and C as the first n
// columns of S = T_l T_r^+)
template <std::size_t NX, std::size_t NY, typename Scalar>
n4sid_state<Scalar, NX, NY> fit_state_matrices(const n4sid_regressors<Scalar>& regressors, const Eigen::MatrixX<Scalar>& gamma)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    static constexpr auto ny = static_cast<Eigen::Index>(NY);
    Eigen::MatrixX<Scalar> T_l(nx + ny, regressors.Y_ii.cols());
    T_l << pseudo_inverse<Scalar>(gamma.topRows(gamma.rows() - ny)) * regressors.Z_next, regressors.Y_ii;
    Eigen::MatrixX<Scalar> T_r(nx + regressors.U_f.rows(), regressors.U_f.cols());
    T_r << pseudo_inverse(gamma) * regressors.Z_i, regressors.U_f;

    Eigen::MatrixX<Scalar> const S = T_l * pseudo_inverse(T_r);
    Eigen::MatrixX<Scalar> const residual = T_l - S * T_r;

    n4sid_state<Scalar, NX, NY> state;
    state.A = S.topLeftCorner(nx, nx);
    state.C = S.block(nx, 0, ny, nx);
    state.covariance = split_residual_covariance<NX, NY>(residual, regressors.Y_ii);
    return state;
}

template <typename DerivedA, typename DerivedC>
Eigen::MatrixX<typename DerivedA::Scalar> observability_matrix(const Eigen::MatrixBase<DerivedA>& A, const Eigen::MatrixBase<DerivedC>& C, Eigen::Index block_rows)
{
    using Scalar = typename DerivedA::Scalar;

    auto const ny = C.rows();
    Eigen::MatrixX<Scalar> gamma(ny * block_rows, A.cols());
    Eigen::MatrixX<Scalar> CA_k = C;
    for(Eigen::Index k = 0; k < block_rows; ++k)
    {
        gamma.middleRows(k * ny, ny) = CA_k;
        CA_k = (CA_k * A).eval();
    }
    return gamma;
}

}

#endif
