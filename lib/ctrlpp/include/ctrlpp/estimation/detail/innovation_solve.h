#ifndef HPP_GUARD_CTRLPP_ESTIMATION_DETAIL_INNOVATION_SOLVE_H
#define HPP_GUARD_CTRLPP_ESTIMATION_DETAIL_INNOVATION_SOLVE_H

#include "ctrlpp/detail/covariance_ops.h"

#include <Eigen/QR>
#include <Eigen/Core>

namespace ctrlpp::detail
{

template <typename Scalar, int NC, int NY>
struct gain_and_nis_result
{
    Eigen::Matrix<Scalar, NC, NY> gain;
    Scalar nis;
};

// One factorization serves the gain, from S^T K^T = B, and the NIS, whose quadratic form is the same for S
// and S^T.
template <typename Factorization, typename Scalar, int NY, int NC>
gain_and_nis_result<Scalar, NC, NY> factored_gain_and_nis(const Factorization& factorization, const Eigen::Matrix<Scalar, NY, NC>& B, const Eigen::Matrix<Scalar, NY, 1>& innovation)
{
    const Eigen::Matrix<Scalar, NY, NC> KT = factorization.solve(B);
    return {KT.transpose(), innovation.dot(factorization.solve(innovation))};
}

template <typename Scalar, int NC>
gain_and_nis_result<Scalar, NC, 1> one_output_gain_and_nis(Scalar s, const Eigen::Matrix<Scalar, 1, NC>& B, const Eigen::Matrix<Scalar, 1, 1>& innovation)
{
    return {one_output_gain_transpose(s, B).transpose(), innovation(0) * one_output_gain_transpose(s, innovation)(0)};
}

template <typename Scalar, int NY, int NC>
gain_and_nis_result<Scalar, NC, NY> gain_and_nis(const Eigen::Matrix<Scalar, NY, NY>& S, const Eigen::Matrix<Scalar, NY, NC>& B, const Eigen::Matrix<Scalar, NY, 1>& innovation)
{
    if constexpr(NY == 1)
        return one_output_gain_and_nis(S(0, 0), B, innovation);
    else
        return factored_gain_and_nis(S.transpose().colPivHouseholderQr(), B, innovation);
}

}

#endif
