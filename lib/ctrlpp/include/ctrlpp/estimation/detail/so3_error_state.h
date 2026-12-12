#ifndef HPP_GUARD_CTRLPP_ESTIMATION_DETAIL_SO3_ERROR_STATE_H
#define HPP_GUARD_CTRLPP_ESTIMATION_DETAIL_SO3_ERROR_STATE_H

#include "ctrlpp/types.h"

#include "ctrlpp/lie/so3.h"

#include "ctrlpp/detail/covariance_ops.h"

#include <Eigen/Core>

#include <cmath>
#include <limits>

namespace ctrlpp::detail
{

// (1 - cos t) / t^2 is formed as (sin(t / 2) / (t / 2))^2 / 2, free of cancellation. (t - sin t) / t^3
// cancels, but it multiplies [phi]^2, of size t^2, so its error reaches J_r at the level of eps; below
// t^2 = eps both coefficients take their Taylor limits.
// @cite sola2021 -- Sola, Deray & Atchuthan, "A micro Lie theory for state estimation in robotics", arXiv:1812.01537v9, 2021, App. B, Eq. 143
template <typename Scalar>
Matrix<Scalar, 3, 3> so3_right_jacobian(const Vector<Scalar, 3>& phi)
{
    const Scalar t = phi.norm();
    const Matrix<Scalar, 3, 3> K = so3::skew(phi);
    if(t * t < std::numeric_limits<Scalar>::epsilon())
        return Matrix<Scalar, 3, 3>::Identity() - K / Scalar{2} + K * K / Scalar{6};
    const Scalar half_sinc = std::sin(t / Scalar{2}) / (t / Scalar{2});
    const Scalar a = half_sinc * half_sinc / Scalar{2};
    const Scalar b = (t - std::sin(t)) / (t * t * t);
    return Matrix<Scalar, 3, 3>::Identity() - a * K + b * K * K;
}

// The error is right multiplicative, q = q_nominal * exp(delta), so after a correction delta_hat the error
// about the corrected nominal is log(exp(delta_hat)^-1 exp(delta)), whose Jacobian at delta = delta_hat is
// J_r(delta_hat). The attitude block leads the error state.
template <typename Scalar, int NE>
Eigen::Matrix<Scalar, NE, NE> reset_error_covariance(const Eigen::Matrix<Scalar, NE, NE>& P, const Vector<Scalar, 3>& delta_hat)
{
    Eigen::Matrix<Scalar, NE, NE> G = Eigen::Matrix<Scalar, NE, NE>::Identity();
    G.template block<3, 3>(0, 0) = so3_right_jacobian(delta_hat);
    return symmetrize((G * P * G.transpose()).eval());
}

}

#endif
