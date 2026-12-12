#ifndef HPP_GUARD_CTRLPP_CONTROL_DETAIL_LQR_CONTINUOUS_H
#define HPP_GUARD_CTRLPP_CONTROL_DETAIL_LQR_CONTINUOUS_H

#include "ctrlpp/control/detail/care_hamiltonian.h"

#include "ctrlpp/detail/psd_acceptance.h"

#include "ctrlpp/control/care_types.h"

#include "ctrlpp/expected.h"

#include <Eigen/Dense>

#include <cstddef>

namespace ctrlpp::detail
{

// R takes the Hamiltonian build's rank test, and a gain also needs R positive definite: the Popov function tends to
// R at high frequency, so otherwise the cost is unbounded below, although care still solves the equation. An R just
// above the reciprocal-pivot threshold gives a large R^{-1}, and B R^{-1} B^T can still overflow.
template <typename Scalar, std::size_t NX, std::size_t NU>
ctrlpp::expected<Eigen::Matrix<Scalar, 2 * int(NX), 2 * int(NX)>, care_error> lqr_continuous_hamiltonian(const Eigen::Matrix<Scalar, int(NX), int(NX)>& A,
        const Eigen::Matrix<Scalar, int(NX), int(NU)>& B, const Eigen::Matrix<Scalar, int(NX), int(NX)>& Q_scaled, const Eigen::Matrix<Scalar, int(NU), int(NU)>& R_scaled,
        Eigen::Matrix<Scalar, int(NU), int(NU)>& R_inv)
{
    constexpr int nx = static_cast<int>(NX);

    const auto qr_R = factor_care_r<Scalar, NU>(R_scaled);
    if(!qr_R)
        return ctrlpp::unexpected(qr_R.error());
    if(!symmetric_part_positive_definite<Scalar, int(NU)>(R_scaled))
        return ctrlpp::unexpected(care_error::non_positive_definite_r);
    R_inv = qr_R->solve(Eigen::Matrix<Scalar, int(NU), int(NU)>::Identity());

    Eigen::Matrix<Scalar, 2 * nx, 2 * nx> H;
    H.template block<nx, nx>(0, 0) = A;
    H.template block<nx, nx>(0, nx) = -B * R_inv * B.transpose();
    H.template block<nx, nx>(nx, 0) = -Q_scaled;
    H.template block<nx, nx>(nx, nx) = -A.transpose();
    if(!H.allFinite())
        return ctrlpp::unexpected(care_error::non_finite_input);
    return H;
}

}

#endif
