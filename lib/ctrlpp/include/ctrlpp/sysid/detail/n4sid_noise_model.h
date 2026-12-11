#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_NOISE_MODEL_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_N4SID_NOISE_MODEL_H

#include "ctrlpp/sysid/detail/n4sid_state_fit.h"

#include "ctrlpp/sysid/sysid_result.h"

#include "ctrlpp/control/dare.h"

#include "ctrlpp/types.h"

#include <Eigen/Dense>

#include <cmath>
#include <limits>
#include <cstddef>
#include <optional>

namespace ctrlpp::detail
{

// On a noise-free record every entry of R is rounding, so R is judged against the output's mean square rather than
// its own scale.
template <typename Scalar, std::size_t NX, std::size_t NY>
bool output_covariance_singular(const residual_covariance<Scalar, NX, NY>& cov)
{
    if(!cov.R.allFinite() || !std::isfinite(cov.output_power))
        return true;
    Eigen::SelfAdjointEigenSolver<Matrix<Scalar, NY, NY>> eigen(cov.R, Eigen::EigenvaluesOnly);
    auto const tolerance = static_cast<Scalar>(NY) * std::numeric_limits<Scalar>::epsilon() * cov.output_power;
    return eigen.info() != Eigen::Success || !(eigen.eigenvalues()(0) > tolerance);
}

// @cite vanoverscheedemoor1996 -- Sec. 3.1.2, eqs. (3.5)-(3.11), pp. 60-63 (forward innovation model) and Fig. 4.8
// step 7, p. 131 (K and the innovation covariance from Q, S and R)
// The filter Riccati equation is the dual control one, dare(A^T, C^T, Q, R, S); its solution is Sigma - P, the
// state-error covariance, and its gain is K^T.
template <typename Scalar, std::size_t NX, std::size_t NY>
std::optional<innovation_model<Scalar, NX, NY>> identify_noise_model(const Matrix<Scalar, NX, NX>& A, const Matrix<Scalar, NY, NX>& C, const residual_covariance<Scalar, NX, NY>& cov)
{
    if(output_covariance_singular(cov))
        return std::nullopt;
    Matrix<Scalar, NX, NX> const At = A.transpose();
    Matrix<Scalar, NX, NY> const Ct = C.transpose();
    auto const filter = dare<Scalar, NX, NY>(At, Ct, cov.Q, cov.R, cov.S);
    if(!filter)
        return std::nullopt;

    Matrix<Scalar, NY, NY> const innovation = C * filter->P * Ct + cov.R;
    innovation_model<Scalar, NX, NY> model;
    model.K = filter->K.transpose();
    model.innovation_covariance = (innovation + innovation.transpose()) / Scalar{2};
    if(!model.K.allFinite() || !model.innovation_covariance.allFinite())
        return std::nullopt;
    return model;
}

}

#endif
