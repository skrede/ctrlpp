#ifndef HPP_GUARD_CTRLPP_CONTROL_MRAC_CONFIG_H
#define HPP_GUARD_CTRLPP_CONTROL_MRAC_CONFIG_H

#include "ctrlpp/control/mrac_policies.h"

#include "ctrlpp/types.h"

#include "ctrlpp/util/concepts.h"

#include "ctrlpp/detail/covariance_ops.h"
#include "ctrlpp/detail/psd_acceptance.h"

#include "ctrlpp/model/state_space.h"

#include <cmath>
#include <cstddef>
#include <optional>
#include <type_traits>

namespace ctrlpp
{

// Listed in the order create tests them.
enum class mrac_error
{
    non_finite_reference_model,
    invalid_adaptation_gain,
    non_finite_input_sign,
    non_finite_initial_value,
    invalid_error_weight,
    invalid_robustification,
};

namespace detail
{

template <typename R, typename Scalar>
struct robustification_config_of
{
    using type = typename R::config;
};

template <typename R, typename Scalar>
    requires requires { typename R::template config<Scalar>; }
struct robustification_config_of<R, Scalar>
{
    using type = typename R::template config<Scalar>;
};

template <typename R, typename Scalar>
using robustification_config_t = typename robustification_config_of<R, Scalar>::type;

}

template <ctrlpp_floating_scalar Scalar, std::size_t NX, std::size_t NU, typename Robustification = no_robustification>
struct mrac_config
{
    static_assert(NX > 0, "State dimension NX must be positive");
    static_assert(NU > 0, "Input dimension NU must be positive");
    discrete_state_space<Scalar, NX, NU, NX> reference_model{};
    Matrix<Scalar, NX, NX> gamma_x = Matrix<Scalar, NX, NX>::Zero();
    Matrix<Scalar, NU, NU> gamma_r = Matrix<Scalar, NU, NU>::Zero();
    Matrix<Scalar, NU, NU> sign_b = Matrix<Scalar, NU, NU>::Identity();
    Matrix<Scalar, NU, NX> theta_x_0 = Matrix<Scalar, NU, NX>::Zero();
    Matrix<Scalar, NU, NU> theta_r_0 = Matrix<Scalar, NU, NU>::Zero();
    Vector<Scalar, NX> x_model_0 = Vector<Scalar, NX>::Zero();
    Matrix<Scalar, NX, NX> W = Matrix<Scalar, NX, NX>::Identity();
    detail::robustification_config_t<Robustification, Scalar> robustification{};
};

namespace detail
{

// Sigma-modification scales the parameters by 1 - sigma each cycle, which leaks without reversing their sign only
// for sigma in [0, 1].
template <typename Robustification, typename Scalar>
bool robustification_valid(const robustification_config_t<Robustification, Scalar>& r)
{
    if constexpr(std::is_same_v<Robustification, sigma_modification>)
        return r.sigma >= Scalar{0} && r.sigma <= Scalar{1};
    else if constexpr(std::is_same_v<Robustification, e_modification>)
        return r.delta >= Scalar{0} && std::isfinite(r.delta);
    else if constexpr(std::is_same_v<Robustification, dead_zone>)
        return r.threshold >= Scalar{0} && std::isfinite(r.threshold);
    else
        return true;
}

// The adaptation gains and the error weight enter as Lyapunov weights, so each must be symmetric positive
// semi-definite. Their rounding drift is symmetrized in place, which is why the configuration is taken by reference.
template <typename Scalar, std::size_t NX, std::size_t NU, typename Robustification>
std::optional<mrac_error> refused_mrac_config(mrac_config<Scalar, NX, NU, Robustification>& cfg)
{
    constexpr bool weighs_error = std::is_same_v<Robustification, dead_zone> || std::is_same_v<Robustification, e_modification>;
    if(!cfg.reference_model.A.allFinite() || !cfg.reference_model.B.allFinite())
        return mrac_error::non_finite_reference_model;
    if(!symmetrize_within_drift(cfg.gamma_x) || !psd_within_rounding(cfg.gamma_x) || !symmetrize_within_drift(cfg.gamma_r) || !psd_within_rounding(cfg.gamma_r))
        return mrac_error::invalid_adaptation_gain;
    if(!cfg.sign_b.allFinite())
        return mrac_error::non_finite_input_sign;
    if(!cfg.theta_x_0.allFinite() || !cfg.theta_r_0.allFinite() || !cfg.x_model_0.allFinite())
        return mrac_error::non_finite_initial_value;
    if(weighs_error && (!symmetrize_within_drift(cfg.W) || !psd_within_rounding(cfg.W)))
        return mrac_error::invalid_error_weight;
    if(!robustification_valid<Robustification, Scalar>(cfg.robustification))
        return mrac_error::invalid_robustification;
    return std::nullopt;
}

}

}

#endif
