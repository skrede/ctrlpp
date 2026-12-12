#ifndef HPP_GUARD_CTRLPP_CONTROL_L1_CONFIG_H
#define HPP_GUARD_CTRLPP_CONTROL_L1_CONFIG_H

#include "ctrlpp/types.h"
#include "ctrlpp/expected.h"

#include "ctrlpp/util/concepts.h"

#include "ctrlpp/detail/covariance_ops.h"
#include "ctrlpp/detail/psd_acceptance.h"

#include "ctrlpp/model/state_space.h"

#include <limits>
#include <cstddef>
#include <optional>

namespace ctrlpp
{

enum class l1_error
{
    singular_predictor,
    singular_dc_gain,
    non_finite_gain,
    invalid_filter_config,
    invalid_parameter_bounds,
    invalid_initial_estimate,
    invalid_adaptation_gain,
    non_finite_initial_state,
    non_finite_predictor_model,
};

// Listed in the order l1_controller::evaluate tests them, which follows the controller's data flow, so the cause named
// is the most upstream one.
enum class l1_step_error
{
    non_finite_predictor_state,
    non_finite_adaptation,
    non_finite_state,
    non_finite_reference,
    non_finite_result,
};

// Declared in severity order: the controller only ever raises its status, so a lesser fault cannot mask a greater one.
enum class l1_health
{
    ok,
    projection_clamped_non_finite,
    non_finite_carried_state,
};

template <ctrlpp_floating_scalar Scalar, std::size_t NX, std::size_t NU>
struct l1_config
{
    static_assert(NX > 0, "State dimension NX must be positive");
    static_assert(NU > 0, "Input dimension NU must be positive");
    discrete_state_space<Scalar, NX, NU, NX> predictor_model{};
    Matrix<Scalar, NU, NU> gamma = Matrix<Scalar, NU, NU>::Identity();
    Vector<Scalar, NU> theta_min = Vector<Scalar, NU>::Constant(-std::numeric_limits<Scalar>::infinity());
    Vector<Scalar, NU> theta_max = Vector<Scalar, NU>::Constant(std::numeric_limits<Scalar>::infinity());
    Vector<Scalar, NX> x_hat_0 = Vector<Scalar, NX>::Zero();
    Vector<Scalar, NU> sigma_hat_0 = Vector<Scalar, NU>::Zero();
};

namespace detail
{

// Every comparison with a NaN is false, so these three tests refuse a NaN bound as well.
template <ctrlpp_floating_scalar Scalar, std::size_t NX, std::size_t NU>
bool valid_theta_bounds(const l1_config<Scalar, NX, NU>& cfg)
{
    constexpr Scalar inf = std::numeric_limits<Scalar>::infinity();
    const auto lo = cfg.theta_min.array();
    const auto hi = cfg.theta_max.array();
    return (lo <= hi).all() && (lo < inf).all() && (hi > -inf).all();
}

// The adaptation gain is a Lyapunov weight, so it must be symmetric positive semi-definite. Its rounding drift is
// symmetrized in place, which is why the configuration is taken by reference.
template <ctrlpp_floating_scalar Scalar, std::size_t NX, std::size_t NU>
std::optional<l1_error> refused_l1_config(l1_config<Scalar, NX, NU>& cfg)
{
    if(!valid_theta_bounds(cfg))
        return l1_error::invalid_parameter_bounds;
    if(!cfg.sigma_hat_0.allFinite() || !(cfg.sigma_hat_0.array() >= cfg.theta_min.array() && cfg.sigma_hat_0.array() <= cfg.theta_max.array()).all())
        return l1_error::invalid_initial_estimate;
    if(!symmetrize_within_drift(cfg.gamma) || !psd_within_rounding(cfg.gamma))
        return l1_error::invalid_adaptation_gain;
    if(!cfg.x_hat_0.allFinite())
        return l1_error::non_finite_initial_state;
    if(!cfg.predictor_model.A.allFinite() || !cfg.predictor_model.B.allFinite())
        return l1_error::non_finite_predictor_model;
    return std::nullopt;
}

// K_r inverts the predictor DC gain (I - A_m)^{-1} B, so the steady state tracks the reference.
template <ctrlpp_floating_scalar Scalar, std::size_t NX, std::size_t NU>
expected<Matrix<Scalar, NU, NU>, l1_error> l1_feedforward_gain(const l1_config<Scalar, NX, NU>& cfg)
{
    auto i_minus_a = (Matrix<Scalar, NX, NX>::Identity() - cfg.predictor_model.A).eval();
    auto lu_ima = i_minus_a.fullPivLu();
    if(!lu_ima.isInvertible())
        return unexpected(l1_error::singular_predictor);
    Matrix<Scalar, NX, NU> dc_gain = lu_ima.solve(cfg.predictor_model.B);
    auto lu_dc = dc_gain.fullPivLu();
    if(!lu_dc.isInvertible() || !dc_gain.allFinite())
        return unexpected(l1_error::singular_dc_gain);
    Matrix<Scalar, NU, NU> k_r = lu_dc.solve(Matrix<Scalar, NU, NU>::Identity());
    if(!k_r.allFinite())
        return unexpected(l1_error::non_finite_gain);
    return k_r;
}

}

}

#endif
