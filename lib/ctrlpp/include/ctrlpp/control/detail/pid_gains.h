#ifndef HPP_GUARD_CTRLPP_CONTROL_DETAIL_PID_GAINS_H
#define HPP_GUARD_CTRLPP_CONTROL_DETAIL_PID_GAINS_H

#include "ctrlpp/control/detail/pid_config_checks.h"

#include "ctrlpp/control/pid_error.h"
#include "ctrlpp/control/pid_config.h"
#include "ctrlpp/control/pid_policies.h"

#include "ctrlpp/types.h"
#include "ctrlpp/expected.h"

#include <cmath>
#include <limits>
#include <cstddef>

namespace ctrlpp::detail
{

template <typename Scalar, std::size_t NY>
struct pid_gains
{
    Vector<Scalar, NY> kp;
    Vector<Scalar, NY> ki;
    Vector<Scalar, NY> kd;
    Vector<Scalar, NY> kb;
    Vector<Scalar, NY> tf;
};

// kb multiplies the saturation error (output units) into the integrator rate (output per time), so it is
// 1/Tt with the tracking time Tt = sqrt(Ti*Td) = sqrt(kd/ki) in parallel gains, or Ti = kp/ki without
// derivative action. A pure-I channel has no tracking time, so create refuses its default.
// @cite astrom2006 -- Astrom & Hagglund, "Advanced PID Control", 2006, Sec. 3.5, p. 80 (Tt = sqrt(Ti*Td))
// @cite visioli2006 -- Visioli, "Practical PID Control", 2006, Sec. 3.3.3, Eq. (3.4), p. 39 (Tt = Ti)
template <typename Scalar, std::size_t NY>
Scalar default_back_calc_gain(const pid_gains<Scalar, NY>& gains, Eigen::Index i)
{
    if(gains.kd[i] != Scalar{0})
        return std::sqrt(gains.ki[i] / gains.kd[i]);
    if(gains.kp[i] != Scalar{0})
        return gains.ki[i] / gains.kp[i];
    return Scalar{0};
}

template <typename Scalar, std::size_t NY, typename... Policies>
Vector<Scalar, NY> back_calc_gains(const pid_config<Scalar, NY, Policies...>& cfg, const pid_gains<Scalar, NY>& gains)
{
    const auto& kb = cfg.template policy<anti_windup<back_calc>>().kb;
    Vector<Scalar, NY> result;
    for(std::size_t i = 0; i < NY; ++i)
    {
        const auto row = static_cast<Eigen::Index>(i);
        result[row] = kb[i] != Scalar{0} ? kb[i] : default_back_calc_gain(gains, row);
    }
    return result;
}

// The default derivative filter time constant is Tf = Td/N, which is kd/(kp*n) in parallel gains.
// @cite astrom2006 -- Astrom & Hagglund, "Advanced PID Control", 2006, Sec. 3.3, p. 73
template <typename Scalar, std::size_t NY, typename... Policies>
Vector<Scalar, NY> derivative_filter_times(const pid_config<Scalar, NY, Policies...>& cfg, const pid_gains<Scalar, NY>& gains)
{
    const auto& filter = cfg.template policy<deriv_filter>();
    Vector<Scalar, NY> result = Vector<Scalar, NY>::Zero();
    for(std::size_t i = 0; i < NY; ++i)
    {
        const auto row = static_cast<Eigen::Index>(i);
        if(gains.kd[row] != Scalar{0})
            result[row] = filter.tf[i] ? *filter.tf[i] : gains.kd[row] / (gains.kp[row] * filter.n[i]);
    }
    return result;
}

template <typename Scalar, std::size_t NY, typename... Policies>
pid_gains<Scalar, NY> compute_pid_gains(const pid_config<Scalar, NY, Policies...>& cfg)
{
    pid_gains<Scalar, NY> gains{cfg.kp, cfg.ki, cfg.kd, Vector<Scalar, NY>::Zero(), Vector<Scalar, NY>::Zero()};
    if constexpr(contains_v<isa_form, Policies...>)
    {
        for(Eigen::Index i = 0; i < static_cast<Eigen::Index>(NY); ++i)
        {
            gains.ki[i] = cfg.kp[i] / cfg.ki[i];
            gains.kd[i] = cfg.kp[i] * cfg.kd[i];
        }
    }
    if constexpr(selects_policy<anti_windup, anti_windup<back_calc>, Policies...>())
        gains.kb = back_calc_gains(cfg, gains);
    if constexpr(contains_v<deriv_filter, Policies...>)
        gains.tf = derivative_filter_times(cfg, gains);
    return gains;
}

template <typename Scalar>
bool zero_or_same_sign(Scalar a, Scalar b)
{
    return a == Scalar{0} || b == Scalar{0} || (a < Scalar{0}) == (b < Scalar{0});
}

// Ti = kp/ki and Td = kd/kp in Tt = sqrt(Ti*Td) are both positive exactly when the nonzero gains share a
// sign, and a pure-I channel has neither. Without integral action the default kb = 0 is the limit of an
// infinite tracking time: there is no integrator to drive.
// @cite astrom2006 -- Astrom & Hagglund, "Advanced PID Control", 2006, Sec. 3.5, p. 80
// @cite visioli2006 -- Visioli, "Practical PID Control", 2006, Sec. 3.3.3, Eq. (3.4), p. 39
template <typename Scalar, std::size_t NY>
bool default_tracking_time_exists(const pid_gains<Scalar, NY>& gains, Eigen::Index i)
{
    const Scalar kp = gains.kp[i];
    const Scalar ki = gains.ki[i];
    const Scalar kd = gains.kd[i];
    if(ki == Scalar{0})
        return true;
    return (kp != Scalar{0} || kd != Scalar{0}) && zero_or_same_sign(ki, kp) && zero_or_same_sign(ki, kd);
}

template <typename Scalar, std::size_t NY, typename... Policies>
bool tracking_times_defined(const pid_config<Scalar, NY, Policies...>& cfg, const pid_gains<Scalar, NY>& gains)
{
    if constexpr(selects_policy<anti_windup, anti_windup<back_calc>, Policies...>())
    {
        const auto& kb = cfg.template policy<anti_windup<back_calc>>().kb;
        for(std::size_t i = 0; i < NY; ++i)
        {
            if(kb[i] == Scalar{0} && !default_tracking_time_exists(gains, static_cast<Eigen::Index>(i)))
                return false;
        }
    }
    return true;
}

template <typename Scalar, std::size_t NY, typename... Policies>
bool derivative_filters_defined(const pid_config<Scalar, NY, Policies...>& cfg, const pid_gains<Scalar, NY>& gains)
{
    if constexpr(contains_v<deriv_filter, Policies...>)
    {
        const auto& filter = cfg.template policy<deriv_filter>();
        for(std::size_t i = 0; i < NY; ++i)
        {
            const auto row = static_cast<Eigen::Index>(i);
            const Scalar kp = gains.kp[row];
            const Scalar kd = gains.kd[row];
            if(kd != Scalar{0} && !filter.tf[i] && (kp == Scalar{0} || filter.n[i] <= Scalar{0} || !zero_or_same_sign(kd, kp)))
                return false;
        }
    }
    return true;
}

// A derived gain that rounds to zero silently removes an action the caller configured. An ISA integral
// time of +infinity is exempt: it is the exact zero that means no integral action.
template <typename Scalar, std::size_t NY, typename... Policies>
bool derived_gains_nonzero(const pid_config<Scalar, NY, Policies...>& cfg, const pid_gains<Scalar, NY>& gains)
{
    if constexpr(contains_v<isa_form, Policies...>)
    {
        const auto kp_zero = (cfg.kp.array() == Scalar{0}).eval();
        if(!(kp_zero || cfg.ki.array() == std::numeric_limits<Scalar>::infinity() || gains.ki.array() != Scalar{0}).all() ||
                !(kp_zero || cfg.kd.array() == Scalar{0} || gains.kd.array() != Scalar{0}).all())
            return false;
    }
    if constexpr(selects_policy<anti_windup, anti_windup<back_calc>, Policies...>())
        return (gains.ki.array() == Scalar{0} || gains.kb.array() != Scalar{0}).all();
    else
        return true;
}

template <typename Scalar, std::size_t NY, typename... Policies>
bool derived_gains_representable(const pid_config<Scalar, NY, Policies...>& cfg, const pid_gains<Scalar, NY>& gains)
{
    if(!gains.kp.allFinite() || !gains.ki.allFinite() || !gains.kd.allFinite() || !gains.kb.allFinite() || !derived_gains_nonzero(cfg, gains))
        return false;
    if constexpr(contains_v<deriv_filter, Policies...>)
    {
        constexpr Scalar inf = std::numeric_limits<Scalar>::infinity();
        return (gains.kd.array() == Scalar{0} || (gains.tf.array() > Scalar{0} && gains.tf.array() != inf)).all();
    }
    else
        return true;
}

template <typename Scalar, std::size_t NY, typename... Policies>
ctrlpp::expected<pid_gains<Scalar, NY>, pid_config_error> derive_pid_gains(const pid_config<Scalar, NY, Policies...>& cfg)
{
    if(auto base = check_base_fields(cfg); !base)
        return ctrlpp::unexpected(base.error());
    if(auto policies = check_policy_fields(cfg); !policies)
        return ctrlpp::unexpected(policies.error());
    auto gains = compute_pid_gains(cfg);
    if(!tracking_times_defined(cfg, gains))
        return ctrlpp::unexpected(pid_config_error::undefined_tracking_time);
    if(!derivative_filters_defined(cfg, gains))
        return ctrlpp::unexpected(pid_config_error::undefined_derivative_filter);
    if(!derived_gains_representable(cfg, gains))
        return ctrlpp::unexpected(pid_config_error::unrepresentable_gain);
    return gains;
}

}

#endif
