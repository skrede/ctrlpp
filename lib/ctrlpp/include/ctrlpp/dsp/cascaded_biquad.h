#ifndef HPP_GUARD_CTRLPP_DSP_CASCADED_BIQUAD_H
#define HPP_GUARD_CTRLPP_DSP_CASCADED_BIQUAD_H

#include "ctrlpp/dsp/biquad.h"
#include "ctrlpp/dsp/dsp_types.h"
#include "ctrlpp/dsp/discrete_filter.h"

#include "ctrlpp/dsp/detail/biquad_design.h"
#include "ctrlpp/dsp/detail/biquad_sections.h"

#include "ctrlpp/expected.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace ctrlpp
{

template <typename Scalar, std::size_t N>
    requires(N >= 1)
class cascaded_biquad
{
public:
    using scalar_type = Scalar;

    explicit constexpr cascaded_biquad(std::array<biquad<Scalar>, N> sections)
        : m_sections{sections}
    {
    }

    Scalar process(Scalar x)
    {
        for(auto& s : m_sections)
        {
            x = s.process(x);
        }
        return x;
    }

    void reset()
    {
        for(auto& s : m_sections)
        {
            s.reset();
        }
    }

    void reset(Scalar value)
    {
        for(auto& s : m_sections)
        {
            s.reset(value);
            value *= detail::stored_dc_gain(s.coefficients()).value_or(Scalar{0});
        }
    }

    biquad<Scalar> const& section(std::size_t i) const { return m_sections[i]; }

    biquad<Scalar>& section(std::size_t i) { return m_sections[i]; }

private:
    std::array<biquad<Scalar>, N> m_sections;
};

// Section k is the unit-scale section with g1 = 2 cos(theta_k) = 1 / q_k.
// @cite oppenheim2010dsp -- Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed., 2010, Sec. 7.3 and App. B.1, Eq. (B.3) (analog-prototype Butterworth, bilinear pre-warp)
// @cite bristowjohnson2005 -- Bristow-Johnson, "Cookbook Formulae", 2005 (per-section LPF coefficients)
template <std::size_t Order, typename Scalar>
    requires(Order % 2 == 0 && Order >= 2)
expected<cascaded_biquad<Scalar, Order / 2>, dsp_error> make_butterworth(Scalar cutoff_hz, Scalar sample_hz, Scalar resolution_factor = detail::second_order_resolution_count<Scalar>())
{
    auto const omega = detail::validated_prewarp(cutoff_hz, sample_hz, resolution_factor);
    if(!omega.has_value())
        return unexpected(omega.error());

    std::array<biquad<Scalar>, Order / 2> sections{};
    for(std::size_t k = 0; k < Order / 2; ++k)
    {
        auto const theta = std::numbers::pi_v<Scalar> * static_cast<Scalar>(2 * k + 1) / static_cast<Scalar>(2 * Order);
        auto const section = detail::resolved_coefficients(detail::bilinear_low_pass_section(*omega, Scalar{2} * std::cos(theta), Scalar{1}), resolution_factor);
        if(!section.has_value())
            return unexpected(section.error());
        sections[k] = biquad{*section};
    }
    return cascaded_biquad<Scalar, Order / 2>{sections};
}

namespace detail
{

// An even-order Chebyshev Type I response starts at its ripple trough, so the DC gain is set to 1 / sqrt(1 + eps^2)
// for a 0 dB passband peak.
// @cite oppenheim2010dsp -- Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed., 2010, App. B.2, Eqs. (B.4) and (B.5) (Chebyshev Type I passband normalization)
// @cite bristowjohnson2005 -- Bristow-Johnson, "Cookbook Formulae", 2005
template <typename Scalar, std::size_t N>
void normalize_chebyshev1_dc(std::array<biquad<Scalar>, N>& sections, Scalar eps)
{
    auto dc_gain = Scalar{1};
    for(auto const& s : sections)
    {
        auto const& c = s.coefficients();
        dc_gain *= (c.b0 + c.b1 + c.b2) / (Scalar{1} + c.a1 + c.a2);
    }
    auto const target_dc = Scalar{1} / std::sqrt(Scalar{1} + eps * eps);
    if(std::abs(dc_gain) > biquad_singular_tol(target_dc, Scalar{2} * Scalar{N}))
    {
        auto const correction = target_dc / dc_gain;
        auto const old = sections[N - 1].coefficients();
        sections[N - 1] = biquad{biquad_coeffs<Scalar>{old.b0 * correction, old.b1 * correction, old.b2 * correction, old.a1, old.a2}};
    }
}

// 10^(ripple_db / 10) - 1 through expm1, so a small ripple does not cancel against the 1. A ripple whose factor
// overflows would leave undamped poles and a zero passband gain.
template <typename Scalar>
expected<Scalar, dsp_error> chebyshev1_ripple_factor(Scalar ripple_db)
{
    if(!std::isfinite(ripple_db))
        return unexpected(dsp_error::non_finite_input);
    if(ripple_db <= Scalar{0})
        return unexpected(dsp_error::non_positive_ripple);
    auto const eps = std::sqrt(std::expm1(std::numbers::ln10_v<Scalar> * ripple_db / Scalar{10}));
    if(!std::isfinite(eps))
        return unexpected(dsp_error::non_finite_input);
    return eps;
}

template <typename Scalar, std::size_t N>
bool sections_all_finite(std::array<biquad<Scalar>, N> const& sections)
{
    for(auto const& s : sections)
    {
        if(!coefficients_finite(s.coefficients()))
            return false;
    }
    return true;
}

}

// @cite oppenheim2010dsp -- Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed., 2010, Sec. 7.3 and App. B.2 (Chebyshev Type I IIR design)
template <std::size_t Order, typename Scalar>
    requires(Order % 2 == 0 && Order >= 2)
expected<cascaded_biquad<Scalar, Order / 2>, dsp_error> make_chebyshev1(
        Scalar cutoff_hz, Scalar sample_hz, Scalar ripple_db, Scalar resolution_factor = detail::second_order_resolution_count<Scalar>())
{
    auto const eps = detail::chebyshev1_ripple_factor(ripple_db);
    if(!eps.has_value())
        return unexpected(eps.error());
    auto const omega = detail::validated_prewarp(cutoff_hz, sample_hz, resolution_factor);
    if(!omega.has_value())
        return unexpected(omega.error());
    auto const v = std::asinh(Scalar{1} / *eps) / static_cast<Scalar>(Order);

    // Pole pair k = 0 lies nearest the imaginary axis, so filling from the back runs the cascade from the lowest Q to
    // the highest, as make_butterworth does.
    std::array<biquad<Scalar>, Order / 2> sections{};
    for(std::size_t k = 0; k < Order / 2; ++k)
    {
        auto const section = detail::chebyshev1_section<Scalar, Order>(k, std::sinh(v), std::cosh(v), *omega, resolution_factor);
        if(!section.has_value())
            return unexpected(section.error());
        sections[Order / 2 - 1 - k] = biquad{*section};
    }
    detail::normalize_chebyshev1_dc(sections, *eps);
    if(!detail::sections_all_finite(sections))
        return unexpected(dsp_error::non_finite_input);
    return cascaded_biquad<Scalar, Order / 2>{sections};
}

namespace detail
{

static_assert(discrete_filter<cascaded_biquad<double, 2>>);

}

}

#endif
