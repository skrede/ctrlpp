#include "ctrlpp/trajectory/cubic_path.h"
#include "ctrlpp/trajectory/septic_path.h"
#include "ctrlpp/trajectory/quintic_path.h"
#include "ctrlpp/trajectory/time_scaling.h"
#include "ctrlpp/trajectory/smoothing_spline.h"
#include "ctrlpp/trajectory/double_s_trajectory.h"
#include "ctrlpp/trajectory/trapezoidal_trajectory.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <vector>

using Catch::Matchers::WithinAbs;

// The figures are those printed in Biagiotti and Melchiorri, "Trajectory Planning for Automatic Machines and Robots",
// 2008. The book rounds some and truncates others, so each is matched to one unit in its last printed digit.

namespace
{

using trap_t = ctrlpp::trapezoidal_trajectory<double>;
using ds_t = ctrlpp::double_s_trajectory<double>;

trap_t trapezoid(trap_t::config const& cfg)
{
    auto created = trap_t::create(cfg);
    REQUIRE(created.has_value());
    return *created;
}

ds_t double_s(ds_t::config const& cfg)
{
    auto created = ds_t::create(cfg);
    REQUIRE(created.has_value());
    return *created;
}

struct double_s_times
{
    double T_a, T_v, T_d, T_j1, T_j2;
};

double_s_times times_of(ds_t const& profile)
{
    auto const d = profile.phase_durations();
    return {d[0] + d[1] + d[2], d[3], d[4] + d[5] + d[6], d[0], d[4]};
}

}

// Sec. 3.2.7, Example 3.6, p.72: a preassigned duration T = 5 with a_max = 10, and with an a_max below the bound of
// eq. (3.15), which the book raises to a_lim.
TEST_CASE("published: trapezoid with preassigned duration, Example 3.6", "[trajectory][published]")
{
    auto profile = trapezoid({.q0 = 0.0, .q1 = 30.0, .v_max = 100.0, .a_max = 10.0, .v0 = 5.0, .v1 = 2.0});
    REQUIRE(profile.rescale_to(5.0).has_value());
    auto const phases = profile.phase_durations();
    CHECK_THAT(phases[0], WithinAbs(0.119, 1e-3));
    CHECK_THAT(phases[2], WithinAbs(0.419, 1e-3));

    double const h = 30.0, T = 5.0, v0 = 5.0, v1 = 2.0;
    double const a_lim = (2.0 * h - T * (v0 + v1) + std::sqrt(4.0 * h * h - 4.0 * h * (v0 + v1) * T + 2.0 * (v0 * v0 + v1 * v1) * T * T)) / (T * T);
    CHECK_THAT(a_lim, WithinAbs(2.1662, 1e-4));

    auto const at_limit = trapezoid({.q0 = 0.0, .q1 = 30.0, .v_max = 100.0, .a_max = a_lim, .v0 = v0, .v1 = v1});
    auto const limit_phases = at_limit.phase_durations();
    CHECK(at_limit.is_triangular());
    CHECK_THAT(at_limit.duration(), WithinAbs(5.0, 1e-12));
    CHECK_THAT(limit_phases[0], WithinAbs(1.8075, 1e-4));
    CHECK_THAT(limit_phases[2], WithinAbs(3.1925, 1e-4));
}

// Sec. 3.2.7, Example 3.7, p.74: case a) reaches v_max = 10, case b) peaks at v_lim = 17.7 below v_max = 20.
TEST_CASE("published: trapezoid with nonzero boundary velocities, Example 3.7", "[trajectory][published]")
{
    auto const cruising = trapezoid({.q0 = 0.0, .q1 = 30.0, .v_max = 10.0, .a_max = 10.0, .v0 = 5.0, .v1 = 2.0});
    auto const a = cruising.phase_durations();
    CHECK_FALSE(cruising.is_triangular());
    CHECK_THAT(a[0], WithinAbs(0.5, 1e-1));
    CHECK_THAT(a[2], WithinAbs(0.8, 1e-1));
    CHECK_THAT(cruising.duration(), WithinAbs(3.44, 1e-2));

    auto const peaking = trapezoid({.q0 = 0.0, .q1 = 30.0, .v_max = 20.0, .a_max = 10.0, .v0 = 5.0, .v1 = 2.0});
    auto const b = peaking.phase_durations();
    CHECK(peaking.is_triangular());
    CHECK_THAT(peaking.peak_velocity(), WithinAbs(17.7, 1e-1));
    CHECK_THAT(b[0], WithinAbs(1.27, 1e-2));
    CHECK_THAT(b[2], WithinAbs(1.57, 1e-2));
    CHECK_THAT(peaking.duration(), WithinAbs(2.84, 1e-2));
}

// Sec. 3.4, Example 3.9, p.82: a double S with a cruise phase.
TEST_CASE("published: double S with a cruise phase, Example 3.9", "[trajectory][published]")
{
    auto const t = times_of(double_s({.q0 = 0.0, .q1 = 10.0, .v_max = 5.0, .a_max = 10.0, .j_max = 30.0, .v0 = 1.0, .v1 = 0.0}));
    CHECK_THAT(t.T_a, WithinAbs(0.7333, 1e-4));
    CHECK_THAT(t.T_v, WithinAbs(1.1433, 1e-4));
    CHECK_THAT(t.T_d, WithinAbs(0.8333, 1e-4));
    CHECK_THAT(t.T_j1, WithinAbs(0.3333, 1e-4));
    CHECK_THAT(t.T_j2, WithinAbs(0.3333, 1e-4));
}

// Sec. 3.4, Example 3.10, p.83: a double S without a cruise phase that reaches a_max in both ramps.
TEST_CASE("published: double S without a cruise phase, Example 3.10", "[trajectory][published]")
{
    auto const profile = double_s({.q0 = 0.0, .q1 = 10.0, .v_max = 10.0, .a_max = 10.0, .j_max = 30.0, .v0 = 1.0, .v1 = 0.0});
    auto const t = times_of(profile);
    CHECK_THAT(t.T_a, WithinAbs(1.0747, 1e-4));
    CHECK(t.T_v == 0.0);
    CHECK_THAT(t.T_d, WithinAbs(1.1747, 1e-4));
    CHECK_THAT(t.T_j1, WithinAbs(0.3333, 1e-4));
    CHECK_THAT(t.T_j2, WithinAbs(0.3333, 1e-4));
    CHECK_THAT(profile.peak_velocity(), WithinAbs(8.4136, 1e-4));
}

// Sec. 3.4.2, Example 3.13, p.93: rest to rest, reaching neither v_max nor a_max. The book's v_lim = 8.6329 and
// a_lim = 6.9641 repeat Example 3.11; its own T_j = 0.5503 gives v_lim = j T_j (T_a - T_j) = 9.0856.
TEST_CASE("published: rest-to-rest double S below both limits, Example 3.13", "[trajectory][published]")
{
    auto const profile = double_s({.q0 = 0.0, .q1 = 10.0, .v_max = 10.0, .a_max = 20.0, .j_max = 30.0});
    auto const t = times_of(profile);
    CHECK_THAT(t.T_j1, WithinAbs(0.5503, 1e-4));
    CHECK_THAT(t.T_a, WithinAbs(1.1006, 1e-4));
    CHECK(t.T_v == 0.0);
    CHECK_THAT(profile.peak_velocity(), WithinAbs(30.0 * t.T_j1 * (t.T_a - t.T_j1), 1e-12));
}

// Sec. 5.2.1, Table 5.1, p.235: h = 40 with a velocity limit of 30 and an acceleration limit of 80. Each column is
// isolated by making the other limits nonbinding.
TEST_CASE("published: minimum polynomial durations, Table 5.1", "[trajectory][published]")
{
    constexpr double h = 40.0, free = 1e12;
    struct row
    {
        std::array<double, 3> peaks;
        double T_vel, T_acc;
    };
    for(auto const& r : {row{ctrlpp::cubic_path_peak_derivatives<double>(), 2.0000, 1.7321}, row{ctrlpp::quintic_path_peak_derivatives<double>(), 2.5000, 1.6990},
                row{ctrlpp::septic_path_peak_derivatives<double>(), 2.9167, 1.9382}})
    {
        CHECK_THAT(ctrlpp::compute_min_duration(h, r.peaks, 30.0, free, free), WithinAbs(r.T_vel, 1e-4));
        CHECK_THAT(ctrlpp::compute_min_duration(h, r.peaks, free, 80.0, free), WithinAbs(r.T_acc, 1e-4));
    }
}

// Sec. 4.4.5, eq. (4.29), p.181, on the data of Example 4.10, p.182. The book prints no numbers, so the reference is
// scipy 1.18.1's make_smoothing_spline, which minimizes sum (q - s)^2 + lam integral s''^2, at lam = (1 - mu) / mu.
TEST_CASE("published: smoothing spline on the Example 4.10 data", "[trajectory][published]")
{
    std::vector<double> const times{0.0, 5.0, 7.0, 8.0, 10.0, 15.0, 18.0};
    std::vector<double> const positions{3.0, -2.0, -5.0, 0.0, 6.0, 12.0, 8.0};
    struct reference
    {
        double mu;
        std::array<double, 7> s;
    };
    for(auto const& ref : {reference{0.3, {2.8025952825941, -2.88418398870745, -2.28479109481013, -0.385677935734623, 4.8827024320344, 11.3251795701618, 8.54417573446187}},
                reference{0.6, {2.98886994187644, -2.75219198120632, -3.07677034683708, -0.732196141566017, 5.58222353085908, 11.8291612619672, 8.16090373490666}}})
    {
        auto const spline = ctrlpp::smoothing_spline<double>::create({.times = times, .positions = positions, .mu = ref.mu});
        REQUIRE(spline.has_value());
        for(std::size_t k = 0; k < times.size(); ++k)
        {
            CAPTURE(ref.mu, k);
            CHECK_THAT(spline->evaluate(times[k]).position[0], WithinAbs(ref.s[k], 1e-11));
        }
    }
}
