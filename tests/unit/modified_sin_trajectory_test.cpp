/// @brief Tests for modified sinusoidal velocity profile.
///
/// Verifies the three-region modified sinusoidal profile from B&M Sec 3.8.
/// The profile uses a sinusoidal middle region with cycloidal start/end
/// transitions, producing very smooth acceleration with minimal harmonics.
///
/// @cite biagiotti2008 -- Sec. 3.8, p.124-127

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "hardening_helpers.h"

#include "ctrlpp/trajectory/modified_sin_trajectory.h"
#include "ctrlpp/trajectory/trajectory_segment.h"

#include <cmath>
#include <limits>
#include <cstdint>
#include <numbers>

using Catch::Matchers::WithinAbs;

TEST_CASE("Modified sinusoidal: endpoint accuracy", "[trajectory][modified_sin]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_sin_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(2.0);

    CHECK_THAT(p0.position[0], WithinAbs(0.0, 1e-12));
    CHECK_THAT(pT.position[0], WithinAbs(10.0, 1e-12));
}

TEST_CASE("Modified sinusoidal: symmetry about T/2", "[trajectory][modified_sin]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_sin_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    auto const mid = traj.evaluate(1.0);

    CHECK_THAT(mid.position[0], WithinAbs(5.0, 1e-12));
}

TEST_CASE("Modified sinusoidal: zero endpoint velocities", "[trajectory][modified_sin]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_sin_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(2.0);

    CHECK_THAT(p0.velocity[0], WithinAbs(0.0, 1e-12));
    CHECK_THAT(pT.velocity[0], WithinAbs(0.0, 1e-12));
}

TEST_CASE("Modified sinusoidal: peak velocity ~= 1.76*h/T", "[trajectory][modified_sin]")
{
    // B&M Sec 3.8: max velocity = 4*pi*h / ((pi+4)*T) ~= 1.7596*h/T
    // h=10, T=2 -> max_vel ~= 8.798
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_sin_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    constexpr double pi = 3.14159265358979323846;
    double const expected_peak_vel = 4.0 * pi * 10.0 / ((pi + 4.0) * 2.0);

    CHECK_THAT(traj.peak_velocity(), WithinAbs(expected_peak_vel, 1e-10));

    // At T/2, velocity should be at its peak
    auto const mid = traj.evaluate(1.0);
    CHECK_THAT(mid.velocity[0], WithinAbs(expected_peak_vel, 1e-10));
}

TEST_CASE("Modified sinusoidal: peak acceleration ~= 5.528*h/T^2", "[trajectory][modified_sin]")
{
    // B&M Sec 3.8: max acc = 4*pi^2*h / ((pi+4)*T^2) ~= 5.528*h/T^2
    // For h=10, T=2: max_acc ~= 5.528*10/4 = 13.82
    // Peak acceleration occurs at T/8 (boundary between cycloidal and sinusoidal regions)
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_sin_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    constexpr double pi = 3.14159265358979323846;
    double const expected_max_acc = 4.0 * pi * pi * 10.0 / ((pi + 4.0) * 4.0);

    // Sample at T/8 where acceleration is at its peak
    auto const pt = traj.evaluate(0.25);
    CHECK_THAT(pt.acceleration[0], WithinAbs(expected_max_acc, 1e-8));
}

TEST_CASE("Modified sinusoidal: phase boundary continuity", "[trajectory][modified_sin]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_sin_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    double const T = 2.0;
    // Phase boundaries at T/8, 7T/8, T/2
    double const boundaries[] = {T / 8.0, T / 2.0, 7.0 * T / 8.0};
    double const eps = 1e-13;

    for(double b : boundaries)
    {
        auto const left = traj.evaluate(b - eps);
        auto const right = traj.evaluate(b + eps);

        CAPTURE(b);
        CHECK_THAT(left.position[0], WithinAbs(right.position[0], 1e-10));
        CHECK_THAT(left.velocity[0], WithinAbs(right.velocity[0], 1e-8));
    }
}

TEST_CASE("Modified sinusoidal: negative displacement", "[trajectory][modified_sin]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_sin_trajectory<double>::create({.q0 = 10.0, .q1 = 0.0, .T = 2.0}));

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(2.0);
    auto const mid = traj.evaluate(1.0);

    CHECK_THAT(p0.position[0], WithinAbs(10.0, 1e-12));
    CHECK_THAT(pT.position[0], WithinAbs(0.0, 1e-12));
    CHECK_THAT(mid.position[0], WithinAbs(5.0, 1e-12));

    // Velocity should be negative
    CHECK(mid.velocity[0] < 0.0);
}

TEST_CASE("Modified sinusoidal: satisfies trajectory_segment concept", "[trajectory][modified_sin]")
{
    static_assert(ctrlpp::trajectory_segment<ctrlpp::modified_sin_trajectory<double>, double, 1>);
    SUCCEED("Concept satisfied");
}

namespace
{

using sin_profile = ctrlpp::modified_sin_trajectory<double>;

ctrlpp::trajectory_error refusal(sin_profile::config const& cfg)
{
    auto const created = sin_profile::create(cfg);
    REQUIRE_FALSE(created.has_value());
    return created.error();
}

// The peak acceleration as evaluate forms it for h = 1: h * (1/T) * (1/T) times the normalized peak.
double peak_acceleration(double T)
{
    constexpr double pi = std::numbers::pi;
    double const a_peak = pi / (pi + 4.0) * 4.0 * pi;
    double const inv_T = 1.0 / T;
    return 1.0 * inv_T * inv_T * a_peak;
}

double smallest_duration_with_finite_peak()
{
    constexpr double pi = std::numbers::pi;
    double T = std::sqrt(pi / (pi + 4.0) * 4.0 * pi / std::numeric_limits<double>::max());
    while(!std::isfinite(peak_acceleration(T)))
        T = std::nextafter(T, std::numeric_limits<double>::infinity());
    while(std::isfinite(peak_acceleration(std::nextafter(T, 0.0))))
        T = std::nextafter(T, 0.0);
    return T;
}

}

TEST_CASE("Modified sinusoidal: create refuses non-finite input", "[trajectory][modified_sin][hardening][negative]")
{
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double inf = std::numeric_limits<double>::infinity();

    CHECK(refusal({.q0 = nan, .q1 = 10.0, .T = 2.0}) == ctrlpp::trajectory_error::non_finite_input);
    CHECK(refusal({.q0 = 0.0, .q1 = inf, .T = 2.0}) == ctrlpp::trajectory_error::non_finite_input);
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = nan}) == ctrlpp::trajectory_error::non_finite_input);
    // Finiteness is checked before the sign of the duration.
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = -inf}) == ctrlpp::trajectory_error::non_finite_input);
}

TEST_CASE("Modified sinusoidal: create refuses a non-positive duration", "[trajectory][modified_sin][hardening][negative]")
{
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = 0.0}) == ctrlpp::trajectory_error::non_positive_duration);
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = -0.0}) == ctrlpp::trajectory_error::non_positive_duration);
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = -1.0}) == ctrlpp::trajectory_error::non_positive_duration);
}

TEST_CASE("Modified sinusoidal: create refuses a displacement that overflows", "[trajectory][modified_sin][hardening][negative]")
{
    constexpr double max = std::numeric_limits<double>::max();

    CHECK(refusal({.q0 = -max, .q1 = max, .T = 2.0}) == ctrlpp::trajectory_error::unrepresentable_duration);
}

TEST_CASE("Modified sinusoidal: the smallest duration with a finite peak acceleration is the boundary", "[trajectory][modified_sin][hardening][negative]")
{
    double const T = smallest_duration_with_finite_peak();
    auto const traj = ctrlpp::test::constructed(sin_profile::create({.q0 = 0.0, .q1 = 1.0, .T = T}));

    std::int32_t non_finite = 0;
    for(std::int32_t i = 0; i <= 1000; ++i)
    {
        auto const p = traj.evaluate(T * static_cast<double>(i) / 1000.0);
        if(!std::isfinite(p.position[0]) || !std::isfinite(p.velocity[0]) || !std::isfinite(p.acceleration[0]))
            ++non_finite;
    }
    CHECK(non_finite == 0);

    CHECK(refusal({.q0 = 0.0, .q1 = 1.0, .T = std::nextafter(T, 0.0)}) == ctrlpp::trajectory_error::unrepresentable_duration);
}

TEST_CASE("Modified sinusoidal: create accepts a zero displacement", "[trajectory][modified_sin][hardening][negative]")
{
    for(double const T : {1e-3, 1.0, 1e3, std::numeric_limits<double>::max()})
    {
        CAPTURE(T);
        auto const traj = ctrlpp::test::constructed(sin_profile::create({.q0 = 4.0, .q1 = 4.0, .T = T}));
        CHECK(traj.evaluate(T / 2.0).position[0] == 4.0);
        CHECK(traj.evaluate(T / 2.0).velocity[0] == 0.0);
    }
}
