/// @brief Tests for modified trapezoidal velocity profile.
///
/// Verifies the six-phase modified trapezoidal profile from B&M Sec 3.7.
/// The profile uses cycloidal acceleration ramps instead of step changes,
/// producing smoother motion with reduced vibration excitation.
///
/// @cite biagiotti2008 -- Sec. 3.7, p.119-122

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "hardening_helpers.h"

#include "ctrlpp/trajectory/modified_trap_trajectory.h"
#include "ctrlpp/trajectory/trajectory_segment.h"

#include <cmath>
#include <limits>
#include <cstdint>
#include <numbers>

using Catch::Matchers::WithinAbs;

TEST_CASE("Modified trapezoidal: endpoint accuracy", "[trajectory][modified_trap]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_trap_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(2.0);

    CHECK_THAT(p0.position[0], WithinAbs(0.0, 1e-12));
    CHECK_THAT(pT.position[0], WithinAbs(10.0, 1e-12));
}

TEST_CASE("Modified trapezoidal: symmetry about T/2", "[trajectory][modified_trap]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_trap_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    auto const mid = traj.evaluate(1.0);

    CHECK_THAT(mid.position[0], WithinAbs(5.0, 1e-12));
}

TEST_CASE("Modified trapezoidal: zero endpoint velocities", "[trajectory][modified_trap]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_trap_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(2.0);

    CHECK_THAT(p0.velocity[0], WithinAbs(0.0, 1e-12));
    CHECK_THAT(pT.velocity[0], WithinAbs(0.0, 1e-12));
}

TEST_CASE("Modified trapezoidal: peak velocity == 2*h/T", "[trajectory][modified_trap]")
{
    // B&M Sec 3.7: max velocity = 2*h/T
    // h=10, T=2 -> max_vel = 2*10/2 = 10.0
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_trap_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    CHECK_THAT(traj.peak_velocity(), WithinAbs(10.0, 1e-10));

    // Verify at T/2 where velocity peaks
    auto const mid = traj.evaluate(1.0);
    CHECK_THAT(mid.velocity[0], WithinAbs(10.0, 1e-10));
}

TEST_CASE("Modified trapezoidal: peak acceleration == 4.888*h/T^2", "[trajectory][modified_trap]")
{
    // B&M Sec 3.7: max acc = 2*h*(2+pi)/(pi*T^2) ~= 4.888*h/T^2
    // h=10, T=2 -> max_acc ~= 4.888*10/4 = 12.22
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_trap_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    constexpr double pi = 3.14159265358979323846;
    // a_max = hp * 8*pi/T^2, where hp = h/(2+pi)
    // = h * 8*pi / ((2+pi) * T^2)
    double const expected_max_acc = 10.0 * 8.0 * pi / ((2.0 + pi) * 4.0);

    // Sample acceleration at T/4 where it should be at maximum (constant accel region)
    auto const pt = traj.evaluate(0.5);
    CHECK_THAT(pt.acceleration[0], WithinAbs(expected_max_acc, 1e-10));
}

TEST_CASE("Modified trapezoidal: phase boundary continuity", "[trajectory][modified_trap]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_trap_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    double const T = 2.0;
    // Phase boundaries at T/8, T/4 (=2T/8), 3T/8, T/2, 5T/8, 3T/4 (=6T/8), 7T/8
    double const boundaries[] = {T / 8.0, T / 4.0, 3.0 * T / 8.0, T / 2.0, 5.0 * T / 8.0, 3.0 * T / 4.0, 7.0 * T / 8.0};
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

TEST_CASE("Modified trapezoidal: negative displacement", "[trajectory][modified_trap]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_trap_trajectory<double>::create({.q0 = 10.0, .q1 = 0.0, .T = 2.0}));

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(2.0);
    auto const mid = traj.evaluate(1.0);

    CHECK_THAT(p0.position[0], WithinAbs(10.0, 1e-12));
    CHECK_THAT(pT.position[0], WithinAbs(0.0, 1e-12));
    CHECK_THAT(mid.position[0], WithinAbs(5.0, 1e-12));

    // Velocity should be negative
    CHECK(mid.velocity[0] < 0.0);
}

TEST_CASE("Modified trapezoidal: satisfies trajectory_segment concept", "[trajectory][modified_trap]")
{
    static_assert(ctrlpp::trajectory_segment<ctrlpp::modified_trap_trajectory<double>, double, 1>);
    SUCCEED("Concept satisfied");
}

TEST_CASE("Modified trapezoidal: introspection", "[trajectory][modified_trap]")
{
    auto const traj = ctrlpp::test::constructed(ctrlpp::modified_trap_trajectory<double>::create({.q0 = 0.0, .q1 = 10.0, .T = 2.0}));

    CHECK_THAT(traj.duration(), WithinAbs(2.0, 1e-15));
    CHECK(traj.peak_velocity() > 0.0);
}

namespace
{

using trap_profile = ctrlpp::modified_trap_trajectory<double>;

ctrlpp::trajectory_error refusal(trap_profile::config const& cfg)
{
    auto const created = trap_profile::create(cfg);
    REQUIRE_FALSE(created.has_value());
    return created.error();
}

// The peak acceleration as evaluate forms it for h = 1: h / (2 + pi) * 8 * pi / (T * T).
double peak_acceleration(double T)
{
    constexpr double pi = std::numbers::pi;
    double const hp = 1.0 / (2.0 + pi);
    return hp * 8.0 * pi / (T * T);
}

double smallest_duration_with_finite_peak()
{
    constexpr double pi = std::numbers::pi;
    double T = std::sqrt(1.0 / (2.0 + pi) * 8.0 * pi / std::numeric_limits<double>::max());
    while(!std::isfinite(peak_acceleration(T)))
        T = std::nextafter(T, std::numeric_limits<double>::infinity());
    while(std::isfinite(peak_acceleration(std::nextafter(T, 0.0))))
        T = std::nextafter(T, 0.0);
    return T;
}

}

TEST_CASE("Modified trapezoidal: create refuses non-finite input", "[trajectory][modified_trap][hardening][negative]")
{
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double inf = std::numeric_limits<double>::infinity();

    CHECK(refusal({.q0 = nan, .q1 = 10.0, .T = 2.0}) == ctrlpp::trajectory_error::non_finite_input);
    CHECK(refusal({.q0 = 0.0, .q1 = inf, .T = 2.0}) == ctrlpp::trajectory_error::non_finite_input);
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = nan}) == ctrlpp::trajectory_error::non_finite_input);
    // Finiteness is checked before the sign of the duration.
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = -inf}) == ctrlpp::trajectory_error::non_finite_input);
}

TEST_CASE("Modified trapezoidal: create refuses a non-positive duration", "[trajectory][modified_trap][hardening][negative]")
{
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = 0.0}) == ctrlpp::trajectory_error::non_positive_duration);
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = -0.0}) == ctrlpp::trajectory_error::non_positive_duration);
    CHECK(refusal({.q0 = 0.0, .q1 = 10.0, .T = -1.0}) == ctrlpp::trajectory_error::non_positive_duration);
}

TEST_CASE("Modified trapezoidal: create refuses a displacement that overflows", "[trajectory][modified_trap][hardening][negative]")
{
    constexpr double max = std::numeric_limits<double>::max();

    CHECK(refusal({.q0 = -max, .q1 = max, .T = 2.0}) == ctrlpp::trajectory_error::unrepresentable_duration);
}

TEST_CASE("Modified trapezoidal: the smallest duration with a finite peak acceleration is the boundary", "[trajectory][modified_trap][hardening][negative]")
{
    double const T = smallest_duration_with_finite_peak();
    auto const traj = ctrlpp::test::constructed(trap_profile::create({.q0 = 0.0, .q1 = 1.0, .T = T}));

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

TEST_CASE("Modified trapezoidal: create accepts a zero displacement", "[trajectory][modified_trap][hardening][negative]")
{
    for(double const T : {1e-3, 1.0, 1e3})
    {
        CAPTURE(T);
        auto const traj = ctrlpp::test::constructed(trap_profile::create({.q0 = 4.0, .q1 = 4.0, .T = T}));
        CHECK(traj.evaluate(T / 2.0).position[0] == 4.0);
        CHECK(traj.evaluate(T / 2.0).velocity[0] == 0.0);
    }
}

TEST_CASE("Modified trapezoidal: create refuses a duration whose square overflows", "[trajectory][modified_trap][hardening][negative]")
{
    // Past an overflowing T * T the peak acceleration rounds to zero and evaluate misplaces the midpoint, or returns NaN.
    CHECK(refusal({.q0 = 0.0, .q1 = 1.0, .T = 1e155}) == ctrlpp::trajectory_error::unrepresentable_duration);
    CHECK(refusal({.q0 = 4.0, .q1 = 4.0, .T = std::numeric_limits<double>::max()}) == ctrlpp::trajectory_error::unrepresentable_duration);
}
