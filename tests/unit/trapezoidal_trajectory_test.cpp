#include "ctrlpp/trajectory/trapezoidal_trajectory.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <cstddef>
#include <cstdint>
#include <algorithm>
#include <type_traits>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace
{

// create() is the only construction path and it is fallible, so every profile a
// test uses is built through this helper, which asserts the command was
// realizable rather than letting a rejection pass as a profile. The rejection
// cases below never come through here: they assert the specific enumerator.
auto built(ctrlpp::trapezoidal_trajectory<double>::config const& cfg)
    -> ctrlpp::trapezoidal_trajectory<double>
{
    auto created = ctrlpp::trapezoidal_trajectory<double>::create(cfg);
    REQUIRE(created.has_value());
    return created.value();
}

template <typename Scalar>
auto sampled_peak_speed(ctrlpp::trapezoidal_trajectory<Scalar> const& traj) -> Scalar
{
    constexpr std::int32_t samples = 4096;
    auto peak = Scalar{0};
    for (std::int32_t i = 0; i <= samples; ++i) {
        auto const t = traj.duration() * static_cast<Scalar>(i) / static_cast<Scalar>(samples);
        peak = std::max(peak, std::abs(traj.evaluate(t).velocity[0]));
    }
    return peak;
}

auto stepped(double value, std::int32_t steps) -> double
{
    auto const toward = (steps < 0) ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity();
    for (std::int32_t i = 0; i < std::abs(steps); ++i) {
        value = std::nextafter(value, toward);
    }
    return value;
}

}

// -- Test 1: Full trapezoidal profile ----------------------------------------
TEST_CASE("Trapezoidal: full trapezoidal profile", "[trajectory][trapezoidal]")
{
    // q0=0, q1=10, v_max=5, a_max=10
    // T_a = v_max/a_max = 0.5s, T_v = h/v_max - T_a = 2-0.5 = 1.5s, T_d = 0.5s, T = 2.5s
    auto const traj = built({.q0 = 0.0, .q1 = 10.0, .v_max = 5.0, .a_max = 10.0});

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(traj.duration());

    REQUIRE_THAT(p0.position[0], WithinAbs(0.0, 1e-12));
    REQUIRE_THAT(pT.position[0], WithinAbs(10.0, 1e-12));
    REQUIRE_THAT(traj.peak_velocity(), WithinRel(5.0, 1e-12));
    REQUIRE(traj.is_triangular() == false);
}

// -- Test 2: Triangular degenerate -------------------------------------------
TEST_CASE("Trapezoidal: triangular degenerate case", "[trajectory][trapezoidal]")
{
    // q0=0, q1=1, v_max=10, a_max=2 -> h*a_max = 2 < v_max^2 = 100
    auto const traj = built({.q0 = 0.0, .q1 = 1.0, .v_max = 10.0, .a_max = 2.0});

    REQUIRE(traj.is_triangular() == true);
    REQUIRE(traj.peak_velocity() < 10.0);
    REQUIRE(traj.peak_velocity() > 0.0);

    auto const pT = traj.evaluate(traj.duration());
    REQUIRE_THAT(pT.position[0], WithinAbs(1.0, 1e-12));
}

// -- Test 3: Velocity constraint ---------------------------------------------
TEST_CASE("Trapezoidal: velocity constraint satisfied", "[trajectory][trapezoidal]")
{
    auto const traj = built({.q0 = 0.0, .q1 = 10.0, .v_max = 5.0, .a_max = 10.0});

    double const eps = 1e-10;
    for (int i = 0; i <= 1000; ++i) {
        double const t = traj.duration() * static_cast<double>(i) / 1000.0;
        auto const pt = traj.evaluate(t);
        REQUIRE(std::abs(pt.velocity[0]) <= 5.0 + eps);
    }
}

// -- Test 4: Acceleration constraint -----------------------------------------
TEST_CASE("Trapezoidal: acceleration constraint satisfied", "[trajectory][trapezoidal]")
{
    auto const traj = built({.q0 = 0.0, .q1 = 10.0, .v_max = 5.0, .a_max = 10.0});

    double const eps = 1e-10;
    for (int i = 0; i <= 1000; ++i) {
        double const t = traj.duration() * static_cast<double>(i) / 1000.0;
        auto const pt = traj.evaluate(t);
        REQUIRE(std::abs(pt.acceleration[0]) <= 10.0 + eps);
    }
}

// -- Test 5: Phase boundary continuity ---------------------------------------
TEST_CASE("Trapezoidal: phase boundary continuity", "[trajectory][trapezoidal]")
{
    auto const traj = built({.q0 = 0.0, .q1 = 10.0, .v_max = 5.0, .a_max = 10.0});

    auto const phases = traj.phase_durations();
    double const T_a = phases[0];
    double const T_v = phases[1];

    // Boundary at T_a (accel -> cruise)
    auto const left1 = traj.evaluate(T_a - 1e-14);
    auto const right1 = traj.evaluate(T_a + 1e-14);
    REQUIRE_THAT(left1.position[0], WithinAbs(right1.position[0], 1e-10));
    REQUIRE_THAT(left1.velocity[0], WithinAbs(right1.velocity[0], 1e-10));

    // Boundary at T_a + T_v (cruise -> decel)
    auto const left2 = traj.evaluate(T_a + T_v - 1e-14);
    auto const right2 = traj.evaluate(T_a + T_v + 1e-14);
    REQUIRE_THAT(left2.position[0], WithinAbs(right2.position[0], 1e-10));
    REQUIRE_THAT(left2.velocity[0], WithinAbs(right2.velocity[0], 1e-10));
}

// -- Test 6: Non-null boundary conditions ------------------------------------
TEST_CASE("Trapezoidal: non-null boundary conditions", "[trajectory][trapezoidal]")
{
    auto const traj = built({.q0 = 0.0, .q1 = 20.0, .v_max = 5.0, .a_max = 10.0, .v0 = 1.0, .v1 = 2.0});

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(traj.duration());

    REQUIRE_THAT(p0.velocity[0], WithinAbs(1.0, 1e-12));
    REQUIRE_THAT(pT.velocity[0], WithinAbs(2.0, 1e-12));
    REQUIRE_THAT(pT.position[0], WithinAbs(20.0, 1e-10));
}

// -- Test 7: Infeasible case - a_max adjusted per eq 3.15 --------------------
TEST_CASE("Trapezoidal: infeasible BCs adjust acceleration", "[trajectory][trapezoidal]")
{
    // a_max*h should be < |v0^2 - v1^2|/2 to trigger infeasibility
    // h=1, a_max=1, v0=0, v1=3 -> a_max*h=1 < (9-0)/2=4.5 -> infeasible
    auto const traj = built({.q0 = 0.0,
                             .q1 = 1.0,
                             .v_max = 5.0,
                             .a_max = 1.0,
                             .v0 = 0.0,
                             .v1 = 3.0,
                             .acceleration_policy = ctrlpp::acceleration_limit_policy::raise_to_feasible});

    auto const pT = traj.evaluate(traj.duration());
    REQUIRE_THAT(pT.position[0], WithinAbs(1.0, 1e-10));
    REQUIRE_THAT(pT.velocity[0], WithinAbs(3.0, 1e-10));
    REQUIRE(traj.duration() > 0.0);
}

// -- Test 8: Negative displacement -------------------------------------------
TEST_CASE("Trapezoidal: negative displacement", "[trajectory][trapezoidal]")
{
    auto const traj = built({.q0 = 10.0, .q1 = 0.0, .v_max = 5.0, .a_max = 10.0});

    auto const p0 = traj.evaluate(0.0);
    auto const pT = traj.evaluate(traj.duration());

    REQUIRE_THAT(p0.position[0], WithinAbs(10.0, 1e-12));
    REQUIRE_THAT(pT.position[0], WithinAbs(0.0, 1e-12));

    // velocity should be negative
    auto const p_mid = traj.evaluate(traj.duration() / 2.0);
    REQUIRE(p_mid.velocity[0] < 0.0);
}

// -- Test 9: Introspection ---------------------------------------------------
TEST_CASE("Trapezoidal: introspection", "[trajectory][trapezoidal]")
{
    auto const traj = built({.q0 = 0.0, .q1 = 10.0, .v_max = 5.0, .a_max = 10.0});

    auto const phases = traj.phase_durations();
    REQUIRE(phases.size() == 3);

    double const sum = phases[0] + phases[1] + phases[2];
    REQUIRE_THAT(sum, WithinAbs(traj.duration(), 1e-14));
}

// -- Test 10: Satisfies trajectory_segment concept ---------------------------
TEST_CASE("Trapezoidal: satisfies trajectory_segment concept", "[trajectory][trapezoidal]")
{
    STATIC_REQUIRE(ctrlpp::trajectory_segment<ctrlpp::trapezoidal_trajectory<double>, double, 1>);
    STATIC_REQUIRE(ctrlpp::trajectory_segment<ctrlpp::trapezoidal_trajectory<float>, float, 1>);
}

// -- Test 11: Zero-displacement speed change is a typed rejection ------------
TEST_CASE("Trapezoidal: zero displacement with unequal boundary speeds is rejected",
          "[trajectory][trapezoidal]")
{
    // Both ramps of this family run toward one cruise velocity at or above each
    // boundary velocity, so the profile sweeps at least what the transition
    // between them already sweeps. eq. (3.15)'s remedy for a shorter command is
    // to divide the required speed change by the commanded displacement, which
    // at zero displacement asks for an unbounded acceleration; every quantity
    // downstream is that value multiplied by a phase duration derived from it,
    // so it propagates as NaN rather than as a large finite profile. The
    // rejection is decided from the remedy's own representability, before
    // anything is built.
    ctrlpp::trapezoidal_trajectory<double>::config const cfg{
        .q0 = 2.0, .q1 = 2.0, .v_max = 2.0, .a_max = 1.0, .v0 = 0.5, .v1 = 0.0,
    };

    auto const created = ctrlpp::trapezoidal_trajectory<double>::create(cfg);
    REQUIRE_FALSE(created.has_value());
    REQUIRE(created.error() == ctrlpp::trajectory_error::unreachable_boundary_velocity);

    // The mirror command -- the same speed change, entered rather than left --
    // is the same infeasibility and carries the same value.
    auto const mirrored = ctrlpp::trapezoidal_trajectory<double>::create(
        {.q0 = 2.0, .q1 = 2.0, .v_max = 2.0, .a_max = 1.0, .v0 = 0.0, .v1 = 0.5});
    REQUIRE_FALSE(mirrored.has_value());
    REQUIRE(mirrored.error() == ctrlpp::trajectory_error::unreachable_boundary_velocity);
}

// -- Test 12: The rejection is confined to the infeasible set ----------------
TEST_CASE("Trapezoidal: zero displacement at equal boundary speeds is realizable",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;

    // Equal boundary velocities: no speed change to cover, so the standstill is
    // the profile rather than a stand-in for a rejected one.
    auto const held = traj_t::create(
        {.q0 = 2.0, .q1 = 2.0, .v_max = 2.0, .a_max = 1.0, .v0 = 0.5, .v1 = 0.5});
    REQUIRE(held.has_value());
    REQUIRE_THAT(held.value().duration(), WithinAbs(0.0, 0.0));

    // Opposed boundary velocities of equal magnitude: the ramp between them
    // sweeps exactly zero ground, so a zero command is realized by it exactly.
    auto const reversed = traj_t::create(
        {.q0 = 2.0, .q1 = 2.0, .v_max = 2.0, .a_max = 1.0, .v0 = 0.5, .v1 = -0.5});
    REQUIRE(reversed.has_value());
    REQUIRE_THAT(reversed.value().duration(), WithinRel(1.0, 1e-15));

    // Rest to rest over zero displacement.
    auto const at_rest = traj_t::create({.q0 = 2.0, .q1 = 2.0, .v_max = 2.0, .a_max = 1.0});
    REQUIRE(at_rest.has_value());

    // A displacement small enough to force eq. (3.15)'s raise, but not so small
    // that the raised acceleration leaves the representable range: served, not
    // rejected. The boundary between the two is where the quotient overflows,
    // which is a property of the scalar type and is not a chosen threshold.
    // Under the default policy the same command is refused as needing more
    // acceleration than commanded, not as unreachable.
    traj_t::config raising{.q0 = 0.0, .q1 = 1e-300, .v_max = 2.0, .a_max = 1.0, .v0 = 0.5, .v1 = 0.0};
    auto const refused = traj_t::create(raising);
    REQUIRE_FALSE(refused.has_value());
    REQUIRE(refused.error() == ctrlpp::trajectory_error::acceleration_limit_infeasible);
    raising.acceleration_policy = ctrlpp::acceleration_limit_policy::raise_to_feasible;
    auto const raised = traj_t::create(raising);
    REQUIRE(raised.has_value());
    REQUIRE(raised.value().duration() > 0.0);
    REQUIRE(std::isfinite(raised.value().duration()));
}

// -- Test 13: the velocity limit is a precondition on the boundary velocities --
TEST_CASE("Trapezoidal: a boundary velocity above the velocity limit is rejected",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;

    // The acceleration phase spans (v_v - v0) / a with the cruise velocity held
    // at or under the limit, so a boundary velocity above the limit makes that
    // span negative: the profile would have to run backwards in time. The
    // alternative -- raising the limit to whatever the caller passed as a
    // boundary velocity -- returns a profile that violates a bound the caller
    // stated, so the command is rejected instead.
    auto const entering = traj_t::create(
        {.q0 = 0.0, .q1 = 10.0, .v_max = 1.0, .a_max = 1.0, .v0 = 5.0, .v1 = 0.0});
    REQUIRE_FALSE(entering.has_value());
    REQUIRE(entering.error() == ctrlpp::trajectory_error::boundary_velocity_exceeds_limit);

    // The limit bounds the SPEED, so the sign of the boundary velocity does not
    // enter and the terminal one is held to it identically.
    auto const leaving = traj_t::create(
        {.q0 = 0.0, .q1 = 10.0, .v_max = 1.0, .a_max = 1.0, .v0 = 0.0, .v1 = -5.0});
    REQUIRE_FALSE(leaving.has_value());
    REQUIRE(leaving.error() == ctrlpp::trajectory_error::boundary_velocity_exceeds_limit);

    // Reaching the limit exactly is inside the domain, not outside it: the ramp
    // attached to that boundary velocity vanishes, which is a degenerate shape
    // rather than an impossible one.
    auto const at_limit = traj_t::create(
        {.q0 = 0.0, .q1 = 10.0, .v_max = 1.0, .a_max = 1.0, .v0 = 1.0, .v1 = 0.0});
    REQUIRE(at_limit.has_value());
    auto const phases = at_limit.value().phase_durations();
    REQUIRE_THAT(phases[0], WithinAbs(0.0, 0.0));
    REQUIRE(at_limit.value().duration() > 0.0);
}

TEMPLATE_TEST_CASE("Trapezoidal: a counted boundary velocity tolerance admits and clamps, and refuses beyond it",
                   "[trajectory][trapezoidal]", float, double)
{
    using Scalar = TestType;
    using traj_t = ctrlpp::trapezoidal_trajectory<Scalar>;
    auto const create = [](Scalar q1, Scalar v0, Scalar v1, std::uint32_t rounding_ops) {
        return traj_t::create({.q0 = Scalar{0},
                               .q1 = q1,
                               .v_max = Scalar{1},
                               .a_max = Scalar{1},
                               .v0 = v0,
                               .v1 = v1,
                               .boundary_velocity_rounding_ops = rounding_ops});
    };
    auto const one_ulp_above = std::nextafter(Scalar{1}, Scalar{2});
    auto const two_ulp_above = std::nextafter(one_ulp_above, Scalar{2});

    auto const exact = create(Scalar{10}, one_ulp_above, Scalar{0}, 0);
    REQUIRE_FALSE(exact.has_value());
    REQUIRE(exact.error() == ctrlpp::trajectory_error::boundary_velocity_exceeds_limit);

    auto const entering = create(Scalar{10}, one_ulp_above, Scalar{0}, 1);
    REQUIRE(entering.has_value());
    REQUIRE(entering.value().evaluate(Scalar{0}).velocity[0] == Scalar{1});
    REQUIRE(sampled_peak_speed(entering.value()) <= Scalar{1});

    auto const beyond = create(Scalar{10}, two_ulp_above, Scalar{0}, 1);
    REQUIRE_FALSE(beyond.has_value());
    REQUIRE(beyond.error() == ctrlpp::trajectory_error::boundary_velocity_exceeds_limit);
    REQUIRE(create(Scalar{10}, two_ulp_above, Scalar{0}, 2).has_value());

    auto const negative = create(Scalar{-10}, -one_ulp_above, Scalar{0}, 1);
    REQUIRE(negative.has_value());
    REQUIRE(negative.value().evaluate(Scalar{0}).velocity[0] == Scalar{-1});
    REQUIRE(sampled_peak_speed(negative.value()) <= Scalar{1});

    auto const leaving = create(Scalar{10}, Scalar{0}, one_ulp_above, 1);
    REQUIRE(leaving.has_value());
    REQUIRE(leaving.value().evaluate(leaving.value().duration()).velocity[0] == Scalar{1});
    REQUIRE(sampled_peak_speed(leaving.value()) <= Scalar{1});

    REQUIRE(create(Scalar{10}, Scalar{1}, Scalar{0}, 0).has_value());
}

TEMPLATE_TEST_CASE("Trapezoidal: a rounding count above one over eps is refused before either boundary velocity",
                   "[trajectory][trapezoidal]", float, double)
{
    using Scalar = TestType;
    using traj_t = ctrlpp::trapezoidal_trajectory<Scalar>;
    auto const create = [](Scalar v0, std::uint32_t rounding_ops) {
        return traj_t::create({.q0 = Scalar{0},
                               .q1 = Scalar{10},
                               .v_max = Scalar{1},
                               .a_max = Scalar{1},
                               .v0 = v0,
                               .v1 = Scalar{0},
                               .boundary_velocity_rounding_ops = rounding_ops});
    };
    auto const one_ulp_above = std::nextafter(Scalar{1}, Scalar{2});
    auto const ceiling = std::is_same_v<Scalar, float> ? std::uint32_t{1} << 23 : std::numeric_limits<std::uint32_t>::max();

    for (auto const v0 : {Scalar{0.5}, Scalar{-0.5}, Scalar{1}, Scalar{-1}}) {
        CAPTURE(v0);
        REQUIRE(create(v0, ceiling).has_value());
    }
    auto const clamped = create(one_ulp_above, ceiling);
    REQUIRE(clamped.has_value());
    REQUIRE(clamped.value().evaluate(Scalar{0}).velocity[0] == Scalar{1});

    if constexpr (std::is_same_v<Scalar, float>) {
        for (auto const v0 : {Scalar{0.5}, Scalar{5}}) {
            auto const beyond = create(v0, ceiling + 1);
            REQUIRE_FALSE(beyond.has_value());
            REQUIRE(beyond.error() == ctrlpp::trajectory_error::boundary_velocity_rounding_ops_out_of_range);
        }
    }
}

TEST_CASE("Trapezoidal: boundary velocities stepped across the limit build at it or are refused",
          "[trajectory][trapezoidal]")
{
    struct limit
    {
        double v_max;
        std::int32_t steps_within_four_ops;
    };
    struct end
    {
        double sigma;
        bool entering;
    };
    // Above 1 one step is eps; above 0.7 one step is eps / 2, so 4 eps * 0.7 spans five steps.
    for (auto const l : std::array<limit, 2>{{{1.0, 4}, {0.7, 5}}}) {
        for (auto const e : std::array<end, 4>{{{1.0, true}, {1.0, false}, {-1.0, true}, {-1.0, false}}}) {
            for (std::uint32_t const k : std::array<std::uint32_t, 2>{0, 4}) {
                for (std::int32_t step = -3; step <= 6; ++step) {
                    auto const v = e.sigma * stepped(l.v_max, step);
                    CAPTURE(l.v_max, e.sigma, e.entering, k, step, v);
                    auto const created = ctrlpp::trapezoidal_trajectory<double>::create(
                        {.q0 = 0.0,
                         .q1 = 10.0 * e.sigma,
                         .v_max = l.v_max,
                         .a_max = 1.0,
                         .v0 = e.entering ? v : 0.0,
                         .v1 = e.entering ? 0.0 : v,
                         .boundary_velocity_rounding_ops = k});
                    if (step > (k == 0 ? 0 : l.steps_within_four_ops)) {
                        REQUIRE_FALSE(created.has_value());
                        REQUIRE(created.error() == ctrlpp::trajectory_error::boundary_velocity_exceeds_limit);
                        continue;
                    }
                    REQUIRE(created.has_value());
                    auto const& traj = created.value();
                    REQUIRE(sampled_peak_speed(traj) <= l.v_max);
                    auto const at_end = traj.evaluate(e.entering ? 0.0 : traj.duration()).velocity[0];
                    REQUIRE(at_end == (step > 0 ? e.sigma * l.v_max : v));
                }
            }
        }
    }
}

// -- Test 14: the subnormal underflow route to a negative duration -----------
TEST_CASE("Trapezoidal: a boundary velocity whose square underflows is rejected",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;

    // Both eq. (3.14)'s feasibility test and the triangular peak
    // sqrt(a h + (v0^2 + v1^2) / 2) are built from the SQUARES of the boundary
    // velocities. Below the square root of the smallest normal value a boundary
    // velocity squares into the subnormal range and starts losing digits; below
    // the square root of the smallest subnormal it squares to exactly zero, the
    // feasibility test reads as satisfied on a command that does not satisfy it,
    // and the peak lands below the boundary velocity it is analytically bounded
    // by. T_a = (v_peak - v0) / a is then NEGATIVE, and evaluate() would reach
    // std::clamp(t, 0, T) with the lower bound above the upper one, which is
    // undefined behavior rather than an odd clamp. Both boundaries are
    // properties of the scalar type, so both are spelled as ones.
    auto const squares_to_subnormal = std::sqrt(std::numeric_limits<double>::min()) / 2.0;
    auto const squares_to_zero = std::sqrt(std::numeric_limits<double>::denorm_min()) / 2.0;
    REQUIRE(squares_to_zero > 0.0);
    REQUIRE(squares_to_zero * squares_to_zero == 0.0);
    REQUIRE(squares_to_subnormal > squares_to_zero);

    for (double const below : {squares_to_subnormal, squares_to_zero}) {
        CAPTURE(below);
        auto const rejected = traj_t::create(
            {.q0 = -1.0, .q1 = -1.0, .v_max = 1e-6, .a_max = 1e-6, .v0 = below, .v1 = 0.0});
        REQUIRE_FALSE(rejected.has_value());
        REQUIRE(rejected.error() == ctrlpp::trajectory_error::unreachable_boundary_velocity);
    }

    // The exact artifact the fuzz oracle surfaced once a negative duration
    // became an abort condition.
    auto const artifact = traj_t::create({.q0 = -1.718333114002038e-93,
                                          .q1 = -1.718333114002038e-93,
                                          .v_max = 1e-6,
                                          .a_max = 1e-6,
                                          .v0 = 3.664e-312,
                                          .v1 = 0.0});
    REQUIRE_FALSE(artifact.has_value());
    REQUIRE(artifact.error() == ctrlpp::trajectory_error::unreachable_boundary_velocity);

    // The same command with a displacement large enough for the algebra to hold
    // is served, so the rejection is confined to the regime that motivates it.
    auto const served = traj_t::create(
        {.q0 = 0.0, .q1 = 1.0, .v_max = 1e-6, .a_max = 1e-6, .v0 = squares_to_zero, .v1 = 0.0});
    REQUIRE(served.has_value());
    REQUIRE(served.value().duration() > 0.0);
}

// -- Test 15: the input domain of the limits and the boundary values ---------
TEST_CASE("Trapezoidal: out-of-domain limits and non-finite inputs are rejected",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;
    auto constexpr nan = std::numeric_limits<double>::quiet_NaN();
    auto constexpr inf = std::numeric_limits<double>::infinity();

    // The velocity limit is the cruise velocity the profile holds and the
    // divisor of the cruise duration, so its domain is finite and strictly
    // positive. A negative one previously produced a negative acceleration
    // phase, which is the same undefined clamp by another route.
    for (double const v_max : {0.0, -1.0, nan, inf}) {
        auto const result = traj_t::create({.q0 = 0.0, .q1 = 1.0, .v_max = v_max, .a_max = 1.0});
        REQUIRE_FALSE(result.has_value());
        REQUIRE(result.error() == ctrlpp::trajectory_error::non_positive_velocity_limit);
    }

    // The acceleration divides both ramp durations.
    for (double const a_max : {0.0, -1.0, nan, inf}) {
        auto const result = traj_t::create({.q0 = 0.0, .q1 = 1.0, .v_max = 1.0, .a_max = a_max});
        REQUIRE_FALSE(result.has_value());
        REQUIRE(result.error() == ctrlpp::trajectory_error::non_positive_acceleration_limit);
    }

    for (double const bad : {nan, inf, -inf}) {
        REQUIRE(traj_t::create({.q0 = bad, .q1 = 1.0, .v_max = 1.0, .a_max = 1.0}).error()
                == ctrlpp::trajectory_error::non_finite_input);
        REQUIRE(traj_t::create({.q0 = 0.0, .q1 = bad, .v_max = 1.0, .a_max = 1.0}).error()
                == ctrlpp::trajectory_error::non_finite_input);
        REQUIRE(traj_t::create({.q0 = 0.0, .q1 = 1.0, .v_max = 1.0, .a_max = 1.0, .v0 = bad})
                    .error()
                == ctrlpp::trajectory_error::non_finite_input);
        REQUIRE(traj_t::create({.q0 = 0.0, .q1 = 1.0, .v_max = 1.0, .a_max = 1.0, .v1 = bad})
                    .error()
                == ctrlpp::trajectory_error::non_finite_input);
    }
}

// -- Test 16: a profile that does not fit the scalar type --------------------
TEST_CASE("Trapezoidal: a duration outside the representable range is rejected",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;

    // The cruise duration is the residual displacement over the cruise velocity.
    // A displacement near the top of the range divided by a velocity limit near
    // the bottom of it overflows, and an infinite duration is not a profile: it
    // is a command this scalar type cannot describe.
    auto const overflowed =
        traj_t::create({.q0 = 0.0, .q1 = 1e308, .v_max = 1e-300, .a_max = 1.0});
    REQUIRE_FALSE(overflowed.has_value());
    REQUIRE(overflowed.error() == ctrlpp::trajectory_error::unrepresentable_duration);

    // The same command at a limit that keeps the quotient inside the range is
    // served, so the rejection tracks representability rather than magnitude.
    auto const served = traj_t::create({.q0 = 0.0, .q1 = 1e308, .v_max = 1e6, .a_max = 1.0});
    REQUIRE(served.has_value());
    REQUIRE(std::isfinite(served.value().duration()));
}

// -- Test 17: a triangular peak that rounds onto its boundary velocity -------
TEST_CASE("Trapezoidal: a large-velocity triangle keeps its duration on consecutive doubles",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;
    constexpr double eps = std::numeric_limits<double>::epsilon();

    // q1 = v0 = v1 = v, a = 1, v_max = 2 v: the peak is sqrt(v^2 + v), within
    // half a unit of v, so each ramp lasts v / (sqrt(v^2 + v) + v) and the
    // duration is 2 / (1 + sqrt(1 + 1 / v)), which is 1 to within 1 / (4 v).
    // Above about 1e154 the radicand overflows and the peak comes from the
    // exactly scaled hypot, rounding a unit or so either side of v. A hypot that
    // squares unscaled returns infinity there instead, and the profile takes the
    // cruise shape with a duration near 2 v. Six roundings bound the duration:
    // the peak carries six (two in each argument, then at most four in the
    // hypot: a square, two sums, the square root), half of which survive into the
    // peak-plus-v sum, which adds one, as does the quotient and the final sum of
    // the two ramps.
    constexpr double duration_rounding_ops = 6.0;
    constexpr int velocities_per_base = 2000;

    for (double const base : {1e160, 1e180, 1e200}) {
        int rejected = 0;
        int off_bound = 0;
        double first_offender = 0.0;
        double v = base;
        for (int i = 0; i < velocities_per_base; ++i, v = std::nextafter(v, 2.0 * v)) {
            auto const profile =
                traj_t::create({.q0 = 0.0, .q1 = v, .v_max = 2.0 * v, .a_max = 1.0, .v0 = v, .v1 = v});
            bool const accepted = profile.has_value();
            bool const on_bound = accepted
                                  && std::abs(profile.value().duration() - 1.0)
                                         <= duration_rounding_ops * eps;
            rejected += accepted ? 0 : 1;
            off_bound += (accepted && !on_bound) ? 1 : 0;
            if (!on_bound && first_offender == 0.0) {
                first_offender = v;
            }
        }
        CAPTURE(base, first_offender);
        REQUIRE(rejected == 0);
        REQUIRE(off_bound == 0);
    }
}

// -- Test 18: an infeasible command whose difference of squares underflows ----
TEST_CASE("Trapezoidal: a subnormal difference of squares still raises the acceleration",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;
    constexpr double eps = std::numeric_limits<double>::epsilon();

    // Boundary velocities a unit in the last place apart below the square root
    // of the smallest normal value: half the difference of their squares is far
    // below it, so the product form of eq. (3.14) reads 0 >= 0 and the command
    // used to be taken at an acceleration that cannot reconcile the two. Each
    // command must instead be raised, as at any other scale, and is then a single
    // constant-acceleration ramp of duration 2 h / (v0 + v1). Twelve roundings
    // bound it: three in the raise (the scaled product, its quotient and the
    // one-unit nudge), one in the ramp quotient, seven in the cruise residual
    // (four in the ramp distance, two subtractions and a quotient) and one in the
    // final sum.
    constexpr double duration_rounding_ops = 12.0;
    struct command
    {
        double h, v0, v1, a_max;
    };
    constexpr std::array<command, 3> commands{{
        {0x1.2eab4f0d30693p-401, 0x1.81fbf2bd3a103p-560, 0x1.81fbf2bd3a104p-560, 0x1.fe947b000311fp-843},
        {0x1.116219ab16035p-733, 0x1.0e9fc6c702afcp-517, 0x1.0e9fc6c702afbp-517, 0x1.ae8826c6dcbb1p-609},
        {0x0.00000000c3d45p-1022, 0x1.86e9f91dc1282p-558, 0x1.86e9f91dc1283p-558, 0x1.8d78a808a0e02p-162},
    }};

    for (auto const& c : commands) {
        double const v_max = std::max(c.v0, c.v1);
        auto const profile = traj_t::create({.q0 = 0.0,
                                             .q1 = c.h,
                                             .v_max = v_max,
                                             .a_max = c.a_max,
                                             .v0 = c.v0,
                                             .v1 = c.v1,
                                             .acceleration_policy = ctrlpp::acceleration_limit_policy::raise_to_feasible});
        CAPTURE(c.h, c.v0, c.v1, c.a_max);
        REQUIRE(profile.has_value());
        REQUIRE(profile.value().disposition().realized_acceleration > c.a_max);
        double const expected = 2.0 * c.h / (c.v0 + c.v1);
        REQUIRE(std::abs(profile.value().duration() - expected) <= duration_rounding_ops * eps * expected);
    }
}

// -- Test 19: a difference of squares above the largest finite value ----------
TEST_CASE("Trapezoidal: an overflowing difference of squares is still tested exactly",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;
    constexpr double eps = std::numeric_limits<double>::epsilon();

    // Boundary velocities a unit in the last place apart near 1e299, against an
    // acceleration and displacement whose product also overflows: the product
    // form of eq. (3.14) compares infinity with infinity and reads as satisfied,
    // although a h falls short of (v1^2 - v0^2) / 2 by some 150 decades. The
    // raise that would reconcile them is above the largest finite value, so the
    // command is refused rather than built with a ramp that runs backwards.
    auto const refused = traj_t::create({.q0 = 0.0,
                                         .q1 = -0x1.5e15a74a8e062p+500,
                                         .v_max = 0x1.6dcd85020ec56p+995,
                                         .a_max = 0x1.23021f6ae8808p+941,
                                         .v0 = -0x1.6dcd85020ec55p+995,
                                         .v1 = -0x1.6dcd85020ec56p+995});
    REQUIRE_FALSE(refused.has_value());
    REQUIRE(refused.error() == ctrlpp::trajectory_error::unreachable_boundary_velocity);

    // Where the raise is representable although half the difference of squares
    // is not, the command is raised as at any other scale and is one
    // constant-acceleration ramp of duration 2 h / (v0 + v1), bounded by the same
    // twelve roundings as the subnormal case above.
    constexpr double duration_rounding_ops = 12.0;
    constexpr double h = 1e100;
    constexpr double v1 = 1e200;
    auto const served = traj_t::create({.q0 = 0.0,
                                        .q1 = h,
                                        .v_max = v1,
                                        .a_max = 1.0,
                                        .v0 = 0.0,
                                        .v1 = v1,
                                        .acceleration_policy = ctrlpp::acceleration_limit_policy::raise_to_feasible});
    REQUIRE(served.has_value());
    REQUIRE(served.value().disposition().realized_acceleration > 1.0);
    double const expected = 2.0 * h / v1;
    REQUIRE(std::abs(served.value().duration() - expected) <= duration_rounding_ops * eps * expected);
}

// -- Test 20: a boundary velocity pointing away from the target ---------------
TEST_CASE("Trapezoidal: a larger velocity pointing away needs no raised acceleration",
          "[trajectory][trapezoidal]")
{
    using traj_t = ctrlpp::trapezoidal_trajectory<double>;
    constexpr double eps = std::numeric_limits<double>::epsilon();

    // The shape exists exactly when the peak sqrt(a h + (v0^2 + v1^2) / 2)
    // reaches the larger boundary velocity, a h >= (v_hi - v_lo)(v_hi + v_lo) / 2,
    // which binds only when v_hi + v_lo > 0. Here v0 = -2 points away from the
    // target and outweighs v1 = 1, so the ramp from v0 crosses zero and the
    // commanded acceleration serves, although |v0^2 - v1^2| / 2 = 1.5 exceeds
    // a h = 0.1. The duration is 2 sqrt(a h + 2.5) + 1. Eighteen roundings bound
    // it: six in the peak, eight in the rationalized ramp from v1 (the
    // denominator sum, the cruise quotient, the difference, the sum, the
    // product, the divisor product, the quotient and their sum), one in the
    // total and three in the reference expression itself.
    constexpr double duration_rounding_ops = 18.0;
    auto const away = traj_t::create({.q0 = 0.0, .q1 = 0.1, .v_max = 2.0, .a_max = 1.0, .v0 = -2.0, .v1 = 1.0});
    REQUIRE(away.has_value());
    REQUIRE(away.value().disposition().realized_acceleration == 1.0);
    double const expected = 2.0 * std::sqrt(0.1 + 2.5) + 1.0;
    REQUIRE(std::abs(away.value().duration() - expected) <= duration_rounding_ops * eps * expected);

    // At a zero displacement the frame is the positive one. Entered moving away
    // at 0.5 and leaving at rest, the axis reverses through zero and returns, in
    // 2 sqrt(0.125) + 0.5; the mirror command that sheds speed toward the target
    // over no ground stays refused, as Test 11 asserts.
    auto const reversal = traj_t::create({.q0 = 2.0, .q1 = 2.0, .v_max = 2.0, .a_max = 1.0, .v0 = -0.5, .v1 = 0.0});
    REQUIRE(reversal.has_value());
    REQUIRE(reversal.value().disposition().realized_acceleration == 1.0);
    double const reversal_expected = 2.0 * std::sqrt(0.125) + 0.5;
    REQUIRE(std::abs(reversal.value().duration() - reversal_expected)
            <= duration_rounding_ops * eps * reversal_expected);

    // The same away-pointing structure near the top of the range, where the
    // raise eq. (3.14) used to demand, (1e200)^2 / (2e-100), is not representable
    // and the command was refused. Its duration is (2 v_tri + 1e200) / a with
    // v_tri = sqrt(a h + 5e399), within 1e-200 of v1 / sqrt(2). Thirteen
    // roundings bound it: six in the scaled hypot peak, a sum and a quotient in
    // each ramp, one in the total and four in the reference expression.
    constexpr double huge_rounding_ops = 13.0;
    auto const huge = traj_t::create({.q0 = 0.0, .q1 = 1e-100, .v_max = 1e200, .a_max = 1e300, .v0 = 0.0, .v1 = -1e200});
    REQUIRE(huge.has_value());
    REQUIRE(huge.value().disposition().realized_acceleration == 1e300);
    double const huge_expected = (std::sqrt(2.0) + 1.0) * (1e200 / 1e300);
    REQUIRE(std::abs(huge.value().duration() - huge_expected) <= huge_rounding_ops * eps * huge_expected);
}

namespace
{

template <typename Scalar>
struct sampled_peaks
{
    Scalar speed;
    Scalar acceleration;
};

template <typename Scalar>
void sample_into(ctrlpp::trapezoidal_trajectory<Scalar> const& traj, Scalar t, sampled_peaks<Scalar>& peaks)
{
    auto const point = traj.evaluate(t);
    peaks.speed = std::max(peaks.speed, std::abs(point.velocity[0]));
    peaks.acceleration = std::max(peaks.acceleration, std::abs(point.acceleration[0]));
}

template <typename Scalar>
auto peaks_around_switches(ctrlpp::trapezoidal_trajectory<Scalar> const& traj) -> sampled_peaks<Scalar>
{
    constexpr std::int32_t steps = 64;
    auto peaks = sampled_peaks<Scalar>{Scalar{0}, Scalar{0}};
    auto const phases = traj.phase_durations();
    for (auto const center : {phases[0], phases[0] + phases[1], traj.duration() - phases[2]}) {
        auto t = center;
        for (std::int32_t i = 0; i < steps; ++i) {
            t = std::nextafter(t, Scalar{0});
        }
        for (std::int32_t i = 0; i <= 2 * steps; ++i, t = std::nextafter(t, traj.duration())) {
            sample_into(traj, t, peaks);
        }
    }
    sample_into(traj, traj.duration(), peaks);
    return peaks;
}

template <typename Scalar>
void sample_grid(ctrlpp::trapezoidal_trajectory<Scalar> const& traj, sampled_peaks<Scalar>& peaks)
{
    constexpr auto grid_step = static_cast<Scalar>(1e-3);
    for (std::int32_t i = 0; static_cast<Scalar>(i) * grid_step < traj.duration(); ++i) {
        sample_into(traj, static_cast<Scalar>(i) * grid_step, peaks);
    }
}

// std::mt19937's output sequence is fixed by the standard and the standard distributions are not, so each
// fraction is formed from 24 raw bits, which float and double both hold exactly.
template <typename Scalar>
auto seeded_fraction(std::mt19937& engine) -> Scalar
{
    auto const raw = static_cast<std::int32_t>(engine() >> 8);
    return std::ldexp(static_cast<Scalar>(raw - (1 << 23)), -23);
}

template <typename Scalar>
void require_within_limits(ctrlpp::trapezoidal_trajectory<Scalar> const& traj, sampled_peaks<Scalar> const& peaks,
                           Scalar v_max, Scalar q1, Scalar v0, Scalar v1)
{
    auto const ulp = std::nextafter(v_max, std::numeric_limits<Scalar>::infinity()) - v_max;
    auto const excess_ulps = (peaks.speed - v_max) / ulp;
    CAPTURE(v_max, traj.disposition().realized_acceleration, traj.duration(), q1, v0, v1, peaks.speed, excess_ulps);
    CHECK(peaks.speed <= v_max);
    CHECK(peaks.acceleration <= traj.disposition().realized_acceleration);
    CHECK(traj.evaluate(Scalar{0}).position[0] == Scalar{0});
    CHECK(traj.evaluate(Scalar{0}).velocity[0] == v0);
    CHECK(traj.evaluate(traj.duration()).position[0] == q1);
    CHECK(traj.evaluate(traj.duration()).velocity[0] == v1);
}

}

TEMPLATE_TEST_CASE("Trapezoidal: velocity stays within the limit at every representable instant around each phase switch",
                   "[trajectory][trapezoidal]", float, double)
{
    using Scalar = TestType;
    using traj_t = ctrlpp::trapezoidal_trajectory<Scalar>;
    struct limits
    {
        Scalar v_max;
        Scalar a_max;
    };
    struct ends
    {
        Scalar v0;
        Scalar v1;
    };
    constexpr std::array<limits, 8> limit_pairs{{{Scalar{1}, Scalar{1}},
                                                 {Scalar{5}, Scalar{10}},
                                                 {Scalar{2}, Scalar{3}},
                                                 {static_cast<Scalar>(0.7), static_cast<Scalar>(1.3)},
                                                 {Scalar{10}, Scalar{100}},
                                                 {Scalar{1}, Scalar{5}},
                                                 {Scalar{40}, Scalar{20}},
                                                 {static_cast<Scalar>(1e-3), static_cast<Scalar>(1e-2)}}};
    constexpr Scalar half{0.5};
    constexpr std::array<ends, 7> fractions{
        {{0, 0}, {1, 0}, {0, 1}, {0, half}, {0, -half}, {half, 0}, {-half, 0}}};
    constexpr std::int32_t seeded_pairs = 256;
    std::mt19937 engine{std::is_same_v<Scalar, float> ? 102u : 101u};
    for (auto const l : limit_pairs) {
        for (auto const sigma : {Scalar{1}, Scalar{-1}}) {
            for (std::int32_t k = 0; k < 7 + seeded_pairs; ++k) {
                auto const f = (k < 7) ? fractions[static_cast<std::size_t>(k)]
                                       : ends{seeded_fraction<Scalar>(engine), seeded_fraction<Scalar>(engine)};
                auto const v0 = sigma * f.v0 * l.v_max;
                auto const v1 = sigma * f.v1 * l.v_max;
                auto const q1 = sigma * Scalar{10} * l.v_max;
                auto const created = traj_t::create({.q0 = 0, .q1 = q1, .v_max = l.v_max, .a_max = l.a_max, .v0 = v0, .v1 = v1});
                REQUIRE(created.has_value());
                auto const& traj = created.value();
                auto peaks = peaks_around_switches(traj);
                if (k < 7) {
                    sample_grid(traj, peaks);
                }
                require_within_limits(traj, peaks, l.v_max, q1, v0, v1);
                for (auto const stretch : {static_cast<Scalar>(1.5), Scalar{3}}) {
                    auto rescaled = traj;
                    if (rescaled.can_rescale_to(stretch * traj.duration()).has_value()) {
                        REQUIRE(rescaled.rescale_to(stretch * traj.duration()).has_value());
                        require_within_limits(rescaled, peaks_around_switches(rescaled), l.v_max, q1, v0, v1);
                    }
                }
            }
        }
    }
}

TEST_CASE("Trapezoidal: an acceleration ramp from a nonzero boundary velocity stays within the limit at its last instant",
          "[trajectory][trapezoidal]")
{
    constexpr double v_max = 0.006846007648171031;
    auto const traj = built({.q0 = 0.35790432359834429,
                             .q1 = 9621.0167335908081,
                             .v_max = v_max,
                             .a_max = 0.20062093968092909,
                             .v0 = 0.0028366887302119395,
                             .v1 = 0.006388618899210774});
    auto const last = traj.evaluate(std::nextafter(traj.phase_durations()[0], 0.0));
    CAPTURE(last.velocity[0]);
    CHECK(std::abs(last.velocity[0]) <= v_max);
}

TEMPLATE_TEST_CASE("Trapezoidal: the end sample reports the acceleration of the last phase the profile runs",
                   "[trajectory][trapezoidal]", float, double)
{
    using Scalar = TestType;
    using traj_t = ctrlpp::trapezoidal_trajectory<Scalar>;
    for (auto const sigma : {Scalar{1}, Scalar{-1}}) {
        CAPTURE(sigma);
        auto const cruise_end = traj_t::create({.q0 = 0, .q1 = sigma * Scalar{10}, .v_max = 1, .a_max = 1, .v0 = 0, .v1 = sigma});
        REQUIRE(cruise_end.has_value());
        REQUIRE(cruise_end.value().duration() == static_cast<Scalar>(10.5));
        auto const at_end = cruise_end.value().evaluate(static_cast<Scalar>(10.5));
        auto const before_end = cruise_end.value().evaluate(std::nextafter(static_cast<Scalar>(10.5), Scalar{0}));
        CHECK(at_end.acceleration[0] == Scalar{0});
        CHECK(at_end.acceleration[0] == before_end.acceleration[0]);

        auto const ramp_end = traj_t::create({.q0 = 0, .q1 = sigma * static_cast<Scalar>(0.5), .v_max = 1, .a_max = 1, .v0 = 0, .v1 = sigma});
        REQUIRE(ramp_end.has_value());
        auto const& ramp = ramp_end.value();
        REQUIRE(ramp.phase_durations()[1] == Scalar{0});
        REQUIRE(ramp.phase_durations()[2] == Scalar{0});
        auto const ramp_last = ramp.evaluate(ramp.duration());
        CHECK(ramp_last.acceleration[0] == sigma);
        CHECK(ramp_last.acceleration[0] == ramp.evaluate(std::nextafter(ramp.duration(), Scalar{0})).acceleration[0]);

        auto const q0 = sigma * static_cast<Scalar>(0.1);
        auto const q1 = sigma * static_cast<Scalar>(10.3);
        auto const offset = traj_t::create({.q0 = q0, .q1 = q1, .v_max = 1, .a_max = 1, .v0 = 0, .v1 = sigma});
        REQUIRE(offset.has_value());
        CHECK(offset.value().evaluate(offset.value().duration()).position[0] == q1);
        CHECK(offset.value().evaluate(offset.value().duration()).velocity[0] == sigma);
    }
}

namespace
{

template <typename Scalar>
auto raising_command() -> typename ctrlpp::trapezoidal_trajectory<Scalar>::config
{
    return {.q0 = Scalar{0},
            .q1 = static_cast<Scalar>(0.3),
            .v_max = Scalar{1},
            .a_max = static_cast<Scalar>(0.2),
            .v0 = static_cast<Scalar>(0.1),
            .v1 = static_cast<Scalar>(0.7)};
}

}

TEMPLATE_TEST_CASE("Trapezoidal: a command that needs more than the acceleration limit is refused by default",
                   "[trajectory][trapezoidal]", float, double)
{
    using traj_t = ctrlpp::trapezoidal_trajectory<TestType>;
    auto cfg = raising_command<TestType>();
    auto const by_default = traj_t::create(cfg);
    REQUIRE_FALSE(by_default.has_value());
    CHECK(by_default.error() == ctrlpp::trajectory_error::acceleration_limit_infeasible);

    cfg.acceleration_policy = ctrlpp::acceleration_limit_policy::refuse;
    auto const refused = traj_t::create(cfg);
    REQUIRE_FALSE(refused.has_value());
    CHECK(refused.error() == ctrlpp::trajectory_error::acceleration_limit_infeasible);
}

// h = 0.3, v0 = 0.1, v1 = 0.7 need a h >= (v1^2 - v0^2) / 2 = 0.24, so the commanded 0.2 is raised to 0.8 and the
// profile is the single ramp (v1 - v0) / a = 0.75. Each ramp duration is two terms summing to it, and four roundings
// separate them, the bound triangular_ramp_duration resolves its residual by; how they round is the platform's, as a
// fused multiply-add rounds once where separate operations round twice.
TEMPLATE_TEST_CASE("Trapezoidal: raise_to_feasible builds the raised profile to its rounding",
                   "[trajectory][trapezoidal]", float, double)
{
    using traj_t = ctrlpp::trapezoidal_trajectory<TestType>;
    auto cfg = raising_command<TestType>();
    cfg.acceleration_policy = ctrlpp::acceleration_limit_policy::raise_to_feasible;
    auto const raised = traj_t::create(cfg);
    REQUIRE(raised.has_value());
    auto const ramp = static_cast<TestType>(0.75);
    auto const resolution = TestType{4} * std::numeric_limits<TestType>::epsilon() * ramp;
    auto const phases = raised->phase_durations();
    CHECK_THAT(static_cast<double>(phases[0]), WithinAbs(static_cast<double>(ramp), static_cast<double>(resolution)));
    CHECK(phases[1] == TestType{0});
    CHECK_THAT(static_cast<double>(phases[2]), WithinAbs(0.0, static_cast<double>(resolution)));
    CHECK(raised->duration() == phases[0] + phases[1] + phases[2]);
    CHECK(raised->is_triangular());
    CHECK(raised->disposition().commanded_acceleration == cfg.a_max);
    CHECK(raised->disposition().realized_acceleration > cfg.a_max);

    cfg.a_max = raised->disposition().realized_acceleration;
    cfg.acceleration_policy = ctrlpp::acceleration_limit_policy::refuse;
    auto const at_realized = traj_t::create(cfg);
    REQUIRE(at_realized.has_value());
    CHECK(at_realized->phase_durations() == phases);
}

TEMPLATE_TEST_CASE("Trapezoidal: a command feasible at the acceleration limit builds alike under both policies",
                   "[trajectory][trapezoidal]", float, double)
{
    using Scalar = TestType;
    using traj_t = ctrlpp::trapezoidal_trajectory<Scalar>;
    typename traj_t::config cfg{.q0 = 0, .q1 = 10, .v_max = 5, .a_max = 2, .v0 = 1, .v1 = 2};
    auto const refusing = traj_t::create(cfg);
    cfg.acceleration_policy = ctrlpp::acceleration_limit_policy::raise_to_feasible;
    auto const raising = traj_t::create(cfg);
    REQUIRE(refusing.has_value());
    REQUIRE(raising.has_value());
    CHECK(refusing->disposition().realized_acceleration == refusing->disposition().commanded_acceleration);
    CHECK(raising->disposition().realized_acceleration == Scalar{2});
    CHECK(refusing->phase_durations() == raising->phase_durations());
    CHECK(refusing->duration() == raising->duration());
}

TEMPLATE_TEST_CASE("Trapezoidal: a command no acceleration realizes is unreachable under both policies",
                   "[trajectory][trapezoidal]", float, double)
{
    using Scalar = TestType;
    using traj_t = ctrlpp::trapezoidal_trajectory<Scalar>;
    for (auto const policy : {ctrlpp::acceleration_limit_policy::refuse, ctrlpp::acceleration_limit_policy::raise_to_feasible}) {
        auto const created = traj_t::create(
            {.q0 = 2, .q1 = 2, .v_max = 2, .a_max = 1, .v0 = Scalar{0.5}, .v1 = 0, .acceleration_policy = policy});
        REQUIRE_FALSE(created.has_value());
        CHECK(created.error() == ctrlpp::trajectory_error::unreachable_boundary_velocity);
    }
}

TEST_CASE("Trapezoidal: a request within fifteen roundings of the current duration keeps the profile", "[trajectory][trapezoidal]")
{
    // Recorded commands whose solve for a request one unit in the last place above the duration lands at the
    // current cruise velocity or above the velocity limit; the request is met by the profile as it stands.
    for(auto const& cfg :
            {ctrlpp::trapezoidal_trajectory<double>::config{
                     .q0 = 0.0, .q1 = -14.043226394098713, .v_max = 0.029092630834589302, .a_max = 0.23318000021244734, .v0 = -0.015224523854183982, .v1 = -0.027873009603477022},
                    ctrlpp::trapezoidal_trajectory<double>::config{
                            .q0 = 0.0, .q1 = -0.038633321130358209, .v_max = 2.1723006044670905, .a_max = 28.68003546973355, .v0 = -1.9523752474532412, .v1 = -1.490285676337348}})
    {
        auto profile = built(cfg);
        auto const duration = profile.duration();
        auto const phases = profile.phase_durations();
        auto const request = std::nextafter(duration, 2.0 * duration);
        CAPTURE(duration, request);
        REQUIRE(profile.can_rescale_to(request).has_value());
        REQUIRE(profile.rescale_to(request).has_value());
        CHECK(profile.duration() == duration);
        CHECK(profile.phase_durations() == phases);
    }
}

TEST_CASE("Trapezoidal: a request just past rounding of the current duration is unrepresentable", "[trajectory][trapezoidal]")
{
    // Recorded commands whose requests lie 28 and 103 units in the last place above the duration, past the
    // fifteen roundings that keep the profile. The solved cruise velocity rounds above the velocity limit, or the
    // plateau's discriminant to below zero, although every longer duration is reachable, so the request is refused
    // as unrepresentable rather than as unreachable.
    struct recorded
    {
        ctrlpp::trapezoidal_trajectory<double>::config cfg;
        double request;
    };
    for(auto const& r : {recorded{{.q0 = 0.0, .q1 = -22.649844610764493, .v_max = 13.109992242088527, .a_max = 49.026169647897014, .v0 = 7.5610278703317571, .v1 = -0.11039809766956529},
                                 2.1915414858870932},
                recorded{{.q0 = 0.0, .q1 = 19.249930556981752, .v_max = 2.3086589591425164, .a_max = 0.045845668207451902, .v0 = 0.0041808825696350296, .v1 = -1.8673950799132875},
                        111.3360108964652}})
    {
        auto profile = built(r.cfg);
        CAPTURE(profile.duration(), r.request);
        REQUIRE(r.request > profile.duration());
        auto const refused = profile.can_rescale_to(r.request);
        REQUIRE_FALSE(refused.has_value());
        CHECK(refused.error() == ctrlpp::trajectory_error::unrepresentable_duration);
        CHECK(profile.can_rescale_to(profile.duration() * (1.0 + 1e-9)).has_value());
    }
}

TEST_CASE("Trapezoidal: peak_velocity is the sampled peak after a valley rescale, cruise_velocity the cruise", "[trajectory][trapezoidal]")
{
    auto profile = built({.q0 = 0.0, .q1 = 10.0, .v_max = 3.0, .a_max = 1.0, .v0 = 1.5, .v1 = 0.5});
    REQUIRE(profile.peak_velocity() == profile.cruise_velocity());
    REQUIRE(profile.rescale_to(12.0).has_value());

    // The valley cruises below the entry velocity, so the peak is the boundary velocity at t = 0.
    REQUIRE(profile.cruise_velocity() < 1.5);
    REQUIRE(profile.peak_velocity() == 1.5);
    REQUIRE(sampled_peak_speed(profile) == std::abs(profile.peak_velocity()));

    // In the negative frame both carry the sign of the travel.
    auto mirrored = built({.q0 = 0.0, .q1 = -10.0, .v_max = 3.0, .a_max = 1.0, .v0 = -1.5, .v1 = -0.5});
    REQUIRE(mirrored.rescale_to(12.0).has_value());
    REQUIRE(mirrored.peak_velocity() == -1.5);
    REQUIRE(mirrored.cruise_velocity() == -profile.cruise_velocity());
}
