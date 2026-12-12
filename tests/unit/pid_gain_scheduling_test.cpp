#include "hardening_helpers.h"
#include "ctrlpp/pid.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <limits>
#include <utility>

using Catch::Matchers::WithinAbs;

namespace {

using SisoPid = ctrlpp::pid<double, 1>;
using Vec1 = ctrlpp::Vector<double, 1>;

constexpr double Ts = 0.01;
constexpr double tol = 1e-12;

Vec1 vec1(double v) { Vec1 r; r << v; return r; }

// Bound for comparing two outputs computed with a different operation order. Each of
// the arithmetic operations composing the output is rounded once per controller, so
// the accumulated forward error is bounded by twice the operation count times one
// unit in the last place at the working scale.
double output_continuity_tol(double scale)
{
    constexpr int arithmetic_ops = 8; // products/sums forming the PID output
    return 2.0 * arithmetic_ops * std::numeric_limits<double>::epsilon() * std::abs(scale);
}

}

// The integral state is stored in output units (each increment is ki*e*dt and enters
// the output directly), so its contribution to the output is already continuous across
// a Ki change. set_params must therefore leave the integral state untouched: rescaling
// the state by ki_old/ki_new would instead step the integral contribution.
TEST_CASE("set_params with a Ki change is bumpless (integral state unchanged)",
    "[pid][siso][gain-scheduling]")
{
    const double kp = 1.0, ki_old = 2.0, ki_new = 4.0;
    const double sp = 1.0, meas = 0.0;
    const double e = sp - meas; // setpoint weight b defaults to 1

    SisoPid::config_type cfg{};
    cfg.kp = vec1(kp);
    cfg.ki = vec1(ki_old);

    // Two controllers driven identically hold bit-identical state; one then changes Ki.
    auto ref = ctrlpp::test::constructed(SisoPid::create(cfg));
    auto sched = ctrlpp::test::constructed(SisoPid::create(cfg));
    for (int i = 0; i < 10; ++i) {
        REQUIRE(ref.compute(vec1(sp), vec1(meas), Ts).has_value());
        REQUIRE(sched.compute(vec1(sp), vec1(meas), Ts).has_value());
    }

    const double integral_before = sched.integral()[0];
    REQUIRE_THAT(integral_before, WithinAbs(ref.integral()[0], tol));

    SisoPid::config_type new_cfg = cfg;
    new_cfg.ki = vec1(ki_new);
    REQUIRE(sched.set_params(new_cfg).has_value());

    // Bumpless transfer: the stored integral (in output units) is not rescaled.
    REQUIRE_THAT(sched.integral()[0], WithinAbs(integral_before, tol));

    // On the next identical step the outputs differ only by the intended change in the
    // integral increment on the current error, (ki_new - ki_old)*e*dt, with no jump in
    // the accumulated integral contribution.
    const double u_ref = ctrlpp::test::commanded(ref.compute(vec1(sp), vec1(meas), Ts))[0];
    const double u_sched = ctrlpp::test::commanded(sched.compute(vec1(sp), vec1(meas), Ts))[0];
    const double expected_diff = (ki_new - ki_old) * e * Ts;

    REQUIRE_THAT(u_sched - u_ref, WithinAbs(expected_diff, output_continuity_tol(u_sched)));
}

TEST_CASE("set_params with Ki going to zero preserves the accumulated integral",
    "[pid][siso][gain-scheduling]")
{
    const double kp = 1.0, ki = 2.0;
    const double sp = 1.0, meas = 0.0;

    SisoPid::config_type cfg{};
    cfg.kp = vec1(kp);
    cfg.ki = vec1(ki);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));

    for (int i = 0; i < 10; ++i)
        REQUIRE(pid.compute(vec1(sp), vec1(meas), Ts).has_value());

    const double integral_before = pid.integral()[0];
    REQUIRE(integral_before != 0.0);

    // Turning integral action off must not clear the accumulated integral: that would
    // step the output. The integrator simply stops growing (increment is now zero)
    // while its stored contribution persists.
    SisoPid::config_type new_cfg = cfg;
    new_cfg.ki = vec1(0.0);
    REQUIRE(pid.set_params(new_cfg).has_value());
    REQUIRE_THAT(pid.integral()[0], WithinAbs(integral_before, tol));

    // A further step adds no increment and holds the integral, so the output is the
    // proportional term plus the retained integral contribution.
    const double u = ctrlpp::test::commanded(pid.compute(vec1(sp), vec1(meas), Ts))[0];
    REQUIRE_THAT(pid.integral()[0], WithinAbs(integral_before, tol));
    REQUIRE_THAT(u, WithinAbs(kp * (sp - meas) + integral_before, output_continuity_tol(u)));
}

// Astrom and Hagglund, "Advanced PID Control", 2006, Sec. 13.5, Eq. (13.25): a gain change keeps P + I invariant,
// I_new = I_old + kp_old (b_old sp - y) - kp_new (b_new sp - y), at the last cycle's setpoint and measurement.
TEST_CASE("set_params with a Kp change keeps P + I and the command continuous",
    "[pid][siso][gain-scheduling]")
{
    const double kp_old = 1.0, kp_new = 2.0, ki = 0.5;
    const double sp = 1.0, meas = 0.5;
    const double ep = sp - meas; // setpoint weight b defaults to 1

    SisoPid::config_type cfg{};
    cfg.kp = vec1(kp_old);
    cfg.ki = vec1(ki);

    auto ref = ctrlpp::test::constructed(SisoPid::create(cfg));
    auto sched = ctrlpp::test::constructed(SisoPid::create(cfg));
    for (int i = 0; i < 20; ++i) {
        REQUIRE(ref.compute(vec1(sp), vec1(meas), Ts).has_value());
        REQUIRE(sched.compute(vec1(sp), vec1(meas), Ts).has_value());
    }

    const double integral_before = sched.integral()[0];

    SisoPid::config_type new_cfg = cfg;
    new_cfg.kp = vec1(kp_new);
    REQUIRE(sched.set_params(new_cfg).has_value());

    REQUIRE_THAT(sched.integral()[0], WithinAbs(integral_before + (kp_old - kp_new) * ep, output_continuity_tol(integral_before)));

    const double u_ref = ctrlpp::test::commanded(ref.compute(vec1(sp), vec1(meas), Ts))[0];
    const double u_sched = ctrlpp::test::commanded(sched.compute(vec1(sp), vec1(meas), Ts))[0];
    REQUIRE_THAT(u_sched, WithinAbs(u_ref, output_continuity_tol(u_ref)));
}

TEST_CASE("set_params with set-point weighting is bumpless at a settled operating point",
    "[pid][siso][gain-scheduling]")
{
    SisoPid::config_type cfg{};
    cfg.kp = vec1(1.0);
    cfg.ki = vec1(1.0);
    cfg.b = vec1(0.5);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));
    REQUIRE(pid.set_integral(vec1(15.0)).has_value());
    const double u_before = ctrlpp::test::commanded(pid.compute(vec1(10.0), vec1(10.0), Ts))[0];
    REQUIRE(u_before == 10.0);

    for (const auto& [kp, b] : {std::pair{2.0, 0.5}, std::pair{2.0, 1.0}, std::pair{0.5, 0.25}}) {
        CAPTURE(kp, b);
        SisoPid::config_type new_cfg = cfg;
        new_cfg.kp = vec1(kp);
        new_cfg.b = vec1(b);
        REQUIRE(pid.set_params(new_cfg).has_value());
        const double u_after = ctrlpp::test::commanded(pid.compute(vec1(10.0), vec1(10.0), Ts))[0];
        REQUIRE_THAT(u_after, WithinAbs(u_before, output_continuity_tol(u_before)));
    }
}

// Without integral action nothing would ever decay a re-seeded integral, so a P-only controller keeps no
// integral and returns kp_new * e after a Kp change, at zero error included.
TEST_CASE("set_params leaves a channel without integral action unseeded",
    "[pid][siso][gain-scheduling]")
{
    SisoPid::config_type cfg{};
    cfg.kp = vec1(1.0);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));
    REQUIRE(pid.compute(vec1(1.0), vec1(0.0), Ts).has_value());

    SisoPid::config_type new_cfg = cfg;
    new_cfg.kp = vec1(3.0);
    REQUIRE(pid.set_params(new_cfg).has_value());
    REQUIRE(pid.integral()[0] == 0.0);
    for (const double e : {1.0, 0.5, 0.0}) {
        CAPTURE(e);
        REQUIRE(ctrlpp::test::commanded(pid.compute(vec1(e), vec1(0.0), Ts))[0] == 3.0 * e);
    }
}

TEST_CASE("set_params refuses a gain whose bumpless integral overflows and changes nothing",
    "[pid][siso][gain-scheduling]")
{
    SisoPid::config_type cfg{};
    cfg.kp = vec1(1.0);
    cfg.ki = vec1(1.0);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));
    REQUIRE(pid.compute(vec1(0.0), vec1(-1e300), Ts).has_value());
    const double integral_before = pid.integral()[0];

    SisoPid::config_type new_cfg = cfg;
    new_cfg.kp = vec1(-1e300);
    const auto refused = pid.set_params(new_cfg);
    REQUIRE_FALSE(refused.has_value());
    REQUIRE(refused.error() == ctrlpp::pid_config_error::non_finite_integral);
    REQUIRE(pid.integral()[0] == integral_before);
    REQUIRE(pid.params().kp[0] == 1.0);
}

TEST_CASE("params() returns current config after set_params",
    "[pid][siso][gain-scheduling]")
{
    SisoPid::config_type cfg{};
    cfg.kp = vec1(1.0);
    cfg.ki = vec1(0.5);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));

    SisoPid::config_type new_cfg = cfg;
    new_cfg.kp = vec1(3.0);
    new_cfg.ki = vec1(1.5);
    REQUIRE(pid.set_params(new_cfg).has_value());

    REQUIRE_THAT(pid.params().kp[0], WithinAbs(3.0, tol));
    REQUIRE_THAT(pid.params().ki[0], WithinAbs(1.5, tol));
}

TEST_CASE("set_integral sets integral to known value",
    "[pid][siso][integral-management]")
{
    SisoPid::config_type cfg{};
    cfg.kp = vec1(1.0);
    cfg.ki = vec1(1.0);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));

    REQUIRE(pid.set_integral(vec1(5.0)).has_value());
    REQUIRE_THAT(pid.integral()[0], WithinAbs(5.0, tol));

    // Next output should include this integral
    auto u = ctrlpp::test::commanded(pid.compute(vec1(1.0), vec1(0.0), Ts));
    // P=1*1=1, I=5.0 + ki*e*dt = 5.01, D=0
    REQUIRE_THAT(u[0], WithinAbs(6.01, tol));
}

TEST_CASE("freeze_integral prevents integral growth",
    "[pid][siso][integral-management]")
{
    SisoPid::config_type cfg{};
    cfg.kp = vec1(1.0);
    cfg.ki = vec1(1.0);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));

    // Accumulate some integral
    REQUIRE(pid.compute(vec1(1.0), vec1(0.0), Ts).has_value());
    double integral_val = pid.integral()[0];

    // Freeze
    pid.freeze_integral(true);

    // Run 10 more steps -- integral should not change
    for (int i = 0; i < 10; ++i)
        REQUIRE(pid.compute(vec1(1.0), vec1(0.0), Ts).has_value());

    REQUIRE_THAT(pid.integral()[0], WithinAbs(integral_val, tol));

    // Unfreeze
    pid.freeze_integral(false);

    // Integral should resume
    REQUIRE(pid.compute(vec1(1.0), vec1(0.0), Ts).has_value());
    REQUIRE(pid.integral()[0] > integral_val);
}

TEST_CASE("set_params from Ki=0 to Ki!=0 leaves the zero integral in place",
    "[pid][siso][gain-scheduling][edge-case]")
{
    SisoPid::config_type cfg{};
    cfg.kp = vec1(1.0);
    cfg.ki = vec1(0.0);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));

    // Run some steps with Ki=0 -> integral never accumulates, stays 0
    for (int i = 0; i < 10; ++i)
        REQUIRE(pid.compute(vec1(1.0), vec1(0.0), Ts).has_value());
    REQUIRE_THAT(pid.integral()[0], WithinAbs(0.0, tol));

    // Enabling integral action does not touch the (zero) integral state; it simply
    // starts accumulating from where it was.
    SisoPid::config_type new_cfg = cfg;
    new_cfg.ki = vec1(2.0);
    REQUIRE(pid.set_params(new_cfg).has_value());

    REQUIRE_THAT(pid.integral()[0], WithinAbs(0.0, tol));

    // Now integral should accumulate with new Ki
    REQUIRE(pid.compute(vec1(1.0), vec1(0.0), Ts).has_value());
    REQUIRE_THAT(pid.integral()[0], WithinAbs(2.0 * 1.0 * Ts, tol));
}

TEST_CASE("ISA form set_params with a Ti change is bumpless",
    "[pid][siso][gain-scheduling][isa]")
{
    using IsaPid = ctrlpp::pid<double, 1, ctrlpp::isa_form>;
    const double kp = 2.0, ti_old = 4.0, ti_new = 2.0;
    const double sp = 1.0, meas = 0.0;
    const double e = sp - meas;
    // Internal integral gain in ISA form is Kp/Ti.
    const double ki_int_old = kp / ti_old; // 0.5
    const double ki_int_new = kp / ti_new; // 1.0

    IsaPid::config_type cfg{};
    cfg.kp = vec1(kp);
    cfg.ki = vec1(ti_old);
    cfg.kd = vec1(0.0);

    auto ref = ctrlpp::test::constructed(IsaPid::create(cfg));
    auto sched = ctrlpp::test::constructed(IsaPid::create(cfg));
    for (int i = 0; i < 10; ++i) {
        REQUIRE(ref.compute(vec1(sp), vec1(meas), Ts).has_value());
        REQUIRE(sched.compute(vec1(sp), vec1(meas), Ts).has_value());
    }

    const double integral_before = sched.integral()[0];
    REQUIRE_THAT(integral_before, WithinAbs(ref.integral()[0], tol));

    IsaPid::config_type new_cfg = cfg;
    new_cfg.ki = vec1(ti_new);
    REQUIRE(sched.set_params(new_cfg).has_value());

    // The stored integral (output units) is not rescaled when Ti changes.
    REQUIRE_THAT(sched.integral()[0], WithinAbs(integral_before, tol));

    const double u_ref = ctrlpp::test::commanded(ref.compute(vec1(sp), vec1(meas), Ts))[0];
    const double u_sched = ctrlpp::test::commanded(sched.compute(vec1(sp), vec1(meas), Ts))[0];
    const double expected_diff = (ki_int_new - ki_int_old) * e * Ts;

    REQUIRE_THAT(u_sched - u_ref, WithinAbs(expected_diff, output_continuity_tol(u_sched)));
}

TEST_CASE("repeated set_params never rescales the integral state",
    "[pid][siso][gain-scheduling][edge-case]")
{
    SisoPid::config_type cfg{};
    cfg.kp = vec1(1.0);
    cfg.ki = vec1(1.0);
    auto pid = ctrlpp::test::constructed(SisoPid::create(cfg));

    // Accumulate integral = Ki*e*dt*5 = 1.0*1.0*0.01*5 = 0.05
    for (int i = 0; i < 5; ++i)
        REQUIRE(pid.compute(vec1(1.0), vec1(0.0), Ts).has_value());
    const double integral_before = pid.integral()[0];
    REQUIRE_THAT(integral_before, WithinAbs(0.05, tol));

    // Doubling Ki does not halve the stored integral: the state is in output units and
    // is left untouched, so the integral contribution stays continuous.
    SisoPid::config_type new_cfg = cfg;
    new_cfg.ki = vec1(2.0);
    REQUIRE(pid.set_params(new_cfg).has_value());
    REQUIRE_THAT(pid.integral()[0], WithinAbs(integral_before, tol));

    // Halving Ki back likewise leaves the stored integral in place.
    SisoPid::config_type newer_cfg = cfg;
    newer_cfg.ki = vec1(1.0);
    REQUIRE(pid.set_params(newer_cfg).has_value());
    REQUIRE_THAT(pid.integral()[0], WithinAbs(integral_before, tol));
}
