#include "ctrlpp/mpc.h"
#include "ctrlpp/expected.h"
#include "ctrlpp/mpc/osqp_solver.h"
#include "ctrlpp/model/propagate.h"

#include <Eigen/Dense>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <span>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <algorithm>
#include <type_traits>

namespace
{

using Catch::Matchers::WithinAbs;

constexpr std::size_t NX = 2;
constexpr std::size_t NU = 1;
constexpr double dt = 0.1;

auto make_double_integrator() -> ctrlpp::discrete_state_space<double, NX, NU, NX>
{
    Eigen::Matrix2d A;
    A << 1.0, dt, 0.0, 1.0;
    Eigen::Vector2d B;
    B << 0.5 * dt * dt, dt;
    Eigen::Matrix2d C = Eigen::Matrix2d::Identity();
    Eigen::Matrix<double, 2, 1> D = Eigen::Matrix<double, 2, 1>::Zero();
    return {A, B, C, D};
}

using OsqpMpc = ctrlpp::mpc<double, NX, NU, ctrlpp::osqp_solver>;

auto make_simple_qp() -> ctrlpp::qp_problem<double>
{
    Eigen::SparseMatrix<double> P(2, 2);
    P.insert(0, 0) = 1.0;
    P.insert(1, 1) = 1.0;
    P.makeCompressed();

    Eigen::SparseMatrix<double> A(2, 2);
    A.insert(0, 0) = 1.0;
    A.insert(1, 1) = 1.0;
    A.makeCompressed();

    return {.P = P, .q = Eigen::Vector2d::Zero(), .A = A, .l = Eigen::Vector2d::Constant(-1.0), .u = Eigen::Vector2d::Constant(1.0)};
}

constexpr double inf = std::numeric_limits<double>::infinity();
constexpr std::int32_t osqp_default_max_iter = 4000;

void require_every_solve_converges(OsqpMpc& controller, const ctrlpp::discrete_state_space<double, NX, NU, NX>& sys, std::int32_t budget)
{
    Eigen::Vector2d x{1.0, 0.0};
    for(int step = 0; step < 20; ++step)
    {
        auto u = controller.solve(x);
        REQUIRE(u.has_value());
        CHECK(u->status == ctrlpp::solve_result_status::converged);
        CHECK(controller.diagnostics().iterations < budget);
        x = ctrlpp::propagate(sys, x, u->input);
    }
}

auto example_config() -> ctrlpp::mpc_config<double, NX, NU>
{
    return {
            .horizon = 20,
            .Q = Eigen::Vector2d(10.0, 1.0).asDiagonal(),
            .R = Eigen::Matrix<double, 1, 1>::Identity(),
            .u_min = Eigen::Matrix<double, 1, 1>::Constant(-1.0),
            .u_max = Eigen::Matrix<double, 1, 1>::Constant(1.0),
            .x_min = Eigen::Vector2d(-inf, -2.0),
            .x_max = Eigen::Vector2d(inf, 2.0),
    };
}

struct trajectory_violation
{
    double input_overshoot;
    double equality_residual;
};

trajectory_violation violation_of(const OsqpMpc& controller, const ctrlpp::discrete_state_space<double, NX, NU, NX>& sys, const Eigen::Vector2d& x0, double u_bound)
{
    auto traj = controller.trajectory();
    REQUIRE(traj.has_value());
    auto& [states, inputs] = *traj;
    trajectory_violation v{0.0, (states.front() - x0).lpNorm<Eigen::Infinity>()};
    for(std::size_t k = 0; k < inputs.size(); ++k)
    {
        v.input_overshoot = std::max(v.input_overshoot, std::abs(inputs[k](0)) - u_bound);
        v.equality_residual = std::max(v.equality_residual, (states[k + 1] - sys.A * states[k] - sys.B * inputs[k]).lpNorm<Eigen::Infinity>());
    }
    return v;
}

using ScalarMpc = ctrlpp::mpc<double, 1, 1, ctrlpp::osqp_solver>;
using Scalar1 = Eigen::Matrix<double, 1, 1>;

ctrlpp::discrete_state_space<double, 1, 1, 1> make_scalar_integrator()
{
    return {Scalar1::Ones(), Scalar1::Ones(), Scalar1::Ones(), Scalar1::Zero()};
}

// x+ = x + u with x <= 1 over one step: tracking 10 from 0, or regulating from 10, the hard bound's multiplier is 8,
// so the soft optimum is x1 = 1 + max(0, (8 - w) / (2 + rho)).
ctrlpp::expected<ScalarMpc, ScalarMpc::construction_error> make_scalar_bounded_mpc(double linear_penalty, double quadratic_penalty)
{
    ctrlpp::mpc_config<double, 1, 1> cfg{
            .horizon = 1,
            .Q = Scalar1::Ones(),
            .R = Scalar1::Ones(),
            .Qf = Scalar1::Ones(),
            .x_max = Scalar1::Ones(),
            .soft_penalty = quadratic_penalty,
            .soft_linear_penalty = linear_penalty,
    };
    return ScalarMpc::create(make_scalar_integrator(), cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.eps_abs = 1e-10, .eps_rel = 1e-10, .max_iter = 100000}});
}

double scalar_bound_excess(double linear_penalty, double quadratic_penalty)
{
    return std::max(0.0, (8.0 - linear_penalty) / (2.0 + quadratic_penalty));
}

void check_converges_from_beyond_soft_bounds(double start, double linear_penalty)
{
    const auto sys = make_double_integrator();
    const ctrlpp::mpc_config<double, NX, NU> cfg{
            .horizon = 10,
            .Q = Eigen::Matrix2d::Identity(),
            .R = Eigen::Matrix<double, 1, 1>::Constant(0.1),
            .x_min = Eigen::Vector2d::Constant(-5.0),
            .x_max = Eigen::Vector2d::Constant(5.0),
            .soft_linear_penalty = linear_penalty,
    };
    auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{});
    REQUIRE(controller.has_value());

    Eigen::Vector2d x{start, 0.0};
    for(std::int32_t step = 0; step < 30; ++step)
    {
        auto u = controller->solve(x);
        CAPTURE(start, linear_penalty, step, controller->diagnostics().iterations);
        REQUIRE(u.has_value());
        CHECK(u->status == ctrlpp::solve_result_status::converged);
        x = sys.A * x + sys.B * u->input;
    }
}

ctrlpp::qp_result<double> solve_active_box_qp(ctrlpp::osqp_solver solver)
{
    REQUIRE(solver.setup(make_simple_qp()).has_value());
    return solver.solve({.q = Eigen::Vector2d{2.0, -3.0}, .l = Eigen::Vector2d::Constant(-1.0), .u = Eigen::Vector2d::Constant(1.0), .warm_x = {}, .warm_y = {}});
}

void require_identical_solves(ctrlpp::osqp_solver lhs, ctrlpp::osqp_solver rhs)
{
    const auto a = solve_active_box_qp(std::move(lhs));
    const auto b = solve_active_box_qp(std::move(rhs));
    REQUIRE(a.status == ctrlpp::solve_status::optimal);
    CHECK(a.status == b.status);
    CHECK(a.iterations == b.iterations);
    CHECK(a.x == b.x);
    CHECK(a.y == b.y);
}

} // namespace

TEST_CASE("osqp_solver setup reports setup failure as an expected error", "[mpc][osqp]")
{
    static_assert(
            std::is_same_v<decltype(std::declval<ctrlpp::osqp_solver&>().setup(std::declval<const ctrlpp::qp_problem<double>&>())), ctrlpp::expected<void, ctrlpp::osqp_setup_error>>,
            "setup must return ctrlpp::expected<void, osqp_setup_error>");

    auto problem = make_simple_qp();

    SECTION("well-formed problem sets up successfully")
    {
        ctrlpp::osqp_solver solver;
        auto result = solver.setup(problem);
        REQUIRE(result.has_value());
    }

    SECTION("rejected solver settings surface as setup_failed instead of a throw")
    {
        // OSQP validates settings inside osqp_setup; a negative absolute
        // tolerance fails that validation deterministically.
        ctrlpp::osqp_solver solver{ctrlpp::osqp_options{.eps_abs = -1.0}};
        auto result = solver.setup(problem);
        REQUIRE_FALSE(result.has_value());
        CHECK(result.error() == ctrlpp::osqp_setup_error::setup_failed);
    }

    SECTION("an iteration budget below one is refused as setup_failed")
    {
        for(const std::int32_t budget : {std::int32_t{0}, std::int32_t{-1}})
        {
            ctrlpp::osqp_solver solver{ctrlpp::osqp_options{.max_iter = budget}};
            auto result = solver.setup(problem);
            REQUIRE_FALSE(result.has_value());
            CHECK(result.error() == ctrlpp::osqp_setup_error::setup_failed);
        }
    }

    SECTION("a negative scaling count is refused as setup_failed and zero is accepted")
    {
        ctrlpp::osqp_solver negative{ctrlpp::osqp_options{.scaling = -1}};
        auto refused = negative.setup(problem);
        REQUIRE_FALSE(refused.has_value());
        CHECK(refused.error() == ctrlpp::osqp_setup_error::setup_failed);

        ctrlpp::osqp_solver unscaled{ctrlpp::osqp_options{.scaling = 0}};
        REQUIRE(unscaled.setup(problem).has_value());
    }

    SECTION("a setup that fails after OSQP has allocated leaves the solver reusable")
    {
        // osqp_setup publishes its solver pointer before the allocations that
        // can fail, and its error paths free nothing, so the caller owns the
        // partially built solver. A NaN cost weight passes OSQP's up-front data
        // validation and fails later, once that allocation has happened --
        // unlike the rejected-settings case above, which fails before it.
        // Releasing it is what keeps the solver usable for a second setup;
        // under ASan/LSan, dropping the pointer instead shows up as a leak.
        auto nan_problem = make_simple_qp();
        nan_problem.P.coeffRef(0, 0) = std::numeric_limits<double>::quiet_NaN();
        nan_problem.P.makeCompressed();

        ctrlpp::osqp_solver solver;
        REQUIRE_FALSE(solver.setup(nan_problem).has_value());

        REQUIRE(solver.setup(make_simple_qp()).has_value());

        ctrlpp::qp_update<double> update{.q = Eigen::Vector2d::Zero(), .l = Eigen::Vector2d::Constant(-1.0), .u = Eigen::Vector2d::Constant(1.0), .warm_x = {}, .warm_y = {}};
        CHECK(solver.solve(update).status == ctrlpp::solve_status::optimal);
    }

    SECTION("solve_status stays a plain value on the solve path")
    {
        static_assert(std::is_same_v<decltype(ctrlpp::qp_result<double>{}.status), ctrlpp::solve_status>, "qp_result::status must stay a plain solve_status value");

        ctrlpp::osqp_solver solver;
        REQUIRE(solver.setup(problem).has_value());

        ctrlpp::qp_update<double> update{.q = Eigen::Vector2d::Zero(), .l = Eigen::Vector2d::Constant(-1.0), .u = Eigen::Vector2d::Constant(1.0), .warm_x = {}, .warm_y = {}};
        auto result = solver.solve(update);
        CHECK(result.status == ctrlpp::solve_status::optimal);
    }
}

TEST_CASE("osqp_solver built from osqp_options matches the positional constructor", "[mpc][osqp][settings]")
{
    require_identical_solves(ctrlpp::osqp_solver{1e-5, 1e-5, 2000, false, true, true}, ctrlpp::osqp_solver{ctrlpp::osqp_options{.eps_abs = 1e-5, .eps_rel = 1e-5, .max_iter = 2000}});
    require_identical_solves(ctrlpp::osqp_solver{}, ctrlpp::osqp_solver{ctrlpp::osqp_options{}});
}

TEST_CASE("mpc accepts a preset-injected solver", "[mpc][osqp]")
{
    auto sys = make_double_integrator();
    ctrlpp::mpc_config<double, NX, NU> cfg{
            .horizon = 10,
            .Q = Eigen::Matrix2d::Identity(),
            .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
    };

    // Third constructor argument injects a pre-configured solver; qp_preset::speed
    // builds it with polishing off. The closed-loop regulation must still hold.
    auto controller_result = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::qp_preset::speed});
    REQUIRE(controller_result.has_value());
    auto& controller = *controller_result;

    Eigen::Vector2d x{1.0, 0.0};
    for(int step = 0; step < 50; ++step)
    {
        auto u = controller.solve(x);
        REQUIRE(u.has_value());
        x = sys.A * x + sys.B * u.value().input;
    }
    CHECK(x.norm() < 0.1);
}

TEST_CASE("mpc with OSQP solver", "[mpc][osqp]")
{
    auto sys = make_double_integrator();
    constexpr int N = 10;

    SECTION("regulation drives state toward origin")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x{1.0, 0.0};
        double prev_norm = x.norm();

        // Simulate closed-loop for 50 steps
        int monotonic_after = 5; // allow transient in first few steps
        for(int step = 0; step < 50; ++step)
        {
            auto u = controller.solve(x);
            REQUIRE(u.has_value());
            x = sys.A * x + sys.B * u.value().input;

            double norm = x.norm();
            if(step >= monotonic_after)
            {
                CHECK(norm <= prev_norm + 1e-6);
            }
            prev_norm = norm;
        }

        CHECK(x.norm() < 0.1);
    }

    SECTION("setpoint tracking converges to reference")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x{0.0, 0.0};
        Eigen::Vector2d x_ref{2.0, 0.0};

        // First solve should produce non-zero control pushing toward reference
        auto u0 = controller.solve(x, x_ref);
        REQUIRE(u0.has_value());
        CHECK(std::abs(u0->input(0)) > 1e-6);

        // Simulate closed-loop for 50 steps
        for(int step = 0; step < 50; ++step)
        {
            auto u = controller.solve(x, x_ref);
            REQUIRE(u.has_value());
            x = sys.A * x + sys.B * u.value().input;
        }

        CHECK((x - x_ref).norm() < 0.1);
    }

    SECTION("input bounds are respected")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
                .u_min = (Eigen::Matrix<double, 1, 1>() << -0.5).finished(),
                .u_max = (Eigen::Matrix<double, 1, 1>() << 0.5).finished(),
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x{5.0, 0.0}; // large initial state to push solver hard

        for(int step = 0; step < 20; ++step)
        {
            auto u = controller.solve(x);
            REQUIRE(u.has_value());
            CHECK(u->input(0) >= -0.5 - 1e-4);
            CHECK(u->input(0) <= 0.5 + 1e-4);
            x = sys.A * x + sys.B * u.value().input;
        }
    }

    SECTION("soft state constraints allow feasible solution from outside bounds")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
                .x_min = (Eigen::Vector2d() << -5.0, -5.0).finished(),
                .x_max = (Eigen::Vector2d() << 5.0, 5.0).finished(),
                .hard_state_constraints = false,
        };

        Eigen::Vector2d x0{10.0, 0.0}; // outside state bounds

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;
        auto u = controller.solve(x0);
        REQUIRE(u.has_value());
    }

    SECTION("hard state constraints make out-of-bounds initial state infeasible")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
                .x_min = (Eigen::Vector2d() << -5.0, -5.0).finished(),
                .x_max = (Eigen::Vector2d() << 5.0, 5.0).finished(),
                .hard_state_constraints = true,
        };

        Eigen::Vector2d x0{10.0, 0.0}; // violates hard state bounds

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;
        auto result = controller.solve(x0);
        CHECK_FALSE(result.has_value());
    }

    SECTION("warm-starting reduces iterations on second solve")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x0{1.0, 0.0};

        // First solve (cold)
        auto r1 = controller.solve(x0);
        REQUIRE(r1.has_value());
        int iter1 = controller.diagnostics().iterations;

        // Simulate one step forward so state changes slightly
        Eigen::Vector2d x1 = sys.A * x0 + sys.B * r1.value().input;

        // Second solve with nearby state (warm-started from first)
        auto r2 = controller.solve(x1);
        REQUIRE(r2.has_value());
        int iter2 = controller.diagnostics().iterations;

        CHECK(iter2 <= iter1);
    }

    SECTION("diagnostics populated after successful solve")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x0{1.0, 0.0};
        auto result = controller.solve(x0);
        REQUIRE(result.has_value());

        auto diag = controller.diagnostics();
        CHECK(diag.iterations > 0);
        CHECK(diag.solve_time > 0.0);
        CHECK(diag.cost >= 0.0);
    }

    SECTION("trajectory returns consistent states and inputs")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x0{1.0, 0.0};
        auto result = controller.solve(x0);
        REQUIRE(result.has_value());

        auto traj = controller.trajectory();
        REQUIRE(traj.has_value());
        auto& [states, inputs] = *traj;
        REQUIRE(states.size() == static_cast<std::size_t>(N + 1));
        REQUIRE(inputs.size() == static_cast<std::size_t>(N));

        // states[0] should match x0
        CHECK_THAT(states[0](0), WithinAbs(x0(0), 1e-3));
        CHECK_THAT(states[0](1), WithinAbs(x0(1), 1e-3));

        // States should propagate approximately via dynamics
        for(int k = 0; k < N; ++k)
        {
            Eigen::Vector2d x_next = sys.A * states[static_cast<std::size_t>(k)] + sys.B * inputs[static_cast<std::size_t>(k)];
            CHECK_THAT(states[static_cast<std::size_t>(k + 1)](0), WithinAbs(x_next(0), 1e-2));
            CHECK_THAT(states[static_cast<std::size_t>(k + 1)](1), WithinAbs(x_next(1), 1e-2));
        }
    }

    SECTION("rate constraints limit control change between solves")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
                .u_min = (Eigen::Matrix<double, 1, 1>() << -5.0).finished(),
                .u_max = (Eigen::Matrix<double, 1, 1>() << 5.0).finished(),
                .du_max = (Eigen::Matrix<double, 1, 1>() << 0.2).finished(),
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x{5.0, 0.0};
        double u_prev = 0.0; // initial u_prev_ is zero in mpc

        for(int step = 0; step < 15; ++step)
        {
            auto u = controller.solve(x);
            REQUIRE(u.has_value());
            double u_cur = u->input(0);

            CHECK(std::abs(u_cur - u_prev) <= 0.2 + 1e-2);

            u_prev = u_cur;
            x = sys.A * x + sys.B * u.value().input;
        }
    }

    SECTION("DARE default Qf solves without explicit Qf")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N, .Q = Eigen::Matrix2d::Identity(), .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
                // Qf not specified -- DARE should compute it internally
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x0{1.0, 0.0};
        auto result = controller.solve(x0);
        REQUIRE(result.has_value());

        auto diag = controller.diagnostics();
        CHECK(diag.status == ctrlpp::solve_status::optimal);
    }

    SECTION("set_applied_input re-anchors the rate constraint")
    {
        ctrlpp::mpc_config<double, NX, NU> cfg{
                .horizon = N,
                .Q = Eigen::Matrix2d::Identity(),
                .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
                .u_min = (Eigen::Matrix<double, 1, 1>() << -5.0).finished(),
                .u_max = (Eigen::Matrix<double, 1, 1>() << 5.0).finished(),
                .du_max = (Eigen::Matrix<double, 1, 1>() << 0.2).finished(),
        };

        auto controller_result = OsqpMpc::create(sys, cfg);
        REQUIRE(controller_result.has_value());
        auto& controller = *controller_result;

        Eigen::Vector2d x{5.0, 0.0};

        // First solve anchors the rate window at the internal u_prev (zero).
        auto u0 = controller.solve(x);
        REQUIRE(u0.has_value());

        // Record a commanded input the caller actually applied; the next solve
        // must keep its input within du_max of that recorded value, not of the
        // solver's own last iterate.
        Eigen::Matrix<double, 1, 1> applied;
        applied << -3.0;
        controller.set_applied_input(applied);

        auto u1 = controller.solve(x);
        REQUIRE(u1.has_value());
        CHECK(std::abs(u1->input(0) - applied(0)) <= 0.2 + 1e-2);
    }
}

TEST_CASE("mpc on osqp_solver converges with an infinite bound side", "[mpc][osqp][infinity]")
{
    auto sys = make_double_integrator();
    ctrlpp::mpc_config<double, NX, NU> cfg{
            .horizon = 10,
            .Q = Eigen::Matrix2d::Identity(),
            .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
            .u_min = Eigen::Matrix<double, 1, 1>::Constant(-1.0),
            .u_max = Eigen::Matrix<double, 1, 1>::Constant(1.0),
    };

    SECTION("a one-sided state bound")
    {
        cfg.x_max = Eigen::Vector2d(5.0, 5.0);
        auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.max_iter = osqp_default_max_iter}});
        REQUIRE(controller.has_value());
        require_every_solve_converges(*controller, sys, osqp_default_max_iter);
    }

    SECTION("the regulation example's configuration")
    {
        auto controller = OsqpMpc::create(sys, example_config(), ctrlpp::osqp_solver{ctrlpp::qp_preset::speed});
        REQUIRE(controller.has_value());
        require_every_solve_converges(*controller, sys, osqp_default_max_iter);
    }

    SECTION("the observer example's state bounds with the default solver")
    {
        auto controller = OsqpMpc::create(sys, example_config());
        REQUIRE(controller.has_value());
        require_every_solve_converges(*controller, sys, osqp_default_max_iter);
    }

    SECTION("an infinite rate bound with finite input bounds")
    {
        cfg.du_max = Eigen::Matrix<double, 1, 1>::Constant(inf);
        auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.max_iter = osqp_default_max_iter}});
        REQUIRE(controller.has_value());
        require_every_solve_converges(*controller, sys, osqp_default_max_iter);
    }
}

TEST_CASE("osqp_solver solves a problem whose rows have an absent side", "[mpc][osqp][infinity]")
{
    auto problem = make_simple_qp();
    problem.l = Eigen::Vector2d(-inf, -1.0);
    problem.u = Eigen::Vector2d(inf, 1.0);

    ctrlpp::osqp_solver solver;
    REQUIRE(solver.setup(problem).has_value());
    ctrlpp::qp_update<double> update{.q = Eigen::Vector2d(1.0, -1.0), .l = problem.l, .u = problem.u, .warm_x = {}, .warm_y = {}};
    CHECK(solver.solve(update).status == ctrlpp::solve_status::optimal);
}

TEST_CASE("osqp_solver refuses an empty row and reports every refused update", "[mpc][osqp][infinity]")
{
    const auto make_update = [](const Eigen::Vector2d& l, const Eigen::Vector2d& u)
    { return ctrlpp::qp_update<double>{.q = Eigen::Vector2d(1.0, -1.0), .l = l, .u = u, .warm_x = {}, .warm_y = {}}; };

    SECTION("an impossible side is refused at setup")
    {
        const std::pair<double, double> empty_rows[] = {{-1e20, -inf}, {-inf, -inf}, {inf, inf}, {inf, 1.0}};
        for(const auto& [lower, upper] : empty_rows)
        {
            auto problem = make_simple_qp();
            problem.l(0) = lower;
            problem.u(0) = upper;
            ctrlpp::osqp_solver solver;
            auto result = solver.setup(problem);
            REQUIRE_FALSE(result.has_value());
            CHECK(result.error() == ctrlpp::osqp_setup_error::setup_failed);
        }
    }

    SECTION("an update OSQP refuses is an error, not the previous problem's answer")
    {
        ctrlpp::osqp_solver solver;
        REQUIRE(solver.setup(make_simple_qp()).has_value());
        REQUIRE(solver.solve(make_update(Eigen::Vector2d::Constant(-1.0), Eigen::Vector2d::Constant(1.0))).status == ctrlpp::solve_status::optimal);

        CHECK(solver.solve(make_update(Eigen::Vector2d(inf, -1.0), Eigen::Vector2d(inf, 1.0))).status == ctrlpp::solve_status::error);

        CHECK(solver.solve(make_update(Eigen::Vector2d(-inf, -1.0), Eigen::Vector2d(inf, 1.0))).status == ctrlpp::solve_status::optimal);
    }

    SECTION("a bound vector of the wrong length is an error and reaches no solve")
    {
        ctrlpp::osqp_solver solver;
        REQUIRE(solver.setup(make_simple_qp()).has_value());

        auto update = make_update(Eigen::Vector2d::Constant(-1.0), Eigen::Vector2d::Constant(1.0));
        update.l = Eigen::Vector3d::Constant(-1.0);
        auto result = solver.solve(update);
        CHECK(result.status == ctrlpp::solve_status::error);
        CHECK(result.iterations == 0);
    }
}

TEST_CASE("osqp_solver solve before setup is an error", "[mpc][osqp][infinity][no-workspace]")
{
    ctrlpp::osqp_solver solver;
    ctrlpp::qp_update<double> update{.q = Eigen::Vector2d::Zero(), .l = Eigen::Vector2d::Constant(-1.0), .u = Eigen::Vector2d::Constant(1.0), .warm_x = {}, .warm_y = {}};
    CHECK(solver.solve(update).status == ctrlpp::solve_status::error);
}

TEST_CASE("mpc on osqp_solver reports an infinite initial state instead of answering the previous one", "[mpc][osqp][infinity]")
{
    auto sys = make_double_integrator();
    auto controller = OsqpMpc::create(sys, example_config());
    REQUIRE(controller.has_value());

    const Eigen::Vector2d x{1.0, 0.0};
    auto first = controller->solve(x);
    REQUIRE(first.has_value());
    REQUIRE(first->status == ctrlpp::solve_result_status::converged);

    auto refused = controller->solve(Eigen::Vector2d(inf, 0.0));
    REQUIRE_FALSE(refused.has_value());
    CHECK(refused.error() == ctrlpp::solver_error::invalid_problem);

    auto next = controller->solve(x);
    REQUIRE(next.has_value());
    CHECK(next->status == ctrlpp::solve_result_status::converged);
}

TEST_CASE("mpc on osqp_solver reports the posed rows' violation of its returned primal", "[mpc][osqp][diagnostics]")
{
    constexpr double step = 0.05;
    Eigen::Matrix2d A;
    A << 1.0, step, 0.0, 1.0;
    Eigen::Vector2d B;
    B << 0.5 * step * step, step;
    const ctrlpp::discrete_state_space<double, NX, NU, NX> sys{A, B, Eigen::Matrix2d::Identity(), Eigen::Matrix<double, 2, 1>::Zero()};

    constexpr double u_bound = 1.0;
    ctrlpp::mpc_config<double, NX, NU> cfg{
            .horizon = 10,
            .Q = Eigen::Matrix2d::Identity(),
            .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
            .u_min = Eigen::Matrix<double, 1, 1>::Constant(-u_bound),
            .u_max = Eigen::Matrix<double, 1, 1>::Constant(u_bound),
    };
    const Eigen::Vector2d x0{5.0, 1.0};

    // Polishing would replace the iterate with the active set's exact solution and hide the tolerance-level overshoot.
    constexpr bool polishing = false;

    SECTION("loose tolerances report the input bound's overshoot")
    {
        auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.polishing = polishing}});
        REQUIRE(controller.has_value());
        auto u = controller->solve(x0);
        REQUIRE(u.has_value());
        REQUIRE(u->status == ctrlpp::solve_result_status::converged);

        auto v = violation_of(*controller, sys, x0, u_bound);
        auto reported = controller->diagnostics().max_constraint_violation;
        CHECK(reported > 1e-4);
        CHECK(v.input_overshoot > v.equality_residual);
        CHECK_THAT(reported, WithinAbs(v.input_overshoot, 1e-12));

        auto const& d = controller->diagnostics();
        CHECK_THAT(d.max_path_constraint_violation, WithinAbs(v.input_overshoot, 1e-12));
        CHECK(d.max_terminal_constraint_violation == 0.0);
        CHECK(d.total_slack == 0.0);
    }

    SECTION("tight tolerances report about zero")
    {
        auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.eps_abs = 1e-9, .eps_rel = 1e-9, .polishing = polishing}});
        REQUIRE(controller.has_value());
        REQUIRE(controller->solve(x0).has_value());

        auto v = violation_of(*controller, sys, x0, u_bound);
        auto reported = controller->diagnostics().max_constraint_violation;
        CHECK(reported < 1e-8);
        CHECK_THAT(reported, WithinAbs(std::max({v.input_overshoot, v.equality_residual, 0.0}), 1e-12));
    }
}

TEST_CASE("mpc on osqp_solver measures the stated state bounds and the slack that relaxes them", "[mpc][osqp][diagnostics]")
{
    auto sys = make_double_integrator();
    constexpr double x_bound = 5.0;
    ctrlpp::mpc_config<double, NX, NU> cfg{
            .horizon = 10,
            .Q = Eigen::Matrix2d::Identity(),
            .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
            .x_min = Eigen::Vector2d::Constant(-x_bound),
            .x_max = Eigen::Vector2d::Constant(x_bound),
            .hard_state_constraints = false,
    };
    const Eigen::Vector2d x0{10.0, 0.0};

    auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.eps_abs = 1e-9, .eps_rel = 1e-9, .polishing = false}});
    REQUIRE(controller.has_value());
    REQUIRE(controller->solve(x0).has_value());
    auto traj = controller->trajectory();
    REQUIRE(traj.has_value());
    auto const& states = traj->first;

    double overshoot = 0.0;
    double clamp_distance = 0.0;
    for(std::size_t k = 1; k < states.size(); ++k)
    {
        Eigen::Vector2d outside = states[k] - states[k].cwiseMax(-x_bound).cwiseMin(x_bound);
        overshoot = std::max(overshoot, outside.lpNorm<Eigen::Infinity>());
        clamp_distance += outside.lpNorm<1>();
    }

    auto const& d = controller->diagnostics();
    REQUIRE(overshoot > 1.0);
    CHECK_THAT(d.max_path_constraint_violation, WithinAbs(overshoot, 1e-12));
    CHECK_THAT(d.total_slack, WithinAbs(clamp_distance, 1e-6));
    CHECK(d.max_constraint_violation < 1e-6);
    CHECK(d.max_terminal_constraint_violation == 0.0);
}

TEST_CASE("mpc on osqp_solver reports the terminal set rows' violation of its returned primal", "[mpc][osqp][diagnostics]")
{
    auto sys = make_double_integrator();
    Eigen::Matrix<double, 4, 2> H;
    H << 1.0, 0.0, -1.0, 0.0, 0.0, 1.0, 0.0, -1.0;
    const Eigen::Vector4d h = Eigen::Vector4d::Constant(0.1);
    ctrlpp::mpc_config<double, NX, NU> cfg{
            .horizon = 15,
            .Q = Eigen::Matrix2d::Identity(),
            .R = (Eigen::Matrix<double, 1, 1>() << 0.1).finished(),
            .u_min = Eigen::Matrix<double, 1, 1>::Constant(-2.0),
            .u_max = Eigen::Matrix<double, 1, 1>::Constant(2.0),
            .terminal_constraint_set = ctrlpp::polytopic_set<double, NX>{H, h},
    };
    const Eigen::Vector2d x0{1.0, 0.0};

    const auto terminal_violation = [&](const OsqpMpc& controller)
    {
        auto traj = controller.trajectory();
        REQUIRE(traj.has_value());
        return std::max((H * traj->first.back() - h).maxCoeff(), 0.0);
    };

    SECTION("loose tolerances report the terminal rows' overshoot")
    {
        // The case needs a loose solution that overshoots the terminal set, which OSQP's own scaling of 10 gives here and the default of 2 does not.
        auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.polishing = false, .scaling = 10}});
        REQUIRE(controller.has_value());
        REQUIRE(controller->solve(x0).has_value());
        auto const reported = controller->diagnostics().max_terminal_constraint_violation;
        CHECK(reported > 1e-5);
        CHECK_THAT(reported, WithinAbs(terminal_violation(*controller), 1e-12));
        CHECK(controller->diagnostics().total_slack == 0.0);
    }

    SECTION("tight tolerances report about zero")
    {
        auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.eps_abs = 1e-9, .eps_rel = 1e-9, .polishing = false}});
        REQUIRE(controller.has_value());
        REQUIRE(controller->solve(x0).has_value());
        auto const reported = controller->diagnostics().max_terminal_constraint_violation;
        CHECK(reported < 1e-8);
        CHECK_THAT(reported, WithinAbs(terminal_violation(*controller), 1e-12));
    }
}

TEST_CASE("mpc on osqp_solver holds a soft state bound exactly once the linear weight exceeds its multiplier", "[mpc][osqp][exact-penalty]")
{
    constexpr double rho = 1e4;
    const Scalar1 origin = Scalar1::Zero();
    const Scalar1 reference = Scalar1::Constant(10.0);

    SECTION("tracking a constant reference beyond the bound")
    {
        for(double w : {0.0, 4.0, 7.9, 8.1, 1e3})
        {
            CAPTURE(w);
            auto controller = make_scalar_bounded_mpc(w, rho);
            REQUIRE(controller.has_value());
            auto out = controller->solve(origin, reference);
            REQUIRE(out.has_value());
            REQUIRE(out->status == ctrlpp::solve_result_status::converged);
            CHECK_THAT(out->input(0), WithinAbs(1.0 + scalar_bound_excess(w, rho), 1e-8));
        }
    }

    SECTION("a zero linear weight is the quadratic-only penalty")
    {
        auto controller = make_scalar_bounded_mpc(0.0, 1e2);
        REQUIRE(controller.has_value());
        auto out = controller->solve(origin, reference);
        REQUIRE(out.has_value());
        REQUIRE(out->status == ctrlpp::solve_result_status::converged);
        CHECK_THAT(out->input(0), WithinAbs(1.0 + 8.0 / 102.0, 1e-8));
    }

    SECTION("regulating from beyond the bound")
    {
        for(double w : {0.0, 1e3})
        {
            CAPTURE(w);
            auto controller = make_scalar_bounded_mpc(w, rho);
            REQUIRE(controller.has_value());
            auto out = controller->solve(reference);
            REQUIRE(out.has_value());
            REQUIRE(out->status == ctrlpp::solve_result_status::converged);
            CHECK_THAT(out->input(0), WithinAbs(-9.0 + scalar_bound_excess(w, rho), 1e-8));
        }
    }

    SECTION("tracking a reference trajectory beyond the bound")
    {
        auto controller = make_scalar_bounded_mpc(1e3, rho);
        REQUIRE(controller.has_value());
        const std::array<Scalar1, 2> trajectory{reference, reference};
        auto out = controller->solve(origin, std::span<const Scalar1>{trajectory});
        REQUIRE(out.has_value());
        REQUIRE(out->status == ctrlpp::solve_result_status::converged);
        CHECK_THAT(out->input(0), WithinAbs(1.0, 1e-8));
    }

    SECTION("the diagnostics report the slack below the multiplier")
    {
        auto controller = make_scalar_bounded_mpc(4.0, rho);
        REQUIRE(controller.has_value());
        auto out = controller->solve(origin, reference);
        REQUIRE(out.has_value());
        REQUIRE(out->status == ctrlpp::solve_result_status::converged);
        CHECK_THAT(controller->diagnostics().total_slack, WithinAbs(4.0 / 10002.0, 1e-8));
        CHECK(controller->diagnostics().max_terminal_constraint_violation == 0.0);
    }
}

TEST_CASE("mpc on osqp_solver weighs each state's slack with its own linear weight", "[mpc][osqp][exact-penalty]")
{
    using DecoupledMpc = ctrlpp::mpc<double, 2, 2, ctrlpp::osqp_solver>;
    const Eigen::Matrix2d identity = Eigen::Matrix2d::Identity();
    const ctrlpp::discrete_state_space<double, 2, 2, 2> sys{identity, identity, identity, Eigen::Matrix2d::Zero()};
    // Regulating x0_i toward the bound 1 with unit weights gives the hard multipliers mu_i = x0_i - 2, here (8, 2), so the
    // soft optimum is x1_i = 1 + max(0, (mu_i - w_i) / (2 + rho_i)).
    const Eigen::Vector2d x0{10.0, 4.0};
    ctrlpp::mpc_config<double, 2, 2> cfg{
            .horizon = 1,
            .Q = identity,
            .R = identity,
            .Qf = identity,
            .x_max = Eigen::Vector2d::Ones(),
            .soft_penalty = 1.0,
    };

    const auto require_x1 = [&](const Eigen::Vector2d& expected)
    {
        auto controller = DecoupledMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.eps_abs = 1e-10, .eps_rel = 1e-10, .max_iter = 100000}});
        REQUIRE(controller.has_value());
        auto out = controller->solve(x0);
        REQUIRE(out.has_value());
        REQUIRE(out->status == ctrlpp::solve_result_status::converged);
        const Eigen::Vector2d x1 = x0 + out->input;
        CHECK_THAT(x1(0), WithinAbs(expected(0), 1e-8));
        CHECK_THAT(x1(1), WithinAbs(expected(1), 1e-8));
    };

    SECTION("a uniform weight above both multipliers holds both bounds")
    {
        cfg.soft_linear_penalty = 9.0;
        require_x1({1.0, 1.0});
    }

    SECTION("a uniform weight between the multipliers gives way on the first state only")
    {
        cfg.soft_linear_penalty = 3.0;
        require_x1({1.0 + 5.0 / 3.0, 1.0});
    }

    SECTION("per-state weights each above their own multiplier hold both bounds")
    {
        cfg.soft_state_linear_penalty = Eigen::Vector2d{9.0, 3.0};
        require_x1({1.0, 1.0});
    }

    SECTION("a per-state weight below its own multiplier gives way on that state only")
    {
        cfg.soft_state_linear_penalty = Eigen::Vector2d{9.0, 1.0};
        require_x1({1.0, 1.0 + 1.0 / 3.0});
    }

    SECTION("per-state weights replace the uniform scalar")
    {
        cfg.soft_state_linear_penalty = Eigen::Vector2d{4.0, 3.0};
        require_x1({1.0 + 4.0 / 3.0, 1.0});
    }

    SECTION("zero per-state linear weights leave the per-state quadratic penalty")
    {
        cfg.soft_state_penalty = Eigen::Vector2d{1.0, 7.0};
        cfg.soft_state_linear_penalty = Eigen::Vector2d{0.0, 0.0};
        require_x1({1.0 + 8.0 / 3.0, 1.0 + 2.0 / 9.0});
    }
}

TEST_CASE("osqp_solver converges from a start beyond its soft state bounds at default settings", "[mpc][osqp][exact-penalty][scaling]")
{
    for(const double w : {0.0, 1e1, 1e2, 1e3, 1e4, 1e5})
        check_converges_from_beyond_soft_bounds(10.0, w);

    for(const double start : {6.0, 8.0, 12.0, 15.0, 20.0})
        for(const double w : {0.0, 1e2, 1e3})
            check_converges_from_beyond_soft_bounds(start, w);
}

namespace
{

auto repeated_solve_iterations(const ctrlpp::osqp_options& options) -> std::array<std::int32_t, 4>
{
    auto created = OsqpMpc::create(make_double_integrator(), example_config(), ctrlpp::osqp_solver{options});
    REQUIRE(created.has_value());
    std::array<std::int32_t, 4> iterations{};
    for(auto& count : iterations)
    {
        REQUIRE(created->solve(Eigen::Vector2d{1.0, 0.0}).has_value());
        count = created->diagnostics().iterations;
    }
    return iterations;
}

}

TEST_CASE("mpc on osqp_solver honors warm_starting = false", "[mpc][osqp][settings][warm-start]")
{
    const auto warm = repeated_solve_iterations(ctrlpp::osqp_options{});
    const auto cold = repeated_solve_iterations(ctrlpp::osqp_options{.warm_starting = false});

    // OSQP keeps its adapted rho across solves, so the cold solves need not repeat the first one's count exactly.
    CHECK(cold[0] == warm[0]);
    for(std::size_t k = 1; k < warm.size(); ++k)
    {
        CHECK(warm[k] < warm[0]);
        CHECK(cold[k] > warm[k]);
    }
}

TEST_CASE("osqp_options::check_termination sets the interval of OSQP's stopping test", "[mpc][osqp][settings]")
{
    const auto every_25 = repeated_solve_iterations(ctrlpp::osqp_options{});
    const auto every_1 = repeated_solve_iterations(ctrlpp::osqp_options{.check_termination = 1});

    for(const std::int32_t count : every_25)
        CHECK(count % 25 == 0);
    CHECK(every_1[1] < every_25[1]);
}

TEST_CASE("mpc on osqp_solver flags a budget-exhausted input outside the input box", "[mpc][osqp][diagnostics][budget]")
{
    auto cfg = example_config();
    cfg.Q = Eigen::Matrix2d::Identity();
    cfg.R(0, 0) = 0.1;
    cfg.x_min = Eigen::Vector2d::Constant(-6.0);
    cfg.x_max = Eigen::Vector2d::Constant(6.0);
    cfg.hard_state_constraints = true;
    auto controller = OsqpMpc::create(make_double_integrator(), cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.max_iter = 25}});
    REQUIRE(controller.has_value());

    auto u = controller->solve(Eigen::Vector2d{5.0, 2.0});

    REQUIRE(u.has_value());
    REQUIRE(u->status == ctrlpp::solve_result_status::budget_exhausted);
    const double overshoot = std::abs(u->input(0)) - 1.0;
    CHECK(overshoot > 0.0);
    CHECK(controller->diagnostics().max_path_constraint_violation >= overshoot);
}
