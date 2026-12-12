#include "ctrlpp/mpc.h"
#include "ctrlpp/mpc/osqp_solver.h"
#include "ctrlpp/nmpc.h"
#include "ctrlpp/mpc/nlopt_solver.h"
#include "ctrlpp/model/state_space.h"
#include "ctrlpp/control/dare.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <cstddef>
#include <algorithm>

namespace
{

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

auto double_integrator_dynamics = [](const Eigen::Vector2d& x, const Eigen::Matrix<double, 1, 1>& u) -> Eigen::Vector2d
{ return Eigen::Vector2d{x(0) + dt * x(1) + 0.5 * dt * dt * u(0), x(1) + dt * u(0)}; };

using OsqpMpc = ctrlpp::mpc<double, NX, NU, ctrlpp::osqp_solver>;
using NloptSolver = ctrlpp::nlopt_solver<double>;
using NmpcDI = ctrlpp::nmpc_dynamic<double, NX, NU, NloptSolver, decltype(double_integrator_dynamics)>;

} // namespace

TEST_CASE("linear mpc closed-loop convergence - double integrator", "[mpc][closedloop]")
{
    auto sys = make_double_integrator();

    ctrlpp::mpc_config<double, NX, NU> cfg{
            .horizon = 10,
            .Q = Eigen::Matrix2d::Identity(),
            .R = (Eigen::Matrix<double, 1, 1>() << 0.01).finished(),
            .u_min = (Eigen::Matrix<double, 1, 1>() << -10.0).finished(),
            .u_max = (Eigen::Matrix<double, 1, 1>() << 10.0).finished(),
    };

    auto controller_result = OsqpMpc::create(sys, cfg);
    REQUIRE(controller_result.has_value());
    auto& controller = *controller_result;

    Eigen::Vector2d x{5.0, 0.0};
    Eigen::Vector2d x_ref{0.0, 0.0};

    for(int step = 0; step < 200; ++step)
    {
        auto u = controller.solve(x, x_ref);
        REQUIRE(u.has_value());
        REQUIRE(std::isfinite(u->input(0)));
        x = sys.A * x + sys.B * u.value().input;
        REQUIRE(std::isfinite(x(0)));
        REQUIRE(std::isfinite(x(1)));
    }

    CHECK(x.norm() < 0.1);
}

TEST_CASE("nonlinear mpc closed-loop convergence - double integrator", "[nmpc][closedloop]")
{
    ctrlpp::nmpc_config<double, NX, NU> cfg{
            .horizon = 10,
            .Q = 10.0 * Eigen::Matrix2d::Identity(),
            .R = 0.1 * Eigen::Matrix<double, 1, 1>::Identity(),
            .u_min = (Eigen::Matrix<double, 1, 1>() << -10.0).finished(),
            .u_max = (Eigen::Matrix<double, 1, 1>() << 10.0).finished(),
    };

    auto controller_result = NmpcDI::create(double_integrator_dynamics, cfg);
    REQUIRE(controller_result.has_value());
    auto& controller = *controller_result;

    Eigen::Vector2d x{5.0, 0.0};

    for(int step = 0; step < 200; ++step)
    {
        auto u = controller.solve(x);
        REQUIRE(u.has_value());
        x = double_integrator_dynamics(x, u->input);
    }

    CHECK(x.norm() < 0.5);
}

TEST_CASE("linear mpc trajectory tracking with reference change", "[mpc][closedloop]")
{
    auto sys = make_double_integrator();

    ctrlpp::mpc_config<double, NX, NU> cfg{
            .horizon = 10,
            .Q = Eigen::Matrix2d::Identity(),
            .R = (Eigen::Matrix<double, 1, 1>() << 0.01).finished(),
            .u_min = (Eigen::Matrix<double, 1, 1>() << -10.0).finished(),
            .u_max = (Eigen::Matrix<double, 1, 1>() << 10.0).finished(),
    };

    auto controller_result = OsqpMpc::create(sys, cfg);
    REQUIRE(controller_result.has_value());
    auto& controller = *controller_result;

    Eigen::Vector2d x{0.0, 0.0};
    Eigen::Vector2d ref1{0.0, 0.0};
    Eigen::Vector2d ref2{3.0, 0.0};

    // Phase 1: regulate to origin for 100 steps
    for(int step = 0; step < 100; ++step)
    {
        auto u = controller.solve(x, ref1);
        REQUIRE(u.has_value());
        x = sys.A * x + sys.B * u.value().input;
    }

    CHECK(x.norm() < 0.1);

    // Phase 2: track new reference for 200 steps
    for(int step = 100; step < 300; ++step)
    {
        auto u = controller.solve(x, ref2);
        REQUIRE(u.has_value());
        x = sys.A * x + sys.B * u.value().input;
    }

    CHECK((x - ref2).norm() < 0.1);
}

namespace
{

// The Riccati difference equation of the unconstrained finite-horizon problem, solved backwards from P_N = Qf; its
// first gain gives the exact optimal first input (Borrelli, Bemporad & Morari 2017, Sec. 8.3, Eqs. (8.23)-(8.24),
// p. 166). The common factor 1/2 of the controllers' cost does not move the minimizer.
auto finite_horizon_gain(const Eigen::Matrix2d& A, const Eigen::Vector2d& B, const Eigen::Matrix2d& Q, double R, const Eigen::Matrix2d& Qf, int horizon) -> Eigen::RowVector2d
{
    Eigen::Matrix2d P = Qf;
    Eigen::RowVector2d K = Eigen::RowVector2d::Zero();
    for(int k = 0; k < horizon; ++k)
    {
        K = (B.transpose() * P * A) / (R + (B.transpose() * P * B)(0, 0));
        P = Q + A.transpose() * P * (A - B * K);
    }
    return K;
}

}

TEST_CASE("unconstrained linear mpc with the default terminal cost applies the LQR law", "[mpc][closedloop][oracle]")
{
    const auto sys = make_double_integrator();
    const Eigen::Matrix2d Q = Eigen::Vector2d(10.0, 1.0).asDiagonal();
    const double R = 0.1;
    const ctrlpp::mpc_config<double, NX, NU> cfg{.horizon = 10, .Q = Q, .R = Eigen::Matrix<double, 1, 1>::Constant(R)};
    auto controller = OsqpMpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.eps_abs = 1e-10, .eps_rel = 1e-10, .max_iter = 100000}});
    REQUIRE(controller.has_value());

    // The algebraic Riccati solution is a fixed point of the difference equation, so with it as the terminal cost every
    // stage's gain is the LQR gain (Borrelli, Bemporad & Morari 2017, Sec. 8.5, Eqs. (8.32)-(8.33), p. 168).
    const auto riccati = ctrlpp::dare<double, NX, NU>(sys.A, sys.B, Q, Eigen::Matrix<double, 1, 1>::Constant(R));
    REQUIRE(riccati.has_value());
    const Eigen::RowVector2d K = finite_horizon_gain(sys.A, sys.B, Q, R, riccati->P, 1);

    for(const Eigen::Vector2d& x : {Eigen::Vector2d{1.0, 0.0}, Eigen::Vector2d{-0.5, 2.0}, Eigen::Vector2d{3.0, -1.0}})
    {
        const auto u = controller->solve(x);
        REQUIRE(u.has_value());
        const double expected = -(K * x)(0);
        CHECK_THAT(u->input(0), Catch::Matchers::WithinAbs(expected, 1e-7 * (1.0 + std::abs(expected))));
    }
}

TEST_CASE("nmpc on a linear plant applies the finite-horizon Riccati input on every closed-loop step", "[nmpc][closedloop][oracle]")
{
    const auto sys = make_double_integrator();
    const Eigen::Matrix2d Q = Eigen::Matrix2d::Identity();
    const double R = 0.1;
    const Eigen::Matrix2d Qf = 5.0 * Eigen::Matrix2d::Identity();
    constexpr int horizon = 10;
    ctrlpp::nmpc_config<double, NX, NU> cfg{.horizon = horizon, .Q = Q, .R = Eigen::Matrix<double, 1, 1>::Constant(R), .Qf = Qf};
    const ctrlpp::nlopt_settings<double> tight{.ftol_rel = 1e-12, .xtol_rel = 1e-12, .max_eval = 5000};
    auto controller = NmpcDI::create(double_integrator_dynamics, cfg, NloptSolver{tight});
    REQUIRE(controller.has_value());
    const Eigen::RowVector2d K = finite_horizon_gain(sys.A, sys.B, Q, R, Qf, horizon);

    Eigen::Vector2d x{1.0, 0.5};
    double worst = 0.0;
    for(int step = 0; step < 20; ++step)
    {
        const auto u = controller->solve(x);
        REQUIRE(u.has_value());
        worst = std::max(worst, std::abs(u->input(0) + (K * x)(0)));
        x = sys.A * x + sys.B * u->input;
    }
    CHECK(worst < 1e-5);
}
