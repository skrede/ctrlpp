#include "ctrlpp/mpc.h"
#include "ctrlpp/mpc/osqp_solver.h"

#include <Eigen/Dense>

#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <cstdint>
#include <algorithm>

namespace
{

constexpr std::size_t NX = 4;
constexpr std::size_t NU = 2;
constexpr double dt = 0.1;
constexpr double state_bound = 5.0;

using refine_mpc = ctrlpp::mpc<double, NX, NU, ctrlpp::osqp_solver>;

ctrlpp::discrete_state_space<double, NX, NU, NX> make_double_integrator()
{
    Eigen::Matrix4d A = Eigen::Matrix4d::Identity();
    A(0, 1) = dt;
    A(2, 3) = dt;
    Eigen::Matrix<double, 4, 2> B = Eigen::Matrix<double, 4, 2>::Zero();
    B(0, 0) = 0.5 * dt * dt;
    B(1, 0) = dt;
    B(2, 1) = 0.5 * dt * dt;
    B(3, 1) = dt;
    return {A, B, Eigen::Matrix4d::Identity(), Eigen::Matrix<double, 4, 2>::Zero()};
}

ctrlpp::mpc_config<double, NX, NU> make_soft_bounded_config()
{
    ctrlpp::mpc_config<double, NX, NU> cfg{};
    cfg.horizon = 20;
    cfg.Q = Eigen::Matrix4d::Identity();
    cfg.R = 0.1 * Eigen::Matrix2d::Identity();
    cfg.u_min = Eigen::Vector2d::Constant(-1.0);
    cfg.u_max = Eigen::Vector2d::Constant(1.0);
    cfg.x_min = Eigen::Vector4d::Constant(-state_bound);
    cfg.x_max = Eigen::Vector4d::Constant(state_bound);
    return cfg;
}

}

TEST_CASE("the default solver returns the first input as accurately with the default linear weight as without it when no bound is active", "[mpc][osqp][refine][default-tolerance]")
{
    const auto sys = make_double_integrator();
    const auto weighted_cfg = make_soft_bounded_config();
    auto quadratic_only_cfg = weighted_cfg;
    quadratic_only_cfg.soft_linear_penalty = 0.0;

    auto weighted = refine_mpc::create(sys, weighted_cfg, ctrlpp::osqp_solver{});
    auto quadratic_only = refine_mpc::create(sys, quadratic_only_cfg, ctrlpp::osqp_solver{});
    REQUIRE(weighted.has_value());
    REQUIRE(quadratic_only.has_value());

    Eigen::Vector4d x(1.0, 0.0, -0.5, 0.0);
    double largest_gap = 0.0;
    for(std::int32_t step = 0; step < 50; ++step)
    {
        auto u = weighted->solve(x);
        auto reference = quadratic_only->solve(x);
        REQUIRE(u.has_value());
        REQUIRE(reference.has_value());
        CHECK(u->status == ctrlpp::solve_result_status::converged);
        CHECK(reference->status == ctrlpp::solve_result_status::converged);
        largest_gap = std::max(largest_gap, (u->input - reference->input).lpNorm<Eigen::Infinity>());

        x = sys.A * x + sys.B * u->input;
        REQUIRE(x.cwiseAbs().maxCoeff() < state_bound);
    }
    CHECK(largest_gap <= 1e-4);
}
