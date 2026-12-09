#include "ctrlpp/mpc.h"

#include "ctrlpp/mpc/osqp_solver.h"

#include "ctrlpp/mpc/detail/osqp_refine.h"
#include "ctrlpp/mpc/detail/osqp_interop.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <osqp.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <limits>
#include <cstddef>
#include <cstdint>
#include <algorithm>

namespace
{

constexpr std::size_t NX = 4;
constexpr std::size_t NU = 2;
constexpr double dt = 0.1;
constexpr double state_bound = 5.0;
constexpr std::int32_t default_max_iter = 4000;

using refine_mpc = ctrlpp::mpc<double, NX, NU, ctrlpp::osqp_solver>;
using tracking_mpc = ctrlpp::mpc<double, 2, 1, ctrlpp::osqp_solver>;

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

ctrlpp::discrete_state_space<double, 2, 1, 2> make_tracking_plant()
{
    const Eigen::Matrix2d A = (Eigen::Matrix2d() << 1.0, dt, 0.0, 1.0).finished();
    const Eigen::Vector2d B(0.5 * dt * dt, dt);
    return {A, B, Eigen::Matrix2d::Identity(), Eigen::Vector2d::Zero()};
}

ctrlpp::mpc_config<double, 2, 1> make_unweighted_tracking_config()
{
    ctrlpp::mpc_config<double, 2, 1> cfg{};
    cfg.horizon = 20;
    cfg.Q = Eigen::Matrix2d::Identity();
    cfg.R = Eigen::Matrix<double, 1, 1>::Constant(0.1);
    cfg.u_min = Eigen::Matrix<double, 1, 1>::Constant(-3.0);
    cfg.u_max = Eigen::Matrix<double, 1, 1>::Constant(3.0);
    cfg.x_min = Eigen::Vector2d(-5.0, -2.0);
    cfg.x_max = Eigen::Vector2d(5.0, 2.0);
    cfg.soft_linear_penalty = 0.0;
    return cfg;
}

ctrlpp::osqp_solver make_unrefined_solver()
{
    return ctrlpp::osqp_solver{ctrlpp::osqp_options{.refine = false}};
}

ctrlpp::osqp_solver make_solver_at_osqp_scaling(bool refine)
{
    return ctrlpp::osqp_solver{ctrlpp::osqp_options{.refine = refine, .scaling = 10}};
}

ctrlpp::qp_result<double> make_result(ctrlpp::solve_status status, double base, std::int32_t iterations, double solve_time)
{
    ctrlpp::qp_result<double> result;
    result.status = status;
    result.x = Eigen::Vector2d(base, base + 1.0);
    result.y = Eigen::Vector2d(base + 2.0, base + 3.0);
    result.objective = base + 4.0;
    result.primal_residual = base + 5.0;
    result.dual_residual = base + 6.0;
    result.iterations = iterations;
    result.solve_time = solve_time;
    return result;
}

void check_same_iterate(const ctrlpp::qp_result<double>& merged, const ctrlpp::qp_result<double>& kept)
{
    CHECK(merged.x == kept.x);
    CHECK(merged.y == kept.y);
    CHECK(merged.objective == kept.objective);
    CHECK(merged.primal_residual == kept.primal_residual);
    CHECK(merged.dual_residual == kept.dual_residual);
}

ctrlpp::qp_problem<double> make_box_qp()
{
    ctrlpp::qp_problem<double> problem{};
    problem.P.resize(2, 2);
    problem.P.setIdentity();
    problem.q = Eigen::Vector2d::Zero();
    problem.A.resize(2, 2);
    problem.A.setIdentity();
    problem.l = Eigen::Vector2d::Constant(-1.0);
    problem.u = Eigen::Vector2d::Constant(1.0);
    return problem;
}

ctrlpp::expected<void, ctrlpp::osqp_setup_error> setup_with(double eps_abs, double refine_eps_rel, bool refine)
{
    ctrlpp::osqp_solver solver{ctrlpp::osqp_options{.eps_abs = eps_abs, .refine = refine, .refine_eps_rel = refine_eps_rel}};
    return solver.setup(make_box_qp());
}

struct cold_solve
{
    ctrlpp::Vector<double, NU> input;
    std::int32_t iterations;
};

cold_solve solve_cold(const Eigen::Vector4d& x, const ctrlpp::osqp_options& options)
{
    auto controller = refine_mpc::create(make_double_integrator(), make_soft_bounded_config(), ctrlpp::osqp_solver{options});
    REQUIRE(controller.has_value());
    auto u = controller->solve(x);
    REQUIRE(u.has_value());
    return {u->input, controller->diagnostics().iterations};
}

ctrlpp::detail::osqp_workspace setup_box_workspace(OSQPInt max_iter)
{
    const auto problem = make_box_qp();
    ctrlpp::detail::osqp_sparse_matrix p_upper = problem.P.triangularView<Eigen::Upper>();
    ctrlpp::detail::osqp_sparse_matrix a = problem.A;
    auto p_csc = ctrlpp::detail::make_csc(p_upper);
    auto a_csc = ctrlpp::detail::make_csc(a);
    // The linear term moves the optimum onto a bound, so a solve limited to one iteration cannot converge.
    Eigen::VectorXd q = Eigen::Vector2d(-2.0, 0.5);
    Eigen::VectorXd l = problem.l;
    Eigen::VectorXd u = problem.u;

    const ctrlpp::detail::osqp_settings settings{OSQPSettings_new()};
    REQUIRE(settings);
    osqp_set_default_settings(settings.get());
    settings->verbose = 0;
    settings->eps_rel = 1e-3;
    settings->warm_starting = 0;
    settings->polishing = 1;
    settings->max_iter = max_iter;

    OSQPSolver* solver = nullptr;
    const OSQPInt exit_flag = osqp_setup(&solver, &p_csc, q.data(), &a_csc, l.data(), u.data(), 2, 2, settings.get());
    ctrlpp::detail::osqp_workspace workspace{solver};
    REQUIRE(exit_flag == 0);
    return workspace;
}

ctrlpp::qp_result<double> refine_checking_settings(OSQPSolver& solver)
{
    osqp_solve(&solver);
    const auto first = ctrlpp::detail::read_osqp_result(solver, 2, 2);
    const OSQPSettings before = *solver.settings;
    auto merged = ctrlpp::detail::refine(solver, first, 1e-6, 2, 2);
    CHECK(solver.settings->eps_rel == before.eps_rel);
    CHECK(solver.settings->warm_starting == before.warm_starting);
    CHECK(solver.settings->max_iter == before.max_iter);
    return merged;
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

TEST_CASE("a refined solve is returned only when accepted, and a rejected one is reported as inaccurate with the first iterate", "[mpc][osqp][refine][status]")
{
    using enum ctrlpp::solve_status;
    const auto second_status = GENERATE(optimal, solved_inaccurate, infeasible, unbounded, max_iterations, time_limit, non_convex, error, invalid_backend_result);
    CAPTURE(static_cast<std::int32_t>(second_status));
    const bool accepted = second_status == optimal;

    const auto first = make_result(optimal, 1.0, 40, 0.25);
    const auto second = make_result(second_status, 10.0, 60, 0.5);
    const auto merged = ctrlpp::detail::merge_refined(first, second, accepted);

    CHECK(merged.status == (accepted ? optimal : solved_inaccurate));
    check_same_iterate(merged, accepted ? second : first);
    CHECK(merged.iterations == 100);
    CHECK(merged.solve_time == 0.75);
}

TEST_CASE("a refine rejected despite an optimal second status is still reported as inaccurate with the first iterate", "[mpc][osqp][refine][status]")
{
    const auto first = make_result(ctrlpp::solve_status::optimal, 1.0, 40, 0.25);
    const auto second = make_result(ctrlpp::solve_status::optimal, 10.0, 60, 0.5);
    const auto merged = ctrlpp::detail::merge_refined(first, second, false);

    CHECK(merged.status == ctrlpp::solve_status::solved_inaccurate);
    check_same_iterate(merged, first);
    CHECK(merged.iterations == 100);
    CHECK(merged.solve_time == 0.75);
}

TEST_CASE("the refine also runs without a linear slack weight and is no less accurate for it", "[mpc][osqp][refine]")
{
    const auto sys = make_tracking_plant();
    const auto cfg = make_unweighted_tracking_config();
    const Eigen::Vector2d target(10.0, 0.0);

    auto refined = tracking_mpc::create(sys, cfg, ctrlpp::osqp_solver{});
    auto unrefined = tracking_mpc::create(sys, cfg, make_unrefined_solver());
    auto reference = tracking_mpc::create(sys, cfg, ctrlpp::osqp_solver{ctrlpp::osqp_options{.eps_abs = 1e-10, .eps_rel = 1e-10, .max_iter = 200000, .refine = false}});
    REQUIRE(refined.has_value());
    REQUIRE(unrefined.has_value());
    REQUIRE(reference.has_value());

    Eigen::Vector2d x = Eigen::Vector2d::Zero();
    std::int64_t refined_iterations = 0;
    std::int64_t unrefined_iterations = 0;
    double refined_error = 0.0;
    double unrefined_error = 0.0;
    for(std::int32_t step = 0; step < 80; ++step)
    {
        auto u = refined->solve(x, target);
        auto u_unrefined = unrefined->solve(x, target);
        auto u_reference = reference->solve(x, target);
        REQUIRE(u.has_value());
        REQUIRE(u_unrefined.has_value());
        REQUIRE(u_reference.has_value());
        CHECK(u->status == ctrlpp::solve_result_status::converged);

        refined_iterations += refined->diagnostics().iterations;
        unrefined_iterations += unrefined->diagnostics().iterations;
        refined_error = std::max(refined_error, (u->input - u_reference->input).lpNorm<Eigen::Infinity>());
        unrefined_error = std::max(unrefined_error, (u_unrefined->input - u_reference->input).lpNorm<Eigen::Infinity>());
        x = sys.A * x + sys.B * u->input;
    }
    CHECK(refined_iterations > unrefined_iterations);
    CHECK(refined_error <= unrefined_error + 1e-9);
}

TEST_CASE("the refine's iterations are reported and never exceed twice the iteration budget", "[mpc][osqp][refine][cost]")
{
    const auto sys = make_double_integrator();
    const auto cfg = make_soft_bounded_config();
    // At the default scaling of 2 the refine can fire here without moving u0 past 1e-6, so the case runs at OSQP's own 10.
    auto driver = refine_mpc::create(sys, cfg, make_solver_at_osqp_scaling(true));
    REQUIRE(driver.has_value());

    Eigen::Vector4d x(1.0, 0.0, -0.5, 0.0);
    std::int32_t changed_steps = 0;
    for(std::int32_t step = 0; step < 50; ++step)
    {
        auto u = driver->solve(x);
        REQUIRE(u.has_value());
        CAPTURE(step, driver->diagnostics().iterations);
        CHECK(driver->diagnostics().iterations <= 2 * default_max_iter);

        // Warm-started controllers diverge in history once the refine has fired, so the comparison is made
        // between cold controllers that share the current state and nothing else.
        auto refined = refine_mpc::create(sys, cfg, make_solver_at_osqp_scaling(true));
        auto unrefined = refine_mpc::create(sys, cfg, make_solver_at_osqp_scaling(false));
        REQUIRE(refined.has_value());
        REQUIRE(unrefined.has_value());
        auto u_refined = refined->solve(x);
        auto u_unrefined = unrefined->solve(x);
        REQUIRE(u_refined.has_value());
        REQUIRE(u_unrefined.has_value());

        const std::int32_t refined_iterations = refined->diagnostics().iterations;
        const std::int32_t unrefined_iterations = unrefined->diagnostics().iterations;
        CAPTURE(refined_iterations, unrefined_iterations);
        CHECK(refined_iterations <= 2 * default_max_iter);
        if((u_refined->input - u_unrefined->input).lpNorm<Eigen::Infinity>() > 1e-6)
        {
            ++changed_steps;
            CHECK(refined_iterations > unrefined_iterations);
        }
        else
            CHECK(refined_iterations == unrefined_iterations);
        x = sys.A * x + sys.B * u->input;
    }
    CHECK(changed_steps >= 1);
}

TEST_CASE("the refine does not re-solve when its tolerance does not tighten the caller's", "[mpc][osqp][refine][tighten]")
{
    const auto sys = make_double_integrator();
    auto driver = refine_mpc::create(sys, make_soft_bounded_config(), make_unrefined_solver());
    REQUIRE(driver.has_value());

    Eigen::Vector4d x(1.0, 0.0, -0.5, 0.0);
    std::int32_t refined_steps = 0;
    for(std::int32_t step = 0; step < 50; ++step)
    {
        const cold_solve unrefined = solve_cold(x, {.refine = false});
        const cold_solve equal = solve_cold(x, {.refine_eps_rel = 1e-3});
        const cold_solve looser = solve_cold(x, {.refine_eps_rel = 1e-2});
        const cold_solve tighter = solve_cold(x, {});
        CAPTURE(step, unrefined.iterations, equal.iterations, looser.iterations, tighter.iterations);
        CHECK(equal.input == unrefined.input);
        CHECK(equal.iterations == unrefined.iterations);
        CHECK(looser.input == unrefined.input);
        CHECK(looser.iterations == unrefined.iterations);
        if(tighter.iterations > unrefined.iterations)
            ++refined_steps;

        auto u = driver->solve(x);
        REQUIRE(u.has_value());
        x = sys.A * x + sys.B * u->input;
    }
    CHECK(refined_steps >= 1);
}

TEST_CASE("the refine's iterations at the default scaling are reported and never exceed twice the budget", "[mpc][osqp][refine][cost]")
{
    const auto sys = make_double_integrator();
    auto driver = refine_mpc::create(sys, make_soft_bounded_config(), ctrlpp::osqp_solver{});
    REQUIRE(driver.has_value());

    Eigen::Vector4d x(1.0, 0.0, -0.5, 0.0);
    std::int32_t refined_steps = 0;
    for(std::int32_t step = 0; step < 50; ++step)
    {
        const cold_solve refined = solve_cold(x, {});
        const cold_solve unrefined = solve_cold(x, {.refine = false});
        CAPTURE(step, refined.iterations, unrefined.iterations);
        CHECK(refined.iterations >= unrefined.iterations);
        CHECK(refined.iterations <= 2 * default_max_iter);
        if(refined.iterations == unrefined.iterations)
            CHECK(refined.input == unrefined.input);
        else
            ++refined_steps;

        auto u = driver->solve(x);
        REQUIRE(u.has_value());
        CHECK(driver->diagnostics().iterations <= 2 * default_max_iter);
        x = sys.A * x + sys.B * u->input;
    }
    CHECK(refined_steps >= 1);
}

TEST_CASE("the refine restores the solver's settings whether it keeps or discards the re-solve", "[mpc][osqp][refine][restore]")
{
    SECTION("kept")
    {
        const auto workspace = setup_box_workspace(default_max_iter);
        CHECK(refine_checking_settings(*workspace).status == ctrlpp::solve_status::optimal);
    }

    SECTION("discarded")
    {
        const auto workspace = setup_box_workspace(1);
        CHECK(refine_checking_settings(*workspace).status == ctrlpp::solve_status::solved_inaccurate);
    }
}

TEST_CASE("setup refuses a refine tolerance OSQP could not use", "[mpc][osqp][refine][settings]")
{
    const bool refine = GENERATE(true, false);
    CAPTURE(refine);

    SECTION("a negative or non-finite tolerance is refused")
    {
        const double unusable = GENERATE(-1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity());
        CAPTURE(unusable);
        const auto refused = setup_with(1e-3, unusable, refine);
        REQUIRE_FALSE(refused.has_value());
        CHECK(refused.error() == ctrlpp::osqp_setup_error::setup_failed);
    }

    SECTION("a zero tolerance is refused when the absolute tolerance is zero too")
    {
        const auto refused = setup_with(0.0, 0.0, refine);
        REQUIRE_FALSE(refused.has_value());
        CHECK(refused.error() == ctrlpp::osqp_setup_error::setup_failed);
    }

    SECTION("a zero tolerance is accepted beside a positive absolute tolerance")
    {
        CHECK(setup_with(1e-3, 0.0, refine).has_value());
    }
}
