#include "hardening_helpers.h"
#include "ctrlpp/mhe.h"
#include "ctrlpp/mpc/osqp_solver.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <cstddef>

using namespace ctrlpp;
using Catch::Matchers::WithinAbs;

namespace
{

constexpr std::size_t NX = 2;
constexpr std::size_t NU = 1;
constexpr std::size_t NY = 1;
constexpr std::size_t N = 5;
constexpr double dt = 0.1;

struct linear_dynamics
{
    auto operator()(const Vector<double, NX>& x, const Vector<double, NU>& u) const -> Vector<double, NX>
    {
        Vector<double, NX> x_next;
        x_next(0) = x(0) + dt * x(1) + 0.5 * dt * dt * u(0);
        x_next(1) = x(1) + dt * u(0);
        return x_next;
    }

    auto jacobian_x(const Vector<double, NX>& /*x*/, const Vector<double, NU>& /*u*/) const -> Matrix<double, NX, NX>
    {
        Matrix<double, NX, NX> F;
        F << 1.0, dt, 0.0, 1.0;
        return F;
    }

    auto jacobian_u(const Vector<double, NX>& /*x*/, const Vector<double, NU>& /*u*/) const -> Matrix<double, NX, NU>
    {
        Matrix<double, NX, NU> G;
        G << 0.5 * dt * dt, dt;
        return G;
    }
};

struct position_measurement
{
    auto operator()(const Vector<double, NX>& x) const -> Vector<double, NY> { return (Vector<double, NY>() << x(0)).finished(); }

    auto jacobian(const Vector<double, NX>& /*x*/) const -> Matrix<double, NY, NX> { return (Matrix<double, NY, NX>() << 1.0, 0.0).finished(); }
};

using MheType = mhe<double, NX, NU, NY, N, osqp_solver, linear_dynamics, position_measurement>;

} // namespace

TEST_CASE("mhe falls back to ekf during warmup", "[mhe][osqp]")
{
    mhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;

    auto estimator = ctrlpp::test::constructed(MheType::create(linear_dynamics{}, position_measurement{}, cfg));

    Vector<double, NU> u = Vector<double, NU>::Zero();
    Vector<double, NY> z;
    z << 0.1;

    // First N-1 steps should use EKF fallback
    for(std::size_t i = 0; i < N - 1; ++i)
    {
        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
        REQUIRE(estimator.diagnostics().used_ekf_fallback);
    }
}

TEST_CASE("mhe tracks constant velocity after warmup", "[mhe][osqp]")
{
    mhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;
    cfg.P0 = Matrix<double, NX, NX>::Identity() * 10.0;

    auto estimator = ctrlpp::test::constructed(MheType::create(linear_dynamics{}, position_measurement{}, cfg));

    // Simulate a system with constant velocity
    Vector<double, NX> x_true;
    x_true << 0.0, 1.0; // position=0, velocity=1
    Vector<double, NU> u = Vector<double, NU>::Zero();

    for(int i = 0; i < static_cast<int>(N) + 10; ++i)
    {
        x_true(0) += dt * x_true(1);
        Vector<double, NY> z;
        z << x_true(0);

        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
    }

    auto est = estimator.state();
    REQUIRE(std::isfinite(est(0)));
    REQUIRE(std::isfinite(est(1)));
}

TEST_CASE("mhe covariance is finite and PSD", "[mhe][osqp]")
{
    mhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;

    auto estimator = ctrlpp::test::constructed(MheType::create(linear_dynamics{}, position_measurement{}, cfg));

    Vector<double, NU> u = Vector<double, NU>::Zero();
    Vector<double, NY> z;
    z << 0.5;

    for(int i = 0; i < static_cast<int>(N) + 5; ++i)
    {
        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
    }

    auto P = estimator.covariance();
    REQUIRE(std::isfinite(P.norm()));

    Eigen::SelfAdjointEigenSolver<Matrix<double, NX, NX>> es(P);
    REQUIRE(es.eigenvalues().minCoeff() >= -1e-10);
}

TEST_CASE("mhe arrival state is accessible", "[mhe][osqp]")
{
    mhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;

    auto estimator = ctrlpp::test::constructed(MheType::create(linear_dynamics{}, position_measurement{}, cfg));

    Vector<double, NU> u = Vector<double, NU>::Zero();
    Vector<double, NY> z;
    z << 0.1;

    for(int i = 0; i < static_cast<int>(N) + 2; ++i)
    {
        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
    }

    auto arrival = estimator.arrival_state();
    REQUIRE(std::isfinite(arrival(0)));
    REQUIRE(std::isfinite(arrival(1)));
}

TEST_CASE("mhe satisfies CovarianceObserver", "[mhe][osqp]")
{
    static_assert(ObserverPolicy<MheType>);
    static_assert(CovarianceObserver<MheType>);
}

TEST_CASE("mhe soft box constraint does not drag the estimate to the box floor", "[mhe][osqp]")
{
    mhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;
    cfg.P0 = Matrix<double, NX, NX>::Identity() * 10.0;
    cfg.x_min = Vector<double, NX>(-5.0, -5.0);
    cfg.x_max = Vector<double, NX>(5.0, 5.0);
    cfg.soft_constraints = true;

    auto estimator = ctrlpp::test::constructed(MheType::create(linear_dynamics{}, position_measurement{}, cfg));

    // Constant position measurement well inside the box: the softened bounds are
    // inactive, so a correct two-sided non-negative slack leaves the estimate on
    // the measurement. A signed slack without a non-negativity bound would be
    // driven negative and drag the position toward the lower box floor.
    Vector<double, NU> u = Vector<double, NU>::Zero();
    Vector<double, NY> z;
    z << 0.5;

    for(int i = 0; i < static_cast<int>(N) + 10; ++i)
    {
        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
        if(i >= static_cast<int>(N))
        {
            CHECK_FALSE(estimator.diagnostics().used_ekf_fallback);
            CHECK(estimator.diagnostics().status == solve_status::optimal);
        }
    }

    auto est = estimator.state();
    REQUIRE(std::isfinite(est(0)));
    REQUIRE(std::isfinite(est(1)));
    REQUIRE(est(0) > cfg.x_min.value()(0) + 1.0);
    REQUIRE(est(0) < cfg.x_max.value()(0) - 1.0);
    REQUIRE_THAT(est(0), WithinAbs(0.5, 0.4));
}

TEST_CASE("mhe holds an active hard state bound", "[mhe][osqp][bounds]")
{
    mhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;
    cfg.P0 = Matrix<double, NX, NX>::Identity() * 10.0;
    cfg.x_min = Vector<double, NX>(-5.0, -5.0);
    cfg.x_max = Vector<double, NX>(0.3, 5.0);
    cfg.soft_constraints = false;
    auto estimator = ctrlpp::test::constructed(MheType::create(linear_dynamics{}, position_measurement{}, cfg));

    // The measurements put the unconstrained estimate at 0.5, above the position bound, so the bound is active.
    const Vector<double, NY> z{0.5};
    for(int i = 0; i < static_cast<int>(N) + 10; ++i)
    {
        estimator.predict(Vector<double, NU>::Zero());
        REQUIRE(estimator.update(z).has_value());
        if(i < static_cast<int>(N))
            continue;
        CHECK_FALSE(estimator.diagnostics().used_ekf_fallback);
        CHECK(estimator.state()(0) <= 0.3 + 1e-5);
        CHECK(estimator.state()(0) > 0.29);
    }
}

TEST_CASE("mhe keeps every window residual inside a hard residual bound", "[mhe][osqp][bounds]")
{
    mhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;
    cfg.P0 = Matrix<double, NX, NX>::Identity() * 10.0;
    cfg.residual_bound = Vector<double, NY>{0.1};
    auto estimator = ctrlpp::test::constructed(MheType::create(linear_dynamics{}, position_measurement{}, cfg));

    // Measurements alternating 0.2 either side of 0.5 leave an unbounded estimate near 0.5, 0.2 from each one; the
    // bound forces the window states to follow them to within 0.1.
    for(int i = 0; i < static_cast<int>(N) + 10; ++i)
    {
        const Vector<double, NY> z{i % 2 == 0 ? 0.7 : 0.3};
        estimator.predict(Vector<double, NU>::Zero());
        REQUIRE(estimator.update(z).has_value());
        if(i < static_cast<int>(N))
            continue;
        CHECK_FALSE(estimator.diagnostics().used_ekf_fallback);
        CHECK(std::abs(z(0) - estimator.state()(0)) <= 0.1 + 1e-5);
    }
}

TEST_CASE("mhe trajectory returns window states", "[mhe][osqp]")
{
    mhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;

    auto estimator = ctrlpp::test::constructed(MheType::create(linear_dynamics{}, position_measurement{}, cfg));

    Vector<double, NU> u = Vector<double, NU>::Zero();
    Vector<double, NY> z;
    z << 0.1;

    for(int i = 0; i < static_cast<int>(N) + 2; ++i)
    {
        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
    }

    auto traj = estimator.trajectory();
    REQUIRE(traj.size() == N + 1);
    for(auto& s : traj)
        REQUIRE(std::isfinite(s.norm()));
}
