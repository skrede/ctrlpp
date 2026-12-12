#include "hardening_helpers.h"
#include "ctrlpp/nmhe.h"
#include "ctrlpp/mpc/nlopt_solver.h"

#include <Eigen/Dense>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <random>
#include <cstddef>
#include <algorithm>

using namespace ctrlpp;
using Catch::Matchers::WithinAbs;

namespace
{

constexpr std::size_t NX = 2;
constexpr std::size_t NU = 1;
constexpr std::size_t NY = 1;
constexpr std::size_t N = 5;

struct pendulum_dynamics
{
    double dt = 0.05;
    double g = 9.81;
    double l = 1.0;

    auto operator()(const Vector<double, NX>& x, const Vector<double, NU>& u) const -> Vector<double, NX>
    {
        double theta = x(0);
        double omega = x(1);
        double alpha = -g / l * std::sin(theta) + u(0);
        return Vector<double, NX>{theta + dt * omega, omega + dt * alpha};
    }
};

struct angle_measurement
{
    auto operator()(const Vector<double, NX>& x) const -> Vector<double, NY> { return (Vector<double, NY>() << x(0)).finished(); }
};

using NloptSolver = nlopt_solver<double>;
using NmheType = nmhe<double, NX, NU, NY, N, NloptSolver, pendulum_dynamics, angle_measurement>;

} // namespace

TEST_CASE("nmhe falls back to ekf during warmup", "[nmhe][nlopt]")
{
    nmhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;

    auto estimator = ctrlpp::test::constructed(NmheType::create(pendulum_dynamics{}, angle_measurement{}, cfg));

    Vector<double, NU> u = Vector<double, NU>::Zero();
    Vector<double, NY> z;
    z << 0.1;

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

TEST_CASE("nmhe tracks nonlinear system after warmup", "[nmhe][nlopt]")
{
    nmhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;
    cfg.P0 = Matrix<double, NX, NX>::Identity() * 10.0;

    auto estimator = ctrlpp::test::constructed(NmheType::create(pendulum_dynamics{}, angle_measurement{}, cfg));

    pendulum_dynamics dyn;
    Vector<double, NX> x_true{0.3, 0.0};
    Vector<double, NU> u = Vector<double, NU>::Zero();

    for(int i = 0; i < static_cast<int>(N) + 10; ++i)
    {
        x_true = dyn(x_true, u);
        Vector<double, NY> z;
        z << x_true(0);

        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
    }

    // The measurements are noise-free, so the estimate follows the true swing, to 1% of its amplitude in angle and rate.
    auto est = estimator.state();
    REQUIRE(std::isfinite(est(0)));
    REQUIRE(std::isfinite(est(1)));
    CHECK(std::abs(est(0) - x_true(0)) < 3e-3);
    CHECK(std::abs(est(1) - x_true(1)) < 1e-2);
}

TEST_CASE("nmhe covariance is finite", "[nmhe][nlopt]")
{
    nmhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;

    auto estimator = ctrlpp::test::constructed(NmheType::create(pendulum_dynamics{}, angle_measurement{}, cfg));

    Vector<double, NU> u = Vector<double, NU>::Zero();
    Vector<double, NY> z;
    z << 0.1;

    for(int i = 0; i < static_cast<int>(N) + 3; ++i)
    {
        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
    }

    auto P = estimator.covariance();
    REQUIRE(std::isfinite(P.norm()));
    auto st = estimator.state();
    REQUIRE(std::isfinite(st.norm()));
}

TEST_CASE("nmhe satisfies CovarianceObserver", "[nmhe][nlopt]")
{
    static_assert(ObserverPolicy<NmheType>);
    static_assert(CovarianceObserver<NmheType>);
}

TEST_CASE("nmhe handles soft constraints", "[nmhe][nlopt]")
{
    nmhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;
    cfg.soft_constraints = true;

    auto estimator = ctrlpp::test::constructed(NmheType::create(pendulum_dynamics{}, angle_measurement{}, cfg));

    Vector<double, NU> u = Vector<double, NU>::Zero();
    Vector<double, NY> z;
    z << 0.1;

    for(int i = 0; i < static_cast<int>(N) + 3; ++i)
    {
        estimator.predict(u);
        // The estimator forwards its embedded filter's verdict, so a step
        // that was not applied fails here instead of leaving the assertions
        // below to read an estimate the window never saw.
        REQUIRE(estimator.update(z).has_value());
    }

    // Should not crash
    REQUIRE(std::isfinite(estimator.state().norm()));
}

namespace
{

constexpr double linear_dt = 0.1;

struct linear_double_integrator
{
    auto operator()(const Vector<double, NX>& x, const Vector<double, NU>& u) const -> Vector<double, NX>
    {
        return Vector<double, NX>{x(0) + linear_dt * x(1) + 0.5 * linear_dt * linear_dt * u(0), x(1) + linear_dt * u(0)};
    }
};

}

// On a linear model with Gaussian noise the window problem's newest state is the Kalman estimate, so the Kalman
// recursion is the oracle; the gap left is the backend's stopping tolerance.
TEST_CASE("nmhe on a linear model follows the Kalman filter", "[nmhe][nlopt][oracle]")
{
    using linear_nmhe = nmhe<double, NX, NU, NY, N, NloptSolver, linear_double_integrator, angle_measurement>;
    nmhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;
    cfg.P0 = Matrix<double, NX, NX>::Identity() * 10.0;
    auto estimator = ctrlpp::test::constructed(linear_nmhe::create(linear_double_integrator{}, angle_measurement{}, cfg));

    Matrix<double, NX, NX> A;
    A << 1.0, linear_dt, 0.0, 1.0;
    const Vector<double, NX> B{0.5 * linear_dt * linear_dt, linear_dt};
    Matrix<double, NX, NX> P = cfg.P0;
    Vector<double, NX> m = Vector<double, NX>::Zero();
    Vector<double, NX> x_true{0.0, 1.0};
    std::mt19937 gen(42);
    std::normal_distribution<double> noise(0.0, std::sqrt(0.1));

    double worst = 0.0;
    for(std::size_t i = 0; i < 60; ++i)
    {
        const Vector<double, NU> u{std::sin(0.3 * static_cast<double>(i))};
        x_true = A * x_true + B * u(0);
        const Vector<double, NY> z{x_true(0) + noise(gen)};
        estimator.predict(u);
        REQUIRE(estimator.update(z).has_value());

        m = A * m + B * u(0);
        P = A * P * A.transpose() + cfg.Q;
        const Vector<double, NX> K = P.col(0) / (P(0, 0) + cfg.R(0, 0));
        m += K * (z(0) - m(0));
        P = (Matrix<double, NX, NX>::Identity() - K * Eigen::RowVector2d(1.0, 0.0)) * P;

        if(estimator.is_initialized())
        {
            REQUIRE_FALSE(estimator.diagnostics().used_ekf_fallback);
            worst = std::max(worst, (estimator.state() - m).norm() / (1.0 + m.norm()));
        }
    }
    CHECK(worst < 1e-3);
}
