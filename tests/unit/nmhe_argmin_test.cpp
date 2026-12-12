#include "hardening_helpers.h"
#include "ctrlpp/nmhe.h"
#include "ctrlpp/mpc/argmin_solver.h"

#include <Eigen/Dense>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <cstddef>
#include <variant>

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

using ArgminSolver = argmin_solver<double, argmin_slsqp>;
using NmheType = nmhe<double, NX, NU, NY, N, ArgminSolver, pendulum_dynamics, angle_measurement>;

}

TEST_CASE("nmhe argmin falls back to ekf during warmup", "[nmhe][argmin]")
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

TEST_CASE("nmhe argmin tracks nonlinear system after warmup", "[nmhe][argmin]")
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

    auto est = estimator.state();
    REQUIRE(std::isfinite(est(0)));
    REQUIRE(std::isfinite(est(1)));
}

TEST_CASE("nmhe argmin covariance is finite", "[nmhe][argmin]")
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

TEST_CASE("nmhe argmin satisfies CovarianceObserver", "[nmhe][argmin]")
{
    static_assert(ObserverPolicy<NmheType>);
    static_assert(CovarianceObserver<NmheType>);
}

TEST_CASE("nmhe argmin handles soft constraints", "[nmhe][argmin]")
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

    REQUIRE(std::isfinite(estimator.state().norm()));
}

TEST_CASE("nmhe create refuses a solver whose setup refuses the window problem", "[nmhe][argmin][construction]")
{
    using unconstrained_solver = argmin_solver<double, argmin_lbfgsb, false>;
    using unconstrained_nmhe = nmhe<double, NX, NU, NY, N, unconstrained_solver, pendulum_dynamics, angle_measurement>;

    nmhe_config<double, NX, NU, NY, N> cfg;
    cfg.Q = Matrix<double, NX, NX>::Identity() * 0.01;
    cfg.R = Matrix<double, NY, NY>::Identity() * 0.1;

    SECTION("residual rows on the unconstrained bridge are refused at construction")
    {
        cfg.residual_bound = Vector<double, NY>::Constant(1.0);
        const auto refused = unconstrained_nmhe::create(pendulum_dynamics{}, angle_measurement{}, cfg);

        REQUIRE_FALSE(refused.has_value());
        const auto* cause = std::get_if<moving_horizon_configuration_error>(&refused.error());
        REQUIRE(cause != nullptr);
        CHECK(*cause == moving_horizon_configuration_error::solver_setup_failed);
    }

    SECTION("without constraint rows the same solver is accepted")
    {
        CHECK(unconstrained_nmhe::create(pendulum_dynamics{}, angle_measurement{}, cfg).has_value());
    }
}
