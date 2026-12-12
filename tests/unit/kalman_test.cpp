#include "hardening_helpers.h"
#include "ctrlpp/estimation/kalman.h"

#include "ctrlpp/estimation/observer_policy.h"
#include "ctrlpp/model/state_space.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/QR>
#include <Eigen/Eigenvalues>

#include <cmath>
#include <cstdint>

// Helper: constant velocity model
// State: [position, velocity], input: acceleration, output: position
static auto make_const_velocity_system()
{
    ctrlpp::discrete_state_space<double, 2, 1, 1> sys;
    double dt = 0.1;
    sys.A << 1.0, dt, 0.0, 1.0;
    sys.B << 0.5 * dt * dt, dt;
    sys.C << 1.0, 0.0;
    sys.D << 0.0;
    return sys;
}

TEST_CASE("kalman filter convergence on constant velocity model")
{
    auto sys = make_const_velocity_system();

    Eigen::Matrix<double, 2, 2> Q = Eigen::Matrix<double, 2, 2>::Identity() * 0.01;
    Eigen::Matrix<double, 1, 1> R;
    R << 1.0;
    Eigen::Vector2d x0 = Eigen::Vector2d::Zero();
    Eigen::Matrix<double, 2, 2> P0 = Eigen::Matrix<double, 2, 2>::Identity() * 10.0;

    auto kf = ctrlpp::test::constructed(ctrlpp::kalman_filter<double, 2, 1, 1>::create(sys, {.Q = Q, .R = R, .x0 = x0, .P0 = P0}));

    // True state: position=5, velocity=1 (constant)
    double true_pos = 0.0;
    double true_vel = 1.0;
    double dt = 0.1;

    for(int i = 0; i < 50; ++i)
    {
        true_pos += true_vel * dt;

        Eigen::Matrix<double, 1, 1> u;
        u << 0.0;
        kf.predict(u);

        // Noisy measurement of position (no actual random noise, just a small fixed offset)
        Eigen::Matrix<double, 1, 1> z;
        z << true_pos + 0.1 * std::sin(static_cast<double>(i));
        REQUIRE(kf.update(z).has_value());
    }

    auto est = kf.state();
    CHECK_THAT(est(0), Catch::Matchers::WithinAbs(true_pos, 0.5));
    CHECK_THAT(est(1), Catch::Matchers::WithinAbs(true_vel, 0.5));
}

TEST_CASE("kalman filter covariance remains symmetric and PSD")
{
    auto sys = make_const_velocity_system();

    Eigen::Matrix<double, 2, 2> Q = Eigen::Matrix<double, 2, 2>::Identity() * 0.01;
    Eigen::Matrix<double, 1, 1> R;
    R << 1.0;
    Eigen::Vector2d x0 = Eigen::Vector2d::Zero();
    Eigen::Matrix<double, 2, 2> P0 = Eigen::Matrix<double, 2, 2>::Identity() * 10.0;

    auto kf = ctrlpp::test::constructed(ctrlpp::kalman_filter<double, 2, 1, 1>::create(sys, {.Q = Q, .R = R, .x0 = x0, .P0 = P0}));

    for(int i = 0; i < 50; ++i)
    {
        Eigen::Matrix<double, 1, 1> u;
        u << 0.0;
        kf.predict(u);

        Eigen::Matrix<double, 1, 1> z;
        z << static_cast<double>(i) * 0.1;
        REQUIRE(kf.update(z).has_value());

        auto P = kf.covariance();
        // Symmetric
        CHECK((P - P.transpose()).norm() < 1e-10);
        // Positive semi-definite
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 2, 2>> eigsolver(P, Eigen::EigenvaluesOnly);
        for(int j = 0; j < 2; ++j)
            CHECK(eigsolver.eigenvalues()(j) >= -1e-10);
    }
}

TEST_CASE("kalman filter NIS is finite and positive after update")
{
    auto sys = make_const_velocity_system();

    Eigen::Matrix<double, 2, 2> Q = Eigen::Matrix<double, 2, 2>::Identity() * 0.01;
    Eigen::Matrix<double, 1, 1> R;
    R << 1.0;
    Eigen::Vector2d x0 = Eigen::Vector2d::Zero();
    Eigen::Matrix<double, 2, 2> P0 = Eigen::Matrix<double, 2, 2>::Identity() * 10.0;

    auto kf = ctrlpp::test::constructed(ctrlpp::kalman_filter<double, 2, 1, 1>::create(sys, {.Q = Q, .R = R, .x0 = x0, .P0 = P0}));

    Eigen::Matrix<double, 1, 1> u;
    u << 0.0;
    kf.predict(u);

    Eigen::Matrix<double, 1, 1> z;
    z << 1.0;
    REQUIRE(kf.update(z).has_value());

    CHECK(kf.nis() >= 0.0);
    CHECK(std::isfinite(kf.nis()));
}

TEST_CASE("kalman filter steady state detection")
{
    auto sys = make_const_velocity_system();

    Eigen::Matrix<double, 2, 2> Q = Eigen::Matrix<double, 2, 2>::Identity() * 0.01;
    Eigen::Matrix<double, 1, 1> R;
    R << 1.0;
    Eigen::Vector2d x0 = Eigen::Vector2d::Zero();
    Eigen::Matrix<double, 2, 2> P0 = Eigen::Matrix<double, 2, 2>::Identity() * 10.0;

    auto kf = ctrlpp::test::constructed(ctrlpp::kalman_filter<double, 2, 1, 1>::create(sys, {.Q = Q, .R = R, .x0 = x0, .P0 = P0}));

    // Should not be steady state initially (P0 is large)
    // Run many iterations to converge
    for(int i = 0; i < 500; ++i)
    {
        Eigen::Matrix<double, 1, 1> u;
        u << 0.0;
        kf.predict(u);

        Eigen::Matrix<double, 1, 1> z;
        z << static_cast<double>(i) * 0.1;
        REQUIRE(kf.update(z).has_value());
    }

    // Check the relative change is small
    auto P = kf.covariance();
    INFO("P norm: " << P.norm());
    // Use generous tolerance for steady-state detection
    CHECK(kf.is_steady_state(1e-2));
}

TEST_CASE("kalman filter reset covariance")
{
    auto sys = make_const_velocity_system();

    Eigen::Matrix<double, 2, 2> Q = Eigen::Matrix<double, 2, 2>::Identity() * 0.01;
    Eigen::Matrix<double, 1, 1> R;
    R << 1.0;
    Eigen::Vector2d x0 = Eigen::Vector2d::Zero();
    Eigen::Matrix<double, 2, 2> P0 = Eigen::Matrix<double, 2, 2>::Identity() * 10.0;

    auto kf = ctrlpp::test::constructed(ctrlpp::kalman_filter<double, 2, 1, 1>::create(sys, {.Q = Q, .R = R, .x0 = x0, .P0 = P0}));

    // Run a few iterations
    for(int i = 0; i < 10; ++i)
    {
        Eigen::Matrix<double, 1, 1> u;
        u << 0.0;
        kf.predict(u);
        Eigen::Matrix<double, 1, 1> z;
        z << 1.0;
        REQUIRE(kf.update(z).has_value());
    }

    // Covariance should have changed from P0
    CHECK((kf.covariance() - P0).norm() > 0.1);

    // Reset
    REQUIRE(kf.reset_covariance(P0).has_value());
    CHECK((kf.covariance() - P0).norm() < 1e-10);
}

TEST_CASE("kalman filter MIMO predict-update cycle")
{
    // 3-state, 2-input, 2-output system
    ctrlpp::discrete_state_space<double, 3, 2, 2> sys;
    sys.A << 0.9, 0.1, 0.0, 0.0, 0.8, 0.2, 0.0, 0.0, 0.7;
    sys.B << 1.0, 0.0, 0.0, 1.0, 0.0, 0.0;
    sys.C << 1.0, 0.0, 0.0, 0.0, 1.0, 0.0;
    sys.D = Eigen::Matrix<double, 2, 2>::Zero();

    Eigen::Matrix<double, 3, 3> Q = Eigen::Matrix<double, 3, 3>::Identity() * 0.01;
    Eigen::Matrix<double, 2, 2> R = Eigen::Matrix<double, 2, 2>::Identity() * 0.1;
    Eigen::Vector3d x0 = Eigen::Vector3d::Zero();
    Eigen::Matrix<double, 3, 3> P0 = Eigen::Matrix<double, 3, 3>::Identity();

    auto kf = ctrlpp::test::constructed(ctrlpp::kalman_filter<double, 3, 2, 2>::create(sys, {.Q = Q, .R = R, .x0 = x0, .P0 = P0}));

    // Run 10 predict-update cycles
    for(int i = 0; i < 10; ++i)
    {
        Eigen::Vector2d u;
        u << 0.1, 0.2;
        kf.predict(u);

        Eigen::Vector2d z;
        z << 1.0, 0.5;
        REQUIRE(kf.update(z).has_value());
    }

    // Just verify it ran without error and state is finite
    auto est = kf.state();
    for(int i = 0; i < 3; ++i)
        CHECK(std::isfinite(est(i)));
}

TEST_CASE("kalman filter set_model updates system")
{
    auto sys = make_const_velocity_system();

    Eigen::Matrix<double, 2, 2> Q = Eigen::Matrix<double, 2, 2>::Identity() * 0.01;
    Eigen::Matrix<double, 1, 1> R;
    R << 1.0;
    Eigen::Vector2d x0 = Eigen::Vector2d::Zero();
    Eigen::Matrix<double, 2, 2> P0 = Eigen::Matrix<double, 2, 2>::Identity();

    auto kf = ctrlpp::test::constructed(ctrlpp::kalman_filter<double, 2, 1, 1>::create(sys, {.Q = Q, .R = R, .x0 = x0, .P0 = P0}));

    // Change model
    auto sys2 = sys;
    sys2.A(0, 1) = 0.2; // Different dt
    kf.set_model(sys2);

    // Predict with new model
    Eigen::Matrix<double, 1, 1> u;
    u << 0.0;
    kf.predict(u);

    // State should have been propagated with new A
    // x = A_new * x0 + B * u = 0 (since x0 = 0 and u = 0)
    // Now set a nonzero state and verify
    REQUIRE(kf.reset_covariance(P0).has_value());

    // Re-test with nonzero state via update
    Eigen::Matrix<double, 1, 1> z;
    z << 1.0;
    REQUIRE(kf.update(z).has_value());

    CHECK(std::isfinite(kf.state()(0)));
}

// Static assertions are in the header; this test verifies they compile
TEST_CASE("kalman filter concept satisfaction")
{
    static_assert(ctrlpp::ObserverPolicy<ctrlpp::kalman_filter<double, 2, 1, 1>>);
    static_assert(ctrlpp::CovarianceObserver<ctrlpp::kalman_filter<double, 2, 1, 1>>);
    CHECK(true);
}

TEST_CASE("kalman filter predict leaves an exactly symmetric covariance")
{
    ctrlpp::discrete_state_space<double, 3, 1, 1> sys;
    sys.A << 0.9, 0.31, -0.07, -0.13, 1.01, 0.23, 0.05, -0.17, 0.97;
    sys.B << 0.0, 0.1, 0.0;
    sys.C << 1.0, 0.0, 0.0;
    sys.D << 0.0;
    Eigen::Matrix<double, 3, 3> L;
    L << 1.3, 0.0, 0.0, -0.7, 0.9, 0.0, 0.4, 0.21, 0.6;
    const Eigen::Matrix<double, 3, 3> P0 = L * L.transpose();
    Eigen::Matrix<double, 1, 1> R;
    R << 0.5;
    auto kf = ctrlpp::test::constructed(
            ctrlpp::kalman_filter<double, 3, 1, 1>::create(sys, {.Q = Eigen::Matrix<double, 3, 3>::Identity() * 0.01, .R = R, .x0 = Eigen::Vector3d::Zero(), .P0 = P0}));

    for(std::int32_t i = 0; i < 20; ++i)
    {
        kf.predict(Eigen::Matrix<double, 1, 1>::Zero());
        CAPTURE(i, kf.covariance());
        REQUIRE((kf.covariance().array() == kf.covariance().transpose().array()).all());
    }
}

// The NIS comes from the pivoted QR of S' that solves the gain, not from a second factorization.
TEST_CASE("kalman filter reports the NIS from the factorization that solves its gain")
{
    ctrlpp::discrete_state_space<double, 3, 1, 3> sys;
    sys.A << 0.9, 0.31, -0.07, -0.13, 1.01, 0.23, 0.05, -0.17, 0.97;
    sys.B << 0.0, 0.1, 0.0;
    sys.C << 1.0, 0.3, -0.2, 0.1, 1.0, 0.4, -0.5, 0.2, 1.0;
    sys.D.setZero();
    Eigen::Matrix<double, 3, 3> L;
    L << 1.3, 0.0, 0.0, -0.7, 0.9, 0.0, 0.4, 0.21, 0.6;
    Eigen::Matrix<double, 3, 3> R;
    R << 0.3, 0.05, -0.02, 0.05, 0.25, 0.01, -0.02, 0.01, 0.2;
    auto kf = ctrlpp::test::constructed(
            ctrlpp::kalman_filter<double, 3, 1, 3>::create(sys, {.Q = Eigen::Matrix<double, 3, 3>::Identity() * 0.01, .R = R, .x0 = Eigen::Vector3d::Zero(), .P0 = L * L.transpose()}));
    kf.predict(Eigen::Matrix<double, 1, 1>::Zero());

    const Eigen::Matrix<double, 3, 3> P = kf.covariance();
    const Eigen::Vector3d z{0.7, -1.1, 0.4};
    const Eigen::Vector3d innovation = (z - sys.C * kf.state()).eval();
    const Eigen::Matrix<double, 3, 3> S = (sys.C * P * sys.C.transpose() + R).eval();
    const double expected = innovation.dot(S.transpose().colPivHouseholderQr().solve(innovation));

    REQUIRE(kf.update(z).has_value());
    REQUIRE((kf.innovation().array() == innovation.array()).all());
    CHECK(kf.nis() == expected);
}
