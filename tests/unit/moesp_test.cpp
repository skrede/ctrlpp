#include "ctrlpp/sysid/moesp.h"
#include "ctrlpp/sysid.h"

#include "../support/subspace_records.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <random>
#include <vector>

using Catch::Matchers::WithinAbs;

namespace
{

// Known 2nd-order discrete state-space system (discretized spring-mass-damper)
// Eigenvalues inside unit circle for stability
constexpr double a11 = 0.9;
constexpr double a12 = 0.1;
constexpr double a21 = -0.1;
constexpr double a22 = 0.85;

struct test_data
{
    Eigen::Matrix<double, 1, Eigen::Dynamic> Y;
    Eigen::Matrix<double, 1, Eigen::Dynamic> U;
};

auto generate_data(std::size_t N, double noise_std = 0.0) -> test_data
{
    Eigen::Matrix2d A;
    A << a11, a12, a21, a22;
    Eigen::Vector2d B;
    B << 0.0, 0.1;
    Eigen::RowVector2d C;
    C << 1.0, 0.0;

    Eigen::Matrix<double, 1, Eigen::Dynamic> Y(1, static_cast<Eigen::Index>(N));
    Eigen::Matrix<double, 1, Eigen::Dynamic> U(1, static_cast<Eigen::Index>(N));

    std::mt19937 gen(42);
    std::uniform_real_distribution<double> u_dist(-1.0, 1.0);
    Eigen::Vector2d x = Eigen::Vector2d::Zero();
    for(std::size_t t = 0; t < N; ++t)
    {
        double u = u_dist(gen);
        U(0, static_cast<Eigen::Index>(t)) = u;

        double y = (C * x)(0);
        if(noise_std > 0.0)
        {
            std::normal_distribution<double> noise(0.0, noise_std);
            y += noise(gen);
        }
        Y(0, static_cast<Eigen::Index>(t)) = y;

        x = A * x + B * u;
    }

    return {Y, U};
}

} // namespace

TEST_CASE("MOESP singular values show clear gap for 2nd-order system")
{
    auto [Y, U] = generate_data(1500);

    auto const singular_values = ctrlpp::moesp_singular_values(Y, U);
    REQUIRE(singular_values.has_value());
    auto const& sv = *singular_values;

    REQUIRE(sv.size() >= 2);
    // First two should be significantly larger than the rest
    REQUIRE(sv(0) > sv(1));
    // Gap: ratio of 2nd to 3rd singular value should be large
    if(sv.size() > 2)
    {
        double ratio = sv(1) / sv(2);
        REQUIRE(ratio > 5.0);
    }
}

TEST_CASE("MOESP identifies 2nd-order system with good fit")
{
    auto [Y, U] = generate_data(1500);

    auto const identified = ctrlpp::moesp<2>(Y, U);
    REQUIRE(identified.has_value());
    auto const& result = *identified;

    // Simulate identified model on input data and check output match
    REQUIRE(result.metrics[0].nrmse < 0.1);
    REQUIRE(result.initial_state.allFinite());
}

TEST_CASE("MOESP condition number is finite and positive")
{
    auto [Y, U] = generate_data(1500);

    auto const identified = ctrlpp::moesp<2>(Y, U);
    REQUIRE(identified.has_value());
    auto const& result = *identified;

    REQUIRE(result.condition_number > 0.0);
    REQUIRE(std::isfinite(result.condition_number));
}

TEST_CASE("MOESP VAF > 90 for clean data")
{
    auto [Y, U] = generate_data(1500);

    auto const identified = ctrlpp::moesp<2>(Y, U);
    REQUIRE(identified.has_value());
    auto const& result = *identified;

    REQUIRE(result.metrics[0].vaf > 90.0);
}

TEST_CASE("MOESP with measurement noise produces degraded but positive VAF")
{
    auto [Y, U] = generate_data(1500, 0.05);

    auto const identified = ctrlpp::moesp<2>(Y, U);
    REQUIRE(identified.has_value());
    auto const& result = *identified;

    REQUIRE(result.metrics[0].vaf > 0.0);
    // Should still identify something reasonable with mild noise
    REQUIRE(result.metrics[0].vaf < 100.0);
}

// The output row C must be the first block row of the observability matrix
// Gamma, not its first column (which only coincides for NX = 1). A wrong C is
// invisible to fit metrics, eig(A), and Markov parameters, because the B/D
// least-squares refit produces a valid similar realization that reproduces the
// transfer function exactly. It is caught only by the subspace geometry: for the
// correct realization the reconstructed observability matrix O = [C; CA; ...] is
// exactly Gamma = U * sqrt(S), whose Gram is O^T O = diag(singular_values).
TEST_CASE("MOESP recovers C consistent with the observability subspace")
{
    auto [Y, U] = generate_data(1500);

    constexpr int i_blocks = 10;
    auto const identified = ctrlpp::moesp<2>(Y, U, i_blocks);
    REQUIRE(identified.has_value());
    auto const& result = *identified;
    auto const& sys = result.system;

    // The identified poles match the true plant: the characteristic polynomial
    // (trace, determinant) is similarity invariant. True A has trace 1.75 and
    // determinant 0.775.
    Eigen::Matrix2d A_id = sys.A;
    REQUIRE_THAT(A_id.trace(), WithinAbs(a11 + a22, 1e-6));
    REQUIRE_THAT(A_id.determinant(), WithinAbs(a11 * a22 - a12 * a21, 1e-6));

    // Reconstruct the observability matrix O = [C; CA; ...; CA^{i-1}] from the
    // returned (A, C). For the correct C it equals Gamma, so O^T O = diag(sv);
    // extracting C from Gamma's first column instead breaks this (O^T O gains
    // large off-diagonal terms and its diagonal no longer matches sv).
    Eigen::MatrixXd O(i_blocks, 2);
    Eigen::RowVector2d row = sys.C;
    for(int k = 0; k < i_blocks; ++k)
    {
        O.row(k) = row;
        row = row * A_id;
    }
    Eigen::Matrix2d OtO = O.transpose() * O;

    REQUIRE(result.singular_values.size() >= 2);
    double const sv0 = result.singular_values(0);
    double const sv1 = result.singular_values(1);
    double const scale = sv0; // largest singular value sets the magnitude

    REQUIRE_THAT(OtO(0, 0), WithinAbs(sv0, 1e-9 * scale));
    REQUIRE_THAT(OtO(1, 1), WithinAbs(sv1, 1e-9 * scale));
    REQUIRE_THAT(OtO(0, 1), WithinAbs(0.0, 1e-9 * scale));
    REQUIRE_THAT(OtO(1, 0), WithinAbs(0.0, 1e-9 * scale));

    // The realization also reproduces the true impulse response (Markov params).
    Eigen::Matrix2d A_true;
    A_true << a11, a12, a21, a22;
    Eigen::Vector2d B_true(0.0, 0.1);
    Eigen::RowVector2d C_true(1.0, 0.0);

    Eigen::Vector2d x_true = Eigen::Vector2d::Zero();
    Eigen::Vector2d x_id = Eigen::Vector2d::Zero();
    for(int k = 0; k < 8; ++k)
    {
        double const u = (k == 0) ? 1.0 : 0.0;
        double const h_true = (C_true * x_true)(0);
        double const h_id = (sys.C * x_id)(0) + sys.D(0, 0) * u;
        REQUIRE_THAT(h_id, WithinAbs(h_true, 1e-9));
        x_true = A_true * x_true + B_true * u;
        Eigen::Matrix<double, 1, 1> uv;
        uv(0, 0) = u;
        x_id = (sys.A * x_id + sys.B * uv).eval();
    }
}

namespace
{

// Three states, two inputs, two outputs; the record the subspace oracles share.
struct mimo_system
{
    Eigen::MatrixXd A;
    Eigen::MatrixXd B;
    Eigen::MatrixXd C;
    Eigen::MatrixXd D;
    Eigen::MatrixXd K;
};

mimo_system three_state_system()
{
    mimo_system sys{Eigen::MatrixXd(3, 3), Eigen::MatrixXd(3, 2), Eigen::MatrixXd(2, 3), Eigen::MatrixXd(2, 2), Eigen::MatrixXd(3, 2)};
    sys.A << 0.8, 0.1, 0.0, -0.2, 0.9, 0.0, 0.0, 0.0, 0.5;
    sys.B << 0.5, 0.0, 0.3, 0.2, 0.0, 1.0;
    sys.C << 1.0, 0.0, 0.0, 0.0, 0.0, 1.0;
    sys.D << 0.0, 0.1, 0.0, 0.0;
    sys.K << 0.3, 0.0, 0.1, 0.1, 0.0, 0.4;
    return sys;
}

Eigen::MatrixXd two_input_record(Eigen::Index samples)
{
    Eigen::MatrixXd U(2, samples);
    U.row(0) = ctrlpp::test::lcg(7, samples);
    U.row(1) = ctrlpp::test::lcg(11, samples);
    return U;
}

Eigen::MatrixXd noise_free_response(const mimo_system& sys, const Eigen::MatrixXd& U)
{
    Eigen::MatrixXd const E = Eigen::MatrixXd::Zero(sys.C.rows(), U.cols());
    return ctrlpp::test::simulate_innovation(sys.A, sys.B, sys.C, sys.D, sys.K, U, E);
}

}

TEST_CASE("The test generator follows the Park-Miller recurrence", "[moesp][mimo]")
{
    // 16807 * 7 = 117649, 16807 * 117649 = 1977326743, 16807 * 1977326743 mod (2^31 - 1) = 621132276.
    Eigen::RowVectorXd const s = ctrlpp::test::lcg(7, 3);
    REQUIRE(s.size() == 3);
    CHECK(s(0) == 117649.0 / 2147483647.0 - 0.5);
    CHECK(s(1) == 1977326743.0 / 2147483647.0 - 0.5);
    CHECK(s(2) == 621132276.0 / 2147483647.0 - 0.5);
}

TEST_CASE("MOESP singular values reveal the order of a noise-free multi-input multi-output record", "[moesp][mimo]")
{
    auto const sys = three_state_system();
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = noise_free_response(sys, U);

    auto const singular_values = ctrlpp::moesp_singular_values(Y, U, 10);
    REQUIRE(singular_values.has_value());
    auto const& sv = *singular_values;
    REQUIRE(sv.size() == 20);
    for(Eigen::Index k = 1; k < sv.size(); ++k)
        CHECK(sv(k) <= sv(k - 1));
    CAPTURE(sv(2), sv(3));
    CHECK(sv(2) > 1e8 * sv(3));
}

TEST_CASE("MOESP singular values accept records with unequal input and output counts", "[moesp][mimo]")
{
    auto const sys = three_state_system();
    Eigen::MatrixXd const U = two_input_record(2000);

    SECTION("one output, two inputs")
    {
        Eigen::MatrixXd const Y = noise_free_response(sys, U).topRows(1);
        auto const sv = ctrlpp::moesp_singular_values(Y, U, 10);
        REQUIRE(sv.has_value());
        CHECK(sv->size() == 10);
    }

    SECTION("two outputs, one input")
    {
        mimo_system single_input = sys;
        single_input.B = sys.B.leftCols(1);
        single_input.D = sys.D.leftCols(1);
        Eigen::MatrixXd const U1 = U.topRows(1);
        auto const sv = ctrlpp::moesp_singular_values(noise_free_response(single_input, U1), U1, 10);
        REQUIRE(sv.has_value());
        CHECK(sv->size() == 20);
    }
}

namespace
{

double markov_error(const mimo_system& truth, const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, const Eigen::MatrixXd& C, const Eigen::MatrixXd& D)
{
    double error = (D - truth.D).cwiseAbs().maxCoeff();
    Eigen::MatrixXd impulse = B;
    Eigen::MatrixXd true_impulse = truth.B;
    for(int k = 0; k < 6; ++k)
    {
        error = std::max(error, (C * impulse - truth.C * true_impulse).cwiseAbs().maxCoeff());
        impulse = A * impulse;
        true_impulse = truth.A * true_impulse;
    }
    return error;
}

std::vector<std::complex<double>> sorted_poles(const Eigen::MatrixXd& A)
{
    Eigen::VectorXcd const eig = Eigen::EigenSolver<Eigen::MatrixXd>(A, false).eigenvalues();
    std::vector<std::complex<double>> poles(eig.data(), eig.data() + eig.size());
    std::sort(poles.begin(), poles.end(), [](auto const& a, auto const& b) { return a.real() != b.real() ? a.real() < b.real() : a.imag() < b.imag(); });
    return poles;
}

}

TEST_CASE("MOESP refuses a finite record whose LQ factor overflows before the SVD", "[moesp][refusal]")
{
    // Samples near 1e200 are finite, but their squared norms in the LQ factorization are not.
    auto const sys = three_state_system();
    Eigen::MatrixXd const U = two_input_record(400);
    Eigen::MatrixXd const Y = 1e200 * noise_free_response(sys, U);
    Eigen::MatrixXd const U_large = 1e200 * U;
    REQUIRE(Y.allFinite());
    REQUIRE(U_large.allFinite());

    auto const sv = ctrlpp::moesp_singular_values(Y, U_large, 10);
    REQUIRE_FALSE(sv.has_value());
    CHECK(sv.error() == ctrlpp::sysid_error::model_not_identified);
    auto const model = ctrlpp::moesp<3, 2, 2>(Y, U_large, 10);
    REQUIRE_FALSE(model.has_value());
    CHECK(model.error() == ctrlpp::sysid_error::model_not_identified);
}

TEST_CASE("MOESP refuses an input that cannot determine B, D and x0 together", "[moesp][refusal]")
{
    // A step, a single sinusoid and a ramp each excite fewer directions than the five unknowns of B, D and x0 of a
    // two-state plant, so the regression is rank deficient and any one of its exact fits would be returned as a
    // perfect model. The same plant under a white input is identified, which the cases above pin.
    Eigen::Matrix2d A;
    A << 0.8, 0.1, -0.2, 0.9;
    Eigen::Vector2d const B(0.3, 0.7);
    Eigen::RowVector2d const C(1.0, 0.5);
    constexpr Eigen::Index N = 400;

    for(std::int32_t kind = 0; kind < 3; ++kind)
    {
        CAPTURE(kind);
        Eigen::Matrix<double, 1, Eigen::Dynamic> Y(1, N);
        Eigen::Matrix<double, 1, Eigen::Dynamic> U(1, N);
        Eigen::Vector2d x = Eigen::Vector2d::Zero();
        for(Eigen::Index t = 0; t < N; ++t)
        {
            double const time = static_cast<double>(t);
            U(0, t) = kind == 0 ? 1.0 : kind == 1 ? std::sin(0.3 * time) : time;
            Y(0, t) = (C * x)(0);
            x = A * x + B * U(0, t);
        }
        auto const model = ctrlpp::moesp<2>(Y, U, 10);
        REQUIRE_FALSE(model.has_value());
        CHECK(model.error() == ctrlpp::sysid_error::model_not_identified);
    }
}

TEST_CASE("MOESP recovers a noise-free three-state, two-input, two-output system", "[moesp][mimo]")
{
    auto const truth = three_state_system();
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = noise_free_response(truth, U);

    auto const identified = ctrlpp::moesp<3, 2, 2>(Y, U, 10);
    REQUIRE(identified.has_value());
    auto const& result = *identified;
    auto const& sys = result.system;
    double const markov = markov_error(truth, sys.A, sys.B, sys.C, sys.D);
    CAPTURE(markov);
    CHECK(markov <= 1e-10);

    auto const poles = sorted_poles(sys.A);
    auto const true_poles = sorted_poles(truth.A);
    for(std::size_t k = 0; k < poles.size(); ++k)
        CHECK(std::abs(poles[k] - true_poles[k]) <= 1e-10);

    REQUIRE(result.metrics.size() == 2);
    CHECK(result.metrics[0].nrmse < 1e-8);
    CHECK(result.metrics[1].nrmse < 1e-8);
}

// Input 1 does not reach the third state and output 1 does not see it, so each reduced record is of order two.
TEST_CASE("MOESP recovers noise-free systems with unequal input and output counts", "[moesp][mimo]")
{
    auto const sys = three_state_system();
    Eigen::MatrixXd const U = two_input_record(2000);
    mimo_system reduced{sys.A.topLeftCorner(2, 2), sys.B.topRows(2), sys.C.leftCols(2), sys.D, sys.K.topRows(2)};

    SECTION("two outputs, one input")
    {
        reduced.B = reduced.B.leftCols(1).eval();
        reduced.D = reduced.D.leftCols(1).eval();
        Eigen::MatrixXd const U1 = U.topRows(1);
        auto const result = ctrlpp::moesp<2, 1, 2>(noise_free_response(reduced, U1), U1, 10);
        REQUIRE(result.has_value());
        auto const& id = result->system;
        double const markov = markov_error(reduced, id.A, id.B, id.C, id.D);
        CAPTURE(markov);
        CHECK(markov <= 1e-10);
    }

    SECTION("one output, two inputs")
    {
        reduced.C = reduced.C.topRows(1).eval();
        reduced.D = reduced.D.topRows(1).eval();
        reduced.K = reduced.K.leftCols(1).eval();
        auto const result = ctrlpp::moesp<2, 2, 1>(noise_free_response(reduced, U), U, 10);
        REQUIRE(result.has_value());
        auto const& id = result->system;
        double const markov = markov_error(reduced, id.A, id.B, id.C, id.D);
        CAPTURE(markov);
        CHECK(markov <= 1e-10);
    }
}
