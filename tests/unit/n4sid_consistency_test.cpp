#include "ctrlpp/sysid/n4sid.h"

#include "../support/subspace_records.h"

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Dense>

#include <array>
#include <cmath>
#include <vector>
#include <cstddef>
#include <cstdint>
#include <algorithm>

namespace
{

constexpr int realizations = 20;

std::array<ctrlpp::n4sid_weighting, 3> const weightings{ctrlpp::n4sid_weighting::n4sid, ctrlpp::n4sid_weighting::moesp, ctrlpp::n4sid_weighting::cva};

// The innovation seeds stay below the input seeds 7919, 7927 and 7933, so no innovation seed stands in a small ratio to an
// input seed.
std::int64_t innovation_seed(int realization)
{
    return 101 + 10 * static_cast<std::int64_t>(realization - 1);
}

struct sample_summary
{
    double mean;
    double standard_error;
};

sample_summary summarize(const std::vector<double>& samples)
{
    auto const n = static_cast<double>(samples.size());
    double mean = 0.0;
    for(double const s : samples)
        mean += s / n;
    double squares = 0.0;
    for(double const s : samples)
        squares += (s - mean) * (s - mean);
    return {mean, std::sqrt(squares / (n - 1.0) / n)};
}

double mean_of(const std::vector<double>& samples)
{
    return summarize(samples).mean;
}

// The trace and determinant are measured rather than the poles: the true poles 0.6 +- 0.1i lie near a double pole, where
// a pole moves as the square root of a coefficient error, so their error has not reached its 1 / sqrt(N) rate at N = 1000.
double characteristic_polynomial_error(const Eigen::MatrixXd& A, const Eigen::MatrixXd& truth)
{
    return std::max(std::abs(A.trace() - truth.trace()), std::abs(A.determinant() - truth.determinant()));
}

// D, CB, CAB, ..., C A^(2n-1) B.
Eigen::RowVectorXd deterministic_markov(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, const Eigen::MatrixXd& C, const Eigen::MatrixXd& D)
{
    Eigen::RowVectorXd markov(2 * A.rows() + 1);
    markov(0) = D(0, 0);
    Eigen::MatrixXd CA_k = C;
    for(Eigen::Index k = 1; k < markov.size(); ++k)
    {
        markov(k) = (CA_k * B)(0, 0);
        CA_k = CA_k * A;
    }
    return markov;
}

// I, CK, CAK, ..., C A^(2n-1) K.
Eigen::RowVectorXd noise_markov(const Eigen::MatrixXd& A, const Eigen::MatrixXd& K, const Eigen::MatrixXd& C)
{
    Eigen::RowVectorXd markov(2 * A.rows() + 1);
    markov(0) = 1.0;
    Eigen::MatrixXd CA_k = C;
    for(Eigen::Index k = 1; k < markov.size(); ++k)
    {
        markov(k) = (CA_k * K)(0, 0);
        CA_k = CA_k * A;
    }
    return markov;
}

struct consistency_figures
{
    double polynomial_error;
    double deterministic_markov_error;
    double noise_markov_error;
    sample_summary innovation_covariance;
};

consistency_figures fast_predictor_monte_carlo(Eigen::Index samples, ctrlpp::n4sid_weighting weighting)
{
    Eigen::Matrix2d const A{{0.7, 0.2}, {-0.1, 0.5}};
    Eigen::Vector2d const B{1.0, 0.5}, K{0.5, 0.1};
    Eigen::RowVector2d const C{1.0, 0.0};
    Eigen::Matrix<double, 1, 1> const D{0.3};
    Eigen::RowVectorXd const true_markov = noise_markov(A, K, C);
    Eigen::RowVectorXd const true_deterministic = deterministic_markov(A, B, C, D);
    Eigen::MatrixXd const U = std::sqrt(12.0) * ctrlpp::test::lcg(7933, samples);
    std::vector<double> polynomial, deterministic, markov, Re;
    for(int r = 1; r <= realizations; ++r)
    {
        Eigen::MatrixXd const E = std::sqrt(3.0) * ctrlpp::test::lcg(innovation_seed(r), samples);
        auto const result = ctrlpp::n4sid<2>(ctrlpp::test::simulate_innovation(A, B, C, D, K, U, E), U, {.weighting = weighting, .block_rows = 8});
        REQUIRE(result.has_value());
        REQUIRE(result->noise_model.has_value());
        auto const& sys = result->system;
        polynomial.push_back(characteristic_polynomial_error(sys.A, A));
        deterministic.push_back((deterministic_markov(sys.A, sys.B, sys.C, sys.D) - true_deterministic).cwiseAbs().maxCoeff());
        markov.push_back((noise_markov(sys.A, result->noise_model->K, sys.C) - true_markov).cwiseAbs().maxCoeff());
        Re.push_back(result->noise_model->innovation_covariance(0, 0));
    }
    return {mean_of(polynomial), mean_of(deterministic), mean_of(markov), summarize(Re)};
}

struct book_figures
{
    sample_summary pole;
    sample_summary zero;
};

// A unit-DC-gain first-order low-pass with pole exp(-0.05 pi), written as a literal, filters white input; white noise of a
// tenth of its scale is added.
Eigen::RowVectorXd book_input(Eigen::Index samples)
{
    double const a = 0.85463599915323341;
    Eigen::RowVectorXd const v = std::sqrt(12.0) * ctrlpp::test::lcg(7919, samples);
    Eigen::RowVectorXd const w = std::sqrt(12.0) * ctrlpp::test::lcg(7927, samples);
    Eigen::RowVectorXd f(samples);
    f(0) = (1.0 - a) * v(0);
    for(Eigen::Index k = 1; k < samples; ++k)
        f(k) = a * f(k - 1) + (1.0 - a) * v(k);
    return f + 0.1 * w;
}

book_figures book_example_monte_carlo(std::size_t block_rows, ctrlpp::n4sid_weighting weighting)
{
    auto const samples = static_cast<Eigen::Index>(5000 + 2 * block_rows - 1);
    Eigen::MatrixXd const U = book_input(samples);
    Eigen::Matrix<double, 1, 1> const A{0.949}, B{1.8805}, C{0.8725}, D{-2.0895}, K{-0.0580};
    std::vector<double> poles, zeros;
    for(int r = 1; r <= realizations; ++r)
    {
        Eigen::MatrixXd const E = std::sqrt(12.0 * 6.705) * ctrlpp::test::lcg(innovation_seed(r), samples);
        auto const result = ctrlpp::n4sid<1>(ctrlpp::test::simulate_innovation(A, B, C, D, K, U, E), U, {.weighting = weighting, .block_rows = block_rows});
        REQUIRE(result.has_value());
        auto const& sys = result->system;
        poles.push_back(sys.A(0, 0));
        zeros.push_back(sys.A(0, 0) - sys.B(0, 0) * sys.C(0, 0) / sys.D(0, 0));
    }
    return {summarize(poles), summarize(zeros)};
}

}

TEST_CASE("n4sid converges on the fast-predictor system as the record grows", "[consistency]")
{
    // The errors shrink as 1 / sqrt(N), a factor of four over the 16-fold length, taken conservatively as three; the
    // innovation covariance lies within three standard errors of its true value 0.25.
    for(auto const weighting : weightings)
    {
        auto const short_record = fast_predictor_monte_carlo(1000, weighting);
        auto const long_record = fast_predictor_monte_carlo(16000, weighting);
        CAPTURE(static_cast<int>(weighting), short_record.polynomial_error, long_record.polynomial_error);
        CAPTURE(short_record.deterministic_markov_error, long_record.deterministic_markov_error);
        CAPTURE(short_record.noise_markov_error, long_record.noise_markov_error);
        CHECK(long_record.polynomial_error <= short_record.polynomial_error / 3.0);
        CHECK(long_record.deterministic_markov_error <= short_record.deterministic_markov_error / 3.0);
        CHECK(long_record.noise_markov_error <= short_record.noise_markov_error / 3.0);
        auto const& Re = long_record.innovation_covariance;
        CAPTURE(Re.mean, Re.standard_error);
        CHECK(std::abs(Re.mean - 0.25) <= 3.0 * Re.standard_error);
    }
}

TEST_CASE("n4sid recovers the deterministic part of the book's example", "[book]")
{
    // @cite vanoverscheedemoor1996 -- Sec. 4.4.5, p. 130: pole 0.949 and zero 0.949 + 1.8805 * 0.8725 / 2.0895, each
    // within three standard errors of the mean over the realizations.
    double const true_zero = 0.949 + 1.8805 * 0.8725 / 2.0895;
    for(std::size_t const block_rows : {std::size_t{4}, std::size_t{8}})
        for(auto const weighting : weightings)
        {
            auto const figures = book_example_monte_carlo(block_rows, weighting);
            CAPTURE(block_rows, static_cast<int>(weighting), figures.pole.mean, figures.pole.standard_error, figures.zero.mean, figures.zero.standard_error);
            CHECK(std::abs(figures.pole.mean - 0.949) <= 3.0 * figures.pole.standard_error);
            CHECK(std::abs(figures.zero.mean - true_zero) <= 3.0 * figures.zero.standard_error);
        }
}
