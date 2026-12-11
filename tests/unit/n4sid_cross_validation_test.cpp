#include "ctrlpp/sysid/n4sid.h"
#include "ctrlpp/sysid/moesp.h"

#include "../support/subspace_records.h"

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Dense>

#include <cmath>
#include <vector>
#include <complex>
#include <cstddef>
#include <algorithm>

namespace
{

struct system_invariants
{
    std::vector<std::complex<double>> poles;
    Eigen::MatrixXd markov;
};

// Poles sorted by real part, then imaginary part, and the Markov parameters D, CB, ..., C A^(2n-1) B.
template <typename System>
system_invariants invariants_of(const System& sys)
{
    Eigen::VectorXcd const eigenvalues = Eigen::EigenSolver<Eigen::MatrixXd>(Eigen::MatrixXd(sys.A), false).eigenvalues();
    system_invariants inv{{eigenvalues.data(), eigenvalues.data() + eigenvalues.size()}, Eigen::MatrixXd(sys.C.rows(), sys.B.cols() * (2 * sys.A.rows() + 1))};
    std::ranges::sort(inv.poles, [](auto a, auto b) { return std::abs(a.real() - b.real()) > 1e-9 ? a.real() < b.real() : a.imag() < b.imag(); });
    auto const m = sys.B.cols();
    inv.markov.leftCols(m) = sys.D;
    Eigen::MatrixXd CA_k = sys.C;
    for(Eigen::Index k = 1; k <= 2 * sys.A.rows(); ++k)
    {
        inv.markov.middleCols(k * m, m) = CA_k * sys.B;
        CA_k = CA_k * sys.A;
    }
    return inv;
}

void check_agree(const system_invariants& a, const system_invariants& b)
{
    REQUIRE(a.poles.size() == b.poles.size());
    for(std::size_t k = 0; k < a.poles.size(); ++k)
        CHECK(std::abs(a.poles[k] - b.poles[k]) <= 1e-10);
    CHECK((a.markov - b.markov).cwiseAbs().maxCoeff() <= 1e-10);
}

// n4sid under the n4sid and MOESP weightings, and moesp, pairwise.
template <std::size_t NX, std::size_t NU, std::size_t NY>
void check_identifiers_agree(const Eigen::MatrixXd& Y, const Eigen::MatrixXd& U, std::size_t block_rows)
{
    auto const n4sid = ctrlpp::n4sid<NX, NU, NY>(Y, U, {.weighting = ctrlpp::n4sid_weighting::n4sid, .block_rows = block_rows});
    auto const n4sid_moesp = ctrlpp::n4sid<NX, NU, NY>(Y, U, {.weighting = ctrlpp::n4sid_weighting::moesp, .block_rows = block_rows});
    auto const moesp = ctrlpp::moesp<NX, NU, NY>(Y, U, block_rows);
    REQUIRE(n4sid.has_value());
    REQUIRE(n4sid_moesp.has_value());
    REQUIRE(moesp.has_value());
    auto const a = invariants_of(n4sid->system);
    auto const b = invariants_of(n4sid_moesp->system);
    auto const c = invariants_of(moesp->system);
    check_agree(a, b);
    check_agree(a, c);
    check_agree(b, c);
}

// The n4sid projection carries the 1/sqrt(j) of the data matrix, which moesp_singular_values does not.
void check_singular_values_agree(const Eigen::MatrixXd& Y, const Eigen::MatrixXd& U, std::size_t block_rows)
{
    auto const weighted = ctrlpp::n4sid_singular_values(Y, U, {.weighting = ctrlpp::n4sid_weighting::moesp, .block_rows = block_rows});
    auto const moesp = ctrlpp::moesp_singular_values(Y, U, block_rows);
    REQUIRE(weighted.has_value());
    REQUIRE(moesp.has_value());
    REQUIRE(weighted->size() == moesp->size());
    auto const j = static_cast<double>(Y.cols() - 2 * static_cast<Eigen::Index>(block_rows) + 1);
    Eigen::VectorXd const scaled = *weighted * std::sqrt(j);
    CAPTURE(scaled, *moesp);
    CHECK((scaled - *moesp).cwiseAbs().maxCoeff() <= 1e-12 * (*moesp)(0));
}

Eigen::MatrixXd two_input_record()
{
    Eigen::MatrixXd U(2, 2000);
    U.row(0) = ctrlpp::test::lcg(7, 2000);
    U.row(1) = ctrlpp::test::lcg(11, 2000);
    return U;
}

Eigen::MatrixXd probe_A()
{
    Eigen::MatrixXd A(3, 3);
    A << 0.8, 0.1, 0.0, -0.2, 0.9, 0.0, 0.0, 0.0, 0.5;
    return A;
}

Eigen::MatrixXd noise_free(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, const Eigen::MatrixXd& C, const Eigen::MatrixXd& D, const Eigen::MatrixXd& U)
{
    Eigen::MatrixXd const K = Eigen::MatrixXd::Zero(A.rows(), C.rows());
    return ctrlpp::test::simulate_innovation(A, B, C, D, K, U, Eigen::MatrixXd::Zero(C.rows(), U.cols()));
}

}

TEST_CASE("n4sid and moesp agree on a noise-free multi-input multi-output record", "[cross]")
{
    Eigen::MatrixXd B(3, 2), C(2, 3), D(2, 2);
    B << 0.5, 0.0, 0.3, 0.2, 0.0, 1.0;
    C << 1.0, 0.0, 0.0, 0.0, 0.0, 1.0;
    D << 0.0, 0.1, 0.0, 0.0;
    Eigen::MatrixXd const U = two_input_record();
    Eigen::MatrixXd const Y = noise_free(probe_A(), B, C, D, U);
    check_identifiers_agree<3, 2, 2>(Y, U, 10);
    check_singular_values_agree(Y, U, 10);
}

TEST_CASE("n4sid and moesp agree on a noise-free single-input single-output record with white input", "[cross]")
{
    Eigen::MatrixXd A(2, 2), B(2, 1), C(1, 2), D(1, 1);
    A << 0.7, 0.2, -0.1, 0.5;
    B << 1.0, 0.5;
    C << 1.0, 0.0;
    D << 0.3;
    Eigen::MatrixXd const U = std::sqrt(12.0) * ctrlpp::test::lcg(7933, 1000);
    Eigen::MatrixXd const Y = noise_free(A, B, C, D, U);
    check_identifiers_agree<2, 1, 1>(Y, U, 8);
    check_singular_values_agree(Y, U, 8);
}

TEST_CASE("n4sid and moesp agree on a noise-free record with one input and two outputs", "[cross]")
{
    Eigen::MatrixXd C(2, 3);
    C << 1.0, 0.0, 0.0, 0.0, 0.0, 1.0;
    Eigen::MatrixXd const U = ctrlpp::test::lcg(7, 2000);
    Eigen::MatrixXd const Y = noise_free(probe_A(), Eigen::Vector3d{0.5, 0.3, 1.0}, C, Eigen::Vector2d{0.1, 0.0}, U);
    check_identifiers_agree<3, 1, 2>(Y, U, 10);
    check_singular_values_agree(Y, U, 10);
}
