#include "ctrlpp/sysid/n4sid.h"
#include "ctrlpp/sysid/moesp.h"

#include "../support/subspace_records.h"

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Dense>

#include <array>
#include <cmath>
#include <limits>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <optional>
#include <algorithm>

namespace
{

struct innovation_system
{
    Eigen::MatrixXd A;
    Eigen::MatrixXd B;
    Eigen::MatrixXd C;
    Eigen::MatrixXd D;
    Eigen::MatrixXd K;
};

// Three states, two inputs and two outputs, in innovation form.
innovation_system probe_system()
{
    innovation_system sys{Eigen::MatrixXd(3, 3), Eigen::MatrixXd(3, 2), Eigen::MatrixXd(2, 3), Eigen::MatrixXd(2, 2), Eigen::MatrixXd(3, 2)};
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

Eigen::MatrixXd innovation(Eigen::Index outputs, double scale, Eigen::Index samples)
{
    std::array<std::int64_t, 2> const seeds{13, 17};
    Eigen::MatrixXd E(outputs, samples);
    for(Eigen::Index r = 0; r < outputs; ++r)
        E.row(r) = scale * ctrlpp::test::lcg(seeds[static_cast<std::size_t>(r)], samples);
    return E;
}

// innovation_scale 0 gives a noise-free record.
Eigen::MatrixXd probe_response(const Eigen::MatrixXd& U, double innovation_scale)
{
    auto const sys = probe_system();
    return ctrlpp::test::simulate_innovation(sys.A, sys.B, sys.C, sys.D, sys.K, U, innovation(2, innovation_scale, U.cols()));
}

Eigen::MatrixXd output_noise(double scale, Eigen::Index samples)
{
    Eigen::MatrixXd E(2, samples);
    E.row(0) = scale * ctrlpp::test::lcg(19, samples);
    E.row(1) = scale * ctrlpp::test::lcg(23, samples);
    return E;
}

ctrlpp::n4sid_config weighted(ctrlpp::n4sid_weighting weighting)
{
    return {.weighting = weighting, .block_rows = 10};
}

void check_descending(const Eigen::VectorXd& sv)
{
    for(Eigen::Index k = 1; k < sv.size(); ++k)
        CHECK(sv(k) <= sv(k - 1));
}

struct reference
{
    ctrlpp::n4sid_weighting weighting;
    std::array<double, 4> sv;
};

void check_leading(const Eigen::MatrixXd& Y, const Eigen::MatrixXd& U, std::size_t block_rows, const std::array<reference, 3>& references)
{
    for(auto const& ref : references)
    {
        auto const sv = ctrlpp::n4sid_singular_values(Y, U, {.weighting = ref.weighting, .block_rows = block_rows});
        REQUIRE(sv.has_value());
        CHECK(sv->size() == Y.rows() * static_cast<Eigen::Index>(block_rows));
        for(std::size_t k = 0; k < ref.sv.size(); ++k)
        {
            CAPTURE(static_cast<int>(ref.weighting), k);
            CHECK(std::abs((*sv)(static_cast<Eigen::Index>(k)) - ref.sv[k]) <= 1e-12 * ref.sv[0]);
        }
    }
}

// Two states, two inputs and two outputs; output noise of the given scale, no process noise.
Eigen::MatrixXd two_state_response(const Eigen::MatrixXd& U, double noise)
{
    Eigen::MatrixXd A(2, 2), B(2, 2), D(2, 2);
    A << 0.8, 0.1, -0.2, 0.9;
    B << 0.5, 0.0, 0.3, 0.2;
    D << 0.0, 0.1, 0.0, 0.0;
    Eigen::MatrixXd const I = Eigen::MatrixXd::Identity(2, 2);
    return ctrlpp::test::simulate_innovation(A, B, I, D, Eigen::MatrixXd::Zero(2, 2), U, innovation(2, noise, U.cols()));
}

// The probe system with one input and two outputs, innovation 0.2 [lcg(13); lcg(17)].
Eigen::MatrixXd two_output_response(const Eigen::MatrixXd& U)
{
    auto const sys = probe_system();
    return ctrlpp::test::simulate_innovation(sys.A, Eigen::Vector3d{0.5, 0.3, 1.0}, sys.C, Eigen::Vector2d{0.1, 0.0}, sys.K, U, innovation(2, 0.2, U.cols()));
}

// The probe system with two inputs and the single output x1 + x3, innovation 0.2 lcg(13).
Eigen::MatrixXd one_output_response(const Eigen::MatrixXd& U)
{
    auto const sys = probe_system();
    return ctrlpp::test::simulate_innovation(
            sys.A, sys.B, Eigen::RowVector3d{1.0, 0.0, 1.0}, Eigen::RowVector2d{0.0, 0.1}, Eigen::Vector3d{0.3, 0.1, 0.4}, U, innovation(1, 0.2, U.cols()));
}

// The residual covariance [Q S; S^T R] of the order-three A and C fit, column-major.
template <std::size_t NY>
Eigen::VectorXd residual_covariance(const Eigen::MatrixXd& Y, const Eigen::MatrixXd& U, Eigen::Index block_rows, ctrlpp::n4sid_weighting weighting)
{
    auto const blocks = ctrlpp::detail::factor_n4sid_blocks(Y, U, block_rows);
    auto const weighted = ctrlpp::detail::weigh_projection(blocks, weighting);
    REQUIRE(weighted.has_value());
    auto const subspace = ctrlpp::detail::observability_from_svd<3>(*weighted);
    REQUIRE(subspace.has_value());
    auto const regressors = ctrlpp::detail::split_regressors(blocks, static_cast<Eigen::Index>(NY));
    auto const cov = ctrlpp::detail::fit_state_matrices<3, NY>(regressors, subspace->gamma).covariance;
    Eigen::MatrixXd qsr(3 + NY, 3 + NY);
    qsr << cov.Q, cov.S, cov.S.transpose(), cov.R;
    return qsr.reshaped();
}

// Q and S hold in the state basis, which the reference shares up to the sign of each singular vector, so the
// magnitudes are compared.
template <std::size_t N>
void check_covariance(const Eigen::VectorXd& qsr, const std::array<double, N>& reference)
{
    CAPTURE(qsr);
    REQUIRE(qsr.size() == static_cast<Eigen::Index>(N));
    for(Eigen::Index k = 0; k < qsr.size(); ++k)
        CHECK(std::abs(std::abs(qsr(k)) - std::abs(reference[static_cast<std::size_t>(k)])) <= 1e-13);
}

Eigen::MatrixXd markov_parameters(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, const Eigen::MatrixXd& C, const Eigen::MatrixXd& D, Eigen::Index terms)
{
    Eigen::MatrixXd markov(C.rows(), B.cols() * terms);
    markov.leftCols(B.cols()) = D;
    Eigen::MatrixXd CA_k = C;
    for(Eigen::Index k = 1; k < terms; ++k)
    {
        markov.middleCols(k * B.cols(), B.cols()) = CA_k * B;
        CA_k = CA_k * A;
    }
    return markov;
}

// The larger of the two directed distances between the eigenvalue sets.
double pole_distance(const Eigen::VectorXcd& a, const Eigen::VectorXcd& b)
{
    double worst = 0.0;
    for(auto const& [from, to] : std::array<std::array<const Eigen::VectorXcd*, 2>, 2>{{{&a, &b}, {&b, &a}}})
        for(Eigen::Index r = 0; r < from->size(); ++r)
            worst = std::max(worst, ((*to).array() - (*from)(r)).abs().minCoeff());
    return worst;
}

Eigen::VectorXcd poles(const Eigen::MatrixXd& A)
{
    return Eigen::EigenSolver<Eigen::MatrixXd>(A, false).eigenvalues();
}

Eigen::MatrixXd free_response(const Eigen::MatrixXd& A, const Eigen::MatrixXd& C, Eigen::VectorXd x, Eigen::Index samples)
{
    Eigen::MatrixXd Y(C.rows(), samples);
    for(Eigen::Index k = 0; k < samples; ++k)
    {
        Y.col(k) = C * x;
        x = A * x;
    }
    return Y;
}

template <std::size_t NX, std::size_t NU, std::size_t NY>
void check_recovers(const ctrlpp::n4sid_result<double, NX, NU, NY>& result, const innovation_system& truth, double tolerance)
{
    auto const& sys = result.system;
    auto const terms = static_cast<Eigen::Index>(2 * NX + 1);
    Eigen::MatrixXd const markov = markov_parameters(sys.A, sys.B, sys.C, sys.D, terms);
    Eigen::MatrixXd const expected = markov_parameters(truth.A, truth.B, truth.C, truth.D, terms);
    CAPTURE(markov, expected);
    CHECK((markov - expected).cwiseAbs().maxCoeff() <= tolerance);
    CHECK(pole_distance(poles(sys.A), poles(truth.A)) <= tolerance);
    for(auto const& metrics : result.metrics)
        CHECK(metrics.nrmse < 1e-8);
}

// The poles and the Markov parameters D, CB and CAB, column-major, of a noisy three-state record.
template <std::size_t NU, std::size_t NY>
struct invariant_reference
{
    ctrlpp::n4sid_weighting weighting;
    std::array<double, 3> poles_re;
    std::array<double, 3> poles_im;
    std::array<double, 3 * NU * NY> markov;
};

template <std::size_t NU, std::size_t NY>
void check_invariants(const ctrlpp::n4sid_result<double, 3, NU, NY>& result, const invariant_reference<NU, NY>& ref)
{
    Eigen::VectorXcd expected(3);
    for(Eigen::Index k = 0; k < 3; ++k)
        expected(k) = {ref.poles_re[static_cast<std::size_t>(k)], ref.poles_im[static_cast<std::size_t>(k)]};
    auto const& sys = result.system;
    Eigen::VectorXd const markov = markov_parameters(sys.A, sys.B, sys.C, sys.D, 3).reshaped();
    CAPTURE(static_cast<int>(ref.weighting), markov);
    CHECK(pole_distance(poles(sys.A), expected) <= 1e-10);
    for(Eigen::Index k = 0; k < markov.size(); ++k)
        CHECK(std::abs(markov(k) - ref.markov[static_cast<std::size_t>(k)]) <= 1e-10);
}

template <std::size_t NX>
Eigen::Index default_block_rows(const Eigen::MatrixXd& Y, const Eigen::MatrixXd& U)
{
    auto const result = ctrlpp::n4sid<NX, 2, 2>(Y, U);
    REQUIRE(result.has_value());
    return result->singular_values.size() / 2;
}

template <std::size_t NX, std::size_t NU = 2, std::size_t NY = 2>
ctrlpp::sysid_error refusal(const Eigen::MatrixXd& Y, const Eigen::MatrixXd& U, std::size_t block_rows)
{
    auto const result = ctrlpp::n4sid<NX, NU, NY>(Y, U, {.block_rows = block_rows});
    REQUIRE_FALSE(result.has_value());
    return result.error();
}

}

TEST_CASE("n4sid singular values reveal the order of a noise-free multi-input multi-output record", "[n4sid]")
{
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.0);

    auto const singular_values = ctrlpp::n4sid_singular_values(Y, U, {.block_rows = 10});
    REQUIRE(singular_values.has_value());
    auto const& sv = *singular_values;
    REQUIRE(sv.size() == 20);
    check_descending(sv);
    CAPTURE(sv(2), sv(3));
    CHECK(sv(2) > 1e8 * sv(3));
}

TEST_CASE("n4sid singular values default to the most block rows the record admits, up to 30", "[n4sid]")
{
    // floor((N + 1) / (2 (m + l + 1))) with m = l = 2: 30 at N = 2000, 21 at N = 209, 20 at N = 208.
    for(auto const [samples, block_rows] : std::array<std::array<Eigen::Index, 2>, 3>{{{2000, 30}, {209, 21}, {208, 20}}})
    {
        Eigen::MatrixXd const U = two_input_record(samples);
        auto const sv = ctrlpp::n4sid_singular_values(probe_response(U, 0.2), U);
        REQUIRE(sv.has_value());
        CAPTURE(samples);
        CHECK(sv->size() == 2 * block_rows);
    }
}

TEST_CASE("n4sid singular values report too few samples for a record too short for two default block rows", "[n4sid][refusal]")
{
    // m = l = 2 and i = 2 need N + 1 >= 2i + 2(m + l)i = 20; n4sid at order one floors its default at the same two.
    for(Eigen::Index const samples : {3, 9, 18})
    {
        Eigen::MatrixXd const U = two_input_record(samples);
        Eigen::MatrixXd const Y = probe_response(U, 0.2);
        CAPTURE(samples);
        auto const sv = ctrlpp::n4sid_singular_values(Y, U);
        REQUIRE_FALSE(sv.has_value());
        CHECK(sv.error() == ctrlpp::sysid_error::too_few_samples);
        CHECK(refusal<1>(Y, U, 0) == ctrlpp::sysid_error::too_few_samples);

        auto const explicit_rows = ctrlpp::n4sid_singular_values(Y, U, {.block_rows = 1});
        REQUIRE_FALSE(explicit_rows.has_value());
        CHECK(explicit_rows.error() == ctrlpp::sysid_error::block_rows_below_order);
    }

    Eigen::MatrixXd const U = two_input_record(19);
    auto const sv = ctrlpp::n4sid_singular_values(probe_response(U, 0.2), U);
    REQUIRE(sv.has_value());
    CHECK(sv->size() == 4);
}

TEST_CASE("The MOESP weighting gives the MOESP singular values", "[n4sid]")
{
    // The n4sid projection carries the book's 1/sqrt(j) scaling, which moesp_singular_values does not.
    for(double const innovation_scale : {0.0, 0.2})
    {
        Eigen::MatrixXd const U = two_input_record(2000);
        Eigen::MatrixXd const Y = probe_response(U, innovation_scale);
        auto const weighted_sv = ctrlpp::n4sid_singular_values(Y, U, weighted(ctrlpp::n4sid_weighting::moesp));
        auto const moesp_sv = ctrlpp::moesp_singular_values(Y, U, 10);
        REQUIRE(weighted_sv.has_value());
        REQUIRE(moesp_sv.has_value());
        REQUIRE(weighted_sv->size() == moesp_sv->size());

        Eigen::VectorXd const scaled = *weighted_sv * std::sqrt(2000.0 - 20.0 + 1.0);
        for(Eigen::Index k = 0; k < scaled.size(); ++k)
        {
            CAPTURE(innovation_scale, k, scaled(k), (*moesp_sv)(k));
            CHECK(std::abs(scaled(k) - (*moesp_sv)(k)) <= 1e-12 * (*moesp_sv)(0));
        }
    }
}

TEST_CASE("Each weighting reproduces the leading singular values of the LQ-based reference", "[n4sid]")
{
    // From a separate computation of the same LQ-factor expressions on the noisy record.
    Eigen::MatrixXd const U = two_input_record(2000);
    check_leading(probe_response(U, 0.2), U, 10,
            {{
                    {ctrlpp::n4sid_weighting::n4sid, {0.45303707949353222, 0.38209704580391879, 0.088068778119617608, 0.018720085089106237}},
                    {ctrlpp::n4sid_weighting::moesp, {0.4517247406784618, 0.37918596776558994, 0.087900006619450105, 0.018700463778595671}},
                    {ctrlpp::n4sid_weighting::cva, {0.9854292783062939, 0.9842682390780062, 0.69840909943072293, 0.21549106737903037}},
            }});
}

TEST_CASE("Each weighting matches the definitional projections on records with unequal input and output counts", "[n4sid]")
{
    // From explicit j-column projections of eq. (4.24) (Van Overschee and De Moor, 1996), with no LQ factor.
    auto const sys = probe_system();
    Eigen::Index const samples = 400;

    SECTION("two outputs, one input")
    {
        Eigen::MatrixXd const U = ctrlpp::test::lcg(7, samples);
        Eigen::MatrixXd const Y = ctrlpp::test::simulate_innovation(sys.A, sys.B.leftCols(1), sys.C, sys.D.leftCols(1), sys.K, U, innovation(2, 0.2, samples));
        check_leading(Y, U, 5,
                {{
                        {ctrlpp::n4sid_weighting::n4sid, {0.45327669174270624, 0.049773385666547841, 0.037580801054278516, 0.020347140887203005}},
                        {ctrlpp::n4sid_weighting::moesp, {0.45043971444878028, 0.049319922915677779, 0.037438117051327831, 0.020333696644295879}},
                        {ctrlpp::n4sid_weighting::cva, {0.98321606731993627, 0.59002839373883909, 0.51476508025326873, 0.39055422094230258}},
                }});
    }

    SECTION("one output, two inputs")
    {
        Eigen::MatrixXd const U = two_input_record(samples);
        Eigen::MatrixXd const Y = ctrlpp::test::simulate_innovation(sys.A, sys.B, sys.C.topRows(1), sys.D.topRows(1), sys.K.leftCols(1), U, innovation(1, 0.2, samples));
        check_leading(Y, U, 5,
                {{
                        {ctrlpp::n4sid_weighting::n4sid, {0.44583394083175448, 0.056147742203588799, 0.015891536772953001, 0.0072241559263167502}},
                        {ctrlpp::n4sid_weighting::moesp, {0.43727170345671673, 0.055672674465038312, 0.015740745786572693, 0.0071010171841002969}},
                        {ctrlpp::n4sid_weighting::cva, {0.98113280625860289, 0.63469977470375616, 0.29783555048949717, 0.13750535858676352}},
                }});
    }
}

TEST_CASE("The inverse weight maps each weighted matrix back to its unweighted coordinates", "[n4sid]")
{
    Eigen::MatrixXd const U = two_input_record(2000);
    auto const blocks = ctrlpp::detail::factor_n4sid_blocks(probe_response(U, 0.2), U, 10);
    Eigen::MatrixXd const future = blocks.L.block(blocks.r1 + blocks.r2, blocks.r1, blocks.r3, blocks.r2 + blocks.r3);
    Eigen::MatrixXd const L32 = future.leftCols(blocks.r2);
    Eigen::MatrixXd const phi = future * future.transpose();
    Eigen::MatrixXd const O_i = ctrlpp::detail::oblique_projection(blocks);

    auto const n4sid = ctrlpp::detail::weigh_projection(blocks, ctrlpp::n4sid_weighting::n4sid);
    auto const moesp = ctrlpp::detail::weigh_projection(blocks, ctrlpp::n4sid_weighting::moesp);
    auto const cva = ctrlpp::detail::weigh_projection(blocks, ctrlpp::n4sid_weighting::cva);
    REQUIRE(n4sid.has_value());
    REQUIRE(moesp.has_value());
    REQUIRE(cva.has_value());

    CHECK((n4sid->w1_inverse * n4sid->matrix - O_i).norm() <= 1e-12 * O_i.norm());
    CHECK((moesp->w1_inverse * moesp->matrix - L32).norm() <= 1e-12 * L32.norm());
    CHECK((cva->w1_inverse * cva->matrix - L32).norm() <= 1e-12 * L32.norm());
    CHECK((cva->w1_inverse * cva->w1_inverse - phi).norm() <= 1e-12 * phi.norm());
}

TEST_CASE("CVA singular values are cosines of principal angles", "[n4sid]")
{
    Eigen::MatrixXd const U = two_input_record(2000);
    auto const sv = ctrlpp::n4sid_singular_values(probe_response(U, 0.2), U, weighted(ctrlpp::n4sid_weighting::cva));
    REQUIRE(sv.has_value());
    REQUIRE(sv->size() == 20);
    check_descending(*sv);
    CHECK(sv->minCoeff() >= 0.0);
    CHECK(sv->maxCoeff() <= 1.0 + 1e-12);
}

TEST_CASE("CVA refuses a record whose future outputs leave its weight singular", "[n4sid][refusal]")
{
    // The refusal threshold is l i eps = 4.4e-15 of the largest eigenvalue; on this record output noise of scale s
    // puts the eigenvalue ratio near 3.2e-1 s^2, so 5e-8 lands about six times below it and 3e-7 six times above.
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.0);
    auto const cva = weighted(ctrlpp::n4sid_weighting::cva);

    for(double const noise : {0.0, 1e-12, 5e-8})
    {
        auto const sv = ctrlpp::n4sid_singular_values(Y + output_noise(noise, 2000), U, cva);
        CAPTURE(noise);
        REQUIRE_FALSE(sv.has_value());
        CHECK(sv.error() == ctrlpp::sysid_error::weighting_not_invertible);
    }

    for(double const noise : {3e-7, 1e-6})
    {
        auto const sv = ctrlpp::n4sid_singular_values(Y + output_noise(noise, 2000), U, cva);
        CAPTURE(noise);
        REQUIRE(sv.has_value());
        CHECK(sv->size() == 20);
        CHECK(sv->minCoeff() >= 0.0);
        CHECK(sv->maxCoeff() <= 1.0 + 1e-8);
    }
}

TEST_CASE("n4sid singular values refuse records the projection cannot be formed from", "[n4sid][refusal]")
{
    Eigen::MatrixXd const U = two_input_record(200);
    Eigen::MatrixXd const Y = probe_response(U, 0.2);
    auto const refusal = [](const Eigen::MatrixXd& y, const Eigen::MatrixXd& u, std::size_t block_rows)
    {
        auto const sv = ctrlpp::n4sid_singular_values(y, u, {.block_rows = block_rows});
        REQUIRE_FALSE(sv.has_value());
        return sv.error();
    };

    CHECK(refusal(Y.leftCols(199), U, 3) == ctrlpp::sysid_error::record_length_mismatch);
    CHECK(refusal(Eigen::MatrixXd(0, 200), U, 3) == ctrlpp::sysid_error::record_rows_mismatch);
    CHECK(refusal(Eigen::MatrixXd(0, 199), U, 3) == ctrlpp::sysid_error::record_length_mismatch);
    CHECK(refusal(Y, U, 1) == ctrlpp::sysid_error::block_rows_below_order);
    CHECK(refusal(Y, U, 201) == ctrlpp::sysid_error::too_few_samples);

    Eigen::MatrixXd with_nan = Y;
    with_nan(1, 50) = std::nan("");
    CHECK(refusal(with_nan, U, 3) == ctrlpp::sysid_error::non_finite_sample);
}

TEST_CASE("n4sid singular values hold a record to the sample floor N + 1 >= 2i + 2(m + l)i", "[n4sid][refusal]")
{
    // m = l = 2 and i = 3 need N + 1 >= 6 + 24, so 29 samples are the fewest admitted.
    Eigen::MatrixXd const U = two_input_record(29);
    Eigen::MatrixXd const Y = probe_response(U, 0.2);

    auto const at_floor = ctrlpp::n4sid_singular_values(Y, U, {.block_rows = 3});
    REQUIRE(at_floor.has_value());
    CHECK(at_floor->size() == 6);
    CHECK(at_floor->allFinite());

    auto const below = ctrlpp::n4sid_singular_values(Y.leftCols(28), U.leftCols(28), {.block_rows = 3});
    REQUIRE_FALSE(below.has_value());
    CHECK(below.error() == ctrlpp::sysid_error::too_few_samples);
}

TEST_CASE("n4sid recovers a noise-free multi-input multi-output system", "[n4sid]")
{
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.0);
    auto const result = ctrlpp::n4sid<3, 2, 2>(Y, U, {.block_rows = 10});
    REQUIRE(result.has_value());
    check_recovers(*result, probe_system(), 1e-10);

    auto const sv = ctrlpp::n4sid_singular_values(Y, U, {.block_rows = 10});
    REQUIRE(sv.has_value());
    CHECK(result->singular_values == *sv);
    CHECK(result->condition_number == (*sv)(0) / (*sv)(2));
}

TEST_CASE("n4sid fits the initial state to the free response of the record", "[n4sid]")
{
    auto const sys = probe_system();
    Eigen::Vector3d const x0{1.0, -0.5, 0.3};
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.0) + free_response(sys.A, sys.C, x0, 2000);

    auto const result = ctrlpp::n4sid<3, 2, 2>(Y, U, {.block_rows = 10});
    REQUIRE(result.has_value());
    check_recovers(*result, sys, 1e-10);
    auto const& identified = result->system;
    Eigen::MatrixXd const fitted = free_response(identified.A, identified.C, result->initial_state, 12);
    CHECK((fitted - free_response(sys.A, sys.C, x0, 12)).cwiseAbs().maxCoeff() <= 1e-10);
}

TEST_CASE("n4sid defaults to min(2n, n + 10) block rows within the sample floor", "[n4sid]")
{
    Eigen::MatrixXd const U = two_input_record(2000);
    auto const r1 = ctrlpp::n4sid<3, 2, 2>(probe_response(U, 0.0), U);
    REQUIRE(r1.has_value());
    CHECK(r1->singular_values.size() == 2 * 6);
    check_recovers(*r1, probe_system(), 1e-10);

    // floor((N + 1) / 10) caps the block rows: n = 2 takes min(4, 12) = 4 at N = 60, n = 6 takes the cap,
    // which reaches 6 at N = 59 and is 5 at N = 58, and n = 11 takes n + 10 = 21 at N = 300.
    Eigen::MatrixXd const U300 = two_input_record(300);
    Eigen::MatrixXd const Y300 = two_state_response(U300, 0.2);
    CHECK(default_block_rows<2>(Y300.leftCols(60), U300.leftCols(60)) == 4);
    CHECK(default_block_rows<6>(Y300.leftCols(59), U300.leftCols(59)) == 6);
    CHECK(default_block_rows<6>(Y300.leftCols(58), U300.leftCols(58)) == 5);
    CHECK(default_block_rows<11>(Y300, U300) == 21);
}

TEST_CASE("n4sid with the MOESP weighting recovers the noise-free system, and CVA refuses it", "[n4sid]")
{
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.0);
    auto const moesp = ctrlpp::n4sid<3, 2, 2>(Y, U, weighted(ctrlpp::n4sid_weighting::moesp));
    REQUIRE(moesp.has_value());
    check_recovers(*moesp, probe_system(), 1e-10);

    auto const cva = ctrlpp::n4sid<3, 2, 2>(Y, U, weighted(ctrlpp::n4sid_weighting::cva));
    REQUIRE_FALSE(cva.has_value());
    CHECK(cva.error() == ctrlpp::sysid_error::weighting_not_invertible);
}

TEST_CASE("Each weighting reproduces the reference invariants of the noisy record", "[n4sid]")
{
    // From a separate implementation of the same algorithm on the same record and block rows.
    std::array<invariant_reference<2, 2>, 3> const references{{
            {ctrlpp::n4sid_weighting::n4sid, {0.50037014991799489, 0.84684400650801439, 0.84684400650801439}, {0.0, -0.13197240086341583, 0.13197240086341583},
                    {0.010208427457909954, -0.010185197525524048, 0.095202179763333089, 0.0078735114415459141, 0.49763671257114922, -0.0052971073963641721, 0.0028996381362695316,
                            0.99936092580452229, 0.42701446785975722, -0.0058639375185718656, 0.017234515344966939, 0.49956716002416435}},
            {ctrlpp::n4sid_weighting::moesp, {0.50037002567687294, 0.8468404994449843, 0.8468404994449843}, {0.0, -0.13199080341085426, 0.13199080341085426},
                    {0.010210831573327179, -0.010183544048492532, 0.095201622149959392, 0.0078742637948865865, 0.49762952071007899, -0.0052971899142464579, 0.0029007298343511432,
                            0.99936146694562566, 0.42701496686631091, -0.0058635301547958476, 0.017233789177406776, 0.49956752746643895}},
            {ctrlpp::n4sid_weighting::cva, {0.50036805487609393, 0.84683281194505833, 0.84683281194505833}, {0.0, -0.13197859947315999, 0.13197859947315999},
                    {0.01054258230046696, -0.011552456922157228, 0.095249763746879504, 0.0071595455694860935, 0.49785108097976133, -0.0054516107341820328, 0.0028636960466739587,
                            0.99885521339796191, 0.42724012070750361, -0.0059421639704612794, 0.017132387405553746, 0.49931519212398356}},
    }};
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.2);
    for(auto const& ref : references)
    {
        auto const result = ctrlpp::n4sid<3, 2, 2>(Y, U, weighted(ref.weighting));
        REQUIRE(result.has_value());
        check_invariants(*result, ref);
    }
}

TEST_CASE("n4sid recovers noise-free systems whose input count differs from the output count", "[n4sid]")
{
    auto sys = probe_system();
    Eigen::Index const samples = 2000;

    SECTION("two outputs, one input")
    {
        sys.B = Eigen::Vector3d{0.5, 0.3, 1.0};
        sys.D = Eigen::Vector2d{0.1, 0.0};
        Eigen::MatrixXd const U = ctrlpp::test::lcg(7, samples);
        Eigen::MatrixXd const Y = ctrlpp::test::simulate_innovation(sys.A, sys.B, sys.C, sys.D, sys.K, U, Eigen::MatrixXd::Zero(2, samples));
        auto const result = ctrlpp::n4sid<3, 1, 2>(Y, U);
        REQUIRE(result.has_value());
        check_recovers(*result, sys, 1e-10);
    }

    SECTION("one output, two inputs")
    {
        sys.C = Eigen::RowVector3d{1.0, 0.0, 1.0};
        sys.D = Eigen::RowVector2d{0.0, 0.1};
        sys.K = Eigen::Vector3d::Zero();
        Eigen::MatrixXd const U = two_input_record(samples);
        Eigen::MatrixXd const Y = ctrlpp::test::simulate_innovation(sys.A, sys.B, sys.C, sys.D, sys.K, U, Eigen::MatrixXd::Zero(1, samples));
        auto const result = ctrlpp::n4sid<3, 2, 1>(Y, U, {.block_rows = 8});
        REQUIRE(result.has_value());
        check_recovers(*result, sys, 1e-10);
    }
}

TEST_CASE("n4sid refuses records it cannot identify from, the earliest precondition first", "[n4sid][refusal]")
{
    using ctrlpp::sysid_error;
    Eigen::MatrixXd const U = two_input_record(200);
    Eigen::MatrixXd const Y = probe_response(U, 0.2);
    Eigen::MatrixXd three_rows(3, 200);
    three_rows << Y, Y.row(0);

    CHECK(refusal<3>(Y.leftCols(199), U, 3) == sysid_error::record_length_mismatch);
    CHECK(refusal<3>(three_rows, U, 3) == sysid_error::record_rows_mismatch);
    CHECK(refusal<3>(Y, U.topRows(1), 3) == sysid_error::record_rows_mismatch);
    CHECK(refusal<3, 1, 2>(Y, U.topRows(1), 2) == sysid_error::block_rows_below_order);
    CHECK(refusal<3>(Y, U, 201) == sysid_error::too_few_samples);
    CHECK(refusal<3>(Eigen::MatrixXd::Zero(2, 200), U, 3) == sysid_error::model_not_identified);

    Eigen::MatrixXd y_nan = Y;
    y_nan(1, 50) = std::nan("");
    Eigen::MatrixXd u_nan = U;
    u_nan(0, 70) = std::nan("");
    CHECK(refusal<3>(y_nan, U, 3) == sysid_error::non_finite_sample);
    CHECK(refusal<3>(Y, u_nan, 3) == sysid_error::non_finite_sample);

    Eigen::MatrixXd three_rows_nan = three_rows;
    three_rows_nan(2, 10) = std::nan("");
    CHECK(refusal<3>(three_rows.leftCols(199), U, 3) == sysid_error::record_length_mismatch);
    CHECK(refusal<3>(three_rows_nan, U, 3) == sysid_error::record_rows_mismatch);
    CHECK(refusal<3>(Y.leftCols(5), U.leftCols(5), 1) == sysid_error::block_rows_below_order);

    // The default block rows are floored at ceil(3 / 2) + 1 = 3, which 25 samples cannot carry.
    CHECK(refusal<3>(Y.leftCols(25), U.leftCols(25), 0) == sysid_error::too_few_samples);
}

TEST_CASE("n4sid holds a record to the sample floor and Gamma_(i-1) to full column rank", "[n4sid][refusal]")
{
    // m = l = 2 and i = 3 need N + 1 >= 2i + 2(m + l)i = 30.
    Eigen::MatrixXd const U = two_input_record(29);
    Eigen::MatrixXd const Y = two_state_response(U, 0.0);
    auto const at_floor = ctrlpp::n4sid<2, 2, 2>(Y, U, {.block_rows = 3});
    REQUIRE(at_floor.has_value());
    CHECK(at_floor->system.A.allFinite());
    CHECK(at_floor->system.B.allFinite());
    CHECK(refusal<2>(Y.leftCols(28), U.leftCols(28), 3) == ctrlpp::sysid_error::too_few_samples);

    // (i - 1) l >= n holds with equality at i = 2.
    Eigen::MatrixXd const U200 = two_input_record(200);
    Eigen::MatrixXd const Y200 = two_state_response(U200, 0.2);
    CHECK(ctrlpp::n4sid<2, 2, 2>(Y200, U200, {.block_rows = 2}).has_value());
    CHECK(refusal<2>(Y200, U200, 1) == ctrlpp::sysid_error::block_rows_below_order);
}

TEST_CASE("Each weighting reproduces the reference invariants of noisy records whose input count differs from the output count", "[n4sid]")
{
    // From a separate implementation of the same algorithm.
    Eigen::Index const samples = 2000;

    SECTION("two outputs, one input, ten block rows")
    {
        std::array<invariant_reference<1, 2>, 3> const references{{
                {ctrlpp::n4sid_weighting::n4sid, {0.5017572637606784, 0.8490293213835368, 0.8490293213835368}, {0.0, -0.1293000012086269, 0.1293000012086269},
                        {0.10961484831594995, -0.00947478013238845, 0.4968679438022052, 0.9942583005855721, 0.4265125556311177, 0.4948254432718798}},
                {ctrlpp::n4sid_weighting::moesp, {0.5017587874063809, 0.8490439916661259, 0.8490439916661259}, {0.0, -0.12930208267283289, 0.12930208267283289},
                        {0.10961464325530546, -0.009474514237790332, 0.49686857096786413, 0.9942578421546291, 0.42651057803029396, 0.49482610389933246}},
                {ctrlpp::n4sid_weighting::cva, {0.5017476041081252, 0.8490055977698148, 0.8490055977698148}, {0.0, -0.12923884928592266, 0.12923884928592266},
                        {0.10980749577260926, -0.009665889700858576, 0.4971103267203362, 0.9942254745148914, 0.426801350902053, 0.4948050469010405}},
        }};
        Eigen::MatrixXd const U = ctrlpp::test::lcg(7, samples);
        Eigen::MatrixXd const Y = two_output_response(U);
        for(auto const& ref : references)
        {
            auto const result = ctrlpp::n4sid<3, 1, 2>(Y, U, weighted(ref.weighting));
            REQUIRE(result.has_value());
            check_invariants(*result, ref);
        }
    }

    SECTION("one output, two inputs, eight block rows")
    {
        std::array<invariant_reference<2, 1>, 3> const references{{
                {ctrlpp::n4sid_weighting::n4sid, {0.5014723191679115, 0.8447500151764777, 0.8447500151764777}, {0.0, -0.14270354657186143, 0.14270354657186143},
                        {0.00777326562653065, 0.09506104528757495, 0.49082840751361057, 0.9987741817291382, 0.4172517856441925, 0.5125802904251847}},
                {ctrlpp::n4sid_weighting::moesp, {0.5015142264400051, 0.8447733203656369, 0.8447733203656369}, {0.0, -0.14275995283162699, 0.14275995283162699},
                        {0.007772809912980953, 0.09506104334157461, 0.49083154175132804, 0.9987694760300166, 0.4172479688876687, 0.5125843915942719}},
                {ctrlpp::n4sid_weighting::cva, {0.501353495511284, 0.8452209009109692, 0.8452209009109692}, {0.0, -0.14241457226469864, 0.14241457226469864},
                        {0.007762768594563826, 0.09505706815677203, 0.4908087431286929, 0.9987688471396408, 0.4172370413080543, 0.5125656266262298}},
        }};
        Eigen::MatrixXd const U = two_input_record(samples);
        Eigen::MatrixXd const Y = one_output_response(U);
        for(auto const& ref : references)
        {
            auto const result = ctrlpp::n4sid<3, 2, 1>(Y, U, {.weighting = ref.weighting, .block_rows = 8});
            REQUIRE(result.has_value());
            check_invariants(*result, ref);
        }
    }
}

TEST_CASE("n4sid fits the initial state of a noisy record over the whole record", "[n4sid]")
{
    // The free response C A^k x0, k = 0..11, column-major, of the reference fit on the noisy record from x0 = (1, -0.5, 0.3).
    std::array<double, 24> const reference{0.911808210801497, 0.2031452120987351, 0.7329654455593745, 0.09724090408380201, 0.5721881233138338, 0.045592757328248044, 0.4309791216170246,
            0.020862193909648347, 0.30978480149122645, 0.009384980621732743, 0.20818430176384173, 0.004344163992244094, 0.1251007894918792, 0.002351719901324944, 0.059001813916709264,
            0.001736377467003232, 0.008074259274220438, 0.001685610973535926, -0.029631122326224613, 0.0018153999090850213, -0.05608573841729832, 0.0019543317789545035,
            -0.07319744423983943, 0.0020351978049428423};
    auto const sys = probe_system();
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.2) + free_response(sys.A, sys.C, Eigen::Vector3d{1.0, -0.5, 0.3}, 2000);

    auto const result = ctrlpp::n4sid<3, 2, 2>(Y, U, {.block_rows = 10});
    REQUIRE(result.has_value());
    Eigen::VectorXd const fitted = free_response(result->system.A, result->system.C, result->initial_state, 12).reshaped();
    for(Eigen::Index k = 0; k < fitted.size(); ++k)
        CHECK(std::abs(fitted(k) - reference[static_cast<std::size_t>(k)]) <= 1e-10);
}

TEST_CASE("The residual covariance of the A and C fit matches the reference on the noisy record", "[n4sid]")
{
    // [Q S; S^T R], column-major, from a separate implementation of the same algorithm.
    struct covariance_reference
    {
        ctrlpp::n4sid_weighting weighting;
        std::array<double, 25> qsr;
    };
    std::array<covariance_reference, 3> const references{{
            {ctrlpp::n4sid_weighting::n4sid,
                    {0.002017085127212548, 0.00020436371242202753, -0.0002208404310080259, -0.0025074369747096615, -0.0003420803767461409, 0.00020436371242202753, 0.0020983453549507885,
                            -0.00040927912933011283, 5.820683307516644e-05, -0.00247940327056914, -0.0002208404310080259, -0.00040927912933011283, 0.00032482120193910583,
                            2.1598585824799524e-05, 0.0004802882874032282, -0.0025074369747096615, 5.820683307516644e-05, 2.1598585824799524e-05, 0.0033304420299254526,
                            6.177421382280615e-05, -0.0003420803767461409, -0.00247940327056914, 0.0004802882874032282, 6.177421382280615e-05, 0.0033032346595960665}},
            {ctrlpp::n4sid_weighting::moesp,
                    {0.002021426359939847, 0.00020659285035502933, -0.00021805906173475527, -0.002511289099693243, -0.00033299517457202626, 0.00020659285035502933,
                            0.0021161324599541804, -0.00041407217774922596, 4.6808893141187686e-05, -0.002490341379576377, -0.00021805906173475527, -0.00041407217774922596,
                            0.0003257098687648855, 1.9171970622964703e-05, 0.0004828352133594137, -0.002511289099693243, 4.6808893141187686e-05, 1.9171970622964703e-05,
                            0.003330443896487482, 6.177717451031108e-05, -0.00033299517457202626, -0.002490341379576377, 0.0004828352133594137, 6.177717451031108e-05,
                            0.0033032374279178493}},
            {ctrlpp::n4sid_weighting::cva,
                    {0.005488061825236132, -0.0006872337101833161, -0.001847546358703682, 9.984027960944833e-05, -0.004009623660484327, -0.0006872337101833161, 0.004590894807860685,
                            0.0008509388720747812, 0.0036980543214712794, 0.0006553568644910737, -0.001847546358703682, 0.0008509388720747812, 0.002481545725805243,
                            -0.00021736703295066815, 0.0013302571007320512, 9.984027960944833e-05, 0.0036980543214712794, -0.00021736703295066815, 0.00333035004810355,
                            6.174077161351545e-05, -0.004009623660484327, 0.0006553568644910737, 0.0013302571007320512, 6.174077161351545e-05, 0.003303198633015354}},
    }};
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.2);
    for(auto const& ref : references)
    {
        CAPTURE(static_cast<int>(ref.weighting));
        check_covariance(residual_covariance<2>(Y, U, 10, ref.weighting), ref.qsr);
    }

    // The records whose input count differs from the output count, at the N4SID weighting.
    std::array<double, 25> const two_outputs{0.0016180355430370505, -5.908405569974608e-05, -0.00013055204689157388, -0.0018129998312222245, -0.0013465725280819428,
            -5.908405569974608e-05, 0.004475897640100883, -0.0020195896207573665, 0.002314303383540299, -0.0028553755864736876, -0.00013055204689157388, -0.0020195896207573665,
            0.0011718640547194008, -0.0010796733539980379, 0.0014289738808305696, -0.0018129998312222245, 0.002314303383540299, -0.0010796733539980379, 0.0033397502134044554,
            4.615719779799822e-05, -0.0013465725280819428, -0.0028553755864736876, 0.0014289738808305696, 4.615719779799822e-05, 0.0033124255049883};
    std::array<double, 16> const one_output{0.005852139010845277, 7.01636297832297e-05, 0.0004386238311984001, -0.004449342977435659, 7.01636297832297e-05, 0.00010543808211331356,
            0.00025962912844431095, -9.517787320970506e-05, 0.0004386238311984001, 0.00025962912844431095, 0.0006517780885289985, -0.00043530754282873965, -0.004449342977435659,
            -9.517787320970506e-05, -0.00043530754282873965, 0.003399569167950244};
    Eigen::MatrixXd const u1 = ctrlpp::test::lcg(7, 2000);
    check_covariance(residual_covariance<2>(two_output_response(u1), u1, 10, ctrlpp::n4sid_weighting::n4sid), two_outputs);
    check_covariance(residual_covariance<1>(one_output_response(U), U, 8, ctrlpp::n4sid_weighting::n4sid), one_output);
}

TEST_CASE("n4sid refuses an input that leaves B and D undetermined", "[n4sid][refusal]")
{
    Eigen::MatrixXd const U = two_input_record(500);
    Eigen::MatrixXd const zero = Eigen::MatrixXd::Zero(2, 500);
    Eigen::MatrixXd const constant = Eigen::MatrixXd::Ones(2, 500);
    Eigen::MatrixXd duplicate = U;
    duplicate.row(1) = U.row(0);
    Eigen::MatrixXd A(2, 2);
    A << 0.8, 0.1, -0.2, 0.9;

    CHECK(refusal<2>(free_response(A, Eigen::MatrixXd::Identity(2, 2), Eigen::Vector2d{1.0, -1.0}, 500), zero, 6) == ctrlpp::sysid_error::model_not_identified);
    Eigen::MatrixXd one_zero = U;
    one_zero.row(1).setZero();
    CHECK(refusal<2>(two_state_response(one_zero, 0.0), one_zero, 6) == ctrlpp::sysid_error::model_not_identified);
    CHECK(refusal<2>(two_state_response(constant, 0.0), constant, 6) == ctrlpp::sysid_error::model_not_identified);
    CHECK(refusal<2>(two_state_response(constant, 0.2), constant, 6) == ctrlpp::sysid_error::model_not_identified);
    CHECK(refusal<2>(two_state_response(duplicate, 0.0), duplicate, 6) == ctrlpp::sysid_error::model_not_identified);
    CHECK(refusal<2>(two_state_response(duplicate, 0.2), duplicate, 6) == ctrlpp::sysid_error::model_not_identified);
    CHECK(ctrlpp::n4sid<2, 2, 2>(two_state_response(U, 0.0), U, {.block_rows = 6}).has_value());
}

// The excitation check scales each input row to unit norm, so one input far smaller or larger than another still
// counts as exciting; without that scaling, both records below are refused.
TEST_CASE("n4sid identifies a record whose inputs differ in scale by twelve orders of magnitude", "[n4sid]")
{
    auto const sys = probe_system();
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.2);
    Eigen::MatrixXd const truth = markov_parameters(sys.A, sys.B, sys.C, sys.D, 8);
    auto const markov_error = [&](const Eigen::MatrixXd& inputs, double scale)
    {
        auto const result = ctrlpp::n4sid<3, 2, 2>(Y, inputs, {.block_rows = 10});
        REQUIRE(result.has_value());
        Eigen::MatrixXd B = result->system.B, D = result->system.D;
        B.col(1) *= scale;
        D.col(1) *= scale;
        return (markov_parameters(result->system.A, B, result->system.C, D, 8) - truth).cwiseAbs().maxCoeff() / truth.cwiseAbs().maxCoeff();
    };
    double const reference = markov_error(U, 1.0);
    for(double const scale : {1e-12, 1e12})
    {
        CAPTURE(scale);
        Eigen::MatrixXd scaled = U;
        scaled.row(1) *= scale;
        CHECK(markov_error(scaled, scale) <= 1.1 * reference);
    }
}

// Van Overschee and De Moor (1996), Definition 5, p. 39: an input is persistently exciting of order 2i when its 2i
// block rows of past and future inputs have full row rank. Each input below falls short of that from the block row
// count listed with it. On a plant this slow, the Kronecker system for B and D can still read such an input as full rank.
TEST_CASE("n4sid refuses inputs that are not persistently exciting of order 2i on slow plants", "[n4sid][refusal]")
{
    struct shortfall
    {
        char const* name;
        std::size_t from;
        Eigen::RowVectorXd u;
    };
    Eigen::Index const samples = 2000;
    auto const shape = [samples](auto value)
    {
        Eigen::RowVectorXd u(samples);
        for(Eigen::Index k = 0; k < samples; ++k)
            u(k) = value(k);
        return u;
    };
    auto const tone = [](double w, double phase) { return [w, phase](Eigen::Index k) { return std::sin(w * static_cast<double>(k) + phase); }; };
    std::array<shortfall, 9> const inputs{{
            {"constant", 1, shape([](Eigen::Index) { return 1.0; })},
            {"step", 2, shape([](Eigen::Index k) { return k == 0 ? 0.0 : 1.0; })},
            {"ramp", 2, shape([](Eigen::Index k) { return static_cast<double>(k) / static_cast<double>(samples); })},
            {"alternating", 1, shape([](Eigen::Index k) { return k % 2 == 0 ? -1.0 : 1.0; })},
            {"period 3", 2, shape([](Eigen::Index k) { return k % 3 == 0 ? 1.0 : 0.0; })},
            {"period 4", 2, shape([](Eigen::Index k) { return k % 4 < 2 ? 1.0 : -1.0; })},
            {"one sinusoid", 2, shape(tone(0.3, 0.4))},
            {"two sinusoids", 3, shape([s1 = tone(0.3, 0.4), s2 = tone(0.71, 1.0)](Eigen::Index k) { return s1(k) + s2(k); })},
            {"six sinusoids", 7,
                    shape(
                            [](Eigen::Index k)
                            {
                                double sum = 0.0;
                                for(std::int32_t f = 1; f <= 6; ++f)
                                    sum += std::sin(0.21 * f * static_cast<double>(k) + f * f);
                                return sum;
                            })},
    }};
    auto const slow = [](const Eigen::RowVectorXd& u, double noise)
    {
        return ctrlpp::test::simulate_innovation(Eigen::Matrix<double, 1, 1>{0.999}, Eigen::Matrix<double, 1, 1>{0.5}, Eigen::Matrix<double, 1, 1>{1.0},
                Eigen::Matrix<double, 1, 1>{0.2}, Eigen::Matrix<double, 1, 1>{0.3}, u, noise * ctrlpp::test::lcg(13, u.cols()));
    };
    Eigen::RowVectorXd const white = ctrlpp::test::lcg(7, samples);
    // n4sid's default block row count at NX = 1 is 2.
    for(std::size_t const block_rows : {std::size_t{0}, std::size_t{2}, std::size_t{4}, std::size_t{8}, std::size_t{16}})
        for(double const noise : {0.0, 0.2})
        {
            CAPTURE(block_rows, noise);
            CHECK(ctrlpp::n4sid<1, 1, 1>(slow(white, noise), white, {.block_rows = block_rows}).has_value());
            for(auto const& input : inputs)
            {
                CAPTURE(input.name);
                if(std::max(block_rows, std::size_t{2}) < input.from)
                    continue;
                CHECK(refusal<1, 1, 1>(slow(input.u, noise), input.u, block_rows) == ctrlpp::sysid_error::model_not_identified);
            }
        }
}

// On this plant the B and D check alone accepts one sinusoid per input, with or without an offset.
TEST_CASE("n4sid refuses multi-input records that are not persistently exciting of order 2i on a slow plant", "[n4sid][refusal]")
{
    Eigen::MatrixXd A(2, 2), B(2, 2), D(2, 2);
    A << 0.999, 0.01, 0.0, 0.99;
    B << 0.5, 0.0, 0.3, 0.2;
    D << 0.0, 0.1, 0.0, 0.0;
    auto const slow = [&](const Eigen::MatrixXd& U, double noise)
    { return ctrlpp::test::simulate_innovation(A, B, Eigen::MatrixXd::Identity(2, 2), D, 0.2 * Eigen::MatrixXd::Identity(2, 2), U, innovation(2, noise, U.cols())); };
    Eigen::MatrixXd const white = two_input_record(2000);
    Eigen::MatrixXd constant(2, 2000), duplicate = white, one_constant = white;
    constant.row(0).setOnes();
    constant.row(1).setConstant(2.0);
    Eigen::MatrixXd step = constant;
    step.col(0).setZero();
    duplicate.row(1) = 2.0 * white.row(0);
    one_constant.row(1).setOnes();
    Eigen::MatrixXd tones(2, 2000);
    for(Eigen::Index k = 0; k < tones.cols(); ++k)
        for(Eigen::Index r = 0; r < 2; ++r)
            tones(r, k) = std::sin((0.3 + 0.17 * static_cast<double>(r)) * static_cast<double>(k) + 0.4);
    Eigen::MatrixXd const offset_tones = (tones.array() + 1.0).matrix();
    for(std::size_t const block_rows : {std::size_t{0}, std::size_t{2}, std::size_t{4}, std::size_t{16}})
        for(double const noise : {0.0, 0.2})
        {
            CAPTURE(block_rows, noise);
            CHECK(ctrlpp::n4sid<2, 2, 2>(slow(white, noise), white, {.block_rows = block_rows}).has_value());
            for(auto const& U : std::array<Eigen::MatrixXd, 6>{constant, step, duplicate, one_constant, tones, offset_tones})
                CHECK(refusal<2>(slow(U, noise), U, block_rows) == ctrlpp::sysid_error::model_not_identified);
        }
}

// A constant or step input on a plant with a time constant of a thousand samples, over records of ten and twenty time
// constants.
TEST_CASE("n4sid refuses constant and step inputs to a slow plant over long records", "[n4sid][refusal]")
{
    for(Eigen::Index const samples : {10000, 20000})
    {
        Eigen::RowVectorXd const constant = Eigen::RowVectorXd::Ones(samples);
        Eigen::RowVectorXd step = constant;
        step(0) = 0.0;
        for(double const noise : {0.0, 0.2})
            for(auto const& u : std::array<Eigen::RowVectorXd, 2>{constant, step})
            {
                CAPTURE(samples, noise);
                Eigen::MatrixXd const Y = ctrlpp::test::simulate_innovation(Eigen::Matrix<double, 1, 1>{0.999}, Eigen::Matrix<double, 1, 1>{0.5}, Eigen::Matrix<double, 1, 1>{1.0},
                        Eigen::Matrix<double, 1, 1>{0.2}, Eigen::Matrix<double, 1, 1>{0.3}, u, noise * ctrlpp::test::lcg(13, samples));
                CHECK(refusal<1, 1, 1>(Y, u, 0) == ctrlpp::sysid_error::model_not_identified);
                CHECK(refusal<1, 1, 1>(Y, u, 4) == ctrlpp::sysid_error::model_not_identified);
            }
    }
}

// A constant input determines only the static gain D + C (I - A)^-1 B, not B and D. PRBS on an offset of 1e3 determines
// both, and is identified about as accurately as PRBS without one; at much larger offsets a noisy estimate degrades.
TEST_CASE("n4sid refuses constant and step inputs and identifies offset PRBS at every record length and block row count", "[n4sid][refusal]")
{
    auto const prbs = [](double offset, Eigen::Index samples)
    {
        Eigen::RowVectorXd const w = ctrlpp::test::lcg(7, samples);
        return Eigen::RowVectorXd{w.unaryExpr([offset](double v) { return offset + (v >= 0.0 ? 1.0 : -1.0); })};
    };
    auto const siso = [](const Eigen::RowVectorXd& u, double noise)
    {
        return ctrlpp::test::simulate_innovation(Eigen::Matrix<double, 1, 1>{0.8}, Eigen::Matrix<double, 1, 1>{0.5}, Eigen::Matrix<double, 1, 1>{1.0}, Eigen::Matrix<double, 1, 1>{0.2},
                Eigen::Matrix<double, 1, 1>{0.3}, u, noise * ctrlpp::test::lcg(13, u.cols()));
    };
    auto const decision = []<std::size_t NX, std::size_t NY>(const Eigen::MatrixXd& Y, const Eigen::RowVectorXd& u, std::size_t block_rows)
    {
        auto const result = ctrlpp::n4sid<NX, 1, NY>(Y, u, {.block_rows = block_rows});
        return result ? std::optional<ctrlpp::sysid_error>{} : std::optional<ctrlpp::sysid_error>{result.error()};
    };
    auto const admitted = [](std::optional<ctrlpp::sysid_error> error) { return error != ctrlpp::sysid_error::too_few_samples && error != ctrlpp::sysid_error::block_rows_below_order; };
    auto const markov_error = []<std::size_t NX, std::size_t NY>(const Eigen::MatrixXd& Y, const Eigen::RowVectorXd& u, std::size_t block_rows, const Eigen::MatrixXd& truth)
    {
        auto const result = ctrlpp::n4sid<NX, 1, NY>(Y, u, {.block_rows = block_rows});
        REQUIRE(result.has_value());
        auto const& m = result->system;
        return (markov_parameters(m.A, m.B, m.C, m.D, 8) - truth).cwiseAbs().maxCoeff() / truth.cwiseAbs().maxCoeff();
    };
    auto const sys = probe_system();
    Eigen::MatrixXd const siso_truth = markov_parameters(Eigen::MatrixXd{{0.8}}, Eigen::MatrixXd{{0.5}}, Eigen::MatrixXd{{1.0}}, Eigen::MatrixXd{{0.2}}, 8);
    Eigen::MatrixXd const two_output_truth = markov_parameters(sys.A, Eigen::Vector3d{0.5, 0.3, 1.0}, sys.C, Eigen::Vector2d{0.1, 0.0}, 8);
    for(Eigen::Index const samples : {100, 1000, 5000})
    {
        Eigen::RowVectorXd const constant = Eigen::RowVectorXd::Ones(samples);
        Eigen::RowVectorXd step = constant;
        step(0) = 0.0;
        Eigen::RowVectorXd const centered = prbs(0.0, samples);
        Eigen::RowVectorXd const offset = prbs(1e3, samples);
        Eigen::RowVectorXd const white = ctrlpp::test::lcg(7, samples);
        for(std::size_t block_rows = 0; block_rows <= 12; block_rows += block_rows == 0 ? 2 : 1)
        {
            CAPTURE(samples, block_rows);
            if(admitted(decision.template operator()<1, 1>(siso(white, 0.0), white, block_rows)))
                for(double const noise : {0.0, 0.2})
                {
                    CAPTURE(noise);
                    CHECK(decision.template operator()<1, 1>(siso(constant, noise), constant, block_rows) == ctrlpp::sysid_error::model_not_identified);
                    CHECK(decision.template operator()<1, 1>(siso(step, noise), step, block_rows) == ctrlpp::sysid_error::model_not_identified);
                    CHECK_FALSE(decision.template operator()<1, 1>(siso(white, noise), white, block_rows).has_value());
                    double const reference = markov_error.template operator()<1, 1>(siso(centered, noise), centered, block_rows, siso_truth);
                    double const shifted = markov_error.template operator()<1, 1>(siso(offset, noise), offset, block_rows, siso_truth);
                    CHECK(shifted <= (noise == 0.0 ? 1e-9 : 4.0 * reference));
                }
            if(!admitted(decision.template operator()<3, 2>(two_output_response(white), white, block_rows)))
                continue;
            CHECK(decision.template operator()<3, 2>(two_output_response(constant), constant, block_rows) == ctrlpp::sysid_error::model_not_identified);
            CHECK(decision.template operator()<3, 2>(two_output_response(step), step, block_rows) == ctrlpp::sysid_error::model_not_identified);
            CHECK_FALSE(decision.template operator()<3, 2>(two_output_response(white), white, block_rows).has_value());
            double const reference = markov_error.template operator()<3, 2>(two_output_response(centered), centered, block_rows, two_output_truth);
            double const shifted = markov_error.template operator()<3, 2>(two_output_response(offset), offset, block_rows, two_output_truth);
            CHECK(shifted <= 4.0 * reference);
        }
    }
}

TEST_CASE("n4sid refuses a model whose simulation over the record overflows", "[n4sid][refusal]")
{
    // Closed-loop records of the unstable plant x+ = a x + u, y = x, under u = -(a - 0.5) y + r: the open-loop model
    // is identified, and its simulation over the record overflows in the metrics (a = 1.5) or in the x0 regressor C A^k
    // and the zero-state response (a = 1.2).
    auto const closed_loop = [](double a, Eigen::Index samples)
    {
        Eigen::MatrixXd UY(2, samples);
        Eigen::RowVectorXd const r = ctrlpp::test::lcg(7, samples);
        double x = 0.0;
        for(Eigen::Index k = 0; k < samples; ++k)
        {
            UY(1, k) = x;
            UY(0, k) = -(a - 0.5) * x + r(k);
            x = a * x + UY(0, k);
        }
        return UY;
    };
    for(auto const [a, samples] : std::array<std::pair<double, Eigen::Index>, 2>{{{1.5, 1000}, {1.2, 20000}}})
    {
        Eigen::MatrixXd const UY = closed_loop(a, samples);
        auto const result = ctrlpp::n4sid<1, 1, 1>(UY.row(1), UY.row(0), {.block_rows = 5});
        CAPTURE(a, samples);
        REQUIRE_FALSE(result.has_value());
        CHECK(result.error() == ctrlpp::sysid_error::model_not_identified);
    }

    // A second, stable output x2+ = 0.5 x2 + u keeps its metrics finite while the first output's overflow.
    Eigen::MatrixXd const UY = closed_loop(1.5, 1000);
    Eigen::MatrixXd Y(2, 1000);
    Y.row(0) = UY.row(1);
    double x2 = 0.0;
    for(Eigen::Index k = 0; k < Y.cols(); ++k)
    {
        Y(1, k) = x2;
        x2 = 0.5 * x2 + UY(0, k);
    }
    auto const two_outputs = ctrlpp::n4sid<2, 1, 2>(Y, UY.row(0), {.block_rows = 5});
    REQUIRE_FALSE(two_outputs.has_value());
    CHECK(two_outputs.error() == ctrlpp::sysid_error::model_not_identified);

    // An unstable mode the input does not reach: the zero-state response stays finite, the regressor C A^k does not.
    ctrlpp::discrete_state_space<double, 1, 1, 1> const unstable{
            Eigen::Matrix<double, 1, 1>{2.0}, Eigen::Matrix<double, 1, 1>{0.0}, Eigen::Matrix<double, 1, 1>{1.0}, Eigen::Matrix<double, 1, 1>{0.0}};
    Eigen::RowVectorXd const record = Eigen::RowVectorXd::Zero(1100);
    auto const x0 = ctrlpp::detail::fit_initial_state(unstable, record, record);
    REQUIRE_FALSE(x0.has_value());
    CHECK(x0.error() == ctrlpp::sysid_error::model_not_identified);

    // Every regressor entry 1.5^k is finite over a thousand samples, but its squared norm is not.
    ctrlpp::discrete_state_space<double, 1, 1, 1> const growing{
            Eigen::Matrix<double, 1, 1>{1.5}, Eigen::Matrix<double, 1, 1>{0.0}, Eigen::Matrix<double, 1, 1>{1.0}, Eigen::Matrix<double, 1, 1>{0.0}};
    Eigen::RowVectorXd free(1000);
    for(Eigen::Index k = 0; k < free.cols(); ++k)
        free(k) = std::pow(1.5, static_cast<double>(k));
    auto const overflowing = ctrlpp::detail::fit_initial_state(growing, free, Eigen::RowVectorXd::Zero(1000));
    REQUIRE_FALSE(overflowing.has_value());
    CHECK(overflowing.error() == ctrlpp::sysid_error::model_not_identified);
}

// The float rank threshold is 2 eps N against double's 10 eps N, so that a well-exciting float record is still
// accepted at a million samples, where 10 eps N exceeds one.
TEST_CASE("n4sid identifies a long float record and refuses float inputs that are not persistently exciting", "[n4sid][refusal]")
{
    auto const respond = [](double a, const Eigen::RowVectorXd& u)
    {
        return ctrlpp::test::simulate_innovation(Eigen::Matrix<double, 1, 1>{a}, Eigen::Matrix<double, 1, 1>{0.5}, Eigen::Matrix<double, 1, 1>{1.0}, Eigen::Matrix<double, 1, 1>{0.2},
                Eigen::Matrix<double, 1, 1>{0.0}, u, Eigen::RowVectorXd::Zero(u.cols()));
    };
    Eigen::RowVectorXd const long_white = ctrlpp::test::lcg(7, 1000000);
    auto const result = ctrlpp::n4sid<1, 1, 1>(respond(0.8, long_white).cast<float>().eval(), long_white.cast<float>().eval(), {.block_rows = 3});
    REQUIRE(result.has_value());
    auto const& m = result->system;
    Eigen::MatrixXd const truth = markov_parameters(Eigen::MatrixXd{{0.8}}, Eigen::MatrixXd{{0.5}}, Eigen::MatrixXd{{1.0}}, Eigen::MatrixXd{{0.2}}, 8);
    Eigen::MatrixXd const estimate = markov_parameters(m.A.cast<double>(), m.B.cast<double>(), m.C.cast<double>(), m.D.cast<double>(), 8);
    CHECK((estimate - truth).cwiseAbs().maxCoeff() <= 1e-3 * truth.cwiseAbs().maxCoeff());

    Eigen::RowVectorXd const white = ctrlpp::test::lcg(7, 2000);
    Eigen::RowVectorXd const constant = Eigen::RowVectorXd::Ones(2000);
    Eigen::RowVectorXf tone(2000);
    for(Eigen::Index k = 0; k < tone.cols(); ++k)
        tone(k) = std::sin(0.3f * static_cast<float>(k) + 0.4f);
    for(std::size_t const block_rows : {std::size_t{0}, std::size_t{4}})
    {
        CAPTURE(block_rows);
        CHECK(ctrlpp::n4sid<1, 1, 1>(respond(0.999, white).cast<float>().eval(), white.cast<float>().eval(), {.block_rows = block_rows}).has_value());
        auto const flat = ctrlpp::n4sid<1, 1, 1>(respond(0.999, constant).cast<float>().eval(), constant.cast<float>().eval(), {.block_rows = block_rows});
        REQUIRE_FALSE(flat.has_value());
        CHECK(flat.error() == ctrlpp::sysid_error::model_not_identified);
        auto const sinusoid = ctrlpp::n4sid<1, 1, 1>(respond(0.999, tone.cast<double>()).cast<float>().eval(), tone, {.block_rows = block_rows});
        REQUIRE_FALSE(sinusoid.has_value());
        CHECK(sinusoid.error() == ctrlpp::sysid_error::model_not_identified);
    }
}

// A sinusoid near the Nyquist frequency has the largest rounding level measured for an input that is not
// persistently exciting, about 0.5 to 0.7 eps N, so a rank threshold set below that would accept it.
TEST_CASE("n4sid refuses a sinusoid near the Nyquist frequency in double and in float", "[n4sid][refusal]")
{
    Eigen::Index const samples = 2000;
    Eigen::RowVectorXd tone(samples);
    Eigen::RowVectorXf float_tone(samples);
    for(Eigen::Index k = 0; k < samples; ++k)
    {
        tone(k) = std::sin(3.1 * static_cast<double>(k) + 0.3);
        float_tone(k) = std::sin(3.1f * static_cast<float>(k) + 0.3f);
    }
    auto const respond = [](double a, const Eigen::RowVectorXd& u, double noise)
    {
        return ctrlpp::test::simulate_innovation(Eigen::Matrix<double, 1, 1>{a}, Eigen::Matrix<double, 1, 1>{0.5}, Eigen::Matrix<double, 1, 1>{1.0}, Eigen::Matrix<double, 1, 1>{0.2},
                Eigen::Matrix<double, 1, 1>{0.3}, u, noise * ctrlpp::test::lcg(13, u.cols()));
    };
    for(double const a : {0.8, 0.999})
        for(double const noise : {0.0, 0.2})
        {
            CAPTURE(a, noise);
            CHECK(refusal<1, 1, 1>(respond(a, tone, noise), tone, 0) == ctrlpp::sysid_error::model_not_identified);
            auto const result = ctrlpp::n4sid<1, 1, 1>(respond(a, float_tone.cast<double>(), noise).cast<float>().eval(), float_tone);
            REQUIRE_FALSE(result.has_value());
            CHECK(result.error() == ctrlpp::sysid_error::model_not_identified);
        }
}

// The white input passes the excitation check; at four block rows a float output of 1e-13 leaves the B and D system
// rank deficient, and without that check the model's Markov parameters were off by 80 percent.
TEST_CASE("n4sid refuses a float record whose B and D system is rank deficient though its input is exciting", "[n4sid][refusal]")
{
    for(Eigen::Index const samples : {1000, 2000})
        for(double const noise : {0.0, 0.2})
        {
            CAPTURE(samples, noise);
            Eigen::RowVectorXd const white = ctrlpp::test::lcg(7, samples);
            Eigen::MatrixXd const Y = 1e-13 *
                    ctrlpp::test::simulate_innovation(Eigen::Matrix<double, 1, 1>{0.8}, Eigen::Matrix<double, 1, 1>{0.5}, Eigen::Matrix<double, 1, 1>{1.0},
                            Eigen::Matrix<double, 1, 1>{0.2}, Eigen::Matrix<double, 1, 1>{0.3}, white, noise * ctrlpp::test::lcg(13, samples));
            auto const result = ctrlpp::n4sid<1, 1, 1>(Y.cast<float>().eval(), white.cast<float>().eval(), {.block_rows = 4});
            REQUIRE_FALSE(result.has_value());
            CHECK(result.error() == ctrlpp::sysid_error::model_not_identified);
        }
}

TEST_CASE("n4sid refuses a finite record whose LQ factor overflows", "[n4sid][refusal]")
{
    // Samples near 1e200 are finite, but their squared norms in the LQ factorization are not.
    Eigen::MatrixXd const U = two_input_record(400);
    Eigen::MatrixXd const Y = 1e200 * probe_response(U, 0.2);
    Eigen::MatrixXd const U_large = 1e200 * U;
    REQUIRE(Y.allFinite());
    REQUIRE(U_large.allFinite());
    for(auto const weighting : {ctrlpp::n4sid_weighting::n4sid, ctrlpp::n4sid_weighting::moesp, ctrlpp::n4sid_weighting::cva})
    {
        CAPTURE(static_cast<int>(weighting));
        auto const sv = ctrlpp::n4sid_singular_values(Y, U_large, weighted(weighting));
        REQUIRE_FALSE(sv.has_value());
        CHECK(sv.error() == ctrlpp::sysid_error::model_not_identified);
        auto const model = ctrlpp::n4sid<3, 2, 2>(Y, U_large, weighted(weighting));
        REQUIRE_FALSE(model.has_value());
        CHECK(model.error() == ctrlpp::sysid_error::model_not_identified);
    }
}

TEST_CASE("n4sid refuses a finite record whose weighted projection is not finite", "[n4sid][refusal]")
{
    // At 1e-160 the LQ factor is finite, but the oblique projection computed from it is NaN.
    Eigen::MatrixXd const U = two_input_record(400);
    Eigen::MatrixXd const Y = 1e-160 * probe_response(U, 0.2);
    Eigen::MatrixXd const U_small = 1e-160 * U;
    auto const sv = ctrlpp::n4sid_singular_values(Y, U_small, weighted(ctrlpp::n4sid_weighting::n4sid));
    REQUIRE_FALSE(sv.has_value());
    CHECK(sv.error() == ctrlpp::sysid_error::model_not_identified);
    auto const model = ctrlpp::n4sid<3, 2, 2>(Y, U_small, weighted(ctrlpp::n4sid_weighting::n4sid));
    REQUIRE_FALSE(model.has_value());
    CHECK(model.error() == ctrlpp::sysid_error::model_not_identified);
}

TEST_CASE("n4sid refuses an order the weighted projection does not support", "[n4sid][refusal]")
{
    // One nonzero singular value cannot carry a second state: the condition number sv(0) / sv(1) is infinite.
    Eigen::MatrixXd rank_one = Eigen::MatrixXd::Zero(4, 6);
    rank_one(0, 0) = 1.0;
    auto const subspace = ctrlpp::detail::observability_from_svd<2>(ctrlpp::detail::unit_weighted(rank_one));
    REQUIRE_FALSE(subspace.has_value());
    CHECK(subspace.error() == ctrlpp::sysid_error::model_not_identified);
    CHECK(ctrlpp::detail::observability_from_svd<1>(ctrlpp::detail::unit_weighted(rank_one)).has_value());
}

namespace
{

// The fast-predictor system x(k+1) = A x + B u + K e, y = C x + D u + e with Re = 0.25, i = 8.
innovation_system fast_predictor_system()
{
    innovation_system sys{Eigen::MatrixXd(2, 2), Eigen::MatrixXd(2, 1), Eigen::MatrixXd(1, 2), Eigen::MatrixXd(1, 1), Eigen::MatrixXd(2, 1)};
    sys.A << 0.7, 0.2, -0.1, 0.5;
    sys.B << 1.0, 0.5;
    sys.C << 1.0, 0.0;
    sys.D << 0.3;
    sys.K << 0.5, 0.1;
    return sys;
}

// The noise Markov parameters CK and CAK, column-major, and the innovation covariance, column-major.
template <std::size_t NY>
struct noise_reference
{
    ctrlpp::n4sid_weighting weighting;
    std::array<double, 2 * NY * NY> noise_markov;
    std::array<double, NY * NY> innovation_covariance;
};

template <std::size_t NX, std::size_t NY>
void check_positive_definite(const ctrlpp::innovation_model<double, NX, NY>& model)
{
    auto const& Re = model.innovation_covariance;
    CAPTURE(Re);
    CHECK(Re == Re.transpose());
    CHECK(Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(Eigen::MatrixXd(Re)).eigenvalues().minCoeff() > 0.0);
}

template <std::size_t NU, std::size_t NY>
void check_noise_model(const ctrlpp::n4sid_result<double, 3, NU, NY>& result, const noise_reference<NY>& ref)
{
    REQUIRE(result.noise_model.has_value());
    auto const& model = *result.noise_model;
    check_positive_definite(model);
    auto const& sys = result.system;
    Eigen::VectorXd const markov = markov_parameters(sys.A, model.K, sys.C, Eigen::MatrixXd::Identity(NY, NY), 3).reshaped().tail(2 * NY * NY);
    Eigen::VectorXd const Re = model.innovation_covariance.reshaped();
    CAPTURE(static_cast<int>(ref.weighting), markov, Re);
    for(Eigen::Index k = 0; k < markov.size(); ++k)
        CHECK(std::abs(markov(k) - ref.noise_markov[static_cast<std::size_t>(k)]) <= 1e-10);
    for(Eigen::Index k = 0; k < Re.size(); ++k)
        CHECK(std::abs(Re(k) - ref.innovation_covariance[static_cast<std::size_t>(k)]) <= 1e-10);
}

template <std::size_t NX, std::size_t NY>
ctrlpp::detail::residual_covariance<double, NX, NY> unit_covariance(double output_power)
{
    ctrlpp::detail::residual_covariance<double, NX, NY> cov;
    cov.Q = Eigen::Matrix<double, int(NX), int(NX)>::Identity();
    cov.S = Eigen::Matrix<double, int(NX), int(NY)>::Zero();
    cov.R = Eigen::Matrix<double, int(NY), int(NY)>::Identity();
    cov.output_power = output_power;
    return cov;
}

}

TEST_CASE("n4sid returns the forward innovation model of a fast-predictor record", "[n4sid][noise]")
{
    // One realization at N = 16000; the bounds are about three times the error the reference implementation shows.
    auto const truth = fast_predictor_system();
    Eigen::MatrixXd const U = std::sqrt(12.0) * ctrlpp::test::lcg(7933, 16000);
    Eigen::MatrixXd const E = std::sqrt(3.0) * ctrlpp::test::lcg(101, 16000);
    auto const result = ctrlpp::n4sid<2>(ctrlpp::test::simulate_innovation(truth.A, truth.B, truth.C, truth.D, truth.K, U, E), U, {.block_rows = 8});
    REQUIRE(result.has_value());
    REQUIRE(result->noise_model.has_value());
    auto const& sys = result->system;
    auto const& model = *result->noise_model;

    // K in the true state basis: x_true = O_true^-1 O x over the first two observability rows.
    Eigen::Matrix2d O_true;
    O_true << truth.C, truth.C * truth.A;
    Eigen::Vector2d const OK{(sys.C * model.K)(0), (sys.C * sys.A * model.K)(0)};
    Eigen::Vector2d const K = O_true.inverse() * OK;
    CAPTURE(K, model.innovation_covariance);
    CHECK((K - truth.K).cwiseAbs().maxCoeff() <= 0.05);
    CHECK(std::abs(model.innovation_covariance(0, 0) - 0.25) <= 0.01);
}

TEST_CASE("Each weighting reproduces the reference noise model of the noisy record", "[n4sid][noise]")
{
    // From a separate implementation of the same algorithm, solving the filter Riccati equation directly.
    std::array<noise_reference<2>, 3> const references{{
            {ctrlpp::n4sid_weighting::n4sid,
                    {0.31004289087632619, 0.041054420717746974, -0.0035045349426105002, 0.40886246486427791, 0.25652947662562425, 0.018796781446353644, -0.0025453488291527267,
                            0.20456697195683499},
                    {0.0033764204933009411, 6.7447838845633505e-05, 6.7447838845633505e-05, 0.0033740851015981285}},
            {ctrlpp::n4sid_weighting::moesp,
                    {0.31004344899890973, 0.04105616307408709, -0.0035123354343396078, 0.40885912327059709, 0.25653158895148054, 0.018797861101989524, -0.0025494506414697176,
                            0.20456523795845091},
                    {0.0033764123931205171, 6.7448161083575984e-05, 6.7448161083575984e-05, 0.0033740826349331794}},
            {ctrlpp::n4sid_weighting::cva,
                    {0.31000242414151963, 0.041050364752391162, -0.0034307178607396009, 0.40888551975061649, 0.25652522927074911, 0.018794631569258011, -0.0025285665004822887,
                            0.20457854954370291},
                    {0.0033762808928835312, 6.741147364824497e-05, 6.741147364824497e-05, 0.0033740263163588428}},
    }};
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.2);
    for(auto const& ref : references)
    {
        auto const result = ctrlpp::n4sid<3, 2, 2>(Y, U, weighted(ref.weighting));
        REQUIRE(result.has_value());
        check_noise_model(*result, ref);
    }
}

TEST_CASE("n4sid returns the reference noise model of records whose input count differs from the output count", "[n4sid][noise]")
{
    Eigen::MatrixXd const u1 = ctrlpp::test::lcg(7, 2000);
    auto const two_outputs = ctrlpp::n4sid<3, 1, 2>(two_output_response(u1), u1, {.block_rows = 10});
    REQUIRE(two_outputs.has_value());
    check_noise_model(*two_outputs,
            noise_reference<2>{ctrlpp::n4sid_weighting::n4sid,
                    {0.31143972147750848, 0.045176655048177125, -0.008651855941265732, 0.41122808508857889, 0.25586401172815343, 0.020382326141203347, -0.0053961121190616631,
                            0.20636181060862238},
                    {0.0033769741937593515, 5.1630801647407437e-05, 5.1630801647407437e-05, 0.0033714418030376969}});

    Eigen::MatrixXd const U = two_input_record(2000);
    auto const one_output = ctrlpp::n4sid<3, 2, 1>(one_output_response(U), U, {.block_rows = 8});
    REQUIRE(one_output.has_value());
    check_noise_model(*one_output, noise_reference<1>{ctrlpp::n4sid_weighting::n4sid, {0.71217305712829659, 0.49413730897557673}, {0.0034731505735695434}});
}

TEST_CASE("n4sid keeps the system and leaves the noise model empty on noise-free records", "[n4sid][noise]")
{
    // The residual's output block is rounding on these records, at most 1e-30 of the output's mean square.
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.0);
    for(auto const weighting : {ctrlpp::n4sid_weighting::n4sid, ctrlpp::n4sid_weighting::moesp})
    {
        auto const result = ctrlpp::n4sid<3, 2, 2>(Y, U, weighted(weighting));
        REQUIRE(result.has_value());
        CAPTURE(static_cast<int>(weighting));
        check_recovers(*result, probe_system(), 1e-10);
        CHECK_FALSE(result->noise_model.has_value());
    }
    auto const scaled = ctrlpp::n4sid<3, 2, 2>(Eigen::MatrixXd(1e6 * Y), U, weighted(ctrlpp::n4sid_weighting::n4sid));
    REQUIRE(scaled.has_value());
    CHECK_FALSE(scaled->noise_model.has_value());
}

TEST_CASE("The noise model of a noisy record does not depend on the output scale", "[n4sid][noise]")
{
    // A judgment against an absolute threshold would empty the noise model of the record scaled by 1e-6.
    Eigen::MatrixXd const U = two_input_record(2000);
    Eigen::MatrixXd const Y = probe_response(U, 0.2);
    Eigen::MatrixXd const I = Eigen::MatrixXd::Identity(2, 2);
    for(auto const weighting : {ctrlpp::n4sid_weighting::n4sid, ctrlpp::n4sid_weighting::moesp, ctrlpp::n4sid_weighting::cva})
    {
        auto const reference = ctrlpp::n4sid<3, 2, 2>(Y, U, weighted(weighting));
        auto const scaled = ctrlpp::n4sid<3, 2, 2>(Eigen::MatrixXd(1e-6 * Y), U, weighted(weighting));
        REQUIRE(reference.has_value());
        REQUIRE(reference->noise_model.has_value());
        REQUIRE(scaled.has_value());
        CAPTURE(static_cast<int>(weighting));
        REQUIRE(scaled->noise_model.has_value());
        auto const& ref = *reference;
        auto const& s = *scaled;
        check_positive_definite(*s.noise_model);
        Eigen::MatrixXd const expected = markov_parameters(ref.system.A, ref.noise_model->K, ref.system.C, I, 7);
        CHECK((markov_parameters(s.system.A, s.noise_model->K, s.system.C, I, 7) - expected).cwiseAbs().maxCoeff() <= 1e-8);
        Eigen::Matrix2d const expected_Re = 1e-12 * ref.noise_model->innovation_covariance;
        CHECK((s.noise_model->innovation_covariance - expected_Re).norm() <= 1e-8 * expected_Re.norm());
    }
}

TEST_CASE("The residual covariance splits at the state order and carries the output's mean square", "[n4sid][noise]")
{
    Eigen::MatrixXd residual(3, 4);
    residual << 1.0, 0.0, 2.0, 0.0, 0.0, 1.0, 0.0, 1.0, 3.0, 0.0, 0.0, 4.0;
    Eigen::MatrixXd const Y_ii = Eigen::RowVector4d{3.0, 0.0, 4.0, 0.0};
    auto const cov = ctrlpp::detail::split_residual_covariance<2, 1>(residual, Y_ii);
    CHECK(cov.Q == Eigen::Matrix2d{{5.0, 0.0}, {0.0, 2.0}});
    CHECK(cov.S == Eigen::Vector2d{3.0, 4.0});
    CHECK(cov.R(0, 0) == 25.0);
    CHECK(cov.output_power == 25.0);
}

TEST_CASE("The output residual covariance is judged singular against the output's mean square", "[n4sid][noise]")
{
    Eigen::Matrix2d const A{{0.5, 0.0}, {0.0, 0.3}};
    Eigen::RowVector2d const C{1.0, 0.0};
    double const eps = std::numeric_limits<double>::epsilon();

    // R = 1 is well conditioned on its own scale, but it is 1e-16 of the output's mean square, below 1 * eps.
    CHECK_FALSE(ctrlpp::detail::identify_noise_model<double, 2, 1>(A, C, unit_covariance<2, 1>(1e16)).has_value());
    CHECK(ctrlpp::detail::identify_noise_model<double, 2, 1>(A, C, unit_covariance<2, 1>(1.0)).has_value());

    // Two outputs: the threshold is 2 eps times the output's mean square.
    Eigen::Matrix2d const I = Eigen::Matrix2d::Identity();
    CHECK_FALSE(ctrlpp::detail::identify_noise_model<double, 2, 2>(A, I, unit_covariance<2, 2>(1.0 / (1.5 * eps))).has_value());
    CHECK(ctrlpp::detail::identify_noise_model<double, 2, 2>(A, I, unit_covariance<2, 2>(1.0 / (2.5 * eps))).has_value());

    // The smallest eigenvalue decides: one output's variance is 1e-18 of the mean square, the other's is not, and R is
    // well enough conditioned on its own scale for the Riccati equation to solve.
    auto one_output_silent = unit_covariance<2, 2>(1e8);
    one_output_silent.R(1, 1) = 1e-10;
    CHECK_FALSE(ctrlpp::detail::identify_noise_model<double, 2, 2>(A, I, one_output_silent).has_value());
    one_output_silent.output_power = 1.0;
    CHECK(ctrlpp::detail::identify_noise_model<double, 2, 2>(A, I, one_output_silent).has_value());
}

TEST_CASE("The noise model is empty when the filter Riccati equation has no solution", "[n4sid][noise]")
{
    // A singular A passes the emptiness test (ratio 0.5); with S = 0 the dual Riccati equation's reduced A is A^T itself.
    Eigen::Matrix2d const A{{0.0, 0.0}, {1.0, 0.5}};
    Eigen::RowVector2d const C{1.0, 0.0};
    auto const cov = unit_covariance<2, 1>(2.0);
    auto const direct = ctrlpp::dare<double, 2, 1>(A.transpose(), C.transpose(), cov.Q, cov.R, cov.S);
    REQUIRE_FALSE(direct.has_value());
    CHECK(direct.error() == ctrlpp::dare_error::singular_a);
    CHECK_FALSE(ctrlpp::detail::identify_noise_model<double, 2, 1>(A, C, cov).has_value());
}

TEST_CASE("The noise model is empty, never non-finite, on a non-finite residual covariance", "[n4sid][noise]")
{
    Eigen::Matrix2d const A{{0.5, 0.0}, {0.0, 0.3}};
    Eigen::RowVector2d const C{1.0, 0.0};
    double const nan = std::numeric_limits<double>::quiet_NaN();
    double const inf = std::numeric_limits<double>::infinity();

    auto R = unit_covariance<2, 1>(1.0);
    R.R(0, 0) = nan;
    auto Q = unit_covariance<2, 1>(1.0);
    Q.Q(1, 1) = inf;
    auto S = unit_covariance<2, 1>(1.0);
    S.S(0, 0) = nan;
    for(auto const& cov : {R, Q, S, unit_covariance<2, 1>(inf), unit_covariance<2, 1>(nan)})
        CHECK_FALSE(ctrlpp::detail::identify_noise_model<double, 2, 1>(A, C, cov).has_value());
}

TEST_CASE("The noise model is empty when the innovation covariance overflows though the Riccati equation is solved", "[n4sid][noise]")
{
    // dare solves at an equilibrated scale and accepts a solution whose gain operand R + C P C^T overflows at the
    // caller's scale.
    Eigen::Matrix<double, 1, 1> const A{0.5}, C{1e5};
    auto cov = unit_covariance<1, 1>(1.0);
    cov.Q(0, 0) = 1e300;
    cov.R(0, 0) = 1e300;
    auto const direct = ctrlpp::dare<double, 1, 1>(A, C, cov.Q, cov.R, cov.S);
    REQUIRE(direct.has_value());
    CHECK(direct->K.allFinite());
    CHECK_FALSE((C * direct->P * C.transpose() + cov.R).allFinite());
    CHECK_FALSE(ctrlpp::detail::identify_noise_model<double, 1, 1>(A, C, cov).has_value());
}
