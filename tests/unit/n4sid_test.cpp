#include "ctrlpp/sysid/n4sid.h"
#include "ctrlpp/sysid/moesp.h"

#include "../support/subspace_records.h"

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Dense>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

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

TEST_CASE("n4sid singular values refuse a record too short for two default block rows", "[n4sid][refusal]")
{
    for(Eigen::Index const samples : {3, 9})
    {
        Eigen::MatrixXd const U = two_input_record(samples);
        auto const sv = ctrlpp::n4sid_singular_values(probe_response(U, 0.2), U);
        REQUIRE_FALSE(sv.has_value());
        CAPTURE(samples);
        CHECK(sv.error() == ctrlpp::sysid_error::block_rows_below_order);
    }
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
