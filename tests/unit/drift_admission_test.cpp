#include "ctrlpp/detail/covariance_ops.h"

#include "ctrlpp/estimation/detail/filter_configuration.h"

#include "ctrlpp/lie/so3.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <cmath>
#include <limits>
#include <random>
#include <cstdint>
#include <cstring>
#include <numbers>
#include <algorithm>
#include <type_traits>

namespace
{

template <typename Scalar>
using matrix2 = Eigen::Matrix<Scalar, 2, 2>;

// Box-Muller over the engine's raw output: std::normal_distribution's sequence differs between standard
// libraries, and a survey that must find a refusal needs the same draws everywhere.
template <typename Scalar>
Scalar portable_gaussian(std::mt19937& rng)
{
    const double u1 = (static_cast<double>(rng()) + 0.5) / 4294967296.0;
    const double u2 = static_cast<double>(rng()) / 4294967296.0;
    return static_cast<Scalar>(std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * std::numbers::pi * u2));
}

template <typename Scalar>
bool bitwise_equal(const matrix2<Scalar>& a, const matrix2<Scalar>& b)
{
    return std::memcmp(a.data(), b.data(), sizeof(Scalar) * 4) == 0;
}

template <typename Scalar>
matrix2<Scalar> pair_matrix(Scalar diagonal, Scalar upper, Scalar lower)
{
    matrix2<Scalar> M;
    M << diagonal, upper, lower, diagonal;
    return M;
}

template <typename Scalar>
Eigen::Quaternion<Scalar> real_quaternion(Scalar w)
{
    return Eigen::Quaternion<Scalar>{w, Scalar{0}, Scalar{0}, Scalar{0}};
}

template <typename Scalar>
struct unit_norm_survey
{
    std::int32_t refused;
    Scalar worst_defect;
};

template <typename Scalar, typename Producer>
unit_norm_survey<Scalar> survey(Producer produce, std::int32_t draws = 100000)
{
    unit_norm_survey<Scalar> result{0, Scalar{0}};
    for(std::int32_t draw = 0; draw < draws; ++draw)
    {
        const Eigen::Quaternion<Scalar> q = produce();
        result.worst_defect = std::max(result.worst_defect, std::abs(q.norm() - Scalar{1}));
        if(!ctrlpp::detail::checked_unit_quaternion(q).has_value())
            ++result.refused;
    }
    return result;
}

}

TEMPLATE_TEST_CASE("An exactly symmetric matrix is admitted and left bitwise untouched", "[covariance][drift]", double, float)
{
    using Scalar = TestType;
    const Scalar dm = std::numeric_limits<Scalar>::denorm_min();
    const Scalar huge = std::numeric_limits<Scalar>::max() / Scalar{2} * Scalar{1.5};
    matrix2<Scalar> M;

    SECTION("normal scale") { M << Scalar{2}, Scalar{-0.25}, Scalar{-0.25}, Scalar{1}; }

    SECTION("subnormal entries") { M << Scalar{4} * dm, dm, dm, Scalar{3} * dm; }

    SECTION("entries above half the largest finite value") { M << huge, -huge, -huge, huge; }

    SECTION("signed zeros") { M << Scalar{1}, Scalar{-0.0}, Scalar{-0.0}, Scalar{-0.0}; }

    const matrix2<Scalar> original = M;
    REQUIRE(ctrlpp::detail::symmetrize_within_drift(M));
    CHECK(bitwise_equal(M, original));
}

TEMPLATE_TEST_CASE("An asymmetry at the counted bound is drift and becomes the midpoint", "[covariance][drift]", double, float)
{
    using Scalar = TestType;
    const Scalar eps = std::numeric_limits<Scalar>::epsilon();
    const Scalar half_ulp = eps / Scalar{2};
    REQUIRE(ctrlpp::detail::rounding_bound(2, Scalar{1}, Scalar{1}) == Scalar{2} * eps);

    const Scalar upper = Scalar{0.5};
    const Scalar lower = upper + Scalar{4} * half_ulp;
    matrix2<Scalar> M = pair_matrix(Scalar{1}, upper, lower);

    REQUIRE(ctrlpp::detail::symmetrize_within_drift(M));
    const Scalar midpoint = upper + (lower - upper) / Scalar{2};
    CHECK(M(0, 1) == midpoint);
    CHECK(M(1, 0) == midpoint);
    CHECK(M(0, 0) == Scalar{1});
    CHECK(M(1, 1) == Scalar{1});
}

TEMPLATE_TEST_CASE("An asymmetry beyond the counted bound is structure and is refused unchanged", "[covariance][drift]", double, float)
{
    using Scalar = TestType;
    const Scalar half_ulp = std::numeric_limits<Scalar>::epsilon() / Scalar{2};
    const matrix2<Scalar> original = pair_matrix(Scalar{1}, Scalar{0.5}, Scalar{0.5} + Scalar{5} * half_ulp);
    matrix2<Scalar> M = original;

    CHECK_FALSE(ctrlpp::detail::symmetrize_within_drift(M));
    CHECK(bitwise_equal(M, original));

    SECTION("a counted factor of two admits the same pair")
    {
        CHECK(ctrlpp::detail::symmetrize_within_drift(M, Scalar{2}));
        CHECK(M(0, 1) == M(1, 0));
    }

    SECTION("a structurally asymmetric matrix")
    {
        matrix2<Scalar> structural = pair_matrix(Scalar{1}, Scalar{0.5}, Scalar{0.25});
        const matrix2<Scalar> kept = structural;
        CHECK_FALSE(ctrlpp::detail::symmetrize_within_drift(structural));
        CHECK(bitwise_equal(structural, kept));
    }

    SECTION("a non-finite entry")
    {
        const Scalar inf = std::numeric_limits<Scalar>::infinity();
        matrix2<Scalar> diagonal = pair_matrix(inf, Scalar{0.5}, Scalar{0.5});
        CHECK_FALSE(ctrlpp::detail::symmetrize_within_drift(diagonal));
        const matrix2<Scalar> kept = pair_matrix(Scalar{1}, inf, Scalar{0.5});
        matrix2<Scalar> off_diagonal = kept;
        CHECK_FALSE(ctrlpp::detail::symmetrize_within_drift(off_diagonal));
        CHECK(bitwise_equal(off_diagonal, kept));
    }
}

// Below max|M_ij| = denorm_min / eps the relative term underflows, so the bound
// is the absolute N * denorm_min: two subnormal units for a two-by-two.
TEMPLATE_TEST_CASE("The asymmetry bound keeps its underflow term at subnormal scale", "[covariance][drift]", double, float)
{
    using Scalar = TestType;
    const Scalar dm = std::numeric_limits<Scalar>::denorm_min();
    const Scalar diagonal = std::ldexp(dm, 20);

    matrix2<Scalar> drift = pair_matrix(diagonal, dm, Scalar{3} * dm);
    REQUIRE(ctrlpp::detail::symmetrize_within_drift(drift));
    const Scalar midpoint = dm + (Scalar{3} * dm - dm) / Scalar{2};
    CHECK(drift(0, 1) == midpoint);
    CHECK(drift(1, 0) == midpoint);

    const matrix2<Scalar> original = pair_matrix(diagonal, dm, Scalar{4} * dm);
    matrix2<Scalar> structure = original;
    CHECK_FALSE(ctrlpp::detail::symmetrize_within_drift(structure));
    CHECK(bitwise_equal(structure, original));
}

TEMPLATE_TEST_CASE("The definiteness floor is the relative bound exactly from the underflow scale up", "[covariance][floor]", double, float)
{
    using Scalar = TestType;
    const Scalar eps = std::numeric_limits<Scalar>::epsilon();
    const Scalar dm = std::numeric_limits<Scalar>::denorm_min();
    const Scalar threshold = dm / eps;

    for(const Scalar scale : {threshold, Scalar{3} * threshold, Scalar{1}, std::numeric_limits<Scalar>::max() / Scalar{4}})
        CHECK(ctrlpp::detail::rounding_bound(2, scale, Scalar{1}) == Scalar{1} * Scalar{2} * eps * scale);
    CHECK(ctrlpp::detail::rounding_bound(2, threshold / Scalar{2}, Scalar{1}) == Scalar{2} * dm);
    CHECK(ctrlpp::detail::rounding_bound(2, Scalar{0}, Scalar{1}) == Scalar{2} * dm);
}

TEMPLATE_TEST_CASE("A subnormal-scale matrix is judged against the underflow floor", "[covariance][floor]", double, float)
{
    using Scalar = TestType;
    const Scalar dm = std::numeric_limits<Scalar>::denorm_min();
    const Scalar diagonal = std::ldexp(dm, 20);

    const matrix2<Scalar> within = Eigen::Matrix<Scalar, 2, 1>{diagonal, -dm}.asDiagonal();
    CHECK(ctrlpp::detail::psd_decomposition(within).psd);

    const matrix2<Scalar> beyond = Eigen::Matrix<Scalar, 2, 1>{diagonal, Scalar{-3} * dm}.asDiagonal();
    CHECK_FALSE(ctrlpp::detail::psd_decomposition(beyond).psd);
}

TEMPLATE_TEST_CASE("A normal-scale matrix keeps the relative definiteness floor", "[covariance][floor]", double, float)
{
    using Scalar = TestType;
    const Scalar eps = std::numeric_limits<Scalar>::epsilon();

    const matrix2<Scalar> within = Eigen::Matrix<Scalar, 2, 1>{Scalar{1}, -Scalar{2} * eps}.asDiagonal();
    CHECK(ctrlpp::detail::psd_decomposition(within).psd);

    const matrix2<Scalar> beyond = Eigen::Matrix<Scalar, 2, 1>{Scalar{1}, -Scalar{3} * eps}.asDiagonal();
    CHECK_FALSE(ctrlpp::detail::psd_decomposition(beyond).psd);
}

// The unit-norm bound is counted in single-precision epsilons whatever the scalar.
constexpr float float_eps = std::numeric_limits<float>::epsilon();

TEMPLATE_TEST_CASE("A quaternion norm within the counted unit-norm bound is drift", "[quaternion][drift]", double, float)
{
    using Scalar = TestType;
    const Scalar eps = static_cast<Scalar>(float_eps);
    REQUIRE(ctrlpp::detail::unit_quaternion_bound(Scalar{1}) == Scalar{16} * eps);

    CHECK(ctrlpp::detail::checked_unit_quaternion(real_quaternion(Scalar{1})).has_value());
    CHECK(ctrlpp::detail::checked_unit_quaternion(real_quaternion(Scalar{1} + Scalar{15} * eps)).has_value());
    CHECK(ctrlpp::detail::checked_unit_quaternion(real_quaternion(Scalar{1} - Scalar{15} * eps)).has_value());
}

TEMPLATE_TEST_CASE("A quaternion norm beyond the counted unit-norm bound is refused", "[quaternion][drift]", double, float)
{
    using Scalar = TestType;
    const Scalar eps = static_cast<Scalar>(float_eps);
    const Eigen::Quaternion<Scalar> beyond = real_quaternion(Scalar{1} + Scalar{17} * eps);

    const auto refused = ctrlpp::detail::checked_unit_quaternion(beyond);
    REQUIRE_FALSE(refused.has_value());
    CHECK(refused.error() == ctrlpp::filter_error::non_unit_quaternion);

    SECTION("a counted factor of two admits the same quaternion")
    {
        CHECK(ctrlpp::detail::checked_unit_quaternion(beyond, Scalar{2}).has_value());
    }

    SECTION("a literal written to four digits")
    {
        const auto literal = ctrlpp::detail::checked_unit_quaternion(Eigen::Quaternion<Scalar>{static_cast<Scalar>(0.7071), static_cast<Scalar>(0.7071), Scalar{0}, Scalar{0}});
        REQUIRE_FALSE(literal.has_value());
        CHECK(literal.error() == ctrlpp::filter_error::non_unit_quaternion);
    }

    SECTION("a quaternion of norm two")
    {
        const auto doubled = ctrlpp::detail::checked_unit_quaternion(real_quaternion(Scalar{2}));
        REQUIRE_FALSE(doubled.has_value());
        CHECK(doubled.error() == ctrlpp::filter_error::non_unit_quaternion);
    }
}

TEMPLATE_TEST_CASE("A zero or non-finite quaternion is degenerate ahead of the unit-norm check", "[quaternion][drift]", double, float)
{
    using Scalar = TestType;
    Eigen::Quaternion<Scalar> q = real_quaternion(Scalar{0});

    SECTION("zero") {}

    SECTION("a NaN component") { q.y() = std::numeric_limits<Scalar>::quiet_NaN(); }

    SECTION("an infinite component") { q.z() = std::numeric_limits<Scalar>::infinity(); }

    const auto refused = ctrlpp::detail::checked_unit_quaternion(q, Scalar{1});
    REQUIRE_FALSE(refused.has_value());
    CHECK(refused.error() == ctrlpp::filter_error::degenerate_quaternion);
}

TEMPLATE_TEST_CASE("Every quaternion a realistic producer emits is admitted at the default factor", "[quaternion][drift]", double, float)
{
    using Scalar = TestType;
    using vector3 = Eigen::Matrix<Scalar, 3, 1>;
    using vector4 = Eigen::Matrix<Scalar, 4, 1>;
    std::mt19937 rng{1u};
    std::normal_distribution<Scalar> gaussian;
    std::uniform_real_distribution<Scalar> angle{-std::numbers::pi_v<Scalar>, std::numbers::pi_v<Scalar>};
    unit_norm_survey<Scalar> result{0, Scalar{0}};

    SECTION("normalized Gaussian 4-vectors")
    {
        result = survey<Scalar>([&] { return Eigen::Quaternion<Scalar>{vector4{gaussian(rng), gaussian(rng), gaussian(rng), gaussian(rng)}.normalized()}; });
    }

    SECTION("angle-axis conversions")
    {
        result = survey<Scalar>([&] {
            const Scalar theta = angle(rng);
            const vector3 axis = vector3{gaussian(rng), gaussian(rng), gaussian(rng)}.normalized();
            return Eigen::Quaternion<Scalar>{Eigen::AngleAxis<Scalar>{theta, axis}};
        });
    }

    SECTION("the SO(3) exponential of Gaussian rotation vectors")
    {
        result = survey<Scalar>([&] { return ctrlpp::so3::exp<Scalar>(vector3{gaussian(rng), gaussian(rng), gaussian(rng)}); });
    }

    SECTION("yaw-pitch-roll compositions")
    {
        result = survey<Scalar>([&] {
            const Scalar yaw = angle(rng);
            const Scalar pitch = angle(rng);
            const Scalar roll = angle(rng);
            return Eigen::Quaternion<Scalar>{Eigen::AngleAxis<Scalar>{yaw, vector3::UnitZ()} * Eigen::AngleAxis<Scalar>{pitch, vector3::UnitY()} * Eigen::AngleAxis<Scalar>{roll, vector3::UnitX()}};
        });
    }

    CAPTURE(result.worst_defect / std::numeric_limits<Scalar>::epsilon());
    CHECK(result.refused == 0);
}

TEST_CASE("A double unit quaternion rounded to float is admitted at the default factor", "[quaternion][drift]")
{
    std::mt19937 rng{1u};
    std::normal_distribution<double> gaussian;
    const unit_norm_survey<float> result = survey<float>([&] {
        const Eigen::Vector4d v{gaussian(rng), gaussian(rng), gaussian(rng), gaussian(rng)};
        return Eigen::Quaternionf{v.normalized().cast<float>()};
    });

    CAPTURE(result.worst_defect / std::numeric_limits<float>::epsilon());
    CHECK(result.refused == 0);
}

TEMPLATE_TEST_CASE("A chain of forty unnormalized compositions of unit rotations is admitted", "[quaternion][drift]", double, float)
{
    using Scalar = TestType;
    using vector3 = Eigen::Matrix<Scalar, 3, 1>;
    std::mt19937 rng{3u};
    std::normal_distribution<Scalar> gaussian;
    const unit_norm_survey<Scalar> result = survey<Scalar>(
            [&]
            {
                Eigen::Quaternion<Scalar> q = ctrlpp::so3::exp<Scalar>(vector3{gaussian(rng), gaussian(rng), gaussian(rng)});
                for(std::int32_t k = 1; k < 40; ++k)
                    q = ctrlpp::so3::compose(q, ctrlpp::so3::exp<Scalar>(vector3{gaussian(rng), gaussian(rng), gaussian(rng)}));
                return q;
            },
            5000);

    CAPTURE(result.worst_defect / static_cast<Scalar>(float_eps));
    CHECK(result.refused == 0);
}

TEST_CASE("A float unit quaternion widened to double is admitted at the default factor", "[quaternion][drift]")
{
    std::mt19937 rng{1u};
    std::normal_distribution<float> gaussian;
    const unit_norm_survey<double> normalized = survey<double>(
            [&]
            {
                const Eigen::Vector4f v{gaussian(rng), gaussian(rng), gaussian(rng), gaussian(rng)};
                return Eigen::Quaterniond{v.normalized().cast<double>()};
            });
    const unit_norm_survey<double> exponential = survey<double>(
            [&]
            {
                const Eigen::Quaternionf q = ctrlpp::so3::exp<float>(Eigen::Vector3f{gaussian(rng), gaussian(rng), gaussian(rng)});
                return Eigen::Quaterniond{q.coeffs().cast<double>()};
            });

    CAPTURE(normalized.worst_defect / double{float_eps}, exponential.worst_defect / double{float_eps});
    CHECK(normalized.refused == 0);
    CHECK(exponential.refused == 0);
}

// The single-product count, N eps of the scale, refuses about one Gaussian 2 x 2 congruence J P J' in two
// hundred; the filters' covariance gate admits every one, with the rows of J of equal scale or three
// decades apart.
TEMPLATE_TEST_CASE("A covariance computed as a congruence is drift at the filters' covariance gate", "[covariance][drift]", double, float)
{
    using Scalar = TestType;
    std::mt19937 rng{11u};
    const Scalar spread = GENERATE(Scalar{1}, static_cast<Scalar>(1e-3));
    std::int32_t single_product_refusals = 0;
    std::int32_t refused = 0;
    for(std::int32_t draw = 0; draw < 20000; ++draw)
    {
        matrix2<Scalar> J;
        matrix2<Scalar> B;
        for(Eigen::Index i = 0; i < 4; ++i)
        {
            J(i) = portable_gaussian<Scalar>(rng);
            B(i) = portable_gaussian<Scalar>(rng);
        }
        matrix2<Scalar> P = B * B.transpose();
        P(0, 1) = P(1, 0);
        J.row(1) *= spread;
        matrix2<Scalar> M = J * P * J.transpose();
        matrix2<Scalar> copy = M;
        if(!ctrlpp::detail::symmetrize_within_drift(copy))
            ++single_product_refusals;
        const auto verdict = ctrlpp::detail::checked_covariance(M, ctrlpp::detail::process_noise_faults);
        if(!verdict.has_value() && verdict.error() == ctrlpp::filter_error::asymmetric_process_noise)
            ++refused;
    }

    CAPTURE(spread);
    CHECK(single_product_refusals > 0);
    CHECK(refused == 0);
}

template <typename Scalar>
using matrix3 = Eigen::Matrix<Scalar, 3, 3>;

template <typename Scalar>
matrix3<Scalar> mixed_scale(Scalar large, Scalar small, Scalar upper, Scalar lower)
{
    matrix3<Scalar> M = matrix3<Scalar>::Zero();
    M.diagonal() << large, small, small;
    M(1, 2) = upper;
    M(2, 1) = lower;
    return M;
}

template <typename Scalar>
bool refused_unchanged(const matrix3<Scalar>& original)
{
    matrix3<Scalar> M = original;
    const auto verdict = ctrlpp::detail::checked_covariance(M, ctrlpp::detail::process_noise_faults);
    const bool unchanged = std::memcmp(M.data(), original.data(), sizeof(Scalar) * 9) == 0;
    return !verdict.has_value() && verdict.error() == ctrlpp::filter_error::asymmetric_process_noise && unchanged;
}

// Each pair is judged on the scale of its own variances, sqrt(eps) sqrt(M_ii M_jj), so a large variance
// elsewhere in the matrix does not hide a half-filled correlation between two small ones.
TEMPLATE_TEST_CASE("The filters' covariance gate judges each pair on its own variances", "[covariance][drift]", double, float)
{
    using Scalar = TestType;
    const Scalar root_eps = std::sqrt(std::numeric_limits<Scalar>::epsilon());

    SECTION("a correlation of 0.9 in one triangle only is refused beside a large variance")
    {
        if constexpr(std::is_same_v<Scalar, double>)
        {
            CHECK(refused_unchanged(mixed_scale(1e4, 1e-6, 9e-7, 0.0)));
            CHECK(refused_unchanged(mixed_scale(1.0, 1e-8, 9e-9, 0.0)));
        }
        else
        {
            CHECK(refused_unchanged(mixed_scale(1.0f, 1e-4f, 9e-5f, 0.0f)));
            CHECK(refused_unchanged(mixed_scale(100.0f, 1e-2f, 9e-3f, 0.0f)));
        }
    }

    SECTION("the boundary follows the pair's variances")
    {
        const Scalar small = static_cast<Scalar>(0.1);
        const Scalar correlation = small / Scalar{2};
        matrix3<Scalar> within = mixed_scale(Scalar{1}, small, correlation, correlation + root_eps * small / Scalar{2});
        REQUIRE(ctrlpp::detail::checked_covariance(within, ctrlpp::detail::process_noise_faults).has_value());
        CHECK(within(1, 2) == within(2, 1));
        CHECK(refused_unchanged(mixed_scale(Scalar{1}, small, correlation, correlation + Scalar{2} * root_eps * small)));
    }
}
