#ifndef HPP_GUARD_CTRLPP_TESTS_FUZZ_DARE_FUZZ_TARGET_H
#define HPP_GUARD_CTRLPP_TESTS_FUZZ_DARE_FUZZ_TARGET_H

#include "ctrlpp/control/dare.h"

#include "riccati_fuzz_pose.h"
#include "dare_quad_reference.h"

#include <Eigen/Dense>

#include <cmath>
#include <limits>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <type_traits>

namespace ctrlpp::fuzz::dare_target
{

inline bool singular_values_within_a_decade(const Eigen::Matrix2d& M)
{
    const Eigen::JacobiSVD<Eigen::Matrix2d> svd(M);
    const Eigen::Vector2d singular_values = svd.singularValues();
    return singular_values(1) >= 0.02 && singular_values(0) / singular_values(1) <= 10.0;
}

// A and [B, AB] within one decade of well-conditioned, an invertible weight factor, and A away from a Jordan form.
inline bool well_posed(const riccati_pose& pose)
{
    Eigen::Matrix2d controllability;
    controllability.col(0) = pose.B;
    controllability.col(1) = pose.A * pose.B;
    if(!singular_values_within_a_decade(pose.A) || !singular_values_within_a_decade(controllability))
        return false;
    if(!pose.Q_factor.colPivHouseholderQr().isInvertible())
        return false;
    const double discriminant = pose.A.trace() * pose.A.trace() - 4.0 * pose.A.determinant();
    return std::abs(discriminant) >= pose.A.squaredNorm() / 100.0;
}

template <typename Scalar>
ctrlpp::expected<ctrlpp::dare_result<Scalar, 2, 1>, ctrlpp::dare_error> solve(const riccati_pose& pose)
{
    return ctrlpp::dare<Scalar, 2, 1>(pose.A.cast<Scalar>().eval(), pose.B.cast<Scalar>().eval(), pose.Q.cast<Scalar>().eval(), pose.R.cast<Scalar>().eval());
}

// The answer must keep half its significand against a binary128 Newton-Kleinman refinement seeded from it; the
// solver's own forward-error estimate is never consulted.
template <typename Scalar>
inline void check_forward_error(const riccati_pose& pose, const Eigen::Matrix2d& P)
{
    const ctrlpp::fuzz::riccati_reference_operands operands = ctrlpp::fuzz::reference_operands(pose, P);
    const auto reference = ctrlpp::fuzz::quad_refine_dare(operands.A, operands.B, operands.Q, pose.R(0, 0), operands.P, ctrlpp::fuzz::riccati_reference_step_budget);
    ctrlpp::fuzz::quad distance_squared{};
    if(!reference.converged || !ctrlpp::fuzz::quad_relative_distance_squared(operands.P, reference.P, distance_squared))
        return;
    if(distance_squared > ctrlpp::fuzz::quad{std::numeric_limits<Scalar>::epsilon()})
        std::abort();
}

template <typename Scalar>
inline void check_answer(const riccati_pose& pose, const ctrlpp::dare_result<Scalar, 2, 1>& result)
{
    if(!result.P.allFinite() || !result.K.allFinite())
        std::abort();
    if(!ctrlpp::detail::psd_within_rounding<Scalar, 2>(result.P))
        std::abort();
    check_forward_error<Scalar>(pose, result.P.template cast<double>());
}

// Both precisions must answer this pose, whose solution is (1 + sqrt 5) / 2 Q, so a solver that refuses everything
// fails on the first input of any run, corpus replay included.
template <typename Scalar>
inline bool answers_anchor_pose()
{
    riccati_pose pose{};
    pose.A << 4.0, 3.0, -4.5, -3.5;
    pose.B << 1.0, -1.0;
    pose.Q << 9.0, 6.0, 6.0, 4.0;
    pose.R << 1.0;
    const Eigen::Matrix2d exact = (1.0 + std::sqrt(5.0)) / 2.0 * pose.Q;
    const auto result = solve<Scalar>(pose);
    return result && (result->P.template cast<double>() - exact).norm() <= std::sqrt(double{std::numeric_limits<Scalar>::epsilon()}) * exact.norm();
}

// The solver's own estimate, re-formed at the caller's scale from the returned P, must not refute the claim it
// accepted. Only the unscaled pose is checked: under the scale transforms the gain re-formed from P is unreliable.
inline void check_estimate_agrees(const riccati_pose& pose, const Eigen::Matrix2d& P)
{
    const Eigen::Matrix<double, 1, 1> S = pose.R + pose.B.transpose() * P * pose.B;
    const Eigen::Matrix<double, 1, 2> K = S.inverse() * pose.B.transpose() * P * pose.A;
    const Eigen::Matrix2d residual = pose.A.transpose() * P * pose.A - P - pose.A.transpose() * P * pose.B * K + pose.Q;
    const Eigen::Matrix2d closed_loop = pose.A - pose.B * K;
    if(ctrlpp::detail::riccati_forward_error_verdict<double, 2>(closed_loop, residual, P) == ctrlpp::detail::riccati_accuracy::exceeded)
        std::abort();
}

template <typename Scalar>
inline void run(const riccati_pose& pose, bool answerable_family, bool unscaled)
{
    const riccati_pose rounded = round_riccati_pose<Scalar>(pose);
    const auto result = solve<Scalar>(rounded);
    if(!result)
    {
        if(answerable_family)
            std::abort();
        return;
    }
    check_answer<Scalar>(rounded, *result);
    if constexpr(std::is_same_v<Scalar, double>)
        if(unscaled)
            check_estimate_agrees(rounded, result->P);
}

// Without `wide` the option bytes are ignored and only the plain pose in double is posed; with it the families, float
// and the scale transforms are read, which reach the documented under-prediction of the forward-error estimate.
inline int one_input(const std::uint8_t* data, std::size_t size, bool wide)
{
    static const bool anchor_answered = answers_anchor_pose<double>() && answers_anchor_pose<float>();
    if(!anchor_answered)
        std::abort();

    riccati_pose pose{};
    if(!decode_riccati_fields(data, size, pose))
        return 0;
    const riccati_pose_options options = wide ? decode_riccati_options(data, size) : riccati_pose_options{};
    const bool unscaled = !options.answerable_family && options.grading_exponent == 0 && options.state_weight_exponent == 0 && options.input_weight_exponent == 0 &&
            options.column_shrink_exponent == 0;
    if(options.answerable_family)
    {
        if(!decode_answerable_family(data, pose, 0.25))
            return 0;
    }
    else
    {
        if(!well_posed(pose))
            return 0;
        widen_riccati_pose(options, pose);
    }

    if(options.single_precision)
        run<float>(pose, options.answerable_family, unscaled);
    else
        run<double>(pose, options.answerable_family, unscaled);
    return 0;
}

}

#endif
