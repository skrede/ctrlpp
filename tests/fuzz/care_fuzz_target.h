#ifndef HPP_GUARD_CTRLPP_TESTS_FUZZ_CARE_FUZZ_TARGET_H
#define HPP_GUARD_CTRLPP_TESTS_FUZZ_CARE_FUZZ_TARGET_H

#include "ctrlpp/control/care.h"

#include "care_entitlement.h"
#include "riccati_fuzz_pose.h"
#include "care_quad_reference.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <cmath>
#include <limits>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdlib>

namespace ctrlpp::fuzz::care_target
{

// Detectability of (A, Q_factor): the stack [A - lambda I; Q_factor] has full column rank at every eigenvalue of A with
// a non-negative real part. The rank threshold is the factorization's own n eps relative to its largest pivot plus the
// computed eigenvalue's n eps ||A|| backward error.
// @cite golub2013 -- Golub & Van Loan, "Matrix Computations", 4th ed., 2013, Sec. 7.5
inline bool weight_detects_every_unstable_mode(const riccati_pose& pose)
{
    const Eigen::EigenSolver<Eigen::Matrix2d> eigensystem(pose.A, false);
    if(eigensystem.info() != Eigen::Success)
        return false;
    const Eigen::EigenSolver<Eigen::Matrix2d>::EigenvalueType spectrum = eigensystem.eigenvalues();
    const double eps = std::numeric_limits<double>::epsilon();
    for(int index = 0; index < 2; ++index)
    {
        const std::complex<double> mode = spectrum(index);
        if(mode.real() < 0.0)
            continue;
        Eigen::Matrix<std::complex<double>, 4, 2> pencil;
        pencil.topRows(2) = pose.A.cast<std::complex<double>>();
        pencil.bottomRows(2) = pose.Q_factor.cast<std::complex<double>>();
        pencil(0, 0) -= mode;
        pencil(1, 1) -= mode;
        const Eigen::ColPivHouseholderQR<Eigen::Matrix<std::complex<double>, 4, 2>> qr(pencil);
        const double threshold = 2.0 * eps * qr.maxPivot() + 2.0 * eps * pose.A.norm();
        for(int diagonal = 0; diagonal < 2; ++diagonal)
            if(!(std::abs(qr.matrixQR()(diagonal, diagonal)) > threshold))
                return false;
    }
    return true;
}

// The controllability matrix [B, AB] within one decade of a well-conditioned one, and A away from a Jordan form.
inline bool well_conditioned_pair(const riccati_pose& pose)
{
    Eigen::Matrix2d controllability;
    controllability.col(0) = pose.B;
    controllability.col(1) = pose.A * pose.B;
    const Eigen::JacobiSVD<Eigen::Matrix2d> svd(controllability);
    const Eigen::Vector2d singular_values = svd.singularValues();
    if(singular_values(1) < 0.02 || singular_values(0) / singular_values(1) > 10.0)
        return false;
    const double discriminant = pose.A.trace() * pose.A.trace() - 4.0 * pose.A.determinant();
    return std::abs(discriminant) >= pose.A.squaredNorm() / 100.0;
}

template <typename Scalar>
ctrlpp::expected<ctrlpp::care_result<Scalar, 2>, ctrlpp::care_error> solve(const riccati_pose& pose, std::int32_t method)
{
    const Eigen::Matrix<Scalar, 2, 2> A = pose.A.cast<Scalar>();
    const Eigen::Matrix<Scalar, 2, 1> B = pose.B.cast<Scalar>();
    const Eigen::Matrix<Scalar, 2, 2> Q = pose.Q.cast<Scalar>();
    const Eigen::Matrix<Scalar, 1, 1> R = pose.R.cast<Scalar>();
    if(method == 1)
        return ctrlpp::care<Scalar, 2, 1, ctrlpp::detail::schur_care_method>(A, B, Q, R);
    if(method == 2)
        return ctrlpp::care<Scalar, 2, 1, ctrlpp::detail::balanced_schur_care_method>(A, B, Q, R);
    return ctrlpp::care<Scalar, 2, 1>(A, B, Q, R);
}

// The forward error against a binary128 Newton-Kleinman refinement seeded from the answer, asked only where the
// continuous condition number entitles a backward-stable answer to half a significand; the solver's own acceptance
// rule is never consulted.
template <typename Scalar>
inline void check_forward_error(const riccati_pose& pose, const Eigen::Matrix2d& P)
{
    const ctrlpp::fuzz::riccati_reference_operands operands = ctrlpp::fuzz::reference_operands(pose, P);
    const auto reference = ctrlpp::fuzz::quad_refine_care(operands.A, operands.B, operands.Q, pose.R(0, 0), operands.P, ctrlpp::fuzz::riccati_reference_step_budget);
    if(!reference.converged || !ctrlpp::fuzz::care_forward_error_entitled<Scalar>(operands.A, operands.B, operands.Q, pose.R(0, 0), reference))
        return;
    ctrlpp::fuzz::quad distance_squared{};
    if(!ctrlpp::fuzz::quad_relative_distance_squared(operands.P, reference.P, distance_squared))
        return;
    if(distance_squared > ctrlpp::fuzz::quad{std::numeric_limits<Scalar>::epsilon()})
        std::abort();
}

// One-sided: only a resolved real part above the n eps ||A_cl|| backward-error margin refutes stability.
inline void check_closed_loop(const riccati_pose& pose, const Eigen::Matrix2d& P)
{
    const Eigen::Matrix<double, 1, 2> gain = (pose.B.transpose() * P / pose.R(0, 0)).eval();
    const Eigen::Matrix2d closed_loop = (pose.A - pose.B * gain).eval();
    if(!closed_loop.allFinite())
        return;
    const Eigen::EigenSolver<Eigen::Matrix2d> eigensystem(closed_loop, false);
    if(eigensystem.info() != Eigen::Success)
        return;
    const Eigen::EigenSolver<Eigen::Matrix2d>::EigenvalueType spectrum = eigensystem.eigenvalues();
    const double margin = 2.0 * std::numeric_limits<double>::epsilon() * closed_loop.norm();
    for(int index = 0; index < 2; ++index)
        if(spectrum(index).real() > margin)
            std::abort();
}

template <typename Scalar>
inline void check_answer(const riccati_pose& pose, const ctrlpp::care_result<Scalar, 2>& result)
{
    if(!result.P.allFinite())
        std::abort();
    if(!ctrlpp::detail::psd_within_rounding<Scalar, 2>(result.P))
        std::abort();
    const Eigen::Matrix2d P = result.P.template cast<double>();
    check_forward_error<Scalar>(pose, P);
    check_closed_loop(pose, P);
}

// Every method must answer this pose in both precisions, so a solver that refuses everything fails on the first input
// of any run, corpus replay included.
// @cite laub1979 -- Laub, "A Schur Method for Solving Algebraic Riccati Equations", 1979, Example 1
template <typename Scalar>
inline bool answers_anchor_pose()
{
    riccati_pose pose{};
    pose.A << 0.0, 1.0, 0.0, 0.0;
    pose.B << 0.0, 1.0;
    pose.Q << 1.0, 0.0, 0.0, 2.0;
    pose.R << 1.0;
    Eigen::Matrix2d exact;
    exact << 2.0, 1.0, 1.0, 2.0;
    const double tolerance = std::sqrt(double{std::numeric_limits<Scalar>::epsilon()}) * exact.norm();
    for(std::int32_t method = 0; method < 3; ++method)
    {
        const auto result = solve<Scalar>(pose, method);
        if(!result || !((result->P.template cast<double>() - exact).norm() <= tolerance))
            return false;
    }
    return true;
}

template <typename Scalar>
inline void run(const riccati_pose& pose, const ctrlpp::fuzz::riccati_pose_options& options)
{
    const riccati_pose rounded = ctrlpp::fuzz::round_riccati_pose<Scalar>(pose);
    const auto result = solve<Scalar>(rounded, options.method);
    if(result)
        check_answer<Scalar>(rounded, *result);
    else if(options.answerable_family)
        std::abort();
}

// Without `wide` the option bytes are ignored and only the default method in double is posed; with it the methods,
// float and the scale transforms are read, which reach the Schur method's known accuracy shortfall.
inline int one_input(const std::uint8_t* data, std::size_t size, bool wide)
{
    static const bool anchor_answered = answers_anchor_pose<double>() && answers_anchor_pose<float>();
    if(!anchor_answered)
        std::abort();

    riccati_pose pose{};
    if(!decode_riccati_fields(data, size, pose))
        return 0;
    riccati_pose_options options = wide ? decode_riccati_options(data, size) : riccati_pose_options{};
    if(options.answerable_family)
    {
        // With both modes unstable every method refuses a fraction of a percent of these draws, accurate answers
        // included, so the family keeps one mode stable and a refusal in it is a regression.
        if(!decode_answerable_family(data, pose, 0.0) || (pose.A(0, 0) > 0.0 && pose.A(1, 1) > 0.0))
            return 0;
    }
    else
    {
        if(!weight_detects_every_unstable_mode(pose) || !well_conditioned_pair(pose))
            return 0;
        options.column_shrink_exponent = 0;
        widen_riccati_pose(options, pose);
    }

    if(options.single_precision)
        run<float>(pose, options);
    else
        run<double>(pose, options);
    return 0;
}

}

#endif
