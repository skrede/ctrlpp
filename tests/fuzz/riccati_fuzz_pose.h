#ifndef HPP_GUARD_CTRLPP_TESTS_FUZZ_RICCATI_FUZZ_POSE_H
#define HPP_GUARD_CTRLPP_TESTS_FUZZ_RICCATI_FUZZ_POSE_H

#include <Eigen/Dense>

#include <cmath>
#include <limits>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <algorithm>

namespace ctrlpp::fuzz
{

constexpr std::size_t riccati_field_bytes = 88;

// The optional bytes after the eleven fields; an input that stops at the fields decodes as all zero, the unscaled double
// pose with the default method.
struct riccati_pose_options
{
    std::int32_t method;
    bool single_precision;
    bool answerable_family;
    std::int32_t grading_exponent;
    std::int32_t state_weight_exponent;
    std::int32_t input_weight_exponent;
    std::int32_t column_shrink_exponent;
};

struct riccati_pose
{
    Eigen::Matrix2d A;
    Eigen::Vector2d B;
    Eigen::Matrix2d Q_factor;
    Eigen::Matrix2d Q;
    Eigen::Matrix<double, 1, 1> R;
};

inline riccati_pose_options decode_riccati_options(const std::uint8_t* data, std::size_t size)
{
    const auto signed_byte = [&](std::size_t index) { return index < size ? static_cast<std::int32_t>(static_cast<std::int8_t>(data[index])) : 0; };
    const std::uint8_t flags = riccati_field_bytes < size ? data[riccati_field_bytes] : 0;
    riccati_pose_options options{};
    options.method = flags & 3;
    options.single_precision = (flags & 4) != 0;
    options.answerable_family = (flags & 8) != 0;
    const std::int32_t weight_limit = options.single_precision ? 64 : 960;
    const std::int32_t grading_limit = options.single_precision ? 12 : 20;
    options.grading_exponent = std::clamp(signed_byte(89), -grading_limit, grading_limit);
    options.state_weight_exponent = std::clamp(8 * signed_byte(90), -weight_limit, weight_limit);
    options.input_weight_exponent = std::clamp(8 * signed_byte(91), -weight_limit, weight_limit);
    options.column_shrink_exponent = std::clamp(signed_byte(92), 0, options.single_precision ? 20 : 40);
    return options;
}

// Entries are clamped to [-2, 2] and flushed to zero below 0.02, and R = r^2 + 4e-3, so the filters each target applies
// act on a pose of unit scale.
inline bool decode_riccati_fields(const std::uint8_t* data, std::size_t size, riccati_pose& pose)
{
    if(size < riccati_field_bytes)
        return false;
    double fields[11];
    std::memcpy(fields, data, riccati_field_bytes);
    if(!std::all_of(std::begin(fields), std::end(fields), [](double x) { return std::isfinite(x); }))
        return false;

    const auto entry = [](double x)
    {
        const double clamped = std::clamp(x, -2.0, 2.0);
        return std::abs(clamped) < 0.02 ? 0.0 : clamped;
    };
    pose.A << entry(fields[0]), entry(fields[1]), entry(fields[2]), entry(fields[3]);
    pose.B << entry(fields[4]), entry(fields[5]);
    pose.Q_factor << entry(fields[6]), entry(fields[7]), entry(fields[8]), entry(fields[9]);
    pose.Q = pose.Q_factor.transpose() * pose.Q_factor;
    const double r = std::clamp(fields[10], -2.0, 2.0);
    pose.R << r * r + 4e-3;
    return true;
}

// A family every method is expected to answer: distinct real modes at least 0.5 apart, each input entry and weight in
// [0.5, 2]. The state matrix's entries stay at least `smallest_mode` away from zero.
inline bool decode_answerable_family(const std::uint8_t* data, riccati_pose& pose, double smallest_mode)
{
    double fields[11];
    std::memcpy(fields, data, riccati_field_bytes);
    const auto magnitude = [](double x, double low, double high) { return std::isfinite(x) ? std::clamp(std::abs(x), low, high) : low; };
    const auto signed_magnitude = [&](double x, double low, double high) { return std::signbit(x) ? -magnitude(x, low, high) : magnitude(x, low, high); };

    const double first_mode = signed_magnitude(fields[0], smallest_mode, 2.0);
    const double second_mode = signed_magnitude(fields[3], smallest_mode, 2.0);
    if(!(std::abs(first_mode - second_mode) >= 0.5))
        return false;
    pose.A << first_mode, 0.0, 0.0, second_mode;
    pose.B << signed_magnitude(fields[4], 0.5, 2.0), signed_magnitude(fields[5], 0.5, 2.0);
    pose.Q_factor << std::sqrt(magnitude(fields[6], 0.5, 2.0)), 0.0, 0.0, std::sqrt(magnitude(fields[9], 0.5, 2.0));
    pose.Q = pose.Q_factor.transpose() * pose.Q_factor;
    pose.R << magnitude(fields[10], 0.5, 2.0);
    return true;
}

// Exact power-of-two transforms: the grading is the similarity D^-1 A D, D^-1 B, D Q D with D = diag(1, 2^g), which only
// rescales the solution to D P D; the weight exponents scale Q and R apart, and the column shrink scales A's second
// column toward a singular state matrix.
inline void widen_riccati_pose(const riccati_pose_options& options, riccati_pose& pose)
{
    const double grade = std::ldexp(1.0, options.grading_exponent);
    pose.A(0, 1) *= grade;
    pose.A(1, 0) /= grade;
    pose.B(1) /= grade;
    pose.Q(0, 1) *= grade;
    pose.Q(1, 0) *= grade;
    pose.Q(1, 1) *= grade * grade;
    pose.Q *= std::ldexp(1.0, options.state_weight_exponent);
    pose.R *= std::ldexp(1.0, options.input_weight_exponent);
    pose.A.col(1) *= std::ldexp(1.0, -options.column_shrink_exponent);
}

template <typename Scalar>
riccati_pose round_riccati_pose(const riccati_pose& pose)
{
    riccati_pose rounded = pose;
    rounded.A = pose.A.cast<Scalar>().template cast<double>();
    rounded.B = pose.B.cast<Scalar>().template cast<double>();
    rounded.Q = pose.Q.cast<Scalar>().template cast<double>();
    rounded.R = pose.R.cast<Scalar>().template cast<double>();
    return rounded;
}

// The binary128 references read plain arrays of the binary64 pose.
struct riccati_reference_operands
{
    double A[2][2];
    double B[2];
    double Q[2][2];
    double P[2][2];
};

inline riccati_reference_operands reference_operands(const riccati_pose& pose, const Eigen::Matrix2d& P)
{
    riccati_reference_operands operands{};
    for(int i = 0; i < 2; ++i)
    {
        operands.B[i] = pose.B(i);
        for(int j = 0; j < 2; ++j)
        {
            operands.A[i][j] = pose.A(i, j);
            operands.Q[i][j] = pose.Q(i, j);
            operands.P[i][j] = P(i, j);
        }
    }
    return operands;
}

// Newton-Kleinman doubles the correct bits per step inside its basin, so 113 bits from one take ceil(log2(113)) = 7
// steps; four times that covers the approach from a stabilizing but inaccurate seed, and a budget too small yields
// no verdict rather than an abort.
constexpr int riccati_reference_step_budget = 4 * 7;

}

#endif
