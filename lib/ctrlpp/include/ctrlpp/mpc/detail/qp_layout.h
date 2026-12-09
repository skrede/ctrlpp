#ifndef HPP_GUARD_CTRLPP_MPC_DETAIL_QP_LAYOUT_H
#define HPP_GUARD_CTRLPP_MPC_DETAIL_QP_LAYOUT_H

#include "ctrlpp/mpc/terminal_set.h"

#include "ctrlpp/types.h"

#include <Eigen/SparseCore>

#include <limits>
#include <cstddef>
#include <cstdint>
#include <variant>
#include <optional>
#include <algorithm>
#include <type_traits>

namespace ctrlpp::detail
{

template <typename Scalar, std::size_t NX>
inline Eigen::Index terminal_constraint_rows(const std::optional<terminal_set<Scalar, NX>>& terminal_constraint)
{
    constexpr int nx = static_cast<int>(NX);
    if(!terminal_constraint.has_value())
        return 0;
    return std::visit(
            [](const auto& s) -> Eigen::Index
            {
                using T = std::decay_t<decltype(s)>;
                if constexpr(std::is_same_v<T, ellipsoidal_set<Scalar, NX>>)
                    return nx;
                else
                    return s.H.rows();
            },
            *terminal_constraint);
}

// The cost matrix and the constraint matrix must agree on the decision width, so the slack count is decided here.
template <std::size_t NX>
inline Eigen::Index slack_columns(std::int32_t N, bool has_soft_constraints)
{
    constexpr int nx = static_cast<int>(NX);
    return has_soft_constraints ? 2 * N * nx : 0;
}

// Every block's presence is read off the optionals here and only here, so the constraint matrix, the bounds vectors
// and the per-solve rate-bound refresh cannot disagree on where a block starts or how tall the QP is.
struct qp_constraint_layout
{
    Eigen::Index state_row;
    Eigen::Index input_row;
    Eigen::Index rate_row;
    Eigen::Index terminal_row;
    Eigen::Index slack_row;
    Eigen::Index n_con;
};

template <typename Scalar, std::size_t NX, std::size_t NU>
inline qp_constraint_layout constraint_layout(std::int32_t N, const std::optional<Vector<Scalar, NX>>& x_min, const std::optional<Vector<Scalar, NX>>& x_max, bool has_soft_constraints,
        const std::optional<Vector<Scalar, NU>>& u_min, const std::optional<Vector<Scalar, NU>>& u_max, const std::optional<Vector<Scalar, NU>>& du_max,
        const std::optional<terminal_set<Scalar, NX>>& terminal_constraint)
{
    constexpr int nx = static_cast<int>(NX);
    constexpr int nu = static_cast<int>(NU);

    const Eigen::Index state_row = (N + 1) * nx;
    const Eigen::Index input_row = state_row + ((x_min.has_value() || x_max.has_value()) ? N * nx : 0);
    const Eigen::Index rate_row = input_row + ((u_min.has_value() || u_max.has_value()) ? N * nu : 0);
    const Eigen::Index terminal_row = rate_row + (du_max.has_value() ? N * nu : 0);
    const Eigen::Index slack_row = terminal_row + terminal_constraint_rows<Scalar, NX>(terminal_constraint);

    return {state_row, input_row, rate_row, terminal_row, slack_row, slack_row + slack_columns<NX>(N, has_soft_constraints)};
}

struct qp_decision_layout
{
    Eigen::Index n_x_total;
    Eigen::Index n_u_total;
    Eigen::Index n_slack;
    Eigen::Index n_dec;
};

template <std::size_t NX, std::size_t NU>
inline qp_decision_layout decision_layout(std::int32_t N, bool has_soft_constraints)
{
    constexpr int nx = static_cast<int>(NX);
    constexpr int nu = static_cast<int>(NU);

    const Eigen::Index n_x_total = (N + 1) * nx;
    const Eigen::Index n_u_total = N * nu;
    const Eigen::Index n_slack = slack_columns<NX>(N, has_soft_constraints);
    return {n_x_total, n_u_total, n_slack, n_x_total + n_u_total + n_slack};
}

inline std::int32_t representable_horizon(std::int64_t limit, std::int64_t constant, std::int64_t per_step)
{
    return static_cast<std::int32_t>(std::clamp<std::int64_t>((limit - constant) / per_step, 0, std::numeric_limits<std::int32_t>::max()));
}

template <std::size_t NX, std::size_t NU>
inline std::int32_t horizon_bound(Eigen::Index terminal_rows)
{
    constexpr std::int64_t nx = static_cast<std::int64_t>(NX);
    constexpr std::int64_t nu = static_cast<std::int64_t>(NU);
    constexpr std::int64_t row_limit = std::numeric_limits<std::int32_t>::max();
    constexpr std::int64_t nonzero_limit = std::numeric_limits<Eigen::SparseMatrix<double, Eigen::ColMajor>::StorageIndex>::max();
    const std::int64_t n_terminal = static_cast<std::int64_t>(terminal_rows);

    const std::int32_t rows = representable_horizon(row_limit, nx + n_terminal, 4 * nx + 2 * nu);
    const std::int32_t constraint_nonzeros = representable_horizon(nonzero_limit, nx + n_terminal * nx, nx * nx + nx * nu + 6 * nx + 3 * nu);
    const std::int32_t cost_nonzeros = representable_horizon(nonzero_limit, nx * (nx + 1) / 2, nx * (nx + 1) / 2 + nu * (nu + 1) / 2 + 2 * nx);
    return std::min({rows, constraint_nonzeros, cost_nonzeros});
}

template <std::size_t NX, std::size_t NU>
inline std::size_t constraint_triplet_reserve(std::int32_t N, const qp_constraint_layout& layout, const qp_decision_layout& decision)
{
    constexpr Eigen::Index nx = static_cast<Eigen::Index>(NX);
    constexpr Eigen::Index nu = static_cast<Eigen::Index>(NU);
    const Eigen::Index n = static_cast<Eigen::Index>(N);
    return static_cast<std::size_t>((n + 1) * nx + n * nx * nx + n * nx * nu + (layout.input_row - layout.state_row) + 2 * decision.n_slack + (layout.rate_row - layout.input_row) +
            2 * (layout.terminal_row - layout.rate_row) + (layout.slack_row - layout.terminal_row) * nx);
}

template <std::size_t NX, std::size_t NU>
inline std::size_t cost_triplet_reserve(std::int32_t N, const qp_decision_layout& decision)
{
    constexpr Eigen::Index nx = static_cast<Eigen::Index>(NX);
    constexpr Eigen::Index nu = static_cast<Eigen::Index>(NU);
    const Eigen::Index n = static_cast<Eigen::Index>(N);
    return static_cast<std::size_t>((n + 1) * nx * (nx + 1) / 2 + n * nu * (nu + 1) / 2 + decision.n_slack);
}

}

#endif
