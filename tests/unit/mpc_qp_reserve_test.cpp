#include "ctrlpp/mpc/detail/qp_layout.h"
#include "ctrlpp/mpc/detail/qp_cost_triplets.h"
#include "ctrlpp/mpc/detail/qp_constraint_triplets.h"

#include "ctrlpp/mpc/terminal_set.h"

#include "ctrlpp/types.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <limits>
#include <vector>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace
{

constexpr std::size_t NX = 5;
constexpr std::size_t NU = 1;
constexpr std::int64_t nx = static_cast<std::int64_t>(NX);
constexpr std::int64_t nu = static_cast<std::int64_t>(NU);
constexpr std::int64_t storage_index_max = std::numeric_limits<Eigen::SparseMatrix<double, Eigen::ColMajor>::StorageIndex>::max();

// With no terminal set, NX = 5 and NU = 1 the constraint matrix's nonzero count is the binding cap; there N nx nx and
// (N + 1) nx (nx + 1) exceed INT32_MAX in the horizon's own type.
const std::int32_t largest_horizon = ctrlpp::detail::horizon_bound<NX, NU>(0);
const std::int64_t n = largest_horizon;

using state_vector = ctrlpp::Vector<double, NX>;
using input_vector = ctrlpp::Vector<double, NU>;
using state_matrix = ctrlpp::Matrix<double, NX, NX>;
using terminal = std::optional<ctrlpp::terminal_set<double, NX>>;
using triplet_list = std::vector<Eigen::Triplet<double>>;

enum class terminal_kind
{
    none,
    ellipsoid,
    polytope
};

ctrlpp::detail::qp_constraint_layout worst_case_layout(std::int32_t N, bool soft, const terminal& set)
{
    const std::optional<state_vector> x_bound = state_vector::Ones();
    const std::optional<input_vector> u_bound = input_vector::Ones();
    return ctrlpp::detail::constraint_layout<double, NX, NU>(N, x_bound, x_bound, soft, u_bound, u_bound, u_bound, set);
}

std::size_t constraint_reserve(std::int32_t N, bool soft, const terminal& set = {})
{
    return ctrlpp::detail::constraint_triplet_reserve<NX, NU>(N, worst_case_layout(N, soft, set), ctrlpp::detail::decision_layout<NX, NU>(N, soft));
}

std::size_t cost_reserve(std::int32_t N, bool soft)
{
    return ctrlpp::detail::cost_triplet_reserve<NX, NU>(N, ctrlpp::detail::decision_layout<NX, NU>(N, soft));
}

// A Hilbert matrix is dense and symmetric positive definite, so every emitter that skips zeros emits its full block.
state_matrix dense_state_matrix()
{
    state_matrix M;
    for(Eigen::Index i = 0; i < M.rows(); ++i)
        for(Eigen::Index j = 0; j < M.cols(); ++j)
            M(i, j) = 1.0 / static_cast<double>(1 + i + j);
    return M;
}

terminal make_terminal(terminal_kind kind)
{
    if(kind == terminal_kind::ellipsoid)
        return ctrlpp::ellipsoidal_set<double, NX>{dense_state_matrix() + state_matrix::Identity(), 1.0};
    if(kind == terminal_kind::polytope)
        return ctrlpp::polytopic_set<double, NX>{Eigen::Matrix<double, 3, static_cast<int>(NX)>::Constant(0.5), Eigen::VectorXd::Ones(3)};
    return {};
}

triplet_list emitted_constraint_triplets(std::int32_t N, bool soft, const terminal& set)
{
    const auto decision = ctrlpp::detail::decision_layout<NX, NU>(N, soft);
    const ctrlpp::Matrix<double, NX, NU> B = ctrlpp::Matrix<double, NX, NU>::Ones();
    triplet_list triplets;
    Eigen::Index row = 0;
    ctrlpp::detail::add_dynamics_triplets<double, NX, NU>(triplets, row, N, decision.n_x_total, dense_state_matrix(), B);
    ctrlpp::detail::add_state_bound_triplets<double, NX, NU>(triplets, row, N, decision.n_x_total, decision.n_u_total, soft);
    ctrlpp::detail::add_input_bound_triplets<double, NX, NU>(triplets, row, N, decision.n_x_total);
    ctrlpp::detail::add_rate_bound_triplets<double, NX, NU>(triplets, row, N, decision.n_x_total);
    if(set.has_value())
        ctrlpp::detail::add_terminal_set_triplets<double, NX>(triplets, row, N * nx, *set);
    ctrlpp::detail::add_slack_sign_triplets<double>(triplets, row, decision.n_x_total + decision.n_u_total, decision.n_slack);
    return triplets;
}

triplet_list emitted_cost_triplets(std::int32_t N, bool soft)
{
    const auto decision = ctrlpp::detail::decision_layout<NX, NU>(N, soft);
    const state_matrix Q = dense_state_matrix();
    const ctrlpp::Matrix<double, NU, NU> R = ctrlpp::Matrix<double, NU, NU>::Identity();
    triplet_list triplets;
    for(std::int32_t k = 0; k <= N; ++k)
        ctrlpp::detail::add_diagonal_block<double, NX, NU>(triplets, k * nx, Q, nx);
    for(std::int32_t k = 0; k < N; ++k)
        ctrlpp::detail::add_diagonal_block<double, NX, NU>(triplets, decision.n_x_total + k * nu, R, nu);
    if(soft)
        ctrlpp::detail::add_soft_constraint_triplets<double, NX, NU>(triplets, N, decision.n_x_total + decision.n_u_total, 1.0, {});
    return triplets;
}

}

TEST_CASE("the constraint triplet reserve is evaluated without overflow at the largest admitted horizon", "[mpc][reserve]")
{
    const std::int64_t dynamics = (n + 1) * nx + n * nx * nx + n * nx * nu;
    const std::int64_t state_bounds = n * nx;
    const std::int64_t slack_coupling = 2 * (2 * n * nx);
    const std::int64_t input_bounds = n * nu;
    const std::int64_t rate_bounds = 2 * n * nu;
    const std::int64_t expected = dynamics + state_bounds + slack_coupling + input_bounds + rate_bounds;

    REQUIRE(constraint_reserve(largest_horizon, true) == static_cast<std::size_t>(expected));
}

TEST_CASE("the cost triplet reserve is evaluated without overflow at the largest admitted horizon", "[mpc][reserve]")
{
    const std::int64_t state_weights = (n + 1) * nx * (nx + 1) / 2;
    const std::int64_t input_weights = n * nu * (nu + 1) / 2;
    const std::int64_t slack_weights = 2 * n * nx;
    const std::int64_t expected = state_weights + input_weights + slack_weights;

    REQUIRE(cost_reserve(largest_horizon, true) == static_cast<std::size_t>(expected));
}

TEST_CASE("the triplet reserves bound the triplets the emitters produce", "[mpc][reserve]")
{
    const std::int32_t N = GENERATE(1, 2, 5);
    const bool soft = GENERATE(true, false);
    const terminal_kind kind = GENERATE(terminal_kind::none, terminal_kind::ellipsoid, terminal_kind::polytope);
    const terminal set = make_terminal(kind);
    CAPTURE(N, soft, kind);

    const triplet_list constraint_triplets = emitted_constraint_triplets(N, soft, set);
    CHECK(constraint_reserve(N, soft, set) >= constraint_triplets.size());

    const triplet_list cost_triplets = emitted_cost_triplets(N, soft);
    CHECK(cost_reserve(N, soft) >= cost_triplets.size());
}

TEST_CASE("the binding reserve overflows one step past the bound", "[mpc][reserve]")
{
    CHECK(static_cast<std::int64_t>(constraint_reserve(largest_horizon, true)) <= storage_index_max);
    CHECK(static_cast<std::int64_t>(cost_reserve(largest_horizon, true)) <= storage_index_max);
    CHECK(static_cast<std::int64_t>(constraint_reserve(largest_horizon + 1, true)) > storage_index_max);
}
