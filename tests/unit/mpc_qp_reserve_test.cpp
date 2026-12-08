#include "ctrlpp/mpc/detail/qp_layout.h"

#include "ctrlpp/types.h"

#include <catch2/catch_test_macros.hpp>

#include <limits>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace
{

constexpr std::size_t NX = 5;
constexpr std::size_t NU = 1;
constexpr std::int64_t nx = static_cast<std::int64_t>(NX);
constexpr std::int64_t nu = static_cast<std::int64_t>(NU);

// The largest horizon mpc::create admits with no terminal set; there N nx nx and (N + 1) nx (nx + 1) exceed INT32_MAX.
constexpr std::int32_t largest_horizon =
        (std::numeric_limits<std::int32_t>::max() - static_cast<std::int32_t>(NX)) / (4 * static_cast<std::int32_t>(NX) + 2 * static_cast<std::int32_t>(NU));
constexpr std::int64_t n = largest_horizon;

using state_vector = ctrlpp::Vector<double, NX>;
using input_vector = ctrlpp::Vector<double, NU>;

ctrlpp::detail::qp_constraint_layout soft_layout()
{
    const std::optional<state_vector> x_bound = state_vector::Ones();
    const std::optional<input_vector> u_bound = input_vector::Ones();
    return ctrlpp::detail::constraint_layout<double, NX, NU>(largest_horizon, x_bound, x_bound, true, u_bound, u_bound, u_bound, {});
}

}

TEST_CASE("the constraint triplet reserve counts every nonzero at the largest admitted horizon", "[mpc][reserve]")
{
    const auto decision = ctrlpp::detail::decision_layout<NX, NU>(largest_horizon, true);
    const std::int64_t dynamics = (n + 1) * nx + n * nx * nx + n * nx * nu;
    const std::int64_t state_bounds = n * nx;
    const std::int64_t slack_coupling = 2 * (2 * n * nx);
    const std::int64_t input_bounds = n * nu;
    const std::int64_t rate_bounds = 2 * n * nu;
    const std::int64_t expected = dynamics + state_bounds + slack_coupling + input_bounds + rate_bounds;

    const std::size_t reserve = ctrlpp::detail::constraint_triplet_reserve<NX, NU>(largest_horizon, soft_layout(), decision);
    REQUIRE(reserve == static_cast<std::size_t>(expected));
}

TEST_CASE("the cost triplet reserve counts every nonzero at the largest admitted horizon", "[mpc][reserve]")
{
    const auto decision = ctrlpp::detail::decision_layout<NX, NU>(largest_horizon, true);
    const std::int64_t state_weights = (n + 1) * nx * (nx + 1) / 2;
    const std::int64_t input_weights = n * nu * (nu + 1) / 2;
    const std::int64_t slack_weights = 2 * n * nx;
    const std::int64_t expected = state_weights + input_weights + slack_weights;

    const std::size_t reserve = ctrlpp::detail::cost_triplet_reserve<NX, NU>(largest_horizon, decision);
    REQUIRE(reserve == static_cast<std::size_t>(expected));
}
