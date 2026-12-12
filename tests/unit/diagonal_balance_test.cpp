#include "ctrlpp/detail/diagonal_balance.h"

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Core>

#include <limits>

TEST_CASE("balance_diagonal keeps each scale inside DGEBAL's limits", "[balance]")
{
    const double sfmin1 = std::numeric_limits<double>::min() / std::numeric_limits<double>::epsilon();
    const double sfmax1 = 1.0 / sfmin1;
    Eigen::Matrix2d M;
    M << 0.0, 1e300, 1e-300, 0.0;
    Eigen::Matrix2d balanced = M;
    Eigen::Vector2d scaling;
    ctrlpp::detail::balance_diagonal<double, 2>(balanced, scaling);

    for(Eigen::Index i = 0; i < 2; ++i)
    {
        CHECK(scaling(i) > sfmin1);
        CHECK(scaling(i) < sfmax1);
    }
    CHECK(balanced(0, 1) == M(0, 1) * scaling(1) / scaling(0));
    CHECK(balanced(1, 0) == M(1, 0) * scaling(0) / scaling(1));
}

TEST_CASE("balance_diagonal still balances a moderately graded matrix", "[balance]")
{
    Eigen::Matrix2d M;
    M << 1.0, 1e200, 1e-200, 1.0;
    Eigen::Matrix2d balanced = M;
    Eigen::Vector2d scaling;
    ctrlpp::detail::balance_diagonal<double, 2>(balanced, scaling);

    CHECK(balanced(0, 1) < 2.0);
    CHECK(balanced(1, 0) < 2.0);
    CHECK(balanced(0, 1) == M(0, 1) * scaling(1) / scaling(0));
    CHECK(balanced.diagonal() == M.diagonal());
}
