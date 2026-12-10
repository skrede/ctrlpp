#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_SUBSPACE_RECORD_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_SUBSPACE_RECORD_H

#include "ctrlpp/sysid/sysid_types.h"

#include "ctrlpp/expected.h"

#include <Eigen/Dense>

#include <cstddef>
#include <algorithm>

namespace ctrlpp::detail
{

// The column count j = N - 2i + 1 a subspace projection needs, as a * i + b.
struct subspace_floor
{
    std::size_t columns_per_block_row;
    std::size_t extra_columns;
};

// Capped so the default meets the moesp sample floor N + 1 >= (NU + 2) i + order.
inline std::size_t resolve_block_rows(std::size_t block_rows, Eigen::Index samples, Eigen::Index inputs, std::size_t order)
{
    if(block_rows != 0)
        return block_rows;
    auto const floor_rows = std::max(samples + 1 - static_cast<Eigen::Index>(order), Eigen::Index{0}) / (inputs + 2);
    return static_cast<std::size_t>(std::min({samples / 4, Eigen::Index{30}, floor_rows}));
}

template <typename Derived1, typename Derived2>
expected<void, sysid_error> check_subspace_record(
        const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U, std::size_t ny, std::size_t nu, std::size_t i, std::size_t order, subspace_floor floor)
{
    if(Y.cols() != U.cols())
        return unexpected(sysid_error::record_length_mismatch);
    if(ny == 0 || nu == 0 || static_cast<std::size_t>(Y.rows()) != ny || static_cast<std::size_t>(U.rows()) != nu)
        return unexpected(sysid_error::record_rows_mismatch);
    auto const samples = static_cast<std::size_t>(Y.cols());
    if(i == 0 || (i - 1) * ny < order)
        return unexpected(sysid_error::block_rows_below_order);
    // N - 2i + 1 < a i + b, rearranged so no unsigned subtraction wraps; i > N
    // already implies it and bounds the products away from overflow.
    if(i > samples || samples + 1 < 2 * i + floor.columns_per_block_row * i + floor.extra_columns)
        return unexpected(sysid_error::too_few_samples);
    if(!Y.allFinite() || !U.allFinite())
        return unexpected(sysid_error::non_finite_sample);
    return {};
}

}

#endif
