#ifndef HPP_GUARD_CTRLPP_SYSID_N4SID_H
#define HPP_GUARD_CTRLPP_SYSID_N4SID_H

// @cite vanoverscheedemoor1996 -- Sec. 4.3, pp. 111-115 (N4SID, MOESP and CVA as weightings of the oblique projection)

#include "ctrlpp/sysid/sysid_types.h"

#include "ctrlpp/sysid/detail/n4sid_weighting.h"
#include "ctrlpp/sysid/detail/subspace_record.h"
#include "ctrlpp/sysid/detail/n4sid_projection.h"

#include "ctrlpp/expected.h"

#include "ctrlpp/util/concepts.h"

#include <Eigen/Dense>

#include <cstddef>
#include <algorithm>

namespace ctrlpp
{

enum class n4sid_weighting
{
    n4sid,
    moesp,
    cva,
};

struct n4sid_config
{
    n4sid_weighting weighting = n4sid_weighting::n4sid;
    std::size_t block_rows = 0;
};

namespace detail
{

inline std::size_t resolve_n4sid_block_rows(std::size_t block_rows, Eigen::Index samples, Eigen::Index inputs, Eigen::Index outputs)
{
    if(block_rows != 0)
        return block_rows;
    auto const admitted = (samples + 1) / (2 * (inputs + outputs + 1));
    return static_cast<std::size_t>(std::min(admitted, Eigen::Index{30}));
}

// @cite vanoverscheedemoor1996 -- Sec. 6.1.2, pp. 167-168 (the MOESP weighting O_i Pi_{U_f perp} = L32 Q2^T)
template <typename Scalar>
expected<weighted_projection<Scalar>, sysid_error> weigh_projection(const n4sid_blocks<Scalar>& blocks, n4sid_weighting weighting)
{
    if(weighting == n4sid_weighting::cva)
        return cva_weighted(blocks);
    if(weighting == n4sid_weighting::moesp)
        return unit_weighted<Scalar>(blocks.L.block(blocks.r1 + blocks.r2, blocks.r1, blocks.r3, blocks.r2));
    return unit_weighted(oblique_projection(blocks));
}

}

template <typename DerivedY, typename DerivedU>
    requires ctrlpp_floating_scalar<typename DerivedY::Scalar>
expected<Eigen::VectorX<typename DerivedY::Scalar>, sysid_error> n4sid_singular_values(
        const Eigen::MatrixBase<DerivedY>& Y, const Eigen::MatrixBase<DerivedU>& U, const n4sid_config& cfg = {})
{
    using Scalar = typename DerivedY::Scalar;

    auto const ny = static_cast<std::size_t>(Y.rows());
    auto const nu = static_cast<std::size_t>(U.rows());
    auto const i = detail::resolve_n4sid_block_rows(cfg.block_rows, Y.cols(), U.rows(), Y.rows());
    if(auto const gate = detail::check_subspace_record(Y, U, ny, nu, i, 1, {2 * (nu + ny), 0}); !gate)
        return unexpected(gate.error());

    auto const blocks = detail::factor_n4sid_blocks(Y, U, static_cast<Eigen::Index>(i));
    auto const weighted = detail::weigh_projection(blocks, cfg.weighting);
    if(!weighted)
        return unexpected(weighted.error());
    Eigen::BDCSVD<Eigen::MatrixX<Scalar>> svd(weighted->matrix);
    return Eigen::VectorX<Scalar>{svd.singularValues()};
}

}

#endif
