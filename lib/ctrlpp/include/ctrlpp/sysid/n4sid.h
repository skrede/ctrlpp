#ifndef HPP_GUARD_CTRLPP_SYSID_N4SID_H
#define HPP_GUARD_CTRLPP_SYSID_N4SID_H

// @cite vanoverscheedemoor1996 -- Sec. 4.3, pp. 111-115 (N4SID, MOESP and CVA as weightings of the oblique projection)

#include "ctrlpp/sysid/fit_metrics.h"
#include "ctrlpp/sysid/sysid_types.h"
#include "ctrlpp/sysid/sysid_result.h"

#include "ctrlpp/sysid/detail/n4sid_input_fit.h"
#include "ctrlpp/sysid/detail/n4sid_state_fit.h"
#include "ctrlpp/sysid/detail/n4sid_weighting.h"
#include "ctrlpp/sysid/detail/subspace_record.h"
#include "ctrlpp/sysid/detail/n4sid_projection.h"
#include "ctrlpp/sysid/detail/subspace_metrics.h"
#include "ctrlpp/sysid/detail/n4sid_noise_model.h"

#include "ctrlpp/types.h"
#include "ctrlpp/expected.h"

#include "ctrlpp/util/concepts.h"

#include "ctrlpp/model/state_space.h"

#include <Eigen/Dense>

#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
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

// Two block rows, ceil(1 / l) + 1, are the fewest that admit one state for any output count, so a record too
// short for them is left to the sample check.
inline std::size_t resolve_n4sid_block_rows(std::size_t block_rows, Eigen::Index samples, Eigen::Index inputs, Eigen::Index outputs)
{
    if(block_rows != 0)
        return block_rows;
    auto const admitted = (samples + 1) / (2 * (inputs + outputs + 1));
    return static_cast<std::size_t>(std::clamp(admitted, Eigen::Index{2}, Eigen::Index{30}));
}

// min(2n, n + 10), capped by the largest i the sample count admits. The lower bound ceil(n / l) + 1 keeps
// Gamma_(i-1) of full column rank and leaves a record too short for it to the sample check.
inline std::size_t resolve_n4sid_block_rows(std::size_t block_rows, Eigen::Index samples, Eigen::Index inputs, Eigen::Index outputs, std::size_t order)
{
    if(block_rows != 0)
        return block_rows;
    auto const n = static_cast<Eigen::Index>(order);
    auto const admitted = (samples + 1) / (2 * (inputs + outputs + 1));
    auto const least = (n + outputs - 1) / outputs + 1;
    return static_cast<std::size_t>(std::max(std::min({2 * n, n + 10, admitted}), least));
}

// @cite vanoverscheedemoor1996 -- Sec. 6.1.2, pp. 167-168 (the MOESP weighting O_i Pi_{U_f perp} = L32 Q2^T)
template <typename Scalar>
expected<weighted_projection<Scalar>, sysid_error> weigh_projection(const n4sid_blocks<Scalar>& blocks, n4sid_weighting weighting)
{
    // Once squared norms of the LQ factor overflow, Eigen's complete orthogonal decomposition miscounts the rank
    // and reads Householder coefficients it never set.
    if(!std::isfinite(blocks.L.squaredNorm()))
        return unexpected(sysid_error::model_not_identified);
    if(weighting == n4sid_weighting::cva)
        return cva_weighted(blocks);
    if(weighting == n4sid_weighting::moesp)
        return unit_weighted<Scalar>(blocks.L.block(blocks.r1 + blocks.r2, blocks.r1, blocks.r3, blocks.r2));
    return unit_weighted(oblique_projection(blocks));
}

template <typename Scalar, std::size_t NY>
bool all_finite(const std::array<fit_metrics<Scalar>, NY>& metrics)
{
    return std::ranges::all_of(metrics, [](const fit_metrics<Scalar>& m) { return std::isfinite(m.nrmse) && std::isfinite(m.vaf); });
}

template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
n4sid_result<Scalar, NX, NU, NY> assemble_n4sid_result(
        const discrete_state_space<Scalar, NX, NU, NY>& sys, n4sid_subspace<Scalar> subspace, const std::array<fit_metrics<Scalar>, NY>& metrics, const Vector<Scalar, NX>& x0)
{
    n4sid_result<Scalar, NX, NU, NY> result;
    result.system = sys;
    result.singular_values = std::move(subspace.singular_values);
    result.metrics = metrics;
    result.condition_number = subspace.condition_number;
    result.initial_state = x0;
    return result;
}

// @cite vanoverscheedemoor1996 -- Sec. 4.4.4, Fig. 4.8, p. 131 (the robust combined algorithm)
template <std::size_t NX, std::size_t NU, std::size_t NY, typename Scalar, typename DerivedY, typename DerivedU>
expected<n4sid_result<Scalar, NX, NU, NY>, sysid_error> n4sid_system(
        n4sid_subspace<Scalar> subspace, const n4sid_blocks<Scalar>& blocks, const Eigen::MatrixBase<DerivedY>& Y, const Eigen::MatrixBase<DerivedU>& U)
{
    auto const regressors = split_regressors(blocks, static_cast<Eigen::Index>(NY));
    auto const state = fit_state_matrices<NX, NY>(regressors, subspace.gamma);
    auto const input = fit_input_matrices<NX, NU, NY>(regressors, state, Y.cols());
    if(!input)
        return unexpected(input.error());
    discrete_state_space<Scalar, NX, NU, NY> sys{state.A, input->B, state.C, input->D};
    auto const x0 = fit_initial_state(sys, Y, U);
    if(!x0)
        return unexpected(x0.error());

    // A non-finite B, D, x0 or simulated output makes the metrics non-finite, so this one check also refuses a
    // whole-record simulation that overflows.
    auto const metrics = per_output_metrics<Scalar, NY>(Y, simulate_from_initial_state(sys, *x0, U));
    if(!all_finite(metrics))
        return unexpected(sysid_error::model_not_identified);
    auto result = assemble_n4sid_result(sys, std::move(subspace), metrics, *x0);
    result.noise_model = identify_noise_model(state.A, state.C, state.covariance);
    return result;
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
    if(svd.info() != Eigen::Success)
        return unexpected(sysid_error::model_not_identified);
    return Eigen::VectorX<Scalar>{svd.singularValues()};
}

template <std::size_t NX, std::size_t NU = 1, std::size_t NY = 1, typename DerivedY, typename DerivedU>
    requires ctrlpp_floating_scalar<typename DerivedY::Scalar>
expected<n4sid_result<typename DerivedY::Scalar, NX, NU, NY>, sysid_error> n4sid(
        const Eigen::MatrixBase<DerivedY>& Y, const Eigen::MatrixBase<DerivedU>& U, const n4sid_config& cfg = {})
{
    static_assert(NX >= 1 && NU >= 1 && NY >= 1, "n4sid requires NX, NU and NY of at least one");
    auto const i = detail::resolve_n4sid_block_rows(cfg.block_rows, Y.cols(), static_cast<Eigen::Index>(NU), static_cast<Eigen::Index>(NY), NX);
    if(auto const gate = detail::check_subspace_record(Y, U, NY, NU, i, NX, {2 * (NU + NY), 0}); !gate)
        return unexpected(gate.error());

    auto const blocks = detail::factor_n4sid_blocks(Y, U, static_cast<Eigen::Index>(i));
    auto const weighted = detail::weigh_projection(blocks, cfg.weighting);
    if(!weighted)
        return unexpected(weighted.error());
    if(!detail::persistently_exciting(blocks, Y.cols()))
        return unexpected(sysid_error::model_not_identified);
    auto subspace = detail::observability_from_svd<NX>(*weighted);
    if(!subspace)
        return unexpected(subspace.error());
    return detail::n4sid_system<NX, NU, NY>(std::move(*subspace), blocks, Y, U);
}

}

#endif
