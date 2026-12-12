#ifndef HPP_GUARD_CTRLPP_SYSID_MOESP_H
#define HPP_GUARD_CTRLPP_SYSID_MOESP_H

// @cite verhaegen2007 -- Verhaegen & Verdult, "Filtering and System Identification: A Least Squares Approach", 2007, Sec. 9.6 (PO-MOESP)

#include "ctrlpp/sysid/fit_metrics.h"
#include "ctrlpp/sysid/sysid_types.h"
#include "ctrlpp/sysid/sysid_result.h"

#include "ctrlpp/sysid/detail/moesp_steps.h"
#include "ctrlpp/sysid/detail/subspace_record.h"
#include "ctrlpp/sysid/detail/subspace_metrics.h"

#include "ctrlpp/types.h"
#include "ctrlpp/expected.h"

#include "ctrlpp/util/concepts.h"

#include "ctrlpp/model/state_space.h"

#include <Eigen/Dense>

#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

namespace ctrlpp
{

namespace detail
{

template <typename Scalar>
struct moesp_subspace
{
    Scalar condition_number;
    Eigen::MatrixX<Scalar> gamma;
    Eigen::VectorX<Scalar> singular_values;
};

// @cite verhaegen2007 -- Verhaegen & Verdult, "Filtering and System Identification: A Least Squares Approach", 2007, Sec. 9.2.2, p. 299 (Gamma = U_1 S_1^{1/2} from the SVD)
template <std::size_t NX, typename Scalar>
expected<moesp_subspace<Scalar>, sysid_error> moesp_observability(const Eigen::MatrixX<Scalar>& O_i)
{
    static constexpr auto nx = static_cast<Eigen::Index>(NX);
    Eigen::BDCSVD<Eigen::MatrixX<Scalar>> svd(O_i, Eigen::ComputeThinU | Eigen::ComputeThinV);
    if(svd.info() != Eigen::Success)
        return unexpected(sysid_error::model_not_identified);
    auto const& sv = svd.singularValues();
    auto const& U_svd = svd.matrixU();

    Scalar const cond = sv(0) / sv(nx - 1);
    if(!std::isfinite(cond))
        return unexpected(sysid_error::model_not_identified);

    Eigen::MatrixX<Scalar> Gamma(U_svd.rows(), nx);
    for(Eigen::Index c = 0; c < nx; ++c)
        Gamma.col(c) = U_svd.col(c) * std::sqrt(sv(c));
    if(!Gamma.allFinite())
        return unexpected(sysid_error::model_not_identified);

    return moesp_subspace<Scalar>{.condition_number = cond, .gamma = std::move(Gamma), .singular_values = sv};
}

// Filling the result here rather than in moesp_system keeps that function's frame small; the result reaches
// the caller through a single move.
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
moesp_result<Scalar, NX, NU, NY> assemble_moesp_result(
        const discrete_state_space<Scalar, NX, NU, NY>& sys, moesp_subspace<Scalar>& subspace, const std::array<fit_metrics<Scalar>, NY>& metrics, const Vector<Scalar, NX>& x0)
{
    moesp_result<Scalar, NX, NU, NY> result;
    result.system = sys;
    result.singular_values = std::move(subspace.singular_values);
    result.metrics = metrics;
    result.condition_number = subspace.condition_number;
    result.initial_state = x0;
    return result;
}

template <std::size_t NX, std::size_t NU, std::size_t NY, typename Scalar, typename Derived1, typename Derived2>
expected<moesp_result<Scalar, NX, NU, NY>, sysid_error> moesp_system(moesp_subspace<Scalar> subspace, const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U)
{
    // The output rows are the first block row of Gamma, not its first columns.
    Matrix<Scalar, NY, NX> C = subspace.gamma.topRows(static_cast<Eigen::Index>(NY));

    auto A = extract_system_A<Scalar, NX>(subspace.gamma, Y.rows());
    if(!A.allFinite())
        return unexpected(sysid_error::model_not_identified);

    auto const fit = recover_initial_state_and_BD<Scalar, NX, NU, NY>(A, C, Y, U);
    if(!fit)
        return unexpected(fit.error());
    if(!fit->B.allFinite() || !fit->D.allFinite() || !fit->x0.allFinite())
        return unexpected(sysid_error::model_not_identified);

    discrete_state_space<Scalar, NX, NU, NY> sys{A, fit->B, C, fit->D};
    auto const metrics = per_output_metrics<Scalar, NY>(Y, simulate_from_initial_state(sys, fit->x0, U));
    return assemble_moesp_result(sys, subspace, metrics, fit->x0);
}

}

template <typename Derived1, typename Derived2>
expected<Eigen::VectorX<typename Derived1::Scalar>, sysid_error> moesp_singular_values(
        const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& U, std::size_t block_rows = 0)
{
    using Scalar = typename Derived1::Scalar;

    auto const ny = static_cast<std::size_t>(Y.rows());
    auto const nu = static_cast<std::size_t>(U.rows());
    auto const i = detail::resolve_block_rows(block_rows, Y.cols(), U.rows(), 1);
    if(auto const gate = detail::check_subspace_record(Y, U, ny, nu, i, 1, {nu, 1}); !gate)
        return unexpected(gate.error());

    auto const projection = detail::moesp_projection(Y, U, static_cast<Eigen::Index>(i));
    Eigen::BDCSVD<Eigen::MatrixX<Scalar>> svd(projection.O_i, Eigen::ComputeThinU | Eigen::ComputeThinV);
    if(svd.info() != Eigen::Success)
        return unexpected(sysid_error::model_not_identified);
    return Eigen::VectorX<Scalar>{svd.singularValues()};
}

template <std::size_t NX, std::size_t NU = 1, std::size_t NY = 1, typename DerivedY, typename DerivedU>
    requires ctrlpp_floating_scalar<typename DerivedY::Scalar>
expected<moesp_result<typename DerivedY::Scalar, NX, NU, NY>, sysid_error> moesp(const Eigen::MatrixBase<DerivedY>& Y, const Eigen::MatrixBase<DerivedU>& U, std::size_t block_rows = 0)
{
    static_assert(NX >= 1 && NU >= 1 && NY >= 1, "moesp requires NX, NU and NY of at least one");
    auto const i = detail::resolve_block_rows(block_rows, Y.cols(), static_cast<Eigen::Index>(NU), NX);
    if(auto const gate = detail::check_subspace_record(Y, U, NY, NU, i, NX, {NU, NX}); !gate)
        return unexpected(gate.error());

    auto const projection = detail::moesp_projection(Y, U, static_cast<Eigen::Index>(i));
    auto subspace = detail::moesp_observability<NX>(projection.O_i);
    if(!subspace)
        return unexpected(subspace.error());
    return detail::moesp_system<NX, NU, NY>(std::move(*subspace), Y, U);
}

}

#endif
