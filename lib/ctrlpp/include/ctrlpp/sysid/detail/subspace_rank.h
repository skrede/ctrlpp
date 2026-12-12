#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_SUBSPACE_RANK_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_SUBSPACE_RANK_H

#include "ctrlpp/sysid/sysid_types.h"

#include "ctrlpp/expected.h"

#include <Eigen/Dense>

#include <type_traits>

namespace ctrlpp::detail
{

// A pivot ratio of the record's LQ factor has a rounding level that grows with the sample count N: rank-deficient
// inputs measured up to 0.69 eps N, where a sinusoid's phase is rounded. Float takes a smaller multiple so that a
// white or PRBS record is still accepted up to about three million samples.
template <typename Scalar>
Scalar subspace_rank_threshold(Eigen::Index samples)
{
    Scalar const factor = std::is_same_v<Scalar, float> ? Scalar{2} : Scalar{10};
    return factor * Eigen::NumTraits<Scalar>::epsilon() * static_cast<Scalar>(samples);
}

// The least-squares solution of a regression that must have full column rank. The rank is decided on unit-norm
// columns, so that a difference in scale between the regressors does not count. The rounding level of such a system
// grows with the plant's slowest time constant as well as with N, so on a slow plant it can pass an input that a
// direct excitation test refuses.
template <typename Scalar>
expected<Eigen::VectorX<Scalar>, sysid_error> solve_full_column_rank(Eigen::MatrixX<Scalar> system, const Eigen::VectorX<Scalar>& rhs, Eigen::Index samples)
{
    Eigen::VectorX<Scalar> const norms = system.colwise().norm().transpose();
    if(!(norms.array() > Scalar{0}).all())
        return unexpected(sysid_error::model_not_identified);
    system = system * norms.cwiseInverse().asDiagonal();
    Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixX<Scalar>> cod(system);
    cod.setThreshold(subspace_rank_threshold<Scalar>(samples));
    if(cod.rank() < cod.cols())
        return unexpected(sysid_error::model_not_identified);
    return Eigen::VectorX<Scalar>{cod.solve(rhs).cwiseQuotient(norms)};
}

}

#endif
