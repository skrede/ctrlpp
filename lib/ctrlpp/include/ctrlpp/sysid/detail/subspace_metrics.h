#ifndef HPP_GUARD_CTRLPP_SYSID_DETAIL_SUBSPACE_METRICS_H
#define HPP_GUARD_CTRLPP_SYSID_DETAIL_SUBSPACE_METRICS_H

#include "ctrlpp/types.h"

#include "ctrlpp/model/state_space.h"

#include "ctrlpp/sysid/fit_metrics.h"

#include <Eigen/Dense>

#include <array>
#include <cstddef>

namespace ctrlpp::detail
{

template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY, typename Derived>
Eigen::MatrixX<Scalar> simulate_from_initial_state(const discrete_state_space<Scalar, NX, NU, NY>& sys, const Vector<Scalar, NX>& x0, const Eigen::MatrixBase<Derived>& U)
{
    Eigen::MatrixX<Scalar> Y_sim(static_cast<Eigen::Index>(NY), U.cols());
    Vector<Scalar, NX> x = x0;
    for(Eigen::Index t = 0; t < U.cols(); ++t)
    {
        Y_sim.col(t) = sys.C * x + sys.D * U.col(t);
        x = (sys.A * x + sys.B * U.col(t)).eval();
    }
    return Y_sim;
}

template <typename Scalar, std::size_t NY, typename Derived1, typename Derived2>
std::array<fit_metrics<Scalar>, NY> per_output_metrics(const Eigen::MatrixBase<Derived1>& Y, const Eigen::MatrixBase<Derived2>& Y_sim)
{
    std::array<fit_metrics<Scalar>, NY> metrics;
    for(std::size_t r = 0; r < NY; ++r)
    {
        auto const row = static_cast<Eigen::Index>(r);
        metrics[r] = compute_fit_metrics_unchecked(Y.row(row).transpose(), Y_sim.row(row).transpose());
    }
    return metrics;
}

}

#endif
