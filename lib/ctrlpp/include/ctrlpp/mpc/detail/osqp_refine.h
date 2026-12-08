#ifndef HPP_GUARD_CTRLPP_MPC_DETAIL_OSQP_REFINE_H
#define HPP_GUARD_CTRLPP_MPC_DETAIL_OSQP_REFINE_H

#include "ctrlpp/mpc/detail/osqp_interop.h"

#include "ctrlpp/mpc/qp_types.h"

#include <osqp.h>

#include <cstdint>
#include <utility>
#include <algorithm>

namespace ctrlpp::detail
{

inline bool polish_failed(const OSQPSolver& solver)
{
    return solver.settings->polishing != 0 && solver.info->status_val == OSQP_SOLVED && solver.info->status_polish < 0;
}

inline qp_result<double> merge_refined(qp_result<double> first, qp_result<double> second, bool accepted)
{
    const std::int32_t iterations = first.iterations + second.iterations;
    const double solve_time = first.solve_time + second.solve_time;
    qp_result<double> merged = accepted ? std::move(second) : std::move(first);
    merged.iterations = iterations;
    merged.solve_time = solve_time;
    if(!accepted)
        merged.status = solve_status::solved_inaccurate;
    return merged;
}

inline qp_result<double> refine(OSQPSolver& solver, qp_result<double> first, double refine_eps_rel, OSQPInt n, OSQPInt m)
{
    const OSQPSettings original = *solver.settings;
    OSQPSettings tightened = original;
    // A caller tolerance already tighter than the refine's is kept.
    tightened.eps_rel = std::min(original.eps_rel, refine_eps_rel);
    if(osqp_update_settings(&solver, &tightened) != 0)
        return merge_refined(std::move(first), qp_result<double>{}, false);

    osqp_warm_start(&solver, first.x.data(), first.y.data());
    osqp_solve(&solver);
    qp_result<double> second = read_osqp_result(solver, n, m);
    const bool accepted = second.status == solve_status::optimal;
    // A rejected refine returns the first iterate, so OSQP is seeded back onto it for the next warm start. The settings
    // are restored afterwards because osqp_warm_start switches warm starting on.
    if(!accepted)
        osqp_warm_start(&solver, first.x.data(), first.y.data());
    osqp_update_settings(&solver, &original);
    return merge_refined(std::move(first), std::move(second), accepted);
}

}

#endif
