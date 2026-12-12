#ifndef HPP_GUARD_CTRLPP_MPC_OSQP_SOLVER_H
#define HPP_GUARD_CTRLPP_MPC_OSQP_SOLVER_H

// @cite stellato2020 -- Stellato, Banjac, Goulart, Bemporad & Boyd, "OSQP: An Operator Splitting Solver for Quadratic Programs", Math. Prog. Comp. 12(4):637-672, 2020

#include "ctrlpp/mpc/qp_types.h"
#include "ctrlpp/mpc/qp_solver.h"
#include "ctrlpp/mpc/osqp_options.h"

#include "ctrlpp/mpc/detail/osqp_refine.h"
#include "ctrlpp/mpc/detail/osqp_interop.h"

#include "ctrlpp/expected.h"

#include <Eigen/Sparse>

#include <osqp.h>

#include <cmath>
#include <cstdint>
#include <utility>

namespace ctrlpp
{

class osqp_solver
{
public:
    using scalar_type = double;

    explicit osqp_solver(const osqp_options& options = {})
        : m_p_upper{}
        , m_solver{}
        , m_a{}
        , m_osqp_lower{}
        , m_osqp_upper{}
        , m_options{options}
        , m_n_vars{0}
        , m_n_constraints{0}
    {
    }

    explicit osqp_solver(double eps_abs, double eps_rel = 1e-3, std::int32_t max_iter = 4000, bool verbose = false, bool warm_starting = true, bool polishing = true)
        : osqp_solver(osqp_options{.eps_abs = eps_abs, .eps_rel = eps_rel, .max_iter = max_iter, .verbose = verbose, .warm_starting = warm_starting, .polishing = polishing})
    {
    }

    explicit osqp_solver(qp_preset preset)
        : osqp_solver(osqp_options{.polishing = preset == qp_preset::accuracy})
    {
    }

    osqp_solver(const osqp_solver&) = delete;
    osqp_solver& operator=(const osqp_solver&) = delete;

    osqp_solver(osqp_solver&&) noexcept = default;
    osqp_solver& operator=(osqp_solver&&) noexcept = default;

    ctrlpp::expected<void, osqp_setup_error> setup(const qp_problem<double>& problem)
    {
        m_solver.reset();
        if(!accepts_refine_tolerance())
            return ctrlpp::unexpected(osqp_setup_error::setup_failed);
        prepare_sparse_matrices(problem);
        if(problem.l.size() != m_n_constraints || problem.u.size() != m_n_constraints)
            return ctrlpp::unexpected(osqp_setup_error::setup_failed);
        m_osqp_lower.resize(m_n_constraints);
        m_osqp_upper.resize(m_n_constraints);
        detail::to_osqp_lower(problem.l, m_osqp_lower);
        detail::to_osqp_upper(problem.u, m_osqp_upper);
        return configure_and_create_solver(problem);
    }

    qp_result<double> solve(const qp_update<double>& update)
    {
        if(!m_solver || !accepts_bound(update.l) || !accepts_bound(update.u))
            return {};

        // OSQP refuses l > u before touching q, l or u, so a refusal left unchecked would solve the previous problem.
        const OSQPFloat* q = update.q.size() > 0 ? update.q.data() : nullptr;
        if(osqp_update_data_vec(m_solver.get(), q, stage(update.l, m_osqp_lower, detail::to_osqp_lower), stage(update.u, m_osqp_upper, detail::to_osqp_upper)) != 0)
            return {};

        // osqp_warm_start switches OSQP's warm starting on, so it is not called when the options turn it off.
        if(m_options.warm_starting && (update.warm_x.size() > 0 || update.warm_y.size() > 0))
            osqp_warm_start(m_solver.get(), update.warm_x.size() > 0 ? update.warm_x.data() : nullptr, update.warm_y.size() > 0 ? update.warm_y.data() : nullptr);

        osqp_solve(m_solver.get());
        qp_result<double> first = detail::read_osqp_result(*m_solver, m_n_vars, m_n_constraints);
        if(!m_options.refine || m_options.refine_eps_rel >= m_options.eps_rel || !detail::polish_failed(*m_solver))
            return first;
        return detail::refine(*m_solver, std::move(first), m_options.refine_eps_rel, m_n_vars, m_n_constraints);
    }

private:
    detail::osqp_sparse_matrix m_p_upper;
    detail::osqp_workspace m_solver;
    detail::osqp_sparse_matrix m_a;
    Eigen::VectorXd m_osqp_lower;
    Eigen::VectorXd m_osqp_upper;
    osqp_options m_options;
    OSQPInt m_n_vars;
    OSQPInt m_n_constraints;

    void prepare_sparse_matrices(const qp_problem<double>& problem)
    {
        m_p_upper = problem.P.template triangularView<Eigen::Upper>();
        m_p_upper.makeCompressed();

        m_a = problem.A.template cast<OSQPFloat>();
        m_a.makeCompressed();

        m_n_vars = static_cast<OSQPInt>(problem.P.cols());
        m_n_constraints = static_cast<OSQPInt>(problem.A.rows());
    }

    bool accepts_refine_tolerance() const
    {
        const double tolerance = m_options.refine_eps_rel;
        return std::isfinite(tolerance) && tolerance >= 0.0 && (tolerance > 0.0 || m_options.eps_abs > 0.0);
    }

    bool accepts_bound(const Eigen::VectorXd& bound) const { return bound.size() == 0 || bound.size() == m_n_constraints; }

    static const OSQPFloat* stage(const Eigen::VectorXd& bound, Eigen::VectorXd& buffer, void (&map)(const Eigen::VectorXd&, Eigen::VectorXd&))
    {
        if(bound.size() == 0)
            return nullptr;
        map(bound, buffer);
        return buffer.data();
    }

    detail::osqp_settings make_settings() const
    {
        detail::osqp_settings settings{OSQPSettings_new()};
        if(settings)
        {
            settings->eps_abs = m_options.eps_abs;
            settings->eps_rel = m_options.eps_rel;
            settings->max_iter = m_options.max_iter;
            settings->scaling = m_options.scaling;
            settings->verbose = m_options.verbose;
            settings->warm_starting = m_options.warm_starting;
            settings->polishing = m_options.polishing;
            settings->check_termination = m_options.check_termination;
        }
        return settings;
    }

    ctrlpp::expected<void, osqp_setup_error> configure_and_create_solver(const qp_problem<double>& problem)
    {
        auto p_csc = detail::make_csc(m_p_upper);
        auto a_csc = detail::make_csc(m_a);

        const auto settings = make_settings();
        if(!settings)
            return ctrlpp::unexpected(osqp_setup_error::settings_allocation_failed);

        OSQPSolver* solver = nullptr;
        auto exit_flag =
                osqp_setup(&solver, &p_csc, const_cast<OSQPFloat*>(problem.q.data()), &a_csc, m_osqp_lower.data(), m_osqp_upper.data(), m_n_constraints, m_n_vars, settings.get());
        m_solver.reset(solver);

        if(exit_flag != 0)
        {
            // osqp_setup publishes the solver pointer before the allocations that can fail, and its error paths free nothing,
            // so a failed setup hands back a partially built solver that is ours to release. Dropping it instead would leak it.
            m_solver.reset();
            return ctrlpp::unexpected(osqp_setup_error::setup_failed);
        }

        return {};
    }
};

namespace detail
{

// The window's solution is the estimate itself. Without slacks OSQP's 1e-3 stopping test is too loose: with inactive
// hard bounds on a double integrator it left the estimate 0.69 posterior standard deviations from the optimum, and
// 1e-6 left 4.5e-5, at 25 to 74 iterations. A softened window gained nothing measurable from 1e-6 and took 4.6 to 7
// times the iterations, with EKF fallbacks 1e-3 did not have, so it keeps the default.
template <>
inline osqp_solver default_window_solver<osqp_solver>(bool softened)
{
    if(softened)
        return osqp_solver{};
    return osqp_solver{osqp_options{.eps_abs = 1e-6, .eps_rel = 1e-6}};
}

}

}

#endif
