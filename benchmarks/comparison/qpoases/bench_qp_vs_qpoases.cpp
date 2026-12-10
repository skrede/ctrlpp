// Competitive benchmark: ctrlpp OSQP wrapper vs qpOASES (online active-set)

#define ANKERL_NANOBENCH_IMPLEMENT
#include <nanobench.h>

#include "bench_csv.h"

#include "qp/qp_accuracy.h"
#include "qp/qp_reference.h"
#include "qp/dense_mpc_shaped.h"

#include "ctrlpp/mpc/osqp_solver.h"
#include "ctrlpp/mpc/qp_types.h"

#include <qpOASES.hpp>

#include <Eigen/Dense>

#include <cstdio>
#include <fstream>

namespace
{

namespace problems = ctrlpp::bench::problems::qp;

using row_major_matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

constexpr char const* deviation_metric = "max abs deviation of the two arms' primal solutions x";
constexpr char const* kkt_metric = "relative Karush-Kuhn-Tucker residual of this arm's own primal-dual answer";
constexpr char const* ctrlpp_label = "ctrlpp::osqp_solver::solve";
constexpr char const* qpoases_label = "qpOASES::QProblem::hotstart";
constexpr double tolerance = 1e-3;
constexpr int iteration_budget = 4000;

bool accepted(ctrlpp::solve_status status)
{
    return status == ctrlpp::solve_status::optimal || status == ctrlpp::solve_status::solved_inaccurate;
}

}

int main(int argc, char** argv)
{
    const problems::dense_program program = problems::make_dense_mpc_program();
    if(!problems::poses_active_constraint(program))
    {
        std::fprintf(stderr, "no constraint row binds at the solution; the rows would not measure constraint handling\n");
        return 1;
    }

    ctrlpp::qp_problem<double> ctrlpp_problem{
            .P = problems::make_dense_mpc_hessian(), .q = program.q, .A = problems::make_dense_mpc_constraint_matrix(), .l = program.l, .u = program.u};
    ctrlpp::osqp_solver ctrlpp_solver{ctrlpp::osqp_options{.eps_abs = tolerance, .eps_rel = tolerance, .max_iter = iteration_budget}};
    if(!ctrlpp_solver.setup(ctrlpp_problem).has_value())
    {
        std::fprintf(stderr, "ctrlpp::osqp_solver setup failed; a timing measured against a solver that was never set up is meaningless\n");
        return 1;
    }
    ctrlpp::qp_update<double> ctrlpp_update{.q = program.q, .l = program.l, .u = program.u};
    const ctrlpp::qp_result<double> ctrlpp_answer = ctrlpp_solver.solve(ctrlpp_update);

    row_major_matrix H = program.P;
    row_major_matrix A = program.A;
    Eigen::VectorXd g = program.q;
    Eigen::VectorXd lower = program.l;
    Eigen::VectorXd upper = program.u;
    qpOASES::QProblem qpoases_solver(H.cols(), A.rows());
    qpOASES::Options qpoases_opts;
    qpoases_opts.setToMPC();
    qpoases_opts.printLevel = qpOASES::PL_NONE;
    qpoases_opts.terminationTolerance = tolerance;
    qpoases_solver.setOptions(qpoases_opts);
    qpOASES::int_t nWSR = iteration_budget;
    const qpOASES::returnValue qpoases_status = qpoases_solver.init(H.data(), g.data(), A.data(), nullptr, nullptr, lower.data(), upper.data(), nWSR);

    Eigen::VectorXd qpoases_x(H.cols());
    Eigen::VectorXd qpoases_dual(H.cols() + A.rows());
    qpoases_solver.getPrimalSolution(qpoases_x.data());
    qpoases_solver.getDualSolution(qpoases_dual.data());
    const Eigen::VectorXd qpoases_answer_x = qpoases_x;
    // qpOASES writes stationarity as H x + g - A' y = 0 (getKktViolation in qpOASES's Utils.cpp), the
    // negative of OSQP's P x + q + A' y = 0. The leading bound multipliers are all zero: the program has no simple bounds.
    const Eigen::VectorXd qpoases_answer_y = -qpoases_dual.tail(A.rows());

    if(!accepted(ctrlpp_answer.status) || qpoases_status != qpOASES::SUCCESSFUL_RETURN)
    {
        std::fprintf(stderr, "a solver declined the program; the reported figures would be meaningless\n");
        return 1;
    }

    auto solve_ctrlpp = [&]
    {
        auto r = ctrlpp_solver.solve(ctrlpp_update);
        ankerl::nanobench::doNotOptimizeAway(r);
    };
    auto solve_qpoases = [&]
    {
        qpOASES::int_t local_nWSR = iteration_budget;
        qpoases_solver.hotstart(g.data(), nullptr, nullptr, lower.data(), upper.data(), local_nWSR);
        qpoases_solver.getPrimalSolution(qpoases_x.data());
        ankerl::nanobench::doNotOptimizeAway(qpoases_x);
    };

    ankerl::nanobench::Bench bench;
    bench.title("QP: ctrlpp vs qpOASES").warmup(50).minEpochIterations(100).performanceCounters(true).relative(true);
    ctrlpp::bench::apply_smoke_switch(bench, argc, argv);

    ctrlpp::bench::report_accuracy(bench, deviation_metric, (ctrlpp_answer.x - qpoases_answer_x).cwiseAbs().maxCoeff());
    bench.run(ctrlpp_label, solve_ctrlpp).run(qpoases_label, solve_qpoases);
    ctrlpp::bench::run_own_criterion_pair(bench, kkt_metric, ctrlpp_label, problems::kkt_relative_residual(program, ctrlpp_answer.x, ctrlpp_answer.y), solve_ctrlpp, qpoases_label,
            problems::kkt_relative_residual(program, qpoases_answer_x, qpoases_answer_y), solve_qpoases);

    std::ofstream csv("bench_qp_vs_qpoases.csv");
    bench.render(ctrlpp::bench::csv_tpl, csv);
}
