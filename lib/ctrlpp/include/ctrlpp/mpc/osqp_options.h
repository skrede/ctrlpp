#ifndef HPP_GUARD_CTRLPP_MPC_OSQP_OPTIONS_H
#define HPP_GUARD_CTRLPP_MPC_OSQP_OPTIONS_H

#include <cstdint>

namespace ctrlpp
{

struct osqp_options
{
    double eps_abs{1e-3};
    double eps_rel{1e-3};
    std::int32_t max_iter{4000};
    bool verbose{false};
    bool warm_starting{true};
    bool polishing{true};
    bool refine{true};
    double refine_eps_rel{1e-6};
    std::int32_t scaling{2};
    std::int32_t check_termination{25};
};

}

#endif
