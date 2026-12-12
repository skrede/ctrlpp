#ifndef HPP_GUARD_CTRLPP_CONTROL_MRAC_POLICIES_H
#define HPP_GUARD_CTRLPP_CONTROL_MRAC_POLICIES_H

// @cite slotine1991 -- Slotine & Li, "Applied Nonlinear Control", 1991, Sec. 8.6, Eqs. (8.75)-(8.76), p. 357 (dead zone)
// @cite narendra2005 -- Narendra & Annaswamy, "Stable Adaptive Systems", 2005, Sec. 8.3.3(d), Eq. (8.16); Sec. 8.4.1(d), Eq. (8.33) (here: state error, W-norm leakage, unnormalized)

namespace ctrlpp
{

struct no_robustification
{
    struct config
    {
    };
};

struct dead_zone
{
    template <typename Scalar>
    struct config
    {
        Scalar threshold{};
    };
};

struct sigma_modification
{
    template <typename Scalar>
    struct config
    {
        Scalar sigma{};
    };
};

struct e_modification
{
    template <typename Scalar>
    struct config
    {
        Scalar delta{};
    };
};

}

#endif
