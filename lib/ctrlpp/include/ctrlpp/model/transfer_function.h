#ifndef HPP_GUARD_CTRLPP_MODEL_TRANSFER_FUNCTION_H
#define HPP_GUARD_CTRLPP_MODEL_TRANSFER_FUNCTION_H

// @cite franklin2015 -- Franklin et al., "Feedback Control of Dynamic Systems", 2015, Sec. 3.1.8, Eq. (3.56), p. 111
// @cite kailath1980 -- Kailath, "Linear Systems", 1980, Sec. 2.2.4, Eqs. (2.2-42)-(2.2-45), pp. 68-69 (rational transfer functions)

#include <array>
#include <cstddef>

namespace ctrlpp
{

template <typename Scalar, std::size_t NumDeg, std::size_t DenDeg>
struct transfer_function
{
    std::array<Scalar, NumDeg + 1> numerator;
    std::array<Scalar, DenDeg + 1> denominator;
};

}

#endif
