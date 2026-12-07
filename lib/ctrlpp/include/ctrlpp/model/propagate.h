#ifndef HPP_GUARD_CTRLPP_MODEL_PROPAGATE_H
#define HPP_GUARD_CTRLPP_MODEL_PROPAGATE_H

// @cite kailath1980 -- Kailath, "Linear Systems", 1980, Sec. 2.3.3, Eq. (2.3-11), p. 91; Sec. 2.2.1, Eq. (2.2-14b), pp. 52-53 (linear state-space evolution)
// @cite franklin2015 -- Franklin et al., "Feedback Control of Dynamic Systems", 2015

#include "ctrlpp/model/state_space.h"

namespace ctrlpp
{

template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
Vector<Scalar, NX> propagate(const discrete_state_space<Scalar, NX, NU, NY>& sys, const Vector<Scalar, NX>& x, const Vector<Scalar, NU>& u)
{
    return (sys.A * x + sys.B * u).eval();
}

template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
Vector<Scalar, NY> output(const discrete_state_space<Scalar, NX, NU, NY>& sys, const Vector<Scalar, NX>& x, const Vector<Scalar, NU>& u)
{
    return (sys.C * x + sys.D * u).eval();
}

template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
Vector<Scalar, NY> output(const continuous_state_space<Scalar, NX, NU, NY>& sys, const Vector<Scalar, NX>& x, const Vector<Scalar, NU>& u)
{
    return (sys.C * x + sys.D * u).eval();
}

}

#endif
