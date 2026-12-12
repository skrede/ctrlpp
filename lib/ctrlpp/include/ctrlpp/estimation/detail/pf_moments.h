#ifndef HPP_GUARD_CTRLPP_ESTIMATION_DETAIL_PF_MOMENTS_H
#define HPP_GUARD_CTRLPP_ESTIMATION_DETAIL_PF_MOMENTS_H

#include "ctrlpp/estimation/detail/pf_storage.h"

#include "ctrlpp/estimation/particle_filter_types.h"

#include "ctrlpp/detail/covariance_ops.h"

#include <array>
#include <cmath>
#include <cstddef>

namespace ctrlpp::detail
{

// @cite arulampalam2002 -- Arulampalam et al., "A Tutorial on Particle Filters", 2002, Sec. V-B.3, p. 183: the estimates
// are taken before resampling, so after one they are read from the set and weights the resampling drew from.
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY, std::size_t NP, typename Dynamics, typename Measurement, typename Resampler, typename Rng,
        typename Likelihood>
class pf_moments : protected pf_storage<Scalar, NX, NU, NY, NP, Dynamics, Measurement, Resampler, Rng, Likelihood>
{
    using base = pf_storage<Scalar, NX, NU, NY, NP, Dynamics, Measurement, Resampler, Rng, Likelihood>;
    using particle_set = std::array<typename base::state_vector_t, NP>;

public:
    using typename base::state_vector_t;
    using typename base::input_vector_t;
    using typename base::output_vector_t;

    state_vector_t weighted_mean() const
    {
        return with_posterior<state_vector_t>([](const particle_set& particles, auto weight) { return mean_of(particles, weight); });
    }

    Matrix<Scalar, NX, NX> covariance() const
    {
        return with_posterior<Matrix<Scalar, NX, NX>>(
                [](const particle_set& particles, auto weight)
                {
                    const state_vector_t mean = mean_of(particles, weight);
                    Matrix<Scalar, NX, NX> P = Matrix<Scalar, NX, NX>::Zero();
                    for(std::size_t i = 0; i < NP; ++i)
                    {
                        auto diff = (particles[i] - mean).eval();
                        P += weight(i) * diff * diff.transpose();
                    }
                    return detail::symmetrize(P);
                });
    }

    state_vector_t map_estimate() const
    {
        return with_posterior<state_vector_t>(
                [](const particle_set& particles, auto weight)
                {
                    std::size_t best = 0;
                    for(std::size_t i = 1; i < NP; ++i)
                        if(weight(i) > weight(best))
                            best = i;
                    return particles[best];
                });
    }

protected:
    using base::base;

    std::array<Scalar, NP> log_to_linear() const
    {
        std::array<Scalar, NP> lin;
        for(std::size_t i = 0; i < NP; ++i)
            lin[i] = std::exp(this->m_log_weights[i]);
        return lin;
    }

private:
    template <typename Weight>
    static state_vector_t mean_of(const particle_set& particles, Weight weight)
    {
        state_vector_t mean = state_vector_t::Zero();
        for(std::size_t i = 0; i < NP; ++i)
            mean += weight(i) * particles[i];
        return mean;
    }

    template <typename Result, typename Moment>
    Result with_posterior(Moment moment) const
    {
        if(this->m_resampled)
            return moment(this->m_previous_particles, [this](std::size_t i) { return this->m_posterior_weights[i]; });
        if(this->m_weight_mode == weight_representation::log)
            return moment(this->m_particles, [this](std::size_t i) { return std::exp(this->m_log_weights[i]); });
        return moment(this->m_particles, [this](std::size_t i) { return this->m_linear_weights[i]; });
    }
};

}

#endif
