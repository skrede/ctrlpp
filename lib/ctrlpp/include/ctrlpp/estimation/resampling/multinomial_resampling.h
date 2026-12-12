#ifndef HPP_GUARD_CTRLPP_ESTIMATION_RESAMPLING_MULTINOMIAL_RESAMPLING_H
#define HPP_GUARD_CTRLPP_ESTIMATION_RESAMPLING_MULTINOMIAL_RESAMPLING_H

// @cite arulampalam2002 -- Arulampalam et al., "A Tutorial on Particle Filters", 2002, Sec. V-A, Eq. 64, pp. 179--180

#include <array>
#include <random>
#include <cstddef>
#include <algorithm>

namespace ctrlpp
{

struct multinomial_resampling
{
    template <typename Scalar, std::size_t NP, typename Rng>
    void resample(const std::array<Scalar, NP>& weights, std::array<std::size_t, NP>& indices, Rng& rng) const
    {
        std::array<Scalar, NP> cumsum;
        cumsum[0] = weights[0];
        for(std::size_t i = 1; i < NP; ++i)
            cumsum[i] = cumsum[i - 1] + weights[i];

        // The samples are scaled by the computed total, which rounding leaves short of one in float, so none overruns the
        // last nonzero weight; the zero-weight test only matters for a sample of exactly zero.
        std::array<Scalar, NP> samples;
        std::uniform_real_distribution<Scalar> dist(Scalar{0}, cumsum[NP - 1]);
        for(std::size_t i = 0; i < NP; ++i)
            samples[i] = dist(rng);
        std::sort(samples.begin(), samples.end());

        std::size_t j = 0;
        for(std::size_t i = 0; i < NP; ++i)
        {
            while(j < NP - 1 && (cumsum[j] < samples[i] || weights[j] == Scalar{0}))
                ++j;
            indices[i] = j;
        }
    }
};

}

#endif
