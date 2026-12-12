#include "ctrlpp/estimation/resampling/multinomial_resampling.h"
#include "ctrlpp/estimation/resampling/resampling_strategy.h"
#include "ctrlpp/estimation/resampling/systematic_resampling.h"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <random>
#include <cstddef>
#include <algorithm>

using namespace ctrlpp;

// ---------------------------------------------------------------------------
// Concept satisfaction: resampling strategies
// ---------------------------------------------------------------------------
static_assert(resampling_strategy<systematic_resampling, std::mt19937_64, 10>);
static_assert(resampling_strategy<multinomial_resampling, std::mt19937_64, 10>);

// ---------------------------------------------------------------------------
// Systematic resampling tests
// ---------------------------------------------------------------------------

TEST_CASE("systematic resampling uniform weights produce identity indices")
{
    constexpr std::size_t NP = 8;
    std::array<double, NP> weights;
    weights.fill(1.0 / static_cast<double>(NP));

    std::array<std::size_t, NP> indices{};
    std::mt19937_64 rng(42);

    systematic_resampling resampler;
    resampler.resample(weights, indices, rng);

    for(std::size_t i = 0; i < NP; ++i)
    {
        CHECK(indices[i] == i);
    }
}

TEST_CASE("systematic resampling degenerate weights concentrate on single index")
{
    constexpr std::size_t NP = 10;
    std::array<double, NP> weights{};
    weights.fill(0.0);
    weights[3] = 1.0;

    std::array<std::size_t, NP> indices{};
    std::mt19937_64 rng(123);

    systematic_resampling resampler;
    resampler.resample(weights, indices, rng);

    for(std::size_t i = 0; i < NP; ++i)
    {
        CHECK(indices[i] == 3);
    }
}

TEST_CASE("systematic resampling all indices valid")
{
    constexpr std::size_t NP = 100;
    std::array<double, NP> weights;
    weights.fill(1.0 / static_cast<double>(NP));

    std::array<std::size_t, NP> indices{};
    std::mt19937_64 rng(7);

    systematic_resampling resampler;
    resampler.resample(weights, indices, rng);

    for(std::size_t i = 0; i < NP; ++i)
    {
        CHECK(indices[i] < NP);
    }
}

TEST_CASE("systematic resampling deterministic with fixed seed")
{
    constexpr std::size_t NP = 20;
    std::array<double, NP> weights;
    for(std::size_t i = 0; i < NP; ++i)
    {
        weights[i] = static_cast<double>(i + 1);
    }
    double sum = 0.0;
    for(auto w : weights)
        sum += w;
    for(auto& w : weights)
        w /= sum;

    std::array<std::size_t, NP> indices1{};
    std::array<std::size_t, NP> indices2{};

    {
        std::mt19937_64 rng(999);
        systematic_resampling resampler;
        resampler.resample(weights, indices1, rng);
    }
    {
        std::mt19937_64 rng(999);
        systematic_resampling resampler;
        resampler.resample(weights, indices2, rng);
    }

    for(std::size_t i = 0; i < NP; ++i)
    {
        CHECK(indices1[i] == indices2[i]);
    }
}

// ---------------------------------------------------------------------------
// Multinomial resampling tests
// ---------------------------------------------------------------------------

TEST_CASE("multinomial resampling degenerate weights concentrate on single index")
{
    constexpr std::size_t NP = 10;
    std::array<double, NP> weights{};
    weights.fill(0.0);
    weights[5] = 1.0;

    std::array<std::size_t, NP> indices{};
    std::mt19937_64 rng(456);

    multinomial_resampling resampler;
    resampler.resample(weights, indices, rng);

    for(std::size_t i = 0; i < NP; ++i)
    {
        CHECK(indices[i] == 5);
    }
}

TEST_CASE("multinomial resampling uniform weights roughly uniform distribution")
{
    constexpr std::size_t NP = 1000;
    std::array<double, NP> weights;
    weights.fill(1.0 / static_cast<double>(NP));

    std::array<std::size_t, NP> indices{};
    std::mt19937_64 rng(789);

    multinomial_resampling resampler;
    resampler.resample(weights, indices, rng);

    for(std::size_t i = 0; i < NP; ++i)
    {
        CHECK(indices[i] < NP);
    }

    std::array<int, NP> counts{};
    for(auto idx : indices)
    {
        ++counts[idx];
    }
    std::size_t unique = 0;
    for(auto c : counts)
    {
        if(c > 0)
            ++unique;
    }
    CHECK(unique > NP / 2);
}

// ---------------------------------------------------------------------------
// Both schemes: zero-weight tail and unbiasedness
// ---------------------------------------------------------------------------

namespace
{

// Weights whose computed sum falls short of one, as rounding leaves a float sum: a threshold above the sum must not
// fall through to the zero-weight last particle.
template <typename Resampler>
std::size_t zero_tail_draws()
{
    constexpr std::size_t NP = 4;
    const std::array<double, NP> weights{0.25, 0.25, 0.25, 0.0};
    std::array<std::size_t, NP> indices{};
    std::mt19937_64 rng(5);
    std::size_t draws = 0;
    for(int trial = 0; trial < 1000; ++trial)
    {
        Resampler{}.resample(weights, indices, rng);
        for(const std::size_t index : indices)
            draws += index == NP - 1 ? 1 : 0;
    }
    return draws;
}

template <typename Scalar, std::size_t NP>
std::array<Scalar, NP> uneven_weights()
{
    std::array<Scalar, NP> weights{};
    Scalar sum{0};
    for(std::size_t i = 0; i < NP; ++i)
    {
        weights[i] = Scalar{1} / static_cast<Scalar>(1 + (i * 7919) % 97);
        sum += weights[i];
    }
    for(auto& weight : weights)
        weight /= sum;
    return weights;
}

// E[count_i] = NP w_i is the property both schemes exist for (Arulampalam et al. 2002, Sec. V-A); the count over the
// trials is compared with its expectation in units of its Poisson standard deviation.
template <typename Resampler, typename Scalar>
double worst_count_deviation()
{
    constexpr std::size_t NP = 200;
    constexpr int trials = 20000;
    const auto weights = uneven_weights<Scalar, NP>();
    std::array<double, NP> counts{};
    std::array<std::size_t, NP> indices{};
    std::mt19937_64 rng(7);
    for(int trial = 0; trial < trials; ++trial)
    {
        Resampler{}.resample(weights, indices, rng);
        for(const std::size_t index : indices)
            counts[index] += 1.0;
    }
    double worst = 0.0;
    for(std::size_t i = 0; i < NP; ++i)
    {
        const double expected = static_cast<double>(NP) * static_cast<double>(weights[i]) * trials;
        worst = std::max(worst, std::abs(counts[i] - expected) / std::sqrt(expected));
    }
    return worst;
}

}

TEST_CASE("neither scheme draws a zero-weight last particle when the weights sum short of one")
{
    CHECK(zero_tail_draws<systematic_resampling>() == 0);
    CHECK(zero_tail_draws<multinomial_resampling>() == 0);
}

TEST_CASE("both schemes draw each particle NP w_i times in expectation under uneven weights")
{
    // Over 200 counts, a bound of 5 standard deviations is exceeded by an unbiased scheme with probability below 1e-4.
    CHECK(worst_count_deviation<systematic_resampling, double>() < 5.0);
    CHECK(worst_count_deviation<multinomial_resampling, double>() < 5.0);
    CHECK(worst_count_deviation<systematic_resampling, float>() < 5.0);
    CHECK(worst_count_deviation<multinomial_resampling, float>() < 5.0);
}
