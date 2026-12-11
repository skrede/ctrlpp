# n4sid

Combined deterministic-stochastic subspace identification by the robust combined algorithm of van Overschee and De Moor (1996, Sec. 4.4.4, Fig. 4.8, p. 131). Identifies a discrete-time linear state-space model of a multi-input multi-output system at the order `NX` the caller chooses, together with the forward innovation model of the noise:

```
x(k+1) = A x(k) + B u(k) + K e(k)
y(k)   = C x(k) + D u(k) + e(k),    E[e(k) e(k)^T] = innovation_covariance
```

An LQ factorization of the stacked block Hankel matrix `[U_f; U_p; Y_p; Y_f]` yields the oblique projection of the future outputs onto the past inputs and outputs along the future inputs. The selected weighting is applied to it, and the leading `NX` directions of its singular value decomposition estimate the extended observability matrix. `A` and `C` are fitted by least squares from the observability matrix and the projections, `B` and `D` from a second least-squares problem, and the initial state from the simulation error over the whole record. The residual covariance of the `A` and `C` fit gives the Kalman gain `K` and the innovation covariance through a Riccati equation. The derivation, with book locators, is on the [background page](../../background/sysid.md#n4sid).

Returns a `ctrlpp::expected` holding the identified system, its singular values, per-output fit metrics, condition number, initial state and optional noise model, or a `sysid_error` naming why the record was refused.

## Header and Alias

| Form | Header |
|------|--------|
| `n4sid<NX, NU, NY>(Y, U, cfg)` | `#include <ctrlpp/sysid/n4sid.h>` |
| `n4sid_singular_values(Y, U, cfg)` | `#include <ctrlpp/sysid/n4sid.h>` |
| (convenience) | `#include <ctrlpp/sysid.h>` |

```cpp
template <std::size_t NX, std::size_t NU = 1, std::size_t NY = 1, typename DerivedY, typename DerivedU>
    requires ctrlpp_floating_scalar<typename DerivedY::Scalar>
ctrlpp::expected<n4sid_result<typename DerivedY::Scalar, NX, NU, NY>, sysid_error>
n4sid(const Eigen::MatrixBase<DerivedY>& Y,
      const Eigen::MatrixBase<DerivedU>& U,
      const n4sid_config& cfg = {});

template <typename DerivedY, typename DerivedU>
    requires ctrlpp_floating_scalar<typename DerivedY::Scalar>
ctrlpp::expected<Eigen::VectorX<typename DerivedY::Scalar>, sysid_error>
n4sid_singular_values(const Eigen::MatrixBase<DerivedY>& Y,
                      const Eigen::MatrixBase<DerivedU>& U,
                      const n4sid_config& cfg = {});
```

`n4sid_singular_values` returns the singular values of the weighted projection without identifying a model, so the caller can inspect the spectrum before choosing `NX`. It reads the input and output counts from the rows of `U` and `Y`.

## Template Parameters

| Parameter | Constraint | Description |
|-----------|------------|-------------|
| `NX` | `>= 1` (`static_assert`) | State-space order of the identified model. It is not estimated from the data |
| `NU` | `>= 1` (`static_assert`), default `1` | Input count `m`; `U` must have exactly `NU` rows |
| `NY` | `>= 1` (`static_assert`), default `1` | Output count `l`; `Y` must have exactly `NY` rows |

## Function Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `Y` | `Eigen::MatrixBase` | &mdash; | Output record, one row per output and one column per sample (`NY` by `N`) |
| `U` | `Eigen::MatrixBase` | &mdash; | Input record, one row per input and one column per sample (`NU` by `N`) |
| `cfg` | `n4sid_config` | `{}` | Weighting and block-row count |

## Configuration

```cpp
enum class n4sid_weighting {
    n4sid,
    moesp,
    cva,
};

struct n4sid_config {
    n4sid_weighting weighting = n4sid_weighting::n4sid;
    std::size_t block_rows = 0;
};
```

`n4sid_config` is an aggregate: designated-initialize only the fields to override, as in `{.weighting = ctrlpp::n4sid_weighting::moesp}`.

| Field | Default | Description |
|-------|---------|-------------|
| `weighting` | `n4sid_weighting::n4sid` | The weighting of the oblique projection before its singular value decomposition; see [Choosing the weighting](#choosing-the-weighting) |
| `block_rows` | `0` | The block-row count `i` of the Hankel matrices. Zero selects the default below; any other value is used as given and checked like the default |

With `N` the sample count, `m` the input count and `l` the output count, a record admits at most `i_max = floor((N + 1) / (2 (m + l + 1)))` block rows, the largest `i` that meets the sample floor `N - 2i + 1 >= 2 (m + l) i`. When `block_rows` is zero the two functions choose `i` differently:

| Function | Default block rows |
|----------|--------------------|
| `n4sid<NX>` | `max(min(2 NX, NX + 10, i_max), ceil(NX / l) + 1)` |
| `n4sid_singular_values` | `clamp(i_max, 2, 30)` |

`n4sid` keeps `ceil(NX / l) + 1` block rows at the least, the fewest for which the shifted observability matrix `Gamma_(i-1)` can have full column rank. `n4sid_singular_values` has no order and keeps two, the same floor at `NX = 1`. A record too short for that floor is not given a smaller count: both functions then report `too_few_samples`. An explicit `block_rows` too small for the order reports `block_rows_below_order` instead.

The two defaults differ, so the spectrum `n4sid_singular_values` returns by default can be longer or shorter than the `singular_values` on an `n4sid` result. Pass the same `block_rows` to both when the two spectra are to be compared.

## Return Type

```cpp
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
struct n4sid_result {
    n4sid_result();

    discrete_state_space<Scalar, NX, NU, NY> system;
    Eigen::VectorX<Scalar> singular_values;
    std::array<fit_metrics<Scalar>, NY> metrics;
    Scalar condition_number;
    Vector<Scalar, NX> initial_state;
    std::optional<innovation_model<Scalar, NX, NY>> noise_model;
};

template <typename Scalar, std::size_t NX, std::size_t NY>
struct innovation_model {
    innovation_model();

    Matrix<Scalar, NX, NY> K;
    Matrix<Scalar, NY, NY> innovation_covariance;
};
```

| Field | Description |
|-------|-------------|
| `system` | `A`, `B`, `C` and `D` of the identified model |
| `singular_values` | Every singular value of the weighted projection, largest first: `l i` values for `i` block rows |
| `metrics` | NRMSE and VAF per output: `metrics[k]` scores output `k` |
| `condition_number` | `singular_values(0) / singular_values(NX - 1)`, the spread of the singular values the order-`NX` truncation keeps; always finite on a returned result |
| `initial_state` | The state at the first sample, the least-squares fit of the record minus the response of `(A, B, C, D)` from rest, over the whole record |
| `noise_model` | `K` and the innovation covariance, or empty; see [The noise model](#the-noise-model) |

The realization is determined only up to a similarity transform, so `A`, `B`, `C`, `K` and `initial_state` are in the identified state basis. Compare quantities that do not depend on the basis, such as the poles, the Markov parameters `D, CB, CAB, ...`, the noise Markov parameters `C A^k K`, or the free response `C A^k initial_state`, rather than the matrices themselves.

The metrics score the deterministic model simulated from `initial_state` over the whole record, without the noise model; they measure how much of each output the inputs explain.

## The noise model

`noise_model` holds the forward innovation model's Kalman gain `K` and innovation covariance (van Overschee and De Moor 1996, Sec. 3.1.2, eq. (3.10), p. 62). They come from the residual covariance `[Q S; S^T R]` of the `A` and `C` fit (van Overschee and De Moor 1996, Fig. 4.8 step 7, p. 131), through the filter Riccati equation solved as the dual control equation `dare(A^T, C^T, Q, R, S)`. `K` is the transposed gain of that equation, and the innovation covariance is `C X C^T + R`, with `X` its solution.

`A`, `B`, `C` and `D` are returned whether or not a noise model is. The noise model is empty under three conditions:

1. **The output residual covariance is singular against the output.** With `R` the output block of the residual covariance and `P_y` the output's mean square over the projection window, the model is empty when the smallest eigenvalue of `R` is at most `NY * eps * P_y`, where `eps` is the machine epsilon. This fires on a noise-free record. It also fires on a record whose innovation standard deviation is below about `sqrt(NY * eps)` of the output RMS, about `1.5e-8` for one output and `2.1e-8` for two; such a record is treated as noise-free. On the test records the ratio of that eigenvalue to `P_y` was at most `4.3e-30` without noise and at least `1.7e-2` with it, against thresholds of `2.2e-16` (one output) and `4.4e-16` (two).
2. **The Riccati equation refuses.** Any [dare](../control/dare.md) refusal empties the model, for example `singular_a` when `A - S R^-1 C` is singular, or no stabilizing solution when the identified pair is not detectable.
3. **`K` or the innovation covariance is not finite**, as when the innovation covariance overflows although the Riccati equation was solved.

**Noise in only some of the outputs is not detected.** In theory such a record has a singular innovation covariance, and no forward innovation model with a nonsingular one exists. The estimated `R` is not singular to working precision, though, so the first condition does not fire and a noise model is returned. On a two-input two-output record of 2000 samples with noise in one output only, the returned innovation covariance had a smallest eigenvalue between `4e-9` and `1.5e-7`, against `3.3e-3` in the noisy direction, under the N4SID and MOESP weightings. The CVA weighting refuses such a record with `weighting_not_invertible`.

**The output scale matters.** The Riccati equation refuses on a noisy record whose outputs are scaled up far enough, and the noise model is then empty, never non-finite. On a two-input two-output test record the model was present up to an output scale of `1e4` (CVA), `1e8` (MOESP) and `1e10` (N4SID), and empty from `1e6`, `1e10` and `1e12` respectively. Down to `1e-24` it was present under every weighting. On a noise-free record scaled to `1e-18` or below, the first condition no longer fires, and the model stays empty only because the Riccati equation refuses. See [Scaling the record](#scaling-the-record).

## Refusals

With `N` the sample count and `i` the block-row count actually used, the record is checked in this order before anything is factored. A record that violates two conditions reports the earlier one.

| Condition | Error | Why |
|-----------|-------|-----|
| `Y` and `U` hold different sample counts | `sysid_error::record_length_mismatch` | Sample k of one is paired with sample k of the other. |
| `Y` does not have `NY` rows or `U` does not have `NU` rows | `sysid_error::record_rows_mismatch` | The input and output counts are template parameters. `n4sid_singular_values` reads them from the record and refuses only a record with no rows. |
| `i = 0` or `(i - 1) * NY < NX` | `sysid_error::block_rows_below_order` | `Gamma_(i-1)` has `(i - 1) * NY` rows and `NX` columns, so it cannot have full column rank. Only an explicit `block_rows` can report this; the default is floored above it. |
| `i > N` or `N - 2i + 1 < 2 (NU + NY) i` | `sysid_error::too_few_samples` | The stacked Hankel matrix has `2 (NU + NY) i` rows and `N - 2i + 1` columns; with fewer columns than rows its LQ factor lacks blocks the projections read. A default call on a record too short for the block-row floor reports this. |
| a sample is NaN or infinite | `sysid_error::non_finite_sample` | Samples enter the factorization directly. |

After those checks, the identification is refused:

| Condition | Error |
|-----------|-------|
| the squared norm of the LQ factor is not finite, as for a finite record with entries around `1e154` and up | `sysid_error::model_not_identified` |
| CVA weighting only: the future outputs, with the future inputs removed, span fewer than `NY i` directions to working precision, as for a noise-free record or one with a noise-free output | `sysid_error::weighting_not_invertible` |
| the singular value decomposition of the weighted projection fails, as on a record scaled near `1e-160` under the N4SID weighting, where the projection underflows to NaN | `sysid_error::model_not_identified` |
| the condition number is not finite: the `NX`-th singular value is zero, as for an all-zero record or an order the projection does not support | `sysid_error::model_not_identified` |
| the least-squares system for `B` and `D` is rank deficient, as for a constant or step input, which is not persistently exciting | `sysid_error::model_not_identified` |
| the free response `C A^k` over the record is not finite, as for a strongly unstable `A` | `sysid_error::model_not_identified` |
| a fit metric is not finite: `B`, `D` or the initial state is not finite, or the simulation over the record overflows | `sysid_error::model_not_identified` |

`n4sid_singular_values` makes the record checks at order `NX = 1` and the first three numerical checks. No partially identified or zeroed model is returned.

The rank of the `B` and `D` system is decided on columns scaled to unit norm, with a relative threshold of `10 * eps * N`. A large input offset only scales columns, so it does not read as missing excitation; the threshold grows with the record length because the rounding level of an input that leaves `B` and `D` undetermined does. **Known limit:** a very long record on an extreme input offset is refused although it excites the system. A PRBS input on an offset of `1e9` is refused at `i = 12` from `N = 3e5` on a two-input two-output system and from `N = 1e6` on a single-input single-output one; smaller `i` still pass at those lengths. Removing the input's offset before identification keeps such a record clear of the threshold.

## Choosing the weighting

The weighting selects the matrices `W1` and `W2` applied to the oblique projection `O_i` before its singular value decomposition (van Overschee and De Moor 1996, Table 4.1, p. 112):

| `n4sid_weighting` | `W1` | `W2` | Singular values |
|-------------------|------|------|-----------------|
| `n4sid` (default) | `I` | `I` | Those of the oblique projection itself (van Overschee and De Moor 1996, Sec. 4.3.1, p. 112) |
| `moesp` | `I` | the projection onto the orthogonal complement of the future inputs | Those of `L32`, the values `moesp_singular_values` returns (van Overschee and De Moor 1996, Sec. 4.3.2, pp. 113-114) |
| `cva` | `((Y_f / U_f^perp) (Y_f / U_f^perp)^T)^(-1/2)` | the same as MOESP | Cosines of the principal angles between the past and the future outputs, with the future inputs removed, so between 0 and 1 (van Overschee and De Moor 1996, Sec. 4.3.3, pp. 114-115) |

All three estimate the same model, and in a Monte Carlo study on a noisy test record the errors of all three shrank at about the rate of one over the square root of the record length. They differ in finite-sample behavior and in how the record's scale reaches them:

- **N4SID** is the default. With it, the deterministic Markov parameters drift by `6.5e-5` to `1.5e-4` relative to the unscaled fit when the outputs are scaled to `1e-14` or below; MOESP and CVA stay within `2.3e-11` down to `1e-20`. Its noise model holds up to the largest output scale of the three, `1e10`.
- **MOESP** matches the `moesp` routine's spectrum, so it is the weighting to use when comparing the two.
- **CVA** needs noise in every direction of the future outputs: it refuses a noise-free record, or one with a noise-free output, with `weighting_not_invertible`. Its singular values are bounded by one whatever the record's scale, and its noise model is the first to be lost as the outputs grow, from an output scale of `1e6`.

## Choosing the order

`n4sid` identifies at the `NX` it is given; it does not choose the order. The singular values are returned for that choice: call `n4sid_singular_values` first, or read `singular_values` on a result. On a noise-free record the values beyond the true order drop to rounding level; on a noisy record they level off at a floor set by the noise, and the order is where the leading values separate from that floor. The book reads the order from the same spectrum (van Overschee and De Moor 1996, Fig. 4.8 step 3, p. 131).

`condition_number` on the result is the ratio of the largest singular value to the `NX`-th. It grows when `NX` reaches into the noise floor, and the identification is refused when it is not finite.

## Scaling the record

The checks and thresholds above are relative, but not every part of the computation is invariant to the scale of the record. Scale each input and output to an order of one, and remove large offsets, before identification. Each of the following was measured on a noise-free two-input two-output test record at `i = 10`, with a relative Markov parameter error of at most `1e-8` counted as accurate:

| Scaled | Accurate | Accepted but wrong | Refused |
|--------|----------|--------------------|---------|
| `U` and `Y` together | `1e-25.5` to `1e27.75` | `1e-27.25` to `1e-25.75` | `<= 1e-27.5`, `>= 1e28` |
| `U` alone | `1e-12.75` to `1e13.75` | `<= 1e-13` | `>= 1e14` |
| `Y` alone | `1e-27.5` to `1e25.5` | `1e25.75` to `1e29.75` | `>= 1e30` |

The widest band that returns a model that looks valid but is wrong is an input smaller than about `1e-13` relative to the output: such records are accepted with relative Markov parameter errors from `0.32` to `3.5e3`. The scale limits of the noise model and of the N4SID weighting are in [The noise model](#the-noise-model) and [Choosing the weighting](#choosing-the-weighting).

## Usage Example

```cpp
#include <ctrlpp/sysid/n4sid.h>

#include <Eigen/Dense>

#include <cstddef>
#include <iostream>
#include <random>

int main()
{
    constexpr Eigen::Index N = 2000;

    Eigen::Matrix3d A;
    A << 0.8, 0.1, 0.0, -0.2, 0.9, 0.0, 0.0, 0.0, 0.5;
    Eigen::Matrix<double, 3, 2> B;
    B << 0.5, 0.0, 0.3, 0.2, 0.0, 1.0;
    Eigen::Matrix<double, 2, 3> C;
    C << 1.0, 0.0, 0.0, 0.0, 0.0, 1.0;
    Eigen::Matrix<double, 3, 2> K;
    K << 0.3, 0.0, 0.1, 0.1, 0.0, 0.4;

    std::mt19937 rng(42);
    std::normal_distribution<double> input(0.0, 1.0);
    std::normal_distribution<double> innovation(0.0, 0.05);

    Eigen::MatrixXd Y(2, N);
    Eigen::MatrixXd U(2, N);
    Eigen::Vector3d x = Eigen::Vector3d::Zero();
    for(Eigen::Index t = 0; t < N; ++t)
    {
        Eigen::Vector2d const u{input(rng), input(rng)};
        Eigen::Vector2d const e{innovation(rng), innovation(rng)};
        U.col(t) = u;
        Y.col(t) = C * x + e;
        x = A * x + B * u + K * e;
    }

    // The same block rows for the spectrum and the model, so the two are comparable.
    ctrlpp::n4sid_config const cfg{.block_rows = 10};
    auto const sv = ctrlpp::n4sid_singular_values(Y, U, cfg);
    if(!sv)
    {
        std::cerr << "n4sid refused the record\n";
        return 1;
    }
    std::cout << "Leading singular values: " << sv->head(5).transpose() << "\n";

    auto const result = ctrlpp::n4sid<3, 2, 2>(Y, U, cfg);
    if(!result)
    {
        std::cerr << "n4sid identification failed\n";
        return 1;
    }

    for(std::size_t k = 0; k < result->metrics.size(); ++k)
        std::cout << "output " << k << ": NRMSE = " << result->metrics[k].nrmse << ", VAF = " << result->metrics[k].vaf << " %\n";
    std::cout << "poles: " << result->system.A.eigenvalues().transpose() << "\n";

    if(result->noise_model)
        std::cout << "innovation covariance =\n" << result->noise_model->innovation_covariance << "\n";
    else
        std::cout << "no noise model: the record reads as noise-free\n";
}
```

## See Also

- [moesp](moesp.md)<br/> PO-MOESP subspace identification
- [sysid-result](sysid-result.md)<br/> result container types
- [fit-metrics](fit-metrics.md)<br/> NRMSE and VAF metrics
- [control/dare](../control/dare.md)<br/> the Riccati solver behind the noise model
- [model/state-space](../model/state-space.md)<br/> state-space representation
- [guides/sysid/workflow](../../guides/sysid/workflow.md)<br/> system identification workflow guide
- [background/sysid](../../background/sysid.md)<br/> subspace identification theory
