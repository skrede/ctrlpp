# moesp

Subspace system identification using the PO-MOESP algorithm. Identifies a discrete-time linear state-space model of a multi-input multi-output system at the order `NX` the caller chooses. An LQ factorization of the stacked block Hankel matrix `[U_f; U_p; Y_p; Y_f]` yields the block `L32`: the part of the future outputs orthogonal to the future inputs, correlated with the past inputs and outputs as instrumental variables. Its singular value decomposition gives the extended observability matrix up to a similarity transform, as the leading `NX` left singular vectors scaled by the square roots of their singular values. `C` is the first block row of the observability matrix, one row per output, and `A` solves its shift relation by least squares; `B`, `D` and the initial state are then estimated together by one least-squares fit, so the record need not start at rest. Returns a `ctrlpp::expected` holding the identified system in state-space form with its estimated initial state, per-output fit metrics and condition number, or a `sysid_error` naming why the record was refused. [n4sid](n4sid.md) is the separate combined deterministic-stochastic routine; it also returns a noise model, and its MOESP weighting reproduces this routine's singular values.

## Header and Alias

| Form | Header |
|------|--------|
| `moesp<NX, NU, NY>(Y, U, block_rows)` | `#include <ctrlpp/sysid/moesp.h>` |
| (convenience) | `#include <ctrlpp/sysid.h>` |

```cpp
template <std::size_t NX, std::size_t NU = 1, std::size_t NY = 1, typename DerivedY, typename DerivedU>
    requires ctrlpp_floating_scalar<typename DerivedY::Scalar>
ctrlpp::expected<moesp_result<typename DerivedY::Scalar, NX, NU, NY>, sysid_error>
moesp(const Eigen::MatrixBase<DerivedY>& Y,
      const Eigen::MatrixBase<DerivedU>& U,
      std::size_t block_rows = 0);
```

## Template Parameters

| Parameter | Constraint | Description |
|-----------|------------|-------------|
| `NX` | `>= 1` (`static_assert`) | State-space order of the identified model. It is not estimated from the data |
| `NU` | `>= 1` (`static_assert`), default `1` | Input count; `U` must have exactly `NU` rows |
| `NY` | `>= 1` (`static_assert`), default `1` | Output count; `Y` must have exactly `NY` rows |

## Function Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `Y` | `Eigen::MatrixBase` | &mdash; | Output record, one row per output and one column per sample (`NY` by `N`) |
| `U` | `Eigen::MatrixBase` | &mdash; | Input record, one row per input and one column per sample (`NU` by `N`) |
| `block_rows` | `std::size_t` | `0` | Block Hankel matrix row count `i`. When 0, defaults to `min(floor(N / 4), 30, floor(max(N + 1 - NX, 0) / (NU + 2)))`, which meets the sample floor below |

## Return Type

```cpp
template <typename Scalar, std::size_t NX, std::size_t NU, std::size_t NY>
struct moesp_result {
    moesp_result();

    discrete_state_space<Scalar, NX, NU, NY> system;
    Eigen::VectorX<Scalar> singular_values;
    std::array<fit_metrics<Scalar>, NY> metrics;
    Scalar condition_number;
    Vector<Scalar, NX> initial_state;
};
```

`singular_values` holds every singular value of the `L32` projection, largest first: `NY i` values for `i` block rows. A gap after the `n`-th suggests order `n`; choosing the order from it is the caller's step, and `moesp` uses the `NX` it was given whatever the spectrum shows. `condition_number` is `sv(0) / sv(NX - 1)`, the ratio of the largest singular value to the last one the requested order consumes. It is a diagnostic of how well the order-NX subspace is separated, and on a returned model it is always finite.

`initial_state` is the state at the first sample, expressed in the identified state basis (the realization is determined only up to a similarity transform, so compare `C * initial_state` with the record's free response rather than with a state vector from another basis). It is estimated jointly with `B` and `D`: the `NY` rows of the regression at sample `t` hold the responses `C X_t` of the `B` basis, the input `u_t` in the `D` basis, and the free response `C A^t`, so a record that starts away from rest does not bias `B` and `D`. The fit `metrics` score the identified model simulated from `initial_state`, not from zero, one entry per output: `metrics[k]` scores output `k`.

## Refusals

With `N` the sample count and `i` the block-row count actually used (`block_rows`, or the default above when it is zero), the record is checked in this order before anything is allocated. A record that violates two conditions reports the earlier one.

| Condition | Error | Why |
|-----------|-------|-----|
| `Y` and `U` hold different sample counts | `sysid_error::record_length_mismatch` | Sample k of one is paired with sample k of the other. |
| `Y` does not have `NY` rows or `U` does not have `NU` rows | `sysid_error::record_rows_mismatch` | The input and output counts are template parameters. `moesp_singular_values` reads them from the record and refuses only a record with no rows. |
| `i = 0` or `(i - 1) * NY < NX` | `sysid_error::block_rows_below_order` | The shift relation that recovers `A` has `(i - 1) * NY` rows and `NX` unknowns per column; below `NX` rows its minimum-norm solution is finite and wrong. The default block-row count is checked too, so a short record can report this without an explicit `block_rows`. |
| `i > N` or `N - 2i + 1 < NU * i + NX` | `sysid_error::too_few_samples` | The block Hankel matrices cannot supply the `NX` projection columns the order needs beyond the `NU * i` the future inputs take. At `N - 2i + 1 <= 0` they do not exist at all. |
| a sample is NaN or infinite | `sysid_error::non_finite_sample` | Samples enter the factorization directly. |

After the projection, the identification is refused with `sysid_error::model_not_identified` when the singular value decomposition of the projection fails (a finite record whose LQ factor overflows, at entries around `1e154` and up, makes the projection non-finite), when the condition number is not finite (the `NX`-th singular value is zero, as for an all-zero record, or so small against the leading one that the ratio overflows), or when the observability matrix, an extracted system matrix or the estimated initial state is non-finite. No partially identified or zeroed model is returned.

The joint regression for `B`, `D` and `initial_state` must have full column rank, `NX * NU + NY * NU + NX`, and a record whose input does not excite every column is refused with `sysid_error::model_not_identified` rather than answered with one of its infinitely many exact fits. A step, a single sinusoid or a ramp on a two-state plant are refused: each fits the record exactly with many different `D` and `initial_state`. The rank is decided on unit-norm columns at the threshold `n4sid` uses, `10 * eps * N` in double and `2 * eps * N` in float. Unlike `n4sid`, `moesp` does not test the input's persistent excitation directly, so a poorly exciting input on a slow plant, whose regression's rounding level grows with its slowest time constant, can still pass.

`moesp` and [n4sid](n4sid.md#refusals) treat a short record differently when `block_rows` is zero. The `moesp` default can fall below what the order needs, and such a record reports `block_rows_below_order`; the `n4sid` defaults keep a floor and report `too_few_samples`.

## Singular Value Helper

```cpp
template <typename Derived1, typename Derived2>
ctrlpp::expected<Eigen::VectorX<typename Derived1::Scalar>, sysid_error>
moesp_singular_values(const Eigen::MatrixBase<Derived1>& Y,
                      const Eigen::MatrixBase<Derived2>& U,
                      std::size_t block_rows = 0);
```

Returns the singular values of the `L32` projection without identifying a model, so the caller can inspect the spectrum before choosing `NX`. It reads the input and output counts from the rows of `U` and `Y`, and its default block-row count is the one above at `NX = 1`. It refuses the records `moesp` refuses, in the same order, checked at the smallest order `NX = 1`, and returns `sysid_error::model_not_identified` when the singular value decomposition of the projection fails.

## Usage Example

```cpp
#include <ctrlpp/sysid/moesp.h>

#include <Eigen/Dense>

#include <cstddef>
#include <iostream>
#include <random>

int main()
{
    // One input, two outputs, second order
    constexpr Eigen::Index N = 1000;
    Eigen::RowVectorXd U(N);
    Eigen::MatrixXd Y(2, N);

    Eigen::Matrix2d A;
    A << 0.9, 0.1, -0.2, 0.8;
    Eigen::Vector2d B(0.5, 0.3);
    Eigen::Matrix2d C;
    C << 1.0, 0.0, 0.5, 1.0;

    std::mt19937 rng(42);
    std::normal_distribution<double> input_dist(0.0, 1.0);
    std::normal_distribution<double> noise(0.0, 0.01);

    Eigen::Vector2d x = Eigen::Vector2d::Zero();

    for(Eigen::Index t = 0; t < N; ++t)
    {
        U(t) = input_dist(rng);
        Y.col(t) = C * x + Eigen::Vector2d{noise(rng), noise(rng)};
        x = A * x + B * U(t);
    }

    // Inspect the singular values before choosing the order
    auto sv = ctrlpp::moesp_singular_values(Y, U);
    if(!sv)
    {
        std::cerr << "MOESP refused the record\n";
        return 1;
    }
    std::cout << "Leading singular values: " << sv->head(4).transpose() << "\n\n";

    // Identify a second-order model with one input and two outputs
    auto result = ctrlpp::moesp<2, 1, 2>(Y, U);
    if(!result)
    {
        std::cerr << "MOESP identification failed\n";
        return 1;
    }

    std::cout << "Identified system:\n"
              << "  A =\n" << result->system.A << "\n"
              << "  B =\n" << result->system.B << "\n"
              << "  C =\n" << result->system.C << "\n"
              << "  x0 =\n" << result->initial_state << "\n"
              << "  Cond = " << result->condition_number << "\n";
    for(std::size_t k = 0; k < result->metrics.size(); ++k)
        std::cout << "  output " << k << ": NRMSE = " << result->metrics[k].nrmse << ", VAF = " << result->metrics[k].vaf << " %\n";
}
```

## See Also

- [n4sid](n4sid.md)<br/> combined deterministic-stochastic subspace identification with a noise model
- [batch-arx](batch-arx.md)<br/> ARX identification
- [model/state-space](../model/state-space.md)<br/> state-space representation
- [sysid-result](sysid-result.md)<br/> result container types
- [fit-metrics](fit-metrics.md)<br/> NRMSE and VAF metrics
- [guides/sysid/workflow](../../guides/sysid/workflow.md)<br/> system identification workflow guide
- [background/sysid](../../background/sysid.md)<br/> sysid theory and background
