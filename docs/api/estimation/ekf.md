# ekf

Extended Kalman Filter with compile-time dispatch between analytical and numerical Jacobians. The EKF linearizes the dynamics around the previous estimate and the measurement model around the predicted estimate. A dynamics model that satisfies `differentiable_dynamics` (it provides `jacobian_x(x, u)` and `jacobian_u(x, u)`) has its `jacobian_x` called; a measurement model that satisfies `differentiable_measurement` (it provides `jacobian(x)`) has its `jacobian` called. Otherwise the Jacobian is formed by central differences.

## Header and Alias

| Form | Header |
|------|--------|
| `ctrlpp::ekf<Scalar, NX, NU, NY, Dynamics, Measurement>` | `#include <ctrlpp/estimation/ekf.h>` |
| `ctrlpp::ekf<Scalar, NX, NU, NY, Dynamics, Measurement>` | `#include <ctrlpp/ekf.h>` (convenience) |
| `ctrlpp::ekf_config`, `ctrlpp::ekf_update_error`, `ctrlpp::ekf_health` | `#include <ctrlpp/estimation/ekf_types.h>` (included by `ekf.h`) |

## Template Parameters

| Parameter | Constraint | Description |
|-----------|------------|-------------|
| `Scalar` | `ctrlpp_floating_scalar` | Floating-point type (e.g. `double`, `float`) |
| `NX` | `std::size_t` | State dimension |
| `NU` | `std::size_t` | Input dimension |
| `NY` | `std::size_t` | Measurement dimension |
| `Dynamics` | satisfies `dynamics_model<Dynamics, Scalar, NX, NU>` | Callable: `(Vector<NX>, Vector<NU>) -> Vector<NX>` |
| `Measurement` | satisfies `measurement_model<Measurement, Scalar, NX, NY>` | Callable: `(Vector<NX>) -> Vector<NY>` |

## Type Aliases

```cpp
using state_vector_t    = Vector<Scalar, NX>;
using input_vector_t    = Vector<Scalar, NU>;
using output_vector_t   = Vector<Scalar, NY>;
using cov_matrix_t      = Matrix<Scalar, NX, NX>;
using meas_cov_matrix_t = Matrix<Scalar, NY, NY>;
```

## Config (`ekf_config`)

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `Q` | `Matrix<Scalar, NX, NX>` | Identity | Process noise covariance |
| `R` | `Matrix<Scalar, NY, NY>` | Identity | Measurement noise covariance |
| `x0` | `Vector<Scalar, NX>` | Zero | Initial state estimate |
| `P0` | `Matrix<Scalar, NX, NX>` | Identity | Initial error covariance |
| `numerical_eps` | `Scalar` | `cbrt(eps)` | Relative central-difference step: component `j` is perturbed by `numerical_eps * max(1, abs(x_j))`, rounded to a representable difference (read only when a model provides no analytical Jacobian) |

## Construction

```cpp
static ctrlpp::expected<ekf, filter_error> create(Dynamics dynamics, Measurement measurement,
                                                  ekf_config<Scalar, NX, NU, NY> config);
```

`create` is the only construction path; there is no public constructor, and
there is no deduction guide, so the template arguments are written out (with a
lambda model, as `decltype(model)`):

```cpp
auto filter = ctrlpp::ekf<double, NX, NU, NY, Dynamics, Measurement>::create(
    Dynamics{}, Measurement{}, cfg);
if(!filter)
    return filter.error();
```

Rejections, checked in the order the config aggregate declares its fields (the
fields are independent, so the order is declaration order rather than a claim
about causality). Each matrix is checked for finiteness, then for symmetry, then for definiteness:

| Enumerator | Condition | What it prevents |
|------------|-----------|------------------|
| `filter_error::non_finite_process_noise` | `Q` has a non-finite entry | `Q` is added to the propagated covariance, so an infinite entry gives `P = Inf`, a gain formed from `Inf/Inf` and therefore `NaN`, and a non-finite estimate at the first step |
| `filter_error::asymmetric_process_noise` | `Q`'s asymmetry exceeds the rounding bound | a covariance is symmetric by definition; triangles that differ by more than rounding describe two different matrices |
| `filter_error::indefinite_process_noise` | `Q` has an eigenvalue below `-floor` | a matrix that is not positive semidefinite is not a covariance, so the predicted covariance it is added to stops being one |
| `filter_error::non_finite_measurement_noise` | `R` has a non-finite entry | `R` is added to the innovation covariance the gain solve is posed against, so that solve is meaningless for every measurement |
| `filter_error::asymmetric_measurement_noise` | `R`'s asymmetry exceeds the rounding bound | the innovation covariance the gain is posed against would carry it |
| `filter_error::indefinite_measurement_noise` | `R` has an eigenvalue below `-floor` | the innovation covariance the gain is posed against stops being a covariance |
| `filter_error::non_finite_initial_state` | `x0` has a non-finite component | `x0` seeds the carried estimate, which is the filter's memory, so every later estimate is formed from it |
| `filter_error::non_finite_initial_covariance` | `P0` has a non-finite entry | `P0` seeds the covariance recursion, which has no mechanism that returns a non-finite covariance to a finite one |
| `filter_error::asymmetric_initial_covariance` | `P0`'s asymmetry exceeds the rounding bound | there is no Gaussian prior with an asymmetric covariance |
| `filter_error::indefinite_initial_covariance` | `P0` has an eigenvalue below `-floor` | there is no Gaussian prior with an indefinite covariance |

The definiteness floor is `max(N eps max|M_ij|, N denorm_min)`, the order of
the symmetric eigensolver's backward error, so an eigenvalue within it of zero
is indistinguishable from zero; the absolute term keeps it from underflowing to
zero for a subnormal-scale matrix. The asymmetry bound is
per pair, `sqrt(eps) sqrt(|M_ii| |M_jj|) + max(N eps max|M_kl|, N denorm_min)`:
a matrix computed as a congruence `J P J'`, such as a covariance carried to
other coordinates or `G Qc G'`, can leave its triangles apart by far more than
`N eps` of its scale, and that rounding follows the pair's own variances, so a
pair counts as agreeing when it agrees to half the working digits of
`sqrt(M_ii M_jj)`. A large variance elsewhere in the matrix does not widen the
bound of a pair of small ones. Half the working digits is about `3.5e-4` in
`float`, so there a congruence of a `P` whose condition number is above about
`1e3` has no symmetric digits left and can be refused. When every pair's
asymmetry `|M_ij - M_ji|` is within its bound, the asymmetry is rounding drift: the matrix is
accepted, the filter stores its symmetrized form (each differing pair replaced
by its midpoint), and the definiteness verdict is taken on that symmetrized
matrix. This is the same rule every filter in the estimation module applies: a
matrix that is not symmetric positive semidefinite is not a covariance,
whatever the filter does with it. The convention and its count are in
[Rounding drift is accepted, structure is refused](../../guides/patterns/numerical-behavior.md#rounding-drift-is-accepted-structure-is-refused).

A **singular** positive semidefinite matrix is **accepted**: a point-mass
`P0 = 0`, a rank-one `Q` and a noiseless `R = 0` are legitimate configurations,
because the recursion only adds and multiplies them and inverts the innovation
covariance, never `R` alone. An ill-conditioned configuration, with entries many
orders of magnitude apart, is accepted as well: conditioning is a
numerical-behavior question, not a domain violation.

`numerical_eps` is **not** validated. It is read only when the dynamics or
measurement model is not analytically differentiable. A zero or non-finite
value makes the central-difference quotient non-finite, which surfaces as
`non_finite_covariance` at the next `update` (through the dynamics Jacobian) or
as `non_finite_result` (through the measurement Jacobian). A negative value
gives the same Jacobian as its magnitude.

## Methods

### predict

```cpp
void predict(const input_vector_t& u);
```

Propagates the state through the dynamics model, `x = f(x, u)`, and the covariance through its Jacobian at the previous estimate, `P = FPF' + Q`, symmetrized. If `Dynamics` satisfies `differentiable_dynamics`, `F` is `dynamics.jacobian_x(x, u)`; otherwise it is formed by central differences with the step `numerical_eps` sets.

### update

```cpp
ctrlpp::expected<void, ekf_update_error> update(const output_vector_t& z);
```

Incorporates a measurement. The innovation is `z - h(x)` at the predicted state; the measurement Jacobian `H` is `measurement.jacobian(x)` when `differentiable_measurement` is satisfied and central differences otherwise. Then `S = HPH' + R`, the gain `K = PH'S^-1` is solved with a column-pivoting QR factorization of `S'` (a division when `NY = 1`), which also gives the NIS, the state becomes `x + K(z - h(x))` and the covariance the Joseph form `(I-KH)P(I-KH)' + KRK'`, symmetrized.

A refused step leaves the state, the covariance, the innovation and the NIS bitwise unchanged, so the caller may retry with the next sample. The first three causes are checked before anything is computed; the fourth is checked on the computed result, which is then discarded. Each cause is an exact domain condition, not a tuning preference.

| Condition | Error | Why it is a separate cause |
|---|---|---|
| the carried state estimate is already non-finite | `ekf_update_error::non_finite_state` | The measurement Jacobian is evaluated **at** the carried state, so a poisoned state makes the linearization meaningless before the measurement is used at all |
| the carried covariance is already non-finite | `ekf_update_error::non_finite_covariance` | The covariance recursion is driven by the linearized dynamics and by `Q` and `R`, never by the measurement |
| the supplied measurement has a non-finite component | `ekf_update_error::non_finite_measurement` | The gain carries it into the state, which is the filter's carried memory, so one such sample destroys the estimate permanently |
| the updated state, covariance, innovation or NIS is non-finite although the carried estimate and the measurement were finite | `ekf_update_error::non_finite_result` | The step's own arithmetic failed: the measurement model or its Jacobian returned a non-finite value at the predicted state, a product overflowed, or the innovation covariance was zero with one output |

`predict` is deliberately not fallible. Its input is a command the caller already owns and the plant already took, so refusing it would leave the filter with no propagation for a step that happened. A prediction that poisons the carried estimate is reported by [`health`](#health) instead, which the next `update` latches.

### state

```cpp
const state_vector_t& state() const;
```

### covariance

```cpp
const cov_matrix_t& covariance() const;
```

### innovation

```cpp
const output_vector_t& innovation() const;
```

### nis

```cpp
Scalar nis() const;
```

Returns the normalized innovation squared of the last committed update, `innovation' S^-1 innovation` with `S = HPH' + R` formed from the predicted covariance and solved with the factorization the gain used. For a consistent filter on a mildly nonlinear model it is approximately chi-square distributed with `NY` degrees of freedom. It is zero before the first update.

### health

```cpp
ekf_health health() const;
```

Returns the persistent state-health status, one of `ekf_health::ok` or `ekf_health::non_finite_estimate`. It answers a question a per-call result cannot, because the question outlives the call: whether the carried estimate is still degraded from a step several samples ago. The status starts at `ok` and latches to `non_finite_estimate` when an `update` is refused with `non_finite_state` or `non_finite_covariance`, which is how a poisoned `predict`, or a dynamics model or Jacobian that returned a non-finite value, becomes visible. Nothing clears it. An update refused with `non_finite_measurement` or `non_finite_result` does not set it, since neither leaves a non-finite estimate behind.

## Jacobian Dispatch

The EKF selects Jacobian computation at compile time via `if constexpr`:

```cpp
if constexpr (differentiable_dynamics<Dynamics, Scalar, NX, NU>)
    F = dynamics.jacobian_x(x, u);
else
    F = numerical_jacobian_x(dynamics, x, u, numerical_eps);
```

To provide analytical Jacobians, give the dynamics callable both `jacobian_x(x, u)` (returning `Matrix<Scalar, NX, NX>`) and `jacobian_u(x, u)` (returning `Matrix<Scalar, NX, NU>`), and the measurement callable `jacobian(x)` (returning `Matrix<Scalar, NY, NX>`). The concept requires `jacobian_u` although the EKF calls only `jacobian_x`; a dynamics model without it falls back to central differences. The concepts are in `ctrlpp/model/differentiable_dynamics.h` and `ctrlpp/model/differentiable_measurement.h`; the analytical and numerical paths can be chosen independently for the two models.

## Usage Example

```cpp
// Usage: ./program | gnuplot -p -e "set datafile separator ','; plot '-' using 1:2 with lines title 'true', '' using 1:3 with lines title 'estimate'"

#include <ctrlpp/estimation/ekf.h>

#include <Eigen/Dense>

#include <cmath>
#include <iostream>
#include <random>

int main()
{
    using Scalar = double;
    constexpr std::size_t NX = 2, NU = 1, NY = 1;
    constexpr Scalar dt = 0.01;

    // Simple pendulum: x = [theta, omega]
    auto dynamics = [dt](const ctrlpp::Vector<Scalar, NX>& x,
                         const ctrlpp::Vector<Scalar, NU>& u) -> ctrlpp::Vector<Scalar, NX> {
        ctrlpp::Vector<Scalar, NX> xn;
        xn(0) = x(0) + dt * x(1);
        xn(1) = x(1) + dt * (-9.81 * std::sin(x(0)) + u(0));
        return xn;
    };

    auto measurement = [](const ctrlpp::Vector<Scalar, NX>& x) -> ctrlpp::Vector<Scalar, NY> {
        ctrlpp::Vector<Scalar, NY> z;
        z(0) = x(0);  // observe angle
        return z;
    };

    ctrlpp::ekf_config<Scalar, NX, NU, NY> cfg{
        .Q = (Eigen::Matrix2d() << 0.001, 0.0, 0.0, 0.01).finished(),
        .R = (Eigen::Matrix<Scalar, 1, 1>() << 0.1).finished()
    };

    using filter_t = ctrlpp::ekf<Scalar, NX, NU, NY, decltype(dynamics), decltype(measurement)>;
    auto created = filter_t::create(dynamics, measurement, cfg);
    if(!created)
    {
        std::cerr << "invalid EKF configuration\n";
        return 1;
    }
    auto& filter = *created;

    std::mt19937 rng(42);
    std::normal_distribution<> noise(0.0, std::sqrt(0.1));

    ctrlpp::Vector<Scalar, NX> x_true;
    x_true << 0.5, 0.0;

    for (int k = 0; k < 500; ++k) {
        ctrlpp::Vector<Scalar, NU> u = ctrlpp::Vector<Scalar, NU>::Zero();
        x_true = dynamics(x_true, u);

        ctrlpp::Vector<Scalar, NY> z;
        z(0) = x_true(0) + noise(rng);

        filter.predict(u);
        if(!filter.update(z))
        {
            std::cerr << "EKF rejected the measurement at step " << k << "\n";
            return 1;
        }

        auto est = filter.state();
        std::cout << k * dt << "," << x_true(0) << "," << est(0) << "\n";
    }
}
```

## See Also

- [ukf](ukf.md)<br/> sigma-point alternative avoiding explicit Jacobians
- [kalman](kalman.md)<br/> linear Kalman filter for LTI systems
- [observer-policy](observer-policy.md)<br/> concept satisfied by this type
- [background/ekf](../../background/ekf.md)<br/> EKF derivation and limitations
- [guides/estimation/observer-controller](../../guides/estimation/observer-controller.md)<br/> composing observers with controllers
