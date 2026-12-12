# kalman_filter

Linear discrete-time Kalman filter with a Joseph-form covariance update. It operates on the `A`, `B` and `C` matrices of a `discrete_state_space` model and gives the minimum-variance estimate for a linear plant with white Gaussian process and measurement noise. The Joseph form keeps the updated covariance positive semidefinite for any gain, and the filter symmetrizes it after every update.

## Header and Alias

| Form | Header |
|------|--------|
| `ctrlpp::kalman_filter<Scalar, NX, NU, NY>` | `#include <ctrlpp/estimation/kalman.h>` |
| `ctrlpp::kalman_filter<Scalar, NX, NU, NY>` | `#include <ctrlpp/kalman.h>` (convenience) |
| `ctrlpp::kalman_config`, `ctrlpp::kalman_update_error`, `ctrlpp::kalman_health` | `#include <ctrlpp/estimation/kalman_types.h>` (included by `kalman.h`) |

## Template Parameters

| Parameter | Constraint | Description |
|-----------|------------|-------------|
| `Scalar` | `ctrlpp_floating_scalar` | Floating-point type (e.g. `double`, `float`) |
| `NX` | `std::size_t` | State dimension |
| `NU` | `std::size_t` | Input dimension |
| `NY` | `std::size_t` | Measurement dimension |

## Type Aliases

```cpp
using state_vector_t    = Eigen::Matrix<Scalar, nx, 1>;
using input_vector_t    = Eigen::Matrix<Scalar, nu, 1>;
using output_vector_t   = Eigen::Matrix<Scalar, ny, 1>;
using cov_matrix_t      = Eigen::Matrix<Scalar, nx, nx>;
using meas_cov_matrix_t = Eigen::Matrix<Scalar, ny, ny>;
using system_t          = discrete_state_space<Scalar, NX, NU, NY>;
```

## Config (`kalman_config`)

| Field | Type | Default | Description |
|-------|------|---------|-------------|
| `Q` | `Matrix<Scalar, NX, NX>` | Identity | Process noise covariance |
| `R` | `Matrix<Scalar, NY, NY>` | Identity | Measurement noise covariance |
| `x0` | `Vector<Scalar, NX>` | Zero | Initial state estimate |
| `P0` | `Matrix<Scalar, NX, NX>` | Identity | Initial error covariance |

## Construction

```cpp
static ctrlpp::expected<kalman_filter, filter_error> create(system_t sys, kalman_config<Scalar, NX, NU, NY> config);
```

`create` is the only construction path; there is no public constructor. It
builds the filter from a discrete state-space model and a configuration; the
model is not validated. `kalman_config` is an aggregate with the defaults above,
so a caller designated-initializes only the fields it overrides.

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

As a static member of a class template it requires explicit template arguments:

```cpp
auto filter = ctrlpp::kalman_filter<double, NX, NU, NY>::create(sys, cfg);
if(!filter)
    return filter.error();
```

## Methods

### predict

```cpp
void predict(const input_vector_t& u);
```

Propagates state and covariance one step forward: x = Ax + Bu, P = APA' + Q, symmetrized. It also stores the covariance it started from, which [`is_steady_state`](#is_steady_state) compares against.

### update

```cpp
ctrlpp::expected<void, kalman_update_error> update(const output_vector_t& z);
```

Incorporates a measurement. The innovation is `z - Cx` (the feedthrough `D` is not used), `S = CPC' + R`, and the gain `K = PC'S^-1` is solved with a column-pivoting QR factorization of `S'` (a division when `NY = 1`). The same factorization gives the NIS. The state becomes `x + K(z - Cx)` and the covariance the Joseph form `(I-KC)P(I-KC)' + KRK'`, symmetrized. The innovation and the NIS are stored.

A refused step leaves the state, the covariance, the innovation and the NIS bitwise unchanged, so the caller may retry with the next sample. The first three causes are checked before anything is computed; the fourth is checked on the computed result, which is then discarded. Each cause is an exact domain condition, not a tuning preference: a non-finite operand makes every downstream product non-finite, so no estimate can be formed at all.

| Condition | Error | Why it is a separate cause |
|---|---|---|
| the carried state estimate is already non-finite | `kalman_update_error::non_finite_state` | The fault is upstream of the measurement, so it is reported ahead of it: a caller told the measurement is bad would replace a working sensor while the real fault sits in the prediction that poisoned the state |
| the carried covariance is already non-finite | `kalman_update_error::non_finite_covariance` | The covariance recursion is driven by the model and by `Q` and `R`, never by the measurement, so the caller fixes a different input |
| the supplied measurement has a non-finite component | `kalman_update_error::non_finite_measurement` | The gain carries it into the state, which is the filter's carried memory, so one such sample destroys the estimate permanently |
| the updated state, covariance, innovation or NIS is non-finite although the carried estimate and the measurement were finite | `kalman_update_error::non_finite_result` | The step's own arithmetic overflowed or divided by zero, as a model replaced through `set_model` with a non-finite `C` does, or a zero innovation covariance with one output (a point-mass `P0` with `R = 0`); the fault is in the model or the noise, not in the carried estimate or the sample |

`predict` is deliberately not fallible. Its input is a command the caller already owns and the plant already took, so refusing it would leave the filter with no propagation for a step that happened. A prediction that poisons the carried estimate is reported by [`health`](#health) instead, which the next `update` latches.

### state

```cpp
const state_vector_t& state() const;
```

Returns the current state estimate.

### covariance

```cpp
const cov_matrix_t& covariance() const;
```

Returns the current error covariance.

### innovation

```cpp
const output_vector_t& innovation() const;
```

Returns the innovation `z - Cx` of the last committed update, formed with the predicted state; zero before the first one.

### nis

```cpp
Scalar nis() const;
```

Returns the normalized innovation squared of the last committed update, `innovation' S^-1 innovation` with `S = CPC' + R` formed from the predicted covariance and solved with the factorization the gain used. It is chi-square distributed with `NY` degrees of freedom when the model and the noise covariances are right. It is zero before the first update.

### health

```cpp
kalman_health health() const;
```

Returns the persistent state-health status, one of `kalman_health::ok` or `kalman_health::non_finite_estimate`. It answers a question a per-call result cannot, because the question outlives the call: whether the carried estimate is still degraded from a step several samples ago. The status starts at `ok` and latches to `non_finite_estimate` when an `update` is refused with `non_finite_state` or `non_finite_covariance`, which is how a poisoned `predict` becomes visible. Nothing clears it: neither `reset_covariance` nor `set_noise` nor `set_model` resets it. An update refused with `non_finite_measurement` or `non_finite_result` does not set it, since neither leaves a non-finite estimate behind.

### is_steady_state

```cpp
bool is_steady_state(Scalar tol = Scalar{1e-10}) const;
```

Returns true when `||P - P_prev|| / ||P|| < tol` in the Frobenius norm, where `P_prev` is the covariance the last `predict` started from, or when `||P||` is below machine epsilon. Called after an update, it compares two successive posterior covariances.

### reset_covariance

```cpp
ctrlpp::expected<void, filter_error> reset_covariance(cov_matrix_t P0);
```

Resets the covariance to a new initial value. A `P0` that `create` would refuse
is refused with the same enumerator (`non_finite_initial_covariance`,
`asymmetric_initial_covariance` or `indefinite_initial_covariance`) before
anything is assigned, so a refused call leaves the filter unchanged. `P0` is
taken by value: a drift-asymmetric `P0` is assigned as its symmetrized copy
([Rounding drift is accepted, structure is refused](../../guides/patterns/numerical-behavior.md#rounding-drift-is-accepted-structure-is-refused)),
and the caller's matrix is not modified.

### set_model

```cpp
void set_model(system_t sys);
```

Replaces the state-space model (for adaptive or switched systems). The model is not validated; a non-finite entry surfaces as `non_finite_result` or, through `predict`, as `non_finite_state`.

### set_noise

```cpp
ctrlpp::expected<void, filter_error> set_noise(cov_matrix_t Q, meas_cov_matrix_t R);
```

Updates the process and measurement noise covariances. `Q` and then `R` are
checked as `create` checks them, and both are validated before either is
assigned: a refused call replaces neither, and the filter continues with the
noise it had. A drift-asymmetric matrix is assigned as its symmetrized copy.

## Usage Example

```cpp
// Usage: ./program | gnuplot -p -e "set datafile separator ','; plot '-' using 1:2 with lines title 'true', '' using 1:3 with lines title 'estimate'"

#include <ctrlpp/estimation/kalman.h>
#include <ctrlpp/model/state_space.h>

#include <Eigen/Dense>

#include <iostream>
#include <random>

int main()
{
    using Scalar = double;
    constexpr std::size_t NX = 2, NU = 1, NY = 1;

    // Constant-velocity model: x = [position, velocity]
    ctrlpp::discrete_state_space<Scalar, NX, NU, NY> sys{};
    double dt = 0.1;
    sys.A << 1.0, dt, 0.0, 1.0;
    sys.B << 0.5 * dt * dt, dt;
    sys.C << 1.0, 0.0;
    sys.D << 0.0;

    ctrlpp::kalman_config<Scalar, NX, NU, NY> cfg{
        .Q = (Eigen::Matrix2d() << 0.01, 0.0, 0.0, 0.1).finished(),
        .R = (Eigen::Matrix<Scalar, 1, 1>() << 1.0).finished(),
        .P0 = Eigen::Matrix2d::Identity() * 10.0
    };

    auto created = ctrlpp::kalman_filter<Scalar, NX, NU, NY>::create(sys, cfg);
    if(!created)
    {
        std::cerr << "invalid Kalman filter configuration\n";
        return 1;
    }
    auto& kf = *created;

    std::mt19937 rng(42);
    std::normal_distribution<> noise(0.0, 1.0);

    Eigen::Vector2d x_true;
    x_true << 0.0, 1.0;  // start at origin, moving at 1 m/s

    for (int k = 0; k < 50; ++k) {
        Eigen::Matrix<Scalar, 1, 1> u = Eigen::Matrix<Scalar, 1, 1>::Zero();
        x_true = sys.A * x_true + sys.B * u;
        Eigen::Matrix<Scalar, 1, 1> z;
        z << x_true(0) + noise(rng);

        kf.predict(u);
        if(!kf.update(z))
        {
            std::cerr << "Kalman filter rejected the measurement at step " << k << "\n";
            return 1;
        }

        auto est = kf.state();
        std::cout << k * dt << "," << x_true(0) << "," << est(0) << "\n";
    }
}
```

## Limitations

### The feedthrough matrix is not used

The predicted measurement is `Cx`. `update` takes no input, so the `D` of the `discrete_state_space` model never enters it, and a plant whose output depends directly on its input (`D != 0`) is filtered as if `D` were zero. A caller with such a plant subtracts `Du` from the measurement before passing it to `update`.

## See Also

- [luenberger](luenberger.md)<br/> fixed-gain observer alternative
- [ekf](ekf.md)<br/> nonlinear extension via linearization
- [observer-policy](observer-policy.md)<br/> concept satisfied by this type
- [guides/intro/your-first-estimator](../../guides/intro/your-first-estimator.md)<br/> introductory Kalman filter tutorial
- [guides/estimation/observer-controller](../../guides/estimation/observer-controller.md)<br/> composing observers with controllers
- [background/kalman](../../background/kalman.md)<br/> mathematical derivation
