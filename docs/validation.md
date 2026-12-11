# Validation Status

How each ctrlpp component is tested and what level of independent validation
it has received.

## Validation levels

| Level | Label | Meaning |
|-------|-------|---------|
| 1 | Unit tested | Catch2 unit tests, property tests, or fuzz targets |
| 2 | Cross-validated | Output compared against an independent reference implementation (GNU Octave toolbox) |
| 3 | Simulated system | Validated in a closed-loop simulation with realistic plant dynamics |
| 4 | Physical system | Validated on real hardware |

Higher levels imply all lower levels.  Every component in ctrlpp has at least
level 1 coverage.

## Cross-validation against GNU Octave

The `validation/` directory registers 21 test cases that run identical
scenarios in both ctrlpp (C++20) and GNU Octave, then compare outputs
column-by-column.  The comparison uses a combined tolerance criterion: pass iff
`|ref - cand| <= atol + rtol * |ref|` for every element (default
`atol = 1e-10`, `rtol = 1e-8`).

A case may override that pair with a `tolerance.cfg` in its directory under
`validation/cases/`, sourced as shell.  `atol` and `rtol` replace the case-wide
pair, and `atol_<column>` and `rtol_<column>` replace it for the single column
whose CSV header is `<column>`; every column without an override keeps the
case-wide pair.  An override naming no column, or holding anything but a finite
non-negative number, stops the comparison with an error.  The comparator prints
each overridden column's bound beside its PASS or FAIL line, and the case's
report lists the bound that judged every column.

Three cases ship a `tolerance.cfg` today: `lqr_closed_loop_settling`,
`n4sid_ident` and `n4sid_ident_noisy`.  The per-column values of
`lqr_closed_loop_settling` are derived, not fitted.  The two gain columns take
ctrlpp's counted Riccati gain bound, 4.27e-11 per entry.  The final-state columns take
the closed-loop trajectory bound evaluated at double precision over the case's
201 steps: 1.54e-13 per state entry, and 2.18e-13 on the final norm.  Every
column also carries the rounding of printing both arms at 16 significant digits
and reading them back.  The bound charges ctrlpp's arm only; the operation count
of Octave's `dare()` is not counted, so it is not a bound on the pair.
`examples/embedded/shared/generate_golden.cpp` prints the values.

A `tolerance.cfg` can also set `scale_blocks`, a list of column-name prefixes.
The columns under a listed prefix are grouped into blocks by their name up to
the last `_`, so `markov_3_12` belongs to the block `markov_3`, and the relative
error and the digits of every column in a block are taken against the block's
largest reference magnitude rather than against the column's own reference
value.  An entry that is structurally zero comes out of the reference at
rounding level, at a size that depends on its linear-algebra build, and an
error relative to that entry would read as no agreement at all.  The setting
changes only the reported figures: the verdict still applies the
`atol + rtol * |ref|` bound to every entry, and the report states which
prefixes are block-scaled.  `n4sid_ident` sets `scale_blocks="markov"` and
`n4sid_ident_noisy` sets `scale_blocks="markov noise_markov"`, so the digits of
both `n4sid` rows below are block-scaled figures.

A column whose header starts with `info_` is compared and reported, marked
INFO, but never enters the verdict or the published figures.

The reference scripts collectively require four Octave packages: **control**,
**signal**, **splines**, and **quaternion**.  `control` is loaded by 17 cases,
`signal` by 2, and `splines` and `quaternion` by 1 each; one case
(`fir_filter`) loads no package at all.

Separately from the cases, `validation/oracles/` holds two external oracles that
are not cross-validation cases. `linear_kalman/` is a pair of mutually
independent Octave and Python implementations of the linear Kalman recursion, the
oracle for the golden state an EKF unit test asserts against. `chebyshev1/` is a
Python script that evaluates the Chebyshev Type I low-pass design at 60
significant digits, the reference for the two Chebyshev precision cases in
`tests/unit/dsp_hardening_test.cpp`.

Run the suite:

```bash
cd validation && CTRLPP_VALIDATE_JOBS=6 ./validate.sh
```

`CTRLPP_VALIDATE_JOBS` sets the build parallelism (default 2),
`CTRLPP_VALIDATE_GENERATOR` sets the CMake generator (default `Unix Makefiles`),
and `CTRLPP_VALIDATE_OCTAVE` selects the interpreter to invoke (default
`octave`).  Every case is registered as a test, so a case whose executable was
never built fails the run rather than being reported as skipped.

A case can be waived by placing a `waiver.cfg` in its directory under
`validation/cases/`, holding `WAIVER_REASON` and `WAIVER_DATE`.  Both keys are
mandatory; a missing or empty one stops the configure and names the case.  A
waived case is registered as a disabled test, so it does not run and does not
fail the suite, but it keeps its row in the table below with its reason
reproduced verbatim.  No case is waived today.

`tools/validation_results.py --gate` fails a run in which any case failed, or
did not run without a waiver, or is a disabled case carrying no waiver file; the
test runner alone lets the last two cost nothing.
`tools/validation_results.py --check docs/validation.md` fails when the table
below no longer matches the run, and prints the difference.

The results below come from the pinned reference environment in continuous
integration rather than from a developer's host: GNU Octave 8.4.0 with Control
4.2.3, Signal 1.4.7, Splines 1.3.5 and Quaternion 2.4.2, against the library
built in Release on the `ubuntu-24.04` runner image.  All four reference
packages are present there, so every registered case runs.

The reference environment itself is described by two files.
`validation/octave-packages.sha256` holds the content hash of each of the four
reference package tarballs, and the continuous-integration workflow verifies
every tarball against it before installing any of them, asserts the
interpreter's version at start, and then runs this suite and the freshness
comparison above.  To reproduce that environment locally, download the four
tarballs at the versions the workflow names, check them with
`sha256sum -c validation/octave-packages.sha256`, and install them with `control`
first, because `signal` declares a dependency on it.

The two numerical paths that depend on the runner's CPU are pinned as well,
since the hosted runners do not share one CPU model.  The workflow selects the
netlib reference BLAS and LAPACK in place of the image's OpenBLAS, which picks
its kernels for the CPU at run time, and asserts that the interpreter loads
them.  It also masks the AVX2, FMA and FMA4 features from glibc, so the library
under test and the interpreter both use glibc's baseline variants of `exp`,
`log`, `sin`, `cos`, `atan2` and `pow` rather than the FMA variants, which
return a result one unit in the last place apart for some arguments.  To reproduce the run locally, do the same: select the reference
BLAS and LAPACK and run the suite with
`GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-FMA4`.

That pinning is not a claim of hermetic reproduction.  The reference *packages*
are pinned by content hash, the interpreter's version is asserted and the
CPU-dependent paths above are fixed; the interpreter's build, the reference
BLAS and LAPACK builds, the compiler and the runner image are not pinned, so
reproducing a run from months ago is not achievable on this route.

### Results

The table below is generated from the run described above by
`tools/validation_results.py` and is regenerated with `--write` in a reviewed
commit.  The check mode compares the labels, the verdicts and the set and order
of the rows exactly, and the two figures within a band: 0.5 in the digits and a
factor of 10^0.5 in the error, either way.  A figure that moves past the band
requires a regeneration, so a hand edit beyond it is a difference the check
mode reports rather than a correction.  "Digits" is the minimum digits of
agreement across the signals of a case, `-log10(max relative error)`, and "max
abs error" is the absolute error of that worst signal.  A row reading `n/a` is a
case that failed before it produced anything to compare.

<!-- results:begin: generated from a harness run; edit the harness, not this region -->
| Component | Octave function | Worst-case digits | Max abs error | Verdict |
|-----------|----------------|:-----------------:|:-------------:|:-------:|
| `dare` | `dare()` | 13.6 | 1.04e-12 | PASS |
| `care` | `care()` | 14.6 | 5.11e-15 | PASS |
| `lqr` (infinite horizon) | `dlqr()` | 10.6 | 6.88e-15 | PASS |
| `lqr` (finite horizon) | backward Riccati | 12.5 | 7.99e-15 | PASS |
| `lqi` | `dlqr()` augmented | 2.8 | 5.00e-14 | PASS |
| `pid` (linear PI) | `lsim()` | 10.8 | 1.05e-14 | PASS |
| `place` | `place()` | 13.9 | 1.14e-15 | PASS |
| `lqr` (board closed loop) | `dare()`, gain for `u = -Kx` | 11.3 | 3.82e-17 | PASS |
| `discretize` (ZOH) | `c2d()` | 15.6 | 1.39e-17 | PASS |
| `analysis` (poles) | `pole()`, `ctrb()`, `obsv()` | 15.4 | 2.08e-17 | PASS |
| `tf2ss` / `ss2tf` | `tf2ss()`, `ss2tf()` | 15.0 | 1.11e-15 | PASS |
| `kalman_filter` | time-varying KF | 10.9 | 5.27e-15 | PASS |
| `luenberger_observer` | `place()` on dual | 13.1 | 4.61e-15 | PASS |
| `butterworth` (4th order) | `butter()`, `filter()` | 13.2 | 6.02e-14 | PASS |
| `fir` | `filter()` | 15.0 | 1.11e-15 | PASS |
| `cubic_spline` (natural) | `csape()`, `ppder()` | 12.5 | 1.11e-15 | PASS |
| `so3::exp` / `so3::log` | `rot2q()`, `q2rot()` | 15.5 | 1.11e-16 | PASS |
| `batch_arx` | `arx()` | 13.5 | 9.05e-15 | PASS |
| `moesp` (cross-algorithm) | `n4sid()` | 10.9 | 1.7e-13 | PASS |
| `n4sid` (noise-free) | `n4sid()` | 14.5 | 3.4e-16 | PASS |
| `n4sid` (noisy, MOESP weighting) | `n4sid()` | 2.2 | 5.4e-04 | PASS |
<!-- results:end -->

Census for that run: all 21 rows carry PASS, none carries FAIL, and none carries
WAIVED.  The three cases that depend on the `signal` and `splines` packages
(`tf2ss` / `ss2tf`, `butterworth`, and `cubic_spline`) run here because the
pinned environment installs those packages; the workflow asserts those three
verdicts by name rather than resting on the suite's exit status.

The `moesp` row is a **cross-algorithm** comparison.  Octave's `n4sid()` is a
different subspace identification algorithm than the routine under test, so the
row shows that two independent subspace methods recover the same input-output
behavior from the same record.  It is not a MOESP-specific reference, and it
does not validate any MOESP internal quantity.  The case identifies a
single-input single-output record; the multi-input multi-output path of `moesp`
is unit tested and has no row here.

The two `n4sid` rows identify a three-state, two-input, two-output system from
records of 2000 samples driven by pseudo-random inputs that both arms generate
identically, and compare the quantities that do not depend on the state basis:
the characteristic polynomial of `A` and the Markov parameters
`D, CB, ..., C A^5 B`.  The noise-free row uses ctrlpp's default N4SID
weighting.  The noisy row uses the MOESP weighting, because Octave's `n4sid()`,
which calls SLICOT, weights its singular value decomposition that way; it also
compares the noise Markov parameters `C A^k K` for `k` up to 4.  On the noisy
record the characteristic polynomial agrees to 14.9 digits and the noise Markov
parameters to 14.3, at the default tolerance.

The noisy row's 2.2 digits are the deterministic Markov parameters, and they are
limited by the noise, not by the arithmetic: the worst entry is `D(1,1)`, which
differs by 5.4e-4, measured against 0.0953, the largest entry of the reference's
`D`.  The two arms
estimate `B` and `D` by different least-squares problems on the same finite noisy
record, and each lies within its own estimation error of the truth, so these
entries are held to an absolute bound derived from that error rather than to
the default pair: `3 sqrt(2) sigma = 2.18e-2`, with `sigma = 5.15e-3` the largest
per-entry standard deviation of the MOESP-weighted estimate over 500
realizations of the record type.  The derivation is stated in the case's
`tolerance.cfg`.

The innovation covariance is compared for information only (its `info_Re`
columns).  ctrlpp's diagonal entries are 2.4 and 3.1 percent larger than the
reference's on this record, while the Kalman gain, through the noise Markov
parameters, agrees to rounding.  The difference depends on the record length
and the block-row count, and its source has not been identified.  The unit tests
check ctrlpp's innovation covariance against the true system instead: over a
Monte Carlo ensemble on a single-output test system it lies within three
standard errors of the true value under every weighting.  The N4SID and CVA
weightings on noisy records are covered by those Monte Carlo tests and the
textbook examples, not by a row here.

The `batch_arx` row exercises the fallible entry point: `batch_arx` returns
`ctrlpp::expected<arx_result<...>, ctrlpp::sysid_error>`, and the case treats a
rejected record as a case failure rather than emitting an empty comparison file.

### What this page does and does not claim

What the run establishes is that all twenty-one cases agree with their Octave
references to the digits shown, in the environment named above.  It does not
establish that those digits reproduce elsewhere: the interpreter's build, the
linear-algebra builds, the compiler and the runner image are all unpinned.  The
freshness check that guards this table holds each figure to the band stated
above, so a run in a different environment that moves a figure past the band
will fail it until the region is regenerated in a reviewed commit.  The
cross-algorithm rows are floored to one decimal in the digits and carry a
two-significant-digit error.  The harness fixes the cache sizes from which
Eigen sizes its matrix-product blocking, so a case's results do not depend on
the runner's CPU.  The table is the published record of one run, not a standing
claim about every environment.

## Full component matrix

| Component | Level | Notes |
|-----------|:-----:|-------|
| **Control** | | |
| `pid` (linear core) | 2 | Cross-validated against Octave `lsim()` (backward Euler PI) |
| `pid` policies (saturation, anti-windup, rate limiting, gain scheduling) | 1 | Nonlinear; Octave `pid()` is linear-only |
| `pid_performance` | 1 | IAE/ISE/ITAE metrics |
| `lqr` (infinite horizon) | 2 | Cross-validated against Octave `dlqr()` |
| `lqr` (finite horizon) | 2 | Cross-validated against Octave backward Riccati |
| `lqr` on the board closed loop | 2 | Cross-validated against Octave `dare()`, with the gain for `u = -Kx` written out and the loop iterated in Octave; the case builds the board legs' own kernel, so the cell the boards diff against their host-double golden is the cell compared here |
| `lqi` | 2 | Cross-validated against Octave `dlqr()` on augmented system |
| `dare` | 2 | Cross-validated against Octave `dare()` |
| `care` | 2 | Cross-validated against Octave `care()` |
| `place` | 2 | Cross-validated against Octave `place()` |
| `mrac` | 1 | No MRAC in any Octave package |
| `l1` | 1 | No L1 adaptive in any Octave package |
| **Estimation** | | |
| `kalman_filter` | 2 | Cross-validated against time-varying Kalman equations |
| `luenberger_observer` | 2 | Cross-validated against Octave `place()` on dual system |
| `ekf` | 1 | Nonlinear; no Octave equivalent |
| `ukf` | 1 | Nonlinear; no Octave equivalent |
| `particle_filter` | 1 | Stochastic; no Octave equivalent |
| `mekf` | 1 | SO(3) error-state; no Octave equivalent. Monte Carlo NEES validated |
| `manifold_ukf` | 1 | SO(3) manifold; no Octave equivalent. Unit tested; no Monte Carlo NEES ensemble covers it |
| `complementary_filter` | 1 | Mahony filter; no Octave equivalent |
| **Model** | | |
| `discretize` (ZOH) | 2 | Cross-validated against Octave `c2d()` |
| `state_space` | 2 | Implicitly validated via all state-space cross-validation cases |
| `transfer_function` | 2 | Cross-validated via `tf2ss` / `ss2tf` round-trip; same case |
| `analysis` (poles, stability, controllability, observability) | 2 | Cross-validated against Octave `pole()`, `ctrb()`, `obsv()` |
| `conversion` (`tf2ss`, `ss2tf`) | 2 | Cross-validated against Octave `tf2ss()`, `ss2tf()`; the case needs the `signal` package |
| `propagate` | 2 | Implicitly validated via LQR and Kalman time-series cases |
| **MPC / MHE** | | |
| `mpc` | 1 | Optimization-based; requires solver integration |
| `nmpc` | 1 | Optimization-based; requires solver integration |
| `mhe` | 1 | Optimization-based estimation |
| `nmhe` | 1 | Optimization-based estimation |
| `terminal_ingredients` / `compute_output_admissible_set` | 1 | Terminal cost and constraint sets; unit and property tested |
| **Signal Processing** | | |
| `butterworth` (cascaded biquad) | 2 | Cross-validated against Octave `butter()` + `filter()`; the case needs the `signal` package |
| `make_chebyshev1` (cascaded biquad) | 1 | Unit tested against the exact design `validation/oracles/chebyshev1/` prints; not compared against Octave |
| `fir` | 2 | Cross-validated against Octave `filter()` |
| `biquad` (low-pass, notch, dirty derivative) | 1 | RBJ cookbook coefficients; no direct Octave equivalent |
| `vector_biquad` | 1 | Multi-channel wrapper over biquad |
| **System Identification** | | |
| `batch_arx` | 2 | Cross-validated against Octave `arx()`; returns `expected<arx_result<...>, sysid_error>` and the case fails on a rejected record |
| `moesp` | 2 | Cross-algorithm comparison against Octave `n4sid()`, a different subspace method, on a single-input single-output record; agreement is on input-output behavior, not on MOESP internals. The multi-input multi-output path is unit tested only |
| `n4sid` | 2 | Cross-validated against Octave `n4sid()` on two-input two-output records: noise-free with the default N4SID weighting, noisy with the MOESP weighting. The noisy row holds the deterministic Markov parameters to a bound derived from their estimation error and reports the innovation covariance for information only |
| `rls` | 1 | No RLS in any Octave package |
| `recursive_arx` | 1 | No recursive ARX in any Octave package |
| `compute_fit_metrics` | 1 | NRMSE and VAF of a prediction; unit tested |
| **Lie Groups** | | |
| `so3` (exp, log, quaternion) | 2 | Cross-validated against Octave quaternion package |
| **Trajectory** | | |
| `cubic_spline` (natural) | 2 | Cross-validated against Octave `csape()` + `ppder()`; the case needs the `splines` package |
| `cubic_path` / `cubic_trajectory` | 1 | Polynomial evaluation; unit tested |
| `quintic_path` / `quintic_trajectory` | 1 | Polynomial evaluation; unit tested |
| `septic_path` / `septic_trajectory` | 1 | Polynomial evaluation; unit tested |
| `harmonic_path` / `cycloidal_path` | 1 | Trigonometric primitives; unit tested |
| `trapezoidal_trajectory` | 1 | Velocity profile; no Octave equivalent |
| `double_s_trajectory` | 1 | 7-segment S-curve; no Octave equivalent |
| `modified_sin_trajectory` / `modified_trap_trajectory` | 1 | Specialized profiles; no Octave equivalent |
| `bspline_trajectory` | 1 | B-spline evaluation; unit tested |
| `piecewise_path` / `piecewise_trajectory` | 1 | Segment sequencing; unit tested |
| `smoothing_spline` | 1 | Regularized spline; unit tested |
| `online_planner_2nd` / `online_planner_3rd` | 1 | Real-time planners; unit tested |
| `rescale_to` / `synchronize` | 1 | Trajectory time scaling; unit tested. `rescale_to` returns `expected<void, trajectory_error>` and `synchronize` returns the same over a variadic pack or a `std::span<Profile>`, rejecting all-or-nothing with nothing mutated |
