# Size exceptions

Files are held to about one hundred lines and two hundred at most, counting every line. Functions are
held to five to fifteen lines and twenty-five at most. This file is the only register of the units
sanctioned to stay over those ceilings, each with its reason, and two checkers enforce it.

A row belongs here only when decomposing the unit was measured to make the code slower or worse. The
first answer to an over-limit unit is to decompose it. There is no in-code marker and no other list.

## What the checker enforces

`scripts/check_file_size.py` measures the file lengths, and the lengths of CMake functions and macros.
It fails on:

- an over-limit unit that is not registered;
- a stale row, whose unit is at or under the ceiling or no longer exists;
- growth: a registered unit past its recorded count plus ten percent;
- an inflated row, which records more lines than its unit has and must be re-recorded down;
- a malformed register.

Each failure has its own exit code and message, because each has a different fix. A malformed row is
a failure, not a skip. There are no silent exceptions.

A C++ function's length is the line count clang-tidy's `readability-function-size` check reports: the
body from its opening brace to its closing brace, so the signature and the member initializer list
are not counted. `scripts/check_function_size.py` measures it over every tracked header and fails on
the same faults for functions. A CMake function or macro is measured from its `function(` or `macro(`
line to its `endfunction` or `endmacro` line, by the same span convention.

## Scope

The checkers measure every file under `lib/` that is tracked in version control and has a C++
extension, and every tracked CMake file (`CMakeLists.txt`, `*.cmake`, `*.cmake.in`) outside `tests/`,
`examples/` and `benchmarks/`. In those three trees the sizes are guidelines and are not measured.
Untracked files are invisible to the checkers, since the file list comes from `git ls-files`.

## Reasons

An exception is admitted only when decomposing the unit is measured to cost something: stack use,
instruction count or wall time that rises, or numerical output that gets less accurate, measured against
a reference. Output that moves within rounding and is as accurate as before is not a cost. The reason
states that measured cost itself, in words and numbers, and names what splitting the unit would harm.
Readability, or line-by-line comparability with a reference implementation, is not a reason.

A reason that only says the unit is large, or cohesive, is rejected. A reason that restates the line
count is rejected, because the count has its own column. A reason that promises a future split is
rejected too: this file registers decisions already taken, not work outstanding. A reason holds the
measurement itself and never points at another document for it.

Each row records the unit's length when it was registered. A registered unit may grow to that count
plus ten percent, rounded up, before the checker fails. When a change exceeds that, re-record the
count deliberately or decompose the unit.

## Files

| Path | Lines at registration | Why |
| --- | --- | --- |
| lib/ctrlpp/include/ctrlpp/control/pid.h | 630 | Decomposing the controller into input-filter, derivative, integrator, output-stage and cycle-state components raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of one compute from 171.3 to 172.3 (+0.58 %) and its warm wall time from 8.80 to 9.24 ns (+4.95 %), with run-to-run ranges of 8.79 to 8.82 and 9.01 to 9.27 ns. |
| lib/ctrlpp/include/ctrlpp/detail/riccati_solution.h | 303 | Decomposing the forward-error estimate, the sign-function CARE solve and the CARE postconditions into helpers raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of all 60 measured DARE cases: the forward-error estimate at NX = 2 from 2,961 to 3,077 (+3.9 %) and the acceptance check at NX = 2 by 116 (+2.53 %), whose warm wall times rise from 305.0 to 331.4 ns (+8.65 %) and by 6.03 %. |
| lib/ctrlpp/include/ctrlpp/detail/schur_reorder.h | 470 | Decomposing the reordering, the 2x2 standardization and the block swaps into helpers raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of every DARE solve that reorders: solve and acceptance at NX = 8 rise from 1,082,147 to 1,089,445 (+0.67 %) and at NX = 6 by 3,314 (+0.65 %), 32 of 60 measured DARE cases grow, and the warm wall time of seven of them rises by 0.47 to 1.51 % beyond the run-to-run spread. The Schur and balanced-Schur CARE solves at NX = 24 rise by 323,306 (+2.43 %). |
| lib/ctrlpp/include/ctrlpp/estimation/ukf.h | 327 | Moving the storage and the step members into a private base class raises the warm wall time of one predict from 133.67 to 137.40 ns (+2.79 %), beyond the run-to-run spread, with GCC 16 at -O3 on x86-64, and the instructions construction retires under callgrind by 30. Decomposing the filter by moving its predict and update algebra into detail function templates, declared inline and taking the state by reference, raises the worst-path stack of every measured update. The double filter with four states and two outputs rises from 3416 to 3880 bytes on Cortex-M7 at -O2 and from 4976 to 5136 bytes on the ESP32 (Xtensa, -Os), and the float one from 4920 to 5176 bytes on the host at -O3. Keeping the measurement step inside the update and carrying its rollback state in one struct still raises the double update from 3416 to 3792 bytes on Cortex-M7 at -O2 and the float one from 4920 to 5224 bytes on the host: GCC keeps the free gain function out of line where it inlines the member, which alone adds 312 bytes on Cortex-M7 at -O2, and the struct adds 56 bytes to the update frame. |

## Functions

| Path | Function | Lines at registration | Why |
| --- | --- | --- | --- |
| lib/ctrlpp/include/ctrlpp/control/mrac.h | evaluate | 27 | Every decomposition that brings it within the function ceiling raises the worst-path stack of one call. With the parameter update in its own helper, which GCC keeps out of line, the double, two-state dead-zone controller rises from 296 to 400 bytes on Cortex-M7 at -O3 and from 672 to 928 bytes on the ESP32 (Xtensa, -Os), and the e-modification controller from 528 to 608 bytes on Cortex-M7 at -O2. With one leakage factor shared by the sigma- and e-modification updates instead, the e-modification controller rises from 304 to 320 bytes on the host. Forming the command after the update, which the remaining lines would need, raises the single-state controller from 200 to 208 bytes on Cortex-M7 at -Os. Splitting off only the dead-zone gate and the finiteness check and commit leaves every measured root unchanged. |
| lib/ctrlpp/include/ctrlpp/detail/care_postconditions.h | care_solution_satisfies_postconditions | 47 | Decomposing the residual bound and the closed-loop spectrum test into helpers, measured together with the sign-function solve and the forward-error estimate, raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of every continuous Riccati acceptance, the sign-function CARE solve by 81,813 at NX = 24 (+1.22 %) and the DARE acceptance check at NX = 2 by 116 (+2.53 %). |
| lib/ctrlpp/include/ctrlpp/detail/care_sign_function.h | care_solve_via_sign_function | 107 | Decomposing the sign-function solve, measured together with the forward-error estimate and the postconditions it shares its helpers with, raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of the sign-function CARE solve by 48,500 at NX = 20 (+1.12 %), 81,813 at NX = 24 (+1.22 %) and 124,273 at NX = 30 (+1.02 %). |
| lib/ctrlpp/include/ctrlpp/detail/riccati_solution.h | estimate_riccati_forward_error | 92 | Decomposing the forward-error estimate, the sign-function CARE solve and the CARE postconditions into helpers raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of all 60 measured DARE cases: the forward-error estimate at NX = 2 from 2,961 to 3,077 (+3.9 %) and the acceptance check at NX = 2 by 116 (+2.53 %), whose warm wall times rise from 305.0 to 331.4 ns (+8.65 %) and by 6.03 %. |
| lib/ctrlpp/include/ctrlpp/detail/schur_reorder.h | reorder_real_schur | 84 | Decomposing the reordering, the 2x2 standardization and the block swaps into helpers raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of every DARE solve that reorders: solve and acceptance at NX = 8 rise from 1,082,147 to 1,089,445 (+0.67 %) and at NX = 6 by 3,314 (+0.65 %), 32 of 60 measured DARE cases grow, and the warm wall time of seven of them rises by 0.47 to 1.51 % beyond the run-to-run spread. The Schur and balanced-Schur CARE solves at NX = 24 rise by 323,306 (+2.43 %). |
| lib/ctrlpp/include/ctrlpp/detail/schur_reorder.h | standardize_2x2_block | 90 | Decomposing the reordering, the 2x2 standardization and the block swaps into helpers raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of every DARE solve that reorders: solve and acceptance at NX = 8 rise from 1,082,147 to 1,089,445 (+0.67 %) and at NX = 6 by 3,314 (+0.65 %), 32 of 60 measured DARE cases grow, and the warm wall time of seven of them rises by 0.47 to 1.51 % beyond the run-to-run spread. The Schur and balanced-Schur CARE solves at NX = 24 rise by 323,306 (+2.43 %). |
| lib/ctrlpp/include/ctrlpp/detail/schur_reorder.h | swap_real_schur_1x1 | 45 | Decomposing the reordering, the 2x2 standardization and the block swaps into helpers raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of every DARE solve that reorders: solve and acceptance at NX = 8 rise from 1,082,147 to 1,089,445 (+0.67 %) and at NX = 6 by 3,314 (+0.65 %), 32 of 60 measured DARE cases grow, and the warm wall time of seven of them rises by 0.47 to 1.51 % beyond the run-to-run spread. The Schur and balanced-Schur CARE solves at NX = 24 rise by 323,306 (+2.43 %). |
| lib/ctrlpp/include/ctrlpp/detail/schur_reorder.h | swap_real_schur_2x2_general | 132 | Decomposing the reordering, the 2x2 standardization and the block swaps into helpers raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of every DARE solve that reorders: solve and acceptance at NX = 8 rise from 1,082,147 to 1,089,445 (+0.67 %) and at NX = 6 by 3,314 (+0.65 %), 32 of 60 measured DARE cases grow, and the warm wall time of seven of them rises by 0.47 to 1.51 % beyond the run-to-run spread. The Schur and balanced-Schur CARE solves at NX = 24 rise by 323,306 (+2.43 %). |
| lib/ctrlpp/include/ctrlpp/estimation/detail/geodesic_mean.h | geodesic_mean_impl | 28 | Every split that brings it within the function ceiling raises the stack of the manifold UKF predict, which runs it every step. With the tangent-space average in its own function template, inline or not, the double predict with three outputs rises from 2292 to 2364 bytes on Cortex-M7 at -Os and from 2240 to 2304 bytes on the ESP32 (Xtensa, -Os), and the float one from 1216 to 1264 bytes on the ESP32; sharing the hemisphere flip with the covariance as well raises the float one to 1328 bytes. Writing the flip as one vector negation instead raises the function alone from 416 to 432 bytes on the host at -O3. |
| lib/ctrlpp/include/ctrlpp/estimation/mekf.h | update | 29 | Every split that brings it within the function ceiling raises the worst-path stack of one update. With the rollback of the saved attitude, bias, covariance, innovation and state in its own member, the double filter with three outputs rises from 3824 to 3872 bytes on Cortex-M7 at -O2 and from 4464 to 4496 bytes on the ESP32 (Xtensa, -Os), and the one with one output from 1792 to 1888 bytes on Cortex-M7 at -O3. With the measurement step from the innovation to the state refresh in its own member, the one-output filter rises from 2368 to 2576 bytes on the host at -O3 and from 2432 to 2552 bytes on Cortex-M7 at -O2. With the restore written as one tuple assignment, it rises from 1792 to 1880 bytes on Cortex-M7 at -O3. |
| lib/ctrlpp/include/ctrlpp/lie/so3.h | exp | 27 | Splitting the small-angle and the range-reduced branches into inline helpers raises the instructions retired under callgrind, GCC 16 at -O3 on x86-64 of one call from 220.3 to 222.3 (+0.91 % warm, +0.87 % on the first call); its wall time stays within the run-to-run spread. |
| lib/ctrlpp/include/ctrlpp/mpc/argmin_problem.h | constraint_jacobian | 42 | Every decomposition that brings it within the function ceiling raises the worst-path stack of one constraint-Jacobian evaluation, which argmin's SQP policies run every iteration. With the row gather in a free function template and the central-difference loop in a member, the dynamic bridge rises from 152 to 184 bytes on Cortex-M7 at -O2 and from 200 to 232 bytes on the host at -O3, and the bridge with seventeen variables and twelve constraint rows from 152 to 192 bytes on Cortex-M7 at -O2. With both in members, the dynamic bridge rises from 152 to 176 bytes on Cortex-M7 at -O2. With only the central-difference loop split off, in a member it rises from 200 to 248 bytes on Cortex-M7 at -Os and from 256 to 304 bytes on the ESP32 (Xtensa, -Os), and in a free function template to 336 bytes on the ESP32. |
| lib/ctrlpp/include/ctrlpp/mpc/detail/argmin_options.h | map_argmin_status | 26 | Every split that brings it within the function ceiling raises the worst-path stack of one solve, which maps argmin's status on every return. With the inexact and failed statuses in a second switch behind a default, the unconstrained L-BFGS-B solve rises from 17168 to 17184 bytes on the host at -O3, and the two-state NMHE update from 7936 to 7944 bytes on Cortex-M7 at -O3. |
| lib/ctrlpp/include/ctrlpp/mpc/detail/argmin_options.h | map_argmin_stop_criterion | 28 | Every split that brings it within the function ceiling raises the worst-path stack of one solve, which maps argmin's status on every return. With the limit and remaining stops in a second switch behind a default, the two-state NMHE update rises from 7936 to 7944 bytes on Cortex-M7 at -O3. Splitting both status mappings that way also raises the fixed-dimension predictive solve from 33408 to 33456 bytes on the host at -O3 and the SLSQP step from 8112 to 8160 bytes on the ESP32 (Xtensa, -Os). |
| lib/ctrlpp/include/ctrlpp/trajectory/modified_trap_trajectory.h | eval_first_half | 46 | Every split that brings it within the function ceiling raises the worst-path stack of one `evaluate`, which runs it for every sample. With each of its three phases in a private member taking the shared constants and writing position, velocity and acceleration through references, the double evaluate rises from 88 to 96 bytes on Cortex-M7 at -O3, because GCC saves one more floating-point register, and the float evaluate from 80 to 96 bytes on the host at -O3. Keeping the ramp-up inline, recomputing T/8 in each member, or reordering the data members still raises the Cortex-M7 -O3 double evaluate from 88 to 96 bytes. Members returning the three values raise the Cortex-M7 -O2 evaluates by 8 bytes and the ESP32 (Xtensa, -Os) float evaluate from 112 to 128. Calling the split once on the mirrored time raises the Cortex-M7 -O3 double evaluate to 104 bytes. |
| lib/ctrlpp/include/ctrlpp/trajectory/detail/trapezoidal_rescale.h | solve_rescale | 140 | Every split that brings it within the function ceiling raises the worst-path stack of one retiming, which `rescale_to` and `can_rescale_to` run for every axis a synchronization retimes. With the valley shape's decrement solve in its own member, the float retiming rises from 192 to 200 bytes on Cortex-M7 at -Os and from 272 to 288 bytes on the ESP32 (Xtensa, -Os), and the float `can_rescale_to` from 88 to 96 bytes on Cortex-M7 at -O3. With the request checks split from the shape solve, which GCC then keeps out of line, the double `can_rescale_to` rises from 112 to 224 bytes on the host at -O3 and from 160 to 224 bytes on Cortex-M7 at -O3. With the three boundary shapes behind one dispatching member, the float retiming rises from 272 to 320 bytes on the ESP32. |
