# Model Predictive Control

Model Predictive Control (MPC) is an optimization-based control strategy that
solves a finite-horizon optimal control problem at each time step, applies
only the first element of the optimal input sequence, and repeats at the next
step. This receding horizon approach handles state and input constraints
naturally and provides a systematic way to balance tracking performance
against control effort [1, Ch. 12, pp. 243--275].

MPC owes its wide adoption in the chemical process industry to the fact that
solving an optimization online for the measured state is practical where an
explicit control law is not [2, Sec. 7.1, p. 451]; vehicle and robotic motion
guidance are typical tracking applications [2, Sec. 2.8, p. 153].

## Receding Horizon Principle

At each time step $k$, MPC performs four operations
[1, Secs. 12.1--12.2, pp. 243--245]:

1. Measure (or estimate) the current state $x_k$
2. Solve an optimization problem over a horizon of $N$ steps
3. Apply only the first optimal input $u_0^\star$ to the plant
4. Advance to step $k + 1$ and repeat

This "receding horizon" strategy re-plans at every step, providing implicit
feedback and robustness to model mismatch and disturbances. The horizon
slides forward in time, always looking $N$ steps ahead from the current
state.

## Linear MPC Formulation

For a discrete linear time-invariant system $x_{k+1} = A x_k + B u_k$ with
output $y_k = C x_k$, the MPC problem at time $k$ is
[1, Sec. 11.1, pp. 211--212]:

$$
\min_{u_0, \ldots, u_{N-1}} \sum_{i=0}^{N-1} \left( x_i^\top Q \, x_i + u_i^\top R \, u_i \right) + x_N^\top Q_f \, x_N
$$

$$
\text{subject to} \quad x_{i+1} = A \, x_i + B \, u_i, \quad i = 0, \ldots, N-1
$$

$$
u_{\min} \le u_i \le u_{\max}, \quad x_{\min} \le x_i \le x_{\max}
$$

where:

- $Q \succeq 0$ penalizes state deviation from the target
- $R \succ 0$ penalizes control effort
- $Q_f \succeq 0$ penalizes the terminal state
- The inequality constraints encode actuator limits and safety bounds

ctrlpp's `mpc` poses this problem with three conventions of its own. Its
configured `Q` and `Q_f` weigh the output, so the state weights are
$C^\top Q C$ and $C^\top Q_f C$. It requires $R \succeq 0$ only, and refuses
a singular $R$ only when the terminal cost comes from the Riccati solve below,
which inverts it. The state bounds apply to $x_1, \ldots, x_N$, since $x_0$ is
the measured state.

## QP Standard Form

For linear systems with quadratic cost, the MPC problem reduces to a
quadratic program (QP). Two formulations exist [1, Sec. 11.3.1, pp. 218--219]:

### Dense (Condensed) Formulation

Eliminate the state variables using the dynamics equations, expressing all
states as functions of $u_0, \ldots, u_{N-1}$ and the initial state $x_0$.
The decision variable is $U = [u_0^\top, \ldots, u_{N-1}^\top]^\top$:

$$
\min_U \; \frac{1}{2} U^\top H \, U + f^\top U
$$

This has $N \cdot n_u$ decision variables. Efficient for short horizons
and small input dimensions.

### Sparse (Non-Condensed) Formulation

Keep both states and inputs as decision variables. ctrlpp's `mpc` stacks
$z = [x_0^\top, \ldots, x_N^\top, u_0^\top, \ldots, u_{N-1}^\top]^\top$,
followed by the upper and lower slacks of the softened state bounds when they
are present:

$$
\min_z \; \frac{1}{2} z^\top P \, z + q^\top z
\quad \text{subject to} \quad l \le A_c \, z \le u
$$

The rows of $A_c$ hold, in order, $x_0$ pinned to the measured state, the
dynamics $x_{k+1} - A x_k - B u_k = 0$ as equality rows, then the state, input,
rate and terminal-set rows that are configured, and, after the terminal-set
rows, the slacks' sign rows when the state bounds are softened. This is the
canonical form OSQP and argmin's sparse solver accept.

This has $N \cdot (n_x + n_u) + n_x$ decision variables, plus $2 N n_x$ slacks
and $2 N n_x$ sign rows when the state bounds are softened, but the matrices
are block-sparse, enabling
efficient specialized solvers. The sparse formulation keeps the states as
variables and the dynamics as equality constraints, so a solver can exploit its
sparsity [1, Sec. 11.3.1, p. 218]. The controller warm-starts each solve from
the previous solve's primal and dual, unshifted.

## Constraints

MPC naturally incorporates [1, Sec. 11.1, pp. 211--212]:

- **Input constraints**: actuator limits $u_{\min} \le u_i \le u_{\max}$
- **State constraints**: safety limits $x_{\min} \le x_i \le x_{\max}$
- **Rate constraints**: $\Delta u_{\min} \le u_i - u_{i-1} \le \Delta u_{\max}$.
  ctrlpp's `mpc` takes the symmetric form $\lvert u_i - u_{i-1} \rvert \le \Delta u_{\max}$,
  with $u_{-1}$ the previously applied input

### Soft Constraints

Hard state constraints can render the QP infeasible if the dynamics cannot
satisfy them from the current state. Soft constraints add slack variables
with penalty weights to maintain feasibility
[1, Sec. 12.6, Eqs. (12.46)--(12.47), p. 265]. ctrlpp's `mpc` adds two
nonnegative slacks $s_i^{+}$ and $s_i^{-}$ per state and stage
$i = 1, \ldots, N$ and penalizes them with a linear and a quadratic term:

$$
x_{\min} \le x_i - s_i^{+} + s_i^{-} \le x_{\max}, \quad s_i^{\pm} \ge 0,
\qquad \text{with the added cost} \quad \sum_{i=1}^{N} \big( w^\top (s_i^{+} + s_i^{-}) + \tfrac{1}{2} (s_i^{+})^\top \operatorname{diag}(\rho)\, s_i^{+} + \tfrac{1}{2} (s_i^{-})^\top \operatorname{diag}(\rho)\, s_i^{-} \big)
$$

where $w$ is `soft_linear_penalty`, or `soft_state_linear_penalty` per state,
and $\rho$ is `soft_penalty`, or `soft_state_penalty` per state. At the optimum
at most one slack of each pair is nonzero, and it equals the distance of that
state component from its bounds, so a component at distance $d$ adds
$w_j d + \tfrac{1}{2} \rho_j d^2$. This is Borrelli et al.'s penalty (12.46),
whose quadratic weight corresponds to $\rho / 2$ here.

By their condition (12.47), if the linear weight exceeds the largest optimal
multiplier of the hard problem's state-bound rows, and the quadratic weight is
nonnegative, the softened problem returns the hard problem's solution whenever
the hard problem is feasible. The book states this for one weight shared by all
rows, assuming a strictly convex cost and an optimal multiplier that exists.
The same argument applied to each state's rows gives a per-state version: the
hard solution is returned when every $w_j$ exceeds the largest multiplier among
state $j$'s bound rows over the horizon. That version follows from the book's
argument and is not stated in the book. The multipliers depend on the state,
the reference and the horizon, so the condition belongs to the operating point
rather than to the design, and the controller does not check it; exactness also
holds only to the QP backend's tolerance (see
[the mpc API page](../api/mpc/mpc.md#soft-state-constraints)). With $w = 0$ the
penalty is quadratic only and inexact: a bound whose multiplier in the hard
problem is $\mu$ is still violated by about $\mu / \rho$ when the hard problem
is feasible, for every finite $\rho$. The input, rate and terminal-set rows are
never softened.

## Terminal Cost and Stability

Without a terminal cost, MPC with finite horizon provides no stability
guarantees. The seminal work of Mayne et al. [3, pp. 789--814] established
sufficient conditions for stability:

### Terminal Cost $Q_f$

Setting $Q_f$ to the solution of the discrete algebraic Riccati equation
(DARE) makes the terminal cost approximate the infinite-horizon LQR cost
[3, Sec. 3.7.4.1, pp. 800--801]:

$$
Q_f = A^\top Q_f A - A^\top Q_f B (R + B^\top Q_f B)^{-1} B^\top Q_f A + Q
$$

### Terminal Constraint Set $\mathcal{X}_f$

A terminal constraint $x_N \in \mathcal{X}_f$ asks the horizon to end in a set
where the LQR law $u = K x$, with $K = -(R + B^\top P B)^{-1} B^\top P A$ and
$P$ the DARE solution, keeps the state and the input admissible from then on
[3, Secs. 3.3 and 3.7.4.1, pp. 797, 800--801]. The library offers three sets,
and only the first is positively invariant under that law once it is encoded in
the QP:

- **Maximal output admissible set**
  $\mathcal{O}_\infty = \{x : A_K^k x \in \mathcal{X},\ K A_K^k x \in \mathcal{U}\ \text{for all}\ k \ge 0\}$
  with $A_K = A + B K$: the largest set inside $\{x \in \mathcal{X},\ K x \in \mathcal{U}\}$
  that $A_K$ maps into itself [4]. The construction relies on three hypotheses:
  $A_K$ is strictly stable, the origin is in the interior of
  $\mathcal{Y} = \{x \in \mathcal{X},\ K x \in \mathcal{U}\}$, and the rows
  $C A_K^k$, $C = [I;\ K]$, of the first $n_x$ steps bound a polytope. Under them
  $\mathcal{O}_\infty$ is a compact polytope described by finitely many of the
  rows $C A_K^k$ [4], and the last row it needs has an a-priori bound
  [5, Theorem 5]. Neither argument needs $\mathcal{Y}$ itself to be bounded, so
  one-sided bounds are admitted when the first $n_x$ steps close the set. One-sided
  bounds that would close it only at later steps are refused
  (`unbounded_terminal_set`), conservatively, because whether they do has no
  finite test in general.
  `terminal_ingredients` returns it as `invariant_set`, and
  `compute_output_admissible_set` builds it for any stable closed loop with
  $n_x \le 4$, by vertex enumeration and with a step bound from a Lyapunov
  contraction of $A_K$ [5, Theorem 5].
- **Ellipsoid** $\{x : x^\top P x \le \alpha\}$, with $\alpha$ the largest level
  inside the input and state faces (`terminal_ingredients`' `set`). A QP cannot
  hold a quadric, so the controller encodes the ellipsoid's inscribed box in
  $P$'s eigenbasis. That box is not positively invariant under $u = K x$ and
  carries no recursive-feasibility guarantee.
- **Robust polytope** (`compute_polytopic_invariant_set`): the states that stay
  inside the state polytope under every input in $\mathcal{U}$, a robust
  control-invariant set, computed for $n_x \le 4$. It is a valid object for
  robust MPC, but it is not the terminal set of the LQR law.

With the DARE terminal cost, the same gain $K$, $\mathcal{X}_f = \mathcal{O}_\infty$,
a nominal model, regulation to the origin, and hard state constraints, the
closed loop is recursively feasible and the origin is asymptotically stable
[3]. The controller softens state constraints by default
(`hard_state_constraints = false`). With softened state constraints the
optimization admits state-bound violations at a penalty, so the feasibility and
cost-decrease argument changes and the statement does not apply as written.
Where each linear weight exceeds the hard problem's multipliers at every visited
state, each solve returns the hard solution to the backend's tolerance, so the
closed loop is the hard controller's along that trajectory; the controller does
not check this. Tracking a nonzero reference is also outside the statement.

## Reference Tracking

For setpoint tracking, the cost function penalizes deviation from a target
$(x_{\text{ref}}, u_{\text{ref}})$ rather than from the origin
[1, Sec. 12.7, Eqs. (12.60)--(12.62), pp. 269--270]:

$$
\min \sum_{i=0}^{N-1} \left( (x_i - x_{\text{ref}})^\top Q (x_i - x_{\text{ref}}) + (u_i - u_{\text{ref}})^\top R (u_i - u_{\text{ref}}) \right) + \ldots
$$

The reference pair must satisfy the steady-state equation
$x_{\text{ref}} = A x_{\text{ref}} + B u_{\text{ref}}$. This is the first row
of Borrelli et al.'s target equation with the disturbance estimate $\hat{d}$
set to zero; its second row also fixes the tracked outputs at their reference
[1, Eq. (12.62), p. 270].

ctrlpp's `mpc` does not implement this target formulation. Its tracking
overloads penalize the output error $C x_i - y_{\text{ref}}$ with $Q$ and keep
the input cost $u_i^\top R \, u_i$ about $u = 0$; with the Riccati terminal
cost, the terminal state is weighted about
$C^\top (C C^\top)^{-1} y_{\text{ref}}$. No $(x_{\text{ref}}, u_{\text{ref}})$
is solved for, and no disturbance model is estimated, so a reference whose
equilibrium needs a nonzero input, or a constant disturbance, leaves a
steady-state offset (see [the mpc limitations](../api/mpc/mpc.md#limitations)).

## References

[1] F. Borrelli, A. Bemporad, and M. Morari, "Predictive Control for Linear
and Hybrid Systems," Cambridge University Press, 2017.

[2] J. B. Rawlings, D. Q. Mayne, and M. Diehl, "Model Predictive Control:
Theory, Computation, and Design," 2nd ed., Nob Hill Publishing, 2017.

[3] D. Q. Mayne, J. B. Rawlings, C. V. Rao, and P. O. M. Scokaert,
"Constrained Model Predictive Control: Stability and Optimality," Automatica,
vol. 36, no. 6, pp. 789--814, 2000.

[4] E. G. Gilbert and K. T. Tan, "Linear Systems with State and Control
Constraints: The Theory and Application of Maximal Output Admissible Sets,"
IEEE Transactions on Automatic Control, vol. 36, no. 9, pp. 1008--1020, 1991.

[5] H. R. Ossareh and I. Kolmanovsky, "On Complexity Bounds for the Maximal
Admissible Set of Linear Time-Invariant Systems," arXiv:2302.02246, 2023.
