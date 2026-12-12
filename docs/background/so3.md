# SO(3) and Lie Groups

The special orthogonal group SO(3) is the group of all rotations in
three-dimensional space. It forms a Lie group: a smooth manifold that is also
a group, meaning rotations can be composed and inverted smoothly. Understanding
SO(3) is essential for attitude estimation, robotic manipulation, and any
application involving 3D orientation [1, Sec. 8.1.1].

This page covers rotation representations, the Lie group structure, the
exponential and logarithmic maps, and the Adjoint representation. ctrlpp
implements the quaternion exponential and logarithm, composition, conjugation,
normalization and the skew matrix ([so3](../api/lie/so3.md)); the matrix
logarithm, the Adjoint and the SO(3) Jacobians below are background and have
no ctrlpp function.

## Rotation Matrices

A rotation matrix $R \in \mathbb{R}^{3 \times 3}$ satisfies the orthogonality
constraints [1, Sec. 8.1.1, Eq. (8.1)]:

$$
R^\top R = I, \qquad \det(R) = +1
$$

The set of all such matrices forms SO(3):

$$
\text{SO}(3) = \{ R \in \mathbb{R}^{3 \times 3} : R^\top R = I, \; \det(R) = 1 \}
$$

SO(3) is a 3-dimensional manifold embedded in $\mathbb{R}^{3 \times 3}$. It
has 9 entries but only 3 degrees of freedom, constrained by 6 orthogonality
conditions.

### Rotation Matrix Composition

Rotations compose by matrix multiplication. If $R_1$ rotates frame $A$ to $B$
and $R_2$ rotates frame $B$ to $C$, then $R_2 R_1$ rotates $A$ to $C$
[1, Sec. 7.2.1].

The inverse of a rotation is its transpose: $R^{-1} = R^\top$.

## Unit Quaternions

A unit quaternion $q = [q_w, q_x, q_y, q_z]^\top$ with $\lVert q \rVert = 1$
provides a compact, singularity-free representation of rotations. Quaternions
form a double cover of SO(3): both $q$ and $-q$ represent the same rotation
[3, App. B].

### Hamilton Product

The Hamilton product composes two rotations [2, App. B.3]:

$$
p \otimes q = \begin{bmatrix}
p_w q_w - p_x q_x - p_y q_y - p_z q_z \\
p_w q_x + p_x q_w + p_y q_z - p_z q_y \\
p_w q_y - p_x q_z + p_y q_w + p_z q_x \\
p_w q_z + p_x q_y - p_y q_x + p_z q_w
\end{bmatrix}
$$

The inverse quaternion is the conjugate: $q^{-1} = [q_w, -q_x, -q_y, -q_z]^\top$.
Under this product $R(p \otimes q) = R(p)\,R(q)$.

### Quaternion to Rotation Matrix

The equivalent rotation matrix is [3, App. B, Eq. (138)]:

$$
R(q) = (q_w^2 - \lVert q_{xyz} \rVert^2) I + 2 q_{xyz} q_{xyz}^\top + 2 q_w [q_{xyz}]_\times
$$

## Axis-Angle Representation

A rotation can be described by an axis $\hat{e} \in \mathbb{R}^3$ with
$\lVert \hat{e} \rVert = 1$ and an angle $\theta \in [0, \pi]$. The rotation
vector $\phi = \theta \hat{e} \in \mathbb{R}^3$ is a minimal (3-parameter)
representation [1, Sec. 7.2.3, p. 242; Eqs. (7.11)--(7.12), p. 244; Sec. 8.1.3].

The axis is undefined when $\theta = 0$, but the rotation vector itself is
$\phi = 0$ there and the exponential map is smooth through it. The rotation
vector is ambiguous at $\theta = \pi$ instead, where $\phi$ and $-\phi$ name
the same rotation. No 3-parameter representation is free of such a
singularity everywhere on SO(3) (a topological constraint).

## The Lie Algebra so(3)

The Lie algebra of SO(3), denoted $\mathfrak{so}(3)$, is the tangent space at
the identity element. It consists of all $3 \times 3$ skew-symmetric matrices
[1, Sec. 8.1.2, Eq. (8.10)]:

$$
\mathfrak{so}(3) = \{ [\phi]_\times : \phi \in \mathbb{R}^3 \}
$$

where the hat (wedge) operator maps a 3-vector to its skew-symmetric matrix:

$$
[\phi]_\times = \begin{bmatrix} 0 & -\phi_3 & \phi_2 \\ \phi_3 & 0 & -\phi_1 \\ -\phi_2 & \phi_1 & 0 \end{bmatrix}
$$

The inverse (vee) operator recovers $\phi$ from $[\phi]_\times$.

## Exponential Map

The exponential map takes an element of the Lie algebra (a tangent vector)
to the Lie group (a rotation). For $\phi \in \mathbb{R}^3$ with
$\theta = \lVert \phi \rVert$ [1, Sec. 8.1.3, Eq. (8.23)]:

$$
\exp([\phi]_\times) = I + \frac{\sin \theta}{\theta} [\phi]_\times + \frac{1 - \cos \theta}{\theta^2} [\phi]_\times^2
$$

This is Rodrigues' rotation formula. Near $\theta = 0$, the sinc-type
coefficients would be evaluated using Taylor series to avoid division by zero
(ctrlpp does not evaluate the matrix form; it forms the quaternion below and
converts with Eigen's `toRotationMatrix()`):

$$
\frac{\sin \theta}{\theta} \approx 1 - \frac{\theta^2}{6} + \frac{\theta^4}{120}, \qquad
\frac{1 - \cos \theta}{\theta^2} \approx \frac{1}{2} - \frac{\theta^2}{24} + \frac{\theta^4}{720}
$$

For quaternions, the exponential map is [3, App. B, Eq. (132)]:

$$
\exp(\phi) = \begin{bmatrix} \cos(\theta/2) \\ \frac{\sin(\theta/2)}{\theta} \phi \end{bmatrix}
$$

In ctrlpp, below $\theta = 10^{-7}$ both parts take their Taylor series,
$\cos(\theta/2) \approx 1 - \theta^2/8$ and $\sin(\theta/2)/\theta \approx 1/2 - \theta^2/48$,
so the small-angle quaternion is plain arithmetic and does not depend on the platform's math library.
Above it the half angle goes to the math library's cosine and sine unreduced, since
the library reduces it by an exact $\pi$; only an angle whose norm overflows is
reduced modulo $4\pi$, the period of the quaternion. The result is normalized.

## Logarithmic Map

The logarithmic map is the inverse of the exponential map, taking a rotation
back to the Lie algebra [3, App. B, Eqs. (133) and (135)]:

For a rotation matrix $R$ with rotation angle
$\theta = \arccos\!\left(\frac{\text{tr}(R) - 1}{2}\right)$:

$$
\log(R) = \frac{\theta}{2 \sin \theta} (R - R^\top)
$$

For a quaternion $q$, ctrlpp first flips $q$ to the hemisphere $q_w \ge 0$,
since $q$ and $-q$ are the same rotation, and then computes

$$
\log(q) = \frac{2\, \operatorname{atan2}(\lVert q_{xyz} \rVert, q_w)}{\lVert q_{xyz} \rVert} \, q_{xyz}
$$

which equals $2 \arccos(q_w)\, q_{xyz} / \lVert q_{xyz} \rVert$ for a unit
quaternion but keeps its accuracy near $\theta = 0$. The result's norm lies in
$[0, \pi]$. Below $\lVert q_{xyz} \rVert = 10^{-7}$ the limit $2\, q_{xyz}$ is
used.

## Adjoint Representation

The Adjoint representation of SO(3) describes how the Lie algebra transforms
under conjugation by group elements
[3, Sec. II-F and App. B, Eq. (139)]:

$$
\text{Ad}_R : \mathfrak{so}(3) \to \mathfrak{so}(3), \qquad \text{Ad}_R(\phi) = R \phi
$$

For SO(3), the Adjoint representation is simply the rotation matrix itself
applied to tangent vectors. This is used extensively in:

- Transforming angular velocities between frames
- Propagating uncertainty on the manifold
- Computing Jacobians of composed rotations

## Left and Right Jacobians

The left Jacobian of SO(3) relates perturbations in the Lie algebra to
perturbations on the group [3, App. B, Eqs. (143)--(147)]:

$$
J_l(\phi) = I + \frac{1 - \cos \theta}{\theta^2} [\phi]_\times + \frac{\theta - \sin \theta}{\theta^3} [\phi]_\times^2
$$

The right Jacobian is $J_r(\phi) = J_l(-\phi) = J_l(\phi)^\top$. These
Jacobians appear in:

- Error-state Kalman filter (MEKF) covariance propagation, where the
  bias-to-attitude coefficient over a step of rotation $\phi$ is
  $-T_s J_r(\phi)$; ctrlpp's MEKF uses the first-order $-T_s I$
- Optimization on manifolds (pose graph SLAM)
- Interpolation between rotations

## Composition and Perturbation

For estimation and control on SO(3), it is common to represent uncertainty as
a small perturbation $\delta\phi \in \mathbb{R}^3$ in the tangent space
[3, Sec. II-E, Eq. (25)]:

$$
R_{\text{true}} = R_{\text{nominal}} \cdot \exp([\delta\phi]_\times)
$$

This separates the manifold structure (handled by the nominal rotation) from
the linear perturbation (handled by standard linear algebra). This is a right
(body-frame) perturbation. ctrlpp's MEKF and manifold UKF define their tangent
error this way, in quaternion form
$q_{\text{true}} = q_{\text{nominal}} \otimes \exp(\delta\phi)$, and all three
attitude filters apply their rotation increments on the right.

## References

[1] T. D. Barfoot, "State Estimation for Robotics," 2nd ed., Cambridge
University Press, 2024.

[2] K. M. Lynch and F. C. Park, "Modern Robotics: Mechanics, Planning, and
Control," Cambridge University Press, 2017.

[3] J. Sola, J. Deray, and D. Atchuthan, "A Micro Lie Theory for State
Estimation in Robotics," arXiv:1812.01537v9, 2021.
