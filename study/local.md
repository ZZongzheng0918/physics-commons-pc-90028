# Two isolated minima after removing axial rotation

These are computer-assisted local claims for PC-90028. One concerns the ideal equalities, the other the entire allowed tolerance domain. All intervals refer to the mathematical energy of the issue. Run **stationary.py** and **shell.py** with assertions enabled. Certificates concern stationary points enclosed near the stated angular centers. The separately rounded JSON witnesses only claim feasibility and an upper bound.

## A local coordinate chart

Put $a_i$ equal to the distance from the centerline, $m_i=|p_i|$, $b_i=p_i\cdot n_i$, and $w_i=\sqrt{m_i^2-b_i^2}$. With $e_\rho=(\cos\phi,\sin\phi,0)$, $e_\phi=(-\sin\phi,\cos\phi,0)$ and $e_z=(0,0,1)$, define
$$
 n=\cos\theta\,e_\rho+\sin\theta\,e_z,\quad
 e_\theta=-\sin\theta\,e_\rho+\cos\theta\,e_z,\quad
 \tau=\cos\beta\,e_\phi+\sin\beta\,e_\theta.
$$
Then $x=1.5e_\rho+a n$ and $p=b n+w\tau$. The cylindrical radius, $a$ and $w$ are all positive here, so the six coordinates per particle give a smooth local chart. Fix $\phi_0=0$ by a common axial rotation. Particle labels are fixed. Use angular triples $(\phi,\theta,\beta)$ in particle order, with that one coordinate removed. Separation is inactive throughout the verified angular boxes since every distance exceeds $0.36$.

* Ideal case. Hold $(a,m,b)=(1,1,0.4)$ fixed for each particle. Use the decimal center [angles.json](angles.json).
* Full case. Hold $(a,m,b)=(1,1,0.4)+10^{-7}(\sigma_a,\sigma_m,\sigma_b)$ fixed at the signed endpoints in [shell_angles.json](shell_angles.json) for the first step. Exactly 58 radii are at their upper endpoint, 6 at their lower endpoint. All 64 magnitudes are at the upper endpoint, all 64 projections at the lower endpoint. We check the omitted 192 derivatives below.

## Angular curvature and existence

Write $y_0$ for either center, $\rho=10^{-25}$ and $\lambda=10^{-12}$. Scalar second-order automatic differentiation of each pair in its six angular variables with 256-bit Arb arithmetic gives a center gradient with $\ell^1$ norm below $10^{-43}$. The program assembles the angular Hessian over the entire coordinate box $|y_k-y_{0,k}|\le\rho$. It verifies uniform positive definiteness of $H-\lambda I$ there as follows.

Choose a fixed real matrix $R$ from a floating-point eigendecomposition at the center and import its entries into Arb. For every row of the interval congruence $B=R(H-\lambda I)R^T$ we verify $B_{ii}-\sum_{j\ne i}|B_{ij}|>0.1$. Each true congruence is symmetric and strictly positive definite by diagonal dominance. This also forces $R$ to have full rank. Thus $H>\lambda I$, irrespective of the quality of the floating-point eigensolver. The printed floating eigenvalues are diagnostics only.

On the sphere of Euclidean radius $\rho$ around the center, Taylor's theorem gives
$$
 E(y)-E(y_0)\ge -10^{-43}\rho+\tfrac12\lambda\rho^2>0 .
$$
A minimum exists on the closed ball and must be interior. Strict convexity gives uniqueness there. Both enclosures also give $Q_z>0.1$. The first argument already establishes a strict local minimum modulo rotations on the ideal manifold. At the full-set vertex we must still allow inward variations of the other coordinates.

## One-sided variations of all 192 tolerance coordinates

For each particle compute $G_x=\partial E/\partial x_i$, $G_p=\partial E/\partial p_i$ by summing analytic pair derivatives. For a partner $(z,q)$ write $v=x-z$, $u=|v|^{-3}$, $h=|v|^{-2}$, $A=p\cdot v$, $B=q\cdot v$. Its contributions are
$$
 G_x^{ij}=-3uh\big[(p\cdot q-5ABh+0.1u)v+Bp+Aq\big],\qquad
 G_p^{ij}=u q-3uhBv .
$$
The bracket includes the derivative of $0.05 |v|^{-6}$. Set $D=G_p\cdot(p-bn)/(m^2-b^2)$. Holding the angles fixed, the three partial derivatives are $G_x\cdot n$, $mD$, and $G_p\cdot n-bD$.

For all angles in the full-case box at the prescribed vertex, **signs_for** encloses these derivatives strictly opposite in sign to the endpoint signs. The smallest absolute values exceed $0.103$, $85.14$, and $48.27$ respectively.

The supplementary [interval calculation](full_box.py) verifies a stronger statement. Let $y_0$ denote the full-case center and take $\|y-y_0\|_\infty\le 10^{-7}$ in the 191 free angles. Simultaneously let all 192 other variables range independently over their **entire** allowed intervals, of half-width $10^{-7}$ around $(1,1,0.4)$. All separations exceed $0.378$ and $Q_z>0.1018$ on this product. For every site the three signed inward derivatives satisfy

$$
-\sigma_a E_a>0.09,\qquad -\sigma_m E_m>85,\qquad -\sigma_b E_b>48.
$$

The code first differentiates the pair energy $C/r^3-3AB/r^5+1/(20r^6)$ directly, where $C=p\cdot q$ and $r=|x-z|$. The three directions $(x',p')$ are $(n,0)$, $(0,m\tau/w)$ and $(0,n-b\tau/w)$. A second evaluation uses the Cartesian formula above with interval-valued inputs. Both enclosures must pass. Reproduce the [output](full_box.log) with `python -I -B study/full_box.py` from the repository root.

Write $z$ for the tolerance coordinates and $z_*$ for the vertex. Integrating along the segment from $z_*$ to $z$ at fixed angles gives

$$
E(y,z)-E(y,z_*)\ge 0.09\|a-a_*\|_1+85\|m-m_*\|_1+48\|b-b_*\|_1 .
$$

Thus the vertex minimizes the energy uniquely in every tolerance fiber of this box. For the joint strict local minimum we use the smaller angular ball of radius $10^{-25}$ from the curvature argument. The larger angular box controls the one-sided derivatives only. No angular convexity at radius $10^{-7}$ or global optimality follows.

## What is transported to the checker

| Quantity | Ideal equalities | Full tolerance set |
|---|---:|---:|
| Enclosed local minimum, rounded to 12 decimal places | −1026.879814305260 | −1026.880710066906 |
| $Q_z$ near that point | 0.10187474981 | 0.10187467423 |
| Evidence | [local_certificate.json](local_certificate.json) | [shell_certificate.json](shell_certificate.json) |
| Decimal witness | [nominal_submission.json](nominal_submission.json) | [submission.json](submission.json) |

To avoid outward rounding at one-sided faces, **assemble.py** moves the endpoints $10^{-14}$ inward for the second decimal witness, before converting the Cartesian coordinates to floats. **audit.py** treats the resulting decimal tokens as rationals, bounds each square root using integer square roots, and adds the 2016 pair intervals with outward rounding. Both upper bounds are independent of the local-minimum arguments.

**cycle.py** checks that all consecutive cyclic distances are in $(0.37820,0.38200)$ and every other distance exceeds $0.75169$. The graph of pairs below $0.5$ is exactly one cycle. In each of the two projected planes $(x,y)$ and $(\sqrt{x^2+y^2}-1.5,z)$ consecutive projected vectors have positive dot product. The script counts signed crossings of the positive horizontal ray by the segments between these projected points. This defines the windings of the short angular interpolation of the sampled loop. They are $(2,1)$ in file order and change sign together under reversal. A different interpolating path with extra turns is excluded by this definition. No claim about winding in other minima follows.
