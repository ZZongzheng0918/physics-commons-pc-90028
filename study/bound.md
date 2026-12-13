# A positive Fourier comparison and a surface witness for 64 tilted torus dipoles

Research note for [Physics Commons PC-90028](https://github.com/OpenRSI-Foundation/physics-commons/issues/544) · 13 December 2026 · Candidate computer-assisted results for independent review

## Results and scope

For the exact tolerance-based set of the primary instance, the proposed enclosure is
$$
 -1423 < E^* < -1026.8807100668 .
$$
The upper inequality is a finite witness checked by [audit.py](audit.py). This note develops the lower inequality. It includes the full tubular shell, positive and negative deviations from the specified tilt and length, and every allowed particle pattern. The two displayed endpoints are rounded outwards. It also excludes ground states confined to a narrow equatorial band. No uniqueness, global optimality of the submitted arrangement, or universal bound of $0.1$ on dipole $Q_z$ is asserted.

The result uses the proposal's Fourier-positivity idea with a different kernel. Two extra ingredients are the control of secants by the torus normals and a nonzero lower estimate of the positive quadratic form from a continuous sheet of normal dipoles. The latter extracts information shared by all 64 particles. For background on related positivity arguments see [Cohn and Kumar](https://arxiv.org/abs/math/0607446). All constants and numerical inequalities used below are included in this directory. Run **lower.py**, **sheet.py**, and **bands.py** with assertions enabled. Rational Bernstein subdivision and Arb ball arithmetic certify the inequalities. The original grading script does not check these proofs.

## 1. Normalization

Write $\epsilon=10^{-7}$, $M=1+\epsilon$, $\eta_0=0.4-\epsilon$, $N=64$. Let $S$ have major radius $3/2$ and minor radius one, with exact parametrization
$$
 X(t,\phi)=((3/2+\cos t)\cos\phi,(3/2+\cos t)\sin\phi,\sin t),
 \quad n=(\cos t\cos\phi,\cos t\sin\phi,\sin t).
$$
Every allowed position is $x_i=X_i+e_i n_i$ with $|e_i|\le\epsilon$ and the prescribed tubular normal $n_i$. We use only $|p_i|\le M$ and $p_i\cdot n_i\ge\eta_0$ in the lower bound. Write $r=|x_i-x_j|$ and $t_0=(x_i-x_j)/r$ for a given pair. Then $1/16<0.08-\epsilon\le r\le 5+2\epsilon<6$. Put $T(x)=-\nabla^2(1/|x|)$ away from zero. The pair interaction is $p_i^T T(x_i-x_j)p_j+1/(20r^6)$.

## 2. Smooth comparison

Use $\alpha=3.705$, $s=2/\sqrt\pi$, $x=\alpha r$, $u=x^2$ and
$$
 \Phi(r)=\alpha\left[\frac{\operatorname{erf}(x)}{x}+s e^{-u}\sum_{i=0}^6 c_i u^i/i!\right],\qquad K=-\nabla^2\Phi ,
$$
where $10^9(c_0,\ldots,c_6)=(117274738,25607422,-8759523,-13917535,4881617,-7557980,10441456)$.
In the transform convention $e^{-i\xi\cdot x}$, and with $v=|\xi|^2/(4\alpha^2)$,
$$
 \widehat K(\xi)=4\pi\frac{\xi\xi^T}{|\xi|^2}e^{-v}Q(v),
 \qquad Q(v)=1+2v\sum_{i=0}^6 c_i L_i^{1/2}(v).
$$
For the first term this follows by taking the Laplacian of the Gaussian-regularized Coulomb potential. For the other terms, sum the Gaussian transforms with weight $z^i$ for $|z|<1$. Removing the common factor $\pi^{3/2}\alpha^{-3}e^{-v}$ gives $(1-z)^{-3/2}\exp[-vz/(1-z)]$, the [Laguerre generating function](https://dlmf.nist.gov/18.12). Equating powers gives the displayed polynomial. The value at frequency zero is immaterial for this integrable multiplier.

The function **spectral()** in lower.py builds the monomial coefficients $q_j$ of $Q$ exactly, using $[v^j]L_i^{1/2}=(-1)^j {i+1/2\choose i-j}/j!$. For $m=7$, the polynomial $(1-t)^mQ(t/(1-t))$ on $[0,1]$ has degree-$m$ Bernstein coefficients $q_j/{m\choose j}$. Repeated midpoint subdivision gives 18 leaves with all coefficients strictly positive. Thus $Q(v)>0$ for $v\ge0$. Fourier inversion now makes $K$ a positive semidefinite kernel for all finite vector measures. Write $\|\cdot\|_K^2$ for this quadratic form.

The origin is regular and
$$
 K(0)=s\alpha^3(2/3+2c_0-2c_1)I .
$$
For $\mu=\sum_i p_i\delta_{x_i}$ define $W_{ij}=p_i^T(T-K)p_j+1/(20r^6)$ with the tensors evaluated on the pair displacement. Then
$$
 E=\tfrac12\|\mu\|_K^2-\tfrac12\sum_i p_i^TK(0)p_i+\sum_{i<j}W_{ij}.
$$
The subtracted term, including its negative sign, is bounded below by $-32 M^2s\alpha^3(2/3+2c_0-2c_1)>-1560.952$.

## 3. Local geometry and the residual

Write $d=r+2\epsilon$, $n_\pm=(n_i\pm n_j)/2$. Two torus-specific estimates are
$$
 |n_-|\le d,\qquad |t_0\cdot n_+|\le (0.181d^3+2\epsilon)/r .
$$
For the unperturbed chord let $\rho_i=3/2+\cos t_i$, $a=2|\sin((t_i-t_j)/2)|$, $b^2=2\rho_i\rho_j(1-\cos(\phi_i-\phi_j))$. Its squared length is $a^2+b^2\le d^2$. The squared normal difference is $a^2+2\cos t_i\cos t_j(1-\cos(\phi_i-\phi_j))\le a^2+4b^2$. The chord dotted with $n_+$ is $(3/4)(\cos t_i-\cos t_j)(1-\cos(\phi_i-\phi_j))$.

For $m=(t_i+t_j)/2$, $h=(t_i-t_j)/2$, $|\cos t_i-\cos t_j|=a|\sin m|$ and
$$
 \rho_i\rho_j=(\cos h+\tfrac32\cos m)^2+\tfrac54\sin^2 m.
$$
If $z=|\cos m|\le2/3$, the ratio $|\sin m|/(\rho_i\rho_j)$ is at most $4/(5\sqrt{5/9})<5/4$. Otherwise its maximum over $\cos h$ is at most $\sqrt{1-z^2}/(3/2-z)^2$, maximized at $(\sqrt{41}-3)/4$ and below $5/4$. Consequently the absolute dot product is at most $(3/8)(5/4)ab^2\le5d^3/(16\sqrt3)<0.181d^3$. The perturbed chord adds at most $2\epsilon$ before dividing by $r$.

In the chord frame let $-L,B,B$ be the eigenvalues of $r^6\alpha^3(T-K)$, with $-L$ in the chord direction. Explicitly, if
$$
 f(x)=\operatorname{erfc}(x)/x-s e^{-x^2}\sum_i c_i x^{2i}/i!,
 \qquad L=x^6 f''(x),\quad B=-x^5 f'(x).
$$
The arrays in lower.py evaluate these expressions after differentiating the polynomial. For example the uncorrected $L$ is $2x^3\operatorname{erfc}(x)+2s e^{-u}(u^2+u^3)$. A monomial contributes $s e^{-u}(c_i/i!)u^{i+2}[-2i(2i-1)+(8i+2)u-4u^2]$ to $L$ and $s e^{-u}(c_i/i!)u^{i+2}(2i-2u)$ to $B$.

One upper bound on the negative scaled dipolar residual is $M^2\max(|L|,|B|)$. If $L>|B|$, set $q=(p_i+p_j)/2$, $w=(p_i-p_j)/2$. The scaled residual without repulsion is bounded below by
$$
 -LM^2+(L+B)|q_\perp|^2+(L-B)|w|^2,
$$
because $|q|^2+|w|^2\le M^2$ and the chord coefficient on $w$ after completing the norm is $2L\ge L-B$. The shared tilt gives
$$
 q_\perp\cdot n_+ +w\cdot n_-\ge D=\eta_0-M(0.181d^3+2\epsilon)/r .
$$
When $D>0$, weighted Cauchy–Schwarz and $|n_+|^2+|n_-|^2=1$ bound the two positive squares from below by $D^2/J$, where
$$
 J=\frac1{L+B}+\frac{2\max(B,0)d^2}{(L-B)(L+B)} .
$$
The second bound on the negative residual is therefore $LM^2-D^2/J$. If an interval for $B$ straddles zero, the code uses the upper estimate with $|B|$.

For any specified nonnegative extra amount $w_0$, it suffices that either upper bound be less than $\alpha^3(1/20-w_0r^6)$ to conclude $W_{ij}\ge w_0$. With $w_0=0$ the interval subdivision of $[1/16,6]$ passes on all 821 leaves. Every split is dyadic and both children are checked. This proves the standalone lower bound $E>-1561$ without the following section.

## 4. Using the positive form

Take $\nu=n\,dS$ on the exact torus, $F=K*\nu$, $D_\Phi=-\Delta\Phi$. The divergence theorem over the solid torus, with its outward normal, gives
$$
 F(x)=\int_S D_\Phi(x-y)n(y)\,dS_y,\quad
 \|\nu\|_K^2=\int_S n(x)\cdot F(x)\,dS_x .
$$
Indeed both fluxes integrate the same derivative of $-\Delta\Phi(x-y)$ with respect to $y$. Smoothness removes any surface singularity. With $u=\alpha^2|x-y|^2$, $D_\Phi=s\alpha^3e^{-u}P(u)$, where
$$
 P(u)=2+\sum_i(c_i/i!)\left[-2i(2i+1)u^{i-1}+(8i+6)u^i-4u^{i+1}\right]
$$
and the first term inside brackets is zero for $i=0$. By rotational and reflection symmetry the field on the exact surface has only normal and meridional components $F_n(t),F_t(t)$.

The computation in **sheet.py** encloses $0<\|\nu\|_K^2<1713$ and $p_i\cdot F(x_i)>10.75$ for every permitted position and moment. Hence by the positive form,
$$
 E\ge -32M^2s\alpha^3(2/3+2c_0-2c_1)
       +\frac{(64\cdot10.75)^2}{2\cdot1713}
       +\sum_{i<j} W_{ij}
   >-1423+\sum_{i<j} W_{ij}.
$$
The unrounded comparison constant is about $-1422.789001$.

### Error control for the surface integral

The area measure is $(1.5+\cos t)\,dt\,d\phi$. Fix target azimuth zero. All quadratures are periodic and normalized by their grid sizes with the corresponding $2\pi$ factors included. The source grid uses 224 nodes in each angle and the target grid 448 nodes in the meridional angle. The target azimuth contributes exactly $2\pi$ to the sheet norm.

1. Continue any one angle to $|\operatorname{Im}z|\le0.6$ while the other angles stay real. In the analytic continuation the squared distance uses the bilinear dot product. With respect to any such angle $u$ is a real affine sinusoid on the real axis, with oscillatory amplitude at most $13\alpha^2<180$. For azimuth the coefficient before scaling is at most $2(2.5)^2$. For a meridional angle it is at most $2\sqrt{4^2+1}$. Thus $\operatorname{Re}u\ge-180(\cosh(0.6)-1)>-34$ and $|u|\le25\alpha^2+180\sinh(0.6)<500$. Each coefficient of $P$ has magnitude less than 3. Including all area factors, projections and normalizations, each required integrand is bounded by $s\alpha^3 e^{34}(8\cdot3\cdot500^7)(2\pi)^4\,3^2\,8<10^{44}$. This also bounds each exact target component on the strip.
2. For a periodic function bounded by $C$ there, contour shifting bounds Fourier coefficient $m$ by $C e^{-0.6|m|}$. The error of an $N$-point mean is at most $2C e^{-0.6N}/(1-e^{-0.6N})$ by aliasing. Telescoping over the three quadratures costs at most three such errors with $N=224$, together below $10^{-12}$. This needs only one complex angle at a time. See [Trefethen and Weideman](https://epubs.siam.org/doi/abs/10.1137/130932132) for background. At real nodes where $u>100$, using monotonicity of $u^7e^{-u}$ gives a total omission below $10^{-20}$. Node enclosures are widened by $10^{-11}$.
3. For each component, the exact 448-sample trigonometric interpolant, with a cosine Nyquist term, differs from the exact continuous function by at most twice the absolute Fourier tail starting at mode 224. This is below $4C e^{-0.6\cdot224}/(1-e^{-0.6})<10^{-12}$. The code bounds the interpolant's second derivative by summing $k^2$ times the absolute cosine and sine coefficients computed with widened sample intervals. It overcounts the Nyquist term conservatively. For linear interpolation between successive values the extra error is at most this derivative bound times $(\pi/224)^2/8$. The two derivative bounds were below 6.64 and 7.77. With these errors, $F_n>0$. Since the absolute meridional moment is below $0.917$, a lower estimate at each endpoint is $\eta_0 F_n-0.917|F_t|$. This expression is concave in the two linearly interpolated components, so the minimum over each segment is bounded below by its smaller endpoint value, less the interpolation errors.
4. For a displacement of size at most $\epsilon$ away from the exact surface the change in $p\cdot F$ is bounded by
$$
 6\pi^2 M\epsilon\, s\alpha^3 (2\alpha)
 \sum_{j=0}^7 |(j+1)P_{j+1}-P_j|
 (j+1/2)^{j+1/2}e^{-(j+1/2)},
$$
where $P_j$ denotes the coefficient of $u^j$ and $P_8=0$. This follows by differentiating the radial kernel and using $\max_{u\ge0}u^a e^{-u}=a^a e^{-a}$. The penalty is below $0.008291$. The normal is unchanged under the radial projection. The resulting lower estimate for every $p\cdot F$ exceeds $10.7543$.

## 5. A universal positional exclusion

This part concerns particle heights $z_i$, not the dipole components in $Q_z$. Every configuration with $E<-1026$ satisfies $\sum W_{ij}<397$. The coordinate witness guarantees this condition for every global minimizer.

For particles with $|z_i|\le h$, separate the inner and outer portions of the tube by cylindrical radius $\rho=1.5$. In either portion the range of radii has width at most
$$
 \delta=1+\epsilon-\sqrt{(1-\epsilon)^2-h^2}.
$$
Sort the particles in each portion cyclically by azimuth. For each forward gap $\Delta\phi$ put $g=\rho_{\max}\Delta\phi$, using $2.5+\epsilon$ for the outer portion and $0.5-\epsilon+\delta$ for the inner. Summed over both lists, $\sum g\le2\pi(3+\delta)$. Each successive distance satisfies $r^2\le g^2+4h^2+\delta^2$.

For each row **bands.py** uses the same interval test as Section 3, with
$$
 w_0=\max(0,A-B\sqrt{\max(0,r^2-4h^2-\delta^2)}).
$$
The left endpoint of each radial subinterval gives a safe upper estimate on this decreasing function. Thus each gap contributes at least $A-Bg$. In a singleton list count a full turn with zero actual contribution, since its right side is negative. In a list of two the same pair occurs twice, but the larger gap is at least a half turn and has negative right side, so the pair is used at most once with positive weight. Every other unordered pair is counted at most once. If at least $m$ particles were in the band we would have $\sum W_{ij}\ge mA-2\pi B(3+\delta)>397$.

| $h$ | $A$ | $B$ | Excluded count $m$ or more inside | Minimum number outside |
|---:|---:|---:|---:|---:|
|0.020|112.9|338|60|5|
|0.035|108|328|61|4|
|0.045|103.25|318|62|3|
|0.052|99.4|310|63|2|
|0.060|94.64|300|64|1|

Thus every minimizer leaves even the union of both narrow equatorial bands. The argument does not force a single chain, any particular winding, or the candidate's polarization. The simultaneous statements follow from [band_certificate.json](band_certificate.json), [sheet_certificate.json](sheet_certificate.json) and the upper witness.
