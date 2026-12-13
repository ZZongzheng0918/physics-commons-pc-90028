# PC-90028 · One 64-site cycle on a torus

**Partial result for independent review, 13 December 2026.** The primary instance is `hard_n64_ar15_tilt04`. The problem, tolerances, target and reference checker are due to Demetrio Belenky, [proposal #544](https://github.com/OpenRSI-Foundation/physics-commons/issues/544), [pinned repository](https://github.com/radiatus-generis/torus-anisotropic-dipoles-v1/tree/cd4fdf3ea06600832f180c417a1f20b15ec04d69). The [interactive view](result.html) works offline. Open it in a browser.

## Results

| Configuration | Primary energy, rounded | $Q_z$ | Status |
|---|---:|---:|---|
| Proposer's polished configuration | −993.4908320563 | — | Value from #544 |
| [Maksim Krutikov, #713](https://github.com/OpenRSI-Foundation/physics-commons/issues/713) | −1025.3924236754 | 0.1892532554 | Public comparison, checked from pinned coordinates |
| [Ideal-surface construction](nominal_submission.json) | −1026.8798143053 | 0.1018747498 | [Four valid, target passed](nominal_grade.json) |
| [Tolerance-set construction](submission.json) | **−1026.8807100668** | **0.1018746742** | [Four valid, target passed](grade.json) |

Both of our decimal files individually clear −1000 and $Q_z\ge0.1$. The primary tolerance-set solution has $P_\phi=0.8514581518973723$, $P_\theta=0.2357231074773512$, minimum separation $0.37820772609867825$ and maximum grader error $9.99999902884241\times10^{-8}$ against $10^{-7}$. The version constructed with the ideal equalities has maximum grader error $4.44\times10^{-16}$ and independently improves on #713 by about 1.48739. The extra improvement from the full allowed interval is only about 0.000896.

The primary [rational audit](audit.json) encloses the saved decimal energy strictly between **−1026.88071006682 and −1026.88071006681**. It also verifies feasibility. With the original Ewald lower bound −2056.2935470611433, the original grader reports a relative gap of 1.0024658433084646. The [full checker output](../check_output.txt) and [reference bound](reference_lb.json) are included. The three auxiliary energies in grader order are −663.6371366349563, −898.4972855938272 and −1112.6045405661498.

## Claims beyond the original checker

* [Local minima](local.md). We give computer-assisted proofs of two strict local minima modulo rotations, one on the ideal constraints and one on the tolerance set. For the latter we verify all 192 one-sided signs as well as a 191-dimensional curvature condition. The two rounded files are feasible witnesses near the respective minima.
* [Proposed global lower bound](bound.md). We use a smooth comparison potential with a nonnegative Fourier multiplier, pair geometry on the torus and a continuous sheet of normal dipoles. The claim for the full tolerance set is $-1423 < E^* < -1026.8807100668$. The relative gap is then below 0.385751. This would shrink the width by 62.73% against the reference lower bound paired with the proposer's polished value, or 61.58% using the public upper value in #713 instead. The original grader continues to use its own bound.
* [Position exclusion](bound.md#5-a-universal-positional-exclusion). If the proof checks out, every minimizer has at least five particles with $|z|>0.020$ and at least one with $|z|>0.060$, with intermediate counts also proved. These are statements about positions. They do not prove $Q_z\ge0.1$ for every minimizer.

The scientific arguments require expert scrutiny. No global optimum, uniqueness, universal winding, or ordering of all solutions is claimed.

## Why the loop matters

We used an angular parametrization, 960 initial conditions and 358 selected refinements. The best explicit winding family wraps twice around the central hole and once around the cross-section. Ten of 20 starts labeled winding-2-1 reached below −1026.87 in the first stage. Zero of the 80 fully random starts did. These are observations for this search design. We refined trial 241 with high-precision Newton steps and used the signs of the extra derivatives to select a face of the tolerance set. See [the work log](../log.md).

At Euclidean cutoff 0.5 the new witness has a single cycle, with winding $(2,1)$ in file order. No other pairs come within 0.75169. For comparison we read the [pinned decimal input from #713](https://github.com/maxkrut/physics-commons-pc-90028/blob/2ce717a44fa8aacff27ce35dbcac9f0018a0ee1f/submission/submission.json) after our search. It has two 32-site cycles under the same rule. Every vertex has degree two in both cases. The [interval comparison](comparison.json) partitions the total into contributions from the 64 short edges and the 1952 remaining pairs.

| Input | Cycle sizes | Short edges | Other pairs |
|---|---|---:|---:|
| #713 | 32 + 32 | −703.291556 | −322.100868 |
| Ideal | 64 | −704.301385 | −322.578429 |
| Tolerance | 64 | −704.301989 | −322.578721 |

The lower energy occurs in both sums. This comparison does not isolate the causal effect of connectivity, since positions and dipole directions differ too.

## Reproduction

Use Python 3.12 in a fresh environment with assertions enabled. Run from the directory containing this README and `replay.py`. The repository root has a short guide for the full run. All files needed for the mathematical checks are here. The original checker is fetched separately at its pinned revision.

```sh
python -m pip install numpy==2.3.5 python-flint==0.9.0 mpmath==1.4.1 scipy==1.18.1
git clone https://github.com/radiatus-generis/torus-anisotropic-dipoles-v1.git reference
git -C reference checkout --detach cd4fdf3ea06600832f180c417a1f20b15ec04d69
python -I replay.py reference
```

The replay regenerates the two coordinate files and certificates, checks SHA-256 equality of the coordinates, runs the original checker and grader on both, and records a fresh verification transcript. Run in a copy if preserving the delivered logs. Preferred submission SHA-256 is `6a0b4086d285f6e24968fe5db1329474625d0bb98d46054114355eef7edfcf8b`. The second file has SHA-256 `19943659f1189983a79de226f32b8eb772bc06bd70ea3e47e63458f2336f1894`.

For a quick review of specific claims, these commands can also run separately.

```sh
python -I audit.py
python -I audit.py --nominal
python -I cycle.py
python -I cycle.py --nominal
python -I stationary.py
python -I shell.py
python -I lower.py
python -I sheet.py
python -I bands.py
cd reference
python scripts/equatorial_arc_bound.py
python certify_bounds.py --submission ../submission.json
python -I check.py instances.json ../submission.json
python -I grade.py --instances instances.json --submission ../submission.json --spec problem_spec.json --out repeated.json
```

The decimal audits and graph checks need only the Python standard library. To reproduce the comparison with #713, save the raw pinned file from #713 under `comparison713.json` and run `python -I compare.py comparison713.json` from this directory. The script checks the Git blob identifier. The public comparison file is excluded from this repository.

For optional discovery experiments, work on a copy. The historical search environment used Python 3.7.3, NumPy 1.16.2, SciPy 1.2.1 and Numba 0.43.1. From this directory run `python explore.py 960` then `python polish.py`. The auxiliary search uses `python auxiliary.py` with the pinned `instances.json` one directory above. Changes in solver and BLAS versions may change which local minimum wins. The supplied `polish.npy` permits `python -I stationary.py --refine` on Python 3.12, then `python -I shell.py --refine` and `python -I assemble.py`. Ordinary proof replay uses the saved centers and does not depend on rerunning the search.

See the [work log](../log.md), [redacted trajectory](../trace/events.jsonl), [scope of the export](../trace/README.md), and [14-command replay](../trace/verification.jsonl).
