# PC-90028 · A single 64-site cycle of tilted dipoles on a torus

**Zongzheng Zhang · Tsinghua University · 13 December 2026**  
Partial result for [Physics Commons PC-90028](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90028). The problem and reference programs are by Demetrio Belenky, [issue #544](https://github.com/OpenRSI-Foundation/physics-commons/issues/544). OpenAI Codex (GPT-6) assisted with search, proofs, verification and writing.

## Numerical result

For `hard_n64_ar15_tilt04` the [submitted decimal coordinates](submission/submission.json) have
$$
-1026.88071006682 < E < -1026.88071006681,\qquad Q_z>0.10187.
$$
A [rational interval calculation](study/audit.py) checks all 2016 pair energies and the constraints on the saved decimal numbers. The original checker finds all four instances valid. Its [grader](study/grade.json) reports a relative gap of 1.0024658433084646 against its own lower bound of −2056.2935470611433. The primary target of −1000 and the orientation threshold of 0.1 are both met.

| Input | Grader energy | Grader $Q_z$ | Maximum constraint error |
|---|---:|---:|---:|
| [Full tolerance set](submission/submission.json) | −1026.8807100668168 | 0.10187467422915861 | 9.99999903 × 10⁻⁸ |
| [Ideal constraints before Cartesian rounding](study/nominal_submission.json) | −1026.8798143052597 | 0.10187474981177136 | 4.44 × 10⁻¹⁶ |

The primary input intentionally uses the allowed $10^{-7}$ deviations. The independent ideal-constraint control also improves on the energy in [Maksim Krutikov's #713](https://github.com/OpenRSI-Foundation/physics-commons/issues/713) by about 1.48739. We obtained both candidates before reading that submission. With a distance cutoff of 0.5, our configuration has a single cycle of 64 sites and the public comparison has two cycles of 32. The [comparison](study/comparison.json) uses the same definition for both.

## Mathematical claims for independent review

**14 December supplement.** A [second interval calculation](study/full_box.py) now certifies all 192 one-sided derivative signs over the full product of tolerance intervals. [Quantitative bounds](study/local.md) · [Run log](study/full_box.log). The submitted coordinates and energy bounds are unchanged.

The [local argument](study/local.md) gives strict local minima modulo axial rotation, including one on the tolerance domain. A [separate continuum argument](study/bound.md) proposes $E^*>-1423$ on that domain. Together with the upper witness it implies that every minimizer has at least one particle with $|z|>0.060$. These claims require review beyond the original grader. The ground-state energy, universal orientational order and ground-state winding remain open.

## Reproduce the result

Start at this repository's root in a fresh Python 3.12 environment. Use a copy to preserve the delivered reports. The reference repository is fetched separately at the [version specified by the proposer](https://github.com/radiatus-generis/torus-anisotropic-dipoles-v1/tree/cd4fdf3ea06600832f180c417a1f20b15ec04d69).

```sh
python -m pip install -r requirements.txt
git clone https://github.com/radiatus-generis/torus-anisotropic-dipoles-v1.git reference
git -C reference checkout --detach cd4fdf3ea06600832f180c417a1f20b15ec04d69
python -I reference/check.py reference/instances.json submission/submission.json
python -I reference/grade.py --instances reference/instances.json --submission submission/submission.json --spec reference/problem_spec.json --out repeated.json
python -I study/replay.py reference
```

For a standard-library-only check, run `python -I study/audit.py` and `python -I study/cycle.py`. Add `--nominal` to check the control. The replay checks byte identity between the input and the study copy, reconstructs both witnesses, runs the original programs and verifies all five mathematical certificates with assertions enabled. The script records each subprocess, its script hash, exit code and output.

- [Detailed methods, sources and reproduction notes](study/README.md)
- [Original checker output](check_output.txt) and [full grade](study/grade.json)
- [Work log](log.md), [redacted Codex trajectory](trace/events.jsonl), [trace scope](trace/README.md) and [fresh verification transcript](trace/verification.jsonl)
- [Interactive model](study/result.html) in Chinese, to open locally after download
- [SHA-256 file manifest](SHA256SUMS)

The exact input has SHA-256 `6a0b4086d285f6e24968fe5db1329474625d0bb98d46054114355eef7edfcf8b`. The repository contains no copy of the original checker or of #713's coordinates.
