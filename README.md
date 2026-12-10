# Quantitative Limits on Six-Dimensional Quantum Measurements (MUBs)

How close can a six-dimensional pure state come to uniform outcome probabilities in three fixed mutually unbiased product bases? The measurements pair the qubit Pauli bases $X$, $Y$, and $Z$ with three qutrit bases. Each setting has six outcomes. For the Born probabilities $p_{ask}(\psi)$, define the worst-case absolute deviation in probability units by

$$
\delta(\psi) = \max_{a,s,k} \left|p_{ask}(\psi)-\frac{1}{6}\right|,
\qquad \delta_* = \min_{\lVert\psi\rVert=1} \delta(\psi).
$$

The qualitative obstruction to a common unbiased vector for triples of six-dimensional product MUBs was proved by McNulty and Weigert. This repository studies quantitative bounds for the particular triple defined in the notebook. [McNulty and Weigert (2012)](https://arxiv.org/abs/1203.6887)

## Bounds and local rigidity

$$
0.0497 < \delta_* \le \delta_c = \frac{\sqrt{13}-2}{18\sqrt{3}}
\approx 0.051498.
$$

- **Upper bound (5.15%).** The notebook constructs 144 distinct, symmetry-related pure-state rays with $\delta(\psi)=\delta_c$. They are exactly the minimizers within the class whose reduced qutrit state has a computational-basis eigenvector.
- **Global lower bound (4.970%).** The parallel interval-arithmetic certificate excludes every pure state with $\delta(\psi)\le 0.0497$ for the fixed triple. The remaining interval has width approximately **0.180 percentage points** ($0.1798\ldots$ percentage points).
- **Local rigidity.** Every pure state with $\delta(\psi)<\delta_c$ lies at a Fubini–Study angle strictly greater than $0.2038$ radians (about $11.68^\circ$) from each of the 144 rays. Every distinct ray within that radius of an attaining ray has strictly larger deviation than $\delta_c$.

Every pure state with $\delta(\psi)<\delta_c$ must also satisfy both of the following conditions.

- Among the 18 probabilities, three can be chosen so that both consecutive gaps in the sorted triple exceed $0.00006$ (0.006 percentage points).
- At least two settings each have three probabilities strictly above $1/6+0.0016$ and three strictly below $1/6-0.0016$ (0.16 percentage points on each side).

## Computational certificate

The global verifier starts from the hypothesis that all 18 outcome probabilities lie in $1/6\pm t$ for a chosen target $t$. It uses the resulting marginal and correlation bounds together with complex-phase constraints on the qutrit Fourier coefficients and Gram-matrix entries. Outward-rounded integer interval arithmetic excludes or subdivides each box in a four-dimensional continuous parameter domain. The serial certificate in the notebook establishes the earlier 4.915% bound in **225,205 box visits**. The parallel certificates below extend the bound to 4.970%.

| File | Contents |
| --- | --- |
| [六维量子测量.ipynb](六维量子测量.ipynb) | Derivations, explicit state constructions, and verification cells |
| [edge_refinement_v2.py](edge_refinement_v2.py) | Global interval verifier with shared-phase facet constraints and adaptive phase bisection |
| [parallel_refinement.py](parallel_refinement.py) | Multiprocess certificate runner used for the 4.970% bound |
| [local_certificate.py](local_certificate.py) | Local rigidity verifier for a representative ray |
| [equioscillation_certificate.py](equioscillation_certificate.py), [spread_certificate.py](spread_certificate.py) | Certificates used by the notebook to derive the probability-gap condition |
| [edge_refinement.py](edge_refinement.py) | Original 4.90% verifier |
| [export_global_boxes.py](export_global_boxes.py) | Regenerates the 4.90% per-box CSV with the original verifier |
| [certificates/global_boxes.csv](certificates/global_boxes.csv) | Original 128,387-box traversal at 4.90% |

Run the verifiers and regenerate the CSV from the repository root with Python 3.8 or later. The scripts use the Python standard library. The notebook's verification cells also run from this directory.

```sh
python -B edge_refinement_v2.py
python local_certificate.py
python -B export_global_boxes.py certificates/global_boxes.csv
```

The CSV records the input bounds, tree depth, and parent ID for each visit, together with its exclusion rule or split coordinate and midpoint. The two child boxes cover the parent box after the verifier tightens its intervals. Coordinate endpoints and split midpoints are integers in units of $10^{-12}$.

## Parallel refinement

The parallel verifier applies both structural conditions before phase checks. Shared-phase facet constraints couple two hexagon facets through the common Fourier phase and tighten the enclosure of the product of the two weak coherences. For the runs below, at outer depth 40 or greater, the verifier adaptively bisects inconclusive phase rectangles for up to two additional levels. It excludes a parameter box by this phase test only when every rectangle in the phase cover has been excluded.

The following runs used 16 worker processes. Times are wall-clock measurements on the local workstation.

| Target | Run ID | Boxes visited | Boxes remaining | Wall time |
| --- | --- | ---: | ---: | ---: |
| 4.920% | `f1c44acd15ba462aabf6b51edad41e55` | 126,691 | 0 | 3.23 s |
| 4.950% | `a3a1d813213447b6867e15e21ead2e08` | 2,287,477 | 0 | 58.58 s |
| 4.970% | `213f519b7977400f9a8ce050734fba8c` | 9,834,711 | 0 | 378.96 s |

Reproduce the 4.970% certificate from the repository root.

```sh
python parallel_refinement.py --target 0.04970 --max-depth 44 --shared-facets --phase-refinement 2 --phase-start-depth 40
```

Use `--workers` to set the process count and `--max-depth` to change the subdivision limit. Use `--witness` in place of `--target` to search for any state that strictly improves on $\delta_c$. The runner appends batch statistics to `run.log` and unresolved boxes to `remaining_boxes.csv`, then writes a three-line terminal summary. A target run certifies its requested lower bound only when it completes with zero remaining boxes.

## Open problem and Lean 4 formalization

The exact value of $\delta_*$ remains open. We welcome community contributions to formalize the interval certificates in Lean 4, including the analytic reduction, outward-rounded exclusion inequalities, and coverage of the subdivision tree.
