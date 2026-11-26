# Quantitative Limits on Six-Dimensional Quantum Measurements (MUBs)

How close can a six-dimensional pure state come to uniform outcome probabilities in three fixed mutually unbiased product bases? The measurements pair the qubit Pauli bases $X$, $Y$, and $Z$ with three qutrit bases. Each setting has six outcomes. For the Born probabilities $p_{ask}(\psi)$, define the worst-case absolute deviation in probability units by

$$
\delta(\psi) = \max_{a,s,k} \left|p_{ask}(\psi)-\frac{1}{6}\right|,
\qquad \delta_* = \min_{\lVert\psi\rVert=1} \delta(\psi).
$$

The qualitative obstruction to a common unbiased vector for triples of six-dimensional product MUBs was proved by McNulty and Weigert. This repository studies quantitative bounds for the particular triple defined in the notebook. [McNulty and Weigert (2012)](https://arxiv.org/abs/1203.6887)

## Bounds and local rigidity

$$
0.049 < \delta_* \le \delta_c = \frac{\sqrt{13}-2}{18\sqrt{3}}
\approx 0.051498.
$$

- **Upper bound (5.15%).** The notebook constructs 144 distinct, symmetry-related pure-state rays with $\delta(\psi)=\delta_c$. They are exactly the minimizers within the class whose reduced qutrit state has a computational-basis eigenvector.
- **Global lower bound (4.90%).** The interval-arithmetic certificate excludes every pure state with $\delta(\psi)\le 0.049$ for the fixed triple.
- **Local rigidity.** Every pure state with $\delta(\psi)<\delta_c$ lies at a Fubini–Study angle strictly greater than $0.2038$ radians (about $11.68^\circ$) from each of the 144 rays. Every distinct ray within that radius of an attaining ray has strictly larger deviation than $\delta_c$.

## Computational certificate

The global verifier starts from the hypothesis that all 18 outcome probabilities lie in $1/6\pm0.049$. It uses the resulting marginal and correlation bounds together with complex-phase constraints on the qutrit Fourier coefficients and Gram-matrix entries. Outward-rounded integer interval arithmetic excludes or subdivides each box in a four-dimensional continuous parameter domain. The exhaustive traversal visits **128,387 parameter boxes** and leaves none unresolved.

| File | Contents |
| --- | --- |
| [六维量子测量.ipynb](六维量子测量.ipynb) | Derivations, explicit state constructions, and verification cells |
| [edge_refinement.py](edge_refinement.py) | Global interval-arithmetic verifier |
| [local_certificate.py](local_certificate.py) | Local rigidity verifier for a representative ray |
| [export_global_boxes.py](export_global_boxes.py) | Regenerates the per-box CSV by replaying the global verifier |
| [certificates/global_boxes.csv](certificates/global_boxes.csv) | Per-box traversal regenerated from the global verifier |

Run the verifiers and regenerate the CSV from the repository root with Python 3.8 or later. The scripts use the Python standard library. The notebook's verification cells also run from this directory.

```sh
python edge_refinement.py
python local_certificate.py
python -B export_global_boxes.py certificates/global_boxes.csv
```

The CSV records the input bounds, tree depth, and parent ID for each visit, together with its exclusion rule or split coordinate and midpoint. The two child boxes cover the parent box after the verifier tightens its intervals. Coordinate endpoints and split midpoints are integers in units of $10^{-12}$.

## Open problem and Lean 4 formalization

The exact value of $\delta_*$ remains open in the rounded interval $[0.049, 0.0515]$, which spans about **0.25 percentage points**. We welcome community contributions to formalize the 128,387-box certificate in Lean 4, including the analytic reduction, outward-rounded exclusion inequalities, and coverage of the subdivision tree.
