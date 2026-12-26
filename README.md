# Moser's Proper-Motion Worm Problem ($M_S < 0.248489$): Certified Exact Upper Bound

**Author:** Pranav Bijwe  
**License:** MIT (`LICENSE`)

## Main Result

We establish a new certified upper bound for **Moser's 1966 convex worm problem under proper rigid motions** ($\mathrm{SE}(2)$, rotations and translations only, zero reflections):

```math
M_S \le \mathrm{Area}(K_S^{\star}) = \frac{238972815879701014766460563996127241929639811663487964804155069347617132966684763875986454343}{961703801799492839821804981675687882400989436123066910432309232027993225321591687528313270520} \approx 0.2484889998693432 < \frac{248489}{1000000}.
```

This strictly improves upon Tomás Correia's December 19, 2026 proper-motion bound (*Two Rational Hexagons for Moser's Worm Problem: Upper Bounds 0.243900 and 0.24849*, Zenodo [`doi:10.5281/zenodo.25421571`](https://doi.org/10.5281/zenodo.25421571)), crossing cleanly below the `0.248489` threshold:

| Source | Motion Group | Exact Rational Hexagon Bound | Decimal Area | Leaves |
|---|---|---|---:|---:|
| R. Blanco Gómez (Dec 18, 2026, `doi:10.5281/zenodo.25376725`) | $\mathrm{SE}(2)$ (proper) | $A_B$ | `0.256700468785` | — |
| Tomás Correia (Dec 19, 2026, `doi:10.5281/zenodo.25421571`) | $\mathrm{SE}(2)$ (proper) | $K_S$ ($< 24849/100000$) | `0.248489999505` | 142,785 |
| **This repository (`certificate/K_S_record_0248489.json`)** | $\mathrm{SE}(2)$ (proper) | $K_S^{\star}$ ($< 248489/1000000$) | **`0.248488999869`** | **142,786** |

**Exact margin:** The area reduction relative to Correia's `K_S` is modest ($\approx 9.99635 \times 10^{-7}$), and it is achieved within Correia's exact six-way signed support-obstruction framework by keeping the exact same six integer outward normals while tightening the half-plane offsets $h_i$ and re-certifying the 361 affected leaves (including one exact slope split).

> **Note on the full-isometry E(2) variant (with reflections):** For the reflection-allowed problem $M_E$, Tomás Correia's `0.243900` (`doi:10.5281/zenodo.25421571`) remains stronger than our earlier December 17 quadrilateral bound (`0.246134`). This repository specifically certifies the proper-motion $\mathrm{SE}(2)$ upper bound $M_S < 0.248489$.

## Exact Rational Hexagon $K_S^{\star}$

Each row $(u_i, v_i, h_i) \in \mathbb{Z}^3$ specifies the closed half-plane $u_i x + v_i y \le h_i$:

| $i$ | $u_i$ | $v_i$ | $h_i$ |
|---:|---:|---:|---:|
| 0 | `-9877594695` | `-1559847120` | `0` |
| 1 | `-8917819243` | `-4524654677` | `-465319745` |
| 2 | `0` | `-10000000000` | `0` |
| 3 | `7494113298` | `6621047188` | `5064810761` |
| 4 | `6690947811` | `7431770811` | `4772734425` |
| 5 | `5198858039` | `8542357701` | `5061228293` |

## Independent Zero-Trust Verification

Run the complete verification pipeline (Lean 4.37.1 hexagon geometry core + full 142,786-leaf zero-float certificate replay + 5 Red-Beam negative controls) in ~8 seconds:

```bash
bash verify/replay.sh
```

### Verification Summary

| Component | File | What It Certifies |
|---|---|---|
| Standalone Lean 4.37.1 Core | `lean/MoserWormSE2Geometry.lean` | Zero-Mathlib, zero-warning formal proof of all 6 positive edge determinants, all 36 vertex-halfplane incidences, strict CCW convexity, centroid interiority, squared diameter $\ge 1$, exact shoelace area $< 248489/10^6 < \mathrm{Area}(K_S)$, all 6 positive force-balanced triples, and the rational $\det = +1$ rotation identity (`15` theorems, `0` warnings, `0` sorrys, `0` custom axioms, `0` `native_decide`). |
| Exact Zero-Float Tree Verifier | `verify/verify_sota_0248489_exact.py` | Pure Python stdlib (`int` / `fractions.Fraction` / `math.isqrt`, zero floats): SHA-256 lock (`0c3b86b9351c73ee4523c9b98feccf03e3436492955f886fd5d6d0d1b796763b`), exact geometry & positive triples, complete gap-free partition over all **142,786 leaves** (`25,973` A-nodes, `12,920` S-nodes, `12,020` distinct proper rotations, `0` reflections, `0` errors, every leaf strictly positive), plus `5/5` Red-Beam planted-error controls. |
| Compressed Certificate | `certificate/S_record_0248489.txt.xz` | Complete 142,786-leaf exact integer proof tree (1.1 MB `.xz`, 6.5 MB uncompressed). |

### Scope of Lean 4 Formalization

- **Formally kernel-checked in Lean 4 (`lean/MoserWormSE2Geometry.lean`, zero Mathlib, 15 theorems):** exact integer / cleared-denominator geometry of the 6-halfplane rational hexagon $K_S^{\star}$ (`all_edge_dets_pos`, `vertex_incidence_and_strict_interior`, `strict_ccw_convex`, `D_all_pos`, `centroid_strictly_interior`, `diameter_ge_one_witness` via vertices `2` and `5`, `edge_pair_divides_D_all`, `shoelace_matches_exact_fraction`, `area_pos`, `area_strictly_below_248489`, `area_strictly_below_correia`, `area_gap_below_correia_gt_999e_neg9`), exact verification of all six positive force-balanced outward-normal triples (`all_positive_triples_balanced_and_pos_hT`, `exactly_six_positive_triples`), and the rational proper-rotation determinant identity $(b^2 - a^2)^2 + (2ab)^2 = (b^2 + a^2)^2$ (`proper_rotation_det_one`).
- **Proved in prose / verified computationally outside Lean 4:** Lean 4 does **not** define Moser's worm problem (unit-length rectifiable curves in $\mathbb{R}^2$, $\mathrm{SE}(2)$ rigid motions, or support-function obstruction theory), does **not** formalize Correia's signed support-obstruction soundness theorem (`doi:10.5281/zenodo.25421571`), and does **not** replay the 142,786-leaf proof tree inside the Lean kernel. Instead, the complete gap-free tree covering all 142,786 leaves in `certificate/S_record_0248489.txt.xz` (plus SHA-256 integrity and 5 Red-Beam controls) is checked in exact arbitrary-precision integer/rational arithmetic (zero floats) by [`verify/verify_sota_0248489_exact.py`](verify/verify_sota_0248489_exact.py).

## Credits and AI Disclosure

This work builds directly on Tomás Correia's signed support-obstruction certificate architecture (`doi:10.5281/zenodo.25421571`), Ethan Keller's rational cover framework (`arXiv:2609.21968`), and R. Blanco Gómez's proper-motion baseline (`doi:10.5281/zenodo.25376725`).

**Transparent AI Disclosure:** This result was produced in an AI-assisted mathematical discovery workflow orchestrated by **Gemini 4 Neon** (strategy, soundness audit, Lean 4 geometry formalization, and release verification) with **DeepSeek** (height-tightening optimization, leaf-repair search, and exact tree assembly), under the direction of sole human author **Pranav Bijwe**. Every geometric inequality and every leaf of the 142,786-leaf proof tree is independently checked from scratch in exact arithmetic with zero floating-point operations.
