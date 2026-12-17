# Six colours suffice for every unit-distance graph with at most 10,824 vertices or 330,103 edges

Marlon Moenius, Stanford University

This repository contains a proof, with exact computer checks of its finite inequalities, that every finite unit-distance graph in the plane with at most 330,103 edges, or with at most 10,824 vertices, has a proper colouring with six colours. It is a living repository and will be updated when the bounds improve. Last updated 17 December 2026.

## The problem

The chromatic number of the plane is the least number of colours with which the points of the Euclidean plane can be coloured so that no two points at distance exactly one have the same colour. It is at most 7, by a colouring with regular hexagons of diameter slightly below one, and at least 6 by a preprint of 23 September 2026 [4], for which a formal verification in Lean has been reported. So it is 6 or 7. By the de Bruijn–Erdős theorem [5] it is 7 exactly when some finite unit-distance graph is not six-colourable. Here a unit-distance graph is a finite set of points in the plane together with some of the pairs at distance one as edges.

This raises a finite question: how small can a unit-distance graph be that is not six-colourable, if one exists? All bounds below are inclusive. A bound of N edges means that every unit-distance graph with at most N edges is six-colourable, so that a seven-chromatic one, if it exists, has at least N + 1 edges. The same convention applies to vertices.

## Current bounds

| quantity | bound | theorem in [proof.md](proof.md) | checker in verify/ |
|---|---:|---|---|
| edges | 330,103 | Theorem B, §§5–8 | `verify_blend.py` (independent: `independent_b.py`) |
| vertices | 10,824 | Theorem C, §§9–12 | `verify_vertex.py` (independent: `independent_c.py`) |

Equivalently, a seven-chromatic unit-distance graph, if one exists, has at least 10,825 vertices and at least 330,104 edges.

Theorem A (§§1–4, `verify_edge.py`, independent: `independent_a.py`) proves the weaker edge bound 262,370 by a shorter argument on which Theorems B and C build. Section 12.5 also gives a criterion that does not use crossing numbers: every unit-distance graph with n vertices and m edges satisfying 43747179845 n + 1283774822 m < 10^15 is six-colourable.

## Earlier bounds

| source | vertices | edges |
|---|---:|---:|
| Pritikin 1998 [6] | 6,197 | |
| Parts 2020 [7] | 6,992 | |
| de Grey and Parts 2023 [8] (numerical estimates) | 6,455 | 232,645 |
| O'Neill, Kirkby et al., 24 November 2026 [1] | 10,689 | 245,510 |
| this repository, 17 December 2026 | 10,824 | 330,103 |

The figures before 2026 are as summarized in [1]. The previous record is that of [1], whose Theorems 1 and 2 give 10,689 vertices and 245,510 edges. On the related question for five colours, a five-chromatic unit-distance graph with 449 vertices and 2,198 edges is given in [9], and [10] claims that a finite unit-distance graph that is not five-colourable exists with fewer than TREE(3) vertices.

## Method

Each proof places a fixed periodic pattern of six labels on the plane at a uniformly random rotation and translation, and bounds the expected number of failures by a sum over the angular gaps between consecutive edges at each vertex. The plane is cut into columns of width about 1.846. In a middle strip of each column a vertex may take either of two labels, chosen after the placement, and §1.2 shows that these choices never conflict with each other. If the expected number of failures is less than one, some placement gives a proper six-colouring. Theorem B combines two different failure counts, one at the middle strips and one at the column axes, with weights 0.439 and 0.561. Theorem C also counts vertices close to the axes and passes from edges to vertices with a crossing-number inequality, as in [1].

## Status

[proof.md](proof.md) is a complete proof written by the author. It has not been peer reviewed. The finite inequalities are machine-checked in exact integer and rational arithmetic, without floating point, and the analytic steps have been read line by line in four separate reviews, one of them blind, none of which found a gap. Each main checker has an independent recomputation written separately, which reaches the same cut.

Theorem C uses one input from the literature: the inequality cr(G) ≥ 6m − (266/9)(n − 2) for simple graphs with n ≥ 3 vertices and m edges, due to Büngener and Kaufmann [2] and Büngener, Franz, Kaufmann and Pfister [3], in the form stated in [1, Theorem 26]. Theorems A and B and the weighted criterion above do not use it.

What is not claimed: nothing about the chromatic number of the plane or about the whole plane. The results do not decide whether a non-six-colourable finite unit-distance graph exists. They only bound the size of one. Each bound comes from a positive expected cost per edge or vertex, so this method cannot reach all finite graphs.

## Replaying the checks

Requirements: Python 3.8 or later, standard library only (tested with Python 3.9 and 3.11). No network access, packages, solvers or floating-point arithmetic are used.

```sh
sh verify/verify_all.sh
sh verify/verify_all.sh | diff - verify/expected_output.txt   # no output means identical
shasum -a 256 -c SHA256SUMS                                     # or: sha256sum -c SHA256SUMS
```

`verify_all.sh` runs 12 cases and ends with the line `All 12 cases behaved as expected.` and exit status 0. It took 23 seconds with Python 3.11 and 32 seconds with Python 3.9 on an Apple M2 Max laptop, and no process used more than 30 MB of memory. The cases are:

| case | command (in verify/) | required result |
|---|---|---|
| Theorem A at the bound | `python3 -B verify_edge.py --edges 262370` | accepts, exit 0 |
| Theorem A at bound + 1 | `python3 -B verify_edge.py --edges 262371` | rejects, exit 1 |
| Theorem B at the bound | `python3 -B verify_blend.py --edges 330103` | accepts, exit 0 |
| Theorem B at bound + 1 | `python3 -B verify_blend.py --edges 330104` | rejects, exit 1 |
| Theorem C at the bound | `python3 -B verify_vertex.py --vertices 10824` | accepts, exit 0 |
| Theorem C at bound + 1 | `python3 -B verify_vertex.py --vertices 10825` | rejects, exit 1 |
| Theorem A, independent | `python3 -B independent_a.py` | completes, exit 0 |
| Theorem B, independent | `python3 -B independent_b.py` | completes, exit 0 |
| Theorem C, independent | `python3 -B independent_c.py` | completes, exit 0 |
| negative control | verify_edge.py with the lower bound 3.14159 for pi replaced by 3.14160 | fails |
| negative control | verify_blend.py with M = 0.00795 replaced by 0.00700 (no longer a majorant) | fails |
| negative control | verify_vertex.py with the crossing constant 266/9 replaced by 267/9 | fails |

A rejection at bound + 1 only means that the certificate is exhausted. It says nothing about any graph. The last control shows that the vertex bound depends on the exact constant 266/9 of the crossing inequality: with 267/9 the budget at 10,824 vertices is no longer met.

## Contents

- `README.md`: this file.
- `proof.md`: the proof of Theorems A, B and C.
- `verify/verify_edge.py`, `verify/verify_blend.py`, `verify/verify_vertex.py`: exact checkers for Theorems A, B and C. Each takes the target number of edges or vertices as an argument.
- `verify/independent_a.py`, `verify/independent_b.py`, `verify/independent_c.py`: independent recomputations of the same arithmetic by a different route.
- `verify/verify_all.sh`, `verify/expected_output.txt`: the full replay and its expected output.
- `LICENSE` (MIT, code), `LICENSE-docs` (CC BY 4.0, text), `SHA256SUMS`.

## Updates

- 17 December 2026. First public version. Every unit-distance graph with at most 330,103 edges (Theorem B) or at most 10,824 vertices (Theorem C) is six-colourable.

## References

[1] C. O'Neill, M. Kirkby et al., Six colours suffice for every unit-distance graph with at most 10,689 vertices or 245,510 edges, 24 November 2026. https://charlesponeill.com/maths-releases/hadwiger-nelson/hadwiger-nelson.pdf

[2] A. Büngener and M. Kaufmann, Improving the crossing lemma by characterizing dense 2-planar and 3-planar graphs, J. Graph Algorithms Appl. 29 (2025), 143–174. https://doi.org/10.7155/jgaa.v29i3.3000

[3] A. Büngener, J. Franz, M. Kaufmann and M. Pfister, A first view on the density of 5-planar graphs, GD 2026, LIPIcs 396 (2026), 33:1–33:17. https://doi.org/10.4230/LIPIcs.GD.2026.33

[4] The Euclidean plane is not five-colorable, preprint dated 23 September 2026. https://github.com/openai/math/blob/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026/paper.pdf

[5] N. G. de Bruijn and P. Erdős, A colour problem for infinite graphs and a problem in the theory of relations, Indag. Math. 13 (1951), 371–373.

[6] D. Pritikin, All unit-distance graphs of order 6197 are 6-colorable, J. Combin. Theory Ser. B 73 (1998), 159–163.

[7] J. Parts, What percent of the plane can be properly 5- and 6-colored?, arXiv:2010.12668 (2020).

[8] A. D. N. J. de Grey and J. Parts, On lower bounds of the order of k-chromatic unit distance graphs, arXiv:2303.14714 (2023).

[9] M. J. H. Heule and P. Przybocki, From two heptagrams to a 449-vertex 5-chromatic unit-distance graph, arXiv:2611.28518 (21 November 2026). https://arxiv.org/abs/2611.28518

[10] Hadwiger–Nelson Quantitative Extraction Collaboration, manuscript, 8 December 2026. https://github.com/elliotglazer/hadwiger-nelson-tree3/blob/main/manuscript/main.pdf

## License

The code is released under the MIT License (`LICENSE`). The text of README.md and proof.md is released under CC BY 4.0 (`LICENSE-docs`).

## Use of AI tools

AI systems were used extensively in developing the arguments, drafting the text and writing the checking scripts. The independent recomputations in verify/ were written separately from the main checkers. All mathematical claims are the author's responsibility.
