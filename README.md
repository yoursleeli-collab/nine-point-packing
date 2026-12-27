# Sharp Occupancy Thresholds and Asymptotic Stability for Nine Separated Points in an Equilateral Triangle

**Daxing Li** · Department of Mathematics, Western University, London, Ontario, Canada

Preprint v1.1.0 · 27 December 2026 · [First release (v1.0.0)](https://github.com/yoursleeli-collab/nine-point-packing/releases/tag/v1.0.0)

[Read the paper](Nine_Points_Thresholds.pdf) · [LaTeX source](supplement/Nine_Points_Thresholds.tex) · [Computational supplement](supplement/README.md) · [Citation](CITATION.cff)

This revision uses the AMS article format. All three theorems are stated in Section 1. The lower-bound construction remains in Section 8.3. Appendices A and B describe the verification method and record the finite calculations.

How large must an equilateral triangle be for nine points, each pair at least one unit apart, to have three points in the central triangle? The central **medial triangle** joins the three side midpoints and includes its boundary. All nine points are free to move.

![Three equilateral triangles with nine points each. As the side length grows from 3 to about 3.154701 and 3.302776, one, two and three red points lie in the shaded medial triangle.](assets/occupancy.png)

*At the second threshold one red point is a side midpoint. At the third threshold all three red points lie on the medial boundary.*

## Results

1. **Occupancy.** Theorem 1 determines the least side length for each medial count from zero through nine. For two points it is $2+2/\sqrt{3}$. For three it is $c=(3+\sqrt{13})/2$. At $c$ the packing with three medial points is unique up to symmetry.
2. **Classification.** Theorem 2 classifies assignments to twelve closed kites for $3\leq w\leq 3.39$. A transition near $3.282183$ changes the admissible assignments while the maximum medial count remains two. A point on a shared boundary can give more than one assignment.
3. **Stability.** Among packings with at least three medial points at side $w=c+\varepsilon$, let $S(w)$ be the largest optimal matching error to the dilated extremizer. For each packing, minimize the maximum point displacement over all bijections and triangle symmetries. Theorem 3 gives

$$
2\varepsilon+3\varepsilon^2\le S(c+\varepsilon)\le 2\varepsilon+54\varepsilon^2
\qquad (0\le\varepsilon\le 3.303-c).
$$

The ratio $S(c+\varepsilon)/\varepsilon$ tends to **2** from above. Corollary 9.1 uses semialgebraic projection to show that the second-order coefficient exists.

$$
S(c+\varepsilon)=2\varepsilon+\beta\varepsilon^2+o(\varepsilon^2),\qquad 3\leq\beta\leq54.
$$

The exact value of $\beta$ and the best linear bound on the entire interval remain open.

## Reproduce the calculations

Use Python 3.10 or later and a C++17 compiler compatible with `g++`. The checks run offline using only the Python standard library. From the repository root, run

```sh
python3 supplement/verify.py
```

The final line should read `PASS the complete computational supplement`. To use another compiler, set `CXX` to its executable name or path. To run only the primary Python checks, use `python3 supplement/check.py`.

| Check | What to compare |
| --- | --- |
| [Primary subdivision](supplement/check.py) | 43 symmetry classes, 33 excluded at side 3.39, four sets of localization bounds, and exact constructions |
| [Free-corner cross-check](supplement/audit.cpp) | 220 triples tested without symmetry reduction, 175 excluded, and the same 45 retained by name |
| [Side comparison](supplement/check_comparison.py) | Coordinate ranges, derivative bounds and estimates used in Sections 4.1 and 8 |
| [Stability checks](supplement/stability/replay.py) | 36 pairwise gaps, 54 signed coordinate bounds and a separate cover of 84 label choices |

Survival of a cell is a necessary condition. The constructions establish existence. The geometric reductions, endpoint inequalities and limiting argument appear in the paper. This computer-assisted proof has no claimed proof-assistant formalization.

The [supplement instructions](supplement/README.md) describe the checks and how to rebuild the paper with pdfLaTeX. The [verification workflow](.github/workflows/verify.yml) checks file integrity and runs the suite on pushes, pull requests and manual dispatches.

## Release files

Run `python3 tools/package.py` to copy the included PDF and package the verified supplement files in `dist/`. The script writes `Nine_Points_Thresholds.pdf`, `Nine_Points_Source.zip` and their `SHA256SUMS`. It does not run the mathematical checks or compile LaTeX. On Linux, run `(cd dist && sha256sum -c SHA256SUMS)` to check these two files.

## Citation and disclosure

Daxing Li (2026). *Sharp Occupancy Thresholds and Asymptotic Stability for Nine Separated Points in an Equilateral Triangle*. Preprint, version 1.1.0. Please identify the supplement version when citing the calculations.

OpenAI’s ChatGPT assisted with mathematical exploration, proof development, the sharpness construction, programming, testing, literature searches and writing. The author is responsible for the claims, code and references. See the disclosure immediately before the references in the paper.
