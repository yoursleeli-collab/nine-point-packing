# Sharp Occupancy Thresholds and Asymptotic Stability for Nine Separated Points in an Equilateral Triangle

**Daxing Li** · Department of Mathematics, Western University, London, Ontario, Canada
Preprint and computational supplement v1.0.0 · 27 December 2026

This archive contains the LaTeX source and computational supplement. All figures are drawn by TikZ within the main file, which also contains the references. The mathematical argument is in the manuscript. The extra tests check finite calculations and identities.

## Quick start

After extraction, run these commands in the source directory.

    python3 check.py
    python3 verify.py

The first command runs the primary finite proof. The second runs that proof again, checks the numerical estimates for the comparison and preliminary bound, compiles and runs the free-corner C++ cross-check, compares the 45 surviving triples by name and runs three optional stability checks. A successful full run ends with “PASS the complete computational supplement”.

Use Python 3.10 or later with the standard library. The full suite requires a C++17 compiler named g++ or an alternative specified by the CXX environment variable. The tested setup used CPython 3.12.16 and GCC 14.2.0 on Linux. No network, numerical solver or third-party Python packages are needed. The executable is built in a temporary directory. Run the programs from the source folder so the import names resolve locally.

To typeset the manuscript, run each line in an installation of TeX Live with pdfLaTeX, Latin Modern, AMS packages, booktabs, TikZ, microtype, fancyhdr and hyperref.

    pdflatex -interaction=nonstopmode -halt-on-error Nine_Points_Thresholds.tex
    pdflatex -interaction=nonstopmode -halt-on-error Nine_Points_Thresholds.tex

The manuscript builds from a single LaTeX file. On Linux, use `sha256sum -c SHA256SUMS` in this directory to compare all 17 listed files with their recorded SHA-256 digests. This integrity check is separate from the computations.

## Proof dependencies

- Sections 2–4.1. The primary program (check.py) constructs the 12 closed kites, checks the 43 symmetry classes and uses exact integer subdivisions. It eliminates 33 classes at side 339/100, covering 175 triples, and verifies the coordinate bounds at rational upper end points. It proves membership and separation for the 28 initial patterns and the four further witnesses using rational polynomial arithmetic. See expected-check.txt.
- Sections 5–7. Explicit endpoint inequalities and dilation prove the classification. A surviving domain by itself does not prove existence. Occupancy in the closed medial triangle is recovered by assigning medial points first. The values for large occupancies use the cited smaller packing numbers.
- Section 4.1 and Section 8. The side comparison applies through 3.303. Lemma 1 controls the original points with a specified correspondence preserving the three medial indices. The helper check_comparison.py checks six choices of coordinates against the localization data, the derivative margins and scalar estimates.
- Sections 8.1–8.3. Lemma 2 and the constructed family give the explicit quadratic bounds and the sharp asymptotic coefficient 2. The constant 26 is used only to start the upper estimate. The exact best linear constant valid on the whole interval remains undetermined.

## Additional verification

The free-corner program audit.cpp tests 220 triples separately using all three barycentric coordinates. It shares the convexity argument with check.py and uses no symmetry reduction. Its expected output is expected-audit.txt. A manual run is possible with the following commands.

    g++ -std=c++17 -O3 -Wall -Wextra -pedantic audit.cpp -o audit
    ./audit > new-audit.txt
    diff -u expected-audit.txt new-audit.txt

The optional stability checks can also be run on their own.

    python3 stability/replay.py

- verify_lower.py works in three coordinates with sum w. For each pair it computes the gap in squared distance from 1 and proves nonnegativity on [0,9/40000] using degree-four Bernstein coefficients. It verifies both columns of the contact table, all 36 gaps, membership, displacements and the nearest point to the vacated vertex. The five coefficients in each log row are in ascending degree.
- verify_upper.py generates the 12 contact rows and 12 wall rows at the reference sites. It uses row names in dual_supports.json to solve for nonnegative multipliers over the ordered field implemented in field13.py. It rechecks each linear combination in all 18 entries, including the bound on the combined right side. The resulting 54 signed coordinate bounds imply Lemma 2 because the norm of a sum-zero displacement is at most its largest absolute coordinate. A numerical linear program suggested the row subsets. Only their exact reconstruction enters this check.
- global_cover.py uses a separate closed cover of the four half-sized triangles without moving corners. The three medial labels must be occupied. All 84 choices of three omitted outer labels are tested. A cell in a triangle of integer side N has lower ends a_i and widths 1 in three coordinates. It is intersected with the plane of sum N. Retain slacks N minus sum(a_i) equal to 1 or 2. These cells cover under doubling. A child with slack 0 or 3 can be replaced at a subdivision tie by a closed child of slack 1 or 2. Such a tie exists because the parent has slack 1 or 2. A label requires a maximal local barycentric weight. A cell can be discarded when that weight's upper bound falls below another lower bound. For two cells with lower ends a_i and b_i, separation at any w up to W = 3303/1000 requires the sum of (abs(a_i - b_i) + 1)^2 over the three axes to be at least 2N^2/W^2. Each summand bounds the corresponding squared difference. Iterated deletion preserves all feasible assignments. At N = 64, 82 choices are excluded. The other two choices are reflections. At N = 512 the error of the indicated correspondence is at most 3303/128000, which also suffices to choose the small solution of the quadratic inequality in Section 8.2.

These optional tests are independent of the proof's use of the primary finite localization. No proof-assistant formalization is claimed.

## Use of artificial intelligence

OpenAI’s ChatGPT assisted with exploring configurations, developing proof arguments and the sharpness construction, writing and testing the verification programs, searching the literature, and drafting and revising the paper. The geometric reductions and deductions from the computational checks are given in the manuscript. The author is responsible for the mathematical claims, code and references.
