# Sharp Occupancy Thresholds and Asymptotic Stability for Nine Separated Points in an Equilateral Triangle

**Daxing Li** · Department of Mathematics, Western University, London, Ontario, Canada
Preprint and computational supplement v1.1.0 · 27 December 2026

This archive contains the LaTeX source and computational supplement. All figures are drawn by TikZ within the main file, which also contains the references. The mathematical argument is in the manuscript. The extra tests check finite calculations and identities.

## Quick start

After extraction, run these commands in the source directory.

    python3 check.py
    python3 verify.py

The first command runs the primary finite proof. The second runs that proof again, checks the numerical estimates for the comparison and preliminary bound, compiles and runs the free-corner C++ cross-check, compares the 45 surviving triples by name and runs three supplementary stability checks. A successful full run ends with “PASS the complete computational supplement”.

Use Python 3.10 or later with the standard library. The full suite requires a C++17 compiler named g++ or an alternative specified by the CXX environment variable. The tested setup used CPython 3.12.16 and GCC 14.2.0 on Linux. No network, numerical solver or third-party Python packages are needed. The executable is built in a temporary directory. Run the programs from the source folder so the import names resolve locally.

## Rebuild the paper

Use TeX Live with pdfLaTeX, the AMS article class (amsart), AMS math fonts, Latin Modern, geometry, booktabs, TikZ, microtype and hyperref. The figures and bibliography are included in the single source file. From this directory run

    latexmk -pdf -interaction=nonstopmode -halt-on-error Nine_Points_Thresholds.tex

Alternatively run the following command three times, until cross-references settle.

    pdflatex -interaction=nonstopmode -halt-on-error Nine_Points_Thresholds.tex

The PDF is created in this directory. For a repository update after editing, copy it to the repository root and refresh SHA256SUMS in the supplement. On Linux, sha256sum -c SHA256SUMS in this directory checks all 17 entries. This file-integrity check is separate from the mathematical calculations.

## Proof dependencies

- Section 3 and Appendix A.2. The primary program (check.py) verifies all 28 initial patterns and the four additional witnesses, with exact edge tests and algebraic signs. The witnesses establish existence. A retained domain alone is only a necessary condition.
- Sections 4 and 5 and Appendices A and B. The geometric reductions justify corner normalization and the deletion rule. The primary program computes 43 orbits of 220 triples, eliminates 33 orbits covering 175 triples at side 339/100, and verifies four sets of coordinate enclosures. See expected-check.txt.
- Sections 6 and 7. Endpoint inequalities and dilation complete the pattern classification. Assigning medial points first handles the shared boundaries. Some occupancy thresholds use cited classical packing numbers.
- Section 4.1 and Lemma 8.1. The side comparison holds through 3.303. The helper check_comparison.py checks the six frames in Table 8 and rational margins for the preliminary matching estimate. The preliminary bound 26 applies to the original points with the three medial indices preserved.
- Sections 8.1–8.3. The contact argument in Lemmas 8.2 and 8.3 and the construction in Proposition 8.5 give the bounds in Theorem 3. The three further checks below support the proof.
- Section 9.3. Corollary 9.1 uses the Tarski–Seidenberg theorem to show that a second-order limit exists. The code does not compute its value or prove the limiting argument.

## Additional verification

The free-corner program audit.cpp tests 220 triples separately using all three barycentric coordinates. It shares the convexity argument with check.py and uses no symmetry reduction. Its expected output is expected-audit.txt. A manual run is possible with the following commands.

    g++ -std=c++17 -O3 -Wall -Wextra -pedantic audit.cpp -o audit
    ./audit > new-audit.txt
    diff -u expected-audit.txt new-audit.txt

The supplementary stability checks can also be run on their own.

    python3 stability/replay.py

- verify_lower.py works in three coordinates with sum w. For each pair it computes the gap in squared distance from 1 and proves nonnegativity on [0,9/40000] using degree-four Bernstein coefficients. It verifies both columns of the contact table, all 36 gaps, membership, displacements and the nearest point to the vacated vertex. The five coefficients in each log row are in ascending degree.
- verify_upper.py generates the 12 contact rows and 12 wall rows at the reference sites. It uses row names in dual_supports.json to solve for nonnegative multipliers over the ordered field implemented in field13.py. It rechecks each linear combination in all 18 entries, including the bound on the combined right side. The resulting 54 signed coordinate bounds imply Lemma 8.3 because the norm of a sum-zero displacement is at most its largest absolute coordinate. A numerical linear program suggested the row subsets. Only their exact reconstruction enters this check.
- global_cover.py uses a separate closed cover of the four half-sized triangles without moving corners. The three medial labels must be occupied. All 84 choices of three omitted outer labels are tested. A cell in a triangle of integer side N has lower ends a_i and widths 1 in three coordinates. It is intersected with the plane of sum N. Retain slacks N minus sum(a_i) equal to 1 or 2. These cells cover under doubling. A child with slack 0 or 3 can be replaced at a subdivision tie by a closed child of slack 1 or 2. Such a tie exists because the parent has slack 1 or 2. A label requires a maximal local barycentric weight. A cell can be discarded when that weight's upper bound falls below another lower bound. For two cells with lower ends a_i and b_i, separation at any w up to W = 3303/1000 requires the sum of (abs(a_i - b_i) + 1)^2 over the three axes to be at least 2N^2/W^2. Each summand bounds the corresponding squared difference. Iterated deletion preserves all feasible assignments. At N = 64, 82 choices are excluded. The other two choices are reflections. At N = 512 the error of the indicated correspondence is at most 3303/128000, which also suffices to choose the small solution of the quadratic inequality in Section 8.2.

These supplementary tests are independent of the proof's use of the primary finite localization. No proof-assistant formalization is claimed.

## Use of artificial intelligence

OpenAI’s ChatGPT assisted with exploring configurations, developing proof arguments and the sharpness construction, writing and testing the verification programs, searching the literature, and drafting and revising the paper. The assistance included the semialgebraic argument in Corollary 9.1. The geometric reductions and deductions from the computational checks are given in the manuscript. The author is responsible for the mathematical claims, code and references.
