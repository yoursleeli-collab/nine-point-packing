**Daxing Li** · Department of Mathematics, Western University

*Sharp Occupancy Thresholds and Asymptotic Stability for Nine Separated Points in an Equilateral Triangle*

This preprint revises [v1.0.0](https://github.com/yoursleeli-collab/nine-point-packing/releases/tag/v1.0.0). The three main theorems and the first-order stability coefficient 2 remain unchanged.

## Changes in v1.1.0

- The AMS-style manuscript states all three theorems in the introduction. Numbered lemmas isolate the geometric reductions, finite exclusions and stability estimates.
- Section 8.3 gives the moving-corner construction in Proposition 8.5. Section 9.3 proves existence of the second-order coefficient and bounds it between 3 and 54. Its exact value remains open.
- Appendices A and B describe the exact arithmetic, list the 33 excluded orbits and record the localization bounds and coordinate frames.
- The verification algorithms and mathematical tests are unchanged. The supplement updates the section references, one diagnostic message and the checksums.

## Files

- **Nine_Points_Thresholds.pdf** contains the revised preprint.
- **Nine_Points_Source.zip** contains the LaTeX source, programs, exact certificates, expected outputs and instructions.
- **SHA256SUMS** gives the digests of those two files.

Extract the supplement into an empty folder and run `python3 verify.py` there with Python 3.10 or later and a C++17 compiler such as `g++`. A successful run ends with `PASS the complete computational supplement`.

This is a computer-assisted preprint. The checks address specific finite and algebraic steps. The paper contains the analytic proofs, including the argument for Corollary 9.1, and describes the use of ChatGPT. No Lean verification is claimed.
