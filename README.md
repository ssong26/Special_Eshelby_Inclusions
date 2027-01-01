# The strong Eshelby conjecture for eigenstresses with two equal principal values: inclusions inside the matched ellipsoid and special classes of shapes

[![Verify](https://github.com/ssong26/Special_Eshelby_Inclusions/actions/workflows/verify.yml/badge.svg)](https://github.com/ssong26/Special_Eshelby_Inclusions/actions/workflows/verify.yml)

Siyuan Song. Paper: [`paper/special_inclusions.pdf`](paper/special_inclusions.pdf), source [`paper/special_inclusions.tex`](paper/special_inclusions.tex).
Problem: [Physics Commons PC-90197](https://openrsi.foundation/openrsi-physics/commons/p/PC-090197/), proposed by X. Zhang and Z. Cui.

## Result

An inclusion in an infinite isotropic elastic solid carries a uniform eigenstress with principal values k1 = k2 ≠ k3, and the strain inside is uniform. Must the inclusion be an ellipsoid? Let c = k1(1-2ν)/(k3-k1). The question is open for -1 < c < 1/2.

The inclusion is a bounded connected Lipschitz domain. It may be tilted with respect to the x3-axis, and its aspect ratio is not restricted. It is an ellipsoid in each of these cases (z is the coordinate along the x3-axis, y the other two):

- **Theorem 1.1.** -1 < c < 0, and the inclusion is contained in its matched ellipsoid, which is determined by the interior potential including its constant term.
- **Theorem 1.2.** Every c, and the inclusion is { a z² + z B(y) + D(y) + l(y,z) < 1 } with a > 0, B and l linear, and D continuous, even and homogeneous of degree two (not necessarily a polynomial).
- **Theorem 1.3.** c ≤ 0, and the inclusion is the origin together with { Q4 + Q3 < Q2 }, Qi homogeneous polynomials of degree i, Q2 and Q4 positive.
- **Theorem 1.4.** Every c, and the inclusion is bounded by a sextic surface P6(x) = |x|⁴ with a positive homogeneous polynomial P6.
- **Theorem 1.5.** Every c, and the inclusion is star-shaped with radial function R, where R⁻² on the unit sphere is a positive quadratic form plus spherical harmonics of two consecutive even degrees n, n+2 (n ≥ 4) and orders at most n-1 in absolute value.

These are partial results. General inclusions that stick out of the matched ellipsoid are not covered. The conjecture remains open for -1 < c < 1/2.

Lubarda and Markenscoff (Int. J. Solids Struct. 35 (1998) 3405-3411) stated, for a given uniform eigenstrain, that inclusions bounded by polynomial surfaces of degree higher than two or by nonconvex surfaces do not have uniform strain. This statement includes the cases of Theorems 1.3-1.5 and part of Theorem 1.2. We could not follow one step of their argument and give proofs; see Section 1.3 of the paper.

## Contents

| Folder | Content |
|---|---|
| `paper/` | the paper |
| `checks/`, `outputs/` | programs and their output: numerical checks of formulas (not part of the proofs), and the exact rational tables and determinant used in the proof of Theorem 1.4 |
| `log.md` | work log |

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh

## AI use and review status

The author chose the problem and the direction of the work. The mathematics was found by AI systems: Theorem 1.1 by Claude Opus 5.6 (Claude Code); Theorems 1.2-1.5 by GPT-6.3 Astra Medium (chat interface); the extension of Theorem 1.2 to c = 0, -1, -2, ... by GPT-6.3 Astra Light (chat interface) while it tested the manuscript. Claude Opus 5.6 derived the proofs again and wrote the text and the programs. Gemini Neon, GPT-6.3 Astra Light and separate sessions of Claude Opus 5.6 tested the manuscript and found no error in the theorems. The author has not checked the proofs or the text. The full statement is in the paper. The paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code (`checks/`, scripts): Apache-2.0, see [`LICENSE`](LICENSE). Paper and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
