# Lightlike completeness does not imply completeness of closed Lorentzian manifolds

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
On a closed Lorentzian manifold a geodesic may run off in finite time. Is it enough to look at the lightlike geodesics: if all of them are complete, are all geodesics complete? **Alfonso Romero** and **Miguel Sánchez** raised this question (J. Math. Phys. 34 (1993) 3768–3774). It is the open question (Q1) in the survey of **Anna Maria Candela** and Miguel Sánchez ([arXiv:math/0610144](https://arxiv.org/abs/math/0610144), Remark 3.45): “A lightlike complete compact indefinite manifold is complete.” They add that “there are tracks suggesting that (Q1) is not true”. In two reviews and in a later paper the statement is also called a conjecture.

On closed surfaces the answer is yes, see the [companion paper](https://github.com/arhancanli/quantavane-lorentzian-surfaces-completeness). In every dimension n ≥ 3 it is no.

## The example
Let μ = (1+√5)/2. On ℝ³ with coordinates (s, x, y) take the metric

    g = ds² − μ^(−2s) dx² − 2 cos(πs) dx dy + μ^(2s) sin²(πs) dy².

It is invariant under (s, x, y) → (s+1, μx, −y/μ) and under a lattice of translations of (x, y). So it lives on a closed 3-manifold M, the bundle of 2-tori over the circle with monodromy (1 1; 1 0).

- **Theorem 1.** All lightlike and all timelike geodesics of (M, g) are complete. The geodesic from the origin with velocity ∂_s − ∂_y is spacelike and incomplete. The initial vectors of incomplete spacelike geodesics contain a non-empty open set. Products of M with closed Riemannian manifolds give examples in all dimensions n ≥ 4.

The proof takes one page: along a geodesic s′² = E + F(s), and F(n) = (−1)ⁿ 2kl − l² μ^(−2n) at the integers, with constants k and l.

## Further results
- **Theorem 2.** For a suitable function Ω > 0 on the same manifold the metric Ωg is lightlike complete and has an incomplete timelike geodesic.
- **Proposition 3.** If a Lorentzian metric on a torus bundle over the circle depends on the base point only, then lightlike completeness implies timelike completeness.
- **Theorem 4.** Suppose that the lightlike geodesic flow has a positive homogeneous first integral that is Hölder continuous with exponent 1/2. Then the metric, and every metric conformal to it, is complete.
- **Proposition 5.** In dimension three every metric that is globally conformal to a flat Lorentzian metric on a closed manifold is complete. The proof uses theorems of Y. Carrière, D. Fried, W. Goldman and Y. Kamishima. For tori and nilmanifolds this was known (M. Sánchez, 1995).

## What is not shown
- The questions (Q2) and (Q3) of Candela and Sánchez, on warped products and on metrics conformal to a complete one, are not answered: g is itself spacelike incomplete.
- Only Lorentzian metrics are treated, not other indefinite signatures.
- We do not know whether a closed Lorentzian manifold can be lightlike and spacelike complete and have an incomplete timelike geodesic, or whether it can be timelike complete and lightlike incomplete.
- Whether such examples are stable under small changes of the metric.
- Proposition 5 in dimension four and higher.

The original text of the paper of Romero and Sánchez from 1993 was not available to us; we follow the later surveys and the reviews in zbMATH. The search for earlier work was limited; Section 2.3 of the paper says what was looked at. We make no claim of priority.

Closed Lorentzian manifolds contain closed timelike curves. They are not models of physical spacetimes.

## Program
The proofs are by hand and do not use a computer. `programs/checks.py` (Python 3.9 or newer, sympy; a few seconds) checks the identities of the paper with exact symbolic computation: signature and invariance of g, the equation for s along geodesics, the equations for Ωg, and the algebra in the proof of Proposition 5. As an illustration in floating-point arithmetic it follows the incomplete geodesic of Theorem 1, whose life time is 3.0872…, and some lightlike and timelike geodesics for comparison. It contains controls, wrong versions that it has to reject. The estimates are not checked by a program.

    cd programs
    pip install sympy==1.14.0
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
