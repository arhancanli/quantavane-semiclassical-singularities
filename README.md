# Uniform quantum energy inequalities and incompleteness from trapped surfaces in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, December 2026, version 3.0: `paper/main.tex`. Not peer reviewed.

## The question
Penrose's singularity theorem needs the null convergence condition, and quantum fields violate it. What they obey are quantum energy inequalities, lower bounds for averages. Averages over finite pieces of one null geodesic have no lower bound (Fewster, Roman 2003). So theorems of Penrose's type for quantum matter have started from a condition with a cutoff, from the generalised second law, or from quantum focusing, which are conjectures or assumptions.

## What was known before
- **C. J. Fewster, E.-A. Kontou** ([arXiv:2108.12668](https://arxiv.org/abs/2108.12668)): a theorem of Hawking's type, for timelike geodesics, from a quantum energy inequality. That the inequality holds on short times in its Minkowski form is assumed there; they announced work on an absolute version, without a reference state (p. 7 and 18). Their constants are explicit; ours are explicit only for the scalar field (items 6 and 7 below). A constant time scale was their "initial plan"; they dropped it because it needs large initial contraction.
- **C. J. Fewster, T. A. Roman** ([gr-qc/0209036](https://arxiv.org/abs/gr-qc/0209036), [gr-qc/0507013](https://arxiv.org/abs/gr-qc/0507013)): null energy averaged along timelike curves is bounded below; its use for wormholes. **L. H. Ford, T. A. Roman** ([gr-qc/9510071](https://arxiv.org/abs/gr-qc/9510071)): short sampling times against the curvature.
- **C. J. Fewster, C. J. Smith** ([gr-qc/0702056](https://arxiv.org/abs/gr-qc/0702056)): absolute inequalities in curved spacetime for the scalar field. **E.-A. Kontou, K. D. Olum** ([arXiv:1410.0665](https://arxiv.org/abs/1410.0665)): explicit bounds to first order in the curvature; for the null energy along timelike curves in [arXiv:1507.00297](https://arxiv.org/abs/1507.00297), without numerical factors.
- **B. Freivogel, E.-A. Kontou, D. Krommydas** ([arXiv:2012.11569](https://arxiv.org/abs/2012.11569), Section 4.2, eq. (92)): a theorem of Penrose's type **with numbers** for evaporating black holes, from an assumed energy condition (the smeared null energy condition).
- **J. R. Fliss** ([arXiv:2605.18964](https://arxiv.org/abs/2605.18964), May 2026) on a theorem of Penrose's type from the double smeared null energy condition: "to date this has not been achieved". We do not use double smearing.

## What this paper proves
All fields are free: massless minimally coupled scalar fields and Maxwell fields, N in number (a Maxwell field counts twice). L is the scale on which the metric is regular, measured with finitely many derivatives.
1. **Uniform inequality.** The energy inequality of Minkowski space holds in curved spacetime with a constant as close to the flat one as desired, for all Hadamard states, uniformly for all metrics that are close to flat on the sampling scale.
2. **Trapped surfaces.** In a globally hyperbolic solution of the semiclassical Einstein equation with a non-compact Cauchy surface and a closed trapped surface with expansions at most −θ₀, L falls to a multiple of (GN)^(1/5) θ₀^(−3/5), up to logarithms, within affine length 8/θ₀ along the normal null geodesics. If the geodesics that are long enough are regular on a larger scale, which may shrink linearly, then the solution is null geodesically incomplete.
3. **Curvature bound.** If the curvature and finitely many derivatives stay bounded on this scale at the points that exist, and there are no close causal returns, the solution is causally geodesically incomplete. For general metrics this is false.
4. **Contracting Cauchy surfaces.** The same with the scale (GN)^(1/4) H₀^(−1/2), as in the theorem of Fewster and Kontou.
5. **Limits** of semiclassical solutions as GN → 0, if the metrics converge together with finitely many derivatives, satisfy the null convergence condition.
6. **Explicit constants, timelike geodesics (new in version 2.0, Section 7)**, only for massless minimally coupled scalar fields and the component S(γ′,γ′) of the inequality along a timelike geodesic γ itself, S = T − gT/2. If γ has length ρ, |∇ʲRiem| ≤ K^(1+j/2) for j ≤ 5 in a parallel frame near γ, there are no close causal returns, ρ²K ≤ 0.15, and 0.0079 |log(ρ/√2 ℓ₀)| + 1.56 |c₃| + 0.95 |c₄| ≤ 0.31, then the average is at least twice the (negative) bound of Minkowski space. ℓ₀, c₃, c₄ describe the renormalisation freedom; the inequality for them is a hypothesis. Consequence for Λ = 0: if a Cauchy surface contracts at a rate H₀ ≥ 177.3 (GN)^(1/2) K, and its normal geodesics that are long enough are regular in this sense on the scale ρ = (0.15/K)^(1/2), from ρ/2 before the surface on, then no future timelike curve from it is longer than 6/H₀ + 2ρ (also GNK ≤ 4.8·10⁻⁸).
7. **Explicit constants, null energy and trapped surfaces (new in version 3.0, Section 8)**, only for massless minimally coupled scalar fields. (a) For a parallel null field k along a timelike geodesic of length ρ with ρ²K ≤ 0.08, |∇ʲRiem| ≤ K^(1+j/2) for j ≤ 8 in a parallel frame near it and no close causal returns, the average of T(k,k) is bounded below by (1+δ) times the constant of Minkowski space; δ ≤ 0.011, 0.065, 0.14 for ρ²K = 0.04, 0.07, 0.08, plus ρ⁴K² (0.0137 |log(ρ/√2 ℓ₀)| + 34.1 |c₃| + 19.5 |c₄|). (b) If the normal null geodesics of a closed trapped surface with expansions at most −θ₀ are regular in a similar sense (Definition 20) for K with
   K^(−1/2) ≥ 6.67 (1+δ)^(1/5) (GN)^(1/5) θ₀^(−3/5), and (1+δ) GN θ₀² ≤ 3·10⁻⁵⁰, then a globally hyperbolic solution with a non-compact Cauchy surface is null geodesically incomplete: one of these geodesics is shorter than 5.6/θ₀. For N = 1, c₃ = c₄ = 0, ℓ₀ the Planck length and 1/θ₀ = 3 km the length on the right is 10.2 pm (11.3 pm if δ were 1), about 6·10²³ Planck lengths. A second form has 7.1 β^(3/20) with β = 1 + |c₃| + |c₄| + |log| and no smallness condition on these numbers.

## What it does not prove
- No incompleteness without one of the regularity or curvature hypotheses, and nothing about its nature: the solution may be extendible or end at a Cauchy horizon.
- The scales are not Planckian. They are much larger than the Planck length unless θ₀ is itself Planckian.
- Outside items 6 and 7 the constants are universal but not explicit: for Maxwell fields, for averages along other curves, and in the general theorem on trapped surfaces (item 2). Those theorems cannot be applied to a given spacetime with numbers. Item 7 is not item 2 with numbers: its hypotheses neither imply those of item 2 nor follow from them.
- The 10 pm in item 7 are the order of magnitude that the method gives, not a prediction. The constants are not optimal, and θ₀ depends on the choice of a time direction along the surface. In the Schwarzschild metric with radius 3 km the curvature reaches this scale at about 0.7 micrometres, so there the hypothesis is expected to fail for classical reasons. The theorem does not say that real black holes contain a singularity.
- The bounds on five and eight derivatives of the curvature in items 6 and 7 are additional hypotheses. The semiclassical equation does not give them.
- Nothing about interacting fields, gravitons, massive fields in the timelike case, non-minimal coupling or Dirac fields.
- No example from collapse, and none with matter. For item 7(b) we know no example at all, not even a trivial one. For items 2 and 3 on trapped surfaces the example with GN > 0 is part of de Sitter space. For the theorem on contracting Cauchy surfaces and its explicit version, where the cosmological constant is zero, we know only a trivial one: the vacuum inside a light cone of Minkowski space, where the stress tensor is zero.

## Programs
Python 3.9 or newer with numpy and sympy. Each ends with one line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1. No step of a proof in Sections 2 to 6 rests on a program; in Sections 7 and 8 the numerical values of the bounds do.

| Program | What it does |
|---|---|
| `constants.py` | the flat constants, the example metric, two eigenvalue problems, the numbers of the paper, the balance of the powers |
| `boosted_chart.py` | floating point tests of the lemma on boosted charts for random curvature tensors |
| `explicit_constants.py` | the numbers of Section 7: upper bounds with decimal arithmetic rounded upward (standard library only) |
| `explicit_formulas.py` | the exact formulas of Section 7 against the original integral, de Sitter space with rational numbers, a second computation of the bounds |
| `null_constants.py` | the numbers of Section 8: upper bounds with decimal arithmetic rounded upward (standard library only) |
| `null_formulas.py` | Section 8: the coefficient of the logarithm in three exact spacetimes, the closed form against sums over modes in Minkowski space, de Sitter space and R x S^3, a second computation of the bounds |

## Versions
3.0 (December 2026): new Section 8 with explicit constants for the null energy and for trapped surfaces (Theorems 21 and 22, Corollary 23). All statements, numbers and theorem numbers of versions 1.0 and 2.0 are unchanged; sentences that said that these constants are not explicit are corrected. 2.0 (December 2026): new Section 7 with explicit constants (Theorems 14 and 15). Numbers and statements of Theorems 1 to 7 and of all other results of version 1.0 are unchanged. 1.0: 24 December 2026.

## Search for earlier work
Citing papers of the main sources (INSPIRE), arXiv lists of October to December 2026, HAL, DataCite, names of GitHub repositories. Not searched: MathOverflow, Semantic Scholar, the preprint server Hexagon, branches of repositories. No statement on priority is made.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
