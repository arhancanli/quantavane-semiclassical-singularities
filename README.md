# Uniform quantum energy inequalities and incompleteness from trapped surfaces in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, December 2026: `paper/main.tex`. Not peer reviewed.

## The question
Penrose's singularity theorem needs the null convergence condition, and quantum fields violate it. What they obey are quantum energy inequalities, lower bounds for averages. Averages over finite pieces of one null geodesic have no lower bound (Fewster, Roman 2003). So theorems of Penrose's type for quantum matter have started from a condition with a cutoff, from the generalised second law, or from quantum focusing, which are conjectures or assumptions.

## What was known before
- **C. J. Fewster, E.-A. Kontou** ([arXiv:2108.12668](https://arxiv.org/abs/2108.12668)): a theorem of Hawking's type, for timelike geodesics, from a quantum energy inequality. That the inequality holds on short times in its Minkowski form is assumed there. Their constants are explicit; ours are not. A constant time scale was their "initial plan"; they dropped it because it needs large initial contraction.
- **C. J. Fewster, T. A. Roman** ([gr-qc/0209036](https://arxiv.org/abs/gr-qc/0209036), [gr-qc/0507013](https://arxiv.org/abs/gr-qc/0507013)): null energy averaged along timelike curves is bounded below; its use for wormholes. **L. H. Ford, T. A. Roman** ([gr-qc/9510071](https://arxiv.org/abs/gr-qc/9510071)): short sampling times against the curvature.
- **C. J. Fewster, C. J. Smith** ([gr-qc/0702056](https://arxiv.org/abs/gr-qc/0702056)): absolute inequalities in curved spacetime for the scalar field. **E.-A. Kontou, K. D. Olum** ([arXiv:1410.0665](https://arxiv.org/abs/1410.0665)): explicit bounds to first order in the curvature.
- **J. R. Fliss** ([arXiv:2605.18964](https://arxiv.org/abs/2605.18964), May 2026) on a theorem of Penrose's type from the double smeared null energy condition: "to date this has not been achieved". We do not use double smearing.

## What this paper proves
All fields are free: massless minimally coupled scalar fields and Maxwell fields, N in number (a Maxwell field counts twice). L is the scale on which the metric is regular, measured with finitely many derivatives.
1. **Uniform inequality.** The energy inequality of Minkowski space holds in curved spacetime with a constant as close to the flat one as desired, for all Hadamard states, uniformly for all metrics that are close to flat on the sampling scale.
2. **Trapped surfaces.** In a globally hyperbolic solution of the semiclassical Einstein equation with a non-compact Cauchy surface and a closed trapped surface with expansions at most −θ₀, L falls to a multiple of (GN)^(1/5) θ₀^(−3/5), up to logarithms, within affine length 8/θ₀ along the normal null geodesics. If the geodesics that are long enough are regular on a larger scale, which may shrink linearly, then the solution is null geodesically incomplete.
3. **Curvature bound.** If the curvature and finitely many derivatives stay bounded on this scale at the points that exist, and there are no close causal returns, the solution is causally geodesically incomplete. For general metrics this is false.
4. **Contracting Cauchy surfaces.** The same with the scale (GN)^(1/4) H₀^(−1/2), as in the theorem of Fewster and Kontou.
5. **Limits** of semiclassical solutions as GN → 0, if the metrics converge together with finitely many derivatives, satisfy the null convergence condition.

## What it does not prove
- No incompleteness without one of the regularity or curvature hypotheses, and nothing about its nature: the solution may be extendible or end at a Cauchy horizon.
- The scales are not Planckian. They are much larger than the Planck length unless θ₀ is itself Planckian.
- The constants are universal but not explicit. The theorems cannot be applied to a given spacetime with numbers.
- Nothing about interacting fields, gravitons, massive fields in the timelike case, non-minimal coupling or Dirac fields.
- No example from collapse. The only example with GN > 0 is part of de Sitter space, for the theorems on trapped surfaces. For the theorem on contracting Cauchy surfaces, where the cosmological constant is zero, there is none.

## Programs
Python 3.9 or newer with numpy and sympy. Each ends with one line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1. No step of a proof rests on a program.

| Program | What it does |
|---|---|
| `constants.py` | the flat constants, the example metric, two eigenvalue problems, the numbers of the paper, the balance of the powers |
| `boosted_chart.py` | floating point tests of the lemma on boosted charts for random curvature tensors |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
