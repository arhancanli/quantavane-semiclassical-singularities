Programs for "Uniform quantum energy inequalities and incompleteness from trapped surfaces in semiclassical gravity"
(Arhan Canli, Quantavane), version 2.0
https://github.com/arhancanli/quantavane-semiclassical-singularities

Python 3.9 or newer with numpy and sympy (python3 -m pip install numpy sympy). Run them inside this folder.
The last line is RESULT ALL CHECKS PASSED, or RESULT CHECKS FAILED and exit code 1.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
Each program contains controls: wrong statements that it has to reject. No step of a proof in Sections 2 to 6 rests on a program.
In Section 7 the numerical values of the bounds for mu, delta_0 and ||Psi''|| rest on program 3.

1. python3 constants.py
   Exact (sympy): the constants of the inequality in Minkowski space, the Ricci tensor and the expansions of the example metric.
   Floating point: the two eigenvalue problems, the clamped beam bound of Proposition 12 on some intervals, the threshold computed
   from formulas (57) to (61) of Fewster and Kontou for mass zero, the numbers of Section 1.4, the balance of the powers in Section 3.
   Controls: a wrong sign, a metric that is too large, an interval that is too long, two wrong powers.
2. python3 boosted_chart.py
   Floating point tests of Lemma 11 for a random curvature tensor: the estimates for the components of the metric perturbation, its size
   in the boosted chart, the curve and the null field in this chart by integration of the geodesic equation.
   Controls: a symmetric tensor without the curvature symmetries, and a field with a wrong component.
3. python3 explicit_constants.py   (standard library only)
   Section 7. Upper bounds for |Phi(0)|, |b_2|, mu(r) and delta_0(eps): sums, products and quotients of non-negative decimal numbers, rounded upward.
   Exact: the test function (1-x^2)^2. Floating point: ||Psi''||, the sum in the proof of Theorem 15, the sizes in Section 7.6, Corollary 16.
   Controls: eps = 0.2, a system without the rotation of the frame, a threshold that is too small, the Planck length in the logarithm, a constant eps in Corollary 16.
   In the output F(0), m and eta stand for Phi at coincidence, mu and zeta in the paper.
4. python3 explicit_formulas.py
   Lemma 17 against the original double integral on a shifted contour (floating point); de Sitter space with rational numbers; the scale factor t^(2/3);
   the bounds of Lemma 18 by another method (a linear system on a complex circle, Fourier transform).
   Controls: a wrong sign of a logarithm, 5 in the place of 6, a term of first order, wrong signs in de Sitter space.
