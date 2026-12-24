Programs for "Uniform quantum energy inequalities and incompleteness from trapped surfaces in semiclassical gravity"
(Arhan Canli, Quantavane), version 3.3
https://github.com/arhancanli/quantavane-semiclassical-singularities

Python 3.9 or newer with numpy and sympy, which brings mpmath (python3 -m pip install numpy sympy). Run them inside this folder.
The last line is RESULT ALL CHECKS PASSED, or RESULT CHECKS FAILED and exit code 1.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
Each program contains controls: wrong statements that it has to reject. No step of a proof in Sections 2 to 6 or in Section 11 rests on a program.
In Section 7 the numerical values of the bounds for mu, delta_0 and ||Psi''|| rest on program 3, in Section 8 those for mu^, delta^_0, the values at coincidence, B and theta on program 5,
in Section 9 the two integrals in the proof of Proposition 27(b) on program 7, in Section 10 the values in Lemmas 38 and 39 and those of D on program 8.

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
5. python3 null_constants.py   (standard library only)
   Section 8. Upper bounds rounded upward: mu^, delta^_0 (16 cells), the logarithm, the renormalisation terms, the windows with offset 0.003 (B, A, L, theta), the start, the sum (33),
   the conditions on G N theta_0^2, Corollary 23, the example 1/theta_0 = 3 km.
   Controls: eps = 0.12, a false printed value, the sum at 38 in the place of 39.6.
6. python3 null_formulas.py
   Exact fractions: formula (23) in R^2 x S^2, R x S^3 and for the scale factor t^(2/3), the Gauss-Bonnet identity. Floating point: Lemma 24 against sums over modes in Minkowski space, de Sitter
   space and R x S^3 (the last one tests the logarithm and the remainder); mu^ and delta^_0 on a circle in the complex plane; B from the differential equations; the cancellation (31) for random tensors.
   Controls: 1/80 in the place of 1/60, 45/90 in the place of 37/90, a wrong coefficient of the logarithm, a wrong constant, 38 in the place of 39.6.
7. python3 examples.py   (numpy)
   Section 9. Exact fractions: the coefficient 1/7680 in Lemma 30, the norms and the factors 4.40, 4.82, 3.64, 1.98. Floating point: density and pressure of the radiation universe
   (quadrature over the modes, two temperatures, four times) and of the open universe (nine cases) against the Einstein tensor, the two integrals in the proof of Proposition 27(b), the numbers of Proposition 29.
   Controls: a wrong coefficient, half of the vacuum term, the vacuum term with the opposite sign, a norm that is too small, an energy that is too large, K = 4/t_3^2.
8. python3 maxwell_constants.py   (standard library only)
   Section 10. Upper bounds rounded upward: the values at coincidence, mu_T, mu_N, D (16 cells), the coefficients of the logarithm, Corollary 35, the size for one Maxwell field, the scalar value at eps = 0.06.
   Controls: eps = 0.1, the scalar operator in the place of the one on one-forms, an unknown base derivative that would spoil the result if it were used.
   With the argument "float" it gives a quick look without proof.
9. python3 maxwell_formulas.py   (mpmath)
   Section 10. Exact Hadamard coefficients of one-forms in de Sitter space, R x S^3 and R^2 x S^2; limits with 80 digits. The trace, the known energy densities, the closed form against direct differentiation, G_1.
   Controls: de Sitter space without the conserving term, a wrong combination in G_1.
10. python3 maxwell_second.py   (numpy)
   Section 10, floating point. The potential of the operator on one-forms on the four-sphere by finite differences; the bounds of program 8 by another method.
   Controls: a doubled quadratic term, the scalar operator in the place of the one on one-forms.
