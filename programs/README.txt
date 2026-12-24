Programs for "Uniform quantum energy inequalities and incompleteness from trapped surfaces in semiclassical gravity"
(Arhan Canli, Quantavane), version 1.0
https://github.com/arhancanli/quantavane-semiclassical-singularities

Python 3.9 or newer with numpy and sympy (python3 -m pip install numpy sympy). Run them inside this folder.
The last line is RESULT ALL CHECKS PASSED, or RESULT CHECKS FAILED and exit code 1.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
Each program contains controls: wrong statements that it has to reject. No step of a proof rests on a program.

1. python3 constants.py
   Exact (sympy): the constants of the inequality in Minkowski space, the Ricci tensor and the expansions of the example metric.
   Floating point: the two eigenvalue problems, the clamped beam bound of Proposition 12 on some intervals, the threshold computed
   from formulas (57) to (61) of Fewster and Kontou for mass zero, the numbers of Section 1.4, the balance of the powers in Section 3.
   Controls: a wrong sign, a metric that is too large, an interval that is too long, two wrong powers.
2. python3 boosted_chart.py
   Floating point tests of Lemma 11 for a random curvature tensor: the estimates for the components of the metric perturbation, its size
   in the boosted chart, the curve and the null field in this chart by integration of the geodesic equation.
   Controls: a symmetric tensor without the curvature symmetries, and a field with a wrong component.
