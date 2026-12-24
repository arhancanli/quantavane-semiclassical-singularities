"""Constants and one example of the paper. Exact parts with sympy, numerical parts with numpy. No proof rests on this program.
Ends with RESULT ALL CHECKS PASSED, or with RESULT CHECKS FAILED and exit code 1."""
import sys
import numpy as np, sympy as sp
bad = 0
def check(name, cond):
    global bad
    bad += not cond
    print(("ok      " if cond else "FAILED  ") + name)

# 1. The constant of Minkowski space, Theorem 7: c_V/4 * ||chi''||^2 with c_V = (1+v^2/3)/(4 pi^2)
w, X, v, c = sp.symbols("w X v c", positive=True)
check("angular mean of (1 - v cos)^2 is 1 + v^2/3", sp.simplify(sp.integrate((1 - v*c)**2, (c, -1, 1))/2 - 1 - v**2/3) == 0)
check("frequency integral of w^3 up to X is X^4/4", sp.integrate(w**3, (w, 0, X)) == X**4/4)
cV = (1 + v**2/3)/(4*sp.pi**2)
check("null vector: 1/(12 pi^2); tangent vector: 1/(16 pi^2)", sp.simplify(cV.subs(v, 1)/4 - 1/(12*sp.pi**2)) == 0 and sp.simplify(cV/4 - 1/(16*sp.pi**2)).subs(v, 0) == 0)

# 2. The metric dt^2 - dx^2 - (a^2+t^2) dOmega^2. Sign of the Ricci tensor: fixed by a universe with positive energy density + pressure.
def ricci(g, x):
    n = len(x); gi = g.inv()
    G = [[[sum(gi[i, l]*(sp.diff(g[l, j], x[k]) + sp.diff(g[l, k], x[j]) - sp.diff(g[j, k], x[l])) for l in range(n))/2 for k in range(n)] for j in range(n)] for i in range(n)]
    return sp.Matrix(n, n, lambda j, k: sp.simplify(sum(sp.diff(G[i][j][k], x[i]) - sp.diff(G[i][j][i], x[k]) + sum(G[i][i][l]*G[l][j][k] - G[i][k][l]*G[l][j][i] for l in range(n)) for i in range(n))))
t, x, th, ph, a = sp.symbols("t x theta phi a", positive=True); xs = [t, x, th, ph]
R0 = ricci(sp.diag(1, -t**2, -t**2*x**2, -t**2*x**2*sp.sin(th)**2), xs)
check("sign convention: scale factor t, flat slices, R_kk = 2/t^2 > 0", sp.simplify(R0[0, 0] + R0[1, 1]/t**2 - 2/t**2) == 0)
r = sp.sqrt(a**2 + t**2); R = ricci(sp.diag(1, -1, -r**2, -r**2*sp.sin(th)**2), xs)
check("R_tt = -2 a^2/(a^2+t^2)^2, R_xx = R_tx = 0", sp.simplify(R[0, 0] + 2*a**2/r**4) == 0 and R[1, 1] == 0 and R[0, 1] == 0)
check("sphere part r''/r + (1+r'^2)/r^2", sp.simplify(R[2, 2]/r**2 - sp.diff(r, t, 2)/r - (1 + sp.diff(r, t)**2)/r**2) == 0)
exp_ = sp.diff(sp.log(r**2), t)
check("expansion 2t/(a^2+t^2), equal to -1/a at t = -a", sp.simplify(exp_ - 2*t/(a**2 + t**2)) == 0 and sp.simplify((2*t/(a**2 + t**2)).subs(t, -a) + 1/a) == 0)
check("control: R_tt is not +2 a^2/(a^2+t^2)^2", sp.simplify(R[0, 0] - 2*a**2/r**4) != 0)

# 3. Lowest eigenvalue of -d^2/dx^2 + x^4 (oscillator basis)
n = 128; k = np.arange(n); q = np.diag(np.sqrt(k[1:]/2), 1); q = q + q.T
p2 = 2*np.diag(k + 0.5) - q@q; m = n - 8
e0 = np.linalg.eigvalsh((p2 + np.linalg.matrix_power(q, 4))[:m, :m])[0]
check("lowest eigenvalue of -d^2 + x^4: %.7f, printed 1.0604" % e0, abs(e0 - 1.0603621) < 1e-6)

# 4. Clamped beam: cos(z) cosh(z) = 1
lo, hi = 4.0, 5.0
for _ in range(80):
    mid = (lo + hi)/2
    lo, hi = (mid, hi) if np.cos(mid)*np.cosh(mid) < 1 else (lo, mid)
z4 = lo**4
check("clamped beam: z = %.4f, z^4 = %.2f > 500.5" % (lo, z4), abs(lo - 4.7300) < 5e-5 and z4 > 500.5)
bulk = z4/(2*np.pi)
check("Section 4: %.1f and %.1f, printed 79.7 and 15.5" % (bulk, np.sqrt(3*bulk)), round(bulk, 1) == 79.7 and round(np.sqrt(3*bulk), 1) == 15.5)
check("Proposition 12: 250 kappa_0 = %.2f G N, printed 53.05" % (500/(3*np.pi)), round(500/(3*np.pi), 2) == 53.05 and z4/2 > 250)

# 5. Proposition 12 on some intervals: kappa_0 d^4/ds^4 - 2 a^2/(a^2+s^2)^2 with clamped ends, a = 1 (finite differences)
def low(kappa0, d, s0, M=300):
    h = d/M; s = s0 + h*np.arange(1, M)
    D = 6*np.eye(M-1) - 4*np.eye(M-1, k=1) - 4*np.eye(M-1, k=-1) + np.eye(M-1, k=2) + np.eye(M-1, k=-2); D[0, 0] = D[-1, -1] = 7
    return np.linalg.eigvalsh(kappa0*D/h**4 - np.diag(2/(1 + s**2)**2))[0]
check("a^2 = 250 kappa_0, intervals of length a: form not negative", all(low(1/250, 1, s) > 0 for s in (-1, -0.5, 0, 0.7)))
check("control: a^2 = 1000 kappa_0 violates it", low(1/1000, 1, -0.5) < 0)
check("control: an interval of length 12 a violates it", low(1/250, 12, -6) < 0)

# 6. Formulas (57) to (61) of Fewster and Kontou for mass zero, as evaluated in Section 1.5
fk = 2*np.sqrt(4.77e5/(2*np.pi)*3*6/5)
check("threshold %.3g (G N)^(1/2)/T_0^2, printed 1.05e3" % fk, abs(fk - 1.05e3) < 5)

# 7. Numbers in Section 1.4
lP, r0 = 1.616255e-35, 3e3
val = lP**0.4*r0**0.6
check("l_P^(2/5) r_0^(3/5) = %.2e m, printed 1.5e-12" % val, abs(val - 1.5e-12) < 0.05e-12)
f1 = (1 + abs(np.log(1.0)) + abs(np.log(lP/r0)))**0.3; f2 = (1 + 2*abs(np.log(lP/r0)))**0.3
check("logarithmic factor %.1f to %.1f, printed 'about four'" % (f1, f2), 3 < f1 < 5 and 3 < f2 < 5)

# 8. The powers in Section 3: windows cost g/(L^3 b), the width costs b^2/L^4, both against theta_0^2 = 1
def L_min(g):
    b = np.logspace(-16, 0, 4000); lo, hi = 1e-9, 1.0
    for _ in range(70):
        mid = np.sqrt(lo*hi)
        lo, hi = (lo, mid) if np.min(g/(mid**3*b) + b**2/mid**4) < 1 else (mid, hi)
    return hi
power = np.log(L_min(1e-20)/L_min(1e-25))/np.log(1e5)
check("power of G N: %.4f, must be 1/5" % power, abs(power - 0.2) < 0.005)
check("control: it is not 1/4 or 1/8", abs(power - 0.25) > 0.02 and abs(power - 0.125) > 0.02)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
sys.exit(1 if bad else 0)
