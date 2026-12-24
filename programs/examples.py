"""Section 9 of "Uniform quantum energy inequalities and incompleteness from trapped surfaces in semiclassical gravity",
version 3.1 (Arhan Canli, Quantavane): examples with matter.  python3 examples.py   (numpy)

Exact (fractions): the coefficient 1/7680 in Lemma 30, the norms and the factors 4.40, 4.82, 3.64, 1.98.
Floating point: density and pressure of the radiation universe by quadrature over the modes and of the open universe in closed
form, against the Einstein tensor; the two integrals in the proof of Proposition 27(b); the numbers of Proposition 29.
Controls: wrong statements that have to be rejected."""
import sys
from fractions import Fraction as F
from math import factorial, pi, sqrt, exp, cosh, sinh, tanh, cos, tan, log
import numpy as np

bad = 0
b0 = 1 / (1440 * pi ** 2)

def check(name, ok, info=""):
    global bad
    bad += (not ok)
    print(("ok      " if ok else "FAILED  ") + name + (("   " + info) if info else ""))

def control(name, ok_of_wrong_statement, info=""):
    """a wrong statement: it must not pass"""
    check("control rejected: " + name, not ok_of_wrong_statement, info)

def trap(f, x):
    return float(np.sum((f[1:] + f[:-1]) * np.diff(x)) / 2)

# ---------------------------------------------------------------- 1. Lemma 30: power series in v = (s-s')^2/4 at tau = 1
print("1. Lemma 30, coefficient of the vacuum part (exact)")
n = 4
def mul(a, b): return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(n)]
def power(a, r):            # a[0] = 1, r a fraction
    out = [F(1)] + [F(0)] * (n - 1)
    for k in range(1, n):
        out[k] = sum((r * j - (k - j)) * a[j] * out[k - j] for j in range(1, k + 1)) / k
    return out
root = power([F(1), F(-1), F(0), F(0)], F(1, 2))                       # (ss')^(1/2) = (1-v)^(1/2)
J = mul(root, [F(1), F(1, 3), F(1, 5), F(1, 7)])                       # Jacobi field / (s-s')
psi = power(J, F(-3, 2))
def root5(k):               # coefficient of v^k in (1-v)^(1/2)
    c = F(1)
    for i in range(k): c = c * (F(1, 2) - i) / (i + 1) * (-1)
    return c
g = [-root5(k + 1) for k in range(n)]                                  # (1-root)/v
z = [2 * c for c in mul(root, g)]                                      # a a'(eta-eta')^2/(s-s')^2, starts with 1
zinv = power(z, F(-1))
d = [psi[k] - zinv[k] for k in range(n)]
check("z starts with 1", z[0] == 1)
check("terms of order 0 and 1 cancel", d[0] == 0 and d[1] == 0)
c4 = d[2] / 16                                                         # v^2 = (s-s')^4/16, D_0 = (s-s')^2 c4 /(4 pi^2)
check("D_0 = (s-s')^2/(4 pi^2 7680 tau^4)", c4 == F(1, 7680), str(c4))
# rho = 2 w0, w0 = c4/(4 pi^2), X = 1/4: rho/X^2 * pi^2 = 1/960
check("energy density of the vacuum part = X^2/(960 pi^2)", 2 * c4 / 4 * 16 == F(1, 960))
control("coefficient 1/7000", c4 == F(1, 7000))

# ---------------------------------------------------------------- 2. norms (exact)
print("2. Norms of the two functions with prescribed values (exact)")
def dpoly(p): return [k * p[k] for k in range(1, len(p))]
def sq01(p): return sum(p[i] * p[j] * F(1, i + j + 1) for i in range(len(p)) for j in range(len(p)))
P = [F(4), F(0), F(-6), F(0), F(4), F(0), F(-1)]
tail = [F(1, 3), F(4, 5), F(36, 7), F(576, 9)]                         # squares of the derivatives of s^-2 on (1, infinity)
join, N = [], []
q_ = P
for k in range(4):
    join.append(sum(q_)); N.append(sq01(q_) + tail[k]); q_ = dpoly(q_)
check("zeta joins s^-2 with three derivatives", join == [1, -2, 6, -24])
check("squared norms <= 8.395, 11.083, 58.515, 585.15", all(a <= F(b) for a, b in zip(N, ("8.395", "11.083", "58.515", "585.15"))), ", ".join("%.4f" % float(a) for a in N))
check("|zeta^|_1 < 4.40 and int p^2|zeta^| < 4.82", 4 * N[0] * N[1] < F("4.40") ** 4 and 4 * N[2] * N[3] < (4 * F("4.82")) ** 4)
control("|zeta^|_1 < 4.38 from the same estimate", 4 * N[0] * N[1] < F("4.38") ** 4)
H = [F(1), F(4), F(8), F(32, 3)]                                       # h = H(x) exp(-2x) for x > 0, exp(2x) for x < 0
M = []
for k in range(4):
    left = F(4) ** k / 4
    right = sum(H[i] * H[j] * F(factorial(i + j)) / F(4) ** (i + j + 1) for i in range(len(H)) for j in range(len(H)))
    M.append(left + right)
    check("h: derivative %d continuous at the join" % k, H[0] == F(2) ** k)
    dH = dpoly(H) + [F(0)]
    H = [dH[i] - 2 * H[i] for i in range(len(H))]
check("squared norms of h = 35/2, 10, 24, 160", M == [F(35, 2), 10, 24, 160])
check("|h^|_1 < 3.64 and int p^2|h^| < 1.98", M[0] * M[1] < F("3.64") ** 4 and M[2] * M[3] < (4 * F("1.98")) ** 4)

# ---------------------------------------------------------------- 3. radiation universe by quadrature over the modes
print("3. Radiation universe: density and pressure of the state against the Einstein tensor (s_2 = 1, G N = 1)")
p = np.concatenate([np.linspace(1e-4, 4, 6001), np.linspace(4, 150, 60001)[1:]])
def Si(b):
    grid = np.linspace(0, 30, 30001); hh = grid[1]
    f = np.ones_like(grid); f[1:] = np.sin(grid[1:]) / grid[1:]
    df = np.zeros_like(grid); df[1:] = np.cos(grid[1:]) / grid[1:] - np.sin(grid[1:]) / grid[1:] ** 2
    prim = np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2) * hh]) - df * hh * hh / 12
    out = np.interp(b, grid, prim); big = b >= 30; x = b[big]
    out[big] = pi / 2 - (1 - 2 / x**2 + 24 / x**4 - 720 / x**6) / x * np.cos(x) - (1 - 6 / x**2 + 120 / x**4) / x**2 * np.sin(x)
    return out
def zetahat(p):
    b = 2 * p; outer = np.cos(b) - b * (pi / 2 - Si(b)); inner = np.zeros_like(b)
    small = b < 0.6; x = b[~small]; poly = np.array([float(c) for c in P])
    for j in range(7):                                                 # repeated partial integration
        v1 = poly.sum(); v0 = poly[0]
        inner[~small] += (v1 * [np.sin(x), np.cos(x), -np.sin(x), -np.cos(x)][j % 4] - v0 * [0, 1, 0, -1][j % 4]) / x ** (j + 1)
        poly = np.array([k * poly[k] for k in range(1, len(poly))]) if len(poly) > 1 else np.array([0.0])
    x = b[small]
    inner[small] = sum((-1) ** j * x ** (2 * j) / factorial(2 * j) * (4 / (2*j+1) - 6 / (2*j+3) + 4 / (2*j+5) - 1 / (2*j+7)) for j in range(9))
    return 4 / pi * (inner + outer)
zh = zetahat(p); l1 = trap(abs(zh), p) + abs(zh[0]) * p[0]; l2 = trap(p**2 * abs(zh), p)
check("the transform reproduces s^-2 at s = 1, 1.7, 4", all(abs(s*s*(trap(zh * np.cos(2*p*s), p) + zh[0]*p[0]) - 1) < 1e-4 for s in (1.0, 1.7, 4.0)))
check("true values below the bounds", l1 < 4.40 and l2 < 4.82, "%.3f, %.3f" % (l1, l2))
yy = np.linspace(-.5, .5, 1201); tent = lambda x: np.where(abs(x) < .5, 2 * (1 - 2 * abs(x)), 0)      # phi = tent * tent
xx = np.linspace(-1, 1, 201); ph = np.array([trap(tent(yy) * tent(v - yy), yy) for v in xx])
c1 = trap(abs(xx) * ph, xx); phhat = np.sinc(2 * p / 4 / pi) ** 4
def part(nn, mm, eta, a):
    """classical bilinear part of the stress tensor for real m; kappa = 0"""
    nu = 1 / eta; w = 1 / (2 * pi**2); c, s = np.cos(2*p*eta), np.sin(2*p*eta)
    q = trap(w * p * (nn + mm * c), p); tt = trap(w * p**3 * (nn - mm * c), p); gg = trap(w * p**3 * (nn + mm * c), p)
    kin = tt - 2 * nu * trap(-w * p * p * mm * s, p) + nu**2 * q
    return (kin + gg) / (2 * a**4), (kin - gg / 3) / (2 * a**4)
def radiation(Theta, anomaly):
    c = (Theta**2 / 12 + b0 * l1) / c1
    n1 = 2 * pi * c * phhat / p**3; m2 = -2 * pi**2 * b0 * zh / p
    eT = pi**2 * Theta**4 / 30; e = eT + trap(p**3 * (n1 + abs(m2)), p) / (2 * pi**2)
    C = e * 8 * pi / 3; worst = 0
    for s in (1.0, 1.5, 3.0, 8.0):
        a = sqrt(C) * s; r1, P1 = part(n1, -n1, -s, a); r2, P2 = part(abs(m2), m2, -s, a)
        qT = Theta**2 / 12; rT = (2 * eT + qT / s**2) / (2 * a**4); PT = (2 * eT / 3 + qT / s**2) / (2 * a**4)
        X = C / a**4; rA = anomaly * X**2 / (960 * pi**2)
        worst = max(worst, abs((r1 + r2 + rT + rA) / (3 * X / (8 * pi)) - 1), abs((P1 + P2 + PT + 5 / 3 * rA) / (X / (8 * pi)) - 1))
    return worst
for Theta in (2.0, 0.0):
    w = radiation(Theta, 1.0); check("temperature %g: density and pressure at four times" % Theta, w < 1e-4, "largest relative error %.1e" % w)
w = radiation(0.0, 0.5); control("half of the vacuum term", w < 1e-4, "error %.1e" % w)
e0 = b0 * (1.51 * 4.40 + 4.82)
check("s_2^4 e_0 < 8.1e-4, t_2 >= 0.0412 (GN)^(1/2)", e0 < 8.1e-4 and sqrt(8.1e-4 * 2 * pi / 3) < 0.0412, "%.3e, %.4f" % (e0, sqrt(8.1e-4 * 2 * pi / 3)))

print("4. Proposition 27(b), lower bound")
x = np.linspace(1, 9.5, 200001); G = np.poly1d([1, -1])**3 * np.poly1d([-1, 9.5])**3
I5 = trap(G(x) / x**5, x); K3 = sqrt(pi / 16 * sqrt(trap(G.deriv(2)(x)**2, x) * trap(G.deriv(3)(x)**2, x)))
check("integral >= 30.2, root <= 1710", I5 >= 30.2 and K3 <= 1710, "%.3f, %.1f" % (I5, K3))
rhs = lambda e1: 2 / pi**2 * (sqrt(2 * pi**2 * e1) * 1710 + 2 * pi**2 * e1 * 2 * 4.25**6)
check("e_1 = 1e-9 is too small", rhs(1e-9) < 24 * b0 * 30.2, "%.5f < %.5f" % (rhs(1e-9), 24 * b0 * 30.2))
check("t_2 >= 4e-5 (GN)^(1/2)", sqrt(2 * pi / 3 * 1e-9) > 4e-5)
control("e_1 = 2e-9 is too small", rhs(2e-9) < 24 * b0 * 30.2)

# ---------------------------------------------------------------- 5. open universe
print("5. Open universe (G N = 1)")
def opened(al, eta, anomaly=1.0):
    A = sqrt(al * 8 * pi / 3); a = A * cosh(eta); t = tanh(eta); X = -A * A / a**4; Ga = 2 * b0 + al + b0; sq = 1 / cosh(eta)**2
    q = 34 * b0 - Ga + b0 * sq - Ga * exp(2 * eta) - 30 * b0; e = 2 * b0 - 3 * b0
    dq = -2 * b0 * sq * t - 2 * Ga * exp(2 * eta); ddq = b0 * (4 * t * t * sq - 2 * sq * sq) - 4 * Ga * exp(2 * eta)
    tt = e + ddq / 4; gg = e - ddq / 4 + q; kin = tt - t * dq + t * t * q; rA = anomaly * X * X / (960 * pi**2)
    return max(abs(((kin + gg) / (2 * a**4) + rA) / (3 * X / (8 * pi)) - 1), abs(((kin - gg / 3) / (2 * a**4) + 5 / 3 * rA) / (X / (8 * pi)) - 1))
w = max(opened(al * b0, eta) for al in (20, 3, 0.1) for eta in (-3.0, -4.0, -6.0))
check("density and pressure, nine cases", w < 1e-9, "largest relative error %.1e" % w)
w = opened(20 * b0, -3.0, -1.0)      # the vacuum term is small here, so the control uses the tolerance of the test
control("vacuum term with the opposite sign", w < 1e-9, "error %.1e" % w)
check("A^2 = GN/(27 pi) is alpha = 20 b_0", abs(3 / (8 * pi) / (27 * pi) / (20 * b0) - 1) < 1e-12)
check("moments: 23 e^-6 <= 0.058, 1 + 0.058*3.64 <= 1.22, 0.5 + 0.058*1.98 <= 0.62", 23 * exp(-6) <= .058 and 1 + .058 * 3.64 <= 1.22 and .5 + .058 * 1.98 <= .62)
check("b_0(5 - tanh^2) solves the equation with E = -4 b_0", abs(tanh(-1.) * (-2 * b0 * tanh(-1.) / cosh(1.)**2) - (1 + tanh(1.)**2) * b0 * (5 - tanh(1.)**2) - (-8 * b0 + 3 * b0 / cosh(1.)**4)) < 1e-15)

# ---------------------------------------------------------------- 6. Proposition 29
print("6. Proposition 29")
c = [0.25]
for j in range(5): c.append(c[-1] * sqrt((2 + j)**2 + (4 + j)**2 / 4))
printed = [.25, .708, 2.77, 13.9, 84.5, 610]
check("derivatives of the curvature, comoving frame", all(a <= b for a, b in zip(c, printed)), ", ".join("%.3f" % v for v in c))
rho = sqrt(0.15 / 9); f = 1.07
check("|t| >= 0.989 t_3 on the cones", rho <= .1292 and 1.1292 - f * .1292 >= .989 and sqrt(1.1292 / .989) < f)
rap = f * .1292 / (2 * .989); tr = [v * exp((4 + j) * .071) * .989**(-2 - j) for j, v in enumerate(printed)]
check("transported frame", rap < .071 and all(a <= b for a, b in zip(tr, [.34, 1.05, 4.5, 25, 160, 1260])), ", ".join("%.2f" % v for v in tr))
check("(K3) with K = 9/t_3^2", all(v <= 3**(2 + j) for j, v in enumerate(tr)))
control("(K3) with K = 4/t_3^2", all(v <= 2**(2 + j) for j, v in enumerate(tr)))
check("(K1) larger cones", 1.1292 - 1.09 * 1.25 * .1292 >= .953 and sqrt(1.1292 / .953) < 1.09 and 1.09 * 1.25 * .1292 / (2 * .953) <= .094 and 1.09 * exp(.094) * 1.004 - 1 < .21)
r2 = .25 * exp(4 * .094) / .953**2 * 2 * (1.25 * .1292)**2
check("(K1) Jacobi fields, (K2) metric in normal coordinates", sinh(sqrt(r2)) / sqrt(r2) - 1 <= .004 and 1.004**2 - 1 <= .01)
check("(K2) past", 1 / sqrt(1 + 1.25 * .1292) > .927 and .927 * 1.25 > 1)
check("thresholds in t_3", 18.8 * 60 * 2 / 3 <= 752 <= 27.5**2 and 9 / (2.9e-5 * .15**3) <= 9.2e7 and 9.2e7 / 27.5**2 <= 1.3e5)
check("thresholds of the open universe", 18.8 / 6.3 < 2.985 and .15 / (6.3 * 2.6e5) <= 9.7e-8 <= 2.9e-5 * .15**3 and 1 / (27 * pi) / (3 * 2.6e5**2) <= 6e-14)
check("trapped spheres: G N/(4 t_0^2) <= 3e-50", 1 / (4 * 2.9e24**2) <= 3e-50, "%.2e" % (1 / (4 * 2.9e24**2)))
T0 = -pi / 6
check("de Sitter example: affine length 0.732/H", abs(cos(T0) * (tan(pi / 12) - tan(T0)) - .732) < 1e-3)
print("RESULT ALL CHECKS PASSED" if bad == 0 else "RESULT CHECKS FAILED")
sys.exit(1 if bad else 0)
