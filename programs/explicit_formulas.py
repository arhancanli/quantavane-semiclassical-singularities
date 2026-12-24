"""Section 7 of the paper: tests of the exact formulas (12), (13) of Lemma 17 and of Lemma 18 in exactly solvable cases, and a second computation of the majorants.
Ends with RESULT ALL CHECKS PASSED, or with RESULT CHECKS FAILED and exit code 1."""
import sys
from fractions import Fraction as Fr
import numpy as np
bad = 0
def check(name, cond):
    global bad
    bad += not cond
    print(("ok      " if cond else "FAILED  ") + name)

# ---------- Part 1: the singular part (first line of (12)) and the tail part (13) against the original double integral on the shifted contour tau = t - i eta,
# for chi = exp(-s^2) and analytic functions in the place of psi and V (floating point)
c = 0.8                                                       # c = 2^(1/2) l_0
s = np.linspace(-4, 4, 321); hs = s[1]-s[0]; S = s[:, None]
gt = np.linspace(-9, 9, 1441); ht = gt[1]-gt[0]
X = lambda t: np.exp(-2*S**2 - t**2/2)
a, a2 = np.cos(1.3*S) + .4*np.sin(S), -1.69*np.cos(1.3*S) - .4*np.sin(S)             # a_0(s_m) and its second derivative
b, b2 = .7*np.sin(.9*S) + .5, -.567*np.sin(.9*S)                                     # b_2
e, e2 = np.cos(S), -np.cos(S)                                                        # V_R = e(s_m) q(tau)
q0 = lambda t: t**4*np.exp(-t**2/9)
q1 = lambda t: (4*t**3 - 2*t**5/9)*np.exp(-t**2/9)
q2 = lambda t: (12*t**2 - 10*t**4/9 - 2*t/9*(4*t**3 - 2*t**5/9))*np.exp(-t**2/9)
def contour(kind, eta):
    t = (gt - 1j*eta)[None, :]; k = -1j/(np.pi*t)
    if kind == "tail":
        L = 2*np.log(1j*t/c); V, Vss = a + b*t**2 + e*q0(t), a2 + b2*t**2 + e2*q0(t); V1, V2 = 2*b*t + e*q1(t), 2*b + e*q2(t)
        f = Vss*L/4 - (V2*L + 4*V1/t - 2*V/t**2)
    else:
        D, Dss = 1 + a*t**2 + e*q0(t), a2*t**2 + e2*q0(t); D1, D2 = 2*a*t + e*q1(t), 2*a + e*q2(t)
        f = Dss/(4*t**2) - (D2/t**2 - 4*D1/t**3 + 6*D/t**4)
    return (X(t)*k*f).sum()*hs*ht
chi, c1, c2 = np.exp(-s**2), -2*s*np.exp(-s**2), (4*s**2-2)*np.exp(-s**2)
h = 9/4000; T = ((np.arange(4000) + .5)*h)[None, :]; x = X(T); xt, xtt, xss = -T*x, (T**2-1)*x, (16*S**2-4)*x; lg = np.log(T/c); w = 2*h*hs
def formula(sign_log=1.0, six=6.0):
    A = .5*(a[:, 0]*(chi*c2 - c1**2)).sum()*hs - sign_log*.25*(xt*a2*lg).sum()*w
    B = -six*(b[:, 0]*chi**2).sum()*hs + 2*(xt*b*lg).sum()*w + .25*(xss*b*T).sum()*w
    C = (e*q0(T)*(xss/(4*T) - xtt/T + 2*xt/T**2 - 2*x/T**3)).sum()*w
    return A + B + C
v1, v2 = contour("tail", .3), contour("tail", .6)
check("tail, (13): contour %.6f, formula %.6f" % (v1.real, formula()), abs(v1-v2) < 1e-7 and abs(v1-formula()) < 2e-5)
check("controls: wrong sign of a logarithm, 5 in the place of 6", abs(v1-formula(-1.0)) > .1 and abs(v1-formula(1.0, 5.0)) > .1)
u1 = contour("singular", .3); f1 = -.25*(c2**2).sum()*hs + (chi**2*(a2[:, 0]/4 - 2*e[:, 0])).sum()*hs
check("singular part, (12): contour %.6f, formula %.6f" % (u1.real, f1), abs(u1-f1) < 1e-7)
check("control: a term of first order in D_2 is not there", abs(u1 - f1 - .1*(a[:, 0]*chi**2).sum()*hs) > 1e-3)

# ---------- Part 2: de Sitter space, H = 1, exact. Functions of the proper time t are power series in t^2 with rational coefficients.
N = 9
def mul(p, r): return [sum(p[i]*r[k-i] for i in range(k+1)) for k in range(N)]
def inv(p):
    r = [1/p[0]]
    for k in range(1, N): r.append(-sum(p[j]*r[k-j] for j in range(1, k+1))/p[0])
    return r
def power(p, al):                                              # p[0] = 1
    r = [Fr(1)]
    for k in range(1, N): r.append(sum((al*j - (k-j))*p[j]*r[k-j] for j in range(1, k+1))/k)
    return r
fact = [Fr(1)]
for i in range(1, 2*N+2): fact.append(fact[-1]*i)
sh, ch = [1/fact[2*k+1] for k in range(N)], [1/fact[2*k] for k in range(N)]
tcoth = mul(ch, inv(sh))
def box(p):                                                    # f'' + 3 coth(t) f'   (the last coefficient is lost)
    d2 = [Fr(2*k+2)*(2*k+1)*p[k+1] for k in range(N-1)] + [Fr(0)]; d1 = [Fr(2*k+2)*p[k+1] for k in range(N-1)] + [Fr(0)]
    return [d2[k] + 3*z for k, z in enumerate(mul(tcoth, d1))]
psi = power(sh, Fr(-3, 2)); G = mul(box(psi), inv(psi)); V0 = [-t/2 for t in mul(psi, [G[k]/(2*k+1) for k in range(N)])]; F = box(V0)
M = [Fr(0)]                                                    # M'' + 3 coth(t) M' = -F, M(0) = 0
for k in range(N-3):
    rhs = -F[k] - 3*sum(tcoth[k-j]*Fr(2*j+2)*M[j+1] for j in range(k))
    M.append(rhs/(Fr(2*k+2)*(2*k+1) + 3*Fr(2*k+2)))
check("de Sitter: V_0 + M = 1 = H^2 through order t^%d" % (2*(N-3)), V0[0] == 1 and all(V0[k] + M[k] == 0 for k in range(1, N-2)))
check("F(0) = %s, V_0''/2 - F(0)/8 = 0" % F[0], F[0] == Fr(-29, 15) and V0[1] - F[0]/8 == 0)
check("control: with the wrong sign of M it is not constant", V0[1] - M[1] != 0)
D2, D4 = psi[1], psi[2]
check("D_2 = tr/12, D_4 = tr^2-terms with the tidal matrix -1: %s, %s" % (D2, D4), D2 == Fr(-3, 12) and D4 == Fr(3, 360) + Fr(9, 288))
total = Fr(1, 4)*(-2*D4) - F[0]/16
check("constant term of the inequality in de Sitter space: %s / pi^2, below 119/960" % total, total == Fr(97, 960) and total < Fr(119, 960))
# state with the Bunch-Davies two-point function of the derivatives: 4 pi^2 w = -1/(4 sinh^2(t/2)) - log sinh(t/2) + ..., 4 pi^2 h = -psi/t^2 - log t
half = [z/4**k for k, z in enumerate(sh)]                      # sinh(t/2)/(t/2)
inv2 = inv(mul(half, half))                                    # (t/2)^2/sinh^2(t/2): 1/(4 sinh^2(t/2)) = inv2/t^2
logs = half[1]                                                 # coefficient of t^2 in log(sinh(t/2)/(t/2))
coef = -inv2[2] - logs + D4                                    # coefficient of t^2 in 4 pi^2 (w - h); d_s d_s' = -d_t^2
check("de Sitter: 1/t^2 and 1 cancel or are constant, S(u,u) = %s / pi^2, known value 119/960" % (-2*coef/4 - F[0]/16), inv2[0] == 1 and -2*coef/4 - F[0]/16 == Fr(119, 960))
check("control: without theta it is not 119/960", -2*coef/4 != Fr(119, 960))
check("control: with the other sign of theta it would exceed 119/960 or be negative", not 0 < Fr(1, 4)*(-2*D4) + F[0]/16 < Fr(119, 960))
# scale factor t^(2/3): V = 1/(9 t t') on comoving geodesics; Box V = V'' + (2/t) V' = 0; |R|/12 = 1/(9 t^2)
t, tp = Fr(7, 5), Fr(3, 4)
check("scale factor t^(2/3): V = 1/(9tt') solves the wave equation, V(t,t) = |R|/12", 2/(9*t**3*tp) + 2/t*(-1/(9*t**2*tp)) == 0 and Fr(6, 12)*abs(Fr(-2, 3) + 2*Fr(4, 9)) == Fr(1, 9))

# ---------- Part 3: the majorants computed in another way (linear system on a complex circle, coefficients by Fourier transform)
J, K = 5, 32
def shc(z): r = np.sqrt(z + 0j); return np.where(abs(z) < 1e-6, 1 + z/6 + z*z/120, np.sinh(r)/np.where(r == 0, 1, r))
def chc(z): r = np.sqrt(z + 0j); return np.where(abs(z) < 1e-6, .5 + z/24 + z*z/720, (np.cosh(r)-1)/np.where(z == 0, 1, z))
def coeff(v, rad, o): return (np.fft.fft(v)/K/rad**np.arange(K)).real[:o+1]
def poly(co, z): return sum(co[k]*z**k for k in range(len(co)))
def D(co): return np.array([k*co[k] for k in range(1, len(co))])
def data(r, rad=.05, steps=60):
    z = rad*np.exp(2j*np.pi*np.arange(K)/K)
    def f(R, y):
        Y = r + y; q = Y*Y*R[0]; Sh, W = shc(q), Y*R[0]*chc(q)
        return np.array([Sh*(R[j+1] if j < J else 0*y) + (4+j)*W*R[j] for j in range(J+1)])
    R = np.ones((J+1, K), complex); st = z/steps
    for i in range(steps):
        y = i*st; k1 = f(R, y); k2 = f(R+st/2*k1, y+st/2); k3 = f(R+st/2*k2, y+st/2); k4 = f(R+st*k3, y+st); R = R + st/6*(k1+2*k2+2*k3+k4)
    n = shc((r+z)**2*R[0]) - 1; gi = coeff(1/(1-n)**2, rad, 5); ls = coeff(-4*np.log(1-n), rad, 5)
    def bx(co, o):
        d1, d2 = D(co), D(D(co)); return coeff(4*poly(gi, z)*poly(d2, z) + (poly(D(ls), z)*poly(gi, z) + 4*poly(D(gi), z))*poly(d1, z), rad, o)
    H = coeff(poly(bx(gi, 3), z)*poly(gi, z), rad, 3)/np.arange(1, 5); V0 = coeff(.5*poly(gi, z)*poly(H, z), rad, 3)
    return dict(V0=V0, F=bx(V0, 1), p=gi[0], g0=coeff(1/(1-n)**4, rad, 0)[0], al=coeff(1/(1-n)**6, rad, 1), h=coeff((1+n)**2-1, rad, 0)[0])
F00 = data(0.)["F"][0]
def m(r):
    d, g = data(r), data(np.sqrt(2)*r); cp = np.sqrt((1+g["h"])/(1-g["h"])); xp = cp/(1+cp); p = d["p"]; al = 2 - g["al"][0]; Fs = d["F"][0]
    e6 = g["g0"]**2/al*np.exp(g["al"][1]*r/2/al)*(4*np.pi/3)*(4/35)/6
    return d["V0"][3] + F00*(p*xp**2/2 - .125)/r + d["F"][1]*p*xp**2/2 + Fs/(4*np.pi)*(d["V0"][0]*p*p*np.pi/3*xp**3*r + e6*Fs*r**3)
vals = [m(.1), m(.2), m(.3), m(.4)]
check("second computation: |F(0)| <= %.2f, m(0.1), ..., m(0.4) <= %s; printed 47.9; 117, 299, 879, 5461" % (F00, ", ".join("%.1f" % v for v in vals)),
      F00 < 47.9 and all(p - 2 < v < p for v, p in zip(vals, (117, 299, 879, 5461))))
# the majorants are upper bounds: exact values in de Sitter space (K = 1) for comparison
check("de Sitter: exact |V_0(0)|, |V_0''/2|, |F(0)| = 1, %.3f, %.3f are below 1.34, 6.0, 47.9" % (abs(V0[1]), abs(F[0])), abs(V0[0]) <= 1.34 and abs(V0[1]) <= 6 and abs(F[0]) <= 47.9)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
sys.exit(1 if bad else 0)
