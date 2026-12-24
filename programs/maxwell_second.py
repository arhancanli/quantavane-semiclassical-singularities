"""Section 10, second computation. Part A: the formulas of Section 10.4 for the connection and the potential of the operator on one-forms on the sphere S^4, by finite differences in normal
coordinates, against the exact bitensor formula. Part B: the numbers of Section 10 by another method: truncated numpy polynomials, closed forms sinh, cosh, Picard iteration for the curvature,
base derivative by a central difference in a parameter, Gauss-Legendre quadrature for H (lower than the upper sums). Floating point, a test and not a proof.
Ends with RESULT ALL CHECKS PASSED or RESULT CHECKS FAILED and exit code 1."""
import sys, math, numpy as np
bad = 0
def check(name, c):
    global bad; bad += not c; print(("ok      " if c else "FAILED  ") + name)
# ---------- A. unit sphere, dimension 4, normal coordinates y at the pole, theta = |y|
d = 4; EYE = np.eye(d)
GX, GW = np.polynomial.legendre.leggauss(30); GX, GW = (GX+1)/2, GW/2
def proj(y): t = np.linalg.norm(y); nn = np.outer(y, y)/t**2; return t, nn, EYE - nn
def ginv(y): t, nn, q = proj(y); return nn + q*(t/math.sin(t))**2
def ell(y): t = np.linalg.norm(y); return (d-1)/2*math.log(t/math.sin(t))
def omega(y):                                                  # om[nu][a][b] = int R(y, Y(l) e_nu)^a_b dl, R(p,q)c = <q,c>p - <p,c>q
    t, nn, q = proj(y); out = np.zeros((d, d, d))
    for l, w in zip(GX, GW):
        Y = l*nn + q*math.sin(l*t)/t
        for nu in range(d): out[nu] += w*(np.outer(y, Y[:, nu]) - np.outer(Y[:, nu], y))
    return out
def grad(f, y, h=1e-4): return np.array([(np.asarray(f(y+h*e)) - np.asarray(f(y-h*e)))/(2*h) for e in EYE])
def pot(y):                                                    # potential of Section 10.4 with the Riemannian metric (operator nabla^2 - Ric)
    gi, om, dl = ginv(y), omega(y), grad(ell, y)
    s = np.trace(grad(lambda x: ginv(x) @ grad(ell, x), y)) - dl @ gi @ dl
    div = np.einsum('mmab->ab', grad(lambda x: np.einsum('mn,nab->mab', ginv(x), omega(x)), y))
    return (s - (d-1))*EYE + div + np.einsum('mn,mac,ncb->ab', gi, om, om)
y = np.array([0.5, -0.3, 0.6, 0.2]); t, nn, q = proj(y); cot = math.cos(t)/math.sin(t); ac2 = math.tan(t/2)**2
# lap = (psi'' + 3 cot psi')/psi, psi = (theta/sin)^(3/2)
pf = lambda x: (x/math.sin(x))**((d-1)/2); h = 1e-4
lap = ((pf(t+h) - 2*pf(t) + pf(t-h))/h**2 + (d-1)*cot*(pf(t+h) - pf(t-h))/(2*h))/pf(t)
exact = (lap - ac2 - (d-1))*EYE - (d-2)*ac2*nn                 # n n' becomes -n n in the transported frame
err = np.abs(pot(y) - exact).max(); check("A: potential of Section 10.4 on S^4, largest error %.1e" % err, err < 1e-5)
err = np.abs(pot(y) + (np.einsum('mn,mac,ncb->ab', ginv(y), omega(y), omega(y))) - exact).max(); check("A: control, doubled om om term fails (%.1e)" % err, err > 1e-3)
# ---------- B.
N = 9
def P(*c): a = np.zeros(N); a[:len(c)] = c; return a
def mul(a, b): return np.convolve(a, b)[:N]
def D(a): return np.append(a[1:]*np.arange(1, N), 0.0)
def intg(a): return np.append(0.0, a[:-1]/np.arange(1, N))
def inv(a):
    r = P(1/a[0])
    for _ in range(5): r = mul(r, P(2.0) - mul(a, r))
    return r
def sq(a):
    r = P(math.sqrt(a[0]))
    for _ in range(6): r = 0.5*(r + mul(a, inv(r)))
    return r
def expp(a):
    e = P(1.0); b = a.copy(); b[0] = 0; s = P(1.0)
    for k in range(1, N): s = mul(s, b)/k; e = e + s
    return e*math.exp(a[0])
def trig(q2root):                                              # S, C, W of q = s^2; s may vanish at z = 0: series
    s2 = mul(q2root, q2root); S = P(0.0); C = P(0.0); W = P(0.0); pw = P(1.0)
    if q2root[0] < 1e-2:
        for j in range(14): S += pw/math.factorial(2*j+1); C += pw/math.factorial(2*j); W += pw/math.factorial(2*j+2); pw = mul(pw, s2)
        return S, C, W
    e, f = expp(q2root), expp(-q2root); C = (e+f)/2; return mul((e-f)/2, inv(q2root)), C, mul(C - P(1.0), inv(s2))
def curv(r):
    x = P(r, 1.0); R = [P(1.0) for _ in range(9)] + [P(0.0)]
    for _ in range(12):
        S, C, W = trig(mul(x, sq(R[0]))); xw = mul(mul(x, R[0]), W)
        R = [P(1.0) + intg(mul(S, R[j+1]) + (4+j)*mul(xw, R[j])) for j in range(9)] + [P(0.0)]
    S, C, W = trig(mul(x, sq(R[0])))
    return R[0], mul(C, R[1]) + 4*mul(mul(x, mul(R[0], R[0])), S)
wt = lambda a, k0: a/(np.arange(N) + k0)
def fields(r, R0, one=True):
    x = P(r, 1.0); S, C, W = trig(mul(x, sq(R0))); n = S - P(1.0); i1 = inv(P(1.0) - n); g = mul(i1, i1); dl = 2*mul(D(n), i1)
    YY = 4*D(mul(g, dl)) + mul(g, mul(dl, dl)); om = P(0.0)
    if one:
        rest = mul(mul(x, R0), W - P(0.5)); om = mul(x, wt(R0, 2)) + rest; YY = YY + 4*mul(x, wt(D(R0), 3)) + 4*D(rest) + 4*D(mul(g - P(1.0), om)) + 4*mul(g, mul(om, om)) + 3*R0
    L = lambda f: 4*D(mul(g, D(f))) + 8*mul(mul(g, om), D(f)) + mul(YY, f)
    f0 = wt(YY, 1)/2; f1 = wt(L(f0), 2)/2
    return dict(psi=g, om=om, i1=i1, S=S, C=C, V0=mul(g, f0), V1=mul(g, f1), F1=mul(g, L(f1)), dl=dl, turn=mul(mul(x, R0), S), n=n, R=R0, dens=mul(g, g))
class G:
    def __init__(s, r, one=True):
        R0, Rz = curv(r); h = 1e-4; s.f = fields(r, R0, one); a, b = fields(r, R0 + h*Rz, one), fields(r, R0 - h*Rz, one); s.z = {k: (a[k]-b[k])/(2*h) for k in a}
        s.kap = mul(s.f["C"], s.f["i1"])
    def at(s, g): return mul(D(g) + mul(s.f["om"], g), s.f["i1"])
    def ba(s, k): g = s.f[k]; return s.z[k] + mul(s.f["turn"], g) + mul(s.kap, D(g) + mul(s.f["om"], g))
    def two(s, k): return s.at(s.ba(k))
def mus(t):
    g, w = G(t), G(math.sqrt(2)*t); f, F = g.f, w.f; r2 = math.sqrt(2)
    h = F["S"][0]**2 - 1; cp = math.sqrt((1+h)/(1-h)); xp = cp/(1+cp); p = f["psi"][0]; S, C, i1 = f["S"][0], f["C"][0], f["i1"][0]
    al = 0.0
    for _ in range(400): al = S*t*t*r2*xp*math.exp(al)*i1/2
    e = math.exp(al); bF = g.ba("F1"); F1 = f["F1"]
    M0 = t*F1[0] + t*t/2*bF[0]; M1 = i1*(F1[0] + t*F1[1] + t*bF[0] + t*t/2*bF[1] + f["om"][0]*M0)
    one = xp**2*t*t/2*e*(g.z["psi"][0]*M0 + p*C*e*M1 + p*t*S*M0)
    h2 = (C+S-2)*i1; two = 2*p*xp**3*t*t*C*e*e*F1[0]/(1/(2*xp) - xp*e*e*h2)
    dg = mul(F["dens"], F["psi"]); a = 2 - dg[0]; g0, gi, om = F["dens"][0], F["psi"], F["om"]
    b1 = 4*g0*gi[0]*om[0]; b2 = g0*(4*gi[0]*om[1] + 4*gi[1]*om[0] + 2*F["dl"][0]*gi[0]*om[0] + 4*gi[0]*om[0]**2 + 3*F["R"][0])
    e6 = g0*g0/a*math.exp(t*(dg[1]/2 + b1 + b2*t)/a)*4*math.pi/3*4/35/6
    three = e*M0/(4*math.pi)*(p*p*math.pi/3*xp**3*t**4*(g.ba("V0")[0] + t*f["V1"][0] + t*t/2*g.ba("V1")[0]) + e6*M0*t**6) + r2/2*e*p*p*(xp*t)**3*f["V0"][0]*M0
    out = []
    for c, w1, w2, w3, l in ((12, 3, 3, 7.5, 4), (16, 4*r2, 4, 6+2*r2, 8.6)):
        out.append(c*g.two("V0")[1] + l + t*w1*(g.ba("V1")[1] + g.at(f["V1"])[1]) + c/2*t*g.two("V1")[0] + w2*f["V1"][1] + w3*(i1-1)/t*f["V1"][0] + c*(one+two+three)/t)
    return out
o, sc = G(0.0), G(0.0, False); f = o.f; r2 = math.sqrt(2); n0, n1, n2, ns = f["V0"][0], f["V0"][2], f["V1"][0], sc.f["V1"][0]
dU = o.at(f["psi"])[3] + o.ba("psi")[3]; dV = o.at(f["V0"])[1] + o.ba("V0")[1]; gg = o.two("psi")[2]; D4 = 3/360 + 9/288 + 3/480
gT = 24*D4 + 2*(3/240+21/360+1/8) + 2*(24*D4+3*dU+3/8) + 2*(12*gg+1/4) + 3*(4*n1+2*n2+3/8) + 4*(3*n1+1.5*n2+0.375*n0) + 3*dV + 1.5 + n0/2
gN = 32*D4 + 8*(1/240+7/360+1/24) + 4*(4*r2*dU+1/4) + 2*(16*gg+1/3) + 4*(4*n1+2*n2+n0/2) + 2*(4*r2*dV+4*n2) + (6+2*r2)*n0/3
print("coincidence: |V0| %.4f, |V1| %.3f, scalar %.3f, G_2: %.1f, %.1f" % (n0, n2, ns, gT, gN))
check("B: |V0| <= 2.84, |V1| <= 17.5, scalar 10.7, G_2 <= 1200, 2010, local 98, 140", n0 <= 2.84 and n2 <= 17.5 and ns <= 10.7 and gT <= 1200 and gN <= 2010 and 5*n2+ns <= 98 and 8*n2 <= 140)
check("B: control, the scalar operator in the place of the one on one-forms gives |V1| < 12", ns < 12 < n2)
m3 = [mus(t) for t in (0.1, 0.2, 0.283)]; print("mu:", ["%.5g, %.5g" % tuple(m) for m in m3])
check("B: mu(0.1), mu(0.2), mu(0.283) below the printed bounds", all(m[i] <= b[i] for m, b in zip(m3, ((11200, 15400), (71500, 98000), (980000, 1320000))) for i in (0, 1)))
z2 = 22.3732854; c1 = 1/z2 + 1/(4*math.pi**2); X10, W10 = np.polynomial.legendre.leggauss(10); X10, W10 = (X10+1)/2, W10/2
for eps, pr in ((0.04, 0.024), (0.06, 0.09), (0.08, 0.37)):
    M = [mus(math.sqrt(eps)*u) for u in X10]; res = []
    for i, (ff, g1, lam, g2) in enumerate(((1, 6, 2.54, gT+5*n2+ns), (0.75, 8, 9.8, gN+8*n2))):
        H = math.sqrt(2*sum(w*(1-u)*m[i]**2 for u, w, m in zip(X10, W10, M))); res.append(ff*(g1/2*c1*eps + eps**2*(g2/z2**2 + 1.8708287*lam/(2*math.pi*z2)) + eps**2.5*H/z2**2))
    check("B: D(%.2f) = %.4f (T), %.4f (N), printed %.3f" % (eps, res[0], res[1], pr), max(res) <= pr)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED"); sys.exit(1 if bad else 0)
