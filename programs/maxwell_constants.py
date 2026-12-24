"""Section 10 (Maxwell fields along timelike geodesics): numbers for the energy density (T) and the null energy (N). Standard library only. Units K = 1.
Upper bounds: sums, products, quotients of non-negative decimals with 28 digits, rounded upward (differences in denominators downward); roots, exponentials,
logarithm series and cut tails are covered by factors. Ends with RESULT ALL CHECKS PASSED or RESULT CHECKS FAILED and exit code 1.
A series is a list of pairs [value, base derivative]: majorants, as power series in z, of f and of its derivative in the base point (unit direction).
The base derivative of the curvature is known to order 7 only; order 8 is set to NaN, so that any use of it makes a check fail.
usage: maxwell_constants.py [float]     'float': quick look with floating point numbers, no proof."""
import sys, math
from decimal import Decimal, Context, setcontext, ROUND_CEILING, ROUND_FLOOR
QUICK = "float" in sys.argv[1:]
if QUICK:
    D = float; low = lambda a, b: a - b; dn = lambda a, b: a/b
    root, expo = math.sqrt, math.exp
else:
    D = Decimal; UP, DN = Context(prec=28, rounding=ROUND_CEILING), Context(prec=28, rounding=ROUND_FLOOR); setcontext(UP)
    low = lambda a, b: DN.subtract(a, b); dn = lambda a, b: DN.divide(a, b)
    root, expo = (lambda x: x.sqrt()*SLACK), (lambda x: x.exp()*SLACK)
O, I = D(0), D(1); PI_UP, PI_LO = D("3.141592653589793238462643384"), D("3.141592653589793238462643383")
R2 = D("1.414213562373095048801688725"); BEAM = D("22.3732854"); NJ = 8; SLACK = 1 + D("1e-20"); NAN = D("NaN")
bad = 0
def check(name, cond):
    global bad
    bad += not cond
    print(("ok      " if cond else "FAILED  ") + name)
def dm(a, b): return (a[0]*b[0], a[0]*b[1] + a[1]*b[0])
def mul(a, b, n):
    out = []
    for k in range(n+1):
        v = w = O
        for i in range(max(0, k+1-len(b)), min(k+1, len(a))):
            x, y = a[i], b[k-i]; v += x[0]*y[0]; w += x[0]*y[1] + x[1]*y[0]
        out.append((v, w))
    return out
def add(*l): n = min(map(len, l)); return [(sum((a[k][0] for a in l), O), sum((a[k][1] for a in l), O)) for k in range(n)]
def sc(c, a): return [(c*x, c*y) for x, y in a]
def der(a): return [((k+1)*a[k+1][0], (k+1)*a[k+1][1]) for k in range(len(a)-1)]
def wt(a, w): return [(x*w(k), y*w(k)) for k, (x, y) in enumerate(a)]
def recip(n, order):                                           # 1/(1-n)
    d = low(I, n[0][0]); assert d > 0
    g0 = I/d; g = [(g0, g0*g0*n[0][1])]
    for k in range(1, order+1):
        s = (O, O)
        for i in range(1, k+1): p = dm(n[i], g[k-i]); s = (s[0]+p[0], s[1]+p[1])
        g.append(dm(g[0], s))
    return g
def entire(q, coef, order, terms=22):                          # sum_j coef(j) q^j, tail: last coefficient doubled
    s = [(2*coef(terms), O)] + [(O, O)]*order
    for j in range(terms-1, -1, -1):
        s = mul(s, q, order); s[0] = (s[0][0] + coef(j), s[0][1])
    return [(v*SLACK, w*SLACK) for v, w in s]
fac = lambda k: D(math.factorial(k))
cS, cC = (lambda j: I/fac(2*j+1)), (lambda j: I/fac(2*j))
cW, cW1 = (lambda j: I/fac(2*j+2)), (lambda j: I/fac(2*j+2) if j else O)
def curvature(r):                                              # as in the proofs of Lemmas 18 and 25
    R = [[(I, O)] for _ in range(NJ+1)]
    for k in range(NJ):
        x = ([(r, O), (I, O)] + [(O, O)]*NJ)[:k+1]; q = mul(mul(x, x, k), R[0], k)
        S, W = entire(q, cS, k), mul(mul(x, R[0], k), entire(q, cW, k), k)
        new = [(mul(S, R[j+1], k)[k][0] + (4+j)*mul(W, R[j], k)[k][0])/(k+1) for j in range(NJ-k)]
        for j in range(NJ-k): R[j].append((new[j], O))
    x = [(r, O), (I, O)] + [(O, O)]*NJ; q = mul(mul(x, x, NJ), R[0], NJ)
    S, C = entire(q, cS, NJ), entire(q, cC, NJ)
    rz = add(mul(C, R[1], NJ-1), sc(D(4), mul(mul(mul(x, R[0], NJ-1), S, NJ-1), R[0], NJ-1)))
    return [(R[0][k][0], rz[k][0] if k < NJ else NAN) for k in range(NJ+1)]   # base derivative known to order NJ-1
vals = lambda f: [(a, O) for a, _ in f]
class Geo:
    """majorants on |y| <= r. one = True: one-forms (connection om, Ricci term); one = False: scalar field"""
    def __init__(s, r, one=True):
        s.r = r; N = NJ; x = [(r, O), (I, O)] + [(O, O)]*N; R = s.R = curvature(r)
        q = mul(mul(x, x, N), R, N); S = entire(q, cS, N); C = entire(q, cC, N); s.S, s.C = S[0][0], C[0][0]
        n = [(S[0][0]-1, S[0][1])] + S[1:]; s.n0 = n[0][0]; s.inv1 = recip(n, N); s.kappa = vals(mul(C, s.inv1, N))
        inv = s.inv = mul(s.inv1, s.inv1, N); s.psi = inv; s.dens = mul(inv, inv, N)
        invm = add(sc(D(2), mul(n, s.inv1, N)), mul(mul(n, s.inv1, N), mul(n, s.inv1, N), N))       # (1-n)^{-2} - 1
        lp = sc(D(2), mul(der(n), s.inv1, N-1))                                                    # d log psi
        Y = add(sc(D(4), der(mul(inv, lp, N-1))), mul(inv, mul(lp, lp, N-1), N-2))
        if one:
            om1 = mul(x, wt(R, lambda k: I/(k+2)), N); om2 = mul(mul(x, R, N), entire(q, cW1, N), N); s.om = add(om1, om2)
            div = add(sc(D(4), mul(x, wt(der(R), lambda k: I/(k+3)), N-1)), sc(D(4), der(om2)), sc(D(4), der(mul(invm, s.om, N))))
            Y = add(Y, div, sc(D(4), mul(inv, mul(s.om, s.om, N), N)), sc(D(3), R))
            s.turn = vals(mul(mul(x, R, N), S, N))                                                  # rotation of the frame, base point moves
        else: s.om = [(O, O)]*(N+1); s.turn = s.om
        s.lp0 = lp[0][0]; s.Y = Y; s.div0 = div[0][0] if one else O
        s.f0 = sc(I/2, wt(Y, lambda k: I/(k+1))); s.V0 = mul(s.psi, s.f0, N-2)
        L0 = s.L(s.f0); s.F = mul(s.psi, L0, N-4)
        s.f1 = sc(I/2, wt(L0, lambda k: I/(k+2))); s.V1 = mul(s.psi, s.f1, N-4); s.F1 = mul(s.psi, s.L(s.f1), N-6)
    def L(s, f):                                               # psi^{-1} P (psi f)
        o = len(f)-3; f1 = der(f)
        return add(sc(D(4), der(mul(s.inv, f1, o+1))), sc(D(8), mul(mul(s.inv, s.om, o), f1, o)), mul(s.Y, f, o))
    def cov(s, f): return add(der(f), mul(s.om, f, len(f)-2))
    def G(s, f): f = vals(f); return mul(s.cov(f), vals(s.inv1), len(f)-2)                          # nabla at x, unit direction
    def Gb(s, f):                                                                                 # nabla at x' (x fixed), unit direction
        o = len(f)-2; v = vals(f); g = mul(vals(s.cov(v)), s.kappa, o); h = mul(s.turn, v, o)
        return [(f[k][1] + g[k][0] + h[k][0], O) for k in range(o+1)]
    def GG(s, f): return s.G(s.Gb(f))
v = lambda f, k=0: f[k][0]
# contraction functionals: total weight; norm with one index of each derivative fixed to be u; the parts with sigma_{ab'}; flat constant
CT = dict(name="T", all=D(12), der=D(3), c1=D(3), cw=D("7.5"), flat=D(24), v1=D(8))
CN = dict(name="N", all=D(16), der=4*R2, c1=D(4), cw=6+2*R2, flat=D(32), v1=D("17.2"))
def common(t):
    g, w = Geo(t), Geo(R2*t); h = w.S*w.S - 1; assert h < 1
    cp = root((1+h)/low(I, h)); xp = 1 - dn(I, 1+cp); assert cp < 1 + R2
    p, inv1 = v(g.psi), v(g.inv1); th = O
    f = lambda th: g.S*t*xp*t*expo(th)*inv1*R2/2
    for _ in range(60): th = f(th)*(1+D("1e-12"))
    th = th*D("1.001"); assert f(th) <= th < 1
    E = expo(th); F, Fb = g.F1, g.Gb(g.F1)
    M0 = t*v(F) + t*t*v(Fb)/2
    M1 = (v(F) + t*v(F, 1) + t*v(Fb) + t*t*v(Fb, 1)/2)*inv1 + v(g.om)*inv1*M0
    TI = xp*xp*t*t/2*E*(g.psi[0][1]*M0 + p*g.C*E*M1 + p*t*g.S*M0)
    h2 = ((g.C-1) + (g.S-1))*inv1; slope = low(dn(I, 2*xp), xp*h2*E*E); assert slope > 0
    TII = 2*p*xp**3*t*t*g.C*E*E*v(F)/slope
    a = low(I, w.dens[0][0]*w.inv[0][0]-1); assert a > 0
    dd = mul(w.dens, w.inv, 1); g0 = v(w.dens); b1 = 4*g0*v(w.inv)*v(w.om)
    b2 = zeroth(w)
    e6 = g0*g0/a*expo((dd[1][0]/2 + b1 + b2*t)*t/a)*(4*PI_UP/3)*4/35/6
    vol = p*p*PI_UP/3*xp**3*t**4
    VB = v(g.Gb(g.V0)) + t*v(g.V1) + t*t*v(g.Gb(g.V1))/2
    TIII = E*M0*(vol*VB + e6*M0*t**6)/(4*PI_LO) + E*v(g.V0)*R2/2*p*p*(xp*t)**3*M0
    return g, dict(TI=TI/t, TII=TII/t, TIII=TIII/t, th=th, xp=xp, slope=slope, e6=e6)
def zeroth(w):
    """sup of sqrt|g| times the coefficient of Z without derivatives: g^{mn} d_m om_n + (d_m g^{mn}) om_n + g^{mn}(d_m log sqrt|g|) om_n + g^{mn} om_m om_n - Ric"""
    g0 = v(w.dens); lp = w.lp0
    return g0*(4*v(w.inv)*v(w.om, 1) + 4*v(w.inv, 1)*v(w.om) + 2*lp*v(w.inv)*v(w.om) + 4*v(w.inv)*v(w.om)**2 + 3*v(w.R))
def mu(t, c, cm=None):
    g, d = cm or common(t); W = (v(g.inv1)-1)/(t*t)
    m0 = c["all"]*v(g.GG(g.V0), 1) + c["v1"]/2
    m1 = t*c["der"]*(v(g.Gb(g.V1), 1) + v(g.G(g.V1), 1)) + c["all"]*t*v(g.GG(g.V1))/2 + c["c1"]*v(g.V1, 1) + c["cw"]*t*W*v(g.V1)
    return m0 + m1 + c["all"]*(d["TI"]+d["TII"]+d["TIII"]), dict(m0=m0, m1=m1, TI=c["all"]*d["TI"], TII=c["all"]*d["TII"], TIII=c["all"]*d["TIII"])
def coincidence():
    g, s = Geo(O), Geo(O, False); U = g.psi
    n0, n1, n2 = v(g.V0), v(g.V0, 2), v(g.V1); v1s = v(s.V1)
    GU, GbU, GGU = g.G(U), g.Gb(U), g.GG(U); GV, GbV = g.G(g.V0), g.Gb(g.V0)
    D4 = D(3)/360 + D(9)/288 + D(3)/480; dU, dV = v(GU, 3) + v(GbU, 3), v(GV, 1) + v(GbV, 1)
    ET = 2*(D(3)/240 + D(21)/360 + D(1)/8) + 2*(24*D4 + 3*dU + D(3)/8) + 2*(12*v(GGU, 2) + D(1)/4) + 3*(4*n1 + 2*n2 + D(3)/8)
    ST = 4*(3*n1 + D(3)/2*n2 + 3*n0/8) + 3*dV + D(3)/2 + n0/2
    GT = 24*D4 + ET + ST
    EN = 8*(I/240 + D(7)/360 + D(1)/24) + 4*(4*R2*dU + D(1)/4) + 2*(16*v(GGU, 2) + D(1)/3) + 4*(4*(n1 + n2/2) + n0/2)
    SN = 2*(4*R2*dV + 4*n2) + 2*(6 + 2*R2)*n0/6
    GN = 32*D4 + EN + SN
    return dict(V0=n0, V0_2=n1, V1=n2, V1s=v1s, dU=dU, dV=dV, GGU2=v(GGU, 2), GGV0=v(g.GG(g.V0)), GT=GT, GN=GN, qT=7*n2+v1s, qS=5*n2+v1s, qN=8*n2, div0=g.div0, Phi=v(g.F))
G1 = dict(T=D(6), N=D(8)); LOG = dict(T=D("2.54"), N=D("9.8"))         # bounds of |G_1| and of the coefficient of the logarithm, Section 10.3
def delta(eps, cells, A):
    """delta_0 for T (tensor S_ab) and N; upper sums on equal cells"""
    s = root(eps); cm = [common(s*D(i)/cells) for i in range(1, cells+1)]; out = {}
    c1 = I/BEAM + I/(4*PI_LO*PI_LO); l4 = BEAM*BEAM
    for c in (CT, CN):
        M = [mu(s*D(i)/cells, c, cm[i-1]) for i in range(1, cells+1)]
        assert all(M[i][0] <= M[i+1][0] for i in range(cells-1))
        H = root(sum((D(2)*(2*cells-2*i+1)/(2*cells*cells)*M[i-1][0]*M[i-1][0] for i in range(1, cells+1)), O))
        f = D(24)/c["flat"]; k = c["name"]; g2 = A["GT"] + A["qS"] if k == "T" else A["GN"] + A["qN"]
        parts = (f*G1[k]/2*c1*eps, f*eps*eps*(g2/l4 + LOG[k]*D("1.8708286934")/(2*PI_LO*BEAM)), f*eps*eps*s*H/l4)
        out[k] = (sum(parts, O), parts)
    return out
if __name__ == "__main__":
    A = coincidence(); print("coincidence:", {k: "%.4g" % x for k, x in A.items()})
    check("|V_0| <= 2.84, |V_1| <= 17.5 (one-forms), 10.7 (scalar); |G_2| <= 1200 (T), 2010 (N); local term <= 98 (S), 133 (T), 140 (N)",
          A["V0"] <= D("2.84") and A["V1"] <= D("17.5") and A["V1s"] <= D("10.7") and A["GT"] <= 1200 and A["GN"] <= 2010 and A["qS"] <= 98 and A["qT"] <= 133 and A["qN"] <= 140)
    for t in ("0.1", "0.2", "0.283"):
        cm = common(D(t)); x, y = mu(D(t), CT, cm), mu(D(t), CN, cm)
        lim = {"0.1": (11200, 15400), "0.2": (71500, 98000), "0.283": (980000, 1320000)}[t]
        check("mu(%s): T <= %.0f, N <= %.0f" % ((t,) + lim), x[0] <= lim[0] and y[0] <= lim[1])
        print("mu_T(%s) <= %.4g, mu_N <= %.4g; parts T: %s" % (t, x[0], y[0], ", ".join("%s %.3g" % z for z in x[1].items())))
    bounds = {"0.04": ("0.024", "0.024"), "0.06": ("0.09", "0.09"), "0.08": ("0.37", "0.37")}
    for e, (bT, bN) in bounds.items():
        d = delta(D(e), 16, A)
        check("eps = %s: delta_T <= %.4f, printed %s; delta_N <= %.4f, printed %s   (parts T %s, N %s)" % (e, d["T"][0], bT, d["N"][0], bN, " ".join("%.4f" % x for x in d["T"][1]), " ".join("%.4f" % x for x in d["N"][1])), d["T"][0] <= D(bT) and d["N"][0] <= D(bN))
    lT, lN = LOG["T"]/(2*PI_LO*BEAM), D("0.75")*LOG["N"]/(2*PI_LO*BEAM)
    check("coefficients of the logarithm %.4f <= 0.0181, %.4f <= 0.0523" % (lT, lN), lT <= D("0.0181") and lN <= D("0.0523"))
    x = D("6.67")*expo((D("1.37") + D("0.0064")*D("34.1")).ln()/5) if not QUICK else 6.67*(1.37+0.0064*34.1)**0.2
    check("Corollary: 6.67 (1.37 + 0.0064 x 34.1)^(1/5) = %.4f <= 7.4, and 1.8 x 1.589 <= 3" % x, x <= D("7.4") and D("1.37") + D("0.0064")*D("34.1") <= D("1.589") and D("1.8")*D("1.589") <= 3)
    x = D("0.37") + D("0.0064")*D("0.0523")*55; y = D("1.4785")*(expo(D(2).ln()/5)*expo((1+x).ln()/5) if not QUICK else (2*(1+x))**0.2)*D("6.67")
    check("size: one Maxwell field, 1/theta_0 = 3 km: delta <= %.4f <= 0.389, L_* <= %.2f pm <= 12.1 pm" % (x, y), x <= D("0.389") and y <= D("12.1"))
    H = 879 + 299 + D("0.125"); e = D("0.06"); c1 = I/BEAM + I/(4*PI_LO*PI_LO); l4 = BEAM*BEAM      # formula (d0) of Section 7 with mu(0.3) <= 879, mu(0.2) <= 299
    y = c1*e + e*e*(D("145.2")/l4 + D("12.1")*c1/root(D(6)) + D("1.871")*D("48.9")/(2*PI_LO*BEAM) + D("48.52")/l4) + 2*e*e*root(e)*(c1*H/root(D(15)) + H/root(D(6))/(PI_LO*BEAM) + 2*H/l4)
    check("scalar field, Theorem 14 at eps = 0.06: delta_0 <= %.4f <= 0.068" % y, y <= D("0.068"))
    check("control: the known base derivatives end at order 7", curvature(O)[NJ][1] != curvature(O)[NJ][1] and curvature(O)[NJ-1][1] > 0)
    check("control: at eps = 0.1 delta_T is above 1", delta(D("0.1"), 4, A)["T"][0] > 1)
    check("control: without the connection form |V_1| would come out different", v(Geo(O, False).V1) < D(12))
    print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED"); sys.exit(1 if bad else 0)
