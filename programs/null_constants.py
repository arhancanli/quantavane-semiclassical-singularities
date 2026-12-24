"""Section 8 of the paper: the numbers of Theorems 21 and 22, of Corollary 23, of Lemma 25 and of the windows in Section 8.7. Standard library only.
Upper bounds (units K = 1): sums, products and quotients of non-negative decimal numbers with 28 digits, rounded upward (differences in a denominator downward); square roots,
exponentials and the cut tails of the entire functions are covered by the factor SLACK. Ends with RESULT ALL CHECKS PASSED, or with RESULT CHECKS FAILED and exit code 1.
A series is a list of pairs [value, base derivative]: majorants of f and of its derivative in the base point (direction of Euclidean length 1), as power series in z."""
import sys, math
from fractions import Fraction as Fr
from decimal import Decimal as D, Context, setcontext, ROUND_CEILING, ROUND_FLOOR
UP, DN = Context(prec=28, rounding=ROUND_CEILING), Context(prec=28, rounding=ROUND_FLOOR); setcontext(UP)
O, I = D(0), D(1); PI_UP, PI_LO = D("3.141592653589793238462643384"), D("3.141592653589793238462643383")
R2 = D("1.414213562373095048801688725"); BEAM = D("22.3732854"); NJ = 8; SLACK = 1 + D("1e-20")
up = lambda q: D(q.numerator)/D(q.denominator)
root, expo = (lambda x: x.sqrt()*SLACK), (lambda x: x.exp()*SLACK)
bad = 0
def check(name, cond):
    global bad
    bad += not cond
    print(("ok      " if cond else "FAILED  ") + name)
def low(a, b): return DN.subtract(a, b)
def dm(a, b): return (a[0]*b[0], a[0]*b[1] + a[1]*b[0])
def mul(a, b, n):
    out = []
    for k in range(n+1):
        v = w = O
        for i in range(k+1):
            if i < len(a) and k-i < len(b): p = dm(a[i], b[k-i]); v += p[0]; w += p[1]
        out.append((v, w))
    return out
def add(a, b): return [(x[0]+y[0], x[1]+y[1]) for x, y in zip(a, b)]
def sc(c, a): return [(c*x, c*y) for x, y in a]
def der(a): return [((k+1)*a[k+1][0], (k+1)*a[k+1][1]) for k in range(len(a)-1)]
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
cS, cW, cC = (lambda j: I/fac(2*j+1)), (lambda j: I/fac(2*j+2)), (lambda j: I/fac(2*j))
def curvature(r):
    R = [[(I, O)] for _ in range(NJ+1)]
    for k in range(NJ):
        x = ([(r, O), (I, O)] + [(O, O)]*NJ)[:k+1]; q = mul(mul(x, x, k), R[0], k)
        S, W = entire(q, cS, k), mul(mul(x, R[0], k), entire(q, cW, k), k)
        new = [(mul(S, R[j+1], k)[k][0] + (4+j)*mul(W, R[j], k)[k][0])/(k+1) for j in range(NJ-k)]
        for j in range(NJ-k): R[j].append((new[j], O))
    x = [(r, O), (I, O)] + [(O, O)]*NJ; q = mul(mul(x, x, NJ), R[0], NJ)
    S, C = entire(q, cS, NJ), entire(q, cC, NJ)
    rz = add(mul(C, R[1], NJ-1), sc(D(4), mul(mul(mul(x, R[0], NJ-1), S, NJ-1), R[0], NJ-1)))
    return [(R[0][k][0], rz[k][0] if k < NJ else O) for k in range(NJ+1)]   # base derivative known to order NJ-1
class Geo:
    """all majorants on |y| <= r; value parts to order m, base derivatives to order m-1"""
    def __init__(s, r):
        s.r = r; N = NJ; x = [(r, O), (I, O)] + [(O, O)]*N
        s.R = curvature(r); q = mul(mul(x, x, N), s.R, N)
        S = entire(q, cS, N); s.S = S[0][0]; n = [(S[0][0]-1, S[0][1])] + S[1:]; s.n = n
        s.inv1 = recip(n, N); C = entire(q, cC, N); s.C = C[0][0]
        s.kappa = [(a, O) for a, _ in mul(C, s.inv1, N)]
        inv = mul(s.inv1, s.inv1, N); s.psi = inv; s.dens = mul(inv, inv, N)
        s.dlog, s.dinv = sc(D(4), mul(der(n), s.inv1, N-1)), der(inv); s.inv = inv
        s.V0 = s.avg(mul(s.box(s.psi), s.psi, N-2), 1); s.F = s.box(s.V0)
        s.V1 = s.avg(mul(s.F, s.psi, N-4), 2); s.F1 = s.box(s.V1)
    def avg(s, H, a): return sc(I/2, mul(s.psi, [(h[0]/(k+a), h[1]/(k+a)) for k, h in enumerate(H)], len(H)-1))
    def box(s, f):
        o = len(f)-3; f1, f2 = der(f), der(der(f))
        return add(sc(D(4), mul(s.inv, f2, o)), mul(add(mul(s.dlog, s.inv, o), sc(D(4), s.dinv[:o+1])), f1, o))
    def P(s, f):  o = len(f)-2; return sc(R2, mul([(a, O) for a, _ in der(f)], [(a, O) for a, _ in s.inv1], o))
    def Pb(s, f):                                              # derivative in the base point, other point fixed
        o = len(f)-2; g = mul([(a, O) for a, _ in der(f)], s.kappa, o)
        return [(R2*(f[k][1] + g[k][0]), O) for k in range(o+1)]
    def PP(s, f): return s.P(s.Pb(f))
    def h0(s): return s.S*s.S - 1
def r2_over_t(t):
    """m(t) >= |PP'V - c0(midpoint)|/t; returns the parts"""
    g, w = Geo(t), Geo(R2*t); h = w.h0(); assert h < 1
    cp = root((1+h)/low(I, h)); xp = 1 - DN.divide(I, 1+cp); assert cp < 1 + R2
    v = lambda f, k=0: f[k][0]
    p, inv1 = v(g.psi), v(g.inv1)
    th = O
    for _ in range(60): th = (g.S*t*R2*xp*t*expo(th)*inv1/2)*(1+D("1e-20"))
    assert g.S*t*R2*xp*t*expo(th)*inv1/2 <= th*(1+D("1e-15")) and th < 1
    th = th*D("1.001"); assert g.S*t*R2*xp*t*expo(th)*inv1/2 <= th
    E = expo(th)
    m0 = v(g.PP(g.V0), 1) + D("1.02")
    P1, Pb1 = g.P(g.V1), g.Pb(g.V1); PP1 = g.PP(g.V1); W = (inv1-1)/(t*t)
    m1 = t*(v(P1, 1) + v(Pb1, 1)) + t*v(PP1)/2 + t*W*v(g.V1)
    F, Fb = g.F1, g.Pb(g.F1)
    M0 = R2*t*v(F) + t*t*v(Fb)/2
    M1 = (R2*v(F) + R2*t*v(F, 1) + t*v(Fb) + t*t*v(Fb, 1)/2)*inv1
    TI = xp*xp*t*t/2*(R2*g.psi[0][1]*M0 + p*R2*g.C*E*M1)
    h2 = ((g.C-1) + (g.S-1))*inv1
    slope = low(DN.divide(I, 2*xp), xp*h2*E*E); assert slope > 0       # |d sigma/d lambda| >= slope*t, |sigma''| <= 2 E^2 h2
    TII = p*2*xp*t*v(F)*xp*t*2*xp*t*g.C*E/(slope*t)
    al = low(I, w.dens[0][0]*w.inv[0][0]-1); assert al > 0
    dn = mul(w.dens, w.inv, 1)
    e6 = w.dens[0][0]**2/al*expo(dn[1][0]*t/(2*al))*(4*PI_UP/3)*4/35/6
    vol = p*p*PI_UP/3*xp**3*t**4
    PbV = v(g.Pb(g.V0)) + R2*t*v(g.V1) + t*t*v(g.Pb(g.V1))/2
    TIII = M0*(vol*PbV + e6*M0*t**6)/(4*PI_LO) + v(g.V0)*2*xp*t*M0*p*p*xp*xp*t*t/2
    return dict(m0=m0, m1=m1, TI=TI/t, TII=TII/t, TIII=TIII/t, th=th, xp=xp, slope=slope)
def msum(t): d = r2_over_t(t); return d["m0"]+d["m1"]+d["TI"]+d["TII"]+d["TIII"]
def coincidence():
    g = Geo(O); v = lambda f, k=0: f[k][0]; Phi = v(g.F)
    b2 = v(g.V0, 2) + Phi/8 + I/8
    g3 = v(g.P(g.psi), 3); m2 = v(g.PP(g.psi), 2)
    D4 = D(3)/360 + D(9)/288 + D(3)/480
    E2 = 4*(2*g3 + 3*R2/24 + D("0.54")) + 2*(D(4)/48 + D(4)/24 + m2) + 4*(I/240 + D(7)/360 + D(3)/72) + 4*b2
    H = 16*D4 + E2
    aV = 2*(v(g.P(g.V0), 1) + v(g.V1)) + D("0.7072")
    return dict(Phi=Phi, b2=b2, g3=g3, m2=m2, E2=E2, H=H, aV=aV, V1=v(g.V1), F1=v(g.F1), c0maj=v(g.PP(g.V0)))
C0, G1 = D("1.281"), D(6)        # |c_0| <= 24/60 + 16/120 + 48/120 + 20.79/60, |G| <= 18/3
def delta(eps, cells, A=None):
    s = root(eps); A = A or coincidence(); M = [msum(s*D(i)/cells) for i in range(1, cells+1)]
    assert all(M[i] <= M[i+1] for i in range(cells-1))
    Hm = root(sum((D(2)*(2*cells-2*i+1)/(2*cells*cells)*M[i-1]**2 for i in range(1, cells+1)), O))
    c1 = I/BEAM + I/(4*PI_LO*PI_LO); l4 = BEAM*BEAM; th = D(3)/2
    one = th*G1*c1/4*eps
    two = th*eps*eps*((A["H"] + 2*A["aV"] + I/3)/l4 + C0*D("1.8708286934")/(2*PI_LO*BEAM))
    three = th*eps*eps*s*Hm/l4
    return one+two+three, one, two, three
LOGC = D(3)/2*C0/(2*PI_LO*BEAM)

# ---------- Windows (Section 8.7): polynomials in |s| with non-negative coefficients
R2LO = D("1.414213562373095048801688724"); T1 = D("1.000001")
def mom(k):                                                     # <|s|^k> for chi^2 = 630 (1/4-s^2)^4, exact
    def b(k):                                                   # int_0^1 x^k (1-x^2)^4
        c = [1, 0, -4, 0, 6, 0, -4, 0, 1]; return sum(Fr(ci, k+i+1) for i, ci in enumerate(c))
    return b(k)/b(0)/2**k
def pm(a, b):
    c = [D(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): c[i+j] += x*y
    return c
def pa(*l): n = max(map(len, l)); return [sum((p[i] for p in l if i < len(p)), D(0)) for i in range(n)]
def ps(c, a): return [c*x for x in a]
def it(a): return [D(0)] + [x/(i+1) for i, x in enumerate(a)]
def av(a, shift=0): return sum((x*up(mom(i+shift)) for i, x in enumerate(a)), D(0))
def windows(eps, p):                                           # Section 8.7: B, theta, eta, A, L
    a = root(eps/4)*T1; alo = DN.sqrt(DN.divide(eps, D(4))); w = R2*a
    ch = D("1.0051"); sh = D("1.00168"); assert w/2 <= D("0.10007")          # cosh(w/2), sinh(w/2)/(w/2)
    J = [ch*p, sh/R2LO]; Dj = [ch/R2LO, 2*a*a*sh*p]
    q = a/2*up(mom(2))*R2 + p + D("1e-6")
    v = pa([q], ps(2*a, it(J)))
    j1 = ps(2*a*a, it(J)); j0 = it(j1)
    area = pa(ps(1/R2LO, pa([p], j0)), pm(j1, J))
    f = pa(ps(4*a*a, pm(J, J)), ps(4*w, pm(J, Dj)), ps(w, area)); J2 = ps(ch, pa([D(0), w*p*p], it(it(f))))
    V2 = pa([D("1.01")*q*q/R2LO], it(pa(ps(2*a, pm(J, J)), ps(R2, area), ps(2*a, J2), ps(2*w, pm(J, v)))))
    parts = [av(pm(J, J))*2, av(J2)*2, av(pm(J, v))*6*R2, av(V2)*3*R2, av(pm(v, v))*3]; B = sum(parts)*D("1.0001")
    # weights: averages of the forced part at fixed lambda (odd orders cancel)
    m4, m6 = up(mom(4)), up(mom(6)); m2 = up(mom(2))
    X1 = 2*a**3*m4/12 + ch*2*R2*a**4*up(mom(5))/40
    X2 = R2*2*a**3*(m4/24 + m2*m2/4) + 2*R2*a**3*m4/24*D("1.02")
    th = 6/p*D("1.16")*(X1 + X2)                                  # |E^{-1}| <= 1.16
    d1 = th*(D("3.75") + D("0.9")); d2 = th*(D("23.1") + 2*D("3.75")*D("0.9") + D("0.9"))
    assert th < D("0.02")
    h = D("0.52")                                                 # g = (1+-th)^(1/2): |g-1|,|g'|,|g''| <= h th, h d1, h d2 + d1^2/3
    nor = 1 + h*th + 2*h*d1/D("6.2831853") + (h*d2 + d1*d1/3)/D("22.3732"); eta = nor*nor*T1
    A = 63*eta/alo**3
    # linear terms: n-part and rest
    Ln = 2*4/R2LO*a*m2
    G1 = pa([D("1.2")*(X1+X2)], [D(0)]*3+[ch*a*a*R2/6]); G2 = pa([a/R2LO*m2*D("1.01") + D("1.2")*(X1+X2)], [D(0)]*2+[a/R2LO*D("1.01")])
    lG = pa(ps(D(4), G1), ps(6*R2, G2)); L = Ln + a*(av(lG)/2 + 2*av(lG, 1))
    # value of the cost: C = A k/b + B b^2 at b = beta k^(1/3)
    third = D(1)/3
    beta = (A/(2*B))**third*SLACK
    Dc = (A/beta + B*beta*beta)*T1; Lb = L*beta*T1
    return dict(a=a, B=B, parts=parts, th=th, eta=eta, A=A, L=L, beta=beta, Dc=Dc, Lb=Lb)
def start():                                         # dyadic windows and pointwise bound, units k^(2/5)
    c = D("3.28")/8; cost = 2*root(30*c)*D("2.41422")        # sum over j of 2 (30 c k/a_j)^(1/2)
    aJ_lo = D(5); aJ_hi = D(10); assert aJ_lo**5 >= 25*30/c       # b_j <= a_j/5
    ap = D("3.37"); P = 315/ap**4 + (D("2.8285") + D("0.2")*(D("2.85")*up(mom(1)) + D("0.86")*up(mom(2)))*D("1.01"))*ap
    return cost/aJ_lo.sqrt(DN) + P*aJ_hi/2, P

A0 = coincidence(); print("coincidence:", {k: "%.4g" % x for k, x in A0.items()})
check("|H_0| <= 136, |alpha_V| <= 58.6, |V_1| <= 11.98, |b_2| <= 12.1, [P psi]_3 <= 3.56, [PP' psi]_2 <= 27.3", A0["H"] <= 136 and A0["aV"] <= D("58.6") and A0["V1"] <= D("11.98") and A0["b2"] <= D("12.1") and A0["g3"] <= D("3.56") and A0["m2"] <= D("27.3"))
ms = [msum(D(t)) for t in ("0.1", "0.2", "0.283")]
check("mu^(0.1), mu^(0.2), mu^(0.283) <= %.1f, %.0f, %.0f, printed 2.08e3, 1.8e4, 2.3e5" % tuple(ms), ms[0] <= 2080 and ms[1] <= 18000 and ms[2] <= 230000)
CELLS = 16; D0 = {}
for e, printed in (("0.04", "0.011"), ("0.07", "0.065"), ("0.08", "0.14")):
    D0[e] = delta(D(e), CELLS, A0)
    check("delta^_0(%s) <= %.4f, printed %s   (parts %s)" % (e, D0[e][0], printed, " ".join("%.4f" % x for x in D0[e][1:])), D0[e][0] <= D(printed))
check("weight of the logarithm %.5f <= 0.0137" % LOGC, LOGC <= D("0.0137"))
check("|c_0| <= 1.281, |c_0'| <= 2.04", D(24)/60 + D(16)/120 + D(48)/120 + D("20.79")/60 <= D("1.281") and D(24)/60 + D(16)/120 + 2*(D(48)/120 + D("20.79")/60) <= D("2.04"))
amb = 12*PI_UP**2/BEAM**2
check("ambiguity: 144 -> %.2f <= 34.1, 82 -> %.2f <= 19.5" % (144*amb, 82*amb), 144*amb <= D("34.1") and 82*amb <= D("19.5"))
check("control: at eps = 0.12 the bound is above 1", delta(D("0.12"), 6, A0)[0] > 1)
check("control: with 1/60 printed for eps = 0.08 the test fails", not D0["0.08"][0] <= D(1)/60)

p = D("0.003"); W = windows(D("0.08"), p); S, P = start()
print("windows:", {k: ("%.5g" % x if not isinstance(x, list) else ["%.4g" % y for y in x]) for k, x in W.items()}, "start %.4g, pointwise %.4g" % (S, P))
check("B <= 0.0351, A <= 2.281e4, L <= 0.0229, theta <= 0.006, factor 1.024", W["B"] <= D("0.0351") and W["A"] <= 22810 and W["L"] <= D("0.0229") and W["th"] <= D("0.006") and W["eta"] <= D("1.024"))
check("D <= 498, L b <= 1.58, start <= 0.52 kappa^(1/3), pointwise 12.3", W["Dc"] <= 498 and W["Lb"] <= D("1.58") and S*D("0.0074") <= D("0.52") and P <= D("12.3"))
def lhs(t, Dc=D(498), rest=D("1.58")+D("0.52")): return 2*t/D("5.5") + Dc*D("5.5")/(3*t) + rest + D("1e-6")
check("(33): %.3f < 39.6" % lhs(D("39.6")), lhs(D("39.6")) < D("39.6"))
check("control: at 38 it fails", lhs(D(38)) > 38)
thetahat = expo(D("6.67").ln()*5/3)/expo((2/(3*PI_LO)).ln()/3)
check("6.67^(5/3) (3 pi/2)^(1/3) = %.3f >= 39.6" % thetahat, thetahat*D("0.999999") >= D("39.6"))
kK = expo((D("3e-50")*2/(3*PI_LO)).ln()*3/5)/expo(D("39.6").ln()*6/5)
check("kappa K <= %.2e <= 1e-32, its power 1/15 is <= 0.0074" % kK, kK <= D("1e-32") and expo(D("1e-32").ln()/15) <= D("0.0074"))
check("theta_0 K^(-1/2) = 39.6...(kappa K)^(1/3) <= 1e-9", D("39.63")*expo(D("1e-32").ln()/3) <= D("1e-9"))
fifth = lambda x: expo(x.ln()/5)
check("Corollary 23: 6.67 (1.14 + 0.0064 x 34.1)^(1/5) = %.4f <= 7.1; b <= 1.6e-6" % (D("6.67")*fifth(D("1.14")+D("0.0064")*D("34.1"))), D("6.67")*fifth(D("1.14")+D("0.0064")*D("34.1")) <= D("7.1") and D("68.8")*1000*expo(D("1e-32").ln()/3) <= D("1.6e-6"))
lP = 1.616255e-35; r0 = 3000.0; unit = lP**0.4*r0**0.6; LK = math.log(1.02e-11/(2**0.5*lP)); dl = 0.14 + 0.0064*0.0137*LK; Ls = 6.67*(1+dl)**0.2*unit
check("example 1/(3 km): unit %.4e m, l_K = %.1f, delta <= %.4f, L_* = %.3e m, T = %.2e m; printed 1.478e-12, 55, 0.145, 1.02e-11, 3.2e-12" % (unit, LK, dl, Ls, 0.312*Ls), unit < 1.4785e-12 and LK <= 55 and dl <= 0.145 and Ls <= 1.02e-11 and 0.312*Ls <= 3.2e-12)
check("G N theta_0^2 = %.1e <= 3e-50, 5.6/theta_0 = %.1f km" % (lP**2/r0**2, 5.6*r0/1000), lP**2/r0**2*2 <= 3e-50)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
sys.exit(1 if bad else 0)
