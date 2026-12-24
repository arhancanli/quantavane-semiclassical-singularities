"""Section 10, exact examples: S^4 (de Sitter), R x S^3, R^2 x S^2, all of radius 1, one-forms, Riemannian signature (tau = i t along the geodesic).
Hadamard coefficients from the transport equations as polynomials in a = |flat separation|^2, b = theta^2 with rational coefficients; then d d' H by
second order dual numbers in the ambient space, with 80 digits, at tau = 1e-6 and 1e-7. Tested: the trace, the energy densities, the closed forms of Section 10.3
and the first order G_1. Needs mpmath. Ends with RESULT ALL CHECKS PASSED or RESULT CHECKS FAILED and exit code 1."""
import sys
from fractions import Fraction as Fr
from math import factorial
from mpmath import mp, mpf, sin, cos, tan, sinh, log, sqrt
mp.dps = 80; ORD = 4; bad = 0
def check(name, cond):
    global bad; bad += not cond; print(("ok      " if cond else "FAILED  ") + name)
# polynomials in (a, b): dict (i, j) -> Fraction, total degree <= ORD
def pmul(p, q):
    r = {}
    for (i, j), x in p.items():
        for (k, l), y in q.items():
            if i+j+k+l <= ORD: r[(i+k, j+l)] = r.get((i+k, j+l), 0) + x*y
    return r
def padd(*l):
    r = {}
    for c, p in l:
        for k, x in p.items(): r[k] = r.get(k, 0) + c*x
    return r
def bser(c): return {(0, k): Fr(x) for k, x in enumerate(c) if k <= ORD and x}
def sinv(c, n):                                                # reciprocal of a power series, c[0] = 1
    r = [Fr(1)]
    for k in range(1, n): r.append(-sum(c[i]*r[k-i] for i in range(1, k+1)))
    return r
def smul(a, b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))]
def sexpo(a, p):                                               # a^p, a[0] = 1
    r = [Fr(1)]
    for k in range(1, len(a)): r.append(sum((p*i-(k-i))*a[i]*r[k-i] for i in range(1, k+1))/k)
    return r
n = ORD+3
S = [Fr((-1)**k, factorial(2*k+1)) for k in range(n)]; Co = [Fr((-1)**k, factorial(2*k)) for k in range(n)]
tos = sinv(S, n); tcot = smul(Co, tos)                         # theta/sin, theta cot
q2 = smul(tcot, tcot); s2 = smul(tos, tos); cs = smul(tcot, tos)
AC2 = [(q2[k+1] + s2[k+1] - 2*cs[k+1]) for k in range(n-1)]    # (cot - 1/sin)^2
def da(p): return {(i-1, j): i*x for (i, j), x in p.items() if i}
def db(p): return {(i, j-1): j*x for (i, j), x in p.items() if j}
def up(p, i0, j0): return {(i+i0, j+j0): x for (i, j), x in p.items() if i+j+i0+j0 <= ORD}
def lapl(f, p, m): return padd((2*p, da(f)), (4, up(da(da(f)), 1, 0)), (2, db(f)), (4, up(db(db(f)), 0, 1)), (2*(m-1), pmul(bser(tcot), db(f))))
def Pm(al, be, p, m):                                          # Hodge operator nabla^2 - Ric on al Pi + be n n'
    bo = db_div(be)
    ra = padd((1, lapl(al, p, m)), (-1, pmul(bser(AC2), al)), (-2, pmul(bser(cs), bo)), (-(m-1), al))
    rb = padd((1, lapl(be, p, m)), (m-2, pmul(bser(AC2), al)), (-2, pmul(bser(cs), bo)), (-(m-1), pmul(bser([x+y for x, y in zip(q2, s2)]), bo)), (-(m-1), be))
    return ra, rb
def db_div(be): assert all(j > 0 or x == 0 for (i, j), x in be.items()); return {(i, j-1): x for (i, j), x in be.items() if j}
def avg(f, w): return {(i, j): x*Fr(1, 2*(i+j)+w) for (i, j), x in f.items()}
def coefficients(m):
    p = 4-m; e = Fr(m-1, 2); psi, ipsi = bser(sexpo(tos, e)), bser(sexpo(tos, -e))
    def nxt(al, be, w):
        ra, rb = Pm(al, be, p, m); return tuple(padd((Fr(1, 2), pmul(psi, avg(pmul(ipsi, r), w)))) for r in (ra, rb))
    def nxs(f, w): return padd((Fr(1, 2), pmul(psi, avg(pmul(ipsi, lapl(f, p, m)), w))))
    v0 = nxt(psi, {}, 1); v1 = nxt(*v0, 2); s0 = nxs(psi, 1); s1 = nxs(s0, 2)
    return psi, v0, v1, s0, s1
# dual numbers u + v e1 + w e2 + z e1 e2
class X:
    def __init__(s, u, v=0, w=0, z=0): s.c = (mpf(u), mpf(v), mpf(w), mpf(z))
    def __add__(s, o): o = o if isinstance(o, X) else X(o); return X(*[p+q for p, q in zip(s.c, o.c)])
    __radd__ = __add__
    def __neg__(s): return X(*[-p for p in s.c])
    def __sub__(s, o): return s + (-o if isinstance(o, X) else X(-o))
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o):
        o = o if isinstance(o, X) else X(o); a, b = s.c, o.c
        return X(a[0]*b[0], a[0]*b[1]+a[1]*b[0], a[0]*b[2]+a[2]*b[0], a[0]*b[3]+a[3]*b[0]+a[1]*b[2]+a[2]*b[1])
    __rmul__ = __mul__
    def fun(s, f, f1, f2): u, v, w, z = s.c; return X(f, f1*v, f1*w, f1*z + f2*v*w)
    def inv(s): u = s.c[0]; return s.fun(1/u, -1/u**2, 2/u**3)
    def log(s): u = s.c[0]; return s.fun(log(u), 1/u, -1/u**2)
def peval(p, a, b):
    A, B = [X(1)], [X(1)]
    for _ in range(ORD): A.append(A[-1]*a); B.append(B[-1]*b)
    r = X(0)
    for (i, j), x in p.items(): r = r + A[i]*B[j]*(mpf(x.numerator)/x.denominator if isinstance(x, Fr) else x)
    return r
acos2 = [Fr(2)]                                               # arccos(1-u)^2 = sum_{k>=1} c_k u^k, c_{k+1}/c_k = k^2/((k+1)(2k+1))
for k in range(1, 70): acos2.append(acos2[-1]*Fr(k*k, (k+1)*(2*k+1)))
def jets(m, tau, fld):
    """M[name][a][b][c][d] = nabla_a nabla_b' of the tensors U^E, V^E, H at distance tau along the geodesic; frame 0 = tau direction"""
    psi, v0, v1, _, _ = fld; p = 4-m; dim = p + m + 1; zero = [mpf(0)]*dim
    def unit(i): e = list(zero); e[i] = mpf(1); return e
    if m == 4: x0 = [cos(tau), sin(tau)] + [mpf(0)]*3; y0 = unit(0); ex = [[-sin(tau), cos(tau)] + [mpf(0)]*3] + [unit(i) for i in (2, 3, 4)]; ey = [unit(i) for i in (1, 2, 3, 4)]
    else: y0 = unit(p); x0 = list(y0); x0[0] = tau; ex = [unit(i) for i in range(p)] + [unit(p+1+i) for i in range(m)]; ey = ex
    new = lambda: [[[[None]*4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    out = {k: new() for k in "UVH"}; out.update(xU=new(), xV=new(), yU=new(), yV=new(), oU=new(), oV=new())
    for a in range(4):
        for b in range(4):
            x = [X(x0[i], ex[a][i]) for i in range(dim)]; y = [X(y0[i], 0, ey[b][i]) for i in range(dim)]
            A = sum(((x[i]-y[i])*(x[i]-y[i]) for i in range(p)), X(0)); c = sum((x[i]*y[i] for i in range(p, dim)), X(0))
            u = sum(((x[i]-y[i])*(x[i]-y[i]) for i in range(p, dim)), X(0))*mpf(0.5)      # 1 - c (points stay on the sphere to the order used)
            B, pw = X(0), X(1)
            for ck in acos2: pw = pw*u; B = B + pw*(mpf(ck.numerator)/ck.denominator)
            sig = (A+B)*mpf(0.5); ps, al0, be0, al1, be1 = [peval(q, A, B) for q in (psi, v0[0], db_div(v0[1]), v1[0], db_div(v1[1]))]
            ts = peval(bser(tos), A, B); xs, ys = x[p:], y[p:]; k1 = (c+1).inv(); nn = m+1
            f0, f1 = [peval(q, A, B) for q in (fld[3], fld[4])]
            Xv = [-(ts*(ys[i]-c*xs[i])) for i in range(nn)]; Yv = [-(ts*(xs[i]-c*ys[i])) for i in range(nn)]
            z = [[(X(1) if i == j else X(0)) - (xs[i]+ys[i])*xs[j]*k1 for j in range(nn)] for i in range(nn)]
            zy = [sum((z[i][j]*ys[j] for j in range(nn)), X(0)) for i in range(nn)]
            Pi = [[z[i][j] - zy[i]*ys[j] for j in range(nn)] for i in range(nn)]
            al = al0 - sig*al1; be = be0 - sig*be1; f = f0 - sig*f1; L = sig.log(); si = sig.inv()
            for ci in range(4):
                for di in range(4):
                    Us = Vs = X(0)
                    fl = sum(ex[ci][i]*ey[di][i] for i in range(p))
                    Us = Us + ps*fl; Vs = Vs + f*fl
                    for i in range(nn):
                        for j in range(nn):
                            w = ex[ci][p+i]*ey[di][p+j]
                            if w: Us = Us + ps*Pi[i][j]*w; Vs = Vs + (al*Pi[i][j] + be*Xv[i]*Yv[j])*w
                    H = Us*si - Vs*L
                    for nme, q in (("U", Us), ("V", Vs), ("H", H)): out[nme][a][b][ci][di] = q.c[3]
                    for nme, q in (("U", Us), ("V", Vs)): out["o"+nme][a][b][ci][di], out["x"+nme][a][b][ci][di], out["y"+nme][a][b][ci][di] = q.c[:3]
    return out
def FF(M, a, b, c, d): return M[a][c][b][d] - M[a][d][b][c] - M[b][c][a][d] + M[b][d][a][c]     # <F_ab F_c'd'>
def ET(M): return (sum(-FF(M, 0, i, 0, i) for i in (1, 2, 3)) + sum(FF(M, i, j, i, j) for i in (1, 2, 3) for j in range(i+1, 4)))/2
def EN(M):   # k = u + e_1, u = i tau-direction: F_0i F_0'i' -> -F F, mixed terms cancel in the sum over both orders up to a factor i that is odd in tau
    return sum(-FF(M, 0, i, 0, i) + FF(M, 1, i, 1, i) for i in (2, 3)), sum(FF(M, 0, i, 1, i) + FF(M, 1, i, 0, i) for i in (2, 3))
res = {}
for m in (4, 3, 2):
    fld = coefficients(m); psi, v0, v1, s0, s1 = fld; g = lambda q: q.get((0, 0), Fr(0))
    sph, flat, sc = g(v1[0]), g(s1), g(s1); p = 4-m
    mix = [flat]*p + [sph]*m; tr = sum(mix); trace = tr - 2*sc; qT = 4*mix[0] - Fr(3, 2)*tr + sc
    qk = 4*(mix[0]-mix[1])                                     # 4 v_kk = 4 (v_00 + v_11), v_11 = - mixed component
    R2_, Ric2, Rm2 = Fr((m*(m-1))**2), Fr(m*(m-1)**2), Fr(2*m*(m-1))
    check("m = %d: tr v - 2 v0 = %s = (-13 Riem^2 + 88 Ric^2 - 25 R^2)/720" % (m, trace), trace == (-13*Rm2 + 88*Ric2 - 25*R2_)/720)
    out = []
    for tau in (mpf(10)**-6, mpf(10)**-7):
        J = jets(m, tau, fld); e = ET(J["H"]); nn_, od = EN(J["H"])
        if m == 4: w = 24/(16*sin(tau/2)**4)
        elif m == 3:
            sh = lambda t: 1/(4*sinh(t/2)**2)
            d2 = lambda t: (3/(8*sinh(t/2)**4) + 1/(4*sinh(t/2)**2))
            w = 4*(d2(tau) - sh(tau))
        else: w = 24/tau**4 - mpf(4)/3/tau**2 + mpf(1)/30*log(tau**2/2)
        out.append((w - e, mpf(4)/3*w - nn_ if m != 2 else None, od))
    res[m] = (out, qT, qk)
    print("m = %d: limit of 8 pi^2 (E(W) - E(H)) = %s, %s;  q_T = %s, q_N = %s" % (m, mp.nstr(out[0][0], 15), mp.nstr(out[1][0], 15), qT, qk))
# the closed forms of Section 10.3, Lorentzian components: a factor i for each index 0, t = -i tau, tensors with lower indices change sign
from mpmath import mpc
def lor(M, sign): return [[[[sign*M[a][b][c][d]*mpc(0, 1)**([a, b, c, d].count(0)) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
def con(T, *vs):                                               # contraction of a 4-tensor with vectors
    return sum(T[a][b][c][d]*vs[0][a]*vs[1][b]*vs[2][c]*vs[3][d] for a in range(4) for b in range(4) for c in range(4) for d in range(4) if vs[0][a] and vs[1][b] and vs[2][c] and vs[3][d])
def cT(F): return sum(F(a, a, b, b) - F(a, b, b, a) for a in range(4) for b in range(4))/2
def decomposition(m, tau, fld):
    J = jets(m, tau, fld); I_ = mpc(0, 1); t = -I_*tau; rg = range(4); sp = (1, 2, 3)
    MU, MV, MH = lor(J["U"], -1), lor(J["V"], -1), lor(J["H"], 1)
    one = lambda A, which: [[[-A[a if which == 0 else 0][a if which == 1 else 0][c][d]*I_**([a, c, d].count(0)) for d in rg] for c in rg] for a in rg]
    val = lambda A: [[-A[0][0][c][d]*I_**([c, d].count(0)) for d in rg] for c in rg]
    xU, yU, xV, yV, V = one(J["xU"], 0), one(J["yU"], 1), one(J["xV"], 0), one(J["yV"], 1), val(J["oV"]); psi = val(J["oU"])[0][0]
    fac_ = {4: tau/sin(tau), 3: mpf(1), 2: mpf(1)}[m]; w = [[(fac_-1)/t**2 if i == j else mpf(0) for j in sp] for i in sp]; trw = sum(w[i][i] for i in range(3))
    trE = sum(V[b][b] for b in rg); L = log(tau**2/2)
    al = lambda x, y: sum(x[0][i][i] - y[0][i][i] - x[i][0][i] + y[i][i][0] for i in sp)/t
    E_ = 2*psi*trw + 2*al(xU, yU) + 2*cT(lambda a, b, c, d: MU[a][b][c][d]) + 3*trE
    S_ = -al(xV, yV) + trw*trE - sum(w[i][j]*V[j+1][i+1] for i in range(3) for j in range(3))
    T1 = 24*psi/t**4 + E_/t**2 + L*cT(lambda a, b, c, d: MV[a][b][c][d]) + S_
    T0 = sum(MH[a][a][b][b] - MH[a][b][b][a] - MH[b][a][a][b] + MH[b][b][a][a] for a in rg for b in range(a+1, 4))/2
    e = [[mpf(i == j) for j in rg] for i in rg]; k = [mpf(1), mpf(1), mpf(0), mpf(0)]
    cN = lambda M: sum(con(M, k, k, e[i], e[i]) - con(M, k, e[i], e[i], k) - con(M, e[i], k, k, e[i]) + con(M, e[i], e[i], k, k) for i in (2, 3))
    kk = lambda A: sum(k[a]*k[b]*A[a][b] for a in rg for b in rg); dk = lambda A, c, d: sum(k[a]*A[a][c][d] for a in rg)
    aN = lambda x, y: sum(dk(x, i, i) - dk(y, i, i) - sum(k[c]*(x[i][c][i] - y[i][i][c]) for c in rg) for i in (2, 3))/t
    ii = V[2][2] + V[3][3]; EN_ = 8*psi*w[0][0] + 4*aN(xU, yU) + 2*cN(MU) + 4*(kk(V) + ii)
    SN_ = -2*aN(xV, yV) + 2*sum(w[0][0]*V[i][i] - w[0][i-1]*(V[i][0]+V[i][1]+V[0][i]+V[1][i]) + w[i-1][i-1]*kk(V) for i in (2, 3))
    N1 = 32*psi/t**4 + EN_/t**2 + L*cN(MV) + SN_
    return abs(T1/T0 - 1), abs(N1/cN(MH) - 1), abs(T0 - ET(J["H"])), 24*(psi-1)/t**2, E_, 32*(psi-1)/t**2, EN_
for m in (4, 3, 2):
    d = decomposition(m, mpf("0.3"), coefficients(m))
    check("m = %d: closed forms (T) and (N) agree with the direct derivatives (relative errors %s, %s)" % (m, mp.nstr(d[0], 2), mp.nstr(d[1], 2)), d[0] < mpf(10)**-50 and d[1] < mpf(10)**-50 and d[2] < mpf(10)**-50)
near = lambda x, y: abs(x-y) < mpf(10)**-8
# first order: G_1 = (24 D_2 + E_0)/2 for T, (32 D_2 + E_0)/2 for N, against the formula with r_0i, r_ij; expected values also from the exact two-point functions
wrong = 0
for m, gT, gN in ((4, mpf(-2), mpf(-8)/3), (3, mpf(2), mpf(8)/3), (2, mpf(2)/3, mpf(4)/3)):
    d = decomposition(m, mpf(10)**-6, coefficients(m)); r0i = [1 if m == 4 else 0]*3; rij = {(i, j): (-1 if m > 2 or (i, j) == (2, 3) else 0) for (i, j) in ((1, 2), (1, 3), (2, 3))}
    fT = -mpf(4)/3*sum(r0i) - mpf(2)/3*sum(rij.values()); fN = -mpf(4)/3*r0i[0] - 2*(r0i[1]+r0i[2]) - mpf(2)/3*(rij[1, 2]+rij[1, 3]) - mpf(4)/3*rij[2, 3]
    a, b = (d[3]+d[4])/2, (d[5]+d[6])/2; wrong += m == 4 and near(d[3] + d[4]/2, gT)
    check("m = %d: G_1 = %s (T), %s (N) from the closed form, from the curvature and from the two-point function" % (m, mp.nstr(a.real, 6), mp.nstr(b.real, 6)), near(a, gT) and near(b, gN) and near(fT, gT) and near(fN, gN))
check("control: 24 D_2 + E_0/2 in the place of (24 D_2 + E_0)/2 fails in de Sitter space (in the two others D_2 = 0)", wrong == 0)
fr = lambda q: mpf(q.numerator)/q.denominator
check("de Sitter: 8 pi^2 T_00 = 31/60 (T_ab = 31 H^4 g_ab/480 pi^2)", near(res[4][0][1][0] + fr(res[4][1]), mpf(31)/60))
check("R x S^3: 8 pi^2 T_00 = 11/30 (Casimir energy density 11/240 pi^2)", near(res[3][0][1][0] + fr(res[3][1]), mpf(11)/30))
check("R^2 x S^2: poles 24/t^4 + (4/3)/t^2 and logarithm 1/30 as from two scalars with l >= 1 (two distances agree)", near(res[2][0][0][0], res[2][0][1][0]))
check("de Sitter: 8 pi^2 T_kk = 0", near(res[4][0][1][1] + fr(res[4][2]), 0))
check("R x S^3: 8 pi^2 T_kk = 4/3 * 11/30", near(res[3][0][1][1] + fr(res[3][2]), mpf(44)/90))
check("terms odd in t vanish", all(abs(o[2]) < mpf(10)**-8 for r in res.values() for o in r[0]))
check("control: without the conserving term de Sitter fails", not near(res[4][0][1][0], mpf(31)/60))
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED"); sys.exit(1 if bad else 0)
