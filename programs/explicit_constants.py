"""Section 7 of the paper: the numbers of Theorems 14 and 15 and of Corollary 16. Standard library only.
Part 1 computes upper bounds: only sums, products and quotients of non-negative decimal numbers, rounded upward (differences in a denominator are rounded downward).
Ends with RESULT ALL CHECKS PASSED, or with RESULT CHECKS FAILED and exit code 1."""
import sys, math
from decimal import Decimal as Dec, Context, setcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as Fr
bad = 0
def check(name, cond):
    global bad
    bad += not cond
    print(("ok      " if cond else "FAILED  ") + name)

UP, DOWN = Context(prec=30, rounding=ROUND_CEILING), Context(prec=30, rounding=ROUND_FLOOR)
setcontext(UP)
ZERO, ONE, SLACK = Dec(0), Dec(1), 1 + Dec("1e-25")
PI_UP, PI_LO = Dec("3.14159265358979323846264338328"), Dec("3.14159265358979323846264338327")
ROOT2 = Dec("1.41421356237309504880168872421")               # upper value
BEAM = Dec("22.3732854")                                     # lower value of 4.73004074...^2, clamped beam
def up(q): return Dec(q.numerator)/Dec(q.denominator)        # fraction -> upper decimal
def low(a, b): return DOWN.subtract(a, b)
def root(x): return x.sqrt()*SLACK
def expo(x): return x.exp()*SLACK

# ---------- Part 1: majorants. A list a_0, a_1, ... stands for sum a_k z^k with a_k >= sup|D^k f|/k!  (units K = 1)
def mul(a, b, n): return [sum((a[i]*b[k-i] for i in range(k+1)), ZERO) for k in range(n+1)]
def der(a): return [a[k+1]*(k+1) for k in range(len(a)-1)]
def geometric(n, order):                                     # 1/(1-n(z))
    g = [ONE/low(ONE, n[0])]
    for k in range(1, order+1): g.append(g[0]*sum((n[i]*g[k-i] for i in range(1, k+1)), ZERO))
    return g
def entire(q, shift, order, terms=25):                       # sum_j q^j/(2j+shift)!, the tail is covered by doubling the last term
    s = [2/Dec(math.factorial(2*terms+shift))] + [ZERO]*order
    for j in range(terms-1, -1, -1):
        s = mul(s, q, order); s[0] += 1/Dec(math.factorial(2*j+shift))
    return s
def curvature(r, rotation=True):                             # majorant of the frame components of Riem, five derivatives
    R = [[ONE] for _ in range(6)]
    for k in range(5):
        x = ([r, ONE] + [ZERO]*5)[:k+1]; q = mul(mul(x, x, k), R[0], k)
        S, W = entire(q, 1, k), mul(mul(x, R[0], k), entire(q, 2, k), k)
        new = [(mul(S, R[j+1], k)[k] + (4+j)*mul(W, R[j], k)[k]*(1 if rotation else 0))/(k+1) for j in range(5-k)]
        for j in range(5-k): R[j].append(new[j])
    return R[0]
def geometry(r, rotation=True):
    x = [r, ONE] + [ZERO]*4; S = entire(mul(mul(x, x, 5), curvature(r, rotation), 5), 1, 5)
    n = [S[0]-1] + S[1:]; g = geometric(n, 5); inv = mul(g, g, 5); psi = inv; dens = mul(inv, inv, 5)   # g^{-1}, psi, sqrt|g|
    dlog, dinv = [4*t for t in mul(der(n), g, 4)], der(inv)
    def box(f, o):
        f1, f2 = der(f), der(der(f)); a, c = mul(inv, f2, o), mul(dlog, inv, o)
        b = mul([c[k] + 4*dinv[k] for k in range(o+1)], f1, o)
        return [4*a[k] + b[k] for k in range(o+1)]
    H = mul(box(psi, 3), psi, 3); V0 = [t/2 for t in mul(psi, [H[k]/(k+1) for k in range(4)], 3)]
    return dict(V0=V0, F=box(V0, 1), p=psi[0], h0=S[0]*S[0]-1, a=mul(dens, inv, 1), g0=dens[0])
origin = geometry(ZERO); F0 = origin["F"][0]; B2 = origin["V0"][2] + F0/8 + ONE/8
def m(r):                                                    # the function m(r) of Lemma 18
    d, e = geometry(r), geometry(r*ROOT2)
    c = root((1 + e["h0"])/low(ONE, e["h0"])); xp = ONE - DOWN.divide(ONE, 1 + c); p = d["p"]
    delta1 = p*xp*xp/2 - Dec("0.125"); other = Dec("0.125") - DOWN.divide(low(Dec(2), p), 2*(1+c)*(1+c))
    assert delta1 >= other and c < 2
    al = low(ONE, e["a"][0]-1); assert al > 0
    e6 = e["g0"]*e["g0"]/al*expo(e["a"][1]*r/(2*al))*(4*PI_UP/3)*4/35/6; F = d["F"][0]
    return (d["V0"][3] + (F0*delta1/r if r else ZERO) + d["F"][1]*p*xp*xp/2
            + F*d["V0"][0]*p*p*PI_UP/3*xp**3*r/(4*PI_LO) + F*F*e6*r**3/(4*PI_LO))
def delta0(eps, cells):
    s = root(eps); M = []
    for i in range(1, cells+1):
        u = up(Fr(i, cells)); M.append(m(s*u) + m(s*u/2) + ONE/8)
    assert all(M[i] <= M[i+1] for i in range(cells-1))
    H = [root(sum((2*up(Fr(2*cells-2*i+1, 2*cells*cells))*up(Fr(i, cells))**(2*k)*M[i-1]**2 for i in range(1, cells+1)), ZERO)) for k in range(3)]
    c1 = 1/BEAM + 1/(4*PI_LO*PI_LO); l4 = BEAM*BEAM; c2 = BEAM*2*PI_LO
    one = eps*c1
    two = eps*eps*(12*B2/l4 + B2/Dec("2.44948974278")*c1 + Dec("1.8708286934")*(4*B2 + ONE/2)/c2 + Dec("0.62")/l4 + F0/l4)
    three = 2*eps*eps*root(eps)*(c1*H[2] + 2*H[1]/c2 + 2*H[0]/l4)
    return one + two + three, (one, two, three)
print("|F(0)| <= %.4f   |b_2| <= %.4f   m(0.1), m(0.2), m(0.3), m(0.4) <= %s" % (F0, B2, ", ".join("%.1f" % m(Dec(x)) for x in ("0.1", "0.2", "0.3", "0.4"))))
check("|F(0)| <= 47.9 and |b_2| <= 12.1", F0 <= Dec("47.9") and B2 <= Dec("12.1"))
D0 = {}
for e, n, printed in (("0.04", 40, "0.01"), ("0.10", 40, "0.14"), ("0.15", 60, "0.62")):
    D0[e], parts = delta0(Dec(e), n)
    check("delta_0(%s) <= %.4f, printed %s   (parts %s)" % (e, D0[e], printed, " ".join("%.4f" % x for x in parts)), D0[e] <= Dec(printed))
logc = (4*B2 + ONE/2)/(BEAM*2*PI_LO)
check("coefficient of the logarithm %.4f <= 0.35" % logc, logc <= Dec("0.35"))
amb = 16*PI_UP*PI_UP/(BEAM*BEAM)
check("ambiguity: 216 -> %.2f <= 69, 132 -> %.2f <= 42" % (216*amb, 132*amb), 216*amb <= 69 and 132*amb <= 42)
check("hypothesis (9): 0.35, 69, 42 times 0.15^2 are at most 0.0079, 1.56, 0.95", all(Dec(a)*Dec("0.0225") <= Dec(b) for a, b in (("0.35", "0.0079"), ("69", "1.56"), ("42", "0.95"))))
check("hypothesis (9): delta <= 0.69 + 0.31 = 1 at eps = 0.15", D0["0.15"] <= Dec("0.69"))
check("control: the bound delta_0 is not below 1 at eps = 0.2", delta0(Dec("0.2"), 10)[0] > 1)
check("control: without the rotation of the frame |F(0)| would come out different", geometry(ZERO, False)["F"][0] < Dec("40"))

# ---------- Part 2: the test functions of Section 7.5 (exact)
def pmul(a, b):
    c = [Fr(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): c[i+j] += x*y
    return c
def pder(a): return [k*a[k] for k in range(1, len(a))]
def integral(a): return sum(2*a[k]/Fr(k+1) for k in range(0, len(a), 2))   # over [-1,1]
P = pmul([Fr(1), 0, Fr(-1)], [Fr(1), 0, Fr(-1)]); P2 = pder(pder(P)); norm = integral(pmul(P, P))
check("(1-x^2)^2 on [-1,1]: ||P''||^2/||P||^2 = 63/2, second moment 1/11, on an interval of length one 504", integral(pmul(P2, P2))/norm == Fr(63, 2) and integral(pmul([0, 0, Fr(1)], pmul(P, P)))/norm == Fr(1, 11) and 16*Fr(63, 2) == 504)
def Th(x): return 630*(x**5/5 - 4*x**6/6 + 6*x**7/7 - 4*x**8/8 + x**9/9)
def th(x): return 630*x**4*(1-x)**4 if 0 < x < 1 else 0.0
def dth(x): return 2520*x**3*(1-x)**3*(1-2*x) if 0 < x < 1 else 0.0
def psinorm(n):
    s = 0.0
    for i in range(n):
        x = (i+0.5)/n; u = Th(2*x)-Th(x) if x < 0.5 else Th(1-x); u1 = 2*th(2*x)-th(x); u2 = 4*dth(2*x)-dth(x)
        s += (u2/(2*u**0.5) - u1*u1/(4*u**1.5))**2
    return s/n
c = psinorm(20000)
check("||Psi''||^2 = %.3f, printed 240 as an upper bound (floating point, two grids)" % c, c < 239.5 and abs(c - psinorm(10000)) < 1e-2)

# ---------- Part 3: the sum in the proof of Theorem 15, units D^{1/2}/rho^2, D = (1+delta) G N, kappa = D/(2 pi)
k = 1/(2*math.pi); b6 = 4*31.5/(2*3/22); Pc = 31.5/b6**(2/3) + 3/22*b6**(1/3); rs = (6*240/7/Pc)**0.25; x = 2**-0.5
start = Pc*rs/2*max(x**-3/3 + x, x**3/3 + 1/x)*math.sqrt(k)
def total(eta, eps, dk=2.9e-5): return eta/2 + 504*k*2/eta + 504*k*math.sqrt(dk*eps**3/eps) + start*eps
check("P = %.4f, rho_* = %.4f, start %.4f: printed 1.59, 3.38, 1.77" % (Pc, rs, start), Pc < 1.59 and rs < 3.38 and start < 1.77)
check("eta = 18.8 is enough for eps = 0.15 (%.3f < 18.8), 0.1, 0.05, 0.01" % total(18.8, 0.15), all(total(18.8, e) < 18.8 for e in (0.15, 0.1, 0.05, 0.01)))
check("control: eta = 17.5 is not enough", total(17.5, 0.01) > 17.5)
w = (k*2.9e-5)**(1/6)
check("lengths: b = %.3f rho <= rho/2, 2^(1/2) rho_* = %.3f rho <= rho" % (b6**(1/6)*w, math.sqrt(2)*rs*w), b6**(1/6)*w <= 0.5 and math.sqrt(2)*rs*w <= 1)
check("18.8/0.15 = %.1f, times 2^(1/2) %.1f; 18.8 x 2^(1/2) = %.1f; printed 125.4, 177.3, 26.6" % (18.8/0.15, 18.8/0.15*2**0.5, 18.8*2**0.5), 18.8/0.15 <= 125.4 and 18.8/0.15*2**0.5 <= 177.3 and 18.8*2**0.5 <= 26.6)

# ---------- Part 4: sizes (Section 7.6) and Corollary 16
lP, H0 = 1.616255e-35, 70e3/3.0856776e22/2.99792458e8
rho = 0.244e-3
for _ in range(20):
    dl = float(D0["0.15"]) + 0.35*0.0225*abs(math.log(rho/(2**0.5*lP))); fac = 18.8/0.15*math.sqrt(1+dl); rho = math.sqrt(0.15*fac*lP/H0)
check("Planck length in the logarithm: delta <= %.2f, factor %.0f, K^(-1/2) = %.2f mm, rho = %.2f mm, 6/H_0 = %.0f Gyr" % (dl, fac, rho/0.15**0.5*1e3, rho*1e3, 6/H0/9.4607e15/1e9),
      dl < 1.19 and fac < 186 and round(rho/0.15**0.5*1e3, 2) == 0.63 and round(rho*1e3, 2) == 0.24 and round(6/H0/9.4607e15/1e9) == 84)
check("control: with the Planck length in the logarithm hypothesis (9) fails", 0.35*0.0225*abs(math.log(rho/(2**0.5*lP))) > 0.31)
fk = 2*math.sqrt(4.77e5*k*18/5)
check("formulas (57) to (61) of Fewster and Kontou for mass zero: %.0f, printed 1.05e3; doubled constant %.0f, printed 1.5e3" % (fk, fk*2**0.5), abs(fk-1.05e3) < 5 and fk*2**0.5 <= 1.5e3)
def eps_t(T, l0=1.0, c3=0.0, c4=0.0): return min(0.15, (0.31/max(1e-300, 0.35*abs(math.log(T/(2**0.5*l0))) + 69*abs(c3) + 42*abs(c4)))**0.5)
Ts = [10.0**-j for j in range(0, 300, 10)]
check("Corollary 16: with eps_t the bound is delta <= 1 on all short lengths", all(0.69 + eps_t(T)**2*0.35*abs(math.log(T/2**0.5)) <= 1 + 1e-12 for T in Ts))
check("control: with the constant value 0.15 it is not", any(0.69 + 0.0225*0.35*abs(math.log(T/2**0.5)) > 1 for T in Ts))
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
sys.exit(1 if bad else 0)
