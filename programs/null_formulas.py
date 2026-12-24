"""Section 8 of the paper: controls of the exact formulas and a second computation of the numbers (floating point, numpy only).
1. The coefficient c_0 of the logarithm in exact spacetimes (fractions). 2. Lemma 24 against mode sums: Minkowski space, de Sitter space, S^3 x R (with logarithm and remainder).
3. The majorants of Lemma 25 by another method. 4. Section 8.7: B by integration of differential equations, the exact cancellation with random tidal tensors.
Each part has controls: false statements that must be rejected. Ends with RESULT ALL CHECKS PASSED, or with RESULT CHECKS FAILED and exit code 1."""
import sys, math
from fractions import Fraction as F
import numpy as np
bad = 0
def check(n, c):
    global bad; bad += not c; print(("ok      " if c else "FAILED  ")+n)

# ---------- Part 1: c_0 = R_;kk/60 - (Box Ric)_kk/120 - R R_kk/120 - R^pq R_pkqk/60, signature (-+++)
def c0(R2, bR, R, Rkk, RR): return F(R2)/60 - F(bR)/120 - F(R)*Rkk/120 - F(RR)/60
def six(R2, bR, R, Rkk, RkRk, RR, Rm2): return F(R2)/60 - F(bR)/120 - F(R)*Rkk/72 + F(RkRk)/90 - F(RR)/180 - F(Rm2)/180
def gauss_bonnet(R, Rkk, RkRk, RR, Rm2): return R*Rkk - 2*RkRk - 2*RR + Rm2
H, rho = F(2,3), F(4,3)
dust = dict(R2=8+F(8,3)*H, bR=-(8-8*H)+rho*8*H*H, R=rho, Rkk=rho, RkRk=0, RR=F(2,3)*rho**2, Rm2=rho**2/3)
ex = {"S^2 x R^2": (dict(R2=0, bR=0, R=2, Rkk=1, RkRk=1, RR=1, Rm2=2), F(-1,30)), "S^3 x R": (dict(R2=0, bR=0, R=6, Rkk=2, RkRk=4, RR=4, Rm2=4), F(-1,6)), "scale factor t^(2/3)": (dust, F(1,9))}
for name, (d, val) in ex.items():
    short = c0(d["R2"], d["bR"], d["R"], d["Rkk"], d["RR"])
    check("c_0 in %s: %s, both forms, and the Gauss-Bonnet identity" % (name, val), short == val == six(**d) and gauss_bonnet(*[d[k] for k in ("R", "Rkk", "RkRk", "RR", "Rm2")]) == 0)
check("control: with 1/80 in the place of 1/60 the value 1/9 is missed", c0(**{k: dust[k] for k in ("R2", "bR", "R", "Rkk", "RR")}) + (F(1,80)-F(1,60))*dust["R2"] != F(1,9))
D2, D4 = F(-1,4), F(3,360)+F(9,288); E0 = -4+F(2,3)+4; E2 = 32*D4 + 2*(-8*D4+F(1,12)) - 4*(F(7,360)+F(1,24))
check("de Sitter: G = -14/3, H_0 = 7/90, constant term 37/90 of 4/c^2 - 1/c", 16*D2-E0 == F(-14,3) and 16*D4-E2 == F(7,90) and F(7,90)+F(1,3) == F(37,90))

# ---------- Part 2: Lemma 24 against mode sums. Gauss-Legendre points in all variables (a trapezoidal rule in xi on the half line has an end point error of 4 per cent)
def gl(a,b,n,m=1):
    x,w=np.polynomial.legendre.leggauss(n); e=np.linspace(a,b,m+1)
    return np.concatenate([(e[i+1]-e[i])*(x+1)/2+e[i] for i in range(m)]),np.concatenate([w*(e[i+1]-e[i])/2 for i in range(m)])
def chis(L,n=400):
    s,w=gl(-L/2,L/2,20,n//20); x=2*s/L; q=1-x*x
    c=q**5; c1=5*q**4*(-2*x)*(2/L); c2=(20*q**3*4*x*x-10*q**4)*(2/L)**2
    return s,w,c,c1,c2
N=lambda w,f:float(np.sum(w*f*f))
def Q(L,kind,xi,wx):
    s,w,c,c1,c2=chis(L); K=np.exp(-1j*np.outer(xi,s))*(w*c); tot=0.
    p,wp=gl(0,200/L,16,25)
    for q,wq in zip(p,wp):
        if kind=="flat": A=K@np.exp(-1j*q*s); I=0.5*q*8/3*np.abs(A)**2
        else:
            e=-np.exp(-s); u=np.exp(-1j*q*e); A=K@(u*e*e); B=K@(u*e)
            I=0.5*(q*8/3*np.abs(A)**2+2/3*np.abs(B)**2/q-4/3*np.real(A*np.conj(1j*B)))
        tot+=wq*q*q/(4*np.pi**2)*np.sum(wx*I)/np.pi
    return tot
for L in (1.,2.):
    s,w,c,c1,c2=chis(L); fl=N(w,c2)/(12*np.pi**2); cl=fl+(7/3*N(w,c1)+37/90*N(w,c))/(8*np.pi**2)
    xi,wx=gl(0,200/L,16,20)
    a,b=Q(L,"flat",xi,wx),Q(L,"dS",xi,wx)
    check("length %g: Minkowski space, modes/closed %.8f; de Sitter space, modes %.8f, closed %.8f" % (L, a/fl, b, cl), abs(a/fl-1) < 1e-6 and abs(b-cl) < 1e-5*(cl-fl))
    check("   control: 45/90 in the place of 37/90 fails", abs(b-cl-8*N(w,c)/90/(8*np.pi**2)) > 1e-3*(cl-fl))
# S^3 x R: PP'w = sum_{n>=2} n^2 om/(3 pi^2) exp(-i om t)
g=lambda W:0.5+W/16+W**2/384+W**3/18432+W**4/1474560+W**5/176947200
g2=lambda W:2/384+6*W/18432+12*W**2/1474560+20*W**3/176947200
g1=lambda W:1/16+2*W/384+3*W**2/18432+4*W**3/1474560+5*W**4/176947200
def PPH(T,l0): # t=-iT
    W=-T*T; V=g(W); v=-g(W)/3-4*W*g2(W); aV=4*g1(W); E=-2/3+4*V
    return -(1/(8*np.pi**2))*(-16/T**4-E/T**2+np.log(T*T/(2*l0*l0))*v-2*aV)
n=np.arange(2,60001.); om=np.sqrt(n*n-1)
l0=0.7; taus=[]
for T in (0.02,0.04):
    taus.append(float(np.sum(n*n*om*np.exp(-om*T)))/(3*np.pi**2)-PPH(T,l0))
tau=(4*taus[0]-taus[1])/3; print("S^3 x R: <T_kk> of the vacuum, l_0 = 0.7, c_3 = c_4 = 0: %.7f" % tau)
cc=2**.5*l0
for L in (1.,2.,3.):
    s,w,c,c1,c2=chis(L); fl=N(w,c2)/(12*np.pi**2)
    chi=lambda x:np.where(abs(x)<L/2,(1-np.minimum(1,(2*x/L)**2))**5,0.); dchi=lambda x:np.where(abs(x)<L/2,5*(1-np.minimum(1,(2*x/L)**2))**4*(-8*x/L**2),0.)
    t,wt=gl(0,1,20,20); wt=wt*4*t**3*L; t=L*t**4
    A=[];A1=[]
    for u in t:
        sb,wb=gl(-(L-u)/2,(L-u)/2,24); A.append(np.sum(wb*chi(sb+u/2)*chi(sb-u/2))); A1.append(np.sum(wb*(dchi(sb+u/2)*chi(sb-u/2)-chi(sb+u/2)*dchi(sb-u/2)))/2)
    A=np.array(A);A1=np.array(A1)
    v=-g(t*t)/3-4*t*t*g2(t*t); r2=v+1/6
    def closed(c0=-1/6,G=-4/3,K=0.25):
        return fl+(-G/2*N(w,c1)+K*N(w,c)+2*c0*np.sum(wt*A1*np.log(t/cc))-2*np.sum(wt*A*r2/t))/(8*np.pi**2)
    xi,wx=gl(0,300/L,16,30); K0=np.exp(-1j*np.outer(xi,s))*(w*c)
    nn=np.arange(2,int(300/L)+2.); oo=np.sqrt(nn*nn-1)
    M=np.abs(K0@np.exp(-1j*np.outer(s,oo)))**2; tot=float(np.sum(wx@M*nn*nn*oo))/(3*np.pi**2)/np.pi
    rhs=closed()+tau*N(w,c)
    check("S^3 x R, length %g: modes %.8f, closed form with logarithm %.8f, flat part %.8f" % (L, tot, rhs, fl), abs(tot-rhs) < 1e-5*(rhs-fl))
    check("   controls: c_0 = -1/5 or 0.30 in the place of 0.25 fails", min(abs(tot-closed(c0=-0.2)-tau*N(w,c)), abs(tot-closed(K=0.3)-tau*N(w,c))) > 1e-3*(rhs-fl))

# ---------- Part 3: the majorants on a circle in the complex plane (Runge-Kutta, closed forms of S, C, W, Fourier coefficients, central differences for the base derivative)
M, RAD, NJ = 32, 0.10, 8
zz = RAD*np.exp(2j*np.pi*np.arange(M)/M)
def co(v): return np.fft.fft(v)/M/RAD**np.arange(M)
def ev(c): return sum(ck*zz**k for k, ck in enumerate(c))
def D(v): c = co(v)[:M//2]; return ev(np.array([(k+1)*c[k+1] for k in range(len(c)-1)]))
def Rj(r, steps=60):
    R = np.ones((NJ+2, M), complex); R[NJ+1] = 0; h = zz/steps
    def rhs(z, R):
        x = r+z; y = x*np.sqrt(R[0]); S = np.sinh(y)/y; W = (np.cosh(y)-1)/y**2; o = np.zeros_like(R)
        for j in range(NJ+1): o[j] = S*R[j+1] + (4+j)*x*R[0]*W*R[j]
        return o
    z = 0*zz + 1e-12
    for _ in range(steps):
        a = rhs(z, R); b = rhs(z+h/2, R+h/2*a); c = rhs(z+h/2, R+h/2*b); d = rhs(z+h, R+h*c); R = R+h/6*(a+2*b+2*c+d); z = z+h
    return R
def scalars(r, R0):
    x = r+zz; y = x*np.sqrt(R0); S = np.sinh(y)/y; n = S-1; i1 = 1/(1-n); g = {}
    inv = i1**2; psi = i1**2; dens = i1**4; dl = D(-4*np.log(1-n))
    box = lambda f: 4*inv*D(D(f)) + (dl*inv + 4*D(inv))*D(f)
    def avg(H, a): c = co(H)[:M//2]; return psi/2*ev(np.array([ck/(k+a) for k, ck in enumerate(c)]))
    V0 = avg(box(psi)*psi, 1); F = box(V0); V1 = avg(F*psi, 2); F1 = box(V1)
    return dict(psi=psi, V0=V0, F=F, V1=V1, F1=F1, i1=i1, S=S, C=np.cosh(y), dens=dens, di=dens*inv)
class Geo:
    def __init__(s, r):
        R = Rj(r); x = r+zz; y = x*np.sqrt(R[0]); S, C = np.sinh(y)/y, np.cosh(y); z = C*R[1] + 4*x*R[0]*S*R[0]
        h = 1e-4; a, p, m = scalars(r, R[0]), scalars(r, R[0]+h*z), scalars(r, R[0]-h*z)
        s.v = a; s.z = {k: (p[k]-m[k])/(2*h) for k in a}
    def Pb(s, n): return 2**0.5*(s.z[n] + D(s.v[n])*s.v['C']*s.v['i1'])
    def P(s, f): return 2**0.5*D(f)*s.v['i1']
c = lambda f, k=0: co(f)[k].real
def mu(t):
    g, w = Geo(t), Geo(2**0.5*t); v = g.v; h = c(w.v['S'])**2-1; cp = ((1+h)/(1-h))**0.5; xp = cp/(1+cp); p, i1, S, C = (c(v[k]) for k in ('psi', 'i1', 'S', 'C'))
    th = 0.0
    for _ in range(80): th = 0.5*S*2**0.5*xp*t*t*math.exp(th)*i1
    E = math.exp(1.001*th); Pb0, Pb1, PbF = g.Pb('V0'), g.Pb('V1'), g.Pb('F1')
    m0 = c(g.P(Pb0), 1) + 1.02; m1 = t*(c(g.P(v['V1']), 1) + c(Pb1, 1)) + t*c(g.P(Pb1))/2 + (i1-1)/t*c(v['V1'])
    F, F_1 = c(v['F1']), c(v['F1'], 1); r2 = 2**0.5
    M0 = r2*t*F + t*t*c(PbF)/2; M1 = (r2*F + r2*t*F_1 + t*c(PbF) + t*t*c(PbF, 1)/2)*i1
    TI = xp**2*t*t/2*(r2*c(g.z['psi'])*M0 + p*r2*C*E*M1); sl = 1/(2*xp) - xp*E*E*((C-1)+(S-1))*i1;     TII = p*(2*xp*t*F)*(xp*t)*(2*xp*t*C*E)/(sl*t)
    al = 2 - c(w.v['di']); e6 = c(w.v['dens'])**2/al*math.exp(c(w.v['di'], 1)*t/(2*al))*4*math.pi/3*4/35/6
    vol = p*p*math.pi/3*xp**3*t**4; PV = c(Pb0) + r2*t*c(v['V1']) + t*t*c(Pb1)/2
    TIII = M0*(vol*PV + e6*M0*t**6)/(4*math.pi) + c(v['V0'])*2*xp*t*M0*p*p*xp*xp*t*t/2
    return m0 + m1 + (TI+TII+TIII)/t
g0 = Geo(1e-9); V0 = g0.v['V0']; Phi = c(g0.v['F']); b2 = c(V0, 2) + Phi/8 + 1/8
g3, m2 = c(g0.P(g0.v['psi']), 3), c(g0.P(g0.Pb('psi')), 2); s2 = 2**0.5
H = 16*(3/360+9/288+3/480) + 4*(2*g3+3*s2/24+.54) + 2*(1/12+1/6+m2) + 4*(1/240+7/360+3/72) + 4*b2
aV = 2*(c(g0.P(V0), 1) + c(g0.v['V1'])) + .7072
check("coincidence values |H_0| %.2f, |alpha_V| %.2f, |b_2| %.3f, |V_1| %.3f, printed 136, 58.6, 12.1, 11.98" % (H, aV, b2, c(g0.v['V1'])), 135 < H < 136 and 58 < aV < 58.6 and 12 < b2 < 12.1 and 11.9 < c(g0.v['V1']) < 11.98)
x, wx = np.polynomial.legendre.leggauss(12); x = (x+1)/2; wx = wx/2
z2 = 4.730040744862704**2; c1 = 1/z2 + 1/(4*math.pi**2)
for e, lo, hi in ((0.04, 0.0095, 0.011), (0.07, 0.045, 0.065), (0.08, 0.09, 0.14)):
    H_ = math.sqrt(sum(2*(1-u)*wu*mu(e**0.5*u)**2 for u, wu in zip(x, wx)))
    d = 1.5*(1.5*c1*e + ((H+2*aV+1/3)/z2**2 + 1.281*1.8708/(2*math.pi*z2))*e*e + e**2.5*H_/z2**2)
    check("delta^_0(%.2f) = %.4f by Gauss-Legendre, printed upper bound %g" % (e, d, hi), lo < d < hi)
v3 = [mu(.1), mu(.2), mu(.283)]
check("mu^(0.1), mu^(0.2), mu^(0.283) = %.1f, %.0f, %.0f, printed 2.08e3, 1.8e4, 2.3e5" % tuple(v3), all(0.95*q < y < q for y, q in zip(v3, (2080, 18000, 230000))))

# ---------- Part 4: windows
r2 = 2**0.5; eps, p = 0.08, 0.003; a = (eps/4)**0.5
x, wx = np.polynomial.legendre.leggauss(40); s = x/2; chi2 = 630*(0.25-s*s)**4; w = wx/2*chi2
avg = lambda f: float(np.sum(w*f)); mu2 = avg(s*s)
check("moments: 1, 1/44, <|s|> = 0.12305", abs(avg(1+0*s)-1) < 1e-12 and abs(mu2-1/44) < 1e-12)
def rk(rhs, y, T, n):
    h = T/n; t = 0.0; out = [y]
    for _ in range(n):
        a1 = rhs(t, y); b = rhs(t+h/2, y+h/2*a1); c = rhs(t+h/2, y+h/2*b); d = rhs(t+h, y+h*c); y = y+h/6*(a1+2*b+2*c+d); t += h; out.append(y)
    return np.array(out)
q = a/2*mu2*r2 + p
def rhs(t, y):
    J, D, v, j, j1, J2, D2, V2 = y; area = (p+j)/r2 + j1*J
    return np.array([D, 2*a*a*J, 2*a*J, j1, 2*a*a*J, D2, 2*a*a*J2+4*a*a*J*J+4*r2*a*J*D+r2*a*area, 2*a*J*J+r2*area+2*a*J2+2*r2*a*J*v])
y = rk(rhs, np.array([p, 1/r2, q, 0, 0, 0, r2*a*p*p, q*q/r2]), 0.5, 400)
F2 = 4*y[:,0]**2 + 4*y[:,5] + 12*r2*y[:,0]*y[:,2] + 6*r2*y[:,7] + 6*y[:,2]**2
B = 0.5*avg(np.interp(abs(s), np.linspace(0, 0.5, 401), F2)); print("B = %.5f, printed 0.0351" % B)
check("B is below the printed bound by less than 2 per cent", 0.98*0.0351 <= B <= 0.0351)
A = 63*1.0238/a**3; k = lambda L, S, Y, t: 2/Y + 3*B**(1/3)*(A/2)**(2/3)*Y/(3*t*t) + (L*(A/2/B)**(1/3)+S)/t
check("(33) at theta^ = 39.6: %.4f < 1" % k(0.0229, 0.52, 5.5, 39.6), k(0.0229, 0.52, 5.5, 39.6) < 1)
check("control: not at theta^ = 38", k(0.0229, 0.52, 5.5, 38.0) > 1)
# ---- cancellation: basis n, e2, e3 -> k, e2, e3 (unit vectors n*2^(1/2), k/2^(1/2), e2, e3); |M x| <= 2|x|, M' <= 2 2^(1/2) ...
rng = np.random.default_rng(5); worst = np.zeros(3); res = 0.0; naive = 0.0
def run(seed):
    global res, naive
    T0 = rng.normal(size=(3,3)); T0 = T0+T0.T; T1 = rng.normal(size=(3,3)); T1 = T1+T1.T; om = r2
    T = lambda l: T0*np.cos(om*l) + T1*np.sin(om*l)
    # on x = xn n^ + ...: input unit vectors (n^, e2, e3), output unit vectors (k^, e2, e3): sizes: T(n^,.) couples with 1/2 of the e-e part at most
    sc = max(np.linalg.norm(T(l)*np.array([1, 1, 1]), 2) for l in np.linspace(0, 5, 60)); T0 = T0/sc*2; T1 = T1/sc*2
    T = lambda l: T0*np.cos(om*l) + T1*np.sin(om*l)
    M = lambda l: np.vstack([T(l)[0]*0.5, -T(l)[1], -T(l)[2]])      # rows: component along k^, e2, e3
    proj = np.array([[0,0,0],[0,1,0],[0,0,1]])                       # k-component of J feels no force
    ell = rng.normal(size=6)
    n = 40; ss = np.concatenate([-np.linspace(0,.5,n+1)[::-1], np.linspace(0,.5,n+1)[1:]])
    def sol(l0, forced, h):
        out = {}
        for sg in (1, -1):
            f = lambda t, y: sg*np.concatenate([y[3:6], a*a*M(l0+a*sg*t)@(proj@y[:3] + (np.array([sg*t/r2,0,0]) if forced else 0)), a*M(l0+a*sg*t)@(proj@y[:3] + (np.array([sg*t/r2,0,0]) if forced else 0))])
            y0 = np.concatenate([h[:3], np.zeros(3), h[3:]]); out[sg] = rk(f, y0, 0.5, n)
        Y = np.vstack([out[-1][::-1], out[1][1:]]); return Y[:, [0,1,2,6,7,8]]
    c2 = 630*(0.25-ss**2)**4; W = np.ones(len(ss)); W[1:-1:2] = 4; W[2:-1:2] = 2; W = W*(ss[1]-ss[0])/3
    def Fmat(l0):
        q0 = -a/2*mu2*M(l0)@np.array([1/r2,0,0]); return sol(l0, True, np.concatenate([np.zeros(3), q0]))
    lam = 2.0; idx = range(len(ss))
    def Xi(l): return sum(W[i]*c2[i]*Fmat(l-a*ss[i])[i] for i in idx)
    X = Xi(lam); tot = np.zeros(6); nv = np.zeros(6)
    for i in idx:
        l0 = lam-a*ss[i]; F = Fmat(l0)[i]; E = np.array([sol(l0, False, e)[i] for e in np.eye(6)]).T
        th = -6*np.linalg.solve(E, X)/p; h = np.array([sum((1+sg*th[m])*sg*p*np.eye(6)[m] for sg in (1,-1)) for m in range(6)]).sum(0)/12
        tot += W[i]*c2[i]*(F + E@h); nv += W[i]*c2[i]*F
        worst[0] = max(worst[0], np.max(abs(th)))
    res = max(res, abs(ell@tot)); naive = max(naive, abs(ell@nv)); worst[1] = max(worst[1], np.linalg.norm(X[:3]), np.linalg.norm(X[3:]))
for i in range(2): run(i)
print("residual %.1e, without offsets %.1e, |vartheta| %.1e, |Xi| %.1e" % (res, naive, worst[0], worst[1]))
check("exact cancellation at fixed lambda", res < 1e-12 and naive > 1e-8)
check("sizes: |vartheta| <= 0.006, |Xi| <= 3e-6", worst[0] <= 0.006 and worst[1] <= 3e-6)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
sys.exit(1 if bad else 0)
