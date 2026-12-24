"""Floating point tests of Lemma 11 (boosted charts) for random curvature tensors; L = 1. No proof rests on this program.
The metric g = J^T eta J, J = sum (-1)^j M^j/(2j+1)!, M(x)^m_n = R^m(x,x)_n, satisfies g(x)x = eta x, so x are normal coordinates.
Ends with RESULT ALL CHECKS PASSED, or with RESULT CHECKS FAILED and exit code 1."""
import sys
import numpy as np
rng = np.random.default_rng(7); bad = 0
def check(name, cond):
    global bad
    bad += not cond
    print(("ok      " if cond else "FAILED  ") + name)
eta = np.diag([1., -1, -1, -1]); k = np.array([1., 1, 0, 0]); n = np.array([.5, -.5, 0, 0])   # g(k,n) = 1, u = k/2 + n
def curvature():
    A = rng.normal(size=(4, 4, 4, 4)); A = A - A.transpose(1, 0, 2, 3); A = A - A.transpose(0, 1, 3, 2); A = A + A.transpose(2, 3, 0, 1)
    return (2*A - A.transpose(0, 2, 3, 1) - A.transpose(0, 3, 1, 2))/18                        # first Bianchi identity
R = curvature(); S = rng.normal(size=(4, 4)); S = S + S.T
check("symmetries of a curvature tensor", abs(R + R.transpose(1, 0, 2, 3)).max() < 1e-12 and abs(R - R.transpose(2, 3, 0, 1)).max() < 1e-12 and abs(R + R.transpose(0, 2, 3, 1) + R.transpose(0, 3, 1, 2)).max() < 1e-12)
def metric(x, kind=1):
    M = eta@(np.einsum("abcd,b,c->ad", R, x, x) if kind else S*(x@x))
    J = np.eye(4, dtype=M.dtype); T = J
    for j in range(1, 9):
        T = -T@M/((2*j)*(2*j + 1)); J = J + T
    return J.T@eta@J
x = rng.normal(size=4)*0.3
check("Gauss lemma g(x)x = eta x", abs(metric(x)@x - eta@x).max() < 1e-13)

# 1. The estimates for h_kk and h_k.: with x' = O(e) and x = O(1) along k, h_kk = O(e^2), h_k. = O(e)
def comps(e):
    y = 0.3*k + e*(0.7*n + np.array([0, 0, 0.4, -0.5])); h = metric(y) - eta
    return abs(k@h@k), max(abs(k@h@f) for f in (n, np.eye(4)[2], np.eye(4)[3]))
A, B = comps(1e-2), comps(1e-3)
check("h_kk is quadratic in x' (ratio %.0f), h_k. linear (ratio %.1f)" % (A[0]/B[0], A[1]/B[1]), 60 < A[0]/B[0] < 160 and 6 < A[1]/B[1] < 16)

# 2. Size of the metric perturbation in the boosted chart, sampled on the sphere |y| = 2
Y = rng.normal(size=(60, 4)); Y = 2*Y/np.linalg.norm(Y, axis=1)[:, None]
def frame(a, b):
    s = np.sqrt(2*a*b); return s, np.array([(a*k + b*n)/s, (a*k - b*n)/s, [0, 0, 1, 0], [0, 0, 0, 1]])
def size(a, b, kind=1):
    s, F = frame(a, b); return max(abs(F@metric(s*y@F, kind)@F.T - eta).max() for y in Y)
a = 1e-2; r = [size(a, b)/a**2 for b in (1e-2, 1e-4, 1e-6, 1e-8)]
check("|h|/a^2 in the boosted chart for b/a = 1 ... 1e-6: " + ", ".join("%.2f" % q for q in r), max(r) < 60 and r[3] < 3*max(r[:2]))
check("it scales like a^2: ratio %.0f" % (size(1e-2, 1e-6)/size(1e-3, 1e-7)), 80 < size(1e-2, 1e-6)/size(1e-3, 1e-7) < 125)
c = [size(a, b, 0)/a**2 for b in (1e-2, 1e-6)]
check("control: a symmetric tensor without the curvature symmetries is not small (%.0f, %.0f)" % tuple(c), c[1] > 1e3*c[0])

# 3. The curve Psi(as,bs) and the field K, by integration of the geodesic equation
def gamma(x):                                                       # Christoffel symbols, derivatives by complex steps
    d = np.array([metric(x + 1e-30j*np.eye(4)[i]).imag/1e-30 for i in range(4)]); gi = np.linalg.inv(metric(x))
    low = 0.5*(d.transpose(2, 0, 1) + d.transpose(2, 1, 0) - d)      # low[l,i,j]
    return np.einsum("ml,lij->mij", gi, low)
def transport(x, v, fields, steps=24):                              # geodesic x' = v for unit time, parallel fields along it
    state = np.vstack([x, v] + fields)
    def rhs(s):
        G = gamma(s[0]); return np.vstack([s[1]] + [-np.einsum("mij,i,j->m", G, s[1], f) for f in s[1:]])
    h = 1/steps
    for _ in range(steps):
        a1 = rhs(state); a2 = rhs(state + h/2*a1); a3 = rhs(state + h/2*a2); a4 = rhs(state + h*a3); state = state + h/6*(a1 + 2*a2 + 2*a3 + a4)
    return state
def errors(a, b, s):
    sg, F = frame(a, b); st = transport(np.zeros(4), a*s*k, [n, k]); x1, n1, K1 = st[0], st[2], st[3]
    st = transport(x1, b*s*n1, [K1]); y = np.linalg.solve(F.T, st[0])/sg; V = np.linalg.solve(F.T, st[2])*2*a/sg
    return abs(y - [s, 0, 0, 0]).max(), abs(V - [1, 1, 0, 0]).max()
res = [(errors(a, b, s), a) for a, b, s in ((.05, .05, .25), (.05, 5e-4, .25), (.05, 5e-6, -.25), (.025, 2.5e-6, .25))]
check("curve: error/a^2 = " + ", ".join("%.4f" % (e[0]/a**2) for e, a in res), all(e[0] < 1.0*a**2 for e, a in res))
check("field: error/a^2 = " + ", ".join("%.4f" % (e[1]/a**2) for e, a in res), all(e[1] < 1.0*a**2 for e, a in res))
sg, F = frame(.05, 5e-6); wrong = np.linalg.solve(F.T, k + 5e-6*np.array([0, 0, 1, 0]) + .05*n)*2*.05/sg
check("control: a field with a component 0.05 along n is far from (1,1,0,0)", abs(wrong - [1, 1, 0, 0]).max() > 1)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
sys.exit(1 if bad else 0)
