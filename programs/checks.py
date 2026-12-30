"""Checks for "Lightlike completeness does not imply completeness of closed Lorentzian manifolds".

The proofs of the paper are by hand and do not use this program.
Part 1 to Part 4: exact symbolic computation (sympy). Every check is an identity whose difference has to simplify to 0.
Part 5: an illustration in floating-point arithmetic. The geodesic equation is integrated from the metric, without the conserved
quantities, and compared with the integral of the paper. This part proves nothing.
The controls are deliberately wrong versions, or cases with the opposite behaviour; the program has to tell them apart.
The last line is "RESULT ALL CHECKS PASSED" or the number of failures (exit code 1).
"""
import math
import random
import sys

import sympy as sp

failures = 0


def is_zero(expr):
    entries = list(expr) if isinstance(expr, sp.MatrixBase) else [expr]
    return all(sp.simplify(sp.expand(sp.expand_trig(sp.together(e)))) == 0 for e in entries)


def report(ok, name, control=False):
    global failures
    failures += not ok
    print((("control  " if control else "ok       ") if ok else "FAILED   ") + name)


def zero(name, expr):
    report(is_zero(expr), name)


def nonzero(name, expr):
    report(not is_zero(expr), name, control=True)


# ----------------------------------------------------------------------------------------------------------------------
print("Part 1. The metric (exact)")
s, x, y, p, k, l, E = sp.symbols("s x y p k l E", real=True)
mu = (1 + sp.sqrt(5)) / 2                      # exp(L) = mu, so exp(L s) = mu**s
L = sp.Symbol("L", positive=True)              # L = log(mu); the identities below hold for every L
c, sn = sp.cos(sp.pi * s), sp.sin(sp.pi * s)
e = sp.exp(L * s)

g = sp.Matrix([[1, 0, 0], [0, -e**-2, -c], [0, -c, e**2 * sn**2]])
T = sp.Matrix([[1, 0, 0], [0, 0, e], [0, 1 / e, c * e]])     # rows: ds, v, u + c v
zero("g = ds^2 + v^2 - (u + c v)^2", T.T * sp.diag(1, 1, -1) * T - g)
zero("the coframe has determinant -1, so the signature is (-,+,+)", T.det() + 1)
zero("det g = -1", g.det() + 1)


def pulled_back(metric, J):
    out = sp.zeros(3, 3)
    m = sp.Symbol("m", positive=True)
    C, S, Q = sp.symbols("C S Q", real=True)
    for i in range(3):
        for j in range(3):
            f = metric[i, j].subs({sp.cos(2 * sp.pi * s): sp.Symbol("D")})
            f = f.subs({c: C, sn: S}).subs(e, Q)
            f = f.subs({C: -C, S: -S, Q: m * Q}, simultaneous=True)       # the shift by 1
            out[i, j] = f.subs({C: c, S: sn, Q: e})
    return (J.T * out * J).subs(m, mu)


J = sp.diag(1, mu, -1 / mu)                    # derivative of psi(s,x,y) = (s+1, mu x, -y/mu)
zero("psi*g = g for psi(s,x,y) = (s+1, mu x, -y/mu)", (pulled_back(g, J) - g).subs(sp.exp(-2 * L * s), e**-2))
nonzero("with y -> +y/mu instead of -y/mu the metric is not invariant", pulled_back(g, sp.diag(1, mu, 1 / mu)) - g)
g2 = g.subs(c, 1 + c)
nonzero("with 1 + cos(pi s) in place of cos(pi s) it is not invariant", pulled_back(g2, J) - g2)
Z = sp.Matrix([[mu, -1 / mu], [1, 1]])         # z = Z (x,y)
A0 = sp.Matrix([[1, 1], [1, 0]])
zero("in the coordinates z the monodromy is (1 1; 1 0)", A0 * Z - Z * sp.diag(mu, -1 / mu))
report(is_zero(J.det() + 1) and is_zero((A0**2 - sp.Matrix([[2, 1], [1, 1]]))),
       "psi reverses the orientation; psi^2 has the monodromy (2 1; 1 1)")

# ----------------------------------------------------------------------------------------------------------------------
print("Part 2. Geodesics of g (exact)")
xi = sp.Matrix([p, k, l])
gi = sp.simplify(g.inv())
F = k**2 * e**2 * sn**2 + 2 * k * l * c - l**2 * e**-2
zero("g^-1(xi,xi) = p^2 - F(s), so p^2 = E + F(s) on the level E", (xi.T * gi * xi)[0] - (p**2 - F))
nonzero("the sign of the last term of F matters", (xi.T * gi * xi)[0] - (p**2 - F - 2 * l**2 * e**-2))
# the geodesic equation from the Christoffel symbols, with the velocity expressed by the momenta
co = [s, x, y]
vel = gi * xi


def christoffel(i, a, b):
    return sum(gi[i, d] * (sp.diff(g[d, a], co[b]) + sp.diff(g[d, b], co[a]) - sp.diff(g[a, b], co[d])) for d in range(3)) / 2


acc = [-sum(christoffel(i, a, b) * vel[a] * vel[b] for a in range(3) for b in range(3)) for i in range(3)]
zero("s'' = F'(s)/2 (from the Christoffel symbols)", acc[0] - sp.diff(F, s) / 2)
# d/dt (g_{ij} v^j) = 0 for i = x, y
dmom = [sum(sp.diff(g[i, j], s) * vel[0] * vel[j] + g[i, j] * acc[j] for j in range(3)) for i in (1, 2)]
zero("p_x = k and p_y = l are constant along geodesics (from the Christoffel symbols)", sp.Matrix(dmom))
for m0 in (0, 1, 2, 3):
    report(is_zero(F.subs(s, m0) - (2 * k * l * (-1)**m0 - l**2 * sp.exp(-2 * L * m0))),
           "F(%d) = %s2 k l - l^2 exp(-2 L %d); the next integers follow by the invariance" % (m0, "-" if m0 % 2 else "", m0))
nonzero("F(1) is not + 2 k l - l^2 exp(-2 L)", F.subs(s, 1) - (2 * k * l - l**2 * sp.exp(-2 * L)))
for m0 in (0, 1, 2, 3):
    report(is_zero(sp.diff(F, s).subs(l, 0).subs(s, m0)) and is_zero(F.subs(l, 0).subs(s, m0))
           and is_zero(sp.diff(F, s, 2).subs(l, 0).subs(s, m0) - 2 * sp.pi**2 * k**2 * sp.exp(2 * L * m0)),
           "for l = 0 the function F has a zero of order exactly 2 at s = %d" % m0)
v0 = sp.Matrix([1, 0, -1])
report(is_zero((v0.T * g.subs(s, 0) * v0)[0] - 1) and is_zero(g.subs(s, 0) * v0 - sp.Matrix([1, 1, 0])),
       "the vector d_s - d_y at the origin has E = 1, p = 1, k = 1, l = 0")

# ----------------------------------------------------------------------------------------------------------------------
print("Part 3. The conformal metric Omega g (exact)")
Om = sp.Function("Omega", positive=True)(s, x, y)
Hl = (p**2 - F + Om) / 2                       # integral curves on H = 0
mom = [p, k, l]


def field(H):
    return sp.Matrix([sp.diff(H, m) for m in mom] + [-sp.diff(H, q) for q in co])


H1 = (p**2 - F) / (2 * Om)                     # energy of Omega g, equal to -1/2 for unit timelike geodesics
pp = F - Om                            # p^2 on the level H = 0
dif = (field(H1) - field(Hl) / Om).subs(p, sp.Symbol("P", real=True))
dif = dif.applyfunc(lambda f: sp.expand(sp.together(f)).subs(sp.Symbol("P", real=True)**2, pp))
zero("on H = 0 the energy of Omega g has the field Omega^-1 X_H (proper time = int Omega dtau)", dif)
X = field(Hl)
zero("dJ/dtau = -(l Omega_x + k Omega_y) for J = 2 k l", 2 * (X[4] * l + k * X[5]) + l * sp.diff(Om, x) + k * sp.diff(Om, y))
zero("x' = -(k e^{2Ls} sin^2 + l cos), y' = l e^{-2Ls} - k cos",
     sp.Matrix([X[1] + k * e**2 * sn**2 + l * c, X[2] - l * e**-2 + k * c]))
# passing from one slab to the next: psi* (k dx + l dy) = mu k dx - (l/mu) dy
zero("psi* maps (k, l) to (mu k, -l/mu), so J to -J", 2 * (mu * k) * (-l / mu) + 2 * k * l)

# ----------------------------------------------------------------------------------------------------------------------
print("Part 4. Flat metrics in dimension three (exact)")
av, aw, au, bv, bw, bu = sp.symbols("a_v a_w a_u b_v b_w b_u", real=True)


def lin(z):                                    # l(z) in the basis V, W, V'
    a = av * z[0] + aw * z[1] + au * z[2]
    b = bv * z[0] + bw * z[1] + bu * z[2]
    return sp.Matrix([[a, -b, 0], [0, 0, b], [0, 0, -a]])


G0 = sp.Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
B = [sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])]
zero("l(z) is skew for <V,V'> = <W,W> = 1", sp.Matrix([list(lin(b).T * G0 + G0 * lin(b)) for b in B]))


def br(z1, z2):
    return lin(z1) * z2 - lin(z2) * z1


traces = [sp.expand(sum(br(B[i], B[j])[j] for j in range(3))) for i in range(3)]
zero("traces of ad V, ad W, ad V' are -a_v, b_v, a_u - b_w", sp.Matrix(traces) - sp.Matrix([-av, bv, au - bw]))
uni = {av: 0, bv: 0, bw: au}
rel = [lin(br(B[i], B[j])) - (lin(B[i]) * lin(B[j]) - lin(B[j]) * lin(B[i])) for i in range(3) for j in range(i)]
rel = [sp.expand(f) for M0 in rel for f in M0.subs(uni)]
rel = [f for f in rel if f != 0]
report(len(rel) > 0 and all(sp.cancel(f / (au**2 - aw * bu)).is_number for f in rel),
       "for unimodular groups the homomorphism property is equivalent to a_u^2 = a_w b_u")
al, be, ep = sp.symbols("alpha beta epsilon", real=True)
z = sp.Matrix(sp.symbols("z_v z_w z_u", real=True))
one = {av: 0, bv: 0, aw: ep * al**2, au: ep * al * be, bw: ep * al * be, bu: ep * be**2}
dz = -(lin(z) * z).subs(one)
zero("theta = alpha z_w + beta z_u satisfies theta' = 0 without the force", al * dz[1] + be * dz[2])
nonzero("z_u alone does not", dz[2])

# ----------------------------------------------------------------------------------------------------------------------
print("Part 5. One incomplete geodesic and complete ones (floating point, an illustration)")
Lf = math.log((1 + math.sqrt(5)) / 2)


def rhs(w):
    """Second-order geodesic equation: (G z')' = 0 and s'' = z'.G_s.z'/2 for g = ds^2 + G(s)[dz,dz]."""
    S, _, _, vs, vx, vy = w
    C, Q = math.cos(math.pi * S), math.sin(math.pi * S)
    a, b = math.exp(-Lf * S), math.exp(Lf * S)
    G = (-a * a, -C, b * b * Q * Q)                                        # xx, xy, yy; determinant -1
    D = (2 * Lf * a * a, math.pi * Q, 2 * b * b * Q * (Lf * Q + math.pi * C))
    rx, ry = -vs * (D[0] * vx + D[1] * vy), -vs * (D[1] * vx + D[2] * vy)  # G z'' = -s' G_s z'
    return (vs, vx, vy, (D[0] * vx * vx + 2 * D[1] * vx * vy + D[2] * vy * vy) / 2,
            -(G[2] * rx - G[1] * ry), -(G[0] * ry - G[1] * rx))


def norm(w):
    """Norm of the momentum covector in the invariant coframe."""
    S, _, _, vs, vx, vy = w
    C, Q = math.cos(math.pi * S), math.sin(math.pi * S)
    a, b = math.exp(-Lf * S), math.exp(Lf * S)
    kk, ll = -a * a * vx - C * vy, -C * vx + b * b * Q * Q * vy
    return math.sqrt(vs * vs + (b * kk)**2 + (a * ll)**2)


def run(w, t_end, s_end, h0=0.004):
    t, big, lo, hi = 0.0, norm(w), w[0], w[0]
    while t < t_end - 1e-12:
        h = min(h0 / max(1.0, norm(w)), t_end - t)
        k1 = rhs(w)
        k2 = rhs([a + h / 2 * b for a, b in zip(w, k1)])
        k3 = rhs([a + h / 2 * b for a, b in zip(w, k2)])
        k4 = rhs([a + h * b for a, b in zip(w, k3)])
        new = [a + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a, b1, b2, b3, b4 in zip(w, k1, k2, k3, k4)]
        if new[0] >= s_end:
            return t + h * (s_end - w[0]) / (new[0] - w[0]), new, big, lo, hi, True
        w, t = new, t + h
        big, lo, hi = max(big, norm(w)), min(lo, w[0]), max(hi, w[0])
    return t, w, big, lo, hi, False


def life(s_end, steps=4000):
    """int_0^{s_end} ds / sqrt(1 + mu^{2s} sin^2(pi s)), with r = sinh(q)/b near each integer (trapezoidal rule in q)."""
    tot = 0.0
    for j in range(int(s_end) + 1):
        b = math.pi * math.exp(Lf * j)
        lo, hi = (-0.5 if j else 0.0), (0.5 if j < s_end else 0.0)
        q0, q1 = math.asinh(b * lo), math.asinh(b * hi)
        d = (q1 - q0) / steps
        for i in range(steps + 1):
            q = q0 + i * d
            r = math.sinh(q) / b
            f = math.cosh(q) / b / math.sqrt(1 + math.exp(2 * Lf * (j + r)) * math.sin(math.pi * r)**2)
            tot += f * d * (0.5 if i in (0, steps) else 1.0)
    return tot


top = 10
T10, T60 = life(top), life(60)
print("         total life time from the integral: %.4f; time to reach s = %d: %.6f" % (T60, top, T10))
report(abs(T60 - 3.0872) < 1e-4, "the life time is 3.0872 to four decimals")
start = [0.0, 0.0, 0.0, 1.0, 0.0, -1.0]        # velocity d_s - d_y at the origin, E = 1
t, w, big, lo, hi, reached = run(start, 5.0, float(top))
print("         geodesic equation: s = %d reached at t = %.6f, largest momentum %.1f" % (top, t, big))
report(reached and abs(t - T10) < 1e-4, "the geodesic equation and the integral agree")
rng = random.Random(20261226)
for name, En in (("lightlike", 0.0), ("timelike", -1.0)):
    worst, span, cases = 0.0, 0.0, 0
    while cases < 12:
        S = rng.uniform(0, 1)
        kk, ll = rng.gauss(0, 2), rng.gauss(0, 2)
        C, Q, b = math.cos(math.pi * S), math.sin(math.pi * S), math.exp(Lf * S)
        q = En + (kk * b * Q)**2 + 2 * kk * ll * C - (ll / b)**2
        if q < 0:
            continue
        ps = math.sqrt(q) * rng.choice((-1, 1))
        w0 = [S, 0.0, 0.0, ps, -(kk * (b * Q)**2 + ll * C), ll / b**2 - kk * C]
        t, w, big, lo, hi, reached = run(w0, 5.0, 1e9, 0.01)
        worst, span, cases = max(worst, big / norm(w0)), max(span, hi - lo), cases + 1
    print("         %d random %s geodesics to t = 5: momentum grows at most by %.3f, s varies by at most %.3f" % (cases, name, worst, span))
    report(worst <= math.sqrt(2) * math.exp(2 * Lf) and span < 2,
           "control: %s geodesics stay below the bound sqrt(2) mu^2 = 3.7025 and in an interval of length 2" % name)

print("RESULT ALL CHECKS PASSED" if failures == 0 else "RESULT %d CHECKS WITH FAILURES" % failures)
sys.exit(1 if failures else 0)
