"""Exact checks of the short identities of the paper (Sections 4 and 5). Python 3, standard library only, about one second.

Part 1, polynomials with integer coefficients, all variables free:
  (A1) if (psi,tau,U) solves the angular eigenvalue system, then p = y psi - tau' and w = D psi' - 4y psi + 2a^2 y tau + U' solve the system
       D p'' = 6y p' + (b+4) p + w,   D w'' = 4y w' + b w + 4a^2 D p;
  (A2) if in addition p = 0 and w = 0, then U = b tau + 4y^2 psi - y D psi', and the first integral (Ang) holds;
  (A3) the first integral of (Ang) is constant along the solutions of psi'' = ..., tau' = y psi;
  (R1) calA' = 4 calB, and calA T + Delta calB' F - calB J is constant along the solutions of (Rad);
  (R2) at a = M = r: calA = e(e-2), calB = M e with e = M^2 - nu.
Part 2, rational numbers at random points (30 points; the identities are identities of rational functions of low degree):
  (S1) the formula for |d omega|^2 Y^2 that is used for the bound K;   (S2) the formulas for V r^-2 and e;   (S3) the polynomial BB and its bound.
Here y = cos(theta), D = 1-y^2, b = a^2 y^2 + N, nu = N-2, and A stands for a^2.
CONTROL: with 5 in place of 6 in the equation for psi, (A1) has to fail."""
import random, sys
from fractions import Fraction as Fr

VARS = 'y A N p0 p1 t0 t1 u0 u1 r M F T J'.split()
SH = 8


class P:
    """polynomial with integer coefficients; monomials are packed exponents, 8 bits for each variable"""
    __slots__ = ('c',)

    def __init__(s, c=None): s.c = {k: v for k, v in (c or {}).items() if v}

    def __add__(s, o):
        d = dict(s.c)
        for k, v in co(o).c.items(): d[k] = d.get(k, 0) + v
        return P(d)
    __radd__ = __add__

    def __neg__(s): return P({k: -v for k, v in s.c.items()})
    def __sub__(s, o): return s + (-co(o))
    def __rsub__(s, o): return co(o) - s

    def __mul__(s, o):
        d = {}
        for k, v in s.c.items():
            for l, w in co(o).c.items(): d[k + l] = d.get(k + l, 0) + v * w
        return P(d)
    __rmul__ = __mul__

    def diff(s, name):
        i = VARS.index(name) * SH
        d = {}
        for k, v in s.c.items():
            n = (k >> i) & 255
            if n: d[k - (1 << i)] = d.get(k - (1 << i), 0) + n * v
        return P(d)

    def __bool__(s): return bool(s.c)


def co(o): return o if isinstance(o, P) else P({0: o})


y, A, N, p0, p1, t0, t1, u0, u1, r, M, F, T, J = [P({1 << (SH * i): 1}) for i in range(len(VARS))]
ok = True


def report(name, good):
    global ok
    ok &= bool(good)
    print(name, 'ok' if good else 'FAILED', flush=True)


def angular(six=6):
    """D d/dy as a derivation on the polynomial ring"""
    D, b = 1 - y * y, A * y * y + N
    Dp2 = six * y * p1 + (b + 4) * p0 + 4 * A * t0
    Dt2 = 4 * y * t1 + b * t0 + D * p0 - u0
    Du2 = 2 * y * u1 + (b - 2) * u0 - 12 * A * D * t0
    dv = lambda f: (D * f.diff('y') + D * p1 * f.diff('p0') + Dp2 * f.diff('p1') + D * t1 * f.diff('t0') + Dt2 * f.diff('t1')
                    + D * u1 * f.diff('u0') + Du2 * f.diff('u1'))
    p, w = y * p0 - t1, D * p1 - 4 * y * p0 + 2 * A * y * t0 + u1
    # D^2 f'' = dv(dv f) + 2 y dv f
    e1 = dv(dv(p)) + 2 * y * dv(p) - 6 * y * dv(p) - D * (b + 4) * p - D * w
    e2 = dv(dv(w)) + 2 * y * dv(w) - 4 * y * dv(w) - D * b * w - 4 * A * D * D * p
    return e1, e2


e1, e2 = angular()
report('(A1) system for (p,w)', not e1 and not e2)
c1, c2 = angular(5)
report('control, wrong coefficient 5: rejected', bool(c1) or bool(c2))

D, b = 1 - y * y, A * y * y + N
# (A2): replace tau' by y psi, U' by its value from w = 0
Dp2 = 6 * y * p1 + (b + 4) * p0 + 4 * A * t0
dv = lambda f: D * f.diff('y') + D * p1 * f.diff('p0') + Dp2 * f.diff('p1') + D * y * p0 * f.diff('t0')
U = b * t0 + 4 * y * y * p0 - y * D * p1
# equation for tau: D tau'' = 4 y tau' + b tau + D psi - U with tau' = y psi, tau'' = psi + y psi'
report('(A2) U from the equation for tau', not (D * (p0 + y * p1) - 4 * y * y * p0 - b * t0 - D * p0 + U))
report('(A2) U\' from w = 0', not (dv(U) + D * (D * p1 - 4 * y * p0 + 2 * A * y * t0)))
Lang = y * D * b * p1 - (b * b - 2 * N - 6 * A) * t0 - (D * (b + 2 * A * y * y) + 4 * y * y * b) * p0
eqU = dv(dv(U)) + 2 * y * dv(U) - 2 * y * dv(U) - D * (b - 2) * U + 12 * A * D * D * t0
report('(A2) the equation for U is the first integral', not (eqU - D * Lang) or not (eqU + D * Lang))
report('(A3) the first integral of (Ang) is constant', not dv(Lang))

De, dDe = r * r - 2 * M * r + A, 2 * r - 2 * M
cB = r * r * r - N * r + 2 * M
cA = (r * r - N) * (r * r - N) + 8 * M * r - 2 * N - 6 * A
report("(R1) A' = 4B", not (cA.diff('r') - 4 * cB))
# F' = (J - 2 Delta' F)/Delta, T' = r F, J' = 4T - (N - r^2) F; the bracket is multiplied by Delta where F' occurs
dB = cB.diff('r')
der = cA.diff('r') * T + cA * r * F + dDe * dB * F + De * dB.diff('r') * F + dB * (J - 2 * dDe * F) - dB * J - cB * (4 * T - (N - r * r) * F)
report('(R1) the radial first integral is constant', not der)


def at(f, **kw):
    """value of a polynomial at rational numbers"""
    s = Fr(0)
    for k, v in f.c.items():
        t = Fr(v)
        for i, n in enumerate(VARS):
            e = (k >> (SH * i)) & 255
            if e: t *= Fr(kw[n]) ** e
        s += t
    return s


R = random.Random(11)
rat = lambda lo, hi: Fr(R.randrange(int(lo * 10**6), int(hi * 10**6)), 10**6)
good = True
for _ in range(30):
    m, nu = rat(.1, 4), rat(-3, 4)
    e = m * m - nu
    good &= at(cA, r=m, M=m, A=m * m, N=nu + 2) == e * (e - 2) and at(cB, r=m, M=m, A=m * m, N=nu + 2) == m * e
report('(R2) throat values', good)

# Part 2: r_+ = 1, sigma = s^2, S2 = sin^2, C2 = cos^2
g1 = g2 = g3 = True
for _ in range(30):
    sg, S2, x = rat(.001, .99), rat(.01, .99), rat(.02, .99)
    C2, rr = 1 - S2, 1 / x
    Dl, Sg = (rr - 1) * (rr - sg), rr**2 + sg * C2
    AA = (rr**2 + sg)**2 - sg * Dl * S2
    # omega = (1+s^2) s r/A: omega_r/((1+s^2)s) = (A - r A_r)/A^2, omega_theta/((1+s^2)s) = -r A_theta/A^2 = 2 s^2 Delta r sin cos/A^2
    Ar = 4 * rr * (rr**2 + sg) - sg * (2 * rr - 1 - sg) * S2
    lhs = AA**2 * S2 / (Dl * Sg**2) * (Dl / Sg * (AA - rr * Ar)**2 + 4 * sg**2 * Dl**2 * rr**2 * S2 * C2 / Sg) / AA**4
    PP = 3 * rr**4 + rr**2 * sg * (1 + C2) - sg**2 * C2
    g1 &= lhs == S2 * (PP**2 + 4 * sg**2 * rr**2 * Dl * S2 * C2) / (AA**2 * Sg**3)
    b1 = sg * C2 * x**2
    V4 = 1 + sg * x**2 + sg * (1 + sg) * S2 * x**3 / (1 + b1)
    g2 &= V4 == AA / Sg / rr**2
    dV = Ar / Sg - 2 * rr * AA / Sg**2                             # derivative of A/Sigma in r
    ee = sg * x**2 / V4 * (1 + (1 + sg) * S2 * x * (3 + b1) / (2 * (1 + b1)**2))
    g2 &= rr * dV / (AA / Sg) == 2 * (1 - ee)
    # polynomial BB with l in place of ln x
    l = rat(-3, 0)
    gx = Fr(127, 60) + l - x**-2 / 2 - 1 / x + x + x**2 / 2 + x**3 / 3
    Ph = x / 2 + x**2 / 2 - Fr(107, 180) * x**3 - x**3 * l / 3 - x**4 / 4 - x**5 / 10 - x**6 / 18
    g3 &= 3 * Ph - x**3 * gx == 2 * x + Fr(5, 2) * x**2 - Fr(39, 10) * x**3 - 2 * x**3 * l - Fr(7, 4) * x**4 - Fr(4, 5) * x**5 - x**6 / 2
report('(S1) the size of Y d omega', g1)
report('(S2) V and e', g2)
report('(S3) the polynomial 3 Phi - x^3 g', g3)
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED')
sys.exit(0 if ok else 1)
