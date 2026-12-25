"""Second, independent check of Proposition 1, and a check of Lemma 2. Python 3, standard library only, some seconds.

The closed form of h that is printed in the paper is evaluated in the coordinates (t,r,y,phi), y = cos(theta), with the Kerr metric in Boyer-Lindquist form.
Christoffel symbols and covariant derivatives are Taylor polynomials ("jets") of total order 3 at a point, in exact arithmetic modulo the prime 2^61 - 1.
(F,T,J) and (tau,psi,psi') are arbitrary local solutions of (Rad) and (Ang): the initial data, the point and M, a, N are random numbers modulo the prime.
No tetrad, no complex numbers, no Riemann tensor (2 dRic[h] is formed from second covariant derivatives). Units with field mass m = 1.
At each of 6 points these have to be exactly 0: the Ricci tensor of the metric (10 numbers), trace h with its jet, div h (4), 2 dRic[h] + h (10),
the scalar equation (W) of Lemma 2, and the formula for h_ab h^ab of Lemma 2.
CONTROLS, 3 points each, each has to give something different from 0: (a) N -> N+1 in the radial equations only; (b) radial first integral violated;
(c) angular first integral violated; (d) mass^2 = 2 in the field equation; (e) wrong sign of M W in I3; (w) wrong sign of 2p in (W).
A false identity between rational functions of moderate degree passes one point with a probability of about degree/2^61. The proof is in tensor_identity.py."""
import random, sys

p = 2**61 - 1
inv = lambda a: pow(a % p, p - 2, p)
O = 3


class Jt:
    """Taylor polynomial in (r,y) at the point; c: (i,j) -> coefficient, o: order up to which it is valid"""
    __slots__ = ('c', 'o')

    def __init__(s, c, o=O): s.c, s.o = c, o

    def __add__(a, b):
        if not isinstance(b, Jt):
            d = dict(a.c); d[(0, 0)] = (d.get((0, 0), 0) + b) % p
            return Jt(d, a.o)
        o = min(a.o, b.o)
        d = {k: v for k, v in a.c.items() if sum(k) <= o}
        for k, v in b.c.items():
            if sum(k) <= o: d[k] = (d.get(k, 0) + v) % p
        return Jt(d, o)
    __radd__ = __add__

    def __neg__(a): return Jt({k: -v % p for k, v in a.c.items()}, a.o)
    def __sub__(a, b): return a + (-b)
    def __rsub__(a, b): return (-a) + b

    def __mul__(a, b):
        if not isinstance(b, Jt): return Jt({k: v * b % p for k, v in a.c.items()}, a.o)
        o = min(a.o, b.o)
        d = {}
        for (i, j), v in a.c.items():
            if v:
                for (k, l), w in b.c.items():
                    if i + j + k + l <= o: d[(i + k, j + l)] = (d.get((i + k, j + l), 0) + v * w) % p
        return Jt(d, o)
    __rmul__ = __mul__

    def rec(a):
        c0 = inv(a.c[(0, 0)])
        e = -(a * c0 - 1)
        r = t = Jt({(0, 0): 1}, a.o)
        for _ in range(a.o): t = t * e; r = r + t
        return r * c0

    def __truediv__(a, b): return a * (b.rec() if isinstance(b, Jt) else inv(b))
    def __rtruediv__(a, b): return a.rec() * b

    def d(a, k):
        """derivative: k = 1 in r, k = 2 in y, 0 for t and phi"""
        q = {(0, 0): 0}
        for (i, j), v in a.c.items():
            if k == 1 and i: q[(i - 1, j)] = i * v % p
            if k == 2 and j: q[(i, j - 1)] = j * v % p
        return Jt(q, a.o - 1)

    def v(a): return a.c.get((0, 0), 0) % p


def series(rhs, init, x0, var):
    """jet of the solution of u' = rhs(x,u) in the variable r (var = 1) or y (var = 2)"""
    X = Jt({(0, 0): x0, ((1, 0) if var == 1 else (0, 1)): 1})
    u = [Jt({(0, 0): a}) for a in init]
    for _ in range(O):
        f = rhs(X, u)
        u = [Jt(dict([((0, 0), a)] + [(((k[0] + 1, 0) if var == 1 else (0, k[1] + 1)), w * inv(sum(k) + 1) % p) for k, w in g.c.items() if sum(k) < O])) for a, g in zip(init, f)]
    return u


def point(seed, ctl=''):
    R = random.Random(seed)
    r0, y0, M, a, N, F0, T0, t0, q0 = [R.randrange(2, p) for _ in range(9)]
    a2 = a * a % p
    Nr = N + 1 if ctl == 'a' else N
    # radial data: J from the first integral calA T + Delta calB' F - calB J = 0
    A0 = ((r0 * r0 - Nr)**2 + 8 * M * r0 - 2 * Nr - 6 * a2) % p
    B0 = (r0**3 - Nr * r0 + 2 * M) % p
    J0 = (A0 * T0 + (r0 * r0 - 2 * M * r0 + a2) * (3 * r0 * r0 - Nr) * F0) * inv(B0) % p
    if ctl == 'b': J0 = (J0 + 1) % p
    De = lambda x: x * x - 2 * M * x + a2
    F, T, J = series(lambda x, u: [(u[2] - 4 * (x - M) * u[0]) / De(x), x * u[0], 4 * u[1] - (Nr - x * x) * u[0]], [F0, T0, J0], r0, 1)
    # angular data: psi' from the first integral
    b0, D0 = (a2 * y0 * y0 + N) % p, (1 - y0 * y0) % p
    c0 = ((b0 * b0 - 2 * N - 6 * a2) * t0 + (D0 * (b0 + 2 * a2 * y0 * y0) + 4 * y0 * y0 * b0) * q0) * inv(y0 * D0 * b0) % p
    if ctl == 'c': c0 = (c0 + 1) % p
    ta, ps, ch = series(lambda y, u: [y * u[1], u[2], (6 * y * u[2] + (a2 * y * y + N + 4) * u[1] + 4 * a2 * u[0]) / (1 - y * y)], [t0, q0, c0], y0, 2)
    r, y = Jt({(0, 0): r0, (1, 0): 1}), Jt({(0, 0): y0, (0, 1): 1})
    D, Dl, S, b = 1 - y * y, De(r), r * r + a2 * y * y, a2 * y * y + N
    # the functions of Proposition 1
    U = b * ta + 4 * y * y * ps - y * D * ch
    h1 = D * ch - 4 * y * ps - 4 * a2 * y * ta
    W, V = 4 * r * T - J, (N - r * r) * T + r * J
    b1 = (r * J + (N - 2 - r * r) * T - Dl * F) / 2
    I1 = Dl * F + 2 * T
    I3 = r * r * Dl * F / 2 - r * r * T + 2 * b1 + (-M if ctl == 'e' else M) * W - 2 * a2 * T
    k1 = D * (b - 4 * a2 * y * y) * ps - 2 * y * D * ch + 8 * y * y * ps + 8 * a2 * y * y * ta
    Q = U * (I3 + a2 * y * y * I1 / 2) - k1 * b1 + a2 * (D * ta + 2 * y * y * ta - y * y * D * ps) * (4 * b1 - I1)
    X1, X2 = r * h1 * T + a2 * y * ta * W, y * h1 * T - r * ta * W
    O0, one = Jt({(0, 0): 0}), Jt({(0, 0): 1})
    dr, dy, w0, w3 = [O0, one, O0, O0], [O0, O0, one, O0], [one, O0, O0, -a * D], [-a * one, O0, O0, r * r + a2]
    R4 = range(4)
    S2, S3 = S * S, S * S * S
    h = [[F * U / 2 * (dr[i] * dr[j] + Dl * Dl / S2 * w0[i] * w0[j])
          + Q / S2 * (Dl / S * w0[i] * w0[j] - S / Dl * dr[i] * dr[j] + S / D * dy[i] * dy[j] + D / S * w3[i] * w3[j])
          + ps * V / 2 * (dy[i] * dy[j] - D * D / S2 * w3[i] * w3[j])
          - X1 / S * (dr[i] * dy[j] + dy[i] * dr[j]) - a * Dl * D / S3 * X2 * (w0[i] * w3[j] + w3[i] * w0[j]) for j in R4] for i in R4]
    # the metric, written independently of the forms
    g = [[O0] * 4 for _ in R4]
    g[0][0] = 2 * M * r / S - 1
    g[0][3] = g[3][0] = -2 * M * a * r * D / S
    g[3][3] = (r * r + a2 + 2 * M * a2 * r * D / S) * D
    g[1][1], g[2][2] = S / Dl, S / D
    dt = g[0][0] * g[3][3] - g[0][3] * g[0][3]
    G = [[O0] * 4 for _ in R4]
    G[0][0], G[3][3], G[1][1], G[2][2] = g[3][3] / dt, g[0][0] / dt, Dl / S, D / S
    G[0][3] = G[3][0] = -g[0][3] / dt
    PR = [(i, j) for i in R4 for j in R4 if G[i][j] is not O0]
    z1, z2 = Jt({(0, 0): 0}, O - 1), Jt({(0, 0): 0}, O - 2)
    dg = [[[g[i][j].d(k) for k in R4] for j in R4] for i in R4]
    Lo = [[[(dg[e][i][j] + dg[e][j][i] - dg[i][j][e]) / 2 for j in R4] for i in R4] for e in R4]
    Ga = [[[sum((G[f][e] * Lo[e][i][j] for e in R4 if G[f][e] is not O0), z1) for j in R4] for i in R4] for f in R4]
    ric = [(sum((Ga[f][i][j].d(f) - Ga[f][f][j].d(i) for f in R4), z2) + sum((Ga[f][f][e] * Ga[e][i][j] - Ga[f][i][e] * Ga[e][f][j] for f in R4 for e in R4), z2)).v()
           for i in R4 for j in range(i, 4)]
    Dh = [[[h[i][j].d(k) - sum((Ga[e][k][i] * h[e][j] + Ga[e][k][j] * h[i][e] for e in R4), z1) for j in R4] for i in R4] for k in R4]
    tr = sum((G[i][j] * h[i][j] for i, j in PR), O0)
    div = [sum((G[k][i] * Dh[k][i][j] for k, i in PR), z1).v() for j in R4]

    def DD(k, q, i, j):
        return Dh[q][i][j].d(k) - sum((Ga[e][k][q] * Dh[e][i][j] + Ga[e][k][i] * Dh[q][e][j] + Ga[e][k][j] * Dh[q][i][e] for e in R4), z2)
    m2 = 2 if ctl == 'd' else 1
    eq = [(sum((G[k][f] * (DD(k, i, j, f) + DD(k, j, i, f) - DD(k, f, i, j)) for k, f in PR), z2).v() + m2 * h[i][j].v()) % p for i in R4 for j in range(i, 4)]
    # Lemma 2: f, p, Y^2, equation (W) with mu = 1 (here r_+ is not normalised, m = 1), and h_ab h^ab = n^2 - 2 Y^2 f^2
    X, om = g[3][3], -g[0][3] / g[3][3]
    f = -(h[0][3] + om * h[3][3]) / X
    N2 = -G[0][0].rec()
    h00, h33 = (h[0][0] + 2 * om * h[0][3] + om * om * h[3][3]) / N2, h[3][3] / X
    pp, qq, Y2 = (h00 + h33) / 2, h00 - h33, X / N2
    sg = -1 if ctl == 'w' else 1
    fl = [S * Y2 * G[i][i] * (f.d(i) + sg * 2 * pp * om.d(i) - sum((h[i][j] * G[j][j] * om.d(j) for j in (1, 2)), z1)) for i in (1, 2)]
    wq = ((fl[0].d(1) + fl[1].d(2)) / S - Y2 * f).v()
    up = lambda i, j: sum((G[i][k] * G[j][l] * h[k][l] for k in R4 for l in R4 if G[i][k] is not O0 and G[j][l] is not O0), O0)
    full = sum((h[i][j] * up(i, j) for i in R4 for j in R4), O0)
    n2 = 2 * pp * pp + qq * qq / 2 + sum((h[i][j] * h[i][j] * G[i][i] * G[j][j] for i in (1, 2) for j in (1, 2)), O0)
    return [sum(map(bool, ric)), sum(map(bool, tr.c.values())), sum(map(bool, div)), sum(map(bool, eq)), int(wq != 0), int((full - n2 + 2 * Y2 * f * f).v() != 0)], sum(1 for i in R4 for j in range(i, 4) if h[i][j].v())


ok = True
for sd in range(1, 7):
    e, nz = point(sd)
    good = not any(e) and nz == 6
    ok &= good
    print('point', sd, 'nonzero: Ricci %d, trace %d, div %d, field equation %d, (W) %d, square %d; components of h: %d' % (*e, nz), 'ok' if good else 'FAILED', flush=True)
for ct in 'abcdew':
    L = [point(sd, ct)[0] for sd in range(1, 4)]
    bad = all(sum(x[1:]) > 0 for x in L)
    ok &= bad
    print('control', ct, L, 'rejected' if bad else 'NOT REJECTED: FAILED', flush=True)
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED')
sys.exit(0 if ok else 1)
