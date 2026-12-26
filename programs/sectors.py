"""The chain of five radial functions in the proof of Theorem 6 (Section 8 of the paper), and the identities that it needs. Every other separated wave is excluded by it. The same identities at random numbers: complete_second.py, part 3.
Python 3, standard library only, a few seconds. Exact polynomials in x = r, M, C = a^2, nu, lam with rational coefficients (static axisymmetric waves, field mass 1).

For every separation constant lam the radial equations of Dias and Santos are, for (F,J,T): Delta F' = J - 2 Delta' F, J' = 4T - (nu+2-x^2) F, T' = (x - lam/2) F, together with
4 A T - A' J + Delta A'' F = 0, where A is their quartic polynomial. From F = G_2 one forms G_1, G_0, G_-1, G_-2 with
Op_s = Delta d^2 + (s+1) Delta' d + s(s+1) + nu - x^2:  G_1 = Op_2 F,  G_0 = Op_1 G_1 - 4 Delta F,  Delta G_-1 = Op_0 G_0 - 6 Delta G_1,  Delta G_-2 = Op_1 G_-1 - 6 G_0.
TEST 1: Op_2 G_-2 = 4 G_-1, if lam = 0 or if lam satisfies lam^4 = (5 nu+4) lam^2 - (4 nu^2+10 nu+4-18 a^2). Then f_s = c_s Delta^(|s|/2) G_s, s = 2,...,-2, c = (1, -1/2, 1/(2 sqrt 6), -1/12, 1/24), satisfies the symmetric system
        -(Delta f')' + s^2 (M^2-a^2)/Delta f + x^2 f - sqrt(Delta) (2 J_x f) = nu f, and 2 J_x has the norm 4.
TEST 2: G_-2 satisfies the equations of F with -lam in place of lam.
CONTROLS: without the condition on lam test 1 has to fail; with 7 in place of 6 test 1 has to fail; with +lam test 2 has to fail."""
import sys
from fractions import Fraction as Fr
S = 12
X, K, C, V, Lm = [1 << (S * i) for i in range(5)]
MK = (1 << S) - 1


def mul(a, b):
    d = {}
    for m, v in a.items():
        for n, w in b.items(): d[m + n] = d.get(m + n, 0) + v * w
    return {m: v for m, v in d.items() if v}


def add(*L):
    d = {}
    for c, a in L:
        for m, v in a.items(): d[m] = d.get(m, 0) + c * v
    return {m: v for m, v in d.items() if v}


dx = lambda a: {m - 1: v * (m & MK) for m, v in a.items() if m & MK}
De, Dp, one = {2 * X: 1, X + K: -2, C: 1}, {X: 2, K: -2}, {0: 1}


def div(a):
    """exact division by Delta, None if impossible"""
    a, q = dict(a), {}
    while a:
        m = max(a, key=lambda t: t & MK)
        if (m & MK) < 2: return None
        v, n = a[m], m - 2 * X
        q[n] = q.get(n, 0) + v
        a = add((1, a), (-v, mul({n: 1}, De)))
    return q


# an element is ([coefficients of F, J, T], power of 1/Delta)
def red(e):
    p, n = e
    while n > 0:
        q = [div(c) for c in p]
        if any(c is None for c in q): break
        p, n = q, n - 1
    return p, n


def vadd(*L):
    n = max(e[1] for _, e in L)
    out = [{}, {}, {}]
    for c, (p, k) in L:
        for i in range(3):
            q = p[i]
            for _ in range(n - k): q = mul(q, De)
            out[i] = add((1, out[i]), (c, q))
    return red((out, n))


sc = lambda f, e: ([mul(f, c) for c in e[0]], e[1])
over = lambda e: red((e[0], e[1] + 1))


def d(e):
    """d/dx with the equations for F', J', T'"""
    (f, j, t), n = e
    Q = [add((1, mul(dx(f), De)), (-2, mul(f, Dp)), (1, mul(De, add((-1, mul(j, {V: 1, 0: 2, 2 * X: -1})), (1, mul(t, {X: 1, Lm: Fr(-1, 2)})))))),
         add((1, mul(dx(j), De)), (1, f)), add((1, mul(dx(t), De)), (4, mul(De, j)))]
    if n: Q = [add((1, q), (-n, mul(Dp, c))) for q, c in zip(Q, (f, j, t))]
    return red((Q, n + 1))


def op(s, e):
    a = d(e)
    return vadd((1, sc(De, d(a))), (s + 1, sc(Dp, a)), (1, sc({0: s * (s + 1), V: 1, 2 * X: -1}, e)))


A = {4 * X: 1, 3 * X + Lm: 2, 2 * X + 2 * Lm: 2, 2 * X + V: -2, 2 * X: -4, X + 3 * Lm: Fr(4, 3), X + Lm + V: Fr(-10, 3), X + Lm: Fr(-8, 3), X + K: 8,
     4 * Lm: Fr(2, 3), 2 * Lm + V: Fr(-8, 3), 2 * Lm: Fr(-4, 3), K + Lm: 4, 2 * V: 1, V: 2, C: -6}
A1 = dx(A)
L2 = [mul(De, dx(A1)), add((-1, A1)), add((4, A))]


def left(e, mode):
    """number of terms left after the first integral (J eliminated, times A') and the condition on lam are used"""
    p, n = e[0], 0
    for a in [add((1, mul(p[i], A1)), (1, mul(p[1], L2[i]))) for i in (0, 2)]:
        if mode == 'lam=0': a = {m: v for m, v in a.items() if m // Lm == 0}
        if mode == 'quartic':
            while a and max(m // Lm for m in a) >= 4:
                b = {}
                for m, v in a.items():
                    if m // Lm >= 4: b = add((1, b), (v, mul({m - 4 * Lm: 1}, {2 * Lm + V: 5, 2 * Lm: 4, 2 * V: -4, V: -10, 0: -4, C: 18})))
                    else: b = add((1, b), (v, {m: 1}))
                a = b
        n += len(a)
    return n


def chain(six=6):
    F = ([one, {}, {}], 0)
    G1 = op(2, F)
    G0 = vadd((1, op(1, G1)), (-4, sc(De, F)))
    Gm = over(vadd((1, op(0, G0)), (-six, sc(De, G1))))
    G2 = over(vadd((1, op(1, Gm)), (-6, G0)))
    r = vadd((1, op(2, G2)), (-4, Gm))
    return {m: left(r, m) for m in ('lam=0', 'quartic', 'none')}, Gm, G2


def second(sg, Gm, G2):
    An = A if sg > 0 else {m: (v if (m // Lm) % 2 == 0 else -v) for m, v in A.items()}
    An1 = dx(An)
    r1 = vadd((4, d(Gm)), (-1, sc({X: 4, Lm: -2 * sg}, G2)))
    r2 = vadd((1, sc(An, op(2, G2))), (-1, sc(mul(De, An1), d(G2))), (1, sc(add((1, mul(De, dx(An1))), (-2, mul(Dp, An1))), G2)))
    return [left(r, m) for r in (r1, r2) for m in ('lam=0', 'quartic')]


a, Gm, G2 = chain()
b = chain(7)[0]
t1 = a['lam=0'] == 0 and a['quartic'] == 0
c1 = a['none'] > 0 and b['lam=0'] > 0 and b['quartic'] > 0
m, q = second(-1, Gm, G2), second(1, Gm, G2)
t2, c2 = not any(m), q[1] > 0 and q[3] > 0
print('test 1, terms left:', a, 'ok' if t1 else 'FAILED')
print('controls for test 1 (no condition; 7 in place of 6):', a['none'], b, 'rejected' if c1 else 'NOT REJECTED: FAILED')
print('test 2, terms left:', m, 'ok' if t2 else 'FAILED')
print('control for test 2 (+lam):', q, 'rejected' if c2 else 'NOT REJECTED: FAILED')
ok = t1 and c1 and t2 and c2
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED')
sys.exit(0 if ok else 1)
