"""Offline proof of the finite inequalities of PROOF.md for PC-90171.
Run with Python 3.12, no packages or input data needed. No floating point.
All tests are explicit so that optimization flags cannot disable them.
Each (center, radius) pair represents [center-radius, center+radius]/I.
"""

from fractions import Fraction as F
from math import isqrt

BITS = 320
I = 1 << BITS
Z = (0, 0)
ONE = (I, 0)


def require(ok, *detail):
    if not ok:
        raise ArithmeticError(detail)


def lower(x):
    return x[0] - x[1]


def upper(x):
    return x[0] + x[1]


def hull(l, u):
    require(l <= u)
    return (l + u) // 2, (u - l + 1) // 2


def ball(x, r=0):
    x = F(x) * I
    r = F(r) * I
    return hull((x - r) // 1, -((-x - r) // 1))


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[0], x[1]


def sub(x, y):
    return x[0] - y[0], x[1] + y[1]


def times(x, j):
    return x[0] * j, x[1] * abs(j)


def by(x, k):
    require(k > 0)
    return hull(lower(x) // k, -(-upper(x) // k))


# Dropping the low BITS from the center and the uncertainty each
# costs less than one unit. Pay for both in mul and conv.
def mul(x, y):
    a, r = x
    b, s = y
    return a * b >> BITS, 2 + ((abs(a) * s + r * (abs(b) + s)) >> BITS)


def div(x, y):
    a, b = lower(x) * I, upper(x) * I
    c, d = lower(y), upper(y)
    require(c > 0, "denominator", F(c, I), F(d, I))
    return hull(a // (c if a < 0 else d), -(-b // (d if b < 0 else c)))


def sqroot(x):
    require(lower(x) > 0)
    return hull(isqrt(lower(x) * I), isqrt(upper(x) * I) + 1)


def inside(x, l, u):
    return (
        lower(x) * F(l).denominator > I * F(l).numerator
        and upper(x) * F(u).denominator < I * F(u).numerator
    )


# A jet contains the value followed by first derivatives.
def plus(x, y):
    return tuple(map(add, x, y))


def minus(x, y):
    return tuple(map(sub, x, y))


def scale(x, j):
    return tuple(times(v, j) for v in x)


def over(x, j):
    return tuple(by(v, j) for v in x)


def factor(x, y):
    return tuple(mul(v, y) for v in x)


def prod(x, y):
    return (mul(x[0], y[0]),) + tuple(
        add(mul(x[0], v), mul(y[0], u)) for u, v in zip(x[1:], y[1:])
    )


def ratio(x, y):
    z = div(x[0], y[0])
    return (z,) + tuple(div(sub(u, mul(z, v)), y[0]) for u, v in zip(x[1:], y[1:]))


def root(x):
    z = sqroot(x[0])
    return (z,) + tuple(div(v, times(z, 2)) for v in x[1:])


def constant(b, n):
    return (b,) + (Z,) * (n - 1)


# k-th product coefficient. With power=True compute the weighted
# sum in the recurrence for D^(-3/2), omitting the j=0 term.
def conv(x, y, k, power=False):
    n = len(x[0])
    c = [0] * n
    r = [0] * n
    for j in range(int(power), k + 1):
        u = x[j]
        v = y[k - j]
        a, s = u[0]
        b, t = v[0]
        w = 2 * k + j if power else 1
        A = abs(a)
        B = abs(b)
        c[0] += w * a * b
        r[0] += w * (A * t + s * (B + t))
        for i in range(1, n):
            e, g = u[i]
            f, h = v[i]
            c[i] += w * (a * f + b * e)
            r[i] += w * (A * h + s * (abs(f) + h) + B * g + t * (abs(e) + g))
    return tuple((p >> BITS, 2 + (q >> BITS)) for p, q in zip(c, r))


def series(state, m, C, N):
    """Time coefficients 0..N for the state and, when present, its jets.
    H and J here store h+j and h-j, respectively, in the paper's notation.
    """
    a, b, p, q = ([v] for v in state)
    n = len(C)
    one = constant(ONE, n)
    R = []
    z = []
    D = []
    W = []
    H = []
    J = []
    for k in range(N):
        aa = conv(a, a, k)
        bb = conv(b, b, k)
        R.append(plus(aa, bb))
        z.append(minus(aa, bb))
        L = conv(R, R, k)
        d = minus(L, scale(z[k], 2))
        if k:
            D.append(d)
            W.append(ratio(scale(conv(D, W, k, True), -1), scale(D[0], 2 * k)))
        else:
            D.append(plus(one, d))
            W.append(ratio(one, prod(D[0], root(D[0]))))
        h = scale(L, 3)
        if not k:
            h = plus(h, minus(constant(mul(m, m), n), C))
        h = over(
            plus(
                h,
                factor(minus(minus(W[k], z[k]), scale(conv(z, W, k), 2)), times(m, 2)),
            ),
            4,
        )
        j = over(factor(minus(conv(R, W, k), R[k]), m), 2)
        H.append(plus(h, j))
        J.append(minus(h, j))
        dp = plus(scale(conv(R, q, k), 2), conv(a, H, k))
        dq = minus(conv(b, J, k), scale(conv(R, p, k), 2))
        a.append(over(p[k], k + 1))
        b.append(over(q[k], k + 1))
        p.append(over(dp, k + 1))
        q.append(over(dq, k + 1))
    return a, b, p, q


def initial(X, C, m, Y):
    n = len(X)
    one = constant(ONE, n)
    d = plus(X, constant(m, n))
    e = minus(d, one)
    y2 = prod(Y, Y)
    r = root(plus(prod(d, d), y2))
    s = root(plus(prod(e, e), y2))
    a = root(over(plus(r, d), 2))
    b = ratio(Y, scale(a, 2))
    w = plus(
        ratio(constant(times(sub(ONE, m), 2), n), r), ratio(constant(times(m, 2), n), s)
    )
    v = scale(root(minus(plus(plus(prod(X, X), y2), w), C)), -1)
    return a, b, over(prod(a, v), 2), over(prod(b, scale(v, -1)), 2)


def picard(x, m, C, h):
    """Use inflation only to propose a tube. Check strict inclusion."""
    tube = x
    dt = hull(0, upper(h))
    for _ in range(18):
        f = series(tube, m, C, 1)
        nxt = tuple(plus(z, factor(v[1], dt)) for z, v in zip(x, f))
        if all(
            abs(a - b) + r < s
            for u, v in zip(nxt, tube)
            for (a, r), (b, s) in zip(u, v)
        ):
            return tube
        tube = tuple(tuple((a, r + r // 5 + I // 10**14) for a, r in u) for u in nxt)
    raise ArithmeticError("picard")


def evaluate(v, last, h):
    """Horner with last from the tube as the order N remainder coefficient."""
    for j in reversed(v[:-1]):
        last = plus(j, factor(last, h))
    return last


SEED = [
    "0.0815776508716803044351000604006019413218267995708606841801",
    "3.8279837850534397118937440872381908607023177282571748663609",
    "11.9451555772489898907502496705574571401156500860952204717051",
    "15.3344377430893105653880204882548606156541528561601811138523",
]
MBASE = F("0.3909344021767164089710533650760174031189071126866257732574")
EPS = F("1e-25")


# These decimals denote exact rationals. The mass is MBASE + EPS.
def start(right, wide):
    m = ball(MBASE + EPS)
    X, C, T, S = [ball(x, 100 * EPS if wide else 0) for x in SEED]
    Y = ball(0, 8 * EPS if wide else 0)
    t = S if right else T
    if wide:
        X = (X, ONE, Z, Z)
        C = (C, Z, ONE, Z)
        Y = (Y, Z, Z, ONE)
    else:
        X, C, Y = (X,), (C,), (Y,)
    if right:
        m = sub(ONE, m)
        X = scale(X, -1)
    return initial(X, C, m, Y), m, C, t


def geometry(right, i, n, tail, m):
    """Step i covers [i/n,(i+1)/n] of the actual chart duration.
    tail[component][order][0] is on the entire Picard tube.
    """
    # All checks here use the whole Picard tube for the step.
    a, b, p, q = [col[0][0] for col in tail]
    aa, bb = mul(a, a), mul(b, b)
    R = add(aa, bb)
    x = sub(sub(aa, bb), m)
    if right:
        x = neg(x)

    def test(c, what, *values):
        require(c, right, i, what, *[(F(lower(v), I), F(upper(v), I)) for v in values])

    test(inside(R, ".03", ".8"), "R", R)
    test(inside(x, "-1.1", "1.1"), "bounds", x)

    def pos(w):
        return lower(w) > 0

    def negt(w):
        return upper(w) < 0

    def part(k):
        return 100 * i < k * n

    if not right:
        test(upper(x) * 1000 < 154 * I, "realm L", x)
    elif part(3):
        test(
            pos(sub(mul(b, q), mul(a, p)))
            and inside(times(mul(a, b), 2), "-.04", ".04"),
            "neck",
        )
        if part(2):
            test(upper(x) * 1000 < 154 * I, "before", x)
    else:
        test(lower(x) * 1000 > 155 * I, "realm R", x)
    g, h, j, k = (18, 24, 55, 61) if right else (13, 19, 50, 55)
    if part(g):
        test(pos(a), "a+", a)
    elif part(h):
        test(negt(p) and pos(b), "first a", b, p)
    elif part(j):
        test(negt(a), "a-", a)
    elif part(k):
        test(pos(p) and negt(b), "second a", b, p)
    elif part(98):
        test(pos(a), "final a+", a)
    else:
        test(pos(b), "terminal b", b)
        if right:
            test(negt(p), "terminal p", p)
        else:
            test(negt(tail[2][2][0]), "terminal p second derivative", tail[2][2][0])
    if part(3):
        test(pos(a) and pos(tail[3][1][0]), "initial q prime", tail[3][1][0])
    elif part(40):
        test(pos(b), "b+", b)
    elif part(46):
        test(negt(q) and negt(a), "first b", a, q)
    elif part(79):
        test(negt(b), "b-", b)
    elif part(84):
        test(pos(q) and pos(a), "second b", a, q)
    else:
        test(pos(b), "final b+", b)


def leg(right, wide):
    """Wide pass encloses derivatives and geometry on the whole box.
    Center pass encloses the tiny residual at the nominal rational data.
    """
    x, m, C, t = start(right, wide)
    if wide:
        n, N = (700, 31) if right else (600, 24)
    else:
        n, N = (800, 49) if right else (550, 41)
    h = by(t, n)
    require(lower(h) > 0 and (not wide or n % 100 == 0))
    for i in range(n):
        tube = picard(x, m, C, h)
        tail = series(tube, m, C, N)
        if wide:
            geometry(right, i, n, tail, m)
        x = tuple(evaluate(v, w[-1], h) for v, w in zip(series(x, m, C, N), tail))
    print(
        ("Right" if right else "Left"),
        ("box and geometry" if wide else "center"),
        n,
        "steps, order",
        N,
        "OK",
        flush=True,
    )
    if not wide:
        return [u[0] for u in x]
    # append two time derivatives, then derivative with respect to Y
    cols = series(x, m, C, 1)
    return [
        (*u[:3], Z if right else s[1][0], s[1][0] if right else Z, u[3])
        for u, s in zip(x, cols)
    ]


def flow(x, m, C, h, N):
    """One step without geometry checks, for reproducing other tests."""
    tube = picard(x, m, C, h)
    return tuple(
        evaluate(v, w[-1], h) for v, w in zip(series(x, m, C, N), series(tube, m, C, N))
    )


def prelim():
    for x in (mul((I - 1, 0), (1, 1)), conv([((I - 1, 0),)], [((1, 1),)], 0)[0]):
        require(lower(x) <= 0 and upper(x) * I >= 2 * (I - 1))
    m = MBASE + EPS
    require(F(".3909") < m < F(".391"))

    def force(x):
        d = F(x) + m
        return F(x) - (1 - m) / (abs(d) * d) - m / (abs(d - 1) * (d - 1))

    require(
        force("-1.1") > 0 and force("1.1") < 0 and force(".154") < 0 < force(".155")
    )
    require(F(".546") ** 2 + F(".04") ** 2 < F(".548") ** 2)
    require(F(".4551") ** 2 + F(".04") ** 2 < F(".457") ** 2)
    require(2 * F(".609") / F(".548") + 2 * F(".3909") / F(".457") > F("3.93"))
    require(3 + F(".155") ** 2 < F("3.1"))
    U, C, T, S = (ball(x, 100 * EPS) for x in SEED)
    require(inside(U, ".08", ".09") and inside(C, "3.82", "3.83"))
    require(inside(T, 11, 12) and inside(S, 15, 16))


def dot(u, v):
    require(len(u) == len(v))
    x = Z
    for a, b in zip(u, v):
        x = add(x, mul(a, b))
    return x


def norm(x):
    return abs(x[0]) + x[1]


def solve():
    prelim()
    L, R = (leg(r, True) for r in (False, True))
    u, v = (leg(r, False) for r in (False, True))
    # Rows in X,C,T,S,Y. The additional scalar is p_L.
    rows = [L[0][1:], L[3][1:], R[0][1:], R[3][1:]]
    F0 = [u[0], u[3], v[0], v[3]]
    dp = L[2][1:]
    A = [
        [ball(F(z, 10**6)) for z in row]
        for row in (
            (1617985, 0, -828771, 555989),
            (1020540, 0, -1393893, 935105),
            (10982380, -3074051, -4419225, 2964677),
            (-25188854, 0, 12641693, -15137836),
        )
    ]
    cols = list(zip(*rows))
    err = [
        [sub(ONE if i == j else Z, dot(a, col)) for j, col in enumerate(cols[:4])]
        for i, a in enumerate(A)
    ]
    defect = max(sum(map(norm, row)) for row in err)
    require(1000 * defect < I, "defect", F(defect, I))
    d0 = [neg(dot(a, F0)) for a in A]
    dy = [neg(dot(a, cols[4])) for a in A]
    require(max(map(norm, d0)) < 29 * EPS * I and max(map(norm, dy)) < 2 * I)
    # z(0)-seed = d0 + E_avg * (z(0)-seed).  z' = dy + E*z'.
    # Using ||E||<1/1000 gives errors < .03 eps and .003, respectively.
    shift = [add(b, ball(0, F(".03") * EPS)) for b in d0]
    slope = [add(b, ball(0, F(".003"))) for b in dy]
    p0 = add(u[2], dot(dp[:4], shift))
    py = add(dp[4], dot(dp[:4], slope))
    require(inside(shift[1], EPS, F("1.3") * EPS))
    require(inside(slope[1], "-.71", "-.68"))
    require(inside(p0, F("-.70") * EPS, F("-.64") * EPS))
    require(inside(py, "-.17", "-.15"))
    require(F("1") + 3 * F(".68") > 3 and F("1.3") + 5 * F(".71") < 5)
    require(F("-.70") + 5 * F(".15") > 0 and F("-.64") + 3 * F(".17") < 0)
    print("||Id-A D_z F||_inf < 0.001, ||A F0||_inf < 29 eps, ||A F_Y||_inf < 2")
    print("1 < (C(0)-C0)/eps < 1.3, -0.71 < dC/dY < -0.68")
    print("-0.70 < p_*(0)/eps < -0.64, -0.17 < dp_*/dY < -0.15")
    print("ALL VERIFICATION CHECKS PASSED")


if __name__ == "__main__":
    solve()
