"""Physical-time Cartesian interval integration cross-check for PC-90171 (Python 3, mpmath).

Run with `python3 -IB physical_cartesian_iv_check.py`. Integrates the unregularized
Cartesian restricted three-body ODEs directly using 100-digit mpmath.iv enclosures
and exact integer-polynomial defect residuals over Z[s] on 0 <= s <= 1.
"""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from itertools import pairwise
from math import hypot, isqrt

from mpmath import iv, mp
from mpmath.libmp import to_rational


mp.dps = 100
iv.dps = 100
I = iv.mpf
unit = I([-1, 1])
one, zero = I(1), I(0)
eps = I("1e-25")
M = 10**85
mu_int = 3909344021767164089710534650760174031189071126866257732574 * 10**27
mu = I(mu_int) / M
X0 = I("0.0815776508716803044351000604006019413218267995708606841801")
C0 = I("3.8279837850534397118937440872381908607023177282571748663609")
box = 100 * eps
# Local Cartesian radii in which each step's transition matrix is enclosed.
rad = I("1e-19")
delta = M // 10**20
pad = I("1e-10")
N = 55


def check(condition, *description):
    if not condition:
        raise ArithmeticError(*description)


def mid(x):
    return mp.mpf(x.mid)


def fmt(x, n=9):
    # Decimal logs round the two binary endpoints outwards.
    result = []
    for endpoint, rounding in zip(x._mpi_, (ROUND_FLOOR, ROUND_CEILING)):
        a, b = to_rational(endpoint)
        with localcontext() as ctx:
            ctx.prec = n
            ctx.rounding = rounding
            result.append(str(Decimal(a) / Decimal(b)))
    return "[" + ", ".join(result) + "]"


def growth(x):
    # exp(x) <= 1 + x/(1-x/2) since j! >= 2**(j-1), j>=1.
    check(x >= 0 and x < 2)
    return 1 + x / (1 - x / 2)


def matmul(A, B):
    return [
        [
            sum((a * b for a, b in zip(row, col, strict=True)), zero)
            for col in zip(*B, strict=True)
        ]
        for row in A
    ]


def mv(A, v):
    return [sum((a * b for a, b in zip(row, v, strict=True)), zero) for row in A]


def eye(n):
    return [[I(int(i == j)) for j in range(n)] for i in range(n)]


def distances(x, y):
    return [iv.sqrt((x + mu - i) ** 2 + y**2) for i in range(2)]


def field(z):
    x, y, u, w = z
    r, b = distances(x, y)
    a1, a2 = (1 - mu) / r**3, mu / b**3
    return [
        u,
        w,
        x + 2 * w - (x + mu) * a1 - (x + mu - 1) * a2,
        y * (1 - a1 - a2) - 2 * u,
    ]


def initial(x, y, c):
    r, b = distances(x, y)
    v = -iv.sqrt(x * x + y * y + 2 * (1 - mu) / r + 2 * mu / b - c)
    return [x, y, v, zero]


def d_initial(x, y, c):
    v = initial(x, y, c)[2]
    _, _, gx, gy = field([x, y, zero, zero])
    # columns X,C,Y
    return [
        [one, zero, zero],
        [zero, zero, one],
        [gx / v, -1 / (2 * v), gy / v],
        [zero] * 3,
    ]


def physical_jerk(z):
    x, y, u, w = z
    out = -2 * field(z)[2] + w
    for i, (m, r) in enumerate(zip([1 - mu, mu], distances(x, y))):
        out += m * (3 * y * ((x + mu - i) * u + y * w) / r**5 - w / r**3)
    return out


# Untrusted power series predictor. Store coefficients times M. h is the
# signed physical step times M, u and w are always physical velocities.
def predictor(z, h, n):
    x, y, u, w = ([a] for a in z)
    d = [[z[0] + mu_int - i * M] for i in range(2)]
    D = [[], []]
    W = [[], []]
    for k in range(n):
        ax = ay = 0
        for j, m in enumerate((M - mu_int, mu_int)):
            b, t, f = d[j], D[j], W[j]
            t.append(sum(b[i] * b[k - i] + y[i] * y[k - i] for i in range(k + 1)) // M)
            if k == 0:
                f.append(m * M * M // (t[0] * isqrt(t[0] * M)))
            else:
                f.append(
                    -sum((2 * k + i) * t[i] * f[k - i] for i in range(1, k + 1))
                    // (2 * k * t[0])
                )
            ax += sum(b[i] * f[k - i] for i in range(k + 1))
            ay += sum(y[i] * f[k - i] for i in range(k + 1))
        den = M * (k + 1)
        x.append(h * u[k] // den)
        y.append(h * w[k] // den)
        u.append(h * ((x[k] + 2 * w[k]) * M - ax) // (den * M))
        w.append(h * ((y[k] - 2 * u[k]) * M - ay) // (den * M))
        for b in d:
            b.append(x[-1])
    return (x, y, u, w), d, W


def convolution(a, b):
    z = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            z[j + k] += x * y
    return z


def der(a):
    return [i * x for i, x in enumerate(a) if i]


def magnitude(a, power):
    # Exact integer numerator. Enclose before any division, even for long integers.
    v = sum(map(abs, a))
    return I(v) / I(M**power)


def poly_range(a):
    return (
        I([a[0] + sum(min(0, v) for v in a[1:]), a[0] + sum(max(0, v) for v in a[1:])])
        / M
    )


def residual(pol, d, W, h):
    x, y, u, w = pol
    # Position error: derivative w.r.t. s minus (h/M) velocity.
    Er = sum(
        magnitude([M * b - h * c for b, c in zip(der(a) + [0], v)], 2)
        for a, v in ((x, u), (y, w))
    )
    # Velocity error using the auxiliary polynomial W, not an interval
    # subtraction of two large, nearly identical functions.
    ex = [M * M * a for a in der(u)] + [0] * (len(x))
    ey = [M * M * a for a in der(w)] + [0] * (len(x))
    for k in range(len(x)):
        ex[k] -= h * M * (x[k] + 2 * w[k])
        ey[k] -= h * M * (y[k] - 2 * u[k])
    aux = zero
    yy = convolution(y, y)
    for b, f, m in zip(d, W, (M - mu_int, mu_int)):
        for out, coord in ((ex, b), (ey, y)):
            for k, a in enumerate(convolution(coord, f)):
                out[k] += h * a
        # W=m/D^(3/2). Bound |W_approx-W| by integrating
        # (D^(3/2) W_approx)' = sqrt(D) (2 D W_approx' + 3 D' W_approx)/2.
        D = [a + c for a, c in zip(convolution(b, b), yy)]
        defect = magnitude(
            [
                2 * a + 3 * c
                for a, c in zip(
                    convolution(D, der(f)), convolution(der(D), f), strict=True
                )
            ],
            3,
        )
        r = iv.sqrt(poly_range(b) ** 2 + poly_range(y) ** 2)
        r0 = iv.sqrt(I(D[0]) / I(M**2))
        err = (abs(I(f[0]) / M * r0**3 - I(m) / M) + r * defect / 2) / r**3
        aux += abs(I(h) / M) * r * err
        if (h > 0) == (m == M - mu_int):
            # Postprocess the clock integral 1/r = D W / mass along
            # the physical orbit. Floor each exact coefficient integral.
            terms = convolution(D, f)
            low = sum(v // (j + 1) for j, v in enumerate(terms))
            clock = I([low, low + len(terms)]) * abs(h) / I(M**3 * m)
            clock += unit * (abs(I(h) / M) * r**2 * err / (I(m) / M))
    return Er, magnitude(ex, 3) + magnitude(ey, 3) + aux, clock


def iv_step(z, h, n):
    pol, d, W = predictor(z, h, n)
    Er, Ev, clock = residual(pol, d, W, h)
    tube = [poly_range(a) + unit * pad for a in pol]
    r, b = distances(*tube[:2])
    k = iv.sqrt(1 + 2 * ((1 - mu) / r**3 + mu / b**3)).b
    dt = abs(I(h) / M)
    g = growth(dt * k)
    # Comparison norm max(k ||position||_2, ||velocity||_2).
    # The Coriolis term is skew for either integration direction.
    err = (g * (k * Er + Ev)).b
    check(err + g * 2 * k * rad < pad, "tube exit", err, k, g)
    out = [sum(a) for a in pol]
    end = [I(a) / M + unit * err for a in out]
    # A norm bound for every second variation of this short flow between
    # unit initial directions. 24/r^4 bounds ||D^2(r_vec/r^3)||.
    H = 24 * ((1 - mu) / r**4 + mu / b**4)
    Hstep = (dt * H * g**3).b
    dist = r if h > 0 else b
    clock += unit * (dt * err / (k * dist**2))
    Hclock = (dt * (2 * g**2 / dist**3 + Hstep / (k * dist**2))).b
    return out, end, tube, Hstep, err, k, clock, Hclock


def transition(z, h):
    out, end, tube, H, err, k, clock, Hclock = iv_step(z, h, N)
    J = []
    U = []
    check(I(delta) / M < rad)
    for i in range(4):
        zz = z.copy()
        zz[i] += delta
        _, pert, _, _, _, _, toc, _ = iv_step(zz, h, N - 6)
        U.append(
            (toc - clock) / (I(delta) / M) + unit * Hclock * (2 * rad + I(delta) / M)
        )
        # Mean derivative along the finite difference segment versus
        # any start in the step box, Euclidean distance <=2 rad + delta/M.
        J.append(
            [
                (a - b) / (I(delta) / M)
                + unit
                * H
                * (2 * rad + I(delta) / M)
                / (1 if i < 2 else k)
                / (k if j < 2 else 1)
                for j, (a, b) in enumerate(zip(pert, end))
            ]
        )
    J = list(map(list, zip(*J)))
    return (
        out,
        [row + [unit * err] for row in J] + [[zero] * 4 + [one]],
        tube,
        U + [clock],
    )


def norm(A):
    return max(sum(abs(a) for a in row).b for row in A)


def inverse_guess(A):
    B = mp.matrix([[mid(a) for a in row] for row in A]) ** -1
    return [[I(B[i, j]) for j in range(B.cols)] for i in range(B.rows)]


def defect(B, A):
    return norm(
        [
            [b - int(i == j) for j, b in enumerate(row)]
            for i, row in enumerate(matmul(B, A))
        ]
    )


def push(stack, A):
    # Moving linear coordinates. P is a point matrix. We check its
    # approximate inverse by a Neumann bound before every use.
    old, Q = stack
    AP = matmul(A, old)
    P = [[I(mid(a)) for a in row[:4]] for row in AP[:4]]
    B = inverse_guess(P)
    rho = defect(B, P)
    check(rho < I("1e-70"))
    err = (rho * norm(B) / (1 - rho)).b
    inv = [[a + unit * err for a in row] + [zero] for row in B] + [[zero] * 4 + [one]]
    P = [row + [zero] for row in P] + [[zero] * 4 + [one]]
    stepmap = matmul(inv, AP)
    Q = matmul(stepmap, Q)
    stack[:] = [P, Q]
    return matmul(P, Q), (P, inv, stepmap)


def mesh_step(z):
    x, y, u, w = (a / M for a in z)
    a = mu_int / M
    r, b = hypot(x + a, y), hypot(x + a - 1, y)
    k = (1 + 2 * ((1 - a) / r**3 + a / b**3)) ** 0.5
    return int(M * 0.065 / max(k, hypot(u, w) / min(r, b)))


def flight_guess(z, sign):
    # Guess root of horizontal velocity near the physical symmetry time.
    # No guess precision is assumed in any interval check.
    total = 0
    target = (300 if sign > 0 else 372) * M // 100
    while total < target:
        h = min(target - total, mesh_step(z))
        z = [sum(p) for p in predictor(z, sign * h, 36)[0]]
        total += h
    h = int(M * (0.00213 if sign > 0 else 0.00411))
    for _ in range(5):
        end = [I(sum(a)) / M for a in predictor(z, sign * h, 55)[0]]
        h -= int(mid(end[2] / field(end)[2]) * sign * M)
    return total + h


def signof(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise ArithmeticError("unresolved sign", x)


def line():
    def force(x):
        return field([x, zero, zero, zero])[2]

    lo, hi = I(".154"), I(".155")
    check(force(lo) < 0 < force(hi) and force(I("-1.1")) > 0 > force(I("1.1")))
    for _ in range(55):
        m = (lo + hi) / 2
        if signof(force(m)) < 0:
            lo = m
        else:
            hi = m
    return I([lo.a, hi.b])


ell = line()


def locate(x):
    if x < -mu:
        return "L"
    if x > 1 - mu:
        return "R"
    check(-mu < x < 1 - mu, "unclassified axis event", x)
    return "i"


def geometry(s, tube, start, finish, elapsed, terminal, events):
    x, y, u, w = tube
    r, b = distances(x, y)
    check(I("-1.1") < x < I("1.1") and r > I(".03") and b > I(".03"), "domain")
    if 0 in (x - ell):
        check(s < 0 and u < 0 and abs(y) < I(".04"), "neck", x, y, u)
        if signof(start[0] - ell) != signof(finish[0] - ell):
            events.append(("neck", signof(u)))
    if elapsed == 0:
        check(locate(x) == "i" and field(tube)[3] > 0 and finish[1] > 0)
        events.append(("i", s))  # one for Y<0, replaced by tangency for Y=0
    elif terminal:
        check(locate(x) == ("L" if s > 0 else "R"))
        if not events[-1][0].endswith("end"):
            check(start[1] > 0, "terminal entry", start)
            events.append(("Lend", -1) if s > 0 else ("Rend", 1))
        if s > 0:
            check(physical_jerk(tube) < 0, "jerk", x)
        else:
            check(w > 0, "right tail")
    elif 0 in y:
        direction = signof(w)
        if signof(start[1]) != signof(finish[1]):
            events.append((locate(x), direction))


def leg(s):
    start = initial(X0, zero, C0)
    z = [int(M * mid(a)) for a in start]
    center = [I(a) / M for a in z]
    init0 = [a - b for a, b in zip(start, center)] + [one]
    wide = initial(X0 + unit * box, unit * 8 * eps, C0 + unit * box)
    initW = [a - b for a, b in zip(wide, center)] + [one]
    goal = flight_guess(z, s)
    elapsed = n = 0
    stack = [eye(5), eye(5)]
    history = []
    clock = [zero] * 5
    B = eye(5)
    events = []
    maxdev = zero
    before = wide
    while elapsed < goal:
        step = min(mesh_step(z), goal - elapsed)
        check(step > 0)
        check(
            all(abs(a - b) < rad for a, b in zip(before, center)),
            "start box",
            n,
            before,
            center,
        )
        z, A, tube, U = transition(z, s * step)
        clock = [a + b for a, b in zip(clock, matmul([U], B)[0])]
        B, maps = push(stack, A)
        history.append((step, center, maps))
        center = [I(a) / M for a in z]
        after = [a + b for a, b in zip(center, mv(B, initW))]
        maxdev = max(maxdev, *(abs(a - b).b for a, b in zip(after, center)))
        terminal = elapsed * 100 > (296 if s == 1 else 368) * M
        geometry(s, tube, before, after, elapsed, terminal, events)
        before = after
        elapsed += step
        n += 1
    check(terminal and step > I(2) * box * M)
    nominal = [a + b for a, b in zip(center, mv(B, init0))]
    # Cover the small, independent change of the actual terminal duration.
    extra = [a + unit * I("1e-18") for a in after]
    f = field(extra)
    check(all(abs(b) * box < I("1e-18") for b in f))
    check(all(a.a > b.a and a.b < b.b for a, b in zip(extra, tube)))
    r, b = distances(*extra[:2])
    # Infinity norm bound on the vector field Jacobian.
    L = 4 + 4 * ((1 - mu) / r**3 + mu / b**3)
    tau_err = growth(L * box) - 1
    Phi = [[a + unit * tau_err for a in row] for row in eye(4)]
    dist = r if s > 0 else b
    nominal.append(mv([clock], init0)[0])
    Phi.append([unit * 2 * box * growth(L * box) / dist**2] * 4)
    J = matmul(Phi, [row[:4] for row in B[:4]])
    J[-1] = [a + b for a, b in zip(J[-1], clock[:4])]
    f.append(s / dist)
    J = matmul(J, d_initial(X0 + unit * box, unit * 8 * eps, C0 + unit * box))
    D = [
        row[:2] + ([s * ft, zero] if s > 0 else [zero, s * ft]) + row[2:]
        for row, ft in zip(J, f)
    ]
    print(
        "leg",
        s,
        "steps",
        n,
        "physical duration seed",
        fmt(I(goal) / M, 36),
        "max node deviation",
        fmt(maxdev, 4),
        "events",
        events,
        "nominal y,u,w",
        *(fmt(a, 12) for a in nominal[1:4]),
        "max derivative width",
        fmt(max(a.delta for row in D for a in row)),
        flush=True,
    )
    side = "L" if s > 0 else "R"
    check(
        events.count(("neck", -1)) == int(s < 0)
        and events.count((side, -s)) == 2
        and events.count((side + "end", -s)) == 1
        and sum(k == "i" for k, _ in events) == 3
        and len(events) == 6 + int(s < 0),
        "events",
        events,
    )
    return goal, nominal, D, history, events


def inf(v):
    return max(abs(a).b for a in v)


def evaluate(z, J, shift, y):
    return [a + b for a, b in zip(z, mv(J, shift + [y]))]


def shooting(L, R):
    # Variables are now (X,C,D_L,D_R), two independent physical durations.
    F = [leg[1][i] for leg in (L, R) for i in (1, 2)]
    rows = [leg[2][i] for leg in (L, R) for i in (1, 2)]
    H = [row[:4] for row in rows]
    A = inverse_guess(H)
    rho = defect(A, H)
    base = mv(A, [-a for a in F])
    rhs = mv(A, [-row[-1] for row in rows])
    check(
        rho < I("1e-5") and inf(base) + 8 * eps * inf(rhs) + rho * box < box,
        "contraction",
        rho,
        base,
        rhs,
    )
    origin = [a + unit * (rho * inf(base) / (1 - rho)) for a in base]
    slope = [a + unit * (rho * inf(rhs) / (1 - rho)) for a in rhs]
    w0 = evaluate(L[1], L[2], origin, zero)[3]
    dw = mv(L[2], slope + [one])[3]
    check(I("-.71") < slope[1] < I("-.68") and w0 < 0 and dw < 0)
    star = -w0 / dw
    check(-5 * eps < star < -3 * eps)
    print(
        "physical contraction bound",
        fmt(rho),
        "origin/eps",
        *(fmt(a / eps) for a in origin),
    )
    print(
        "dC/dY",
        fmt(slope[1], 14),
        "dw_L/dY",
        fmt(dw, 14),
        "Y*/eps",
        fmt(star / eps, 14),
    )
    # Verify that the physical graph returns to the regularized uniqueness
    # box on the whole interval [-5 eps,0], via a postprocessed clock.
    y = I([-5, 0]) * eps
    for leg, seed in zip(
        [L, R],
        [
            "11.9451555772489898907502496705574571401156500860952204717051",
            "15.3344377430893105653880204882548606156541528561601811138523",
        ],
    ):
        # Use the derivative of the clock along the graph to preserve correlation.
        t0 = evaluate(leg[1], leg[2], origin, zero)[4]
        t = t0 + y * mv(leg[2], slope + [one])[4]
        print(
            "clock offset/eps over [-5eps,0]", fmt((t - I(seed)) / eps, 12), flush=True
        )
        check(abs(t - I(seed)) < box)
    return origin, slope, star


def reintegrate(leg, s, initial_box, offset, y_at_zero):
    # New physical predictors for the sample data, with independently
    # recomputed local residuals. Reuse only the mesh and verified local
    # derivative enclosures, checking their domains at every step.
    goal, _, _, history, expected = leg
    before = initial_box
    z = [int(mid(a) * M) for a in before]
    diff = [a - I(b) / M for a, b in zip(before, z)]
    events = []
    elapsed = 0
    for step, anchor, (P, inv, stepmap) in history:
        for a, b, c in zip(before, z, anchor):
            check(
                abs(a - c) < rad and abs(I(b) / M - c) < rad and abs(a - I(b) / M) < rad
            )
        z, _, tube, _, err, _, _, _ = iv_step(z, s * step, N)
        # The four-dimensional linear part acts on the displacement
        # from this new polynomial. Add only the new residual.
        upd = mv(stepmap, diff + [zero])
        local = mv(inv, [unit * err] * 4 + [zero])
        diff = [a + b for a, b in zip(upd[:4], local[:4])]
        after = [I(a) / M + b for a, b in zip(z, mv(P, diff + [zero]))]
        geometry(
            s,
            tube,
            before,
            after,
            elapsed,
            elapsed * 100 > (296 if s == 1 else 368) * M,
            events,
        )
        elapsed += step
        before = after
    check(elapsed == goal and events == expected and abs(offset) < box)
    extra = [a + unit * I("1e-18") for a in after]
    f = field(extra)
    check(all(abs(b) * box < I("1e-18") for b in f))
    check(all(a.a > b.a and a.b < b.b for a, b in zip(extra, tube)))
    end = [a + s * offset * b for a, b in zip(after, f)]
    check(0 in end[1] and 0 in end[2] and inf(end[1:3]) < I("1e-29"), "shoot", end)
    if y_at_zero:
        events[0] = ("joint tangency", 0)
    return end, events


def main():
    print(
        "mpmath.iv dps",
        iv.dps,
        "physical mu",
        fmt(mu, 60),
        "ell",
        fmt(ell, 20),
        flush=True,
    )
    rr, bb = distances(ell, I(["-.04", ".04"]))
    check(2 * (1 - mu) / rr + 2 * mu / bb > I("3.93") and 3 + ell**2 < I("3.1"))
    check(I("3.82") < C0 + unit * box < I("3.83"))
    L, R = leg(1), leg(-1)
    origin, slope, star = shooting(L, R)
    values = []
    check(star < -2 * eps < zero)
    for name, y in [
        ("zero", zero),
        ("interior", -2 * eps),
        ("near", star + eps / 1000),
        ("limit", star),
    ]:
        shift = [a + b * y for a, b in zip(origin, slope)]
        check(inf(shift) < box)
        values.append(shift[1])
        start = initial(X0 + shift[0], y, C0 + shift[1])
        left, el = reintegrate(L, 1, start, shift[2], name == "zero")
        right, er = reintegrate(R, -1, start, shift[3], name == "zero")
        check(right[3] > 0 and right[0] > 1 - mu and left[0] < -mu)
        P = 2 * (I(L[0] + R[0]) / M + shift[2] + shift[3])
        print(
            name,
            "Y/eps",
            fmt(y / eps, 12),
            "(C-C0)/eps",
            fmt(shift[1] / eps, 12),
            "P",
            fmt(P, 32),
            "wL/eps",
            fmt(left[3] / eps, 12),
            "wR",
            fmt(right[3], 12),
            "max |y,u| at ends",
            fmt(inf(left[1:3] + right[1:3]), 5),
            flush=True,
        )
        if name == "limit":
            check(0 in left[3] and physical_jerk(left) < 0)
            print(
                "excluded cubic left endpoint, y triple prime", fmt(physical_jerk(left))
            )
        else:
            check(left[3] < 0)
            if name == "zero":
                check(start[1] == 0 and start[3] == 0 and field(start)[3] > 0)
                print("excluded inner tangency, y double prime", fmt(field(start)[3]))
            else:
                check(y < 0 and y > star)
                counts = [
                    2 * ev.count((k, d)) + 1
                    for ev, k, d in [(el, "L", -1), (er, "R", 1)]
                ]
                check(counts == [5, 5])
                print(
                    "transverse, prograde counts",
                    counts,
                    "retrograde 0, neck once each way",
                )
    check(all(a < b for a, b in pairwise(values)) and 3 * eps < values[-1] < 5 * eps)
    print("PASS physical-time interval cross-check")


if __name__ == "__main__":
    main()
