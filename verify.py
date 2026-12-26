"""Finite checks for magnetic billiards with mixed boundary conditions.

Python 3.8+, standard-library integer and rational arithmetic. No discretization of a
wave equation and no numerical assertion about a continuum of trajectories.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, floor, ceil


def require(test, context):
    if not test:
        raise ArithmeticError(context)


def hemisphere():
    # The s=1/2 blocks, from the angular momentum quantum numbers.
    for ell in range(81):
        for parity in (0, 1):
            levels = sorted(ell*(ell+1)-m for m in range(-ell, ell+1)
                            if (ell-m) % 2 == parity)
            expected = [ell*ell + parity + 2*j for j in range(ell+1-parity)]
            require(levels == expected, ("rotational block", ell, parity))
    for k in range(1, 13):
        ell = 2**k
        energy = F((2*ell+1)*(2*ell+3), 4)
        left, right = F(ell*(ell+1), 2), F((ell+1)*(ell+2), 2)
        gap = F(1, ell)
        require(right-left == ell+1, ("mixed multiplicity", ell))
        require(left-(energy-gap)/2 < -F(ell+1, 3) and
                right-(energy+gap)/2 > F(ell+1, 3), ("jump", ell))
    # The sinc factor is zero precisely for 2*n*s a nonzero integer.
    # The cases n=1,2 already decide the prediction for integer multiples.
    cases = 0
    for half in range(1, 5):
        for word in product((-1, 1), repeat=2*half):
            signs = [a*b for a, b in zip(word[:half], word[half:])]
            for k in range(-12, 13):
                s = F(k, 12)
                target = 4*s if sum(signs) == 0 else 2*s
                pred = bool(target and target.denominator == 1)
                vanishes = all(sum(v**n for v in signs) == 0 or
                               (n*k != 0 and (2*n*k) % 12 == 0)
                               for n in range(1, 9))
                require(pred == vanishes, ("correlation", word, s))
                cases += 1
    print("Hemisphere: 162 spectral blocks, 12 jump scales,",
          cases, "partition/coupling tests")


def radial():
    count = 0
    for c, r, m in product((F(-1, 8), F(0), F(1, 8), F(1, 2)),
                           (F(1, 10), F(1, 3), F(3, 4)),
                           (F(-1, 4), F(0), F(1, 4))):
        # Unit-radius turn and half-angle variables.
        t = 1-r-c*(1-r*r)/2
        w = 1/(1-c*r)
        require(1-t+c*(r*r-1)/2 == r and (w-1)/(r*w) == c, (c, r))
        for y in (F(0), r/5, r/2):
            require(r*r-(r-y)**2 == y*(2*r-y), ("turn", r, y))
        # Implicit derivative at constant u, with arbitrary local B'(r).
        m = r*m
        d = 1-c*m
        rp = m/(r*d)
        mp = 1+c*r*rp
        require(r*rp == m*mp and mp*d == 1, "fixed-u derivative")
        for slope in (F(-19), F(2, 7), F(101)):
            dp = -(slope*rp*m + c*mp)
            lhs = (slope*rp*d-c*dp)/d**2
            rhs = (m*slope/r + c*c)/d**3
            require(lhs == rhs, "bending derivative")
            count += 1
    # Check rotation at the constant-field two-cycle: center has x=0.
    for k in (5, 8, 11, 20):
        c = F(1, k)
        p = c
        require(1-p/c == 0 and p-c/2 > 0, "positive branch at q=2")
    print("Radial kinematics:", count, "derivatives and 4 period-two seeds")


def signed_turns():
    # A negative constant field can have x>1 and negative m_x at the wall.
    x = F(33, 32)
    p = 1-x
    tau = lambda r: 1-r+(1-r*r)/16  # B=-1/8
    lo, hi = F(1, 33), F(1, 32)
    require(p < 0 < p+F(1, 16) and 1 < x < tau(F(0)), "signed flux")
    require(tau(hi) < x < tau(lo), "r(x) bracket")
    require(2-x == 1+p and 1+p > 2*hi, "wall kernel, negative momentum")

    # Independently parametrize turns by a and all larger sampled radii by r.
    # B(r) = c + d*r^2 includes profiles that change sign in the disk.
    checks = beyond_one = negative = 0
    for c, d in [(F(-1, 8), F(0)), (F(1, 8), F(0)),
                 (F(-3, 16), F(1, 4)), (F(1, 16), F(-1, 4))]:
        def flux(r):
            return c*r*r/2+d*r**4/4

        def time(r):
            return 1-r+flux(r)-flux(F(1))

        for i in range(1, 41):
            a = F(i, 40)
            x = time(a)
            for j in range(i, 41):
                r = F(j, 40)
                t = time(r)
                m = 1-x+flux(r)-flux(F(1))
                kernel = 2*r-(x-t)
                require(0 <= t <= x < time(F(0)), "turn order")
                require(r-m == x-t and kernel == r+m, "turn factors")
                require(kernel >= 2*a+F(3, 4)*(r-a) > 0, "signed lower bound")
                require(r*r-m*m == (x-t)*kernel, "signed radicand")
                beyond_one += x > 1
                negative += m < 0
                checks += 1
    require(beyond_one and negative, "signed cases were exercised")
    print("Signed kernels:", checks, "samples and the x=33/32 bracket")


def multiply(a, b, n):
    return [sum((a[j]*b[i-j] for j in range(i+1)), F(0))
            for i in range(n+1)]


def central(j):
    return F(comb(2*j, j), 4**j)


def forward_coeffs(g, n):
    # r(t)=1-t-integral g. Expand g(t)*(r(t)-z/2)^(-1/2).
    # For z=x-t, first integrate in t, then apply the outer Abel
    # integral and differentiate. Remove the common pi/sqrt(2).
    deficit = [F(0)] + [v/(i+1) for i, v in enumerate(g[:n])]
    deficit[1] += 1
    powers = [[F(1)]+[F(0)]*n]
    for _ in range(n):
        powers.append(multiply(powers[-1], deficit, n))
    direct = [F(0)]*(n+1)
    volterra = [F(0)]*(n+1)
    for j in range(n+1):
        series = [F(0)]*(n+1)
        for k in range(j, n+1):
            factor = central(k)*comb(k, j)/2**j
            for i in range(n+1-j):
                series[i] += factor*powers[k-j][i]
        f = multiply(g, series, n)
        beta = F(2, 2*j+1)  # Beta(1, j+1/2)
        for i in range(n+1-j):
            degree = i+j
            direct[degree] += f[i]*beta*(degree+1)*central(degree+1)
            # Alternative integration order: K(r,0) and K_z in the Volterra equation.
            volterra[degree] += f[i]*central(j)/comb(degree, j)
            beta *= F(2*(i+1), 2*(i+j)+3)
    require(direct == volterra, ("Abel kernel", direct, volterra))
    return direct


def abel():
    n = 9
    for g in ([F(1, 9)]+[F(0)]*n,
              [F((-1)**j, j+6) for j in range(n+1)],
              [F((j+2)**2, 31+3*j) for j in range(n+1)]):
        rhs = forward_coeffs(g, n)
        recovered = [F(0)]*(n+1)
        for j in range(n+1):
            recovered[j] = rhs[j]-forward_coeffs(recovered, n)[j]
        require(g == recovered, "triangular inverse")
    print("Abel inversion: two integration orders and 3 exact degree-9 jets")


def tents():
    # A piecewise linear modulus comparable with sqrt(t), interpolated
    # at powers of four. Its dyadic changes of slope occur at even j.
    def ell(j):
        return F(1, 2**j)

    def omega(j):
        return (F(1) if j % 2 == 0 else F(2, 3)) / 2**(j//2)

    def slope(j):
        return (omega(j)-omega(j+1))/(ell(j)-ell(j+1))

    n = 30
    b = [F(0)] + [ell(j)*(slope(j)-slope(j-1)) for j in range(1, n+1)]
    require(min(b) >= 0 and not any(b[1::2]), "concavity")
    for j in range(n+1):
        t = ell(j)
        exact_tail = omega(n)-ell(n)*slope(n)
        val = slope(0)*t + sum(b[i]*min(1, t/ell(i)) for i in range(1, n+1))
        require(val + exact_tail == omega(j), ("tent reconstruction", j))
    weights = [b[j]*2**(j//2) for j in range(2, n+1, 2)]
    require(len(set(weights)) == 1 and weights[0] > 0, "critical divergence")
    print("Modulus: 31 dyadic nodes, critical partial sum =", sum(weights))


def periods():
    # The three choices on the half-turn interval. Check the reduction
    # independently by reducing the fraction, including both even residues.
    for q in range(5, 10001):
        b = (q-1)//2 if q % 2 else q//2 - (1 if q % 4 == 0 else 2)
        rho = F(b, q)
        require(0 < F(1, 2) - rho <= F(2, q), ("rotation", q))
        require(rho.denominator == q and gcd(b, q) == 1, ("period", q))
    print("Half-turn approximants: 9996 reduced fractions")


def grazing():
    tests = 0
    for n, phi, delta in product((8, 19, 32, 67, 127, 256),
                                 (F(-1, 8), F(0), F(3, 37), F(1, 8)),
                                 (F(1, 128), F(1, 8), F(1, 7))):
        h = F(1, n)
        actual = [m for m in range(-2*n, 2*n+1)
                  if abs(abs(h*m+phi)-1) <= delta]
        intervals = [(ceil((p-phi-delta)/h), floor((p-phi+delta)/h))
                     for p in (-1, 1)]
        expected = [m for a, b in intervals for m in range(a, b+1)]
        require(actual == expected and len(actual) <= 4*delta/h+2,
                ("grazing modes", n, phi, delta))
        tests += 1
    print("Two grazing intervals:", tests, "exact grids")


def angular():
    # Angles in units pi/q, exponents modulo 2q. Encode a phase -1 by q.
    total = 0
    for q in range(2, 10):
        for faces in product((0, 1), repeat=q):  # 1 for the Robin face
            xi = sum(faces) % 2
            amps = [0]
            for face in faces[1:]:
                amps.append((amps[-1]+xi+q*face) % (2*q))
            for j, e in enumerate(faces):
                require((xi+amps[j-1]-amps[j]-q*e) % (2*q) == 0,
                        ("phase transport", faces, j))
            # alpha_m/pi = alpha/pi - m/q modulo integers on the chosen sequence.
            for m in (-q-1, -1, 0, 1, q+2):
                alpha_m = F(xi, 2*q)-F(m, q)
                require(2*q*alpha_m == xi-2*m, "translation phase")
            total += 1
    for j in range(2, 15):
        h = F(1, 2**(j+4))
        eta = (j+1)*h**2
        t = 1-3*eta
        require(eta > 0 and 0 < t < 1 and eta < h, "window")
        # Use the coarse bound ||L_h u|| <= 2 and ||a|| <= 1/8.
        penalty = 2*t*(1-t)*2*F(1, 8)+(1-t)**2*F(1, 64)
        require(t*t*(1+eta)+penalty < 1 and t*t+penalty < 1-eta,
                ("fixed cutoff comparison", h))
    print("Mixed radial modes:", total, "cyclic sign words and 13 window scales")


def constant_field():
    # Normalize free phase volume to one. Each Landau level then has
    # normalized mass 2*B in h times the count. Test strictly off levels.
    count = 0
    for field, n, k in product((F(1, 7), F(1), F(11, 3)), range(15),
                               range(1, 12)):
        phase = F(k, 12)
        inv_h = field*(2*n+1+2*phase)
        levels = sum((2*j+1)*field < inv_h for j in range(n+3))
        defect = 2*field*levels-inv_h
        expected = 2*field*(F(1, 2)-phase)
        require(expected == defect, ("Landau phase", field, n, k))
        count += 1
    # For an annulus with B=1 the actions in units of 2*pi are
    # 1/2-s and the Maslov shift is 1/2 modulo one.
    phase_tests = 0
    for s, inv_h in product((F(0), F(1, 3), F(1, 2), F(7, 10)), range(1, 25)):
        y = (F(1, 2)-s)*inv_h+F(1, 2)
        offset = 2*(y % 1)
        for m in range(-6, 7):
            require((m*offset/2-m*y).denominator == 1, "comb phases")
        if s == F(1, 2):
            require(offset == 1 and F(1, 2) - y % 1 == 0, "compensation")
        phase_tests += 1
    print("Circulation phases:", phase_tests, "annular samples")
    # In normalized flow coordinates the Taylor phase has Hessian
    # [[0,-1],[-1,-c]] in (t,eta_1) for every shear c.
    for c in (F(-12), F(-1, 3), F(0), F(5, 2)):
        hess = ((0, -1), (-1, -c))
        # The initial position is y - c*eta_1 for final position y.
        require(1+hess[1][1]*F(2, 3) == 1-c*F(2, 3), "shear sign")
        det = hess[0][0]*hess[1][1]-hess[0][1]*hess[1][0]
        require(det == -1, "stationary signature")
    factorial = 1
    for n in range(1, 12):
        factorial *= n
        for period in range(1, n+1):
            repetitions, rem = divmod(8*factorial, period)
            require(rem == 0 and all(repetitions*m % 8 == 0 for m in range(8)),
                    ("Maslov powers", n, period))
    print("Constant field:", count, "off-level counts, 4 shears, 11 powers")


def variable_actions():
    # Coordinates (y_1,y_2,eta_1,eta_2). The time shift can depend
    # on both transverse coordinates.
    def mm(A, B):
        return tuple(tuple(sum(x*y for x, y in zip(row, col))
                           for col in zip(*B)) for row in A)

    J = ((0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0))
    n = 0
    for a, b, c in product((F(-1, 2), F(0), F(5, 3)), repeat=3):
        L = ((1, a, c, b), (0, 1, b, 0), (0, 0, 1, 0), (0, 0, -a, 1))
        P = L
        for k in range(1, 6):
            require(mm(tuple(zip(*P)), mm(J, P)) == J, "symplectic shear")
            require(P[0][0]*P[1][1]-P[0][1]*P[1][0] == 1,
                    "position determinant")
            require(P[0][1:] == (k*a, k*c, k*b), "transverse shifts")
            P = mm(P, L)
            n += 1

    # Real part of z/(1-z) with z of modulus r and phase cosine t.
    # Phase one has a pole and must be treated separately.
    for t in (F(-1), F(-3, 5), F(0), F(7, 8), F(1)):
        for r in (F(1, 2), F(15, 16), F(1023, 1024), F(1)):
            if t == r == 1:
                continue
            re = (r*t-r*r)/(1-2*r*t+r*r)
            if t == 1:
                require(re == r/(1-r), "positive Abel pole")
            elif r == 1:
                require(re == -F(1, 2), "Abel boundary real part")
            else:
                require(re > -F(1, 2), "Abel lower bound")

    remaining = F(1)
    for k in range(1, 17):
        remaining -= F(2**(k-1), 4**k)
        require(remaining == F(1, 2)+F(1, 2**(k+1)), "remaining length")
        scale = F(1, 2**(k*k))
        require(all((F(1, 2**(j*j))/scale).denominator == 1
                    for j in range(1, k+1)), "aligned initial digits")
        tail = sum(F(1, 2**(j*j)) for j in range(k+1, 33))
        require(tail < scale/4**k, "digit tail through level 32")
    print("Variable actions:", n, "linear returns, 19 Abel samples, 16 levels")


if __name__ == "__main__":
    hemisphere()
    radial()
    signed_turns()
    abel()
    tents()
    periods()
    grazing()
    angular()
    constant_field()
    variable_actions()
    print("PASS (finite identities only)")
