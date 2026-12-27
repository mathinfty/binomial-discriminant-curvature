"""Rational certificates for curvature.tex. Python 3.11+, standard library.

All inequalities are tested before formatting. The displayed decimal
intervals are rounded outwards using integer floor and ceiling.
"""
from fractions import Fraction as Q
from math import comb, factorial


def check(condition):
    if not condition:
        raise ArithmeticError("Certificate check failed")


def scaled_decimal(integer, places):
    scale = 10**places
    sign = "-" if integer < 0 else ""
    leading, tail = divmod(abs(integer), scale)
    return f"{sign}{leading}.{tail:0{places}d}"


def display(label, pair, digits=30):
    a, b = pair
    check(a <= b)
    scale = 10**digits
    lo = scaled_decimal((a * scale) // 1, digits)
    hi = scaled_decimal(-((-b * scale) // 1), digits)
    print(f"{lo} <= {label} <= {hi}")


def transformed(label, f, scale, degree, start, bound):
    """Coefficients of (1+t)^degree f(scale*t/(1+t)) by interpolation."""
    values = [Q(1+j)**degree * f(scale * j / (1+j))
              for j in range(degree+2)]
    # Interpolate in the Newton basis binom(t, i).
    coeff = [Q(0)] * (degree+1)
    basis = [Q(1)]
    for i in range(degree+1):
        for j, x in enumerate(basis):
            coeff[j] += x * values[0]
        basis = [(b - i*c)/(i+1) for b, c in
                 zip([Q(0)] + basis, basis + [Q(0)])]
        values = [b-a for a, b in zip(values, values[1:])]
    check(values == [0])
    check(all(t == 0 for t in coeff[:start]))
    minimum = min(coeff[start:])
    check(minimum >= Q(bound) > 0)
    print(label, "first nonzero index", start, "minimum", minimum)


def first_bounds(z, side):
    u = z * side
    length = 4 + u/3 + (u*u/45 if side > 0 else 0)
    w = u * length
    # These expressions are already multiplied out by the denominators.
    basic = (4-u) * length**3 / 256 - (1-3*u*u/125)**2
    if side < 0:
        return ((4-u-length+w/3) * (1+w/39) - w*w/180, basic)
    a, b = Q(79, 2), Q(158)
    t = (a+w)*(b+w)
    return ((4-u-length+w/3-w*w/180) * t
            + 8*w**3*((b+w)/a**2 + (a+w)/b**2),
            basic*t**2 + Q(23, 50)*8*u**2*length**5/256*((b+w)**2+(a+w)**2))


def poly_derivatives(k, u, order):
    """Return D, [D f_k^(b)(u)] for f_k = exp(ku/2) m_k, all integers."""
    a, b = u.numerator, u.denominator
    factor = factorial(k-1)
    denom = k * factor * b**(k-1)
    # Evaluate D f_k(t/b) and its derivatives at t=a by Horner's rule.
    acc = [0]*(order+1)
    power = 1
    for j in range(k-1, -1, -1):
        for h in range(order, 0, -1):
            acc[h] = a*acc[h] + h*acc[h-1]
        acc[0] = a*acc[0] + comb(k, j+1)*(-k)**j*(factor//factorial(j))*power
        power *= b
    return denom, [c * b**h for h, c in enumerate(acc)]


def derivative(k, u, order):
    """Return the exact e^(ku) g_k^(j)(u) by the product rule."""
    denominator, val = poly_derivatives(k, u, order)
    square = [sum(comb(j, l)*val[l]*val[j-l] for l in range(j+1))
              for j in range(order+1)]
    divisor = k * denominator**2
    return [Q(sum(comb(j, l)*(-k)**(j-l)*square[l] for l in range(j+1)),
              divisor) for j in range(order+1)]


def B(k, u):
    return -u**3 * derivative(k, u, 3)[3]


def concavity(k, z):
    u = Q(22, 5) + z
    g = derivative(k, u, 5)
    return 6*u*g[3] + 6*u**2*g[4] + u**3*g[5]


def exp_interval(x):
    check(0 < x < 10)
    s = sum(x**j/factorial(j) for j in range(81))
    t = s + x**81/(factorial(81)*(1-x/82))
    # Enlarge the two endpoints to rationals with finite decimal expansions.
    scale = 10**42
    return (s*scale)//1, -((-t*scale)//1), scale


def inequalities():
    transformed("E-", lambda z: first_bounds(z, -1)[0], Q(13, 2), 4, 2, "0.938")
    transformed("W-", lambda z: first_bounds(z, -1)[1], Q(13, 2), 4, 2, "0.252")
    transformed("E+", lambda z: first_bounds(z, 1)[0], Q(4), 12, 3, "122")
    transformed("W+", lambda z: first_bounds(z, 1)[1], Q(4), 19, 2, "2037000")
    for k, lower in [(2, "940"), (3, "65103.75")]:
        transformed(f"B{k}", lambda z: concavity(k, z), Q(3, 5), 2*k+1, 0, lower)
    for u in (Q(22, 5), Q(5)):
        _, high, scale = exp_interval(u)
        y = Q(scale, high)
        for k, lower in enumerate(["0.842", "0.124", "0.042"], start=1):
            check(B(k, u)*y**k > Q(lower))
        if u == Q(22, 5):
            check(u**3*y > 1)
            check(1/(2*u*u) - y - (2*u*u-8*u+7)*y**2 < Q(3, 250))
    low, _, scale = exp_interval(Q(15, 14))
    check(Q(5, 2)*scale/low < Q(43, 50))


def bounds(u, cutoff=150):
    check(5 <= u < 10 and cutoff >= 1)
    lower, upper, scale = exp_interval(u)
    # H^(j) is the elementary term minus a series of g_k^(j).
    basic = [0, Q(1, 6)-1/(2*u), 1/(2*u*u), -1/u**3]
    grid = 10**38
    lo, hi = [0]*4, [0]*4
    for k in range(1, cutoff+1):
        terms = derivative(k, u, 3)
        a, b = lower**k, upper**k
        s = grid * scale**k
        for j in (1, 2, 3):
            num = -s * terms[j].numerator
            den = terms[j].denominator
            lo[j] += num // (den * (b if num >= 0 else a))
            hi[j] -= (-num) // (den * (a if num >= 0 else b))
    rho = Q(43, 50)
    out = [None]
    for j in (1, 2, 3):
        tail = Q(3**j, 25*(cutoff+1)**(3-j)) * rho**(2*cutoff+2)/(1-rho**2)
        out.append((basic[j]+Q(lo[j], grid)-tail,
                    basic[j]+Q(hi[j], grid)+tail))
        display(f"H^({j})({u})", out[j])
    return out


def inside(left, interval, right):
    check(Q(left) < interval[0] <= interval[1] < Q(right))


LEFT = "5.10806538609936862552874"
RIGHT = "5.10806538609936862552875"


def narrow():
    a, b = bounds(Q(LEFT), 240), bounds(Q(RIGHT), 240)
    check(a[3][0] > 0 > b[3][1])
    display("u*", (Q(LEFT), Q(RIGHT)), digits=23)
    display("H'(u*)", (a[1][0], b[1][1]), digits=25)
    top = a[2][1] + (Q(RIGHT)-Q(LEFT)) * a[3][1]
    display("1/V(u*)", (1/top, 1/a[2][0]), digits=25)


def enclose():
    five = bounds(Q(5), 60)
    inside("0.01214077", five[2], "0.01214078")
    check(five[2][0] > Q(3, 250))
    left = Q("5.1080653860993")
    right = Q("5.1080653860994")
    a, b = bounds(left), bounds(right)
    inside("2.55e-16", a[3], "2.56e-16")
    inside("-1.17e-16", b[3], "-1.16e-16")
    slope = a[1][0], b[1][1]
    # u^3 V'(u) is decreasing here, hence 0 <= V'(u) <= V'(left)
    # between left and the maximizer.
    vlo, vhi = a[2][0], a[2][1] + (right-left)*a[3][1]
    gap = 1/vhi, 1/vlo
    inside("0.0754296746658", slope, "0.0754296746659")
    inside("82.21259467206", gap, "82.21259467207")
    display("limiting index fraction", slope)
    display("limiting scaled gap", gap)


if __name__ == "__main__":
    inequalities()
    enclose()
    narrow()
    print("All exact tests passed.")
