"""Rigorous enclosures of the position polynomials and first corrections in curvature.tex.

Use python-flint 0.9.0. All final comparisons use ball arithmetic.
The standard-library proof of the initial interval is in certificate.py.
"""
from math import comb, factorial
from flint import arb, arb_series, acb, acb_series, ctx
from certificate import LEFT, RIGHT, narrow, check

ctx.prec = 180
ctx.cap = 12
ORDER = 9
SIZE = 8192


def real_part(series):
    return acb_series([series[j].real for j in range(ORDER)], ORDER)


def fixed_point(z, u):
    """Enclose the solution by a certified disk about a numerical iterate."""
    c = acb(1)
    for _ in range(160):
        w = z * (-u.mid()*c/2).exp()
        c = ((1+w)/(1-w)).mid()
    # The iteration merely proposes the center. The checks give existence
    # and uniqueness in the closed disk of radius 10^(-21).
    w = z * (-u*c/2).exp()
    check(abs(c-(1+w)/(1-w)) < arb("1e-22"))
    r = arb("0 +/- 1e-21")
    box = c + acb(r, r)
    check(box.real > arb("0.6") and abs(box) < arb("1.7"))
    w = z * (-u*box/2).exp()
    check(abs(u*w/(1-w)**2) < arb("0.8"))
    return box


def local(z, u, U):
    values = [fixed_point(z, u)]
    for j in range(ORDER-1):
        f = acb_series(values, ORDER)
        p = f*f-1
        derivative = -f*p/(4+U*p)
        values.append(derivative[j]/(j+1))
    f = acb_series(values, ORDER)
    a = real_part(f)
    D = 1+U*(f*f-1)/4
    check(a[0].real > 0 and D[0].real > 0)
    R = real_part
    L = U/D
    p = f*f-1
    h3 = f*p/4
    h4 = -(3*f*f-1)*p/8
    h5 = f*(3*f*f-2)*p/4
    h6 = -(15*f**4-15*f*f+2)*p/8
    c1 = -D.log()/2
    d1 = h4*L**2/8 + 5*h3**2*L**3/24
    d2 = (h6*L**3/48 + (35*h4**2/384 + 7*h3*h5/48)*L**4
          + 35*h3**2*h4*L**5/64 + 385*h3**4*L**6/1152)
    c2, c3 = d1, d2 - d1**2/2
    a1 = R(p*L*f/(4*D))
    a2 = R(((2*h5*L**2+p*h4*L**3*f)/8
            + 5*(4*h3*h4*L**3+3*p*f*h3**2*L**4/2)/24)/D)
    return (a**3/6, a*(a.log()+2*R(c1)),
            2*a*R(c2) + a1*(R(c1)+a.log()+1),
            2*a*R(c3) + a1*R(c2) + a2*(R(c1)+a.log()+1) + a1*a1/(2*a))


def integrals(u):
    """Enclose Taylor coefficients through degree eight at u."""
    rad = 2*10**15 / ((arb(SIZE)/50).exp()-1)
    check(rad * factorial(8)*10**16 < arb("1e-32"))
    U = acb_series([u, 1], ORDER)
    sums = [acb_series([], ORDER) for i in range(4)]
    for j in range(SIZE//2+1):
        z = acb(0, 2*arb.pi()*j/SIZE).exp()
        weight = 1 if j == 0 or 2*j == SIZE else 2
        for k, value in enumerate(local(z, u, U)):
            sums[k] += weight*value
    result = []
    for s in sums:
        check(s.prec >= ORDER)
        result.append(arb_series([s[i].real/SIZE + arb("0 +/- 1e-32")
                                  for i in range(ORDER)], ORDER))
    J, E1, E2, E3 = result
    U = arb_series([u, 1], ORDER)
    # H'_n = sum_{j=0}^3 n^(-j) M_j + O(n^(-4)).
    return [J - 1/(2*U), E1.derivative() - arb(1)/4 + 1/(2*U),
            E2.derivative() + arb(1)/12 - U/24, E3.derivative()+U/24]


# Lists below are Taylor coefficients in a u-increment. Each entry is
# itself a series in t = 1/n through degree three. The length is the
# precision in the u-increment. Unknown coefficients cannot enter
# a result of lower precision.
T = arb_series([0, 1], 4)


def prod(a, b):
    return [sum(a[j]*b[k-j] for j in range(k+1))
            for k in range(min(len(a), len(b)))]


def inv(a):
    b = [1/a[0]]
    for k in range(1, len(a)):
        b.append(-b[0]*sum(a[j]*b[k-j] for j in range(1, k+1)))
    return b


def shift(M, q):
    """M(t, u_*+q(t)+h) as a series in h and t."""
    out = []
    for k in range(9):
        s = arb_series([], 4)
        for j in range(4):
            # Terms of total t-degree > 3 do not contribute. The
            # higher derivatives omitted for j>0 below are multiplied
            # by t^j and unused in the expressions for those orders.
            for i in range(k, min(M[j].prec, k+4-j)):
                s += comb(i, k)*M[j][i]*(q**(i-k))*(T**j)
        out.append(s)
    return out


def gradient(M, q, rho):
    """Apply (1/V_n)d/du to the explicit gap expansion."""
    m = shift(M, q)
    v = [(j+1)*m[j+1] for j in range(len(m)-1)]
    w = inv(v)

    def dx(a):
        return prod(w, [j*a[j] for j in range(1, len(a))])

    def d2(a):
        return dx(dx(a))

    A = dx(prod(w, dx(v)))
    a = [y/12 for y in prod(v, A)]
    b = [-y/12-z/96 for y, z in zip(prod(v, d2(a)), prod(prod(v, A), prod(v, A)))]
    s = rho*T
    g = (dx(w)[0] + s*dx(A)[0]/2 - s*s*dx(d2(a))[0]
         - s**3*dx(d2(b))[0] - s*T*T*dx(prod(w, w))[0]/2)
    check(g.prec >= 4 and g[0].contains(0))
    return g


def position(M, rho):
    """Formal solution for the minimizing saddle through third order."""
    slope = -6*M[0][3]/M[0][1]**3
    check(slope > 0)
    q = arb_series([], 4)
    for k in range(1, 4):
        q -= (T**k)*(gradient(M, q, rho)[k]/slope)
    check(all(gradient(M, q, rho)[i].contains(0) for i in range(4)))
    return shift(M, q)[0]


def polynomials(M):
    # Evaluate at four integers and interpolate in Newton's basis.
    values = [position(M, j) for j in range(4)]
    result = []
    for k in range(4):
        row = [v[k] for v in values]
        p = [arb(0) for j in range(k+1)]
        basis = [arb(1)]
        for i in range(k+1):
            for j, b in enumerate(basis):
                p[j] += b*row[0]
            basis = [(b - i*c)/(i+1) for b, c in
                     zip([arb(0)] + basis, basis + [arb(0)])]
            row = [b-a for a, b in zip(row, row[1:])]
        check(all(y.contains(0) for y in row))
        print("X", k, p)
        result.append(p)
    return result


def bound():
    narrow()
    u = arb("5.108065386099368625528745 +/- 5.1e-24")
    check(u.contains(arb(LEFT)) and u.contains(arb(RIGHT)))
    check(abs(u-arb("5.1")) < arb("0.009"))
    M = integrals(u)
    x, v, vd, vdd, vddd = [M[0][j]*factorial(j) for j in range(5)]
    m1, v1, v1d = [M[1][j]*factorial(j) for j in range(3)]
    check(vd.contains(0) and vdd < 0)
    drift = -v1d/vdd
    index = m1 + v*drift
    gap = -v1/(v*v)
    gap_r = vdd/(2*v**3)
    index_r = vddd/(2*vdd)
    for label, value in [("limiting position", x), ("V", v), ("V prime", vd),
                         ("V double prime", vdd), ("mean correction", m1),
                         ("variance correction", v1), ("saddle drift", drift),
                         ("position correction", index), ("gap correction", gap),
                         ("V triple prime", vddd), ("position slope", index_r),
                         ("gap slope", gap_r)]:
        print(label, value)
    check(arb("-0.003719485") < vdd < arb("-0.003719484"))
    check(arb("-0.125722341") < m1 < arb("-0.125722340"))
    check(arb("-0.042977518") < v1 < arb("-0.042977517"))
    check(arb("-0.027579960") < index < arb("-0.027579959"))
    check(arb("290.48120263") < gap < arb("290.48120264"))
    check(arb("8.06853983") < drift < arb("8.06853984"))
    check(arb("-1033.398430") < gap_r < arb("-1033.398429"))
    check(arb("-0.686254300") < index_r < arb("-0.686254299"))
    check(arb("0.005105024") < vddd < arb("0.005105025"))
    X = polynomials(M)
    check((X[1][0] - index).contains(0) and (X[1][1] - index_r).contains(0))
    for row, targets in [(X[2], ["0.220945999", "-1.855763071", "-12.855448274"]),
                         (X[3], ["14.261356357", "-194.282930433",
                                 "82.355807688", "48.349195735"])]:
        check(len(row) == len(targets))
        for p, q in zip(row, targets):
            check(abs(p-arb(q)) < arb("1e-7"))
    print("All ball-arithmetic checks passed.")


if __name__ == "__main__":
    bound()
