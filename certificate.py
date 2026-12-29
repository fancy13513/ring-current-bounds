"""Exact positivity certificate for the comparison lemma. No third-party packages."""
from fractions import Fraction as Q
from math import factorial


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def transformed(s, t):
    """Evaluate V^14 W^12 * 4096 D(a,z), all arguments rational."""
    V, W = 2 + 2*s, 24*(1+t)
    a = Q(1+2*s, V)
    z = (10*a + 3 + 24*t)/W
    b = 2 - a
    E = a**4/16 - a/2 + 3*b*z*z/2
    F = (z-a/2)**2 * (3*z*z + a*z + a*a/4)
    P = 3*b*z*z-a
    D = (4*b*(E-F)*F*E
         + (6*z*(2*z-a)*E-3*b*F)
         * (F*P-2*z*z*(z*z+2-2*a)*E))
    scaled = V**14 * W**12 * 4096 * D
    check(scaled.denominator == 1, "denominator clearing failed")
    return scaled.numerator


def interpolate(values):
    """Power coefficients from values at 0,1,... via forward differences."""
    values = list(values)
    result = [Q(0)] * len(values)
    basis = [1]
    for j in range(len(values)):
        factor = Q(values[0], factorial(j))
        for k, c in enumerate(basis):
            result[k] += c*factor
        # Multiply the falling factorial by (x-j).
        basis = [u-j*v for u, v in zip([0]+basis, basis+[0])]
        values = [v-u for u, v in zip(values, values[1:])]
    return result


def certificate():
    # Degree bounds are proved in Appendix A, BEFORE interpolation.
    rows = [interpolate(transformed(s,t) for t in range(13)) for s in range(15)]
    raw = [interpolate(row[j] for row in rows) for j in range(13)]
    # Remove W^4 by exact long division, certifying the cancellation of high powers.
    cols = []
    for row in zip(*raw):
        p = list(row)
        for _ in range(4):
            q = [p[0]/24]
            for c in p[1:-1]:
                q.append(c/24-q[-1])
            check(q[-1]*24 == p[-1], "nonzero remainder")
            p = q
        cols.append(p)
    cols = list(zip(*cols))
    check(all(v == 0 for v in cols[8]), "t^8 did not cancel")
    check(all(v.denominator == 1 and v > 0 for col in cols[:8] for v in col),
          "coefficient sign failure")
    for s, t in [(19,13), (31,1), (3,21)]:
        val = sum(c*s**i*t**j for j,col in enumerate(cols) for i,c in enumerate(col))
        check(val*(24*(1+t))**4 == transformed(s,t), "off-grid identity failure")
    print("Exact certificate: 120 positive coefficients, 15 zeros at t^8.")
    print("Minimum by power of t (j=0,...,7), divided by 786432:")
    print(*(int(min(col)/786432) for col in cols[:8]))
    return cols[:8]


if __name__ == "__main__":
    certificate()
