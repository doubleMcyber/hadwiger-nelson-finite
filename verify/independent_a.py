"""Independent recomputation of the arithmetic for Theorem A (proof.md §4).
Run with python3 -B independent_a.py in this directory. It compares its results
with verify_edge.py only at the end."""
from fractions import Fraction as Q
from math import isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("discrepancy")


def analytic_margins():
    # Additional elementary estimates used outside the numerical checker.
    x, w = Q("1.848"), Q(".848")
    check(1-w*w < Q(".531")**2 and w*w < Q(3, 4))
    check((x - Q(".867"))**2 > Q(15, 16) and Q(".867")**2 > Q(3, 4))
    check((x - Q(".90"))**2 < 1 - Q(5, 16)**2)
    c = 1 - Q(".09")**2 / 2
    check(Q(9, 16) < Q(".407")**2 * (4*c*c-Q(9, 16)))
    check(Q(".407") / (4*c) < Q(".104") and Q(".104")*Q(".18") < Q(".02"))
    check(x * Q(".48")**2 / 2 > Q(".21"))
    s = Q(".05")
    check(Q(7, 16)*(s-s**3/6)-s*s/2 > Q(".01374"))
    check(Q("1.85405")/2 + s/8 < 1)
    for z in (Q(".024"), s):
        check(Q(".01374")-Q(".75")*z+z*z+Q(".275")*z/2 < 0)


def direct_outer():
    # Every rectangle, including zero terms. All lengths in trillionths.
    rows = []
    for t in range(0, 62500, 25):
        a, b = 500000-t, 250000+t
        rows.append((1848000000000 - isqrt(10**24 - (a*10**6)**2)
                     - isqrt(10**24 - (b*10**6)**2), 2*t))
    cumulative = [0]
    extra = 0
    for right in range(5, 24001, 5):
        s = right-5
        inc = s*(s-750000)
        col = 0
        for base, twice_t in rows:
            p = base+inc
            main = p if p > 0 else 0
            col += main
            if right > twice_t:
                boosted = p + 131000*(right-twice_t)
                extra += (boosted if boosted > 0 else 0) - main
        cumulative.append(cumulative[-1]+col)
    return [Q(v+extra, 4*10**21) for v in cumulative]


def direct_central(i):
    # The arguments of the second differences in units of 1/8,000,000
    # are 48400, 48400-15*i and 48400-30*i, truncated at zero.
    unit, scale = 8000000, 10**24
    cap = Q(121, 7500)

    def half_power(z, twice_exp, upward):
        if z <= 0:
            return 0
        v = Q(z, unit)**(twice_exp//2)
        if twice_exp % 2:
            v *= Q(isqrt(z * (scale**2 // unit)) + int(upward), scale)
        return v

    def term(p):
        if i == 1:
            return half_power(48400, p, True) / 200000
        d = sum(weight * half_power(48400 - j*15*i, p+4, weight>0)
                for j, weight in enumerate((1, -2, 1)))
        return d * Q(256, 9*(p+2)*(p+4)) / min(cap, Q(i-1, 200000))

    return Q(".46352") * (Q("2.611")*term(3) + cap*term(2)/2
                           + Q(".511")*cap**2*term(1)/4)


def main():
    analytic_margins()
    outer = direct_outer()
    central = [direct_central(i) for i in range(1, 4801)]
    coeff, winner = max((4*(value + outer[i]) / (Q("3.14159")*Q("1.848")), i)
                        for i, value in enumerate(central, start=1))
    print("Independent grid", winner*5-5, winner*5, "ceiling 1e-15",
          -(-coeff*10**15 // 1), "strict budget", (coeff.denominator-1)//coeff.numerator)
    # Only now compare with the submitted implementation.
    import verify_edge as submitted
    check(outer == submitted.outer())
    for i, val in enumerate(central, start=1):
        coarse = submitted.central(Q(i-1, 200000), Q(i, 200000))
        check(val <= coarse < val + Q(1, 10**16))
    full, cell = submitted.bound()
    check(cell == winner and full*262370 < 1 < coeff*262371)
    print("All 4800 outer sums agree. All central cells enclose the finer upper estimates.")


if __name__ == "__main__":
    main()
