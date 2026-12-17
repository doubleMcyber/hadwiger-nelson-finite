"""Independent integer/rational reconstruction of Theorem B's gap envelope.
Run with python3 -B independent_b.py. It imports nothing from this repository.
"""
from fractions import Fraction as F
from math import isqrt

N, R = 10**6, 10**12
PI = F(314159, 100000)
H, M, X, XA = F(141, 1000), F(795, 100000), F(18461, 10000), F(4617, 2500)
anchors = [0, 3000, 6000, 8000, *range(9000, 16001, 1000), 18000, 20000,
           25000, *range(30000, 150001, 5000), 180000, 220000, N]


def inequalities():
    c = 1-F('.09')**2/2
    assert F('.407')**2*(4*c*c-F(9,16)) > F(9,16)
    assert F('.407')/(4*c) < F('.104')
    assert X*F('.48')**2/2 > F('.21')
    assert (F(3,4)*F('.104'))**2/4/F('.21') + F('.261') < F('.2688')
    assert F(7,16)*(F('.05')-F('.05')**3/6)-F('.05')**2/2 > F('.01374')
    assert F('.01374')-F('.75')*F('.024')+F('.024')**2+F('.275')*F('.024')/2 < 0
    assert F(3,4)**3*F('1.54')**2 > 1 and F(7,16)**3*F('3.50')**2 > 1
    assert F('.578')**2 > F(1,3) and F('.258')**2 < F(1,15)
    assert F('1.54')+2*F(28,3)*F('.32') < 8
    assert (6*F(144,77)-8)**2 > 10
    for x in (X, XA):
        assert (x-1)**2 < F(3,4) < (x-F('.969'))**2 and F('.969')**2 > F(15,16)
        assert 1-(x-1)**2 < F('.534')**2 and 1-F(5,16)**2 > (x-F('.90'))**2


def leg(v):
    return isqrt(R**2-(N*v)**2)


def outer():
    # Direct rectangle loop, with no sorting, binary search or prefix subtraction.
    sines = [(t, leg(500000-t)+leg(250000+t)) for t in range(0, 62500, 25)]
    first, excess = [0], 0
    for s in range(0, 24000, 5):
        top = 1846100*N-s*(750000-s)
        pos = first[-1]
        for t, ab in sines:
            q = top-ab
            if q > 0:
                pos += q
            if 2*t < s+5:
                excess += max(0, q+131000*(s+5-2*t))-max(0, q)
        first.append(pos)
    return [F(250*(v+excess), R**2) for v in first]


def seam(t):
    # R*a rounded strictly upward, R*b downward. rho has denominator 750000.
    k = 500000-t
    if t <= 10000:
        k = 560000-7*t
    if t >= 240000:
        k = 1940000-7*t
    assert 0 <= k <= 750000
    a = leg(500000-t)+1
    return a+(k*(1846800*N-a-leg(250000+t))+749999)//750000


def lines():
    T = list(range(0, 250001, 100))
    S = [seam(t) for t in T]
    assert max(S)+20000 < 977000*N
    totals = {g: [0, 0] for g in anchors}
    max_width = 0
    for d in [*range(0,40001,400), 250000]:
        rows = [[], [], []]
        for t, s in zip(T, S):
            for k, v in enumerate((500000-d-t, t-d, 250000+t+d)):
                w = s-leg(v) if k < 2 else s+leg(v)+1-1846800*N
                rows[k].append(w+180000)
        if d >= 40000:
            assert max(map(max, rows)) <= 0
            if d == 250000:
                continue
        sectors = [[], [], []]
        for i, t in enumerate(T[:-1]):
            bounds = (500000-t-max(0,d-400), max(40000,t+100), 250500+t+d)
            for j, bound in enumerate(bounds):
                z = max(rows[j][i], rows[j][i+1], 0)
                width = 1+(100*N*R-1)//leg(bound)
                sectors[j].append((z, width))
        r, s, u = sectors
        for sector in (r[:1250], r[1250:]+s[::-1], u):
            max_width = max(max_width, sum(w for _, w in sector))
            # At a highest panel, grow two monotone flanks from the endpoints.
            peak = max(range(len(sector)), key=lambda i: sector[i][0])
            hist = {}
            for flank in (sector[:peak+1], sector[peak+1:][::-1]):
                h = 0
                for z, w in flank:
                    h = max(z, h)
                    hist[h] = hist.get(h, 0)+w
            # Direct layer integral. A layer of thickness dz contributes
            # dz * min(gap, active width). Collect slope and intercept.
            levels = sorted(hist, reverse=True)
            weight = 1 if d in (0,40000) else 2
            span = 0
            for high, low in zip(levels, levels[1:]+[0]):
                span += hist[high]
                dz = (high-low)*weight
                for g, line in totals.items():
                    if span <= g*N:
                        line[0] += span*dz
                    else:
                        line[1] += dz
    assert max_width < R and totals[N][1] == 0
    print("max seam upper, max full sector upper width (units 1e-12)", max(S)+20000, max_width)
    return list(totals.values())


def radical(v, step):
    return F(isqrt(int(v*10**36))+step, 10**18)


def center(left, right):
    a, b = min(H, F(left,N)), min(H, F(right,N))
    z = a*F(3,8)/M
    if not z:
        L = H
    else:
        if z <= F(1,2):
            ratio = 1/(2*z)+z/(6*(1-z))
        elif z <= 1:
            q = (1-z)**3
            ratio = (1-q)/(1-2*q)
        else:
            ratio = 1
        L = min(H, 2*b*ratio-a**2/H)
    answer = 0
    for p, coeff in [(F(1,2), F(58765,10**6)*L**2), (F(1), L/2), (F(3,2), F(2611,1000))]:
        if not a:
            m = b*M**int(p)*(1 if p == 1 else radical(M,1))
        else:
            m = 0
            for j, sign in enumerate((1,-2,1)):
                y = M-F(3*j,8)*b
                if y > 0:
                    m += sign*y**(int(p)+2)*(1 if p == 1 else radical(y,int(sign>0)))
            m /= a*F(9,64)*(p+1)*(p+2)
        answer += coeff*m
    return F(46352,100000)*answer


def grid():
    axis, ends = lines(), outer()
    boundaries = [*range(0,24000,5), *range(24000,141001,25), N]
    for a,b in zip(boundaries,boundaries[1:]):
        integral = min(c+m*b*N for c,m in axis)*F(200, N*R**2)
        if b == N:
            assert integral == axis[-1][0]*F(200, N*R**2)
        yield a,b,8*integral/(PI*XA),4*(ends[min(b,24000)//5]+center(a,b))/(PI*X)


if __name__ == "__main__":
    inequalities()
    values = [((439*u+561*v)/1000,a,b) for a,b,u,v in grid()]
    print("cells", len(values), "last finite maximum and interval", max(values[:-1]))
    p,a,b = max(values)
    print("maximum", p, a,b, "upward rounded", 1+(p.numerator*10**15-1)//p.denominator)
    print("margin at 330000", 1-330000*p)
    assert 330103*p < 1 <= 330104*p
