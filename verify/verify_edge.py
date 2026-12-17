#!/usr/bin/env python3
"""Exact arithmetic for the two-choice star estimate (Theorem A, proof.md §4).

No solver, data files, trig library, network access, floats or installed packages.
Every upper sum includes the two open ends by continuity. A command-line target
asks whether this certificate establishes a guarantee through that many edges.
"""
import argparse
from bisect import bisect_left
from fractions import Fraction as Q
from math import isqrt

N = 10**6                    # coordinates in millionths
X = 1848000                  # column width times N
DS, DT = 5, 25
END_S, END_T = 24000, 62500
M, C, V, J = Q(605,100000), Q(261,1000), Q(3,8), Q(46352,100000)
H = M / V
PI_LO = Q(314159,100000)


def require(cond, description):
    if not cond:
        raise ArithmeticError(description)


def root(x, upper):
    """Bracket sqrt(x) on a grid of mesh 10^(-18)."""
    if x < 0:
        raise ValueError("negative radicand")
    scale = 10**18
    i = isqrt(x.numerator * scale**2 // x.denominator)
    return Q(i + int(upper), scale)


def sine_leg(z):
    """Floor N^2 * sqrt(1-(z/N)^2)."""
    return isqrt((N*N - z*z)*N*N)


def constants():
    # Check basic rational majorants from the proof.
    require(X==1848000 and N==1000000 and END_S==24000 and END_T==62500, "scale")
    require(X % 1 == 0 and END_S % DS == END_T % DT == 0, "aligned grid")
    require((M+Q(X,N))**2 >= Q(55,16) and 16*J**2 >= Q(55,16), "central maxima")
    require(Q(4,3)**2 <= Q(2611,1000)**2*C and C <= Q(511,1000)**2, "root factors")
    require(Q(X,N)**2+Q(3,4)**2 > 4*(1-Q(9,100)**2/2+Q(9,100)**4/24)**2, "angle cutoff")
    require((1-Q(18,100)**2/12)/(2*(M+Q(X,N))) > Q(2688,10000), "cosine bound")
    require(Q(2688,10000) - (Q(3,4)*Q(104,1000))**2/(4*Q(21,100)) >= C, "quadratic")
    require(X*N-sine_leg(N//2)-sine_leg(N//4) < 13740*N, "outer maximum")
    require(sine_leg(N//2-END_T)+sine_leg(N//4+END_T)>X*N, "outer cutoff")
    # Machin identity. Alternating-series lower/upper via even/odd counts.
    def partial(q,k):
        return sum(Q((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(k))
    require(16*partial(5,6)-4*partial(239,3)>PI_LO,"pi")


def positive_sum(vals,prefix,offset):
    """Sum (offset - z)_+ over a sorted integer list."""
    i=bisect_left(vals,offset)
    return offset*i-prefix[i]


def prefixes(vals):
    out=[0]
    for v in vals:
        require(not out or isinstance(v,int), "integer")
        out.append(out[-1]+v)
    require(all(x<=y for x,y in zip(vals,vals[1:])), "monotonicity")
    return out


def outer():
    """One cap per gap plus the extra-arc charge for both ends."""
    ts = range(0, END_T, DT)
    vals = [sine_leg(N//2-t)+sine_leg(N//4+t) for t in ts]
    # Δ=0.262*(s_right/2-t)_+. The untruncated Δ can also be used
    # because max(0,(P+Δ)_+-P_+) vanishes off this prefix.
    skew = [a+262000*t for a,t in zip(vals,ts)]
    pref, pref_skew = prefixes(vals), prefixes(skew)
    main, extra = [0], 0
    for s in range(0,END_S,DS):
        top = X*N - 750000*s + s*s
        main.append(main[-1]+positive_sum(vals,pref,top))
        inc = 131000*(s+DS)
        lim = min(len(ts),(s+DS+2*DT-1)//(2*DT))
        i = bisect_left(skew,top+inc,0,lim)
        k = bisect_left(vals,top,0,lim)
        gain = i*(top+inc)-pref_skew[i] - (k*top-pref[k])
        require(gain>=0,"nonnegative charge")
        extra += gain
    return [Q(2*DT*DS*(v+extra),N**4) for v in main]


def moment(h,twice_p):
    """Upper integral of (M - V*(x+y))_+^p over [0,h]^2."""
    def power(x,up):
        if x<=0: return Q(0)
        return x**(2+twice_p//2)*(root(x,up) if twice_p%2 else 1)
    num = power(M,True)-2*power(M-V*h,False)+power(M-2*V*h,True)
    return 4*num/(V**2*(twice_p+2)*(twice_p+4))


def central(lo,hi):
    a,b=min(lo,H),min(hi,H)
    def over_h(p):
        if a:
            return moment(b,p)/a
        return b*(M**(p//2))*(root(M,True) if p%2 else 1)
    return J*(Q(2611,1000)*over_h(3)+H*over_h(2)/2 + H**2*Q(511,4000)*over_h(1))


def bound():
    constants()
    caps=outer()
    peak, cell = Q(0), 0
    for i in range(1,len(caps)):
        lo, hi=Q((i-1)*DS,N),Q(i*DS,N)
        combined=caps[i]+central(lo,hi)
        if combined>peak:
            peak,cell=combined,i
    return 4*peak/(PI_LO*Q(X,N)),cell


def accepts(target,p):
    return target>=0 and target*p<1


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--edges",type=int,default=260000)
    args=ap.parse_args()
    p,cell=bound()
    limit=(p.denominator-1)//p.numerator
    require(accepts(limit,p) and not accepts(limit+1,p),"strict inequality control")
    require(not accepts(300000,p),"negative control unexpectedly accepted")
    print("largest certified edge budget",limit)
    print("upper coefficient in units of 10^-15 (rounded up)",-(-p*10**15//1))
    print("maximal cell (millionths)",(cell-1)*DS,cell*DS)
    print("negative controls rejected",limit+1,300000)
    if not accepts(args.edges,p):
        raise SystemExit("REJECT: certificate insufficient for requested edge count")
    print("PASS",args.edges)
if __name__=="__main__":
    main()
