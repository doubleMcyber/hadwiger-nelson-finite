#!/usr/bin/env python3
"""Exact arithmetic for the two-width star estimate (Theorem B, proof.md §8).

No solver, data files, trig library, network access, floats or installed packages.
Every upper sum includes the two open ends by continuity. A command-line target
asks whether this certificate establishes a guarantee through that many edges.
"""
import argparse
from bisect import bisect_left
from fractions import Fraction as Q
from math import isqrt

N = 10**6                    # coordinates in millionths
X = 1846100                  # column width times N
DS, DT = 5, 25
END_S, END_T = 24000, 62500
M, C, V, J = Q(795,100000), Q(261,1000), Q(3,8), Q(46352,100000)
H = Q(141,1000)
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
    require(X==1846100 and N==1000000 and END_S==24000 and END_T==62500, "scale")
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



def cap(h):
    """Ratio F(h,infinity)/F(h,h) bounded at K=M, multiplied separately."""
    n=M**3 - max(0,M-V*h)**3
    return n/(2*n-M**3+max(0,M-2*V*h)**3)


def central(lo, hi):
    a,b=min(lo,H),min(hi,H)
    L=H if a==0 else min(H,2*b*cap(a)-a*a/H)
    def over_h(p):
        if a:
            return moment(b,p)/a
        return b*(M**(p//2))*(root(M,True) if p%2 else 1)
    return J*(Q(2611,1000)*over_h(3)+L*over_h(2)/2 + L**2*Q(58765,1000000)*over_h(1))


# Axis count. All lengths in this part are in units R^-1 unless indicated.
XA, R = 1846800, N*N
DT_A, DD, DM = 100, 400, 40000   # in N^-1 units
# The zero support line covers all gaps above the largest anchor.
anchors = [0,3000,6000,8000,*range(9000,16001,1000),18000,20000,25000,
           *range(30000,150001,5000),180000,220000,1000000]  # in N^-1 units


def ceildiv(a, b):
    return -(-a//b)


def seam_hi(t):
    a,b=sine_leg(N//2-t),sine_leg(N//4+t)
    u=N//2-t+6*(max(10000-t,0)-max(t-240000,0))
    num=(750000-u)*(a+1)+u*(XA*N-b)
    return ceildiv(num,750000)


def angular_width(maximum_sine):
    return ceildiv(DT_A*N*R,sine_leg(maximum_sine))


def unimodal(values):
    """Smallest quasiconcave majorant in one dimension."""
    out=[]
    y=0
    for v in values:
        y=max(y,v)
        out.append(y)
    y=0
    for i in reversed(range(len(values))):
        y=max(y,values[i])
        out[i]=min(out[i],y)
    return out


def tangents(items):
    """For each fixed gap anchor, pick a threshold from levels in descending order."""
    item=sorted(items,reverse=True)
    j=0
    w=v=0
    for g in anchors:
        while j<len(item) and w+item[j][1]<=g*N:
            z,x=item[j]
            j+=1
            w+=x
            v+=x*z
        level=item[j][0] if j<len(item) else 0
        yield v-w*level,level


def axis_lines():
    require(N%4==0 and (N//4)%DT_A==DM%DD==0,"axis mesh")
    T=range(0,N//4+1,DT_A)
    r=[seam_hi(t) for t in T]
    require(max(r)+2*DT_A**2<977000*N, "seam range by reflection")
    # |W_tt| <= 16 and |W_dd| <= 8, panel endpoints include seam bends.
    require(10000%DT_A==0,"seam bends")
    added=2*DT_A**2+DD**2
    lines=[[0,0] for _ in anchors]
    for d in [*range(0,DM+1,DD),N//4]:
        f1=[u-sine_leg(500000-t-d) for t,u in zip(T,r)]
        f2=[u-sine_leg(t-d) for t,u in zip(T,r)]
        f3=[u-XA*N+sine_leg(250000+t+d)+1 for t,u in zip(T,r)]
        if d in (DM,N//4):
            require(max(f1+f2+f3)+added<=0, "empty beyond depth cutoff")
        if d==N//4:
            continue
        # Bounds for |dy| in adjacent panels, used for the angular density.
        # Group the two sides of t=1/4 in physical angular order.
        cut=N//8//DT_A
        require(cut*DT_A==N//8 and f1[-1]==f2[-1], "sector interface")
        legs=[[max(a,b)+added for a,b in zip(row,row[1:])] for row in (f1,f2,f3)]
        groups=[[(0,i) for i in range(cut)],
                [(0,i) for i in range(cut,len(T)-1)]+[(1,i) for i in reversed(range(len(T)-1))],
                [(2,i) for i in range(len(T)-1)]]
        for group in groups:
            heights=unimodal([legs[j][i] for j,i in group])
            items=[]
            for (j,i),z in zip(group,heights):
                if z<=0:
                    continue
                t=T[i]
                m=(500000-t-max(d-DD,0),max(t+DT_A,DM),250000+t+DT_A+d+DD)[j]
                items.append((z,angular_width(m)))
            mul=1 if d in (0,DM) else 2
            for line,(v,l) in zip(lines,tangents(items)):
                line[0]+=mul*v
                line[1]+=mul*l
    require(lines[-1][1]==0, "constant tail")
    return lines


def axis(lines,g):
    best=min(v+l*g*N for v,l in lines)
    # scaling: w,z in R^-1, trapezoids of width DD/N, normalizer 8/(pi*XA/N).
    return Q(4*best*DD,R**2*XA)/PI_LO


def cells():
    for a in range(0,END_S,DS):
        yield a,a+DS
    for a in range(END_S,int(H*N),25):
        yield a,a+25
    # Constant central and outer, constant axis majorant.
    yield int(H*N),N


def envelope():
    constants()
    require(X==1846100 and XA==1846800 and Q(1)-(Q(X,N)-1)**2<Q(534,1000)**2, "widths")
    require(H>=M/V and H*N==141000 and END_S<141000, "global cap")
    rows=axis_lines()
    ends=outer()
    prev=0
    for a,b in cells():
        require(a==prev and b>a, "gap coverage")
        prev=b
        ax=axis(rows,b)
        c=central(Q(a,N),Q(b,N))
        o=ends[min(b,END_S)//DS]
        yield a,b,ax,4*(c+o)/(Q(X,N)*PI_LO)
    require(prev==N and H<1,"tail")


def bound(weight):
    return max((weight*aa+(1-weight)*bb,a,b) for a,b,aa,bb in envelope())


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--edges",type=int,default=330000)
    args=parser.parse_args()
    p,a,b=bound(Q(439,1000))
    require(0<p<1 and p*500000>=1,"sanity and negative control")
    limit=ceildiv(p.denominator,p.numerator)-1
    require(limit*p<1<=(limit+1)*p,"cutoff")
    print("ceiling at mesh 10^-15:",ceildiv(p.numerator*10**15,p.denominator),
          "gap cell:",(a,b),"in millionths; last accepted:",limit)
    if args.edges<0 or args.edges*p>=1:
        raise SystemExit("rejected: target exceeds the strict budget")
    print("accepted:",args.edges)


if __name__=="__main__":
    main()

