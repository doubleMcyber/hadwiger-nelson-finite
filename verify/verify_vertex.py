#!/usr/bin/env python3
"""Standalone arithmetic certificate for Theorem C (proof.md §§9-12). Python 3 standard library."""
import argparse
from fractions import Fraction as Q
from math import isqrt

N = 10**6
R = N*N
K = Q(41,100)
PI = Q(314159,100000)
XT, PT = 1845600, 2750
XC, PC = 1846150, 2920
T_PROFILE = [7775,6802,6598,6582,6642,6481,6187,6137,5875,5936,6171,6282,6266,
 6233,6200,6167,6133,6100,6067,6033,6000,5967,5933,5900,5867,5833,5800,5763,
 5686,5432,5403,5391,5308,5351,5362,5423,5476,5423,5399,5362,5324,5284,
 5282,5212,5143,5094,5072,5064,5039,5021,5000]
C_PROFILE = [7762,6818,6615,6575,6648,6510,6224,6211,5856,5950,5954,6270,6266,
 6233,6200,6167,6133,6100,6067,6033,6000,5967,5933,5900,5867,5833,5800,5767,
 5733,5700,5667,5633,5600,5567,5533,5500,5467,5433,5400,5367,5333,5300,
 5267,5233,5200,5167,5133,5100,5067,5033,5000]
DT, DD, END = 125, 250, 40000
ANCHORS = [*range(0,10000,1000),*range(10000,30000,500),*range(30000,140000,2000),
           140000,160000,200000,300000,N]
H, M, C, A = Q(11,100), Q(208351,10**8), Q(269,1000), Q(946,1000)
P, V = Q(PC,N), K*A
WEIGHT = Q(258,1000)


def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def ceildiv(a,b):
    return -(-a//b)


def leg(v):
    return isqrt((R-v*v)*R)


def root(x,up):
    s=10**18
    return Q(isqrt((x.numerator*s*s)//x.denominator)+int(up),s)


def constants():
    def arctan(q,n):
        return sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    check(16*arctan(5,6)-4*arctan(239,3)>PI,"pi")
    check((N,R,K,XT,PT,XC,PC)==(10**6,10**12,Q(41,100),1845600,2750,1846150,2920),"units")
    check(0<=WEIGHT<=1 and 0<M and 0<C,"signs")
    x=Q(XC,N)
    check((M+x+2*P+3*K/4)**2>=4*(1+K*K),"support")
    check(x*x+Q(9,16)>4*(1-Q(9,100)**2/2+Q(9,100)**4/24)**2,"angle")
    check(16*C**2<=(1+K*K)*(1-Q(9,100)**2/12)**2,"curvature")
    check(M<C*Q(9,100)**2 and M+P<K*Q(13,1000),"cutoffs")
    check(Q(45,1000)/(1-Q(45,1000)**2/2)<Q(46,1000),"tangent")
    check(Q(1855,1000)**2>Q(55,16) and Q(3,4)-Q(13,1000)-Q(1855,1000)*Q(46,1000)>2*Q(325,1000),"sine")
    check(A*A+Q(325,1000)**2>=1 and H*V>M+P and H<1,"gap")
    check((Q(257077,10**5))**2*C>=Q(16,9) and Q(59645,10**6)**2>=Q(115,1000)**2*C,"moments")


def canopy(seq):
    out=[]
    m=0
    for u in seq:
        m=max(m,u)
        out.append(m)
    m=0
    for i in reversed(range(len(seq))):
        m=max(m,seq[i])
        out[i]=min(out[i],m)
    return out


def accumulate(lines,mul,height,width):
    """Heights and integrated nodal weights are in 1/R units."""
    check(sum(width)<R and len(height)==len(width),"sector span")
    vals=sorted(((v,w) for v,w in zip(canopy(height),width) if v),reverse=True)
    j=mass=value=0
    for anchor,line in zip(ANCHORS,lines):
        while j<len(vals) and mass+vals[j][1]<=anchor*N:
            z,w=vals[j]
            j+=1
            mass+=w
            value+=w*z
        level=vals[j][0] if j<len(vals) else 0
        line[0]+=mul*(value-level*mass)
        line[1]+=mul*level


def node_weights(sines):
    # half the panel width at each of the two ends, rounded up
    a=[ceildiv(DT*N*R,2*leg(s)) for s in sines]
    return [a[0]]+[x+y for x,y in zip(a,a[1:])]+[a[-1]]


def axis(X,p,profile,third):
    check(len(profile)==51 and profile[-1]==5000 and min(profile)>=0 and max(profile)<=10000,"rho")
    check(max(abs(x-y) for x,y in zip(profile,profile[1:]))<=1500,"slope")
    check(2500%DT==END%DD==0,"axis grid")
    knots=profile+[10000-u for u in profile[-2::-1]]
    T=range(0,N//4+1,DT)
    cut=N//8//DT
    r=[]
    for t in T:
        i=min(t//2500,99)
        u=t-2500*i
        v=(2500-u)*knots[i]+u*knots[i+1]
        q=2500*10000
        r.append(ceildiv((q-v)*(leg(500000-t)+1)+v*(X*N-leg(250000+t)),q))
    added=6*DT**2+DD**2
    check(max(r)+added<977000*N,"seam")
    lines=[[0,0] for _ in ANCHORS]
    # Round the depth of the deletion kink down, bounding the retained region up.
    bend=p*K.denominator//K.numerator
    depths=sorted(set([*range(0,END+1,DD),bend]))
    check(depths[0]==0 and depths[-1]==END,"bend")
    for i,d in enumerate(depths+[N//4]):
        loss=max(bend-d,0)*K.numerator*N//K.denominator
        pad=added-loss
        f=[s-leg(500000-t-d)+pad for s,t in zip(r,T)]
        g=[s-leg(t-d)+pad for s,t in zip(r,T)]
        j=[s-X*N+leg(250000+t+d)+1+pad for s,t in zip(r,T)] if third else []
        if d in (END,N//4):
            check(max(f+g+j)<=0,"depth cutoff")
        if d==N//4:
            break
        prev=depths[max(i-1,0)]
        next_d=depths[min(i+1,len(depths)-1)]
        mul=next_d-prev
        check(f[-1]==g[-1] and T[cut]==N//8,"angular interface")
        s1=[500000-t-prev for t in T[:-1]]
        s2=[max(t+DT,END) for t in T[:-1]]
        accumulate(lines,mul,f[:cut+1],node_weights(s1[:cut]))
        accumulate(lines,mul,f[cut:]+g[-2::-1],node_weights(s1[cut:]+s2[::-1]))
        if third:
            accumulate(lines,mul,j,node_weights([250000+t+DT+next_d for t in T[:-1]]))
    check(lines[-1][1]==0,"constant tail")
    return lines


def charge(lines,g,X):
    v=min(b+a*g*N for b,a in lines)
    return Q(4*v,X*R*R)/PI


def moment(h,t,j):
    """Upper integral on [0,h] x [0,t], exponent j/2. Exact when j=2."""
    a,b=min(h,P/V),min(t,P/V)
    x,y=max(V*h-P,0),max(V*t-P,0)
    def power(z,i,up):
        if z<=0:
            return Q(0)
        return z**(i+j//2)*(root(z,up) if j%2 else 1)
    part=a*b*power(M,0,True)
    part+=2*((a+b)*power(M,1,True)-a*power(M-y,1,False)-b*power(M-x,1,False))/((j+2)*V)
    part+=4*(power(M,2,True)-power(M-x,2,False)-power(M-y,2,False)
             +power(M-x-y,2,True))/((j+2)*(j+4)*V*V)
    return part


def center(g1,g2):
    h,t=min(Q(g1,N),H),min(Q(g2,N),H)
    if h:
        r=moment(t,H,2)/moment(h,h,2)
        u=min(H,2*t*r-h*h/H)
    else:
        u=H
    def I(j):
        if h:
            return moment(t,t,j)/h
        return t*M**(j//2)*(root(M,True) if j%2 else 1)
    return 4*A*A/(PI*Q(XC,N)**2)*(Q(257077,100000)*I(3)+u*I(2)/2+Q(59645,1000000)*u*u*I(1))


def rows():
    constants()
    a=axis(XT,PT,T_PROFILE,True)
    b=axis(XC,PC,C_PROFILE,False)
    ends=[*range(0,24000,5),*range(24000,int(H*N),25),int(H*N),N]
    for x,y in zip(ends,ends[1:]):
        check(x<y,"ordered endpoints")
        yield charge(a,y,XT),charge(b,y,XC)+center(x,y),x,y


def deletion(x,p):
    return Q(4*p*p,N*x)/K


def budget(w,data):
    d=w*deletion(XT,PT)+(1-w)*deletion(XC,PC)
    b,x,y=max((w*a+(1-w)*c,x,y) for a,c,x,y in data)
    return d,b,x,y


def crossing(n,k):
    check(n>=k>=4,"sampling parameters")
    p2=Q(k*(k-1),n*(n-1))
    p4=p2*Q((k-2)*(k-3),(n-2)*(n-3))
    def slack(m):
        return n*(n-1)+m-Q(2*m*m,n)-4*(6*m*p2-Q(266,9)*(k-2))/p4
    check(24*p2>p4 and slack(0)>0,"monotone")
    a,b=0,n*n
    while b-a>1:
        t=(a+b)//2
        if slack(t)>=0:
            a=t
        else:
            b=t
    check(slack(a)>=0>slack(a+1),"cut")
    return a


def ceiling(z):
    return ceildiv(z.numerator*10**15,z.denominator)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--vertices",type=int,default=10824)
    args=p.parse_args()
    n=args.vertices
    m=crossing(n,2110)
    d,b,x,y=budget(WEIGHT,rows())
    check(0<d<1 and 0<b<1 and d*30000>1,"sanity and negative control")
    print("n",n,"m ceiling",m,"gap cell",x,y,"upper cost units 10^-15",
          "vertex",ceiling(d),"edge",ceiling(b),"total",ceiling(n*d+m*b))
    if n*d+m*b>=1:
        raise SystemExit("rejected: target exceeds strict budget")
    print("accepted:",n)


if __name__=="__main__":
    main()
