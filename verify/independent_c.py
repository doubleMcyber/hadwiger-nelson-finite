"""Independent recomputation for Theorem C (proof.md §§9-12). It reads only the two
profile lists from verify_vertex.py, without importing it. Run in this directory."""
from ast import Assign, literal_eval, parse
from bisect import bisect_right
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate
from math import isqrt, prod
from pathlib import Path

N, B = 10**6, 10**12
PI = F(314159,100000)
M, P, U = 2083510000, 2920000000, 387860000000  # scaled by B
grid = [*range(0,10000,1000), *range(10000,30000,500),
        *range(30000,140000,2000), 140000,160000,200000,300000,N]


def check_bounds():
    def atan_lo(n):
        return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(10))
    assert 4*(atan_lo(2)+atan_lo(3)) > PI
    for X in (1845600,1846150):
        w = X-N
        assert 4*w*w < 3*B and w*w+534000**2>B
        assert 4*(X-977000)**2>3*B and 977000**2*16>15*B
        assert leg(437500)+leg(312500)>X*N
        assert X*N-leg(312500) < 900000*N
    x,k,c,a,p,m=F(1846150,N), F(41,100), F(269,1000), F(946,1000), F(P,B), F(M,B)
    h=F(9,100)
    assert x*x+F(9,16)>4*(1-h*h/2+h**4/24)**2
    assert (m+x+2*p+3*k/4)**2>=4*(1+k*k)
    assert (1+k*k)*(1-h*h/12)**2>=(4*c)**2
    assert m<c*h*h and m+p<k*F(13,1000)
    assert h/2/(1-h*h/8)<F(46,1000)
    assert 16*1855**2>55*N and 750000-13000-1855*46>650000
    assert 325**2+946**2>N and a*k==F(U,B) and a*k*F(11,100)>m+p
    assert F(257077,100000)**2*c>=F(16,9)
    assert F(59645,10**6)**2>=F(115,1000)**2*c


def leg(t):
    return isqrt(B**2-(t*N)**2)


def upward(n,d):
    return (n+d-1)//d


def axis(X,p,table,rows):
    assert len(table)==51 and table[50]==5000 and min(table)>=0 and max(table)<=10000
    assert max(abs(a-b) for a,b in zip(table,table[1:]))<=1500
    ts=list(range(0,250001,125))
    def radius(t):
        i,j=divmod(min(t,250000-t),2500)
        y=table[i]*2500+(table[i+1]-table[i])*j if i<50 else 12500000
        if t>125000:
            y=25000000-y
        a=1+leg(500000-t)
        return a+upward(y*(X*N-a-leg(250000+t)),25000000)
    eps=156250
    bend=100*p//41
    depth=sorted(set(range(0,40001,250))|{bend})
    r={t:radius(t) for t in ts}
    assert max(r.values())+eps<977000*N
    def path(seq,k):
        return [(t,k) for t in seq]
    sectors=[path(ts[:1001],1),path(ts[1000:],1)+path(ts[-2::-1],2)]
    if rows==3:
        sectors.append(path(ts,3))
    lines=[[0,0] for _ in grid]
    maxwidth=0
    peakends=[]
    for lo,d,hi in zip([0]+depth+[250000],depth+[250000],depth[1:]+[40000,250000]):
        shift=eps-410000*max(0,bend-d)
        for vertices in sectors:
            def height(t,k):
                if k==3:
                    return r[t]+leg(250000+t+d)+1-X*N+shift
                return r[t]-leg((500000-t if k==1 else t)-d)+shift
            z=[height(*v) for v in vertices]
            if d in (40000,250000):
                peakends.append(max(z))
                assert max(z)<=0
            if d==250000:
                continue
            peak=z.index(max(z))
            envelope=list(accumulate(z[:peak],max))+list(accumulate(z[peak:][::-1],max))[::-1]
            # Assign the same half-panel weight to both ends, including
            # the shared node of the two arcs in the second sector.
            grouped={}
            for i,((t,k),(s,j)) in enumerate(zip(vertices,vertices[1:])):
                if j==3:
                    b=250000+s+hi
                elif j==1:
                    b=500000-t-lo
                else:
                    b=max(40000,t)
                wt=upward(125*N*B,2*leg(b))
                for v in envelope[i:i+2]:
                    v=max(v,0)
                    grouped[v]=grouped.get(v,0)+wt
            span=sum(grouped.values())
            maxwidth=max(maxwidth,span)
            assert span<B
            amounts=sorted(grouped,reverse=True)
            cuts=list(accumulate((grouped[a] for a in amounts),initial=0))
            areas=list(accumulate((a*grouped[a] for a in amounts),initial=0))
            amounts.append(0)
            for g,line in zip(grid,lines):
                ix=bisect_right(cuts,g*N)-1
                slope=amounts[ix]
                line[0]+=(hi-lo)*(areas[ix]-cuts[ix]*slope)
                line[1]+=(hi-lo)*slope
    assert lines[-1][1]==0
    print('axis',X,'seam up',max(r.values())+eps,'max span',maxwidth,
          'depth endpoint up',max(peakends),'in units 1e-12')
    def bound(g):
        return F(4*min(a+b*N*g for a,b in lines),X*B**2)/PI
    assert bound(N)==F(4*lines[-1][0],X*B**2)/PI
    return bound


def moment(h,t,j):
    # Integrate using y=10^12 nu v. Each coordinate measure has an atom
    # at zero of mass min(ymax,P), and density 1 on (0,ymax-P).
    l,r=h*(U//N),t*(U//N)
    a,b=min(l,P),min(r,P)
    l,r=l-a,r-b
    def term(n,i,w):
        if n<=0:
            return 0
        factor=B if j==2 else isqrt(n*B**2)+(w>0)
        return w*n**(j//2+i)*factor
    total=term(M,0,(j+2)*(j+4)*a*b)
    for width,mass in ((l,b),(r,a)):
        w=2*(j+4)*mass
        total+=term(M,1,w)+term(M-width,1,-w)
    for off,coef in ((0,4),(l,-4),(r,-4),(l+r,4)):
        total+=term(M-off,2,coef)
    return F(total,(j+2)*(j+4)*B*N**j*U**2)


moment = lru_cache(None)(moment)


def center(x,y):
    y=min(y,110000)
    if x==0:
        assert y*U//N<P
        cap=F(11,100)
        x=y
    else:
        cap=min(F(11,100), F(2*y,N)*moment(y,110000,2)/moment(x,x,2)-F(x*x,110000*N))
    assert F(x,N)<=cap
    mass=(2570770*moment(y,y,3)+500000*cap*moment(y,y,2)+59645*cap**2*moment(y,y,1))
    return 4*F(946000,1846150)**2*mass/(x*PI)


def max_edges(n):
    j=2110
    four=lambda t:prod(range(t-3,t+1))
    a=18*four(j)
    b=9*n*(four(j)-24*j*(j-1)*(n-2)*(n-3))
    c=9*n*n*(n-1)*four(j)+1064*n*(j-2)*four(n)
    m=(b+isqrt(b*b+4*a*c))//(2*a)
    assert b<0 and a*m*m<=b*m+c and a*(m+1)**2>b*(m+1)+c
    return m


def ceil15(f):
    n=upward(f.numerator*10**15,f.denominator)
    assert n-1<f*10**15<=n
    return n


def main():
    assert __debug__
    check_bounds()
    source=parse(Path('verify_vertex.py').read_text())
    profiles={n.targets[0].id:literal_eval(n.value) for n in source.body if isinstance(n,Assign)
              and getattr(n.targets[0],'id','') in ('C_PROFILE','T_PROFILE')}
    test_t=axis(1845600,2750,profiles['T_PROFILE'],3)
    test_c=axis(1846150,2920,profiles['C_PROFILE'],2)
    def mix(t,c):
        return (129*t+371*c)/500
    def q(X,p):
        return F(400*p*p,41*X*N)
    vertex=mix(q(1845600,2750),q(1846150,2920))
    cells=[*range(0,24000,5),*range(24000,110001,25),N]
    edge,x,y=max((mix(test_t(y),test_c(y)+center(x,y)),x,y) for x,y in zip(cells,cells[1:]))
    print('cells',len(cells)-1,'peak',x,y,'rounded vertex',ceil15(vertex),'edge',ceil15(edge))
    assert (ceil15(vertex),ceil15(edge),x,y)==(43747179845,1283774822,19240,19245)
    for n in (10824,10825):
        m=max_edges(n)
        cost=n*vertex+m*edge
        rounded=n*ceil15(vertex)+m*ceil15(edge)
        print('n',n,'max m',m,'total up',ceil15(cost),'using rounded inputs',rounded)
        assert (cost<1)==(rounded<10**15)==(n==10824)


if __name__=='__main__':
    main()
