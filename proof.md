# Six colours by choosing sides after placement

Marlon Moenius, Stanford University. Version of 17 December 2026.

This note proves Theorems A, B and C below. Theorem B improves the edge bound of Theorem A by a second count, and Theorem C passes from edges to vertices. Every finite inequality used in the proofs is verified in exact integer and rational arithmetic by a script in the directory verify/, named in the relevant section; run `sh verify/verify_all.sh` to replay all of them. The arguments do not use any lower bound for the chromatic number of the plane. References are listed at the end.

## Statement

**Theorem A.** Every finite simple graph on distinct points in the plane, with unit lengths on all edges, having at most 262,370 edges admits a proper six-colouring. The graph need not contain all unit pairs.

The comparison is 245,510 edges in [1], Theorem 2. We use their offset columns but choose the side separately at each vertex in a middle strip. There is no imported numerical estimate or special wave profile in the proof of Theorem A.

### 1. The choices are independent

**1.1. Setup.** Take column width \(X=1.848\), \(w=X-1\) and height \(H_0=1/2\). Column \(i\) has local coordinates
\[
 u=x-iX,\qquad t=y-3i/4\pmod {H_0},\qquad 0<u<X,\quad 0<t<H_0.
\]
In taking floors below use the unreduced height. At a point in this column the two candidate labels are
\[
 L_{\lfloor 2(y-3i/4)\rfloor},\qquad
 R_{\lfloor 2(y-3i/4+1/4)\rfloor},
\]
with subscripts modulo three. Use only \(L\) for \(0<u<w\), only \(R\) for \(1<u<X\), and allow either for \(w<u<1\). Randomly rotate the graph uniformly and translate it uniformly modulo the periods \((X,3/4),(0,3/2)\). Any finite family of seams or limiting equalities used here can be discarded when it has probability zero. A translation by \((0,H_0)\) merely permutes labels, so each vertex has uniform local coordinates in \((0,X)\times(0,H_0)\), independently of the rotation. Different vertices need not have independent coordinates.

**1.2. All possible conflicts join a choice to a fixed point.** Two occurrences of the same \(L\) lie at offsets in \((0,1)\). In one column their vertical separation, if at most one, must be below \(1/2\) since congruent rows with different indices are separated by more than one. Unit length then requires horizontal separation \(>\sqrt3/2>w\). The smaller offset is below \(1-\sqrt3/2<w\) and the larger is above \(w\). For consecutive columns the vertical separation is \(>1/4\), since equal rows are staggered by \(3/4\) modulo \(3/2\). The left offset must exceed the right by at least \(X-\sqrt{15}/4>w\), with the same consequence. More distant columns are impossible. The same reasoning in the reversed horizontal coordinate works for \(R\). Thus no choices interact with one another. A vertex fails if it lies in the middle and both labels conflict with fixed neighbours. Zero failing vertices suffices.

**1.3. Angular arcs.** Work first with \(0<t<1/4\), and translate so the column is \(i=0\) with unreduced height \(t\). Put
\[
 A=\arcsin(1/2-t),\quad B=\arcsin(1/4+t),\quad
 a=\cos A,\quad b=\cos B,\quad B'=\arcsin(1/4-t),
\]
\[
 v=X-u,\quad \alpha=\arccos u,\quad\beta=\arccos v.
\]
At column zero both candidate subscripts equal zero. A leftward ray at angle \(\theta\ge0\) above or below the horizontal hits the left fixed zone in this column when \(\theta>\alpha\), provided the vertical displacement lies in the required row. If \(\theta<\alpha\) it reaches the adjacent column's right zone. There are analogous comparisons at the right axis using \(\beta\). Only the small angles meeting the row and horizontal tests can matter, by 1.2. Here is the full list. A reversed interval is empty.

|candidate blocked|left up|left down|right down|right up|
|---|---|---|---|---|
|\(L\)|\((\alpha,A)\)|\((\alpha,\arcsin t)\)|\((B,\beta)\)|\((\arcsin(3/4-t),\beta)\)|
|\(R\)|\((A,\alpha)\)|\((\arcsin(1/2+t),\alpha)\)|\((\beta,B)\)|\((\beta,B')\)|

**1.4. Verification of the table.** At the left axis the \(L\)-row has height range \((0,1/2)\). The \(R\)-rows in the preceding column have ranges \((1/2,1)\) and \((-1,-1/2)\). At the right axis the \(R\)-row has range \((-1/4,1/4)\), and the \(L\)-rows in the next column have ranges \((-3/4,-1/4)\) and \((3/4,5/4)\). Other rows are too far away. For rays crossing an axis, the sine is at most \(\sqrt{1-w^2}<0.531\), so the further end of the relevant neighbouring row never cuts the stated interval. For same-column contacts the offset of the target is within \(1-\sqrt3/2\) of the appropriate axis. Reflection about \(t=1/4\), with the corresponding permutations of row labels, handles the other half of the height. All estimates below depend on the multiset of cyclic angular gaps, which reflection preserves.

**1.5. The mismatch.** For a failure it is necessary that \(u\) lie strictly between \(a\) and \(X-b\). Indeed \(u\le\min(a,X-b)\) leaves \(L\) available since \(A\ge\arcsin t\) and \(B\le\arcsin(3/4-t)\). Similarly \(u\ge\max(a,X-b)\) leaves \(R\) available. In the intervening interval there is always at least one nonempty ray interval for each label. Thus no fixed measurable seam or even arbitrary selection of just these two labels with these fixed zones can remove all contacts in the plane with axes and rows as in 1.1. This obstruction also holds for nearby \(X\) satisfying the strict margins used in 1.2 and 1.4, since \(a+b\) is not constant.

**1.6. Two cases.** Denote by \(S=a+b\). It is symmetric about \(t=1/8\), strictly concave, and increasing on \((0,1/8)\). Its value at \(1/16\) exceeds \(X\).

* If \(S>X\), then \(X-b<u<a\). The only relevant arcs are left up blocking \(R\) and right down blocking \(L\), with widths \(\alpha-A,\beta-B\). Indeed \(u,v\ge X-\sqrt{15}/4>\sqrt3/2\) throughout the mismatch. Both angles are then below \(\pi/6\), which eliminates the two extra crossing arcs.
* If \(S<X\), then \(a<u<X-b\). On \(t<1/8\) we have \(t<1/16\), \(u<X-\sqrt{1-(5/16)^2}<0.90\). Thus \(L\) is blocked only by the left up arc of width \(f=A-\alpha\). The other label is blocked by right down or right up arcs of widths \(g=B-\beta\) and \(g'=(B'-\beta)_+\), respectively. The other end \(t>1/8\) gives the same width estimates with the roles exchanged. This follows also by \(t\mapsto 1/4-t,\ u\mapsto X-u\) in the table, interchanging \(L,R\).

### 2. A joint-hit estimate for the centre

**2.1. Measure to be bounded.** Fix a vertex and its nonempty set of directions on the angular circle. No directions repeat since neighbours are distinct unit points. Use Lebesgue measure in radians for the rotation \(\phi\), with total mass \(2\pi\). We bound
\[
 \int_0^{1/4}\int_w^1\int_0^{2\pi} {\bf1}_{\rm failure}\,d\phi\,du\,dt
\]
by a sum over cyclic gaps. For an isolated vertex the integral is zero. Write \(\ell_i\) for the gap from point \(i\) to the next in increasing angular order, cyclically. Put \(x_+=\max(x,0)\).

**2.2. First hits.** In the central case \(S>X\) the arcs run clockwise from directions \(\pi-A\) and \(-B\). If both are hit, take the first point in each, say \(i,j\), with nonnegative offsets \(s,z\) along the arcs. Consequently \(s<\ell_i,\ z<\ell_j\). At fixed \(t,\phi\) the available horizontal length is
\[
 [\cos(A+s)+\cos(B+z)-X]_+.
\]
This uses \(u<\cos(A+s)\) and \(u>X-\cos(B+z)\). On the event, \(A+s,B+z<\pi/6\). If \(\theta_i,\theta_j\) are the original directions and \(D\) is the representative in \([-\pi,\pi)\) of \(\pi-\theta_i+\theta_j\), then
\[
 D=A-B+s-z.
\]
There is no multiplicity in changing \((t,\phi)\) to \((s,z)\) for this pair. The difference \(A-B\) is strictly decreasing and \(\phi\) is determined modulo \(2\pi\). The absolute inverse Jacobian is \(ab/(a+b)\le S/4\le\sqrt{55}/16<J=0.46352\).

**2.3. A quadratic majorant.** On the event just specified we claim
\[
  \cos(A+s)+\cos(B+z)-X
  \le M-cD^2-\nu(s+z),
  \qquad M=0.00605,\quad c=0.261,\quad \nu=3/8.
\]
Write \(p=A-B,\ R(q)=2\cos(q/2),\ m(q)=\arcsin(3/(4R(q)))\). Then \((A+B)/2=m(p)\). Both \(|p|,|D|<0.18\), since the vector sum of the two unit vectors at angles \(A,B\), or \(A+s,B+z\), has horizontal component above \(X\) and vertical component at least \(3/4\). Its norm exceeds \(\sqrt{X^2+9/16}>2\cos(0.09)\).

**2.4. Proof of 2.3.** On this range
\[
 m'(q)=\tfrac12\tan(m(q))\tan(q/2),\qquad |m'(q)|\le 0.104 |q|<0.02.
\]
Indeed \(\tan m(q)=(3/4)/\sqrt{4\cos^2(q/2)-9/16}<0.407\) and \(|\tan(q/2)|\le |q|/(2\cos(0.09))\). The derivative is increasing by this formula and evenness of \(m\). Write \(r=s+z\) and \(d=m(p)+r/2-m(D)\). Thus \(d\ge0.48r\), and by convexity \(d\ge r/2-0.104|D|r\).
Since \(R(D)\cos(m(D)+d)>X\), the second derivative of \(R(D)\cos\) is at most \(-X\) on the intervening angle interval. Its initial first derivative is \(-3/4\). Therefore
\[
 R(D)\cos(m(D)+d)
 \le \sqrt{4\cos^2(D/2)-9/16}
       -3r/8+0.078|D|r-0.21r^2.
\]
Use \(2-2\cos D\ge (1-0.18^2/12)D^2\) and concavity of square root. The radical is at most \(\sqrt{55}/4-0.2688D^2\). Completing the square bounds the last two terms by \(0.078^2D^2/0.84\). This proves 2.3 with room to spare.

**2.5. Two gaps become one.** Put \(H=M/\nu,\ h_i=\min(\ell_i,H)\) and
\[
 F_{hk}(D)=\int_0^h\int_0^k [M-cD^2-\nu(s+z)]_+\,dz\,ds .
\]
The integrand in the upper bound vanishes beyond either cap. By 2.2–2.4 the central contribution is at most \(J\sum_{i,j} F_{h_i h_j}(D_{ij})\), using the circular difference in 2.2. The diagonal terms are zero. For \(h,k>0\)
\[
 2F_{hk}/(hk)\le F_{hh}/h^2+F_{kk}/k^2.
\]
To see this, scale the integrations to \([0,1]^2\). For fixed \(x,y\) the function \([M-cD^2-\nu(ux+vy)]_+\) has nonnegative mixed rectangle differences in \(u,v\), by convexity of the positive part. Compare \((h,h),(k,k)\) with \((h,k),(k,h)\) and integrate. Since the kernel is even, it suffices to bound
\[
 J\sum_i \frac1{h_i}\sum_j h_j F_{h_i h_i}(D_{ij}).
\]

**2.6. Circular quadrature.** For any \(0\le K\le M\), the function \(f(q)=[K-cq^2]_+\) on \([-\pi,\pi)\) extends periodically and continuously. The points \(D_{ij}\) for fixed \(i\) have disjoint forward arcs of lengths \(h_j\). Complete these to a partition with further pieces of length at most \(H\), increasing the sum because \(f\ge0\). For each piece \([a,b]\) the excess of the left-endpoint rectangle over the integral equals \(\int_a^b(b-q)(-f'(q))\,dq\). Let \(r(q)=b-q\) on the piece. For any interval \(I\),
\[
 \int_I (r-H/2)\le H^2/8.
\]
Complete pieces have nonpositive integral, a terminal subinterval of a piece also has nonpositive integral, and a starting part contributes at most the positive triangle of area \(H^2/8\). A subinterval within one piece satisfies the same bound. Drop the negative part of \(-f'\). Its positive part \(2cq\) on \((0,\sqrt{K/c})\) has interval superlevel sets and maximum \(2\sqrt{cK}\). Integration over the levels gives
\[
 \sum_j h_j f(D_{ij})
 \le \frac{4K^{3/2}}{3\sqrt c}+\frac H2 K+\frac{H^2\sqrt c}{4}\sqrt K .
\]

**2.7. Central contribution per gap.** Integrate 2.6 for \(K=[M-\nu(s+z)]_+\) over \([0,h]^2\), \(h=\min(\ell,H)\). The resulting bound per actual gap \(\ell\) is
\[
 C(\ell)=\frac Jh\left(2.611 I_{3/2}(h)+\frac H2 I_1(h)+\frac{0.511 H^2}4 I_{1/2}(h)\right),
\quad
 I_p(h)=\frac{M^{p+2}-2(M-\nu h)_+^{p+2}+(M-2\nu h)_+^{p+2}}
 {\nu^2(p+1)(p+2)}.
\]
The expression for \(I_p\) is direct double integration of \(K^p\), so \(I_p\) is nondecreasing.

### 3. The two outer strips

**3.1. Duplicate hits.** Suppose \(S<X\) and \(0<t<1/8\) as in 1.6. For a single arc of width \(f\), the rotations giving at least one hit have total length \(\sum_i\min(\ell_i,f)\), by splitting the circle at the star directions. The event of simultaneous hits is contained in the hit event of the single arc and in the union of the other two hit events. If \(f\le g+g'\) apply the first bound. Otherwise sum the bounds for the other two arcs. In either case an upper bound per gap is
\[
 \min(\ell,f,g)+\min(f,g+g')-\min(f,g).
\]
For example, in the second case this is \(\min(\ell,g)+g'\), which covers both arcs.

**3.2. Integrate over the horizontal coordinate.** Use \(\int_0^\ell {\bf1}_{s<\min(f,g)}ds\) for the first term. At level \(s\) one needs \(u>\cos(A-s)\) and \(u<X-\cos(B-s)\). The available length equals \([X-S\cos s-(3/4)\sin s]_+\) for \(0\le s\le 0.05\). Here \(A,B>0.05\), and \(f<0.05\) because
\[
 \cos(A-0.05)-a
 \ge (7/16)\sin(0.05)-(1-\cos(0.05))>X-S .
\]
For \(\min(f,g+g')\), note \(g'=[g-(B-B')]_+\) and \(B-B'\ge2t\). If \(g+g'>s\) then \(g>s-(s/2-t)_+\). Thus one may increase the horizontal length inside the positive part by at most \((1/4+t)(s/2-t)_+\), using the derivative of cosine on the intervening interval.

**3.3. Majorants.** Write \(P=X-S-0.75s+s^2\). For \(0\le s\le0.05\), the quantity \(X-S\cos s-(3/4)\sin s\) is at most \(P\), by the standard quadratic and cubic Taylor bounds. All lengths vanish once \(s\ge0.024\), since even
\[
 0.01374-0.75s+s^2+0.275s/2<0
 \qquad (0.024\le s\le0.05).
\]
Here \(X-S\le X-\sqrt3/2-\sqrt{15}/4<0.01374\), and the extra term can occur only if \(t<s/2\). Hence on the remaining range it suffices to use \(\Delta=0.262(s/2-t)_+\). The difference between the lengths for the second and third terms of 3.1 is at most \([P+\Delta]_+-[P]_+\), since this difference is nondecreasing both in \(P\) and in \(\Delta\). Extending by nonnegativity across the rest of \(0\le t\le1/16\) and counting the reflected end, the outer contribution per gap is bounded by
\[
 O(\ell)=2\int_0^{1/16}\int_0^{0.024}
 \left({\bf1}_{s<\ell}[P]_+ +[P+\Delta]_+-[P]_+\right)\,ds\,dt .
\]

### 4. Certificate and conclusion

**4.1. Uniform upper sums.** Use \(N=10^6\). For \(O\) use rectangles with step \(5/N\) in \(s\) and \(25/N\) in \(t\). On each rectangle use \(P\) at the lower left, rounding each of \(a,b\) down to a multiple of \(N^{-2}\). This is an upper bound since \(S\) is increasing there and \(-0.75s+s^2\) is decreasing. Use \(\Delta\) at the right edge in \(s\) and left edge in \(t\). The same value of \(P\) must enter both positive parts in the difference. The integer sums in verify_edge.py use prefix sums and binary search on increasing values of the rounded \(S\) and \(S+0.262t\), with the second sum confined to \(2t<s_{\rm right}\). Each positive part is evaluated in units \(N^{-2}\) and area in units \(N^{-2}\).

**4.2. All gap sizes.** Both bounds are constant for \(\ell\ge0.024\). For each gap interval \((l,r]\) of width \(5/N\), use \(O(r)\). For \(C\), bound each numerator moment from above at \(\min(r,H)\) and the denominator from below at \(\min(l,H)\). In the interval touching zero use \(I_p(h)/h\le h M^p\le rM^p\). Radicals are bracketed by integer square roots at mesh \(10^{-18}\), using the lower bracket for a term with negative coefficient. These estimates are upper bounds on an entire continuum, including stars with one direction or arbitrarily short gaps.

**4.3. Normalization.** The chance the given vertex fails is bounded by \(2\sum_i(C(\ell_i)+O(\ell_i))/(2\pi X H_0)\) by 2.1 and reflection. The sum of the degrees is twice the edge count \(m\). Thus the expected number of failing vertices is at most
\[
 m\frac4{\pi X}\sup_\ell(C(\ell)+O(\ell)).
\]
No independence between different vertices was assumed. If this bound is strictly below one, some placement has no failing vertex and 1.2 gives the colouring.

**4.4. Arithmetic.** This is checked by `python3 -B verify_edge.py --edges 262370`. The coefficient in 4.3 is bounded above, after rounding upward to units of \(10^{-15}\), by \(3811401426\cdot10^{-15}\). The largest upper-sum cell is \(11080/N<\ell\le11085/N\). The checker uses \(3.14159<\pi\) verified by the alternating arctangent series in Machin's identity. It verifies the strict product comparison, independently of the rounded display.

**4.5. Negative control.** The command `python3 -B verify_edge.py --edges 262371` exits with status 1, the bound being insufficient. The checker also tests the first rejected integer and 300,000 internally. A rejected budget does not describe a graph.

**4.6. Result.** Combining 1–4 gives Theorem A. It is a statement about finite graphs. The nonzero coefficient still precludes a compactness argument for all finite graphs.

## Two different ways to count a failed placement

**Theorem B.** Every finite simple graph on distinct points in the plane with all edges of unit length and at most **330,103 edges** has a proper six-colouring.

**5.1. Strategy.** Measure cyclic gaps between consecutive directions incident to each vertex in radians. A vertex of degree one has a single gap \(2\pi\). Isolates contribute nothing. For any function \(g\) of one gap, set \(T(g)=\frac12\sum_v\sum_{i\text{ at }v} g(\ell_i)\). Thus \(T(1)=m\). We exhibit two nonnegative functions \(U,V\) such that
\[
  \text{no six-colouring}\quad\Longrightarrow\quad T(U)\ge1,\qquad T(V)\ge1.
\]
The two inequalities may use different placements. In \(U\) we count touched fixed vertices beside an axis. In \(V\) we count middle vertices where neither choice is available. Short gaps cost little at the axis. Long gaps make simultaneous hits less likely at the middle. The final bound uses their weighted sum.

### 6. Flexible middle count with local caps

**6.1. Constants.** Use the construction of §§1–4 with
\[
 X=1.8461,\quad M=0.00795,\quad H=0.141,\qquad
 w=X-1,\quad \nu=3/8,\quad J=0.46352,\quad c=0.261 .
\]
Here \(H\) caps each actual gap from above, \(h_i=\min(\ell_i,H)\). This is allowed because \(H\ge M/\nu\). The numerical inequalities in 1.2–1.6 hold with the following checks. The bound on the sine in 1.4 is now 0.534, below \(3/4\). We have \(w<\sqrt3/2,\ X-\sqrt{15}/4>\sqrt3/2,\ X-\sqrt{1-(5/16)^2}<0.90\). The cutoff \(S(1/16)>X\) still holds. The radical and angle comparisons in 2.3 and 2.4 are checked again with this \(X,M\), including \(X(0.48)^2/2>0.21\). In §3 the same outer estimates hold, since the upper bound on \(X-S\) only decreases. We use \(O\) from 3.3 evaluated at the new \(X\).

**6.2. Row cap.** For \(0<h\le H\), put \(z=\nu h/M\) and
\[
 R(h)=\frac{1-(1-z)_+^3}{1-2(1-z)_+^3+(1-2z)_+^3},\qquad
 L(h)=\min\{H,\,2hR(h)-h^2/H\}.
\]
We have \(R\ge1,\ h\le L(h)\le H\). For any \(D\), \(F_{h,\infty}(D)\le R(h) F_{hh}(D)\), where \(F\) is given by 2.5 with 6.1. Indeed for positive \(K=M-cD^2\), direct double integration gives this ratio with \(\nu h/K\) in place of \(z\), and both kernels vanish when \(K\le0\). The ratio is nonincreasing in its argument. On \((0,1/2]\) it equals \(1/(2z)+z/(6(1-z))\), with negative derivative. On \([1/2,1]\) it is \((1-b)/(1-2b)\) with \(b=(1-z)^3\) decreasing. Thereafter it is 1.

**6.3. Assign charges between two directions.** For every \(0<h,k\le H\),
\[
 2F_{hk}(D)\ \le\
 \frac{F_{hh}(D)}h\min(k,L(h))+\frac{F_{kk}(D)}k\min(h,L(k)).
\]
Take \(h\le k\). If \(k\le L(h)\), this is 2.5. Otherwise the first term is \((2R(h)-h/H)F_{hh}\), and the second is at least \(hF_{hh}/H\) by monotonicity in the square size. Apply 6.2. Interchanging the ordered pairs in the sum uses evenness as in 2.5. At direction \(i\) the quadrature lengths of the other directions can therefore be capped at \(L(h_i)\), while the denominator is still \(h_i\).

**6.4. Sharper one-sided quadrature.** For \(f(q)=[K-cq^2]_+\) as in 2.6, a partition with lengths \(d_j\le L\le H\) and left endpoints \(q_j\) satisfies
\[
 \sum_j d_j f(q_j)
 \le \frac{4K^{3/2}}{3\sqrt c}+\frac L2 K+0.115 L^2\sqrt{cK}.
\]
We can complete disjoint forward arcs to a partition as in 2.6. For \(K>0\) the support radius is \(\sigma=\sqrt{K/c}<0.18\). Cut the circle at \(-\pi\) in the zero part. Splitting at the peak cannot decrease the sum. On the increasing side the integral bounds the sum. On the decreasing side scale lengths by \(\sigma\) and values by \(K\), and set \(l=L/\sigma\). The function is now \(1-x^2\) on \(0\le x\le1\), then zero. It suffices to bound the sum there by \(2/3+l/2+0.115l^2\).

**6.5. Ordering the intervals.** Extend the last interval starting before 1 to length \(l\), discarding all subsequent terms. At start \(x\), consecutive lengths \(a,b\) with \(a+b\le l\) can be merged. When \(a+b>l\), replace by \(a'=a+b-l,\ b'=l\). Indeed the loss from using the second left value instead of the first is \(ab(2x+a)\). We have \(a'\le a\) and \(a'b'\le ab\). These changes move a surviving interior node only to the left. Working backwards, this leaves a first length \(0\le r\le l\) and \(n\ge1\) full lengths \(l\), with \(r+nl\ge1\). A first length zero is allowed.

**6.6. Maximizing the sum.** Write \(x=nl\). The sum equals
\[
 P=r+x\left(1-(r+(n-1)l/2)^2-(n^2-1)l^2/12\right).
\]
As a polynomial its maximum in \(r\) is attained at \(r_*=(1-x^2+xl)/(2x)\). Completing the square gives
\[
 (P-2/3-l/2)/l^2\le x/12-(x-1)^3(x+3)/(12xl^2).
\]
If \(x<1\) and \(r_*\le l\), use \(1-x^2\le xl\) to bound the right side by \(x/(3(x+1)^2)\le1/12\). If \(x<1\) and \(r_*>l\), evaluate the polynomial instead at \(r=l\), which increases it. This is algebraically the value at \(r=0,\ n'=n+1\), with \(n'l\ge1\). For \(x\ge1\) use \(l\le x\) to get \((6x^2-8x+3)/(12x^3)\). Its maximum is at \(y=(8+\sqrt{10})/6\) by differentiation. The comparison with \(0.115\) reduces to \(69y^3-300y^2+400y-150=24-77y/6>0\), since \(y<144/77\). Rescaling proves 6.4.

**6.7. Integrated bound.** Applying 6.4 to 6.3 and using 2.7 and §3 gives
\[
 C_*(\ell)=\frac{J}{h}\left(2.611 I_{3/2}(h)+\frac{L(h)}{2}I_1(h)
      +0.058765 L(h)^2 I_{1/2}(h)\right),\qquad
 V(\ell)=\frac4{\pi X}\left(C_*(\ell)+O(\ell)\right),
\]
where \(h=\min(\ell,H)\) and \(0.058765=0.115\cdot0.511\). This uses the new \(M\) in the moments. As in 4.3 the expected failure count is at most \(T(V)\). In particular a graph with no proper six-colouring has \(T(V)\ge1\).

### 7. Counting at the axes

**7.1. A fixed seam.** For this count alone take \(X_A=1.8468\) in place of \(X\) in §1. At height \(0\le t\le1/4\), define
\[
 c_0(v)=\sqrt{1-v^2},\quad
 \rho(t)=\frac{1/2-t+6[(0.01-t)_+-(t-0.24)_+]}{3/4},
 \qquad r(t)=a+\rho(t)(X_A-a-b).
\]
Here \(a=c_0(1/2-t),\ b=c_0(1/4+t)\) as before. Extend by \(r(1/2-t)=r(t)\) and period \(1/2\). Since \(\rho(1/4-t)=1-\rho(t)\), \(r(t+1/4)=X_A-r(t)\). By the interval check in 8.1, \(r(t)<0.977\), so \(r(t)>0.8698>\sqrt3/2\). Use \(L\) where \(u<r(t)\), \(R\) otherwise, ignoring measure-zero boundaries. This respects the fixed zones in 1.1.

**7.2. Which vertex to count.** By 1.2 every monochromatic edge has exactly one fixed endpoint. Count that endpoint once even if it has several monochromatic edges. Consider the fixed vertex at offset \(z>0\) on the right of the axis \(x=0\), with \(y=1/2-d,\ 0<d<1/4\). Its colour is \(L_0\). This case suffices. Translation by a column period or by a half row period preserves coincidences of labels. Reflection \(y\mapsto1/2-y\) preserves the seam and permutes labels of each type (the column-dependent shifts of the subscript are multiples of three). Reflection \(x\mapsto-x\) sends column \(i\) to \(-i-1\), swaps the types and shifts local heights by \(1/4\) modulo \(1/2\). Indeed \(L_k\) becomes \(R_{k+2}\) and \(R_k\) becomes \(L_{k+1}\) modulo three. Reflections preserve the multiset of angular gaps.

**7.3. Three horizontal thresholds.** A monochromatic contact requires \(z<W\) for one of the following rows. The table parametrizes the direction by the signed vertical displacement \(y-y'\) to a neighbour at height \(y'\). A right contact has the neighbour to the right of the axis vertex. Each \(t\) ranges from 0 to \(1/4\).

|row|side|\(y'\)|\(y-y'\)|threshold \(W\)|
|---|---|---|---|---|
|1|right|\(t\)|\(1/2-t-d\)|\(r(t)-c_0(1/2-t-d)\)|
|2|right|\(1/2-t\)|\(t-d\)|\(r(t)-c_0(t-d)\)|
|3|left|\(3/4+t\)|\(-1/4-t-d\)|\(r(t)-X_A+c_0(1/4+t+d)\)|

**7.4. Exhaustion.** In the same column the neighbouring \(L_0\) must lie to the right in \((0,1/2)\) in height, giving the first two rows. In the column on the left the \(L_0\)-rows have heights in \((-3/4,-1/4)\) or \((3/4,5/4)\) near the vertex. Since the horizontal displacement exceeds \(X_A-r(t)>\sqrt3/2\), the vertical separation must be below \(1/2\). Only \((3/4,1)\) can contribute. The neighbour's offset in that column equals \(X_A+z-c_0(1/4+t+d)\). The other columns are excluded by 1.2. For every row, the absolute angular density as a function of \(t\) is \(1/c_0(y-y')\).

**7.5. Sectors.** Split the physical directions into three sectors, each traced monotonically. Use row 1 up to \(t=1/8\), then as a second sector the rest of row 1 followed by row 2 in reverse order. The threshold values agree at the join \(t=1/4\). Row 3 is the third sector. This splitting allows separate peaks. In every sector and for fixed \(d\), the integral over \(z\) of the indicator of a contact with the rotated star is bounded by the maximum of \(W_+\) over directions of the star in that sector, with empty maximum zero. For the union of sectors we may sum these maxima.

**7.6. Sector bound.** Suppose a nonnegative step function \(Z\) majorizes \(W_+\) on one sector and has interval superlevel sets in physical order. For a rotation the maximum of \(Z\) over the incident directions is the integral over its positive levels of the indicator of at least one hit at that level. For a level with angular superlevel length \(s\), those rotations have total length \(\sum_i\min(\ell_i,s)\) by 3.1. Bound the angular width of each panel \(j\) by \(w_j\) from above. For any \(\tau\ge0\), the integral over levels of \(\min(\ell_i,s)\) is bounded by
\[
  \ell_i\tau+\sum_j w_j (Z_j-\tau)_+ .
\]
Use the gap below \(\tau\), and the sum of the panel widths above \(\tau\). This is valid for arbitrarily small gaps.

### 8. Exact axis integration and combination

**8.1. Enclosing the geometry.** Let \(N=10^6,\ R_0=N^2,\ \delta_t=100/N,\ \delta_d=400/N\). The \(t\)-grid includes both bends of \(\rho\) and all sector endpoints. At each grid point bound \(r=(1-\rho)a-\rho b+\rho X_A\) from above using integer square roots rounded outwards on mesh \(1/R_0\). Here \(0\le\rho\le1\). On each panel \(|c_0''(v)|=(1-v^2)^{-3/2}<3.5\) for \(|v|\le3/4\), and this bound is 1.54 for \(|v|\le1/2\). Since \(|a'+b'|\le 1/\sqrt3-1/\sqrt{15}<0.32\) and \(|\rho'|\le28/3\), we have \(|r''|\le1.54+2(28/3)0.32<8\). Thus \(|W_{tt}|<16,\ |W_{dd}|<8\) for all three rows on their panels. A bound \(B\) on a second derivative gives a linear interpolation error at most \(B\delta^2/8\) on an interval of length \(\delta\), by comparison with a quadratic through the endpoints. The upper bound on \(r\) in 7.1 follows from the grid maximum plus \(2\delta_t^2\). At \(d=0.04,1/4\), the checker verifies strict nonpositivity of all rows even after adding \(2\delta_t^2+\delta_d^2\) to their nodal upper values. On \([0.04,1/4]\), rows 1 and 3 are nonincreasing in \(d\), and row 2 is convex, so the sector contributions vanish.

**8.2. Interpolation in depth.** At each node \(d_i\) between 0 and 0.04 take the larger of the two nodal upper values of \(W\) on each \(t\)-panel and add \(2\delta_t^2+\delta_d^2\). Take the positive part. In sector order replace each entry by the minimum of the running maximum from the left and the running maximum from the right. This majorizes the original entries, with interval superlevel sets. For depth between two nodes, \(W_+\) is bounded pointwise by the linear interpolation of these two step profiles by 8.1. The maximum over incident directions of the interpolated bound is at most the interpolation of the two maxima, **both evaluated for the actual intermediate depth**. To apply 7.6 to the profile of \(d_i\) at this depth, bound \(|y-y'|\) throughout either adjacent depth panel. Writing \(t\) for the lower panel endpoint, sufficient bounds for rows 1, 2 and 3 are
\[
 1/2-t-\max(d_i-\delta_d,0),\quad
 \max(t+\delta_t,0.04),\quad
 1/4+t+\delta_t+d_i+\delta_d .
\]
The checker rounds each resulting upper width \(\delta_t/c_0(\text{bound})\) upwards on mesh \(1/R_0\). Integrating the linear interpolation thus gives trapezoidal weights for the two nodal bounds without assuming any regularity of the actual maximizing direction.

**8.3. Supporting lines.** For each trial gap in the list called anchors in verify_blend.py, order the panels of each sector at each depth node by decreasing majorant value. Use as \(\tau\) in 7.6 the first height whose cumulative upper width exceeds the trial gap, or zero if there is none. This gives a valid affine upper bound for **every** actual gap \(\ell\). Sum the lines over sectors and integrate in depth as in 8.2. Take the minimum over the resulting lines, denoted by \(P_A(\ell)\). The lines are nondecreasing, and one is constant because its thresholds are zero. The units in the checker are \(R_0^{-1}\) for both heights and angular widths, with integer depth weights \(1,2,\ldots,2,1\) and common factor \(\delta_d/2\).

**8.4. Normalization.** There are two sides of the axis and two half rows by 7.2. The per-vertex bound is \(4\sum_i P_A(\ell_i)/(2\pi X_A H_0)\) with \(H_0=1/2\). Thus define \(U=8P_A/(\pi X_A)\). The expected number of fixed vertices touched by a monochromatic edge is at most \(T(U)\). If no proper six-colouring exists this number is always at least one, proving the first inequality in 5.1.

**8.5. Continuum check.** Use the upper bounds with \(\pi>3.14159\). The checker bounds \(0.439U+0.561V\) on intervals of width \(5/N\) up to \(0.024\), then \(25/N\) up to \(H\). For the tail \(\ell>H\), use constant \(V\) and the constant line for \(U\). The minimum at argument 1 equals that constant line since each full sector has total upper width less than 1 (see 8.8), and the other lines majorize the full sum there. For each finite interval use its right endpoint for \(P_A\) and \(O\), and the moments as in 4.2. If \(a_0,b_0\) are its capped ends, use \(\min(H,2b_0 R(a_0)-a_0^2/H)\) to bound the row cap, by 6.2. At zero use the global cap. The arithmetic in §§6–8 involves only integers, ratios and directed square roots.

**8.6. Budget.** The checker verify_blend.py bounds the coefficient by \(3029356760\cdot10^{-15}\) after upward rounding. The last accepted integer using the unrounded rational bound is 330,103. Thus `python3 -B verify_blend.py --edges 330103` accepts, and `--edges 330104` is rejected with exit status 1.

**8.7. Conclusion.** For \(m\le330103\) this gives \(T(0.439U+0.561V)<1\), contradicting 5.1 if there is no proper six-colouring. This proves Theorem B, with 8.8 for the width bound used in 8.5. Since the cost per edge is positive, the method gives no conclusion for all finite graphs at once.

**8.8. Full-sector widths.** The maximum full-sector width bound in 8.5, computed from the panel widths before any thresholding, is \(384422036907/10^{12}<1\), as printed by independent_b.py. In this argument the bound on the full width justifies the zero threshold at anchor 1. The reverse implication would be invalid in the presence of zero heights. The independent recomputation independent_b.py also brackets the integer cut at 330,103 versus 330,104.

## Adding corner deletions

**Theorem C.** Every plane unit-distance graph on at most **10,824 vertices** has a proper six-colouring. More generally a sufficient inequality in the vertex and edge counts is given in 12.4 below.

Compare 10,689 vertices in [1], Theorem 1. We retain their crossing-number input and allow blank triangles at the axes, with a new estimate for the simultaneous-hit test.

### 9. Two tests with blank corners

**9.1. Data.** In both tests use §1 with the following parameters and \(k=0.41\). The profiles \(\rho\) are specified by the two integer lists T_PROFILE and C_PROFILE at the start of verify_vertex.py, divided by \(10000\), at \(t=j/400,\ 0\le j\le50\). Interpolate linearly, reflect to \(1/4\) by \(\rho(1/4-t)=1-\rho(t)\), and form \(r=a+\rho(X-a-b)\) as in 7.1 with the same extension. The elementary margins in §1 hold with the sine bound 0.534 as in 6.1. The seam satisfies \(X-0.977<r<0.977\) by 11.1. In particular \(r>\sqrt3/2\).

|test|width \(X\)|corner base \(p\)|use of seam|
|---|---:|---:|---|
|T|1.8456|0.00275|everywhere|
|C|1.84615|0.00292|only at \(S<X\)|

**9.2. Exclude a vertex event first.** A fixed vertex is blank if its distance \(z\) from its axis is less than
\[
 \lambda(d)=(p-kd)_+,
\]
where \(d\) is the vertical distance to the nearer boundary of its half-height row, for its fixed type. Count every blank vertex. There are two sides of the axis and two ends of a half-height row, each contributing area \(p^2/(2k)\) per fundamental column and half row. Thus the expected count for \(n\) vertices is \(n q(X,p)\), with \(q=4p^2/(kX)\). We seek a placement with zero blanks. In all other counts below we can restrict to placements with **no blank vertices anywhere**. We do not use a conditional probability normalized by the measure of that event.

**9.3. Fixed-seam counts.** For T use the seam everywhere, and count each fixed vertex incident with a monochromatic edge once. For C do the same for edges whose middle endpoint has \(S<X\), extending \(S\) by reflection as for \(r\). Only such endpoints are assigned by the seam in C. In both cases §§7–8 apply after replacing \(W\) by \(W-\lambda(d)\), since the remaining horizontal range starts at \(\lambda(d)\). In C row 3 can be omitted, since \(r\le X-b\) at \(S<X\), and \(c_0(1/4+t+d)\le b\). For rows 1 and 2 take the upper bound over the whole sector, including \(S\ge X\). These choices respect all the symmetries in 7.2. Write \(U_T,U_C\) for the respective per-gap majorants normalized as in 8.4.

**9.4. Remaining choices.** In C assign each other middle vertex a free label if possible, counting a failure once when neither works. By 1.2 there are no conflicts between middle vertices. Thus if no six-colouring exists, in each test the sum of its blank count and its further counts (restricted as above) is at least one almost everywhere.

### 10. Two first hits with nonblank endpoints

**10.1. Depths as variables.** In the central case of C take the same first pair \(i,j\) as in 2.2, and put
\[
 U=A+s,\quad V=B+z',\quad d=\sin U-\sin A,\quad e=\sin V-\sin B,
 \quad x=\cos U+\cos V,\quad y=\sin U+\sin V=3/4+d+e,
 \quad D=U-V .
\]
Here \(z'\) denotes the second angular offset (called \(z\) in 2.2). The two fixed neighbours lie to the left of 0 and right of \(X\), respectively, at heights \(1/2+d\) and \(-1/4-e\). These are distances \(d,e<1/4\) from the nearer end of their own rows, since \(U,V<\pi/6\) and \(\sin A,\sin B>1/4\). Their horizontal distances from their axes are \(\cos U-u,\cos V-(X-u)\). Both must clear their blanks. The available width is therefore at most
\[
 [x-X-\lambda(d)-\lambda(e)]_+ .
\]
Even if other rays reach further past their cut boundaries, the first rays themselves must satisfy these tests. This uses 9.2.

**10.2. Change of variables.** At fixed \(i,j\), both \(U,V\) have derivative \(-1\) in rotation \(\phi\) and are independent of \(t\) within these arcs. The absolute determinant from \((t,\phi)\) to \((d,e)\) is \(x\). Inversion is unique modulo the rotation period, since \(D\) is fixed and \(y=2\cos(D/2)\sin((U+V)/2)\) determines the mean angle in \((0,\pi/6)\). Then \(d\) determines \(t\). On the positive range \(x>X\), so the inverse determinant is below \(1/X\).

**10.3. Support bound.** Put \(M=0.00208351,\ c=0.269,\ r_0=0.946,\ \nu=kr_0,\ H=0.11\). Since \(x^2+y^2=4\cos^2(D/2)>X^2+9/16\), we have \(|D|<0.18\). The scalar product bound gives
\[
 x+ky\le 2\sqrt{1+k^2}\cos(D/2),\qquad
 x-X-\lambda(d)-\lambda(e)\le M-cD^2-(kd-p)_+-(ke-p)_+ .
\]
Indeed \(2\sqrt{1+k^2}-3k/4-X-2p\le M\) and \(\sqrt{1+k^2}(1-0.09^2/12)/4\ge c\) by squaring. Use the upper cosine polynomial through degree four.

**10.4. Recovering gap caps.** Positivity gives \(|D|<0.09,\ d,e<0.013\), and \(x\le\sqrt{55}/4<1.855\). Since \(\sin U-\sin V=x\tan(D/2)\) and \(\tan(0.045)<0.046\) by bounding sine by its argument and cosine below by its quadratic,
\[
 \sin A=(3/4-d+e+x\tan(D/2))/2>0.325 .
\]
The same lower bound holds for \(\sin B\). Thus \(d\le r_0s,\ e\le r_0z'\) by concavity of sine. Substitute \(d=r_0 v,\ e=r_0 w\). These variables are bounded by the corresponding gaps. They can also be capped at \(H\) since \(\nu H>M+p\).

**10.5. Modified kernel.** For any gap \(\ell\) take \(h=\min(\ell,H)\) and let \(f(v)=(\nu v-p)_+\). We have reduced the central integral to the bound in 2.5 with \(J=r_0^2/X\) and
\[
 F_{hu}(D)=\int_0^h\int_0^u[M-cD^2-f(v)-f(w)]_+\,dw\,dv .
\]
The mixed rectangle argument applies since \(f\) is nondecreasing. The row argument 6.3 applies with
\(R(h)=F_{hH}(0)/F_{hh}(0)\) and \(L(h)=\min(H,2hR(h)-h^2/H)\), as follows.

**10.6. The worst ratio is at zero.** Let \(G_h(b)=\int_0^h(b-f(v))_+\,dv\). For \(b>0\), if \(h\le p/\nu\) it is \(hb\). Otherwise it is \((p/\nu)b+b^2/(2\nu)\) up to \(b=\nu h-p\), then its tangent line. The logarithm is concave on the positive axis, since the quadratic is a product of positive affine factors and the tangent joins with matching first derivative. For \(B'>B>0\) the ratio \(G_h(B'-f(w))/G_h(B-f(w))\) is nondecreasing in \(w\) wherever the denominator is positive. Any newly positive mass is at the far end. Equivalently, cross-multiplying the ratios at \(w_1\le h\le w_2\) gives the same inequality including zeros. Integrating over \([0,h]\times[h,H]\) shows that the ratio of tail mass to initial mass is largest at \(B'=M\), with \(B=M-cD^2\). This proves the required bound, also trivial for \(B\le0\).

**10.7. Moment formula.** Write \(I_\alpha(h,u)\) for the integral on \([0,h]\times[0,u]\) of \([M-f(v)-f(w)]_+^\alpha\). Set \(a_1=\min(h,p/\nu),\ a_2=\min(u,p/\nu),\ b_1=f(h),\ b_2=f(u)\), and \(Z_\beta(b)=(M-b)_+^\beta\). Splitting both variables at \(p/\nu\) and integrating gives
\[
 I_\alpha(h,u)=a_1 a_2 M^\alpha+
 \frac{(a_1+a_2)M^{\alpha+1}-a_1 Z_{\alpha+1}(b_2)-a_2 Z_{\alpha+1}(b_1)}{(\alpha+1)\nu}
 +\frac{M^{\alpha+2}-Z_{\alpha+2}(b_1)-Z_{\alpha+2}(b_2)+Z_{\alpha+2}(b_1+b_2)}
 {(\alpha+1)(\alpha+2)\nu^2}.
\]
By 6.3–6.6 the normalized central contribution per gap is bounded by
\[
 W_C(\ell)=\frac{4r_0^2}{\pi X^2 h}
 \left(2.57077 I_{3/2}(h,h)+\frac{L(h)}2 I_1(h,h)
 +0.059645 L(h)^2 I_{1/2}(h,h)\right).
\]
The coefficients round \(4/(3\sqrt c)\) and \(0.115\sqrt c\) upwards.

### 11. Arithmetic for the two tests

**11.1. Enclosure.** Use \(N=10^6,\ R_0=N^2\) as in §8. The time and depth steps are \(125/N,\ 250/N\), respectively. In the axis integral replace \(\lambda\) by the lower function \(k(\lfloor Np/k\rfloor/N-d)_+\) and include its bend as a depth node. All seam bends are time nodes. The checker verifies that the profiles stay in \([0,1]\) with slope at most 60 in absolute value. As in 8.1, \(|r''|\le1.54+2\cdot60\cdot0.32\). Hence \(|W_{tt}|<48,\ |W_{dd}|<8\) inside each panel. Add \((6\cdot125^2+250^2)/R_0\) to all upper heights before taking positive parts. This includes both interpolation errors. The seam range follows by checking the upper nodal values plus this allowance and applying reflection. Beyond depth 0.04 use 8.1 and the same endpoint checks.

**11.2. Linear sector profiles.** Apply the running maxima of 8.2 to the nodal heights in angular order for each sector separately, with just one node at the join between rows 1 and 2. Linearly interpolate the resulting heights in the parameter \(t\) on each panel. They still have interval superlevel sets, since the angular parametrization is monotone in sector order. Interpolate in depth as in 8.2. For each endpoint profile, evaluated at the actual depth, the excess above any fixed threshold is convex on each time panel, so the trapezoid of the two endpoint excesses bounds its integral in \(t\). Multiply by the upper angular density \(1/c_0(m)\) as in 8.2 using the two adjacent depth endpoints. The two halves of each width are independently rounded up in units of \(1/R_0\). The threshold method 8.3 now applies to these nodal weights. The depth integration uses the difference of the next and previous node depths divided by two, repeating the endpoint at either boundary. The checker tests the full upper sector lengths against 1. This gives \(U_T,U_C\) with the normalization of 8.4. The anchors only select valid affine upper bounds, so no optimality assertion about them is needed.

**11.3. Gap cells.** Use the same gap mesh as in 8.5 up to the new \(H\), then the constant tail. At ends \(a_0,b_0\) capped at \(H\), bound \(I_\alpha(h,h)/h\) by \(I_\alpha(b_0,b_0)/a_0\) and \(R(h)\) by \(I_1(b_0,H)/I_1(a_0,a_0)\) when \(a_0>0\). When zero use \(b_0M^\alpha\) and \(L\le H\). Otherwise use the last ratio bound times \(2b_0\) minus \(a_0^2/H\), capped at \(H\), as an upper bound on \(L\). Evaluate the nondecreasing axis majorants at the right endpoint. Integer square roots bracket all moment radicals at step \(10^{-18}\), and \(\pi>3.14159\) as in 4.4.

**11.4. Combination.** Weight T by \(0.258\), C by \(0.742\). Write \(q_*\) for the weighted average of the two \(q\)'s and \(b_*\) for the upper bound on \(0.258 U_T+0.742(U_C+W_C)\) over all cells. By 9.4, if no six-colouring exists, then \(1\le n q_*+m b_*\), using \(T(1)=m\) from 5.1.

### 12. From edges to vertices

**12.1. Crossing input.** We use [1], §5, Theorem 26 and Lemmas 27–29. The input for simple graphs with \(n\ge3\) is \(\operatorname{cr}\ge 6m-(266/9)(n-2)\), from the drawing results [2, 3] cited there. To make the dependence explicit, the rest of the reduction is given below.

**12.2. Reduction.** Take a vertex-minimal non-six-colourable subgraph with all unit pairs included. It has minimum degree at least six since any vertex of smaller degree could be coloured last. Add sufficiently distant isolated points up to the desired \(n\). On each unit circle centred at a non-isolate join consecutive neighbours by arcs. This gives \(2m\) edges of multiplicity at most two, since two endpoints determine at most two centres and each circle has at least three neighbours. Crossings counted with pair multiplicity in this drawing total at most
\[
 n(n-1)-\sum_v\binom{\deg(v)}2\le n(n-1)-2m^2/n+m.
\]
Indeed two distinct circles meet at most twice, and at the original vertices their intersections are at arc endpoints. Each remaining intersection contributes at most one crossing for the given pair of circles. Tangencies and multiple intersections give valid upper bounds under local perturbation, as in the cited drawing convention.

**12.3. Sampling.** Keep one random copy from each doubled pair and independently keep each singleton with probability \(1/2\). The resulting simple graph has \(m\) expected edges and its expected drawing crossing count is at most one quarter of the last upper bound. For each such graph use a minimum-crossing drawing, where crossing edges have four distinct ends. Sample \(j=2110\) of the \(n\) vertices uniformly and use 12.1. The survival probabilities are \(P_i=(j)_i/(n)_i\) for \(i=2,4\), with falling factorials. Taking expectations gives
\[
 n(n-1)-2m^2/n+m\ \ge\ 4(6mP_2-(266/9)(j-2))/P_4 .
\]
The difference of the two sides is strictly decreasing in \(m\ge0\).

**12.4. Arithmetic.** This is checked by `python3 -B verify_vertex.py --vertices 10824`. The integer edge ceiling at 10,824 vertices is 410,044. Rounding up in units of \(10^{-15}\) gives bounds \(43747179845\) on \(q_*\) and \(1283774822\) on \(b_*\). The latter occurs on the gap cell from 19240 to 19245 millionths. The unrounded total rounds up to \(999923637660630\) units. The next target, `--vertices 10825`, is rejected with exit status 1. This is a failure of the budget only.

**12.5. Conclusion.** The positive result in 12.4 contradicts 11.4 for the padded graph. This gives Theorem C, using the crossing input 12.1. Independently of crossing bounds, every plane unit-distance graph with \(n\) vertices and \(m\) edges satisfying \(43747179845 n+1283774822 m<10^{15}\) has a proper six-colouring by 11.4.

**12.6. Scope.** Throughout, the graphs in 12.5 are plane unit-distance graphs on distinct points. For the vertex result first add all missing unit pairs, then take an induced counterexample minimal by vertex deletion, then pad as in 12.2. The variables in 12.2–12.4 count the resulting graph. In 12.3 each choice of a representative in a parallel class is fair and all choices for distinct classes, including singletons, are independent. In the weighted result in 12.5 use the original graph without adding edges.

## References

[1] C. O'Neill, M. Kirkby et al., Six colours suffice for every unit-distance graph with at most 10,689 vertices or 245,510 edges, 24 November 2026. https://charlesponeill.com/maths-releases/hadwiger-nelson/hadwiger-nelson.pdf

[2] A. Büngener and M. Kaufmann, Improving the crossing lemma by characterizing dense 2-planar and 3-planar graphs, J. Graph Algorithms Appl. 29 (2025), no. 3, 143–174. https://doi.org/10.7155/jgaa.v29i3.3000

[3] A. Büngener, J. Franz, M. Kaufmann and M. Pfister, A first view on the density of 5-planar graphs, in: Graph Drawing and Network Visualization (GD 2026), LIPIcs 396 (2026), 33:1–33:17. https://doi.org/10.4230/LIPIcs.GD.2026.33
