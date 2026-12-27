# Fully symmetric cubature of degree 15 on the square

Computer-assisted proof candidate for independent audit, 23 December 2026

## Statement

For Lebesgue area on $[-1,1]^2$, consider rules invariant under sign changes of either coordinate and coordinate exchange, exact through total degree 15. The minimum number of distinct nodes is **44** for real weights of either sign and real nodes anywhere in the plane, and **48** for positive weights with nodes in the closed square. A 48-node rule has strictly interior nodes. No assertion is made for smaller symmetry groups.

This addresses the unresolved degree-15 optimality question in [A. T. Zaidi, *Mineur's Method Revisited*, Sections 11 and 12](https://www.preprints.org/manuscript/202612.0607). The argument is independent of the degree-11 and degree-13 results. Sections 1–5 use no external solution files. Each computation described below is reproduced by verify.py with exact rational arithmetic. The label PI below includes the boundary for lower bounds.

## 1. Invariants and rank

Merge repeats and discard zero weights. Write $c,a,b,g$ for numbers of center, axis, diagonal and general orbits. Thus $c\le1$ and the node count is $c+4(a+b+2g)$. Let $L$ be normalized area, and use normalized total orbit weights. Set

$$s=x^2+y^2,\quad p=4x^2y^2,\quad A=s^2-p,\quad B=p.$$

The special types are $P_m(t)=(t,mt^2)$ for $m=0,1$ in invariant coordinates. On the axis ($m=0$) take $F=A$, on the diagonal ($m=1$) take $F=B$. This multiplier equals $s^2$ on the chosen type and zero on the other and the center. Both multipliers are strictly positive on general orbits. Every noncentral real orbit has $s>0$.

Sign averaging and the elementary symmetric functions of the squared coordinates give exactly 20 tests, $s^i p^j$ with $i+2j\le7$. All degrees below use weights 1 and 2. The code checks integration by expansion against

$$L(s^i p^j)=4^j\sum_{k=0}^i\binom{i}{k}/[(2k+2j+1)(2i-2k+2j+1)].$$

Let $V=(1,s,s^2,p,s^3,sp)^t$ and let $V_k$ be its first $k$ entries. The Gram matrices of $V,V_4,V_4,V_2$ with multipliers $1,A,B,AB$ are positive definite because the basis polynomials are independent and the multipliers positive almost everywhere. Each nonzero contributing orbit supplies rank at most one even with signed weights. Hence

$$c+a+b+g\ge6,\quad a+g\ge4,\quad b+g\ge4,\quad g\ge2.$$

For a column $v$ with multiplier $f$, let $G=L(fvv^t)$ and define

$$\mathcal R_{f,v}(u)=u-L(fuv^t)G^{-1}v.$$

Use the three-component column $R=\mathcal R_{1,V}((s^4,s^2p,p^2)^t)$ and the two-component column $(r,t)^t=\mathcal R_{F,V_4}((s^3,sp)^t)$. All required orthogonality equations have degree at most 7. With $n$ contributing orbits the evaluation rows of these residuals lie in the kernel of the evaluation matrix of $v$ times the diagonal matrix of modified weights. This kernel has dimension $n-\dim v$ by nonsingularity of $G$.

In particular, with exactly four contributing orbits for $F$ both local residuals must vanish. But $r(P_m(s)),t(P_m(s))$ have gcd 1 for each $m$ (four.py). This excludes equality in either local rank bound when a special orbit contributes. Under 48 nodes the possibilities, allowing either order of special counts and either center status when feasible, reduce to:

| $g$ | Sorted special counts |
|---|---|
| 2 | (3,3), (3,4) |
| 3 | (2,2), (2,3) |
| 4 | (0,1), (0,2), (0,3), (1,1), (1,2) |
| 5 | (0,0), (0,1) |

verify.py enumerates these bounds explicitly. In particular there are no unexamined larger-dimensional families with fewer than 48 nodes.

## 2. Five general orbits

With six total orbits $R$ vanishes at every orbit. It is nonzero at the center $O$, and the three restrictions to either special type have gcd 1. With seven orbits the only possibility has both a center and a special point $P_m(a)$. Their two columns of residual values must be proportional. The three entries of $R(O)\times R(P_m(a))$ have gcd $a$ in both cases, excluding every nonzero $a$. This also proves the independence used below.

**Historical discrepancy.** The discussion of Table 14 in the cited preprint attributes a 44-node formula to configurations 0105 or 0015. The six-orbit test above rules out both for the stated measure and full symmetry. The [1988 Cools–Haegemans table](https://www.academia.edu/15399709/Another_step_forward_in_searching_for_cubature_formulae_with_a_minimal_number_of_knots_for_the_square) uses rotational orbit counts. The original Stroud coordinates have not been verified here. The 44-node construction in Section 5 is independent of that attribution.

## 3. Four general orbits

### 3.1 An empty special side

Choose $F$ for the empty side. Only four general orbits contribute. For $G=L(FV_4V_4^t)$, $Z=G^{-1}L(FsV_4V_4^t)$ represents multiplication by $s$ on their functions in the $V_4$ basis. Indeed the four-by-four evaluation matrix is invertible and its transpose intertwines $Z$ with the diagonal matrix of $s$ values. The vanishing residual $r$ is a polynomial in $s$ plus a nonzero constant times $p$, so directly obtain multiplication by $p$ and then $Y$, multiplication by $F$. Thus the unmodified general moments are $(GY^{-1}Z^i)_{11}$, indexing from 1. Subtract them from $L(s^i)$ for $1\le i\le7$. At most three noncentral points remain in the $s$ variable, so the four-by-four Hankel determinant starting at index 1 must vanish. empty.py finds a nonzero rational in both cases.

### 3.2 A singleton special side

Write its point as $P_m(a)$. The five contributing orbits for $F$ give a one-dimensional kernel. Thus

$$k=r(P_m(a))t-t(P_m(a))r$$

vanishes on the singleton and all general points. Moreover

$$h=R^t[R(O)\times R(P_m(a))]$$

vanishes on every actual orbit. To see this, with a center there are at most eight orbits, so the columns of residual values span at most dimension two and the two displayed columns are independent. Without a center there are at most seven, so the columns are all proportional to the nonzero singleton column.

Let $d_i=L(ks^i)$ for $i=1,\ldots,4$. Only the opposite special points contribute. The three two-row minors of the Hankel array with rows $(d_1,d_2,d_3),(d_2,d_3,d_4)$ have gcd 1 in $a$. Thus exactly two distinct points contribute with nonzero modified weights. In particular the leading two-by-two block is invertible by the Vandermonde factorization. Its recurrence recovers the monic support quadratic $f(b)=b^2+x_1b+x_0$ on the opposite side. The code uses the determinant-scaled polynomial before division.

Both roots must annihilate $h(P_{1-m}(b))$. Take the pseudo-remainder in $b$ by the scaled quadratic, then the gcd in $a$ of all its coefficients and remove the factor $a$. This leaves degree 12 for both choices of $m$. All subsequent operations take place over the rationals modulo this polynomial, with a unit test at every inversion (modcheck.py).

In the quadratic algebra divide the modified weights by evaluating $1/k$ modulo $f$. The code uses the conjugation $b\mapsto-x_1-b$. This gives moments 1 and 2 of the opposite pair. Run the recurrence back one step and forward to index 7. The center weight, zero if absent, follows from $L(k)$ by subtraction and division by $k(O)$. Subtract these opposite and center contributions from $L((s-a)V_5V_5^t)$. The singleton is killed by $s-a$, leaving at most four rank-one terms. Yet the five-by-five matrix is invertible: four.py performs elimination with every pivot a unit in the degree-12 quotient. This contradiction excludes both singleton cases. No claim that the elimination polynomial is irreducible is needed.

## 4. Three general orbits

Choose the special side having exactly two points; call it the pair. The opposite side has two or three points. The following reduction uses a single projective parameter. Files three.py, construct.py and tests.py implement it.

### 4.1 The pair and its weights

Use the local residuals and put $w=t-mr$. On the chosen special type write the restrictions as $r_0,w_0$. They are coprime of degrees 3 and 2. The evaluation rows of $r,w$ on the five $F$-contributing orbits have rank one, since the kernel is one-dimensional and both entries cannot vanish at either special point. A nonzero linear combination vanishes at all five. Its restriction to the chosen type is a cubic with the two pair abscissae as roots, or a quadratic. Denote the third root by $d$, with $d=\infty$ for the quadratic. For finite $d$ the combination is proportional to

$$h=r w_0(d)-w r_0(d),\qquad q(s)=h(P_m(s))/(s-d).$$

Here $w_0(d)\ne0$ in the cubic case. The quadratic $q$ has the pair as roots, say $\alpha,\beta$. At infinity the vanishing combination is $w$ and the support quadratic is $w_0$ up to scale.

For $K(X,Y)=V_4(X)^tG^{-1}V_4(Y)$, $G=L(FV_4V_4^t)$, the inverse modified weight at $\alpha$ is

$$K(\alpha,\alpha)-K(\alpha,\beta)\,w_0(\alpha)/w_0(\beta),$$

where the kernel arguments abbreviate the corresponding special points. Indeed, with $E$ the four-by-five evaluation matrix and $D$ the modified weight diagonal, $D^{-1}-E^tG^{-1}E$ is symmetric of rank one, with image $\ker(ED)$, so is a scalar times the outer product of the evaluation vector of $w$ with itself. The off-diagonal entry fixes that scalar. Neither pair evaluation of $w$ is zero by coprimality and the finite-chart relation. At infinity use $r$ instead. The ratio in the displayed formula equals the ratio for $r$ wherever both are defined near infinity, so extends regularly there.

three.py reduces this expression modulo $q$ to $i+js$. With $Z=\alpha+\beta,C=\alpha\beta$, its norm is $i^2+ijZ+j^2 C$. The first two pair moments for modified weights are $(2i+jZ)/\mathrm{norm}$ and $(iZ+2jC)/\mathrm{norm}$. Propagate by the quadratic recurrence through index 5. These divisions are valid for any actual rule, since the modified weights are finite and nonzero.

### 4.2 Separation of the general abscissae

Subtract the pair moments from $L(Fs^i)$, $0\le i\le5$, giving $M_i$. Write $R_3=(M_{i+j})_{0\le i,j<3}$. If singular, two general points must share an abscissa by the Vandermonde determinant. Their invariant $p$ values differ, so $h$ (affine in $p$) vanishes along that whole vertical line. Its abscissa is a root of the restriction to the special type.

It cannot be a pair abscissa. Three points on one vertical line have dependent $V_4$ columns. The unique kernel relation after weighting would then be supported on these three, impossible because a nonzero residual evaluation vector has nonzero entries at **both** pair points. This argument also excludes a vertical line at infinity in the parameter chart where the restriction is quadratic. Hence in the finite chart the shared abscissa must be $d$. The coefficient of $p$ in $h$, evaluated at $s=d$, is coprime to the numerator of $\det R_3$ for both sides. At parameter infinity this determinant also has a finite nonzero limit by the equal degrees checked in construct.py. Thus inversion of $R_3$ misses no actual case.

### 4.3 Recovering the opposite moments

On the three general points use basis $1,s,s^2$. Multiplication by $s$ is $Z=R_3^{-1}(M_{i+j+1})_{0\le i,j<3}$. To find the interpolating polynomial for $F$, subtract the pair's modified moments of indices $2,3,4$ from $L(F^2s^i)$ for $i=0,1,2$. These are the correct subtractions since $F=s^2$ on the pair. Solve with $R_3$ for the three coefficients; evaluation at $Z$ yields multiplication $Y$ by $F$. This is invertible at every actual solution. Unmodified general moments are

$$[M_0,M_1,M_2]Y^{-1}Z^i(1,0,0)^t.$$

Run the modified pair recurrence backwards twice to undo its factor $s^2$. Subtract these unmodified pair and general moments from $L(s^i)$ for $0\le i\le7$, leaving $o_i$ from the opposite side and possible center.

It follows that $\det(o_{i+j+1})_{0\le i,j<4}=0$. In both cases the reduced rational function has numerator and denominator of degree 11. The nonzero limit excludes infinity: the actual pair roots there are simple and nonzero, the weight formula extends as above, and all subsequent matrix inversions are regular for any actual rule. For finite parameters the same reasoning ensures the reduced numerator is necessary even if intermediate expressions had removable singularities.

If only two opposite points contribute, the shifted three-by-three determinant also vanishes. Its numerator is coprime to the degree-11 numerator. This excludes all cases below 44 nodes with three general orbits.

### 4.4 Positive rules

The remaining degree-11 numerators are squarefree with respectively 3 and 9 real roots. tests.py checks their root counts and uses rational interval Horner arithmetic for every sign used. A PI rule requires every Gram matrix of a positive measure multiplied by a nonnegative function to be positive semidefinite. The code tests leading minors of the following matrices until it finds a strictly negative one for each interval:

* Pair, modified general and shifted opposite Hankel matrices, and versions weighted by $s$ or by $b-s$, with $b=1$ for axes and $b=2$ otherwise.
* The unshifted four-by-four opposite Hankel matrix including the possible center.
* $R_3$ times multiplication by $p,A,4-4s+p$ on general points. The last function equals $4(1-x^2)(1-y^2)$.

The log records an interval and one negative minor for every root. A failure in a boundary case is valid because the rejection is strictly negative. No sufficiency of these tests is assumed.

## 5. Two general orbits and the 44-node construction

The modified measure $AB$ selects only the general pair. It has two distinct abscissae and positive modified weights by its two-by-two positive Gram matrix. Write $H=L(AB)=32/525$, $\mu=L(ABs)/H=10/9$, $z=s-\mu$, $v=L(ABz^2)/H=400/6237$, $\nu=L(ABp)/H=20/21$. In the normalized modified measure $z$ has mean zero, so the pair satisfies

$$z^2=Tz+v,\quad p=\nu+Uz,\quad T=L(ABz^3)/(Hv)=-4/585,\quad U=L(ABpz)/(Hv)=12/5.$$

These equations use all modified moments through weighted degree three. They construct the pair uniquely by the two quadratic roots and the mean-zero weights. Trace and determinant checks certify $s,p,A>0$ at both roots, hence real nondegenerate general nodes by the quadratic with roots $x^2,y^2$. Divide the weights by $AB$.

Subtracting the general pair leaves moments $M_{ij}$ of $s^i p^j$. The two special sequences for indices $2\le k\le7$ are $M_{k,0}-M_{k-2,1}$ and $M_{k-2,1}$. With three points on a side, solve its three-by-three shifted Hankel recurrence for the monic support cubic, then recover moments 1 and 0 backwards. Both cubics have three distinct positive roots and nonzero constant. The two triples miss the required first moment by $3068288/345989475$, which no center can correct.

With four points on one side, assign that side the missing first moment. When the four points are axes, its first-shifted four-by-four Hankel matrix fails positive semidefiniteness. When the four points are diagonals, the axis triple already fails positive semidefiniteness at shift two. Neither obstruction depends on any center mass.

For existence choose three axes and four diagonals with no center (0342). Assign the missing zeroth and first moments to the diagonal sequence. With $H_0,H_1$ its four-by-four Hankel matrices starting at indices 0 and 1, the support polynomial $\det(sH_0-H_1)$ has four distinct positive roots. The first three columns of $H_0^{-1}H_1$ are the successive basis shifts, so the last column gives precisely the order-four moment recurrence. For each support, Vandermonde inversion on the initial moments gives real weights, and the recurrences reproduce all remaining moments. The nonsingular Hankel matrices exclude zero weights. two.py checks every one of the 20 invariant identities exactly. The 44-node construction is signed and permits exterior points.

## 6. Positive interior existence with 48 nodes

witness.py reads only the proposed decimal center for configuration 0134. Use eight total orbit weights and twelve free coordinates, and the 20 unnormalized invariant equations $f=0$. At the rational center $c$ the exact inverse Jacobian $J^{-1}$ satisfies

$$\|J^{-1}\|_\infty<10^{12},\qquad \|J^{-1}f(c)\|_\infty<10^{-85}.$$

On the closed max-norm box of radius $\rho=10^{-50}$ every weight lies in $(0,4)$ and each free coordinate in $(0,1)$ with orbit distinctions preserved. Each second partial of an equation is bounded by $4\cdot128\cdot14^2$ because each variable belongs to one orbit and the coordinate polynomial has degree at most 14 and coefficient sum at most 128. The derivative norm of $x\mapsto x-J^{-1}f(x)$ is at most $10^{12}20^2(4\cdot128\cdot14^2)\rho<1/2$. Its center displacement is below $\rho/2$. The contraction theorem gives an exact rule in the box. This completes both bounds.

## Reproduction and data credit

From the extracted directory run with Python and assertions enabled:

~~~text
python -m pip install -r requirements.txt
python verify.py
python direct44.py
~~~

The first verification is the computer-assisted proof. The last command independently generates nodes44.csv to 75 significant digits and tests all 136 ordinary monomials on the rounded data as a numerical cross-check. Its weights integrate area, so sum to 4. The proof relies on Python, SymPy and python-flint and awaits independent review.

witness.json is the unchanged [degree-15 certificate](https://github.com/abdelhamidzaidi/mineur-cubature-square/blob/94cea41db89db4820a2600da988dca7bcc276ecd/certificates/certificate_degree15.json) by Abdelhamid Taieb Zaidi, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), Git blob 3b0f1f1091c5f19ee147c7a87a0d1f8ec149597b. No published verdict or interval enclosure is taken as a premise.
