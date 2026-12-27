# Moment extensions and orbit bounds beyond degree 17

Computer-assisted research notes for review. These results concern **full** square symmetry, uniform area and precision at least the specified degree. We distinguish arbitrary real weights and nodes anywhere in the plane from strictly positive weights with nodes in the closed square (PI below). All PI upper bounds have interior witnesses.

| Degree | Real minimum lies in | PI minimum lies in |
|---|---|---|
| 17 | 57 | 57 |
| 19 | 68 | 68 to 72 |
| 21 | 80 to 85 | 80 to 85 |
| 23 | 89 to 101 | 89 to 101 |

The updated table includes the subsequent [degree 19 proof](../PROOF.md) and [degree 23 exclusions](../../degree23/RESULTS.md). The computations below and cases.txt describe the preliminary filters before those exclusions. The degree-17 argument is in the accompanying degree17 proof. The positive degree-19 minimum and both minima at 21 and 23 remain open here.

## 1. Reproduction

Use Python with assertions enabled. Install the pinned dependencies and run in this folder.

~~~text
python -m pip install -r requirements.txt
python bounds.py
python exact21.py
python universal.py
python numeric19.py
python -c "from bounds import report; report()"
~~~

The two degree-21 row computations in exact21.py run concurrently and may take many minutes. The call passes zero as the prime so both run over the rationals using FLINT integer matrices with common denominators. Calling trial21.py directly defaults to a finite-field experiment and is insufficient for certification. basic.log, exact21.log and universal.log record completed checks. The report enumerates counts conditional on those checks. cases.txt uses the order **(node count, axes, diagonals, general orbits, center)**. It is a conservative filter for PI; an entry is not an existence claim. For signed degree 19 the four-general cases are excluded below 68, and one is constructed at 68. In that column do not interpret cases.txt as excluding the constructed rule.

## 2. An all-degree rank bound

Use $X=x^2,Y=y^2,s=X+Y,A=(X-Y)^2,B=4XY$. Orbit counts are $a,b,g,c$ as in degree17/PROOF.md. Write $L$ for normalized area. For precision $4t+3$, set $f=A^\alpha B^\beta$, $\alpha,\beta\in\{0,1\}$, $k=t-\alpha-\beta\ge0$, $r=k+1$. Let $n_f$ count orbits with nonzero $f$. Then

$$n_f\ \ge\ h(k)+\lfloor(k+1)/4\rfloor,\qquad h(k)=\lfloor(k+2)^2/4\rfloor.$$

The improvement is an orbit constraint, not necessarily an improvement over all existing total-node lower bounds. The four left sides are $a+b+g+c,a+g,b+g,g$. The proof works with signed weights.

**Step 1.** On symmetric polynomials in $X,Y$ with weight $f$, the Gram block through degree $k$ and its cross block with homogeneous degree $r$ are fixed by exactness through degree $2k+1$ after weighting. Project the homogeneous degree-$r$ polynomials off degree at most $k$. On these residuals the quadrature Gram form $D$ has rank at most $n_f-h(k)$ by the Schur complement. Let $T$ be their true integral Gram form. The difference $D-T$ is simply quadrature minus integral on the unprojected products, because all cross terms cancel.

For symmetric homogeneous $u,v$ of degree $r-2$, put $P=XY$, $Q=X^2+Y^2$. For a form $C$ set

$$\Delta_C(u,v)=C(Qu,Pv)-C(Pu,Qv).$$

Identical polynomial products imply $\Delta_D=\Delta_T$ and the rank is at most twice that of $D$. For $r<4$ the ordinary Gram bound suffices.

**Step 2.** The dimension of the degree-$(r-2)$ homogeneous symmetric space is $m=\lfloor r/2\rfloor$. We show that the skew matrix of $\Delta_T$ has rank $2\lfloor m/2\rfloor$. The change from square coordinates gives one-dimensional weights $X^{\beta-1/2}$ on $[0,1]$ up to a common positive constant. Multiplying the polynomials by $(X-Y)^\alpha$ changes the space to symmetric ($\alpha=0$) or antisymmetric ($\alpha=1$) polynomials for a product measure. The latter identification is onto, since every antisymmetric polynomial is divisible by $X-Y$ with symmetric quotient.

Write $\epsilon=(-1)^\alpha$, $N=r+\alpha$. Use the homogeneous columns

$$e_i^{(n)}=X^iY^{n-i}+\epsilon X^{n-i}Y^i.$$

For the domain take $n=N-2$, $0\le i<m$. At degree $N$ project by replacing each monomial power by the monic orthogonal polynomial of its degree for the one-dimensional weight. This replacement gives the residual exactly: products of the two monic polynomials are orthogonal to all lower total degrees, while the difference has lower degree and the correct symmetry.

The degree-$N$ residuals are mutually orthogonal up to reflection of the indices. Write $H_i$ for the squared norm of the monic polynomial of degree $i$. For $i<N/2$ the squared norm of the corresponding column is $2H_i H_{N-i}$, omitting one common measure factor. In the symmetric central case the doubled column has norm squared $4H_{N/2}^2$.

Multiplication by $P$ takes column $i$ to column $i+1$ of degree $N$, and $Q$ takes it to the sum of columns $i$ and $i+2$. Thus the skew matrix is tridiagonal with entry $(i,i+1)$ proportional to

$$H_{i+2}H_{N-i-2}-H_{i+1}H_{N-i-1},\qquad 0\le i\le m-2.$$

The factor is 2 except for the last edge when $\alpha=0$ and $r$ is even, where it is 4 by the doubled central column. Reflection of an index in the last column contributes no other off-diagonal entries.

For $\lambda=\beta-1/2$, the monic shifted Jacobi norm ratio is

$$b_j=H_j/H_{j-1}=\frac{j^2(j+\lambda)^2}{(2j+\lambda)^2((2j+\lambda)^2-1)}.$$

For instance, this follows from Rodrigues' polynomial $X^{-\lambda}(d/dX)^j[X^{j+\lambda}(X-1)^j]$. Its leading coefficient is $\Gamma(2j+\lambda+1)/\Gamma(j+\lambda+1)$. Integrating by parts $j$ times against $X^j$ and dividing by that coefficient gives $H_j=(j!)^2\Gamma(j+\lambda+1)^2/[(2j+\lambda+1)\Gamma(2j+\lambda+1)^2]$. Boundary terms vanish since $\lambda>-1$. For both half-integer weights, $b_j=(1-z/4)^2/[16(1-z)]$ with $z=(2j+\lambda)^{-2}$. This is strictly decreasing in $j\ge1$. As $i+2<N-i-1$, every displayed edge is nonzero. The largest even leading principal minor of a skew tridiagonal matrix is the product of alternating squared edges. This proves the rank and the claim.

universal.py checks this rank independently using direct rational integration and projection for $2\le r\le14$ and all four multipliers. The proof above does not extrapolate from these finite computations.

An additional elementary bound uses the space $x\,q(X,Y)$, $\deg q\le t$. Its Gram matrix has rank $\binom{t+2}{2}$ and each orbit contributes at most 1, 1, 2, 0 columns respectively. Hence $a+b+2g\ge\binom{t+2}{2}$. The table in universal.py combines this with the four orbit bounds. The sharper small-degree results below also use restrictions on pairs.

## 3. A rank-one test for two special points

For $t=4,5$ use the basis $v$ through degree $k$ from the degree-17 proof, with $u$ the next homogeneous column. Put

$$G=L(fvv^T),\ E=L(fuv^T),\ C=EG^{-1}E^T,\ z=u-EG^{-1}v,\ K(i,j)=v_i^TG^{-1}v_j.$$

The unprojected top Gram matrix is Hankel in its indices since each product depends only on their sum. Whenever the top column has at least three entries the code checks $C_{02}\ne C_{11}$, using zero-based indexing. Hence the residual Gram cannot be zero.

If $n_f=h(k)+1$, the residual evaluation rows lie in a one-dimensional kernel, so every column of residual values is $z_i=\eta_i w$ for a fixed vector $w$. Let $W$ be the diagonal matrix of nonzero modified weights, $V$ the evaluation matrix and $l=\eta^TW\eta$. This scalar is nonzero since the residual Gram $lww^T$ is nonzero. From the projection onto the kernel,

$$W^{-1}-V^TG^{-1}V=\eta\eta^T/l.$$

The Hankel condition gives $C_{02}-C_{11}=l(w_1^2-w_0w_2)$. Therefore two distinct points must satisfy all proportionality minors of $z_i,z_j$ and

$$(C_{02}-C_{11})K(i,j)+z_{1i}z_{1j}-z_{0i}z_{2j}=0.$$

odd.py restricts these polynomials to two axis or diagonal orbits. For the same type divide the antisymmetric minors by the difference of abscissae. This is allowed because distinct orbits of that type have different abscissae. For opposite types no division is used. The center can be treated as either type at zero for $f=1$. Rational Gröbner bases equal to $\{1\}$ exclude each pair for the full and single-multiplier blocks. Thus a defect of one allows at most one special point including a contributing center. The rank and pair exclusions give the degree-19 and degree-23 lower bounds by the finite count loop in bounds.py.

## 4. Degree 19 with four general orbits

Use the multiplier $AB$. Only four orbits contribute; the exact modified degree is 5. In the basis $v=(1,s,A,B)^t$ put $E=L(ABvv^t)$ and $S=E^{-1}L(ABsvv^t)$. For any completion, $S$ is multiplication by $s$ since evaluation is square invertible. Conversely it is self-adjoint for $E$, has four distinct roots of the characteristic polynomial in $(0,2)$, and the first coordinate vector $e$ is cyclic. Interpolate the cubic $b$ such that $b(S)e$ is the fourth coordinate vector. Put $B_*=b(S)$ and $A_*=S^2-B_*$. The Gram definition gives $Se=e_2$ and $S^2e=e_3+e_4$ (one-based indices). Thus the four functions of $S$ applied to $e$ give the specified basis. Spectral decomposition yields positive modified weights from $E$ and $e$. The matrices $EA_*$ and $EB_*$ are positive definite, ensuring distinct positive squared coordinates at each general orbit. The code checks all modified moments of weighted degree at most five. Divide by $AB$ to get ordinary general weights.

After subtracting these general orbits, the axis and diagonal moments of orders 2 through 9 are fixed separately by the multipliers $A,B$. Both sides must have at least four special orbits by the rank-one test. For a side with four orbits its shifted Hankel matrix gives a monic quartic recurrence. Propagate backwards to recover moments 0 and 1. If both sides have four, the first moment mismatch is $6401785216/1598210823825$, which a center cannot change. For a fifth orbit on one side assign the missing first moment to it. If that side is the axis side, its first-shifted Hankel matrix fails positive semidefiniteness. Otherwise the shifted axis block on four points already fails this test. Both tests ignore any center mass. Thus four general orbits give no PI rule below 72 nodes.

For a signed construction take four axes, five diagonals and no center. Complete the diagonal zeroth moment by subtraction. The axis quartic has four distinct positive roots and the diagonal Hankel pencil has five distinct positive roots. Inverting the Vandermonde matrices gives the weights and their recurrences reproduce the sequences. signed19.py checks all 30 invariant equations exactly. numeric19.py expands the 68 individual points into nodes68.csv and tests all 210 ordinary monomials using the rounded coordinates. Its area weights sum to 4. The numerical check is separate from the proof.

## 5. Degree 21

Use the two-layer extension of the degree-17 proof at $t=5$. The fixed Gram sizes are now 12, 9, 9, 6. A tight full block containing the center and two specials is impossible by the same rational resultant gcd test. With six general orbits and three axes, the tight $AB$ and $A$ commutation and Schur equations alone have unit ideal. The analogous statement holds with three diagonals. Only these two blocks are selected, so the count of the opposite type is irrelevant. The calculations are in bounds.py.

With seven general orbits, two axes and at most three diagonals, use the $A,AB,B$ blocks with defect bounds 0, 1, 1 respectively, together with commutation on the tight block. Reverse $A,B$ for the other case. After linear substitutions, exact21.py uses the weighted row method of the degree-17 proof at cutoff 5. Both computations derive a nonzero constant. The center count does not affect any selected block. Together these tests exclude every count below 80. See cases.txt for surviving cases; the 80-node possibilities have not all been resolved.

## 6. Upper bounds and provenance

existence.py repeats the degree-17 contraction proof at $k=\lfloor n/2\rfloor$ for $n=17,19,21,23$ using respectively 25, 30, 36 and 42 variables. The Hessian bound per entry is $4\cdot 2^k(2k)^2$ and the contraction derivative bound multiplies it by the square of the variable count, $10^{20}$ and $10^{-52}$. All are below $1/2$. The inverse norm bound uses outward-rounded Arb intervals. Only the configuration and decimal centers are taken from [A. T. Zaidi's data](https://github.com/abdelhamidzaidi/mineur-cubature-square/tree/94cea41db89db4820a2600da988dca7bcc276ecd/certificates), reproduced unchanged under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The published counts are in [Table 14](https://www.preprints.org/manuscript/202612.0607).

This package is a research artifact. Its proofs and novelty have not received independent external review.

