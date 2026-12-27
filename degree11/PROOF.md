# Degree 11 on the square with 28 nodes and at most 12 unknowns

Computer-assisted proof and reproduction notes, 23 December 2026

## Result and scope

For uniform area measure on $[-1,1]^2$, among fully symmetric 28-node rules of degree at least 11 satisfying the variable-count restriction of Proposition 9.2 in [A. T. Zaidi, Mineur's Method Revisited](https://www.preprints.org/manuscript/202612.0607), exactly three inequivalent rules have strictly positive weights and all nodes in the open square. All have configuration $(0,1,2,2)$. Equivalence forgets the ordering of orbits of each type. We count solutions of the invariant moment systems, so the signs and order of coordinates within an orbit carry no labels.

Here is the full count. The middle columns count **labeled** solutions. Real nodes require real generators as well as real invariant coordinates.

| Configuration | Complex | Real invariant parameters | Real nodes | Real nodes, positive weights | Positive interior | Inequivalent positive interior |
|---|---:|---:|---:|---:|---:|---:|
| 0013 | 0 | 0 | 0 | 0 | 0 | 0 |
| 0103 | 0 | 0 | 0 | 0 | 0 | 0 |
| 0032 | 12 | 12 | 0 | 0 | 0 | 0 |
| 0122 | 28 | 28 | 16 | 16 | 12 | 3 |
| 0212 | 36 | 4 | 0 | 0 | 0 | 0 |
| 0302 | 12 | 12 | 12 | 0 | 0 | 0 |

All solutions are simple. These statements concern the degree-11 rows only. No classification of systems with more variables than equations is asserted.

## 1. The invariant equations

Write $s=x^2+y^2$, $p=x^2y^2$. The four orbit types are center, axis, diagonal and general, of sizes $1,4,4,8$. A special orbit means an axis or diagonal. Its invariant point is $(z,mz^2/4)$ with $m=0$ or $1$ respectively. A general orbit has independent coordinates $(s,p)$. Center multiplicity is zero by the node count modulo four. With $g$ general orbits we have $7-2g$ special orbits, giving $14-g$ variables including weights. Thus at most 12 variables forces $g=2,3$, exactly the rows above.

Let $L$ be area integration divided by four. Then

$$L(s^i p^j)=\sum_{h=0}^i\binom ih\frac{1}{(2h+2j+1)(2i-2h+2j+1)}.$$

Group averaging annihilates odd powers and symmetrizes the squared coordinates. The fundamental theorem of symmetric polynomials therefore reduces exactness to the 12 equations $\sum w_i s_i^d p_i^e=L(s^d p^e)$ for $d+2e\le5$, using normalized total orbit weights. The source uses $W_i=4w_i$. These tests span the same space as the symmetrized monomials of the paper.

## 2. A necessary rank-one condition over the complex numbers

Set $v=(1,s,s^2,p)^T$, $G=L(vv^T)$, $J=L(svv^T)$ and $K_{ij}=v_i^TG^{-1}v_j$. The matrix $G$ is positive definite by independence of the four polynomials on the square. Put $V=[v_1,\ldots,v_N]$, $W=\operatorname{diag}(w_i)$ where $N$ counts orbits. Exactness gives

$$G=VWV^T,\qquad J=VW\operatorname{diag}(s_i)V^T.$$

Use ordinary transpose throughout, even over $\mathbb C$. The first two components of $sv-JG^{-1}v$ vanish. The last two are

$$r=s^3-26s^2/11+604s/385-248/1155-32p/77,$$
$$t=sp-22p/21-s^2/3+13s/35-2/35.$$

For either special type the restrictions of $r,t$ have gcd 1 in $\mathbb Q[s]$, as checked in upper.py. For four effective orbits, $V$ is square invertible and $JG^{-1}V=V\operatorname{diag}(s_i)$, contradicting a special point. This excludes both four-orbit rows. It also excludes a zero weight or duplicate invariant point in a five-orbit row, since deleting or merging down to four leaves at least one special point, and fewer than four contradicts rank.

For five orbits the vectors of evaluations of $r,t$ lie in the one-dimensional kernel of $VW$ by exactness. At least one is nonzero. Thus either $h=t-ur$ vanishes at every point for a scalar $u$ and we put $w_*=r$, or $h=r$ vanishes everywhere and we put $w_*=t$ (the exceptional chart). Write $z_i=w_*(s_i,p_i)$. Each special $z_i$ is nonzero.

The symmetric matrix $W^{-1}-V^TG^{-1}V$ has image in $\ker(VW)$ and has rank one, since multiplying by $W$ on the right gives the complement of a rank-four projection. Consequently

$$W^{-1}-V^TG^{-1}V=\lambda zz^T,\qquad\lambda\ne0.$$

In particular for the three special points $i,j,k$,

$$K_{jk}z_i-K_{ij}z_k=0. \tag{1}$$

No square roots, positivity or genericity assumptions enter this reduction.

## 3. Bounding the special triples

For a mixed triple use $a$ for the singleton's $s$ coordinate and $b,c$ for those of the repeated type. Set $B=b+c,C=bc$. Use $i,j,k$ in that order. Impose $h_i=0$. Divide $h_j$ and the left side of (1), after replacing $c$ by $B-b$, by the monic polynomial $b^2-Bb+C$ in $b$. Both remainders vanish since the two distinct roots can occur in either order. This yields five equations in $a,B,C,u$ or three variables in the exceptional chart. See solve.py, function equations.

For reproducibility, upper.py constructs ideal members by rational linear combinations of monomial multiples only. It cancels leading terms using graded reverse lexicographic order with variables in the order just given. Each new polynomial is either a reduced input or a reduced difference of multiples of two previously derived polynomials. Every leading monomial found therefore supplies a valid reduction modulo the original ideal. Counting monomials outside the upward closure of these leading monomials gives an **upper bound** on the quotient dimension. To see this, repeatedly replace divisible monomials by lower ones until none remain. The count routine starts at 1, appends all variable multiples of each surviving monomial, and prunes divisible ones with all their multiples. No Gröbner-basis completeness test is needed. Distinct complex points give independent evaluation functionals by finite polynomial interpolation.

| Repeated type | Chart | Derived polynomials used | Upper bound |
|---|---|---:|---:|
| Axis | exceptional | 14 | 0 |
| Axis | finite | 31 | 9 |
| Diagonal | exceptional | 14 | 0 |
| Diagonal | finite | 29 | 7 |

For three specials of the same type, $f(a)=h(a,ma^2/4)$ must have three distinct roots. Write its coefficients as $\ell,d,e,j$ in descending order. The code checks that $\ell,d$ cannot both vanish. Thus $\ell\ne0$. For each of the three possible first roots $a$ the others have

$$B=-d/\ell-a,\qquad C=e/\ell-aB.$$

Substitute in the two remainder coefficients from (1). After denominators are cleared, each numerator must be divisible by $f$ in $a$ at the given parameter. Take pseudo-remainders, which only multiply by powers of $\ell$. The gcd of their coefficients after removing factors dividing $\ell$ is 1 on both exceptional charts. On the finite chart it is $u+33/74$ for axes and $u-1/2$ for diagonals, up to constants. Thus there is at most one unordered triple in each pure row.

## 4. Why the upper bounds count entire rules

For any admissible special triple, (1) came from a rank-one identity which fixes $\lambda=-K_{ij}/(z_i z_j)$. The three special weights are consequently forced by $1/w_i=K_{ii}+\lambda z_i^2$. Subtract their contributions from $G,J$ to obtain $G',J'$. The remaining general columns $v_4,v_5$ are independent, since distinct invariant points have distinct vectors with first coordinate 1. Write $U=[v_4,v_5]$. The image of $G'$ is their span, and $\ker G'=\ker U^T\subseteq\ker J'$. The map

$$G'y\longmapsto J'y$$

on this span has eigenvectors $v_4,v_5$ with eigenvalues $s_4,s_5$, by the factorizations in Section 2. When distinct, these eigenvalues give unique eigenlines. Normalize first coordinates to 1 to recover both points. Their weights are uniquely obtained by applying a left inverse of $U$ and its transpose to $G'$.

The possibility $s_4=s_5$ must be addressed. The next step shows that the known solutions occupy **every** possible special triple, with distinct general $s$ coordinates for each. The residual map is already fixed by that triple. Its two distinct eigenvalues therefore exclude any alternative completion, including coincident $s$ coordinates.

## 5. Lower bounds and classification

verify.py treats the four published parametrizations as untrusted witnesses. It ignores the supplied numerical root lists. For each file it reconstructs the univariate polynomial $F(X)$ and the 12 coordinates in $\mathbb Q[X]/(F)$ from the rational parametrization. It checks squarefreeness, denominator invertibility, and that a fixed linear combination of the coordinates equals $-X$. This separates different parameter roots. All 12 normalized moment tests (scaled by four) are verified exactly in the quotient. Additional gcd checks certify nonzero weights, distinct $s$ coordinates and nondegenerate general orbits.

For each row compute $u=t_1/r_1$ at the first special point. In the squarefree quotient the rank of $1,u,\ldots,u^{m-1}$ is at most the number of distinct values of $u$ on the roots. The verifier proves rank $m$ for $m=7,9,1,1$ respectively in rows 0122, 0212, 0032, 0302. It does this by exhibiting full rank after reduction modulo 1000003, checking denominator inverses and preservation of degree. A nonzero minor modulo this prime proves a nonzero rational minor. This is a deterministic lower bound. The upper bounds from Section 3 are over the rationals and independent of this prime.

These distinct slopes saturate the special-triple bounds. Section 4 now gives uniqueness of completion. Label multiplicities are $2!2!=4$ for mixed rows and $3!2!=12$ for pure rows. The squarefree witnesses thus exhaust the complex solutions. For an additional check of simplicity, the verifier performs invertible-pivot elimination on the moment Jacobian over the same finite quotient ring. The columns are derivatives in $W,s$ on the special orbits (using $dp/ds=0$ or $s/2$) and in $W,s,p$ on general orbits. Invertibility modulo the prime implies the determinant acts invertibly on the rational quotient by the same nonzero-minor argument. The diagonal change $s=2A$ is invertible. The Jacobian criterion therefore gives multiplicity one at every solution.

Finally the real classification uses FLINT complex root enclosures and Arb interval arithmetic. The verifier requires disjoint enclosures, covers all roots, and confirms each possible real root by a sign change on a disjoint real interval. A real tuple requires a real parameter by the separating linear form. For general orbits the two squared coordinates are the roots of $Y^2-sY+p$. They are distinct positive reals exactly when $s,p,s^2-4p$ are positive. Both are below 1 precisely when also $2-s$ and $1-s+p$ are positive. Axis and diagonal bounds are respectively $0<s<1$ and $0<s<2$. All signs used must be separated from zero. The counts give $12/4=3$ inequivalent positive interior rules, as claimed.

## Reproduction and provenance

Use Python 3 with the packages in requirements.txt. From the extracted directory run

~~~text
python -m pip install -r requirements.txt
python verify.py
~~~

Assertions must be enabled. The expected output is in run.log. The upper bound alone can be reproduced with python upper.py without the four source data files. Neither step calls the author's scripts or an external algebra solver. The verification is a computer-assisted argument relying on Python, SymPy and FLINT/Arb, without a formal proof-assistant check.

The four unchanged files in evidence are from Abdelhamid Taieb Zaidi's [supplementary data, revision 94cea41](https://github.com/abdelhamidzaidi/mineur-cubature-square/tree/94cea41db89db4820a2600da988dca7bcc276ecd/exact/results), version 1.2.0, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The paper's original archive reference is [Zenodo 24595689](https://doi.org/10.5281/zenodo.24595689). The repository README marks the mixed rows conditional. Git blob IDs checked against the pinned tree are

~~~text
0032 6833f34da7f1651157e3ec2eaa484634703ac317
0122 c1b274dd4f19e9796793113f74cadd43c9a44962
0212 629699c95ea8c703da5364021f1aff35d0c2e56e
0302 ea9fdc379211ac0e61a8ecb7022282691c466fd6
~~~
