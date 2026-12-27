# Minimum size at degree 19 under full square symmetry

**Computer-assisted theorem for review.** For normalized uniform area on $[-1,1]^2$, the smallest real rule invariant under coordinate interchange and independent sign changes and exact on every polynomial of total degree at most 19 has **68 distinct nodes**. Real weights of either sign and nodes anywhere in the real plane are allowed. For positive weights and nodes in the closed square the bounds here are **68 to 72**. No uniqueness or classification at 68 is asserted.

Install the packages in requirements.txt and run **python verify.py** with assertions enabled. The earlier subdirectory is a snapshot of the preceding investigation with a new check19.py driver. Its summary table incorporates the subsequent bounds. The case lists describe the earlier filters. See earlier/RESULTS.md sections 3, 4 and 6 for the preliminary tests, construction and data provenance. The rounded nodes in earlier/nodes68.csv are for convenience only.

## Counting and construction

Merge coincident points and drop zero weights. Write $(a,b,g,c)$ for counts of noncentral axis, noncentral diagonal, general and center orbits. Their sizes are $4,4,8,1$ and $c\le1$. Symmetrization reduces exactness to the 30 moments of $s^iB^j$ with $i+2j\le9$ in the notation of EXCLUSION.md. The rational construction in earlier/signed19.py verifies those moments for $(4,5,4,0)$ and proves the reality of the orbit parameters.

For multipliers $1,A,B,AB$ the evaluation counts are $a+b+g+c,a+g,b+g,g$ and the Gram dimensions are $9,6,6,4$. Call the difference the defect. It is nonnegative by Gram rank. For the first three blocks the nonzero $\delta$ below rules out defect zero. At defect one the pair test of earlier/odd.py permits at most one contributing special orbit (including the center). Indeed the residual columns must be proportional and the rank-one correction gives the additional equation in earlier/RESULTS.md section 3.

Thus $g\ge4$. For $g=4$ one needs at least four axes and four diagonals. Below 68 these counts are exactly four each and the first moment mismatch in earlier/signed19.py rules them out even with a center. For $g\ge5$ direct enumeration leaves only 3350, 1361, 3161, 2261 and 3351, digits in the order above. EXCLUSION.md gives the contradiction for 3350. We treat the other four here.

## A two-dimensional identity

Use the notation $G,V,W,R,K,u_+$ of EXCLUSION.md. Write $Z$ for the residual evaluations, $E=L(fu_+v^T)$, $D=EG^{-1}E^T$ and $C=W^{-1}-V^TG^{-1}V$. The top three functions satisfy $u_0u_2=u_1^2$ pointwise. Expanding the projection gives

$$\delta=D_{02}-D_{11}=(ZWZ^T)_{11}-(ZWZ^T)_{02}.$$

At defect two let the rows of $U$ span the two-dimensional kernel of $VW$. The row space of $V$ is nondegenerate for $W$ since its Gram matrix is $G$. Its orthogonal complement therefore has invertible Gram matrix $J_*=UWU^T$ even for signed weights. Inverting the Gram matrix of the stacked basis gives $C=U^TJ_*^{-1}U$, and $Z=TU$ for some $T$.

For any two-column matrix $S$ write $ZS=[X,Y]$ and $S^TCS=\left(\begin{smallmatrix}a&b\\b&c\end{smallmatrix}\right)$. Put $Q(X)=X_1^2-X_0X_2$ and $P(X,Y)=Q(X+Y)-Q(X)-Q(Y)$. Then

$$\delta(ac-b^2)=cQ(X)+aQ(Y)-bP(X,Y).$$

Indeed $ZS\,\mathrm{adj}(S^TCS)(ZS)^T=\det(S^TCS)T J_*T^T$ by the two-by-two adjugate formula applied to $US$. This polynomial identity holds even for singular $US$. Take the difference of entries 11 and 02. This argument also applies to larger homogeneous layers by selecting any three consecutive entries with the same product identity.

## Six general orbits and a center

The full block has defect two. Choose two axes or two diagonals at distinct positive $s=x,y$. Let $O,X,Y$ denote the center and two corresponding residual columns. The gcd of the entries of $O\times X$ is $x$, so $E_*=[O,X,Y]$ has rank exactly two. Every column $(c,l,r)^T$ of its adjugate annihilates the restricted correction matrix as well, since their joint row rank is at most two.

Write $a=K(0,x), b=K(0,y), k=K(x,y)$. Then $lC_{xx}=ac+kr=L_*$, $rC_{yy}=bc+kl=N_*$ and $cC_{00}=al+br$. Multiply the two-dimensional identity for the pair by $lr$ to get

$$\delta(L_*N_*-k^2lr)-L_*rQ(Y)-N_*lQ(X)-klrP(X,Y)=0.$$

If every $c$ vanishes, a nonzero adjugate column implies both $X\times Y=0$ and $bX-aY=0$. After division by $x-y$ these equations have rational Gröbner basis 1 for either type. Thus some $c$ is nonzero.

In pair.py divide the determinant by $xy(x-y)$ and the three displayed equations by $(x-y)^2$. Express them in $u=x+y,v=xy$. Lexicographic elimination gives a squarefree degree-21 equation after removing a factor $v$, and determines $u$ linearly with invertible leading coefficient modulo that equation. Remove roots where all $c/(x-y)$ vanish. On the remaining degree-15 algebra a linear combination of these denominators is a unit. The same combination of $(al+br)/(x-y)$ divided by it determines $C_{00}$.

The characteristic polynomial of multiplication by this value is squarefree of degree 15 for each type. Over the complex numbers its roots are the values at the 15 possible products, each counted once. Thus a fixed center correction determines at most one unordered pair of each type. Three orbits of the same type would give multiple pairs. The two characteristic polynomials are coprime, so two of each type are impossible too. This excludes 1361, 3161 and 2261.

## Five general orbits and a center

For 3351 the full defect is three and the $A$ defect is two. Use the axis cubic $q$, vector $b(x)$ and matrices $M_f,H_f,J,N_f,P_f$ in EXCLUSION.md. The local equation $\det M_A=0$ still holds. In the full block include the center and express the three axis columns in the Vandermonde basis, giving $[O,M_1]$. Its signed minors form the null vector $(-\det M_1,\mathrm{adj}(M_1)O)$. If rank is three the joint rank bound forces this vector to annihilate the transformed correction rows too. At lower rank the vector vanishes.

Let $b(x)^Th$ represent $K(x,0)$ modulo $q$ in the full block. Consequently the full comparison columns become $n=N_1O$ and $p=P_1O-(\det M_1)h$. For each $j$ the remainder modulo $q$ of

$$ (b^Tp)(b^TN_A)_j-x^2(b^TP_A)_j(b^Tn) $$

vanishes by the same inverse-weight elimination as in EXCLUSION.md. The center term in $p$ accounts for its kernel contribution.

last.py builds these nine coefficients and the local determinant. shape.py reduces by that determinant, takes rational row combinations, multiplies selected rows by variables and divides out powers of $w$ (nonzero since no axis is central). All resulting equations are necessary. The code checks the monomial support before using the row reduction. recover.py obtains $u=U(w),v=V(w),F(w)=0$ with $\deg F=6$ by rational Gröbner reduction.

Work in $\mathbb Q[w]/(F)$. For column zero put $n_A(x)=(b^TN_A)_0$ and $p_A(x)=(b^TP_A)_0$. At each axis value $a_i$,

$$n_A(a_i)=q'(a_i)\omega_i a_i^2 p_A(a_i).$$

Let $D_0$ have columns $b(a_i)$ and $W_0=D_0\,\mathrm{diag}(\omega_i a_i^2)D_0^T$. Lagrange interpolation gives $(W_0)_{ij}$ as the coefficient of $x^2$ in $x^{i+j}n_A/p_A$ modulo $q$. checklast.py verifies invertibility of multiplication by $p_A$ and of $W_0$ by extended gcd on their determinants. Transforming the axis columns by $D_0^{-1}$ gives residual matrix $M_A$ and correction $W_0^{-1}-H_A$. Apply the two-dimensional identity to the first two transformed columns. Its discrepancy has gcd 1 with $F$, excluding every possible root. This finishes 3351 and the lower bound.

