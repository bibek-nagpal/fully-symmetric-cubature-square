# Degree 23 under full square symmetry

This supplement uses the notation, defect argument and two-dimensional identity in degree19/PROOF.md and degree19/EXCLUSION.md. The enumeration and 101-node upper bound are in degree19/earlier/RESULTS.md. With the same pinned dependencies and assertions enabled run python fast.py, python four.py and python pairs23.py from this directory.

For normalized uniform area on the square, both the arbitrary-real and positive in-square minima now lie in **[89,101]**, subject to independent review. Four digits list numbers of axis, diagonal, general and center orbits in that order. Only 3381 and 4471 remain at 89. These are necessary count patterns, with no existence claim.

At precision 23 the full basis goes through degree 5 in squared coordinates and the $A$ basis through degree 4. Their dimensions are 12 and 9. Their next homogeneous columns have lengths four and three. Every three consecutive entries satisfy the same product identity as at degree 19.

## 3380

The full and $A$ defects are both two. Use the cubic of the three axis abscissae. All four maximal minors of the full $4\times3$ residual coefficient matrix vanish, as does the determinant of the local matrix. Use the first three full rows for the adjugate construction in EXCLUSION.md. A zero adjugate gives zero comparison equations and creates no division. Use just column zero from each adjugate. Reduce the three weight comparison coefficients and their products with monomials through degree two by the rational Gröbner basis of the five minors. In fast.py the 30 rows on 18 monomials have rank 18, including a constant pivot. This excludes 3380.

## 4470

The full defect is three and the $A$ defect is two. Let $q(t)=t^4+ut^3+vt^2+wt+d$ have as roots the four distinct axis abscissae. Reduce residuals modulo $q$ to coefficient rows in increasing powers through three. Evaluation on all four axes is an invertible Vandermonde change of basis. Thus the full determinant and all local three-row minors vanish.

Fix one axis $x$. On the other three axes $y$ the row $K_A(x,y)$ is the negative of the corresponding correction row. It and any two local residual rows have joint rank at most two there. The polynomial $q(y)/(y-x)$ vanishes at those three axes and is nonzero at $x$. Append its coefficient row

$$ (x^3+ux^2+vx+w,\ x^2+ux+v,\ x+u,\ 1) $$

to the three coefficient rows above. Their four-row determinant vanishes by evaluating on all four axes and expanding along the appended row. Thus the remainder in $x$ modulo $q$ is zero. For the three choices of residual pair this gives twelve coefficients. four.py computes a unit ideal over the rationals from these coefficients, the four local minors and the full determinant. The local equations alone give a proper ideal, so this test does not settle 4471.

## 1391, 2291 and 3191

Each has full defect two and contains a center and at least two orbits of a common special type. Use the $4\times3$ matrix of residuals on this triple. As in the six-general-orbit argument of degree19/PROOF.md the first three rows have rank two, by the gcd test at the center. All four maximal minors vanish. Divide out $xy(x-y)$ where $x,y$ are distinct positive abscissae of the same type. Apply the degree-19 center calculation to the first three rows and the first column of their adjugate. Divide the resulting equation by $(x-y)^2$. For each special type pairs23.py verifies that this equation and the divided minors generate the unit ideal over the rationals. This excludes all three patterns without dividing by any cofactor.
