# Degree 19: excluding 64 nodes by comparing two kernels

This is the intermediate 64-node exclusion. See PROOF.md for the subsequent 65-node exclusions and final bounds.

The earlier enumeration in higherDegrees/RESULTS.md leaves one configuration at 64, with three axis, three diagonal and five general orbits, and no center. The case of four general orbits was separately excluded at 64 by the nonzero first-moment mismatch in signed19.py. Here we exclude the remaining configuration. This proof uses signed weights and does not assume interiority.

## Two rank constraints on the same triple

Set $s=x^2+y^2$, $A=(x^2-y^2)^2$, $B=4x^2y^2$. Use normalized area $L$ and normalized orbit weights $\omega_i$. Work with the following two multipliers:

| multiplier $f$ | invariant basis $v$ through degree | dimension | contributing orbits |
|---|---:|---:|---:|
| 1 | 4 | 9 | 11 |
| $A$ | 3 | 6 | 8 |

Degree here is half ordinary degree. As in extend.py, the basis elements of degree $d$ are $s^{d\bmod 2}A^{\lfloor d/2\rfloor-j}B^j$. Let $u_+$ be the next homogeneous column, of length three in either case. Define

$$G=L(fvv^T),\quad R=u_+-L(fu_+v^T)G^{-1}v,\quad K(i,j)=v_i^T G^{-1}v_j.$$

If $V$ is the matrix of basis evaluations and $W$ the diagonal of $\omega_i f_i$ on contributing orbits, then $G=VWV^T$ is invertible. Exactness gives $VW R_{\rm eval}^T=0$. In addition $VW(W^{-1}-V^T G^{-1}V)=0$. Thus every row of the residual evaluation matrix and every row of the latter symmetric difference belong to a common two-dimensional space. Restricting their entries to the three axes preserves the upper bound of two on their joint rank. This argument does not require either residual matrix to have rank exactly two.

## Eliminate weights without dividing by a residual

Let $a_i$ be the three distinct axis values of $s$, and write $q(x)=\prod_i(x-a_i)=x^3+u x^2+v x+w$. Below $v$ in a scalar formula is the coefficient of $x$ in $q$. Put $b(x)=(1,x,x^2)^T$. Reduce each axis residual modulo $q$ to form $M b(x)$, and reduce the restricted kernel in both arguments to $b(x)^T H b(y)$. Necessarily $\det M=0$ in each block, by invertibility of the Vandermonde matrix.

Take any column $c$ of $\operatorname{adj}M$. If $M$ has rank less than two this column is zero. Otherwise it is in the kernel of $M$, and the corresponding vector $\lambda$ with $\sum_i b(a_i)\lambda_i=c$ annihilates all rows in the restricted joint row space. In both situations the following identity holds for each axis:

$$\frac{\lambda_i}{\omega_i f_i}=b(a_i)^T Hc.$$

Lagrange interpolation gives

$$q'(a_i)\lambda_i=b(a_i)^T Jc,\qquad J=\begin{pmatrix}v&u&1\\u&1&0\\1&0&0\end{pmatrix}.$$

Define $N_f=J\operatorname{adj}M_f$ and $P_f=H_f\operatorname{adj}M_f$. Since $A=a_i^2$ on each axis, for every pair of columns $j,k$ the polynomial

$$[b(x)^TP_1]_j[b(x)^TN_A]_k-x^2[b(x)^TP_A]_k[b(x)^TN_1]_j$$

vanishes at all three roots of $q$. Each of its three remainder coefficients must be zero. Thus there are two determinant equations and 27 compatibility equations in the three scalar coefficients of $q$.

## Rational certificate

triple.py generates the equations from the two kernels. exclude64.py computes a rational Gröbner basis of the two determinant equations only. It reduces the 27 compatibility equations modulo this ideal and clears constant denominators and contents. It then reduces their products by $u,v,w$ the same way. These are all necessary equations. The resulting 108 rows have **51 monomial columns and rational rank 51**, including the constant column. The checker also explicitly tests the final nonzero row for constant support. A common zero would force $1=0$. This is an exact rational contradiction, independent of the experimental finite-field probe.

Run from this folder with Python and assertions enabled:

~~~text
python -m pip install -r requirements.txt
python exclude64.py
~~~

The proof is a supplement to the earlier enumeration. The four remaining configurations at 65 nodes, in the order (axis, diagonal, general, center), are (1,3,6,1), (2,2,6,1), (3,1,6,1), and (3,3,5,1).
