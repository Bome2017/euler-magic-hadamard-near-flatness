# A rational linear separation floor at orders 12 and 20

For each of the two orders there is an explicit rational matrix curve through a sign Hadamard point. Its two magic diagonal energies agree with its positive Gram scalar. All normalized cell energies have different first derivatives. Consequently arbitrarily small prescribed flatness windows contain proper, nonvanishing primitive integer Euler matrices whose minimum square gap is bounded below by a positive constant times the window width.

| Order $n$ | Distinct cell slopes | $L=\max \lvert s_{ij}\rvert$ | Least slope difference $g$ | $\lim\Delta/F$ | Limiting actual-span efficiency |
|---|---:|---:|---:|---:|---:|
| 12 | 144 | 532 | 4 | $1/1596$ | $143/266$ |
| 20 | 400 | 1600 | 4 | $1/8000$ | $399/800$ |

The slopes here are for $e_{ij}=nY_{ij}^2/\gamma$; $\Delta=\min|e_i-e_j|/n$. The two orders use different column orderings and matching data. The [certificate builder](build.py) and [independent verifier](verify.py) reconstruct the actual entries. The proof below identifies the rational functions and gives a punctured interval on which positive separation is guaranteed. Examples at individual parameters are additional checks.

## A sufficient condition on the Hadamard matrix

Let $n=2m$, with $m$ even and $m\ge4$. Take paired rows and columns putting opposite members in slots $j,n-1-j$. Assume that every sign tile is rank one. Write its factorization as
$$
 H_{pj}=h_{pj}(1,u_{pj})^{\mathsf T}(1,v_{pj}),\qquad h_{pj},u_{pj},v_{pj}\in\{-1,1\}.
$$
Subscripts $pj$ in this formula denote whole tiles. Allow a reordering of the column pairs. Suppose the row pairs, viewed as $m$ blocks, admit a perfect matching $p\leftrightarrow q$ such that
$$
 v_{p,j}=-v_{q,j}\quad(j=p,q).
$$
For each matched edge choose an oriented signed quarter-turn $O\in\{I,J,-I,-J\}$, with $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. Assemble a block matrix $K_0$ by $K_{pq}=O$, $K_{qp}=-O^{\mathsf T}$, with zeros elsewhere. The last hypothesis is the finite sign test
$$
 B_0=\sum_i(K_0H)_{ii}H_{ii}\ne 0 .
$$
These are sufficient hypotheses. The basic rank-one paired existence theorem requires neither the block matching nor the sign test. No assertion that all Hadamard matrices satisfy either set of hypotheses is needed.

## Exact rational secant

Write $G(\xi)=\left(\begin{smallmatrix}\cos\xi&\sin\xi\\-\sin\xi&\cos\xi\end{smallmatrix}\right)$. Start with the cyclic solution $Z=LHR^{\mathsf T}$, taking endpoint angles $\phi_j(t)=2\arctan(d_jt)$. In row block $j$ use $\alpha_j=\phi_j+\phi_{j+1}$ and in column block $j$ use $\beta_j=u_{jj}v_{jj}(\phi_{j+1}-\phi_j)$. Indices are cyclic. Every rotation is rational in $t$. The contribution to the main diagonal in block $j$ is
$$
 2+\cos(4\phi_j)-\cos(4\phi_{j+1}).
$$
The reverse has opposite correction, hence each energy equals $n$. Also $ZZ^{\mathsf T}=nI$.

In each matched edge replace $O$ in the definition of $K_0$ by $G(2\arctan(h_e t))O$ in position $pq$ and put the negative transpose in position $qp$. The resulting matrix $K$ is skew and orthogonal for every real $t$. Set $X=KZ$. Thus $XX^{\mathsf T}=nI$ and $XZ^{\mathsf T}+ZX^{\mathsf T}=0$. The initial value $X(0)=K_0H$ is a signed row permutation of the reordered Hadamard matrix.

Write $M(P)=\sum_i P_{ii}^2$, $A(P)=\sum_iP_{i,n-1-i}^2$. The diagonal and antidiagonal together visit all four cells of each diagonal tile exactly once. Each diagonal tile of $X$ is a rotated tile from $Z$ and has squared Frobenius norm four. Hence $M(X)+A(X)=2n$. For the mixed terms, the tile of $X$ in position $pp$ was taken from $qp$. Its right vector and the right vector in tile $pp$ of $Z$ have the same right rotation. Their inner product is zero because $1+v_{qp}v_{pp}=0$. Thus the Frobenius inner product vanishes on each diagonal tile; the mixed main and reverse sums cancel.

Set $B=\sum_i X_{ii}Z_{ii}$ and $D=M(X)-n$. On the rational chart $B\ne 0$ define
$$
 \lambda=-\frac{D}{2B},\qquad Y=X+\lambda Z,\qquad \gamma=n(1+\lambda^2).
$$
Then $YY^{\mathsf T}=\gamma I$. The main energy defect of $Y$ is $D+2\lambda B=0$. The sum of the two diagonal energies is $2n(1+\lambda^2)$, proving the reverse identity as well. This is an identity of rational functions. Clearing denominators in $Y(t)$ at rational $t$ gives an integer matrix. Division by the entry gcd makes it primitive and preserves $F$ and $\Delta$. The explicit Gram scalar avoids any need for a rational square root.

At zero the two diagonal cells of an $X$ tile have energy sum $2$ plus a signed product of two sine factors vanishing at zero. Indeed $O$ changes only the initial signs and their order; the two effective row and column angles start at zero modulo $\pi/2$. Thus $D(0)=D'(0)=0$. Since $B(0)=B_0\ne0$, $\lambda=O(t^2)$. Each $e_{ij}=Y_{ij}^2/(1+\lambda^2)$ has the same constant and linear coefficients as $X_{ij}^2$. This preserves the first derivative produced by moving rows between matched blocks.

## Choosing separating velocities

Put $a_j=d_j+d_{j+1}$ and $b_j=u_{jj}v_{jj}(d_{j+1}-d_j)$. In a matched edge put $A_p=a_q+h_e$ and $A_q=a_p-h_e$. The four raw energy slopes of tile $ij$ in $X$ are
$$
                    4(\pm A_i\pm b_j).
$$
All four independent sign choices occur. This follows by squaring the rotated rank-one tile and differentiating its two factors at zero. The signs and the quarter-turns permute the four choices.

Distinctness of these $4m^2$ numbers can always be achieved under the preceding matching and sign hypotheses. Choose $d_j=M+5^j$, with $M>5^{m-1}$. Then the absolute $b_j$ are nonzero and pairwise distinct, including the closing edge, and $a_p+a_q>2\max_j |b_j|$. Consider any two signed sums as affine functions of the independent $h_e$. If the row blocks belong to different matched edges, the functions have different linear parts. Within a single row block, equality either specifies a proper affine hyperplane or the equal column term and identical sign choice. For the two different row blocks on one edge, cancellation of the $h_e$ coefficient requires opposite row signs. Equality would then require $a_p+a_q$ to be a signed sum of two column rates, excluded by the strict inequality. Finitely many proper affine hyperplanes cannot cover the integer lattice. The actual certificates use smaller integer rates and verify all ordered slopes directly.

## From first derivatives to a prescribed window

Let $s_{ij}=e'_{ij}(0)$, $L=\max|s_{ij}|$ and $g=\min_{a\ne b}|s_a-s_b|>0$. Finiteness and analyticity give
$$
 F=L|t|+O(t^2),\qquad \Delta=(g/n)|t|+O(t^2).
$$
The slopes occur in opposite pairs, so the realized span of $e$ is $2L|t|+O(t^2)$. Hence the limiting efficiency relative to the actual span is $(n^2-1)g/(2L)$. For the prescribed window $\varepsilon=b|t|$ with any fixed $b>L$, strict containment holds near zero and $\Delta/U_n(\varepsilon)\to(n^2-1)g/(2b)$. For example $b=L+1$ gives limits $22/41$ and $798/1601$ at orders 12 and 20. These limits follow from the rational functions at every sufficiently small parameter.

An explicit common interval follows from the same finite data. Let $d=\max|d_j|$, $h=\max|h_e|$, $V=8d+2h$ and $W=16d^2+4h^2$. For $\psi(t)=2\arctan(kt)$ one has $|\psi'|\le2|k|$ and $|\psi''|\le4k^2$. In a cell of $X$ or $Z$, the sum of the two angular speed bounds is at most $V$ and that of the angular acceleration bounds is at most $W$. Each cell is a signed product of two factors $\cos\xi\pm\sin\xi$. Each factor and its first two derivatives with respect to its angle have magnitude at most $\sqrt2$. Thus each cell has magnitude at most $2$, first derivative at most $2V$, and second derivative at most $2(V^2+W)$. Put
$$
 T=8V^2+4W,\quad C=T(1+10n/|B_0|),\qquad
 r=\min\{ |B_0|/(16nV),\,1/(2C)\}.
$$
Taylor's inequality bounds the error of a linear approximation to one $X$ square by $Tt^2$. Thus $|D|\le nTt^2$ and $|B-B_0|\le 8nV|t|$. On $|t|\le r$ it follows that $|\lambda|\le nTt^2/|B_0|$. Direct expansion gives $|e_{ij}-X_{ij}^2|\le10|\lambda|$, using $|X|,|Z|\le2$ and $\lambda^2/(1+\lambda^2)\le|\lambda|/2$. Consequently $|e_{ij}-1-s_{ij}t|\le Ct^2$. For the two certificates, $g=4$, so on $0<|t|\le r$,
$$
 F\le (L+\tfrac12)|t|,\qquad \Delta\ge 3|t|/n .
$$
The original angle factors are nonsingular on the real line and $B\ne0$ on this interval. Continuity or the displayed upper bound with $(L+1/2)|t|<1$ also gives entrywise nonvanishing.

Given a real $0<\varepsilon<\min(1,(L+1)r)$, choose $q=\lceil (L+1)/\varepsilon\rceil$. Then $t=1/q$ lies in the certified interval, $F<\varepsilon$, and
$$
 \Delta\ge \frac{3\varepsilon}{n(L+1+\varepsilon)},\qquad
 \frac{\Delta}{U_n(\varepsilon)}\ge\frac{3(n^2-1)}{2(L+1+\varepsilon)}.
$$
For a larger positive tolerance one can use the matrix constructed for any smaller admissible window. This gives rational parameters, primitive integer specializations and a strictly positive prescribed-window separation floor in the limit. The result concerns the displayed signed and reordered flat points and the class covered by the hypotheses above.


The separate certificate bounds give the convenient decimal radii $10^{-9}$ and $10^{-10}$. For a polynomial identity replay use the common denominator $P=\prod_j(1+d_j^2t^2)^2\prod_e(1+h_e^2t^2)$. The numerators of $X$ and $Z$ after multiplication by $P$ have degree at most $5m$. Each quadratic base identity then has cleared degree at most $10m$. An identity verified at $10m+1$ distinct integers holds for all $t$ as a rational-function identity. The checker does this before dividing by $B$, so a zero of the secant denominator at an interpolation node would cause no omission. [Degree-bounded exact checker](polynomial_identities.py)
