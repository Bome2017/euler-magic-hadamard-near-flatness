# Finite-field certificate for the two exported Duet cubics

The two supplied models yield non-torsion rational points. This independent replay uses only their exported coefficients and point coordinates. Its output includes all twelve multiples of each point over the specified prime field. From the project root, with Python 3.9 or later and assertions enabled, run

~~~sh
python3 -B genus_one/reduction_101.py | diff -u genus_one/reduction_101.json -
~~~

The script checks the following identifications over $\mathbb Q$. Write $g_D(d)=(0,d)^{\mathsf T}G_D(0,d)$, and $\ell_D(d)=2G_{D,0,1:}\cdot d$, with the same convention for $A$. The cubic exported in each JSON is proportional to $f=g_D\ell_A-g_A\ell_D$. Its chosen group identity $O$ is the cross product of the two linear rows, up to projective scale. The reported $\tau$ is the third intersection of the tangent at $O$ with $f=0$. The displayed inverse projection takes $d$ to $[-g_D(d):\ell_D(d)d]$. It lifts $O$ to $[1:0:0:0]$, the flat matrix parameter, and lifts $\tau$ to a point on both quadrics projecting back to $\tau$. These are exact rational checks. [Order-12 export](../sources/duet/certificates/genus1_model_q11_seed3.json) · [Order-20 export](../sources/duet/certificates/genus1_model_q19_seed0.json)

Modulo 101 the checker expands the determinant $\det(xG_D-G_A)$ directly over permutations. Both leading coefficients are nonzero and both polynomials are coprime to their derivatives. It also checks smooth reduction of the plane cubic directly. The 18 products of its three partial derivatives with the six degree-two monomials span all 15 degree-four monomials. Hence the partials have no common projective zero even over the algebraic closure. This produces a smooth elliptic curve over the local ring at 101 with the integral section $O$.

| Matrix order | Pencil coefficients, constant first | $O\bmod101$ | $\tau\bmod101$ | $12\tau\bmod101$ |
|---:|---|---|---|---|
| 12 | 96, 49, 33, 58, 50 | (1,45,17) | (1,74,65) | (1,42,12) |
| 20 | 91, 56, 58, 96, 68 | (1,95,9) | (1,61,55) | (1,43,83) |

Write $U*V$ for the residual intersection with a secant or tangent. With the stated origin, $U+V=(U*V)*O$. The checker uses coefficients on the line rather than enumerating points. It verifies the cubic equation at every step and checks that all of $\tau,\ldots,12\tau$ are distinct from one another and from $O$ after reduction. Reduction at a good prime is a group homomorphism. Thus none of these rational multiples can equal $O$ either. Mazur's torsion theorem bounds the order of any rational torsion point by 12, so $\tau$ has infinite order and the rational rank is at least one in each case. The computation gives a lower bound for the rank. The matrix identities, tangent separation at the flat point, and approximation consequences have separate checks. [Checker](reduction_101.py) · [All reduced multiples and source hashes](reduction_101.json) · [Duet's characteristic-zero checker](../sources/duet/code/genus1_cert.py)
