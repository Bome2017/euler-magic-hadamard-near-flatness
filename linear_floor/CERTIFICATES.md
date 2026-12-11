# Replaying the matched-block certificates

Run from the project root with Python 3.10 or later and assertions enabled.

~~~sh
python3 -B linear_floor/build.py
python3 -B linear_floor/verify.py
~~~

The builder reproduces both JSON files byte for byte. Each file contains the Paley row and column pair lists in the order actually used, the cyclic endpoint multipliers, matched blocks and signed quarter turns, all energy slopes in matrix order, and a complete primitive integer witness at $t=10^{-7}$. Row and column slots within a block use $(i,n-1-i)$. Rotation matrices have first row $(\cos,\sin)$. The order-20 Gram scalar in the primitive sample has 1,598 decimal digits. [Order 12](order12.json) · [Order 20](order20.json) · [General construction and proof](THEOREM.md)

The matching search assigns two eligible columns to each pair of row blocks. The code enumerates the four quarter turns separately on each matched edge and takes the one giving the largest contribution to the main-diagonal mixed product at zero. The vertices are $d_i=c+i(i+1)/2$. For a matched pair $(p,q)$, the row velocities divided by two are $a_q+h$ and $a_p-h$, where $a_j=d_j+d_{j+1}$. The chooser excludes offsets for which $a_p+a_q$ is a difference of two signed column velocities. It then takes the first positive integer $h$ whose signed row and column sums avoid every previously occupied sum, including collisions within the new pair. Direct differentiation of the full matrices checks the slope at every cell independently of the velocity selection rule. The supplied Paley pair lists determine the input tiles. The column ordering, correction, vertex and matching data in these certificates were computed for this construction.

Write $e=Y_{ij}^2/(1+z^2)$ for raw normalized energy, $F=\max|e-1|$, and $\Delta=\min|e_i-e_j|/n$. Prescribed efficiencies in the following table use $\varepsilon=(S+1)|t|$, where $S$ is the largest absolute energy slope. Each finite number below is rounded from the rational value stored in the certificate.

| Order | $B(0)$ | $S$ | Distinct slopes | Minimum slope difference | $F$ at $10^{-7}$ | $\Delta$ at $10^{-7}$ | Prescribed efficiency at $10^{-7}$ | Limit of prescribed efficiency |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 8 | 532 | 144 | 4 | 0.00005320024 | $3.33033\times10^{-8}$ | 0.5361014 | $22/41$ |
| 20 | 6 | 1600 | 400 | 4 | 0.0001600018 | $1.98573\times10^{-8}$ | 0.4948830 | $798/1601$ |

## Integer example for a prescribed window

Run this from the repository root with the framework dependencies installed. The denominator choice enforces both the certified parameter radius and the strict prescribed window. Either order can be selected.

```python
from fractions import Fraction as Q
from math import ceil
import json
from pathlib import Path
from linear_floor.verify import flat_data, matrices_at
from framework.family import measure_point

n, epsilon = 20, Q(1, 10**8)
certificate = json.loads(Path(f"linear_floor/order{n}.json").read_text())
radius = Q(certificate["uniform_window"]["radius"])
b = certificate["asymptotic"]["prescribed_epsilon_over_abs_t"]
t = Q(1, max(ceil(1/radius), ceil(b/epsilon)))
H, orientation = flat_data(certificate)
_, Y, _, _, _ = matrices_at(certificate, H, orientation, t)
point = measure_point(Y, epsilon)
assert point["proper"] and point["nonzero"] and point["in_prescribed_open_window"]
assert point["delta"] >= 3*t/n
M, gamma = point["primitive"], point["primitive_gram"]
```

## Interval bounds in the JSON

The field `uniform_window` uses an entrywise bound on the rational functions. It certifies $\Delta\ge 3|t|/n$ and $F<(S+1)|t|$ on $0<|t|\le10^{-9}$ at order 12 and $0<|t|\le10^{-10}$ at order 20. The finite samples at $10^{-7}$ are checked directly by exact arithmetic. [Builder](build.py)

To reproduce these inequalities, let $d=\max|d_i|$, $h=\max|h_j|$, $r$ the trial radius, $L=2(4d+h)$ and $T=4(4d^3+h^3)r$. Each cell of $X$ or $Z$ is a signed product of two factors of the form $\cos(u)\pm\sin(u)$. The two angles involve at most four vertex terms and one matching term in total. For $u=2\arctan(kt)$, one has $|u'|\le2|k|$ and $|u''|\le4|k|^3r$ on this interval. Bounding each sine–cosine factor and each of its first two angle derivatives by 2 gives

$$
 |X_{ij}|,|Z_{ij}|\le4,\qquad |X'_{ij}|,|Z'_{ij}|\le S_1=4L,\qquad |X''_{ij}|,|Z''_{ij}|\le S_2=4(L^2+T).
$$

Put $C=S_1^2+4S_2$. The remainder after the linear term of $X_{ij}^2$ is at most $Ct^2$. Its sum over the main diagonal has vanishing linear term, so the correction numerator is at most $nCt^2$ in magnitude. The mixed denominator satisfies $|B|\ge b=B(0)-8nS_1r$, which is positive at the stored radii. Thus $|z|\le Ut^2$ with $U=nC/(2b)$. Expanding $(X_{ij}+zZ_{ij})^2/(1+z^2)$ shows that the common energy remainder is bounded by $Kt^2$ with $K=C+32U+32U^2r^2$. The checker selects the first decimal radius satisfying $2Kr\le1$ and $(S+1)r<1$. Two distinct energies therefore differ by at least $(4-1)|t|$, and each energy is positive. The certificates store $b,U,K$ as exact rationals.
