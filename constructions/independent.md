# Independent certificate for the paired order-12 family

For the rational parameter $t$, let $\theta=2\arctan t$, $w=e^{i\theta}=(1+it)/(1-it)$ and $u=w^2$. The checker constructs the prime-11 Paley matrix, permutes its rows and columns using the prescribed 6+6 pair lists, and checks that every resulting $2\times2$ tile has rank one. Within every pair the first index is $p$ and the second is $11-p$. The left row-pair rotations use the signed frequencies $(6,13,15,9,11,10)$, and the right column-pair rotations use $(-4,3,1,-5,-7,8)$. It computes $M=LHR^{\mathsf T}$, using the rotation convention with first row $(\cos k\theta,\sin k\theta)$ and second row $(-\sin k\theta,\cos k\theta)$.

**Result.** At every finite real parameter, $MM^{\mathsf T}=12I$ and both magic diagonal square sums equal 12. For every rational $t$, all entries are nonzero. At every rational $t\notin\{-1,0,1\}$ the 144 squared entries are distinct. At the three exceptional parameters every squared entry equals one.

## Laurent coefficient check

Represent $2\cos k\theta=w^k+w^{-k}$ and $2\sin k\theta=-i(w^k-w^{-k})$. Multiplying out each tile gives $4M$ with coefficients in $\mathbb Z[i][w,w^{-1}]$. The code forms all 144 row inner products and compares their complete coefficient dictionaries with the entries of $192I$. It separately squares every entry, groups the even powers in $u=w^2$, and checks the complete polynomial for each of the two diagonal sums. These checks use integer pairs for Gaussian integers throughout.

For a tile with signed row frequency $a$ and signed column frequency $b$, its row and column signs give four signed pairs $(x,y)$ with $x=\pm a,\ y=\pm b$. They give all 144 signed pairs, one per cell, with different row and column absolute frequency sets. The independent tile multiplication verifies
$$
 E_{x,y}=M_{ij}^2=(1+\sin(2x\theta))(1+\sin(2y\theta)).
$$
Equivalently $4E_{x,y}=[2-i(u^x-u^{-x})][2-i(u^y-u^{-y})]$. In particular its top Laurent coefficient is a real unit. A symbolic difference of two such squared entries can be tested without evaluating any parameters.

## Exhaustive rational exceptions

The coefficient of the highest Laurent power in $4(E_{x,y}-E_{x',y'})$ belongs to
$$
 \{1,-1,2,-2,2i,-2i,4i,-4i\}
$$
for all 10,296 distinct unordered cell pairs. The checked counts are 9,536 coefficients of magnitude 1, 688 of magnitude 2 and 72 of magnitude 4.

There is also a direct explanation. Each leading exponent is $|x|+|y|$, with coefficient $\pm1$. Unequal exponents leave a single leading term. If the exponents agree and the signs differ, their difference has coefficient $\pm2$. If the leading terms cancel for different frequency pairs having the same sum, the largest remaining individual frequency is unique: equal largest frequency and equal sum would determine both absolute frequencies. The remaining mixed frequency $||x|-|y||$ is strictly below the larger individual frequency of its pair. Hence the top difference coefficient is $\pm2i$. If both absolute frequencies agree, the distinct signed pairs that cancel the mixed term reverse both signs and leave $\pm4i$ at the largest individual frequency. The disjoint row and column absolute frequency sets rule out an interchange of the two coordinates.

To apply this calculation, multiply by a power of $u$ to obtain an ordinary polynomial over the Gaussian integers. Suppose $u=A/B\in\mathbb Q(i)$ with $\gcd(A,B)=1$, $|u|=1$, and $u$ is a root. Clearing denominators shows that $B$ divides the leading coefficient, since $B$ and $A$ are coprime in the Euclidean ring $\mathbb Z[i]$. The only Gaussian prime possibly dividing these leading coefficients is $1+i$. If $B$ were a nonunit, its norm would be a positive power of 2. Since $|u|=1$, $A$ would have the same even norm, forcing $1+i$ to divide $A$ as well. Therefore $B$ is a unit and so is $A$. This proves that $u$ is a Gaussian unit.

At rational $t$, $w=(1+it)/(1-it)$ also lies in $\mathbb Q(i)$ with norm one. As $w^2=u$, a Gaussian unit $u$ forces $w$ to be a Gaussian unit by the same coprime-numerator/denominator argument. Among $1,-1,i,-i$, the value $-1$ is impossible for finite $t$, and the others occur exactly at $t=0,1,-1$. At these parameters $u=\pm1$, all sine factors vanish, and every square equals one. This proves the claimed exception set. The same leading-coefficient argument applied to $4E_{x,y}$ shows that a rational zero entry could occur only at those parameters. Direct evaluation excludes it there as well.

## Near the flat point and finite examples

Since $\sin(2x\theta)=4xt+O(t^3)$,
$$
 E_{x,y}=1+4(x+y)t+16xy\,t^2+O(t^3).
$$
The sum and product determine the unordered signed frequency pair, and the disjoint row and column frequency sets determine its ordering. The script finds 10,106 squared-entry differences with a nonzero linear coefficient and 190 whose first nonzero term is quadratic. The smallest nonzero absolute leading coefficients are 4 and 32 in the respective classes. Thus the local squared-entry gap is $32t^2+O(|t|^3)$ for $M$ and $(8/3)t^2+O(|t|^3)$ for $M/\sqrt{12}$.

The JSON also gives exact rational evaluations at $t=1/2$ and $t=1/1000$, including a common denominator, the minimum squared-entry gap and the maximum deviation from one. Each sample independently checks all row inner products, both diagonal sums and distinctness of all 144 positive squares. The matrix $M(t)$ has rational entries for rational $t$. Its Gram scalar is 12. The orthogonal normalization uses $1/\sqrt{12}$. A common polynomial denominator for the unnormalized matrix is $(1+t^2)^{23}$, from $\max |a|+\max |b|=15+8$.

Run from the project root with Python 3.9 or later.

~~~sh
python3 -B constructions/independent.py | diff -u constructions/independent.json -
~~~
