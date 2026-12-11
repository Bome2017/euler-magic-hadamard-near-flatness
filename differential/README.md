# Exact differential calculation at the order-12 Paley matrix

The two diagonal energy defects have independent differentials. Their common tangent kernel has dimension 64. It contains the integer skew matrix `tangent_skew_matrix` in [the certificate](paley12_differential.json). In this direction all 144 squared entries have distinct derivatives. The smallest gap is 4 for the unnormalized matrix and 1/3 for the orthogonal normalization.

## Conventions

Use zero-based indexing. Index 0 denotes infinity and indices 1 through 11 represent residues 0 through 10 modulo 11. The matrix $H$ has diagonal entries +1, row 0 all +1, column 0 equal to −1 off its diagonal, and finite off-diagonal entries $H_{a+1,b+1}=\chi(b-a)$, where $\chi$ is the quadratic character modulo 11. It satisfies $HH^T=12I$.

The 66 skew generators $E_{ab}$, ordered lexicographically for $0\leq a<b<12$, have entries +1 at $(a,b)$ and −1 at $(b,a)$. Write $A=\sum_{a<b} x_{ab}E_{ab}$ and

$$
M(t)=(I+tA)(I-tA)^{-1}H.
$$

The derivatives below use $M(0)=H$. For $Q(t)=M(t)/\sqrt{12}$, divide every squared-entry derivative, energy derivative and directional gap by 12. The direction $A$ is the same for both normalizations.

## Jacobian and separation

The Cayley chart gives $M'(0)=2AH$. The squared-entry linear form at cell $(i,j)$ is therefore $F_{ij}(A)=4H_{ij}(AH)_{ij}$. The main defect is $\sum_i M_{ii}^{2}-12$, and the reversal defect is $\sum_i M_{i,11-i}^{2}-12$. Both vanish at $H$. Their differentials form the rows of $J$.

| Generator | Main | Reversal |
|---|---:|---:|
| $E_{0,1}$ | −8 | −8 |
| $E_{0,2}$ | −8 | +8 |

These two columns have determinant −128. Rank-nullity gives a 64-dimensional rational kernel. For each free column the producer solves for the two pivot coordinates and divides the resulting integer null vector by the gcd of its entries. The checker verifies annihilation by both rows and rational rank 64 of the resulting basis.

Flatten cells by $a=12i+j$. For each of the 10,296 pairs $a<b$, the certificate gives a third generator column $k$ for which $J_0,J_1,F_a-F_b$ have a nonzero determinant in the two pivot columns and column $k$. Thus no comparison row belongs to the row span of $J$.

For a simultaneous witness, express every difference on the kernel basis. Assign the basis coefficients in order. At each coordinate the producer considers precisely the pairs whose *last* nonzero restricted coefficient occurs there. Each such pair forbids at most one integer coefficient. The producer takes the first admissible integer in the order $0,1,-1,2,-2,\ldots$. All later coefficients leave these comparisons fixed. The resulting matrix has maximum absolute entry 207. The 144 raw derivatives range from −1380 to 1444, with minimum absolute pairwise gap 4. The JSON stores the tangent, all 144 derivatives and every signed directional gap.

## Replay

From the repository root with Python 3.10 or newer, run

```sh
python3 differential/check_certificate.py
python3 -B differential/test_certificate.py -v
```

The checker uses the standard library and imports no producer code. It derives each entry-square Jacobian column independently by evaluating a cleared, degree-at-most-four polynomial on a single coordinate rotation. The standard fourth-order centered formula

$$
P'(0)=\frac{P(-2)-8P(-1)+8P(1)-P(2)}{12}
$$

is an exact identity for these quartics. Here $P(t)=((1+t^2)M(t)_{ij})^2$ for $A=E_{ab}$. Clearing the denominator preserves the derivative at zero. The checker also calculates the final directional derivatives directly from the full matrix product $AH$, recomputes the rank over the rationals, checks every row-span minor by the determinant permutation formula, and checks every directional gap. The tests exercise a corrupted Hadamard matrix, two dependent energy rows, a nonzero kernel tangent that fails separation, and a corrupted minor.

To reproduce the certificate without overwriting the distributed copy, run

```sh
tmp=$(mktemp)
python3 differential/build_certificate.py "$tmp"
cmp differential/paley12_differential.json "$tmp"
rm "$tmp"
```

The JSON fields `tangent_skew_matrix`, `tangent_generator_coordinates` and `entry_square_derivative_vector` are directly usable lists of integers. `unordered_pair_certificates` stores one row per pair, with its five field names recorded in `pair_columns`.
