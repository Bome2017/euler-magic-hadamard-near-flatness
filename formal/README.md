# Lean verification

The Paley calculation uses Lean 4.32.2 and its bundled standard library. The pinned Lake manifest has zero external packages. With that toolchain installed, run the following from the repository root.

```sh
python3 formal/audit_paley.py
```

This builds the `Paley12` library, replays its declarations with Lean’s kernel checker, prints the axioms for every public theorem, and compares six computed data fields with the differential JSON certificate. The toolchain details in [the retained run](paley-audit.txt) identify the build environment. Direct commands from `formal/` are

```sh
lake build Paley12
lake env leanchecker -v Paley12
lake env lean Audit.lean
lake env lean --run Export.lean
```

The Paley audit covers `Paley12.lean`. The two further modules below cover the paired construction.

## Theorems

The declarations below are in `HadamardEuler.Paley12`. [Paley12.lean](Paley12.lean) contains their exact statements and proofs.

| Declaration | Statement |
|---|---|
| `square11_spec` | The five listed residues are exactly the nonzero squares modulo 11. |
| `hadamard_signs`, `hadamard_gram`, `hadamard_skew_form` | Every entry of the indexed Paley matrix is ±1, $HH^T=12I$, and $H+H^T=2I$. |
| `base_energies` | The main and reversal diagonal square sums of $H$ both equal 12. |
| `jacobian_pivots`, `jacobian_minor` | On generators $E_{01},E_{02}$, the two energy rows have values (−8,−8) and (−8,8), with determinant −128. |
| `energy_rows_independent` | For rational $x,y$, if $xJ_0(E_{ab})+yJ_1(E_{ab})=0$ for every $0\leq a<b<12$, then $x=y=0$. |
| `tangent_skew`, `tangent_in_kernel` | The supplied integer matrix $A$ is skew and both energy slopes vanish on it. |
| `slopes_match_table` | For each of the 144 row-major cells the tabulated integer equals the slope computed from $A,H$. |
| `slopes_separate` | For all distinct cells $p,q\in\mathrm{Fin}(144)$, their computed slopes differ. |
| `comparison_outside_energy_span` | For every such pair and rational $x,y$, the comparison slope and $xJ_0+yJ_1$ disagree on some integer skew direction. The proof evaluates at $A$. |

The squared-entry coefficient used here is $4H_{ij}(BH)_{ij}$ for the raw Hadamard chart. The chart derivative and the factor of 12 for unit-orthogonal normalization are derived in [the differential notes](../differential/README.md). The interface to the analytic argument consists of the exact finite algebraic results above. The [Python checker](../differential/check_certificate.py) separately verifies the 64 kernel basis vectors and all 10,296 supplied three-column minors. Lean proves separation for all pairs from the common tangent.

Every finite calculation in the proofs uses kernel reduction. The two rational-algebra proofs also use Lean’s `grind` tactic, whose output is kernel checked. The axiom report’s union is `propext`, `Classical.choice`, and `Quot.sound`. The JSON export is an auxiliary numerical comparison. Kernel verification uses the explicit typed matrices and theorems in the Lean source.

## Paired-rotation family

[Curve12.lean](Curve12.lean) imports the same indexed Paley matrix and defines the paired construction from the two explicit matchings and the cyclic vertices $(1,5,8,7,2,9)$. Its proofs are in `HadamardEuler.Curve12`.

| Declarations | Kernel-checked statement |
|---|---|
| `orders_are_permutations`, `flat_gram` | The row and column reorderings are bijections of the twelve indices. The permuted matrix has row Gram $12I$. |
| `all_tiles_rank_one`, `tile_sign_factorization` | Each of the 36 reversal-paired tiles has a nonzero pivot and vanishing determinant. It equals $h(1,u)^T(1,v)$ with $h^2=u^2=v^2=1$. |
| `frequency_values`, `diagonal_edge_orientation` | The six row frequencies are $(6,13,15,9,11,10)$ and the signed column frequencies are $(-4,3,1,-5,-7,8)$. Multiplying each signed column frequency by the two diagonal tile signs gives the next cycle vertex minus the current one. |
| `jets_match`, `jets_in_order`, `jets_separate` | For each actual cell, the sign-adjusted frequencies $(x,y)$ give the coefficient pair $(4(x+y),16xy)$. The tabulated pairs match the computed values and distinct cells have distinct pairs. |
| `linear_pair_statistics`, `tied_pair_statistics` | Among all unordered pairs, 10,106 have unequal linear coefficients, with minimum absolute difference 4. The other 190 have the same linear coefficient, with minimum absolute quadratic difference 32. |
| `linear_profile` | Exactly 46 distinct linear coefficients occur, ranging from −92 to 92. |

From the repository root, run

```sh
python3 -B formal/audit_curve.py
```

The audit checks the axioms for every public theorem in the module, replays the module through `leanchecker`, and compares 14 computed fields with [the curve certificate](../constructions/order12_curve.json). The export includes all 144 ordered quadruples $(x,y,4(x+y),16xy)$. [A recorded run](curve-audit.txt) includes the certificate hash. The curve module certifies signs, orderings and finite coefficient calculations. The expansion of the actual curve and its rational parameter exceptions are established separately in [the construction verification](../constructions/independent.md).

## Unit-circle and diagonal identities

[TileIdentities.lean](TileIdentities.lean) proves eleven public theorems in `HadamardEuler.Tiles`. A `Circle` consists of two rational coordinates with a proof that their squares sum to one. Multiplication and conjugation preserve this constraint.

| Declarations | Kernel-checked statement |
|---|---|
| `rotatedPlus`, `rotatedMinus`, `mainTile`, `reverseTile` | Squaring a rotated signed coordinate and summing the two opposite squares in a factored tile give the stated polynomial identities. |
| `orientedEdge`, `edgeRotationProduct` | With endpoints $u=e^{i\alpha}$ and $v=e^{i\beta}$, the two edge rotations $uv,\bar u v$ give a product of doubled-angle sine coordinates equal to $\sin^2(2\beta)-\sin^2(2\alpha)$. |
| `mainEdgeValue`, `antiEdgeValue` | Each oriented tile contributes two plus or minus twice the difference of those endpoint squares. |
| `diagonalCycle`, `sixMain`, `sixAnti` | For six arbitrary rational circle points, each sum of the six factored main or reverse edge energies around the cycle equals 12. |

Run the following in `formal/` with the pinned toolchain.

```sh
lake build TileIdentities
lake env leanchecker -v TileIdentities
lake env lean AuditTile.lean
```

The [combined replay](../verify.py) covers all three modules. The written proof supplies the assignment of these unit-circle factors to the actual matrix, the Gaussian rational-root argument, denominator clearing and the analytic inequalities.

## Rational secant continuation

[Secant.lean](Secant.lean) proves nine declarations over the rationals. They include the secant coefficient cancellation with a nonzero denominator, finite dot-product and energy expansions, the common Gram entry after correction, both diagonal energies under the stated cross-term hypotheses, a rank-one tile cross identity, and first-order algebra. Run `python3 -B formal/audit_secant.py` from the root for the pinned build, kernel replay, source scan and axiom report. The concrete order-12 and order-20 matrix hypotheses are established by the [geometric proof](../linear_floor/THEOREM.md) and the [exact polynomial identity checks](../linear_floor/polynomial_identities.py); their separation constants are checked by the [independent exact derivative verifier](../linear_floor/verify.py).
