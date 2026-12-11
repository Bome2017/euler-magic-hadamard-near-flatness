# Exact replay at orders 44, 60 and 68

The attached ChatGPT checker and the complementary rational reconstruction both pass against Duet commit `5aa0d9ef70ac25d9cb49d4ea08addeff99b7a6f9`. All three cases use seed 0 and density 0.3. The first number in each input filename is the Paley prime. Each JSON contains a skew matrix, a primitive integral plane cubic, projective points and a result summary. [Supplied checker](../../sources/chatgpt/hadamard_euler_genus_one_modular.py) · [Duet certificates](../../sources/duet/certificates/) · [Independent cross-check](crosscheck.py)

From the project root, with Python 3.10 or newer, run

~~~sh
python3 -B sources/chatgpt/hadamard_euler_genus_one_modular.py sources/duet/certificates | diff -u genus_one/large_orders/supplied.log -
python3 -B genus_one/large_orders/crosscheck.py | diff -u genus_one/large_orders/records.json -
~~~

Both checks use the standard library. The supplied file is byte-identical to the attachment, SHA-256 `39467bd24e3050f26ab57c839ece5c30afe0f4c7dd54d4ede63f452a8ac91bc3`. An invocation without a directory uses regenerated seeds and hardcoded residues. Supplying the directory as shown also compares the records with the pinned Duet inputs. [Replay log](supplied.log) · [Exact fractions, input hashes and all 36 reduced multiples](records.json)

| Matrix order | Paley prime | Reduction prime | Distinct tangent scores | Centered tangent efficiency, rounded | Actual-span tangent efficiency, rounded |
|---:|---:|---:|---:|---:|---:|
| 44 | 43 | 10000019 | 1,936 | 0.000248100881 | 0.000263820597 |
| 60 | 59 | 10000103 | 3,600 | 0.000234838897 | 0.000251506793 |
| 68 | 67 | 10000141 | 4,624 | 0.000160684101 | 0.000161267042 |

## What the checks establish

* The supplied checker validates primality, integer Hadamard Gram, the exact regenerated skew input, invertibility of the reduced Cayley denominator, reduced orthogonality, the squarefree degree-four pencil, the flat chart, and distinctness of every tangent score in the finite field. It computes the tangent third point and twelve reduced multiples. In certificate-directory mode its direct file comparisons are the entire skew matrix, the cubic up to scale modulo the prime, and the tangent point up to projective scale modulo the prime. It compares the reduced origin and chart value with its own embedded expectations.
* The complementary checker reconstructs the rational Cayley matrix from the archived skew matrix by fraction-free integer elimination, verifies its Cayley and orthogonality identities and the quaternion skew, square and anticommutation identities exactly, and recomputes both quadratic forms. Over the rationals it checks that the exported cubic is their projection up to scale, the archived origin is the cross product of the two linear parts, and the archived point is exactly the residual tangent intersection there. It checks the stored rational chart value at the original integral coordinates, the inverse projection at the origin and tangent point, the exported order/prime, seed and density metadata, and consistency of the hypothesis flags.
* The origin is the identity for the plane-cubic group law. If the two quadrics are written as $a_0\ell_D(d)+g_D(d)$ and $a_0\ell_A(d)+g_A(d)$, the projected cubic is $g_D\ell_A-g_A\ell_D$. The chart sends $d$ to $[-g_D(d):\ell_D(d)d]$. The checked cross product makes both linear forms zero at $O$, and the nonzero value of $g_D(O)$ sends $O$ to the Hadamard parameter $[1:0:0:0]$. The residues 4850439, 9039410 and 8560762 in the supplied output use a reduced representative with first coordinate one. The archived `qD_O` uses integral projective coordinates. The complementary output applies the required square rescaling.
* The squarefree determinant pencil gives a smooth complete intersection of quadrics in odd characteristic. The complementary checker also verifies smoothness of each specific projected plane cubic over the algebraic closure of the residue field. Its three partials times all six degree-two monomials span the entire 15-dimensional space of degree-four forms. Consequently they have no common projective zero. The chosen rational origin gives a good-reduction elliptic curve. Computing the group law on the archived cubic with that origin gives twelve distinct reduced multiples, all different from the identity. A rational multiple equal to the identity would reduce to the identity. Mazur's torsion theorem therefore gives infinite order for the rational point and rank at least one. Exact Mordell–Weil ranks and the archived decimal digit counts of large characteristic-zero multiples are outside this replay.
* For a sorted set of signed tangent scores with least neighbor gap $g$, maximum absolute value $M$ and span $W$, the script evaluates $g/(nM)$, $(n^2-1)g/(2M)$ and $(n^2-1)g/W$ as exact rational numbers. The common scalar arising from the tangent vector and local coordinate cancels. The second quantity rounds to the original JSON's `tangent_eff` in all three cases. These are limiting quantities along the smooth real branch at the flat point. The records do not report a finite primitive integer specialization or an effective denominator bound.
