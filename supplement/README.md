# Hadamard–Euler computational supplement, version 1.0.0

This is the computational supplement for Sanjit Singh Mehat’s manuscript. [Manuscript PDF](../manuscript/main.pdf) · [Citation metadata](../CITATION.cff) · [Rights and licenses](../LICENSE.md)

The supplement contains the explicit matrices, defining equations, finite-field certificates and proof sources used in the manuscript. Run the following commands from the extracted archive’s top-level directory with Python 3.10.7 or newer. The replay uses SymPy 1.14.0 and mpmath 1.3.0, pinned in the requirements file.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r framework/requirements.txt
python -B supplement/replay.py
~~~

After dependency installation, this command runs locally. It rebuilds generated data in memory or in a temporary directory. Success ends with `PASS  Supplement replay completed.` The Python interpreter must have assertions enabled. [Replay program](replay.py) · [Pinned Python dependencies](../framework/requirements.txt)

| Evidence | What the default replay checks |
|---|---|
| Differential at order 12 | Regenerates the differential certificate and all 10,296 comparison rows. Checks the two energy gradients, the 144 separate entry slopes, the structural controls and the independent analytic-lift coefficients. Altering a matrix sign, the Jacobian, a comparison minor or the tangent supplies negative controls. |
| Elliptic models at orders 12, 20, 44, 60 and 68 | Rebuilds both small rational model exports byte for byte, compares their exact tangent constants, and reproduces the mod-101 receipt. For the three larger orders it reproduces the supplied modular run and the complementary rational reconstruction. The fixed-prime tests cover the first twelve multiples of the tangent point on each of the five reduced smooth cubics. An exact comparison checks the manuscript’s common lower bounds. |
| Clifford conics at orders 8, 16 and 24 | Reconstructs the three selected conics, verifies their nondegeneracy and tangent constants, and compares each primitive matrix at $u=10^{-5}$ entry by entry. |
| Quaternionic flex curve at order 12 | At zero, checks the flex, the cubic tangent coefficients $c_2=0$, $c_3=-1$, and the nonzero chart value $-8$. Rebuilds the matrices at $t=10^{-2}$ and $10^{-7}$. Their finite gaps give evidence consistent with cubic decay. |
| Paired and matched-block curves at orders 12 and 20 | Reproduces the fixed-frequency and variable-endpoint certificates, matches all six supplied samples, and checks Duet’s two selected paired matrices using the opposite rotation convention. Regenerates the matched-block witnesses and checks their tangents and Gram and diagonal polynomial identities. |
| Eight archived integer matrices | Checks integer content one, positive Gram scalar, orthogonal rows, both magic diagonal square sums, and nonzero entries with distinct absolute values. The selected matrices are the elliptic $5\tau$ witness, the two flex specializations, the paired sample at each order with $t=10^{-5}$, and the three Clifford specializations. |

The elliptic arithmetic establishes infinite order for the indicated point on each curve and hence rank at least one. The modular certificate gives that conclusion without constructing the large characteristic-zero multiples. Precise input hashes, reduced points and all larger-order rational comparison constants are available alongside the scripts. [Two small elliptic models](../genus_one/REDUCTION_101.md) · [Three larger elliptic models](../genus_one/large_orders/README.md)

## Optional clean Lean replay

With the pinned toolchain `leanprover/lean4:v4.32.2` installed and its `lake` available, run the following from the same directory and Python environment.

~~~sh
python -B supplement/replay.py --lean
~~~

This runs the standard checks, clears the project’s compiled Lean output, verifies the clean starting state, and rebuilds the four libraries. The Lake manifest has zero external packages. The runner uses the locked manifest directly and requires no `lake update`. Each module goes through `leanchecker` and a named-theorem axiom audit. The permitted axioms are `propext`, `Classical.choice` and `Quot.sound`.

| Namespace | Audited theorems | Scope |
|---|---:|---|
| `HadamardEuler.Paley12` | 13 | Exact Hadamard, Jacobian and separated tangent data |
| `HadamardEuler.Curve12` | 12 | Paired order-12 signs, frequencies and coefficient comparisons |
| `HadamardEuler.Tiles` | 11 | Abstract rational unit-circle and diagonal identities |
| `HadamardEuler.Secant` | 9 | Rational secant correction, Gram and energy algebra under the stated hypotheses |

The Lean pass reports all 45 declarations. The elliptic, Clifford, analytic and numerical claims have their own evidence above. [Lean theorem statements and commands](../formal/README.md) · [Locked Lake manifest](../formal/lake-manifest.json)

## Compiling the manuscript

From the extracted top-level directory, run the following with TeX Live and latexmk installed.

~~~sh
cd manuscript
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
~~~

The reference build uses pdfTeX 1.40.27 (TeX Live 2025). The bibliography is embedded in the source. The source suppresses time-dependent PDF metadata. Byte-identical recompilation also depends on the engine, fonts and installed TeX package versions. The distributed PDF is identified by the edition checksums.

## Checking the publication files

The repository’s root checksum list covers the publication files, including the supplement ZIP and its sidecar. From the repository root, run

~~~sh
shasum -a 256 -c SHA256SUMS
~~~

To verify the detached ZIP itself, run the following in a directory containing the downloaded ZIP and its matching `.sha256` file. In a checkout of the repository these two files are in `supplement/`.

~~~sh
shasum -a 256 -c hadamard-euler-supplement-v1.0.0.zip.sha256
unzip -q hadamard-euler-supplement-v1.0.0.zip -d unpacked
(cd unpacked/hadamard-euler-supplement-v1.0.0 && shasum -a 256 -c SHA256SUMS)
~~~

Use a fresh extraction directory. The `SHA256SUMS` inside the archive is generated from [the explicit payload list](FILES.txt). Each listed payload is hashed once. The ZIP and its sidecar stay outside the nested archive. Both the repository and archive checksum lists omit their own digest.

## Rebuilding the ZIP

From the repository root or the root of the extracted archive, run

~~~sh
python3 -B supplement/package.py
~~~

This produces `supplement/hadamard-euler-supplement-v1.0.0.zip` and its `.zip.sha256` sidecar. To preserve an existing release ZIP and compare it with a rebuild, run the following from the repository root.

~~~sh
rebuilt=$(mktemp -d)
python3 -B supplement/package.py --output-dir "$rebuilt"
cmp "$rebuilt/hadamard-euler-supplement-v1.0.0.zip" supplement/hadamard-euler-supplement-v1.0.0.zip
~~~

The ZIP uses a stable entry order, fixed timestamps and permissions, and stored file bytes. It includes the repository README, citation metadata, AI disclosure, license texts and third-party notices directly from the listed sources. [Builder](package.py) · [Provenance](PROVENANCE.md)
