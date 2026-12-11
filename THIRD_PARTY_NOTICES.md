# Third-party materials and supplied evidence

## Supplied research files

The two programs under `sources/chatgpt/` are the author's supplied ChatGPT paired-cycle and modular elliptic checkers. The files under `sources/duet/` are selected earlier research materials from the Claude Duet archive, including checker source, mathematical certificates and recorded enumeration outputs. Their original source and attributions are preserved. The Apache 2.0 grant in this edition covers the author’s rights in all original project verification programs, including the two supplied ChatGPT scripts and the original programs under `sources/duet/code/`. Pre-existing third-party portions retain their own terms. The supplied certificates and recorded outputs retain their source attribution and any applicable existing rights. Mathematical facts remain free to use. The manuscript describes the mathematical and computational contributions of ChatGPT, Claude Duet and Codex. [Provenance and input identities](supplement/PROVENANCE.md) · [AI use and author responsibility](AI_USE.md) · [Release license scope](LICENSE.md)

## Fonts in the manuscript PDF

The PDF contains embedded subsets of two TeX font families. Their font software retains its own licensing.

| Embedded family | Credit and terms |
|---|---|
| Latin Modern Roman, Sans and mathematics | Copyright 2003–2021 B. Jackowski and J. M. Nowacki on behalf of TeX Users Groups. Latin Modern 2.005 uses the GUST Font License, version 1.0, incorporating the LaTeX Project Public License 1.3c or later. [GUST Font License](LICENSES/GUST-Font-License.txt) · [LPPL 1.3c](LICENSES/LPPL-1.3c.txt) · [CTAN package record](https://ctan.org/pkg/lm) |
| AMSFonts symbol font MSBM10 | Copyright © 1997, 2009 American Mathematical Society. MSBM10 is a Reserved Font Name. The outline font is licensed under the SIL Open Font License, version 1.1. [AMS font notice and license](LICENSES/AMSFonts-OFL-1.1.txt) · [CTAN package record](https://ctan.org/pkg/amsfonts) |

## Separately installed reproduction tools

The release provides project source and exact inputs. Readers install the software used to interpret, check or typeset them separately.

| Tool | Use and upstream notice |
|---|---|
| Python | Runs the verification and packaging programs. The Python interpreter and standard library have their own licensing and third-party notices. [Python history and license](https://docs.python.org/3/license.html) |
| Lean 4.32.2, Lake and bundled Lean libraries | Build and kernel-check the original proof sources. The project pins the Lean toolchain and its Lake manifest has no external packages. [Lean license](https://github.com/leanprover/lean4/blob/v4.32.2/LICENSE) · [Project manifest](formal/lake-manifest.json) |
| SymPy 1.14.0 and mpmath 1.3.0 | Pinned Python packages for the symbolic checks and their numerical dependency. [Requirements](framework/requirements.txt) · [SymPy license](https://github.com/sympy/sympy/blob/1.14.0/LICENSE) · [mpmath license](https://github.com/mpmath/mpmath/blob/1.3.0/LICENSE) |
| TeX Live, pdfTeX and LaTeX packages | Build the supplied LaTeX sources. The distribution and its constituent packages retain their individual terms. The embedded font subsets are documented above. [TeX Live copying conditions](https://tug.org/texlive/copying.html) · [LaTeX Project Public License](https://www.latex-project.org/lppl/) |
