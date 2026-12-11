# Householder Families of Proper Euler Magic Matrices

[Public archival release v1.1.0](https://github.com/Bome2017/euler-magic-householder-families/releases/tag/v1.1.0) · 2026-12-11 (UTC) · [File checksums](SHA256SUMS)

Sanjit Singh Mehat · Independent Researcher

[Editorial revision, 11 December 2026](manuscript/householder-families-revised.pdf) · [LaTeX source](manuscript/householder-families-revised.tex) · [Published arXiv v1](https://arxiv.org/abs/2612.14690v1)

This edition contains the revised manuscript and its verification materials. The arXiv link identifies the original preprint.

With TeX Live, pdfLaTeX and latexmk installed, build the article in a working copy.

```sh
(cd manuscript && latexmk -pdf -interaction=nonstopmode -halt-on-error householder-families-revised.tex)
```

See [provenance](PROVENANCE.md), [rights and attribution](RIGHTS.md), [AI use](AI_USE.md) and [citation metadata](CITATION.cff).

## Reproduce the certificates

The [verification guide](VERIFICATION.md) describes the certificates. Use Python 3.9 or later with SymPy installed and a Node.js runtime supporting BigInt. The archived checks ran with Python 3.9.6, SymPy 1.14.0 and Node.js 16.16.0. In an isolated Python environment, run from the package root.

```sh
python3 -m pip install -r requirements.txt
(cd supplement && python3 -B verify_all.py)
node householder-independent-check.js
python3 -B compare_kishore_m7.py
```

The Python reference output is in `supplement/verification.log`. The independent JavaScript reference output follows the introductory text in `independent-check.txt`.

The finite checks cover thirteen polynomial families and the small integer witnesses. The two Python comparison methods and the independent JavaScript code each reproduce 978,444 signed comparisons for the four-block argument. The uniform implication and the geometric results rely on the proofs in the paper. Section 8 leaves polynomial families in the prescribed two-reflection form open at orders six and seven.

Corollary 5 classifies individual proper matrices and includes the order-seven witness. The public-data comparison in [the supplement](compare_kishore_m7.py) verifies all 49 entries against Kishore’s [order-seven representative](https://doi.org/10.5281/zenodo.24590093) under an explicit signed permutation and transpose. Corollary 6 proves that for order five and every order at least eight the prescribed family can be proper at every real parameter. The argument does not give a family of the prescribed form at order six or seven.
