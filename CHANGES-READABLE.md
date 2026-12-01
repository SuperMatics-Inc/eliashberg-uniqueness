# Readable revision record

## Canonical baseline

The assigned repository's `origin/main` has no manuscript TeX. The canonical files come from `5d9aed6f1dea20bbec263afe8accaa50b8906561:science/papers/multiband-eliashberg/` in `C:/dev/SuperMatics`. Canonical `main.tex` SHA-256: `9d5815bc11343477aeff642b86a5c92e346d1981e4a9c19ce1524cf5c022654b`.

At that commit, `submission/prb-upload/Rens_Eliashberg_uniqueness.pdf` matches the accepted public baseline ([preprint DOI](https://doi.org/10.5281/zenodo.24326099)): 24 pages, 315,045 bytes, SHA-256 `09739bd522c9ee55d8b97d045017b71ee2d445572dcd8ac67ad442a1027f9565`. The revised repository PDF does not replace that release.

## Reading order and relocations

The Overview, two figures and conditions/status/location table precede the Introduction. Theorems 1, 5 and 6 remain in the main text. Appendix A contains the finite-window definitions, Corollaries 2 and 3, Proposition 4 and finite proofs. Appendix B contains the infinite-chain proofs; Appendix C contains the non-atomic definitions and proofs. Appendix D contains Corollary 7, Remark 8, Proposition 9 with its complete numerical table, and the certificate proof.

The opening material distinguishes thermodynamic minima from stationary profiles in the even planar first-quadrant sector. The non-atomic theorem gives necessary local torque stationarity of minima, not a stationary-state classification. Corollary 3 retains the conventional positive-$Z$ condition for comparison solutions; the Euler-Lagrange identification gives $\varepsilon_x S_x^z=|\widetilde\omega_x|/E_x>0$ on that branch. The certificate compares two specified real roots, not all stationary branches. No mathematical correction or erratum.

## Second-pass review

1. Kept the raw-byte rule for `paper/main.tex` and attested the resulting `.gitattributes` bytes in `certificates/source-sha256.json`. This is the only changed source pin. CI definitions, replay code, model data and Lean sources/assertions are unchanged; the attestation input is not.
2. Restored canonical range punctuation and spelling in Theorems 5 and 6, the infinite-chain torque lemma, Corollary 3 and Remark 8. The strict audit below includes all 32 statements, including Proposition 9's full table.
3. Restored the all-spin domains, strict energy signs and ordering, interior amplitudes and even-planar stationarity limits in both results tables. Distinguished positive-$Z$ comparisons, the normal-state second variation, all-lag support and cut condition, global-only three-band conclusions, and one gradient zero per box. Both plotted bounds still round down.
4. Defined the window, boundary fields and model parameters before Figure 2, the remaining notation before Table I, and the stability ratio before the README threshold.
5. Corrected the row-constant link in the coefficient lemma to Appendix A.1; the assertion is unchanged.
6. Set uncompressed sorted citations and render dash runs as hyphens in the restored statements and affected bibliography fields. Bibliographic source facts and canonical punctuation remain intact. The extracted PDF contains no en or em dash.

## Follow-up review

The Fermi-surface row in Table I now names the unique density minimizer as the weighted $L^2$ and $L^1$ limit in both regimes: zero for $r\le1$, strictly interior almost everywhere only for $r>1$. This matches Theorem 6(c) and the existing README wording. No formal statement changed; no erratum is needed. The non-blocking wording suggestion about lag monotonicity was left unchanged because the formal hypothesis remains explicit.

## Supplement verification

The complete certificate replay and Lean gate ran on arm64 macOS in `eu-r2-gate-20261130`, from a clean export of `9aebb61e25618df8710091f33957d2ac3000f117`. The runner exited 0. The follow-up review changes no replay or Lean inputs, and those checks were not rerun.

- Certificate: `uv run --python 3.13.18 --no-project --with-requirements requirements.txt python scripts/replay.py --out reproduced` exited 0. All 27 source hashes matched. All nine numerical jobs and `rigor_independent.py --mutant` exited 0; all ten replay receipt log hashes matched. The independent check rejected the shifted-center mutant and all three claim mutants. Observed pins: NumPy 2.5.5, SciPy 1.18.1, mpmath 1.3.0, python-flint 0.9.0 and SymPy 1.14.0.
- Lean: Lean 4.35.0 with Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`. `lake exe cache get` and `lake build` both exited 0; the build reported 9,056 jobs. The workflow's source search exited 1 (no `sorry`, `admit`, `native_decide` or `axiom` declarations matched). Lake warned about the Mathlib URL in the manifest but checked out the pinned revision; no dependency pin changed.

Hosted GitHub Actions jobs and artifact upload were not run.

## Statement audit

Run from the revised repository root or an extracted archive with Python 3 and the local canonical Git objects. `R` names the assigned clone. The multiset includes environment names, optional statement titles and complete bodies. It normalizes only whitespace, label declarations and reference targets. There are no per-statement exceptions.

```sh
export R=D:/dev/scratch/papers-readable-20261130/eliashberg-uniqueness
python - <<'PY'
from collections import Counter
from hashlib import sha256
from pathlib import Path
import os
import re
from subprocess import check_output

ref = '5d9aed6f1dea20bbec263afe8accaa50b8906561:science/papers/multiband-eliashberg/'
names = ('main.tex', 'finite-proofs.tex', 'infinite-window.tex',
         'fermi-surface-proofs.tex', 'certificate-proof.tex')
git = ['git', '-C', os.environ['R']]
old = {name: check_output(git + ['--git-dir=C:/dev/SuperMatics/.git',
                                'show', ref + name]) for name in names}
assert sha256(old['main.tex']).hexdigest() == '9d5815bc11343477aeff642b86a5c92e346d1981e4a9c19ce1524cf5c022654b'
new = {name: (Path('paper') / name).read_bytes() for name in names}
pattern = r'\\begin\{(theorem|lemma|proposition|corollary|conjecture|remark|definition)\}(.*?)\\end\{\1\}'

def normalize(body):
    body = re.sub(r'\\label\{[^}]+\}', '', body)
    body = re.sub(r'(\\(?:ref|eqref|pageref|autoref)\*?\{)[^}]+\}', r'\1}', body)
    return ' '.join(body.split())

def statements(sources):
    return Counter((env, normalize(body)) for source in sources.values()
                   for env, body in re.findall(pattern, source.decode('utf-8'), re.S))

before, after = statements(old), statements(new)
assert sum(before.values()) == sum(after.values()) == 32
assert before == after, (before - after, after - before)
for sources in (old, new):
    cert, = [body for source in sources.values()
             for _, body in re.findall(pattern, source.decode(), re.S)
             if r'\label{prop:cert}' in body]
    assert r'\begin{tabular}' in cert
print('32/32 statements match as a strict normalized multiset, including Proposition 9 and its full table')

block = rb'\\section\*\{Acknowledgments and disclosure\}.*?(?=\s*\\(?:clearpage|appendix|onecolumngrid))'
original = re.search(block, old['main.tex'], re.S)[0]
revised = re.search(block, new['main.tex'], re.S)[0]
assert original == revised and len(revised) == 1712
assert sha256(revised).hexdigest() == 'eca3ad9364ce60a01babf0fc3a4fba5139c6524d5cac0af9f294e55410bc1cea'
print('Disclosure and data/code block: 1712 bytes, byte-identical')
ai = rb'^## AI use\r?\n.*?(?=^## |\Z)'
original_readme = check_output(git + ['show', 'origin/main:README.md'])
assert re.search(ai, original_readme, re.M | re.S)[0] == re.search(ai, Path('README.md').read_bytes(), re.M | re.S)[0]
print('README AI use block: byte-identical to origin/main')
PY
```

Output:

```text
32/32 statements match as a strict normalized multiset, including Proposition 9 and its full table
Disclosure and data/code block: 1712 bytes, byte-identical
README AI use block: byte-identical to origin/main
```

## Figures and sources

- `paper/figures/folding-schematic.pdf` and `.png`: exact trigonometric schematic of the manuscript's mirror-folding identities at illustrative angles $\phi=30^\circ$, $\psi=120^\circ$, and $\widehat\gamma=75^\circ$; exact profile $g(\rho)=1-\sqrt{1-\rho}$ and its endpoint chord. No model data.
- `paper/figures/certified-branch-gap.pdf` and `.png`: lower interval endpoints from `certificates/branch-enclosures.json`, rounded down to 3.66704 (frozen exterior) and 3.67139 (hard cutoff) in units of $10^{-6}$ of dimensionless spin energy. The model parameters are in `data/model.json` and the caption; the plotted quantity is defined by `eq:branch-gap`. These are calculated bounds, not measurements.

Both figures can be regenerated by `paper/figures/generate_figures.py`; see [BUILD.md](BUILD.md). The vector figures and README PNGs were not changed in the second pass; the PNGs are 1,156 and 1,258 pixels wide.

## PDF build and review

See [BUILD.md](BUILD.md) for the clean-archive command and PDF metadata.

The published baseline PDF has 24 pages. The follow-up leaves the repository PDF at 28 pages. The revised `paper/main.pdf` is 388,312 bytes. SHA-256: `d22840067e95220d7b4be4e20793700f4cb85f97d5688874fbd163b71332e78f`.

The pinned Tectonic build exited 0, with no undefined references or citations, multiply defined labels, overfull or underfull boxes, or badness 10000. Nonblocking messages: Windows Fontconfig could not load its default config; BibTeX reported `jnrlst (dependency: not reversed) set 1` and `empty year in SupplementalMaterial`.

All 28 pages were rendered at 2× with PyMuPDF and visually reviewed. Twenty-seven pages are pixel-identical to the reviewed PDF at `0efb331b2781da1cbe44e710b075d31a23471cc0`; the only changed pixels are in the updated Table I row on page 3. Figures are on pages 1 and 2 and both table sections on page 3, before the Introduction on page 4. Appendices A, B, C and D start on pages 8, 15, 19 and 27. The complete Proposition 9 table is on page 27; references are on page 28. No float-only pages, mid-sentence float insertions, clipped content or figure text collisions were observed.