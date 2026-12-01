# Readable revision record

## Canonical baseline

The assigned repository's `origin/main` has no manuscript TeX. The canonical files come from `5d9aed6f1dea20bbec263afe8accaa50b8906561:science/papers/multiband-eliashberg/` in `C:/dev/SuperMatics`. Canonical `main.tex` SHA-256: `9d5815bc11343477aeff642b86a5c92e346d1981e4a9c19ce1524cf5c022654b`.

At that commit, `submission/prb-upload/Rens_Eliashberg_uniqueness.pdf` matches the accepted public baseline ([preprint DOI](https://doi.org/10.5281/zenodo.24326099)): 24 pages, 315,045 bytes, SHA-256 `09739bd522c9ee55d8b97d045017b71ee2d445572dcd8ac67ad442a1027f9565`. The revised repository PDF does not replace that release.

## Reading order and relocations

The Overview, two figures and conditions/status/location table precede the Introduction. Theorems 1, 5 and 6 remain in the main text. Appendix A contains the finite-window definitions, Corollaries 2 and 3, Proposition 4 and finite proofs. Appendix B contains the infinite-chain proofs; Appendix C contains the non-atomic definitions and proofs. Appendix D contains Corollary 7, Remark 8, Proposition 9 with its complete numerical table, and the certificate proof.

The opening material distinguishes thermodynamic minima from stationary profiles in the even planar first-quadrant sector. The non-atomic theorem gives necessary local torque stationarity of minima, not a stationary-state classification. Corollary 3 retains the conventional positive-$Z$ condition for comparison solutions; the Euler-Lagrange identification gives $\varepsilon_x S_x^z=|\widetilde\omega_x|/E_x>0$ on that branch. The certificate compares two specified real roots, not all stationary branches. No mathematical correction or erratum.

## Statement audit

Run from the revised repository root (or extracted archive) with Python 3 and the canonical Git objects available in `C:/dev/SuperMatics`. The comparison keys on environment and label, normalizes whitespace and removes only label declarations from the bodies. It retains titles, cross-reference commands, equation tags, qualifiers and all numeric entries. Only the five listed statements admit any spelling or range-punctuation normalization.

```sh
python - <<'PY'
from hashlib import sha256
from pathlib import Path
import re
from subprocess import check_output

ref = '5d9aed6f1dea20bbec263afe8accaa50b8906561:science/papers/multiband-eliashberg/'
names = ('main.tex', 'finite-proofs.tex', 'infinite-window.tex',
         'fermi-surface-proofs.tex', 'certificate-proof.tex')
old = {name: check_output(['git', '-C', 'C:/dev/SuperMatics', 'show', ref + name])
       for name in names}
new = {name: (Path('paper') / name).read_bytes() for name in names}
pattern = r'\\begin\{(theorem|lemma|proposition|corollary|conjecture|remark|definition)\}(.*?)\\end\{\1\}'

def statements(sources):
    result = {}
    for source in sources.values():
        for env, body in re.findall(pattern, source.decode('utf-8'), re.S):
            labels = re.findall(r'\\label\{([^}]+)\}', body)
            assert labels, env
            key = (env, labels[0])
            assert key not in result, key
            result[key] = ' '.join(re.sub(r'\\label\{[^}]+\}', '', body).split())
    return result

before, after = statements(old), statements(new)
assert len(before) == len(after) == 32 and before.keys() == after.keys()
changes = {
    'cor:noTRSB': ('Bardeen--Stephen', 'Bardeen-Stephen'),
    'rem:aasefree': ('Bardeen--Stephen', 'Bardeen-Stephen'),
    'fs:thm:main': ('(A1)--(A4)', '(A1) to (A4)'),
    'thm:infinite-proved': (r'\textup{(H1)}--\textup{(H5)}', r'\textup{(H1)} to \textup{(H5)}'),
    'lem:inf-torque': (r'\textup{(H1)}--\textup{(H5)}', r'\textup{(H1)} to \textup{(H5)}'),
}
different = {key for key in before if before[key] != after[key]}
assert {label for _, label in different} == changes.keys() and len(different) == 5
for key in different:
    assert before[key].replace(*changes[key[1]]) == after[key], key
assert before['proposition', 'prop:cert'] == after['proposition', 'prop:cert']
print('32 statements: 27 strict matches, 5 typography-only; Proposition 9 table unchanged')
print('Typography-only labels:', ', '.join(sorted(changes)))

block = rb'\\section\*\{Acknowledgments and disclosure\}.*?(?=\s*\\(?:clearpage|appendix|onecolumngrid))'
original = re.search(block, old['main.tex'], re.S)[0]
revised = re.search(block, new['main.tex'], re.S)[0]
assert original == revised
print('Byte-identical disclosures and data/code block:', sha256(revised).hexdigest())
PY
```

Output:

```text
32 statements: 27 strict matches, 5 typography-only; Proposition 9 table unchanged
Typography-only labels: cor:noTRSB, fs:thm:main, lem:inf-torque, rem:aasefree, thm:infinite-proved
Byte-identical disclosures and data/code block: eca3ad9364ce60a01babf0fc3a4fba5139c6524d5cac0af9f294e55410bc1cea
```

## Figures and sources

- `paper/figures/folding-schematic.pdf` and `.png`: exact trigonometric schematic of the manuscript's mirror-folding identities at illustrative angles $\phi=30^\circ$, $\psi=120^\circ$, and $\widehat\gamma=75^\circ$; exact profile $g(\rho)=1-\sqrt{1-\rho}$ and its endpoint chord. No model data.
- `paper/figures/certified-branch-gap.pdf` and `.png`: lower interval endpoints from `certificates/branch-enclosures.json`, rounded down to 3.66704 (frozen exterior) and 3.67139 (hard cutoff) in units of $10^{-6}$ of dimensionless spin energy. The model parameters are in `data/model.json` and the caption; the plotted quantity is defined by `eq:branch-gap`. These are calculated bounds, not measurements.

Both figures are regenerated by `paper/figures/generate_figures.py`; see [BUILD.md](BUILD.md). The certificate inputs, Lean assertions and CI are unchanged.

## PDF build and review

See [BUILD.md](BUILD.md) for the clean-archive command and PDF metadata.

The baseline PDF has 24 pages. The revised `paper/main.pdf` has 28 pages and is 386,357 bytes. SHA-256: `ae9a5319ffa1c55e402c7c7a4c6d76d6dd8db4e8d983b3003eed5477530e8b3b`.

The pinned Tectonic build from the clean source archive exited 0, with no undefined references or citations, multiply defined labels, overfull boxes, or badness 10000. Nonblocking messages: Windows Fontconfig could not load its default config; BibTeX reported `jnrlst (dependency: not reversed) set 1` and `empty year in SupplementalMaterial`.

All 28 pages were rendered at 2× with PyMuPDF and visually reviewed. Both figures and both parts of the results table precede the Introduction. Appendices A, B, C and D start on pages 7, 15, 19 and 26. The complete Proposition 9 table is on page 27; references continue on page 28. No float-only pages, clipped content, or figure text collisions were observed.