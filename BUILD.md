# Rebuild the readable manuscript

[Repository PDF](paper/main.pdf): **28 pages**, **386,357 bytes**. SHA-256:

```text
ae9a5319ffa1c55e402c7c7a4c6d76d6dd8db4e8d983b3003eed5477530e8b3b
```

The archived Zenodo preprint remains unchanged (24 pages). The repository PDF is not a new Zenodo version. See [CHANGES-READABLE.md](CHANGES-READABLE.md) for the baseline and statement audit.

## PDF from a clean Git archive

Verified on Windows with Tectonic 0.17.0, the cached default v33 bundle (digest `6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c`), and `SOURCE_DATE_EPOCH=1795132800`. The build uses the committed vector figures; it does not run Python, Lean, or the numerical certificate.

From the repository root in Bash, with that bundle already cached:

```sh
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git archive --format=tar HEAD | tar -xf - -C "$tmp"
(
  cd "$tmp"
  mkdir build
  SOURCE_DATE_EPOCH=1795132800 D:/dev/tools/tectonic/tectonic.exe \
    -X compile paper/main.tex --only-cached --keep-logs --outdir build
  cmp paper/main.pdf build/main.pdf
)
```

Use the matching Tectonic executable path on other machines. `cmp` checks the regenerated PDF against the archived copy, byte for byte. `MANIFEST.sha256` covers all tracked files except itself; verify it against extracted archive bytes, not checkout files that may have platform-specific line endings.

## Figure sources

From the repository root:

```sh
python -m pip install -r paper/figures/requirements.txt
SOURCE_DATE_EPOCH=1795132800 python paper/figures/generate_figures.py
```

The script writes vector PDFs for LaTeX and PNGs for the README. The folding figure uses the manuscript's exact folding identities and convex profile. The branch figure reads stored enclosures from `certificates/branch-enclosures.json`; the parameters are in `data/model.json`. Regeneration does not rerun the certificate or change its inputs.
