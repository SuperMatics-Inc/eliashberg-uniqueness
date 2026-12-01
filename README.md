# Supplement to Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion
Research record: [Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion](https://supermatics.io/research/eliashberg-uniqueness).

## Overview

This paper asks whether an attractive Eliashberg spin model at zero Coulomb pseudopotential can have more than one thermodynamic minimum. Linearized instabilities and numerical solutions alone cannot answer that global question, so the paper proves uniqueness under stated kernel and connectivity assumptions. At fixed temperature, the normal state is the only minimum when the stability ratio $r\le1$; when $r>1$, there is one superconducting minimum up to a common phase. The paper extends this result to an infinite frequency chain and a non-atomic Fermi surface, and separately certifies the energy ordering of only two specified three-band solutions; none of these results is a measurement or a material-specific prediction.

![Proof schematic of phase alignment, folding, and the convex density profile](paper/figures/folding-schematic.png)

![Certified lower bounds on the two-branch energy gain](paper/figures/certified-branch-gap.png)

Generate the figures from the repository root with `python -m pip install -r paper/figures/requirements.txt` followed by `python paper/figures/generate_figures.py`.

## Results at a glance

| Result | Conditions | Status | Where |
|---|---|---|---|
| Finite-window minimum: normal if $r\le1$, otherwise one superconducting phase orbit; even-planar stationary states: normal always, plus the unique superconducting profile if $r>1$ | $p\ge1$, $N_a>0$; $\lambda_{ab}(k)\ge0$; diagonal $\lambda_{aa}$ non-increasing for $k\ge1$ and off-diagonal $\lambda_{ab}$ for $k\ge0$; $N_a\lambda_{ab}(k)=N_b\lambda_{ba}(k)$; each diagonal is zero or positive at every $k\ge1$, each off-diagonal zero or positive at every $k\ge0$, with connected nonzero interband graph (or $\lambda_{11}\not\equiv0$ if $p=1$); fixed $T>0$, $M\ge1$, mirror-symmetric $\tau\ge0$, and $r$ on $V_M$. | proved | Theorem 1 |
| Instability criterion and exclusion of non-TRSB global minima | Same full finite-window hypotheses and boundary conditions as above. The equivalence with $\mu(T)>1$ additionally assumes $\lambda_{aa}(0)\ge\lambda_{aa}(1)$ for every band; exclusion of non-TRSB minima additionally assumes $\lambda_{aa}(0)<\infty$ and $r>1$. | proved | Corollaries 2--3 |
| Infinite-chain minimum: normal if $r\le1$, otherwise one superconducting phase orbit; even-planar stationary states: normal always, plus the unique superconducting profile if $r>1$ | Same $p,N_a$ and (H1)--(H4) hypotheses stated above, plus (H5) positive-lag summability $\Lambda_{ab}=\sum_{k\ge1}\lambda_{ab}(k)<\infty$ for every pair; fixed $T>0$, the admissible configuration space $\mathcal A$, and $r$ over nonzero finite-support real vectors on $V$. | proved | Theorem 5 |
| Non-atomic Fermi-surface minimum: normal if $r\le1$, unique common-phase orbit if $r>1$; minimizing density sequences converge in weighted $L^2$ and $L^1$ | Standard non-atomic probability space; measurable finite-a.e. nonnegative kernels reciprocal in $x,y$ and lag-decreasing; uniformly bounded integrated rows; compact angular operators; common positive support across lags irreducible under $\lambda_1$; fixed $T>0$, admissible space $\mathcal A$, and $r$ on real $L^2(w\,d\nu)$. | proved | Theorem 6 |
| Three-band exclusion of TRSB and nontrivial real $(\pi,\pi)$ global minima | Aase et al. Einstein model with frequency $\omega_E$, equal densities of states, and symmetric nonzero couplings; $\lambda_{ab}(k)=\lambda^0_{ab}\varpi^2/(\varpi^2+k^2)$, where $\lambda^0_{ab}=2N_Fg_{ab}^2/\omega_E$ and $\varpi=\omega_E/(2\pi T)$; (H1)--(H4); hard cutoff or finite window with normal pinned exterior. | proved | Corollary 7 |
| Common-phase branch has lower spin energy than the $\gamma_\pi$ branch: positive certified gap $\Delta\mathcal H=\mathcal H(S[\gamma_\pi])-\mathcal H(S[\gamma_{++}])>0$ | $g=85$ meV; $(g_{11}/g,g_{22}/g,g_{33}/g,g_{12}/g,g_{13}/g,g_{23}/g)=(0.8,1.4,0.005,10^{-4},0.003,0.003)$; $\omega_E=20$ meV, $T=1$ meV, $N_F=0.005$ meV$^{-1}$, $M=175$ (cutoff $1100$ meV); $N_a=1$, $\mu^*=0$; hard-cutoff and frozen-normal-exterior boundaries. | certified | Proposition 9 |

See the article for the complete hypotheses, definitions, and scope limits. No result asserts a single transition temperature or classifies arbitrary stationary branches.

The companion article by Davis Rens (SuperMatics Inc.) proves that the attractive multiband Eliashberg spin functional has a unique thermodynamic minimizing state up to a common phase. It treats equal pairing and mass-renormalization kernels at zero Coulomb pseudopotential. The multiband theorem applies to mirror-symmetric finite frequency windows under density-weighted reciprocity, the stated positive-lag kernel hypotheses, and band connectivity. On the infinite chain it also requires positive-lag summability and the article's admissible weighted configuration space.

A second theorem treats an anisotropic Fermi surface on a standard non-atomic probability space. It assumes uniformly summable integrated rows, compact angular operators, and measurable irreducibility. In this setting the article also proves weighted convergence of minimizing density sequences.

In both theorems, the even stability form distinguishes the unique normal minimizer from a single superconducting phase orbit. The strict convexity argument uses squared transverse components after alignment and folding. The conclusions concern thermodynamic minimizers, not arbitrary stationary states, solver convergence, or single crossing in temperature.

This repository, [SuperMatics-Inc/eliashberg-uniqueness](https://github.com/SuperMatics-Inc/eliashberg-uniqueness), contains the calculations and Lean proofs that accompany the article. Version 1.0.0 is available under Apache-2.0 at [10.5281/zenodo.24326101](https://doi.org/10.5281/zenodo.24326101).

## Three-band example

The comparison is between two real stationary states: one with a common phase and one with both relative phases equal to π. Outward interval bounds put the energy of the common-phase root strictly below that of the other root, both for a hard cutoff and for a frozen exterior. The written finite-window theorem identifies the common-phase root as the global minimizer. A separate interval implementation checks root inclusion and encloses the energy independently.

Except for the Arb enclosures identified in `t8`, the nine diagnostics are floating-point checks rather than proofs. The solvers start from uncertified floating-point approximations.

## Reproducing the calculations

Use Python 3.13.18 and the package versions in `requirements.txt`. From a fresh checkout:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/replay.py --out reproduced
```

The driver compares the source files with the SHA-256 digests in `certificates/source-sha256.json`. It then runs the nine diagnostics and the independent interval calculation in order. A digest mismatch or a failed calculation gives a nonzero exit status.

The output directory contains the logs, their SHA-256 digests, the dependency versions, and the exit status of each calculation. The diagnostics import `mb_core.py` as a library. The independent calculation also checks that invalid inputs are rejected. The enclosures in `certificates/branch-enclosures.json` are supplied for comparison; the scripts compute them afresh.

## Lean proofs

The Lean files prove the following parts of the argument. Both Lean and Mathlib use version v4.35.0; see [lean/README.md](lean/README.md) for build instructions.

| Module | Lean result |
|---|---|
| `KayThermo/Convex.lean` | Continuity, attainment, strict convexity and uniqueness for the finite density functional under the stated hypotheses. |
| `Multiband/Coefficients.lean`, `Density.lean` | Finite coefficient identities, the substitution of squared transverse components and the normal-state decomposition. |
| `Multiband/Phase.lean` | Alignment identities and phase and folding rigidity under explicit equality hypotheses. |
| `Multiband/Window.lean` | Classification given a full-spin reduction; exact rational ordering given membership in the energy intervals. |
| `Multiband/InfiniteCore.lean` | Nine finite inequalities and equality propagation on a connected graph. |
| `FSCore.lean` | Six pointwise algebraic identities and inequalities. |

The article gives the full-spin reduction and constructs the physical minimizing orbit. It also supplies the analysis of infinite sums and limits, including existence and compactness, and the angular analysis, including integration, measurable irreducibility and continuum attainment. Interval root validation belongs to the calculations above. Neither main theorem nor the interval certificate is formalized in full.

[GitHub Actions](https://github.com/SuperMatics-Inc/eliashberg-uniqueness/actions) builds Lean with `leanprover/lean-action@v1` and checks for admitted proofs, new axiom declarations and uses of `native_decide`. The calculations run in a separate job and do not require Lean. Both jobs run on pushes and pull requests and can be started manually.

## Contents and related work

- `scripts/`: numerical diagnostics, two interval implementations and the driver.
- `data/model.json`: exact parameters for the three-band example.
- `certificates/`: reference interval enclosures and source digests.
- `lean/`: Lean proofs and dependency versions.
- `paper/figures/`: figure source, generator, and vector/PNG exports.
- `_readable/`: readability-revision manuscript source and appendices; its PDF is generated locally and is not tracked.

The companion article, [Zenodo preprint 10.5281/zenodo.24326099](https://doi.org/10.5281/zenodo.24326099), contains the proofs and the dated prior-art comparison. The separate sharp-bounds paper is [arXiv:2611.20496](https://arxiv.org/abs/2611.20496), with supplement [10.5281/zenodo.24270482](https://doi.org/10.5281/zenodo.24270482). This repository also carries a readability revision in `_readable/`; its generated PDF is not tracked.

## AI use

Under the author's direction and review, AI agents generated proofs, certificates, code and Lean files. They also drafted and edited the manuscript. Davis Rens is the sole author; no language model is an author.

## How to cite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24326099.svg)](https://doi.org/10.5281/zenodo.24326099)

For citation, see the associated Zenodo records: [Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion](https://doi.org/10.5281/zenodo.24326099); [Supplement to Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion](https://doi.org/10.5281/zenodo.24326101).

See [CITATION.cff](CITATION.cff) for citation metadata.
