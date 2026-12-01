# Supplement to Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion
Research record: [Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion](https://supermatics.io/research/eliashberg-uniqueness).

[Read the revised manuscript (PDF)](paper/main.pdf): 28 pages, 388,323 bytes. SHA-256: `01da10f6d6a642c869534c2670fe84c09f7457cf2a7fa9c00d42f7db9085860b`. See [BUILD.md](BUILD.md) to reproduce it.

## Overview

This paper asks whether an attractive Eliashberg spin model at zero Coulomb pseudopotential can have more than one thermodynamic minimum. A linear instability or a converged numerical solution alone cannot show whether another state has lower energy. The stability ratio $r$ compares the largest quadratic pairing gain with its positive frequency cost. Under the stated attraction and connectivity assumptions, the normal state is the only minimum when $r\le1$, and one superconducting phase orbit minimizes when $r>1$. The results also cover an infinite frequency chain and a non-atomic Fermi surface, while a separate certificate gives calculated energy bounds for two specified three-band stationary states, not measurements or material-specific predictions.

In the schematic, $\phi$ and $\psi$ are mirror-pair polar angles, $\gamma=(\phi+\psi)/2$, $\delta=(\psi-\phi)/2$, and the fold uses $\widehat\gamma=\min(\gamma,\pi-\gamma)$ with $\delta=0$. The variable $\rho\in[0,1]$ is squared transverse density and $g(\rho)=1-\sqrt{1-\rho}$ is the exact profile. In the branch plot, $\gamma_{++}$ labels the all-positive common-phase root, $\gamma_\pi$ the root with relative phase $\pi$, and $\Delta\mathcal H$ the spin energy at $\gamma_\pi$ minus that at $\gamma_{++}$.

The hard cutoff drops interactions with exterior spins; the frozen exterior pins those spins in the normal state and retains their field in the window.

![Proof schematic of phase alignment, folding, and the convex density profile](paper/figures/folding-schematic.png)
Figure 1. The arrows are illustrative and the schematic uses no model data. Source: the manuscript folding identities and exact profile, rendered by `paper/figures/generate_figures.py`.

![Certified lower bounds on the two-branch energy gain](paper/figures/certified-branch-gap.png)
Figure 2. Bars and labels show the certified lower endpoints rounded down in units of $10^{-6}$ of dimensionless spin energy. Complete intervals and parameters are in `certificates/branch-enclosures.json` and `data/model.json`. These calculated bounds are not measurements or material-specific predictions. Source: `paper/figures/generate_figures.py`.

To regenerate the figures, use the pinned dependencies and command in [BUILD.md](BUILD.md).

## Results at a glance

Here $p$ counts bands, $N_a$ is the band weight, $T$ is the temperature, and $\lambda_{ab}(k)$ is the coupling at lag $k$. The window $X_M$ contains $M$ positive frequencies per band and their mirrors; $V_M$ is its positive half and $V$ is the positive half of the infinite chain. The infinite models use all-spin spaces $\mathcal A$ of finite frequency-weighted deviation from normal. On the Fermi surface, $V$ indexes angles and positive frequencies, $\mu$ is the angular probability measure, $\mu(E)$ is the measure of $E$, $\nu$ is $\mu$ times counting measure, $w$ is the frequency weight, and $\lambda_k$ is the angular coupling at lag $k$. In the gap equation, $Z_x$ is the mass-renormalization factor at site $x$ and $Z>0$ means positivity at every site. For the certificate, $K$ is half the spin energy of an even planar profile and $\nabla K$ its gradient. Energies are relative to the normal state.

| Result | Conditions | Status | Where |
| :-- | :-- | :-- | :-- |
| Finite window on all unit-spin configurations in $X_M$: if $r\le1$, the normal state alone minimizes and all other states have positive energy. If $r>1$, strictly interior first-quadrant angles give one superconducting phase orbit of negative energy, strictly below all other states. In the even planar sector with angles in $[0,\pi/2]$ only, the normal profile is stationary, and the superconducting profile is the only additional stationary profile for $r>1$. | (H1) to (H4): $p\ge1$, $N_a>0$, nonnegative density-weighted reciprocal kernels. Diagonal lags $k\ge1$ and off-diagonal lags $k\ge0$ are each non-increasing and either all positive or all zero for each pair. The active band graph is connected, with $\lambda_{11}\not\equiv0$ if $p=1$. Fixed $T>0$, $M\ge1$, mirror-symmetric $\tau\ge0$, $r$ on $V_M$. | proved | Theorem 1 |
| Linear and thermodynamic instability sets coincide, with no single boundary assumed. A superconducting minimum solves the conventional gap equation with $Z_x>0$ and has one common phase, no interband or frequency sign change, no odd-frequency component and no spin flips. A conventional solution with any of these excluded features has strictly higher Bardeen-Stephen free energy if its $Z>0$. | Same finite-window hypotheses. Linear equivalence also uses $\lambda_{aa}(0)\ge\lambda_{aa}(1)$ for every band. The superconducting-minimum and energy-ordering results use finite $\lambda_{aa}(0)$ in every band and $r>1$; the positive-$Z$ hypothesis applies to the comparison solutions only. | proved | Corollaries 2 and 3 |
| The normal-state second variation in the full spin space is nonnegative exactly when $r\le1$; when $r>1$ it is negative along a real even-frequency direction. | Same finite-window setting and boundary conditions as Theorem 1; perturbations at each site have $\xi_x\in\mathbb R^2$ with $\lvert\xi_x\rvert<1$. | proved | Proposition 4 |
| Infinite chain on the full all-spin space $\mathcal A$: if $r\le1$, the normal state alone minimizes and all other admissible states have positive energy. If $r>1$, a strictly interior first-quadrant profile gives one superconducting phase orbit of negative energy, strictly below all other admissible states. In the admissible even planar sector with angles in $[0,\pi/2]$ only, the normal profile is stationary, and the superconducting profile is the only additional stationary profile for $r>1$. No assertion about a single critical temperature or thermal reentrance. | Same $p,N_a,T$ and (H1) to (H4), plus (H5): $\sum_{k\ge1}\lambda_{ab}(k)<\infty$ for every pair. No exterior field; $r$ over nonzero finitely supported real vectors on $V$. | proved | Theorem 5 |
| Non-atomic Fermi surface: the energy converges absolutely and attains its minimum on the all-spin space $\mathcal A$. For $r\le1$ the normal state alone minimizes and all other states have positive energy. For $r>1$ there is one superconducting phase orbit with strictly negative energy and an almost-everywhere unique, strictly interior density $\rho_*$ with $\int_V w\rho_*\,d\nu<\infty$. Every minimizing density sequence converges to the unique density minimizer in weighted $L^2$ and $L^1$. | Standard non-atomic probability space; fixed $T>0$; measurable, nonnegative, finite-a.e., reciprocal, lag-decreasing kernels. The integrated $\lambda_0+2\sum_{k\ge1}\lambda_k$ rows are uniformly bounded; every lag operator is compact. Positive support is identical for all lags modulo product-null sets; the $\lambda_1$ integral across each measurable cut with $0<\mu(E)<1$ is positive. The ratio $r$ is on real $L^2(w\,d\nu)$. | proved | Theorem 6 |
| Three-band global minima are normal or share one phase, excluding time-reversal breaking and a nontrivial real $(\pi,\pi)$ phase pattern. This neither excludes other stationary branches nor explains the published energy ordering. | Einstein phonon $\omega_E$, equal densities of states $N_F$, and $g_{ab}=g_{ba}\ne0$; $\lambda_{ab}(k)=\lambda^0_{ab}\varpi^2/(\varpi^2+k^2)$, with $\lambda^0_{ab}=2N_Fg_{ab}^2/\omega_E$ and $\varpi=\omega_E/(2\pi T)$. (H1) to (H4); hard cutoff or finite window with pinned normal exterior. | proved | Corollary 7 |
| Agreement with the functional-integral free energy of Aase et al. is not established here. | At conventional positive-$Z$ solutions, the Bardeen-Stephen expression equals twice the spin energy; the functional-integral expression is not used. | open | Remark 8 |
| Exactly one zero of $\nabla K$ per stated even-planar box, without spin flips. The all-positive root minimizes; the other is positive in band 1 and negative in bands 2 and 3. The gap exceeds $3.66704\times10^{-6}$ (frozen) and $3.67139\times10^{-6}$ (hard). | $g=85$ meV; coupling ratios $(g_{11},g_{22},g_{33},g_{12},g_{13},g_{23})/g=(0.8,1.4,0.005,10^{-4},0.003,0.003)$; $\omega_E=20$ meV, $T=1$ meV, $N_F=0.005$ meV$^{-1}$ per band, $M=175$ (cutoff $1100$ meV), $N_a=1$ with the common $N_F$ absorbed into $\lambda$, and $\mu^*=0$. Both boundaries; boxes in $(-\pi/2,\pi/2)^{V_M}$, maximum-norm radius $\le8.8\times10^{-13}$. | certified | Proposition 9 |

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
| :-- | :-- |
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
- `paper/`: manuscript source and [revised PDF](paper/main.pdf); see [BUILD.md](BUILD.md) for the pinned build.

The companion article, [Zenodo preprint 10.5281/zenodo.24326099](https://doi.org/10.5281/zenodo.24326099), contains the proofs and the dated prior-art comparison. The separate sharp-bounds paper is [arXiv:2611.20496](https://arxiv.org/abs/2611.20496), with supplement [10.5281/zenodo.24270482](https://doi.org/10.5281/zenodo.24270482).

## AI use

Under the author's direction and review, AI agents generated proofs, certificates, code and Lean files. They also drafted and edited the manuscript. Davis Rens is the sole author; no language model is an author.

## How to cite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24326099.svg)](https://doi.org/10.5281/zenodo.24326099)

For citation, see the associated Zenodo records: [Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion](https://doi.org/10.5281/zenodo.24326099); [Supplement to Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion](https://doi.org/10.5281/zenodo.24326101).

See [CITATION.cff](CITATION.cff) for citation metadata.
