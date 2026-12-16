# Klein $V_4$ Sex-Chromosome & Cross-Kingdom Mirror Audit (Paper 5)

[![Zero-RNG](https://img.shields.io/badge/Zero--RNG-AST%20Verified-brightgreen)](#verification--reproducibility)
[![Free Parameters](https://img.shields.io/badge/Free%20Parameters-p%20%3D%200-blue)](#mathematical-framework)
[![Self-Tests](https://img.shields.io/badge/Algebraic%20Self--Tests-31%2F31%20PASS-brightgreen)](#verification--reproducibility)
[![Engine](https://img.shields.io/badge/Engine-v2.0.8-informational)](#quick-start)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **A Complete Zero-RNG Klein $V_4$ Mirror and Symmetry-Breaking Audit of Human Sex Chromosomes and Six Metazoan Genomes: Three-Phase Chromosomal Law, Chiral Ferromagnetism, Ontogenetic Cleavage Transition, and Pan-Kingdom $1/L$ Scaling**
>
> **Authors:** Victor Logvinovich ([ORCID 0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955)) & Jean-Claude Perez ([ORCID 0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042))
> **Edition:** `klein_sex_mirror_unified_v2.0.8.py` (Zero-RNG Synchronized Edition, December 16, 2026)

---

## Overview

This repository archives the standalone, deterministic, parameter-free ($p=0$), AST-verified **Zero-RNG** computational engine, complete JSON/Markdown audit reports, 300-DPI publication figures, and LaTeX/PDF manuscript for **Paper 5** of the *Double-Stranded Codon Torus* series.

Using the isometric Klein four-group $V_4 = \{I, T, R, S\}$ acting on $64\times 64$ triplet-pair transition tensors on $\mathbb{T}_4^3 = (\mathbb{Z}/4\mathbb{Z})^3$, we audit:
- **All 25 chromosomes of Human T2T-CHM13v2.0 + rCRS `chrM`** (`3.117 Gb`), resolving 14 human sex-chromosome and ontogenetic hypotheses (`H1`–`H14`, `THM-S1`–`THM-S22`).
- **27 landmark chromosomes across 6 metazoan lineages** (*Homo sapiens*, *Pan troglodytes*, *Gorilla gorilla*, *Gallus gallus*, *Caenorhabditis elegans*, and the 40-Myr obligate asexual bdelloid rotifer *Adineta vaga*, with bdelloid mtDNA represented by *Philodina citrina* `FR856884.1`; ~600 Myr evolutionary span), resolving 8 cross-kingdom tests (`C1`–`C8`, `THM-C1`–`THM-C6`).
- **5 unified pan-kingdom physical laws** (`THM-U1`–`THM-U5`).

---

## Headline Discoveries

| # | Law / Discovery | Key Metric | Core Quantitative Result |
|---:|---|---|---|
| **1** | **X–Y Mirror Myth Refuted & `chr15` Super-Dipole** | $\cos W_{+-}(X,Y) = -0.0005$ | `chrX` and `chrY` are orthogonal (rank `#132/276`); `PAR1`/`PAR2` tips are tightly co-aligned (`+0.90` to `+0.9995`). The true genome-wide antiparallel HSat3 partner of paternal `chrY` in canonical $p\to q$ orientation is autosome **`chr15`** ($\cos W_{+-}=-0.9762$, $\cos W_{--}=-0.9803$, rank `#1/276`). |
| **2** | **Two-Layer `YY`, `H11` & 1-Cell Zygote Peak** | `1629.9` vs. `3158.4` | Whole `YY` loses `44.9%` of effective 6-mer vocabulary (`1629.9` vs. `2955.5` in `XX`). Guard `chrX` raw rank `#4/24` is GC-driven—controlling via $R_6 = 6H_1 - H_6$ drops `chrX` to `#20/24` (`0.2767` bits), refuting excess Mary Lyon 6-mer compression. Mixing nuclear + maternal mtDNA drives the **1-cell zygote** to the highest 6-mer vocabulary of any human cell (**`3158.4`**). |
| **3** | **Universal Three-Phase Klein $V_4$ Law** | $\mathcal{R}_{T/R} = \mathrm{JSD}_T / \mathrm{JSD}_R$ | **Phase I** ($\mathcal{R}_{T/R} > 2$, all 6 nuclear euchromatins) $\to$ **Phase II** ($1 \le \mathcal{R}_{T/R} < 2$, ferromagnetic crystals: Human `chrY` `1.20x`, Chimp `chrY` `1.96x`, Human `chr16` `1.55x`, Chimp `chr22` `1.91x`) $\to$ **Phase III** ($\mathcal{R}_{T/R} < 1$, all `6/6` mtDNAs `0.28x–0.42x` + unique 500-kb nuclear `Hinge_11Mb` inside `chrY` at `0.90x`). |
| **4** | **Inverted-`ZW` Bird Flip & 1-Sex Genomes** | `chrW` `4.51x` vs. `chrZ` `687.3x` | In *G. gallus*, uniparental mirror breaking flips from father to maternal **`chrW`** (`157.2x` ratio, despite `chrW` achieving the highest 6-mer vocabulary `3338.8/4096` across all 27 chromosomes). Self-meiotic *C. elegans* (`234.5x`) and 40-Myr obligate asexual *A. vaga* (`741.3x`) lack Phase II entirely. |
| **5** | **Chiral Ferromagnetism & Synergy $\Psi_S$** | $\Phi_{\mathrm{ferro}}, \Phi_{\mathrm{sat,100kb}}, \Psi_S$ | Strict-Jensen coherence resolves why Gorilla `chrY` (`68.1%` sat, $\Phi_{\mathrm{ferro}}=0.146$, `85.4%` antiferromagnetic cancellation) stays in Phase I (`3.95x`) while Human `chrY` (`0.601`) enters Phase II (`1.20x`), and why Human `chr16` (`0` flips, `0.776`) enters Phase II (`1.55x`) while `chr9` (`64` flips, `0.062`) self-cancels to `161.23x`. Synergy $\Psi_S$ peaks uniquely in all 4 Phase II chromosomes (`+6.70%` to `+15.32%`). |
| **6** | **Strand-Invariant Budget & Pre-ZGA Cleavage** | `19.0x`; $N_{\mathrm{mt}}^* = 56{,}748$ | Strictly strand-invariant $\overline{\mathrm{JSD}}_R$ eliminates `1.62x` FASTA orientation artifacts to `0.00e+0` bits. Maternal oocyte (`200k chrM = 3.314 Gb`) dominates Y-sperm by **`19.0x`** (`235.0x` linear) and drives an exact ontogenetic crossing $\overline{\mathcal{R}}_{T/R}=1$ at **`13.33%` mtDNA mass** (~3.52-cell stage at $N_0=200\text{k}$; `2–8` cell pre-ZGA window). |
| **7** | **600-Myr Strand-Invariant mtDNA Laws** | $\Delta_{AT}\Delta_{GC}<0$; $\mathcal{Q}_{\mathrm{chiral}}$ | $\Delta_{AT}\Delta_{GC} < 0$ holds universally across `6/6` species; $\mathcal{Q}_{\mathrm{chiral}} = \Delta_{AT}^2 - \Delta_{GC}^2$ cleanly separates vertebrates (`< 0`, `62.9°–63.9°`) from protostomes (`> 0`, `69°–72°`). Mother `chrM` (`Am/Ke`) and Father `chrY` (`Pu/Py`) are nearly orthogonal (`62.9°`). |
| **8** | **Pan-Kingdom $1/L$ Law, Arms & `TSPY`** | $\alpha = 0.976$ ($R^2 = 0.8452$) | Across 41 real pure-euchromatin chromosomes, median $K_{\mathrm{mir}} = L_{\mathrm{eu}}\mathrm{JSD}_R = 2.27\times 10^{-3}\text{ Mb}\cdot\text{bits}$ (`1.57x` above the exact GC-independent overlapping i.i.d. floor $2001/(2\ln 2\cdot N) \approx 1443.42/N$ bits, approached to `1.05x` by *C. elegans* `chrI`). Euchromatic arm $\cos W_{+-}$ explains $r=0.643$ of excess; ablating `1.20-Mb` `TSPY` drops `chrY` from `1.81x` to **`0.88x`**. |
| **9** | **`171x–296x` Ape Sat. Clock & Amelioration** | `12.8x` vs. `12.5x` | Great Ape `chrY` satellite turnover amplifies euchromatic divergence by `171x–296x`. Cross-species syntax clocks amelioration: `3–4 Myr` Human `Y_XTR` is `12.8x` closer to donor `chrX(Xq21)` than to `chrY`, whereas `310 Myr` Avian `chrZ` is `12.5x` closer to host `chr3` than to ancestral Human `chr9`. |

---

## Quick Start

### Requirements
- Python **3.9–3.13+**
- `numpy` (required), `matplotlib` (optional, for 300-DPI figures)

```bash
pip install numpy matplotlib
```

### 1. Run the 31/31 Algebraic & AST Zero-RNG Self-Test Suite (< 2 seconds, offline)
```bash
python3 klein_sex_mirror_unified_v2.0.8.py --self-test
```

### 2. Reproduce the Full Audit (Human 25-chr + Comparative 27-chr + Unified Synthesis)
```bash
# Full run (downloads public NCBI RefSeq FASTA records automatically on first run;
# resumes from cached matrices in < 30 s on subsequent runs)
python3 klein_sex_mirror_unified_v2.0.8.py --suite all

# Offline regeneration of reports & 300-DPI figures from existing caches
python3 klein_sex_mirror_unified_v2.0.8.py --suite all --no-download
```

---

## Repository Structure

```text
klein-sex-mirror-audit/
├── klein_sex_mirror_unified_v2.0.8.py   # Standalone Zero-RNG (p=0) audit engine
├── klein_sex_mirror_unified.tex         # Publication LaTeX manuscript (Paper 5)
├── klein_sex_mirror_unified.pdf         # Compiled 22-page manuscript (300-DPI figures)
├── results_sex_chr_mirror/              # Suite 1: Human T2T-CHM13v2.0 (25 chr) JSON, MD, Figs 1-5
├── results_comparative_sex_mirror/      # Suite 2: 6-Species Comparative (27 chr) JSON, MD, Figs 6-7
├── results_unified_klein_v2/            # Suite 3: Unified Laws (THM-U1..U5) JSON, MD, Fig 8
├── .github/workflows/verify.yml         # Automated CI: SHA-256 + 31/31 self-test verification
├── .gitignore                           # Excludes large FASTA/NPZ caches
├── LICENSE                              # MIT License
└── README.md
```

---

## Verification & Reproducibility

- **Engine SHA-256 (`klein_sex_mirror_unified_v2.0.8.py`):**
  ```text
  96e4bc16a6b4a18105424a4f41ce683736e0b15a4f40a1022a677dc620901214
  ```
- **Zero-RNG AST Guard (`S0`):** Automatically parses the script's own Abstract Syntax Tree at startup to guarantee zero imports or calls to any random number generator (`random`, `secrets`, `np.random`, etc.).
- **31/31 Startup Algebraic Proofs (`S1`–`S31`):** Verified automatically on every run and via GitHub Actions CI across Python 3.11 and 3.12.
- **Deterministic Downloads:** Fresh RefSeq `.fna.gz` downloads write `mtime=0` gzip headers for byte-reproducible archive SHA-256 digests.

---

## Companion Studies (Double-Stranded Codon Torus Series)

- **Papers 1–3 (Coding Genes, Synthetic Genomes & mRNAs):** [Dr-Logvinovich/codon-torus-syntax](https://github.com/Dr-Logvinovich/codon-torus-syntax) · Zenodo DOIs: [`10.5281/zenodo.23287684`](https://doi.org/10.5281/zenodo.23287684), [`10.5281/zenodo.23508080`](https://doi.org/10.5281/zenodo.23508080), [`10.5281/zenodo.23695321`](https://doi.org/10.5281/zenodo.23695321)
- **Paper 4 (Human T2T-CHM13v2.0 24-Chromosome Toric Disk Atlas):** [Dr-Logvinovich/human-t2t-torus-atlas](https://github.com/Dr-Logvinovich/human-t2t-torus-atlas)
- **Paper 5 (Sex Chromosomes & Six Metazoan Genomes — This Repository):** [Dr-Logvinovich/klein-sex-mirror-audit](https://github.com/Dr-Logvinovich/klein-sex-mirror-audit)

---

## Citation

```bibtex
@misc{LogvinovichPerez2026_Paper5,
  author       = {Logvinovich, Victor and Perez, Jean-Claude},
  title        = {A Complete Zero-RNG Klein V4 Mirror and Symmetry-Breaking Audit of Human Sex Chromosomes and Six Metazoan Genomes: Three-Phase Chromosomal Law, Chiral Ferromagnetism, Ontogenetic Cleavage Transition, and Pan-Kingdom 1/L Scaling},
  year         = {2026},
  month        = dec,
  howpublished = {GitHub Repository},
  url          = {https://github.com/Dr-Logvinovich/klein-sex-mirror-audit},
  note         = {Engine v2.0.8 (Zero-RNG, p=0, 31/31 algebraic self-tests)}
}
```
