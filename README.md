<div align="center">

# Klein $`V_4`$ Sex-Chromosome & Cross-Kingdom Mirror Audit

### *Paper 5 of the Zero-RNG Double-Stranded Codon Torus Series*

[![Zero-RNG](https://img.shields.io/badge/Zero--RNG-AST%20Verified-brightgreen)](#verification--cryptographic-provenance)
[![Free Parameters](https://img.shields.io/badge/Free%20Parameters-p%20%3D%200-blue)](#mathematical-framework-theorems-110)
[![Self-Tests](https://img.shields.io/badge/Algebraic%20Proofs-31%2F31%20PASS-brightgreen)](#verification--cryptographic-provenance)
[![Engine](https://img.shields.io/badge/Engine-v2.0.8-informational)](#quick-start)
[![Python](https://img.shields.io/badge/Python-3.9%E2%80%933.13%2B-3776AB?logo=python&logoColor=white)](#quick-start)
[![Manuscript PDF](https://img.shields.io/badge/Manuscript-22%20pp.%20PDF-B31B1B)](klein_sex_mirror_unified.pdf)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**A Complete Zero-RNG Klein $`V_4`$ Mirror and Symmetry-Breaking Audit of Human Sex Chromosomes and Six Metazoan Genomes: Three-Phase Chromosomal Law, Chiral Ferromagnetism, Ontogenetic Cleavage Transition, and Pan-Kingdom $`1/L`$ Scaling**

**Victor Logvinovich** ([ORCID 0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955)) &nbsp;·&nbsp; **Jean-Claude Perez** ([ORCID 0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042))
<br>
<sub>Engine: <code>klein_sex_mirror_unified_v2.0.8.py</code> · Zero-RNG Synchronized Edition · December 16, 2026</sub>

<br>

[Headline Discoveries](#headline-discoveries) ·
[Visual Atlas (8 Figures)](#visual-atlas-all-8-publication-figures) ·
[Mathematical Framework](#mathematical-framework-theorems-110) ·
[Scoreboards (H1–H14 & C1–C8)](#automated-hypothesis-scoreboards-h1h14--c1c8) ·
[Quick Start](#quick-start) ·
[Verification](#verification--cryptographic-provenance) ·
[Citation](#citation)

</div>

---

<p align="center">
  <a href="results_unified_klein_v2/fig8_unified_pan_kingdom_laws.png">
    <img src="results_unified_klein_v2/fig8_unified_pan_kingdom_laws.png" alt="Figure 8: Unified Pan-Kingdom Klein V4 Synthesis Laws (THM-U1..U4)" width="100%">
  </a>
  <br>
  <sub><b>Figure 8 (Flagship Synthesis).</b> Unified Pan-Kingdom Klein <i>V</i><sub>4</sub> Laws (<code>THM-U1..U4</code>, Engine <code>v2.0.8</code>, Zero-RNG, <i>p</i> = 0): (<b>A</b>) Universal 1/<i>L</i> scaling (<i>&alpha;</i> = 0.976, <i>R</i><sup>2</sup> = 0.8452) across 41 real pure-euchromatin chromosomes in six species against the exact GC-independent overlapping i.i.d. floor; (<b>B</b>) Exact strict-Jensen chiral ferromagnetism index &Phi;<sub>ferro</sub> (1-Mb Great Ape <code>chrY</code>) and &Phi;<sub>sat,100kb</sub> (100-kb Human satellites); (<b>C</b>) Elimination of FASTA <code>chrY &harr; R(chrY)</code> flip artifacts by the strictly strand-invariant cellular budget; (<b>D</b>) Quantitative 6-mer amelioration clock (3–4 Myr Human <code>XTR</code> vs. 310 Myr Avian <code>chrZ/chr9</code>).</sub>
</p>

---

## Overview

This repository archives the standalone, deterministic, parameter-free ($`p = 0`$), AST-verified **Zero-RNG** audit engine, complete JSON/Markdown audit outputs, all **8 publication-grade 300-DPI figures**, and the synchronized **22-page LaTeX/PDF manuscript** (`klein_sex_mirror_unified.pdf`) for **Paper 5** of the *Double-Stranded Codon Torus* series.

Acting with the isometric Klein four-group $`V_4 = \{I, T, R, S\}`$ on exact $`64 \times 64`$ triplet-pair transition tensors on $`\mathbb{T}_4^3 = (\mathbb{Z}/4\mathbb{Z})^3`$ (no RepeatMasker, no gene annotations, no curve fitting, no Monte Carlo), the engine audits:

| Suite | Scope | Coverage | Theorems & Verdicts |
|---|---|---|---|
| **Suite 1 — Human T2T** | Gapless **T2T-CHM13v2.0** + rCRS `chrM` | **25 chromosomes** (`3.117 Gb`), 11 karyotypes, 46-chr diploid cells & cleavage | `THM-S1..S22` · **`H1–H14`** |
| **Suite 2 — Cross-Kingdom** | 6 metazoan lineages (`~600 Myr` span) | **27 chromosomes**: *H. sapiens*, *P. troglodytes*, *G. gorilla*, *G. gallus* (`ZW`), *C. elegans*, *A. vaga* (`40-Myr` asexual; mtDNA *P. citrina* `FR856884.1`) | `THM-C1..C6` · **`C1–C8`** |
| **Suite 3 — Unified Laws** | Pan-kingdom synthesis (`47` unique chrs) | `41`-chr $`1/L`$ law, exact overlapping i.i.d. floor, strict-Jensen $`\Phi`$, strand-invariant cell budget, $`\Psi_S`$ synergy, 600-Myr mtDNA $`\mathcal{Q}_{\mathrm{chiral}}`$ | `THM-U1..U5` · **31/31 Proofs (`S1–S31`)** |

```mermaid
flowchart LR
    A["NCBI RefSeq FASTA<br/>(52 chrs · 6 Species · mtime=0)"] --> B["AST Zero-RNG Guard (S0)<br/>+ 31/31 Algebraic Proofs (S1–S31)"]
    B --> C["Exact 64×64 Triplet Tensor B^(d)<br/>on Torus T_4^3 = (Z/4Z)^3"]
    C --> D["KI-BIC Euch/Sat Partition<br/>+ ±200-kb Guard Erosion"]
    C --> E["Klein V_4 Orbits & Sectors<br/>(JSD_R, JSD_T, JSD_S) · W_++, W_+-, W_-+, W_--"]
    D --> F["Phase I: Mirror Duplex<br/>(R_T/R > 2 · 1/L Law)"]
    E --> G["Phase II: Ferromagnetic Crystal<br/>(1 ≤ R_T/R < 2 · Φ_ferro · Ψ_S Peak)"]
    E --> H["Phase III: Chiral-Inverted<br/>(R_T/R < 1 · 6/6 chrM & Hinge_11Mb)"]
    F & G & H --> I["Physical Cell Budgets &<br/>Pre-ZGA Cleavage Transition (N_mt* = 56,748)"]
```

---

## Headline Discoveries

| # | Law / Discovery | Key Metric | Core Quantitative Result (`v2.0.8`, Zero-RNG, $`p=0`$) |
|---:|---|---|---|
| **1** | **X–Y Mirror Myth Refuted & `chr15` Super-Dipole** | $`\cos W_{+-}(X,Y) = -0.0005`$ | `chrX` & `chrY` are orthogonal (rank `#132/276`); `PAR1`/`PAR2` tips are tightly co-aligned (`+0.90` to `+0.9995`), and `chrX` is already self-dual ($`\mathrm{JSD}_R = 1.34 \times 10^{-5}`$ bits in Guard euchromatin). The true genome-wide antiparallel HSat3 partner of paternal `chrY` in canonical $`p \to q`$ assembly orientation is autosome **`chr15`** ($`\cos W_{+-} = -0.9762`$, $`\cos W_{--} = -0.9803`$, rank **`#1/276`**). |
| **2** | **Two-Layer `YY`, `H11` Refutation & 1-Cell Zygote Peak** | `1629.9` vs. `3158.4` | Whole `YY` loses `44.9%` of effective 6-mer vocabulary (`1629.9` vs. `2955.5` in `XX`). Guard `chrX` raw rank `#4/24` is GC-driven—controlling via $`R_6 = 6H_1 - H_6`$ drops `chrX` to **`#20/24`** (`0.2767` bits), refuting excess Mary Lyon 6-mer compression (`H11`). Mixing nuclear DNA + `200k` maternal `chrM` drives the **1-cell zygote** to the highest 6-mer vocabulary of any human cell (**`3158.4`**). |
| **3** | **Universal Three-Phase Klein $`V_4`$ Law (`S17`, `C1`)** | $`\mathcal{R}_{T/R} = \mathrm{JSD}_T / \mathrm{JSD}_R`$ | **Phase I** ($`\mathcal{R}_{T/R} > 2`$, all 6 nuclear euchromatins) $`\to`$ **Phase II** ($`1 \le \mathcal{R}_{T/R} < 2`$, ferromagnetic crystals: Human `chrY` `1.20×`, Chimp `chrY` `1.96×`, Human `chr16` `1.55×`, Chimp `chr22` `1.91×`) $`\to`$ **Phase III** ($`\mathcal{R}_{T/R} < 1`$, universal across **`6/6` mtDNAs** at `0.28×–0.42×`, plus a unique `500-kb` nuclear Phase III hinge `Hinge_11Mb` inside `chrY` at **`0.90×`**). |
| **4** | **Inverted-`ZW` Bird Flip & 1-Sex Genomes** | `chrW` `4.51×` vs. `chrZ` `687.3×` | In *G. gallus*, uniparental mirror breaking flips from father to maternal **`chrW`** (**`157.2×`** stronger than male `chrZ`, despite `chrW` achieving the highest 6-mer vocabulary `3338.8/4096` across all 27 comparative chromosomes). Self-meiotic *C. elegans* (`234.5×`) and 40-Myr obligate asexual *A. vaga* (`741.3×`) lack Phase II entirely. |
| **5** | **Chiral Ferromagnetism & Synergy $`\Psi_S`$ (`U2`, `U5`)** | $`\Phi_{\mathrm{ferro}}, \Phi_{\mathrm{sat,100kb}}, \Psi_S`$ | Exact strict-Jensen coherence resolves why Gorilla `chrY` (`68.1%` sat, $`\Phi_{\mathrm{ferro}} = 0.146`$, `85.4%` antiferromagnetic cancellation, peak $`\Delta_{\mathrm{mir}} = +0.931`$ bits) stays in Phase I (`3.95×`) while Human `chrY` (`0.601`) enters Phase II (`1.20×`), and why Human `chr16` (`0` flips, `0.776`) enters Phase II (`1.55×`) while `chr9` (`64` flips, `0.062`) self-cancels to `161.23×`. Synergy $`\Psi_S`$ peaks uniquely in all 4 Phase II chromosomes (**`+6.70%` to `+15.32%`**). |
| **6** | **Strand-Invariant Budget & Pre-ZGA Cleavage** | `19.0×`; $`N_{\mathrm{mt}}^* = 56{,}748`$ | Strictly strand-invariant $`\overline{\mathrm{JSD}}_R`$ eliminates `1.62×` FASTA orientation artifacts to **`0.00e+0` bits**. Maternal oocyte (`200k chrM = 3.314 Gb`) dominates Y-sperm by **`19.0×`** (`235.0×` linear) and drives an exact ontogenetic crossing $`\overline{\mathcal{R}}_{T/R} = 1`$ at **`13.33%` mtDNA mass** (`~3.52`-cell stage at $`N_0 = 200\text{k}`$; `2–8` cell pre-ZGA window across physiological $`N_0 \in [10^5, 4 \times 10^5]`$). |
| **7** | **600-Myr Strand-Invariant mtDNA Laws (`S15`, `U5`)** | $`\Delta_{AT}\Delta_{GC} < 0`$; $`\mathcal{Q}_{\mathrm{chiral}}`$ | $`\Delta_{AT}\Delta_{GC} < 0`$ holds universally across `6/6` species; $`\mathcal{Q}_{\mathrm{chiral}} = \Delta_{AT}^2 - \Delta_{GC}^2`$ cleanly partitions vertebrates (`< 0`, `62.9°–63.9°`) from protostomes (`> 0`, `69°–72°`) without any strand convention. Mother `chrM` (`Am/Ke`) and Father `chrY` (`Pu/Py`) are nearly orthogonal (**`62.9°`**). |
| **8** | **Pan-Kingdom $`1/L`$ Law, Arms & `TSPY` Ablation** | $`\alpha = 0.976`$ ($`R^2 = 0.8452`$) | Across 41 real pure-euchromatin chromosomes, median $`K_{\mathrm{mir}} = L_{\mathrm{eu}}\mathrm{JSD}_R = 2.27 \times 10^{-3}\text{ Mb}\cdot\text{bits}`$ (`1.57×` above the exact GC-independent overlapping i.i.d. floor $`2001/(2\ln 2 \cdot N) \approx 1443.42/N`$ bits, approached to **`1.05×`** by *C. elegans* `chrI`). Euchromatic arm $`\cos W_{+-}`$ explains `r = +0.643` of excess (`n = 23` excl. `chrY`); ablating `1.20-Mb` `TSPY` drops `chrY` from `1.81×` to **`0.88×`**. |
| **9** | **`171×–296×` Ape Sat. Amplification & Amelioration Clock** | `12.8×` vs. `12.5×` | Great Ape `chrY` satellite turnover amplifies euchromatic divergence by `171×–296×`. Cross-species syntax clocks amelioration: `3–4 Myr` Human `Y_XTR` is **`12.8×`** closer to donor `chrX(Xq21)` than to `chrY(XDR_q)`, whereas `310 Myr` Avian `chrZ` is **`12.5×`** closer to host `chr3` than to ancestral Human `chr9`. |

---

## Visual Atlas (All 8 Publication Figures)

> Every figure below is deterministically generated at **300 DPI** directly by `klein_sex_mirror_unified_v2.0.8.py`. Click any image to inspect full resolution.

### 1. Cross-Kingdom Three-Phase Atlas, Chemical Skew Plane & Blind `XTR` Scanner (`Figure 6`)
<p align="center">
  <a href="results_comparative_sex_mirror/fig_comp1_cross_species_phases.png">
    <img src="results_comparative_sex_mirror/fig_comp1_cross_species_phases.png" alt="Figure 6: Cross-Kingdom Klein V4 Mirror & 3-Phase Law Audit across 6 Species" width="100%">
  </a>
  <br>
  <sub><b>Figure 6.</b> Cross-kingdom audit across 27 chromosomes in six metazoan lineages (<code>THM-C1..C5</code>): (<b>A</b>) Universal 3-Phase ratio <i>R</i><sub><i>T/R</i></sub>; (<b>B</b>) Pan-kingdom (<code>Pu/Py</code>, <code>Am/Ke</code>) chiral skew plane; (<b>C</b>) Strand-invariant blind 1-Mb <code>XTR</code> scanner showing a needle drop exclusively in Human <code>chrY</code> at 3–6 Mb; (<b>D</b>) (<code>JSD_R</code>, <code>JSD_T</code>) three-phase diagram.</sub>
</p>

### 2. Full 25-Chromosome Human 3-Phase Law, `1/L` Scaling, Pre-ZGA Ontogeny & GC-Controlled `H11` (`Figure 5`)
<p align="center">
  <a href="results_sex_chr_mirror/fig5_full24_scaling_and_ontogeny.png">
    <img src="results_sex_chr_mirror/fig5_full24_scaling_and_ontogeny.png" alt="Figure 5: Full-Genome 3-Phase Law, Universal 1/L Scaling, Embryonic Crossing & GC-Controlled X-Redundancy" width="100%">
  </a>
  <br>
  <sub><b>Figure 5.</b> Human T2T-CHM13v2.0 full-genome synthesis (<code>THM-S17..S21</code>): (<b>A</b>) All 25 chromosomes whole vs. Guard &plusmn;200-kb phase ratios; (<b>B</b>) Autosomal finite-size scaling vs. exact overlapping i.i.d. floor &amp; surgical <code>chrY(-TSPY)</code> ablation (<code>0.88×</code>); (<b>C</b>) Exact pre-ZGA ontogenetic cleavage crossing (Linear <i>N</i><sub>mt</sub><sup>*</sup> = 139,948 vs. Strand-Invariant <i>N</i><sub>mt</sub><sup>*</sup> = 56,748); (<b>D</b>) GC-controlled 6-mer redundancy <i>R</i><sub>6</sub> = 6<i>H</i><sub>1</sub> &minus; <i>H</i><sub>6</sub> placing <code>chrX</code> at rank <code>#20/24</code>.</sub>
</p>

### 3. Guard-Band Audit, X/Y Evolutionary Strata, Physical Cell Budgets & Mother–Father Axes (`Figure 4`)
<p align="center">
  <a href="results_sex_chr_mirror/fig4_guardband_strata_and_cells.png">
    <img src="results_sex_chr_mirror/fig4_guardband_strata_and_cells.png" alt="Figure 4: Guard-Band Audit, X/Y Strata, Physical Cell Budgets & Mother-Father Chemical Axes" width="100%">
  </a>
  <br>
  <sub><b>Figure 4.</b> Boundary-leakage and cellular physics (<code>THM-S12..S15</code>): (<b>A</b>) Raw KI-BIC euchromatin vs. &plusmn;200-kb guard-band core <code>JSD_R</code>; (<b>B</b>) <code>chrX</code> evolutionary strata vs. <code>chrY</code> functional domains; (<b>C</b>) Real human gametes, somatic cells &amp; 1-cell zygotes weighted by physical <code>chrM</code> copy number; (<b>D</b>) 2D chiral skew plane showing the strand-invariant <b>62.9&deg;</b> angle between Mother <code>chrM</code> and Father <code>chrY</code>.</sub>
</p>

### 4. Karyotype Mechanics, Multi-Lag `mod 5` Aliasing & Bit-Exact Self-Mirror X-Rays (`Figures 1, 2, 3 & 7`)

<table>
  <tr>
    <td width="50%" valign="top">
      <a href="results_sex_chr_mirror/fig1_karyotype_and_multilag.png">
        <img src="results_sex_chr_mirror/fig1_karyotype_and_multilag.png" alt="Figure 1: 11-Karyotype Audit & 10-Lag Spectrum" width="100%">
      </a>
      <br>
      <sub><b>Figure 1 (<code>THM-S3, S4, S8</code>).</b> 11-karyotype effective 6-mer vocabulary, PR2-compliant flux share, 25-chromosome self-mirror distance <code>JSD_R</code>, and 10-lag <code>mod 5</code> DYZ1/HSat3 aliasing spectrum.</sub>
    </td>
    <td width="50%" valign="top">
      <a href="results_sex_chr_mirror/fig2_internal_self_mirror_xray.png">
        <img src="results_sex_chr_mirror/fig2_internal_self_mirror_xray.png" alt="Figure 2: Bit-Exact Self-Mirror X-Ray chrX vs chrY" width="100%">
      </a>
      <br>
      <sub><b>Figure 2 (<code>THM-S7, S11</code>).</b> 500-kb bit-exact internal self-mirror X-ray &Delta;<sub>mir</sub>(<i>i</i>,<i>j</i>) comparing self-dual <code>chrX</code> (left) and <code>chrY</code> (right), highlighting the local Phase III inverted hinge <code>Hinge_11Mb</code> (+0.405 bits peak) opposite <code>Yq12</code>.</sub>
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <a href="results_sex_chr_mirror/fig3_chrY_zoom_and_V4_orbits.png">
        <img src="results_sex_chr_mirror/fig3_chrY_zoom_and_V4_orbits.png" alt="Figure 3: chrY 100-kb Euchromatin Zoom & Complete Klein V4 3-Orbit Spectrum" width="100%">
      </a>
      <br>
      <sub><b>Figure 3 (<code>THM-S9, S10</code>).</b> (<b>A</b>) 100-kb satellite-masked <code>chrY</code> euchromatin zoom blindly resolving P1–P8 palindromes (18.55&harr;19.15 Mb, 23.85&harr;25.85 Mb); (<b>B</b>) Full 3-orbit Klein <i>V</i><sub>4</sub> spectrum (<code>JSD_R</code>, <code>JSD_T</code>, <code>JSD_S</code>) across all 25 human chromosomes.</sub>
    </td>
    <td width="50%" valign="top">
      <a href="results_comparative_sex_mirror/fig_comp2_xray_spotlight.png">
        <img src="results_comparative_sex_mirror/fig_comp2_xray_spotlight.png" alt="Figure 7: Cross-Kingdom Bit-Exact Self-Mirror X-Ray Spotlight" width="100%">
      </a>
      <br>
      <sub><b>Figure 7 (<code>THM-C3, C4</code>).</b> Bit-exact self-mirror X-ray spotlight across four evolutionary landmarks: Chimpanzee T2T <code>chrY</code> (36.4 Mb), Gorilla T2T <code>chrY</code> (67.4 Mb, antiferromagnetic blocks peaking at +0.931 bits), Chicken maternal <code>chrW</code> (9.11 Mb), and 40-Myr asexual <i>Adineta vaga</i> <code>chr1</code> (18.15 Mb).</sub>
    </td>
  </tr>
</table>

---

## Mathematical Framework (Theorems 1–10)

For any DNA sequence $`s \in \{\texttt{A},\texttt{C},\texttt{G},\texttt{T}\}^L`$, consecutive 3-mers map to vertices $`u \in \mathbb{T}_4^3 = (\mathbb{Z}/4\mathbb{Z})^3`$ ($`\lvert\mathbb{T}_4^3\rvert = 64`$) with Watson–Crick involution $`\rho(u) = \overline{u}^{\mathrm{rev}}`$. The empirical lag-$`d`$ joint triplet distribution $`P = B^{(d)} / N`$ ($`d = 3\text{ bp}`$ default) transforms under the isometric Klein four-group $`V_4 = \{I, T, R, S\}`$:

**1. Three-Involution Orbit Fingerprints (Theorem 1 — Strictly Strand-Convention Invariant)**

```math
\mathrm{JSD}_R(P) := \mathrm{JSD}_2(P, R(P)), \qquad \mathrm{JSD}_T(P) := \mathrm{JSD}_2(P, T(P)), \qquad \mathrm{JSD}_S(P) := \mathrm{JSD}_2(P, S(P))
```

where $`T(P)_{u,v} = P_{v,u}`$, $`R(P)_{u,v} = P_{\rho(v),\rho(u)}`$, and $`S = T \circ R`$, satisfying $`P = W_{++} + W_{+-} + W_{-+} + W_{--}`$ orthogonally in Frobenius norm to $`< 10^{-19}`$ (Theorem 2).

**2. Three-Phase Chromosomal Symmetry Law & Phase II Synergy (Theorems 3 & 10)**

```math
\mathcal{R}_{T/R}(P) := \frac{\mathrm{JSD}_T(P)}{\mathrm{JSD}_R(P)}, \qquad \Psi_S(P) := \frac{\mathrm{JSD}_S(P) - \max(\mathrm{JSD}_R, \mathrm{JSD}_T)}{\max(\mathrm{JSD}_R, \mathrm{JSD}_T)}
```

partitioning all chromosomes into **Phase I** ($`\mathcal{R}_{T/R} > 2`$), **Phase II** ($`1 \le \mathcal{R}_{T/R} < 2`$, uniquely marked by $`\Psi_S \in [+6.70\%, +15.32\%]`$), and **Phase III** ($`\mathcal{R}_{T/R} < 1`$, parameter-free algebraic inversion boundary).

**3. Exact GC-Independent Overlapping Sliding-Window i.i.d. Floor (Theorem 6)**

```math
\mathbb{E}\left[N\,\mathrm{JSD}_R^{\mathrm{iid,overlap}}(N)\right] = 1008 + \frac{1}{2}(5 - 20) = 1000.5\text{ nats} = \frac{2001}{2\ln 2}\text{ bits} \approx 1443.416388\text{ bits}
```

strictly independent of GC fraction $`g \in (0,1)`$ (verified in gates `S27`, `S29` to $`< 6.4 \times 10^{-12}`$).

**4. Strict-Jensen Chiral Ferromagnetism Coherence Index (Theorem 7)**

```math
\Phi_{\mathrm{ferro}} := \frac{\mathrm{JSD}_R\left(\sum_{i=1}^m w_i P_i\right)}{\sum_{i=1}^m w_i\,\mathrm{JSD}_R(P_i)} \in [0, 1]
```

evaluated identically on 1-Mb windows ($`\Phi_{\mathrm{ferro}}`$) and exact 100-kb KI-BIC satellite sectors ($`\Phi_{\mathrm{sat,100kb}}`$) via `strict_jensen_coherence()`.

**5. Strictly Strand-Invariant Cellular Budget & Exact Ontogenetic Crossing (Theorem 8)**

```math
\overline{\mathrm{JSD}}_R := \sum_k w_k\,\mathrm{JSD}_R(P_k), \qquad \overline{\mathcal{R}}_{T/R} := \frac{\overline{\mathrm{JSD}}_T}{\overline{\mathrm{JSD}}_R}, \qquad N_{\mathrm{mt}}^* = \frac{N_{\mathrm{nuc}}\left[\overline{\mathrm{JSD}}_T(P_{\mathrm{nuc}}) - \overline{\mathrm{JSD}}_R(P_{\mathrm{nuc}})\right]}{N_M\left[\mathrm{JSD}_R(P_M) - \mathrm{JSD}_T(P_M)\right]}
```

**6. Strand-Invariant Skew & Redundancy Observables (Theorems 4 & 10)**

```math
\theta_{\mathrm{axis}}(A,B) \in [0^\circ, 90^\circ], \qquad \mathcal{Q}_{\mathrm{chiral}} := (\mathrm{Pu/Py})(\mathrm{Am/Ke}) \equiv \Delta_{AT}^2 - \Delta_{GC}^2, \qquad R_6 := 6H_1 - H_6 \ge 0
```

---

## Automated Hypothesis Scoreboards (`H1–H14` & `C1–C8`)

<details>
<summary><b>Click to expand Suite 1 Human T2T-CHM13v2.0 Scoreboard (<code>H1–H14</code>, Theorem S16)</b></summary>

| ID | Hypothesis / Myth / Artifact Check | Verdict | Quantitative Evidence (`v2.0.8`) |
|---|---|---|---|
| **H1** | Was `chrY`'s euchromatic chiral excess caused by satellite boundary leakage? | **NUANCED (34% LEAKAGE + 1/L + TSPY)** | Raw Euch `4.26e-4` $`\to`$ Guard ±200kb `2.80e-4` (`-34.2%`); residual resolved by $`1/L`$ scaling + `TSPY` ablation (`H13`). |
| **H2** | Are `chrX` and `chrY` opposite reverse-complement mirror dipoles? | **REFUTED** | Whole $`\cos W_{+-} = -0.0005`$ (`#132/276`, orthogonal); `PAR1/PAR2` co-aligned `+0.90` to `+0.9995`; `chrX` self-dual. |
| **H3** | Is `chrY` a degenerate wasteland and why does `YY` collapse? | **NUANCED (TWO-LAYER)** | Whole `YY` loses `44.9%` vocab (`1629.9` vs. `2955.5`), but Guard `chrY` (`2960.5`, GC `39.98%`) exceeds `chrX` (`2927.3`, GC `39.09%`). |
| **H4** | Do uniparental chromosomes occupy distinct broken-mirror Klein $`V_4`$ phases? | **CONFIRMED** | 4-order hierarchy: Guard `chrX` `2528.8×` (Phase I) $`\to`$ Father `chrY` `1.20×` (Phase II) $`\to`$ Mother `chrM` `0.29×` (Phase III). |
| **H5** | At conception, is Father's Y-sperm or Mother's Oocyte more chirally broken? | **CONFIRMED (MOTHER OOCYTE)** | Oocyte (`200k chrM = 3.314 Gb`) exceeds Y-sperm by **`19.0×`** strictly strand-invariant (`235.0×` linear). |
| **H6** | Are Mother's `chrM` and Father's `chrY` on orthogonal chemical axes? | **CONFIRMED (NEAR-ORTHOGONAL)** | Strand-invariant axis angle `62.9°` (`63.1°` vs. `Yq12`): `chrM` `63.9°` (`Am/Ke`) vs. `Yq12` `0.8°` (`Pu/Py`). |
| **H7** | Does Human `chrY` `XTR` (`3–4 Myr`) retain a 6-mer match to `chrX(Xq21)`? | **CONFIRMED** | `JSD(Y_XTR, X_Xq21) = 0.00044` bits — `12.8×` closer to donor `chrX` than to neighboring `chrY(XDR_q)` (`0.00560` bits). |
| **H8** | Do `chrY` P1–P8 palindromes preserve stronger mirror symmetry than `TSPY`? | **CONFIRMED** | `AMP_palindromes` `2.70e-3` (`14.2×`; `174.2×` Guard) is **`16.9×`** cleaner than tandem `TSPY` (`4.57e-2`, `1.73×`). |
| **H9** | Do all autosomes stay in Phase I, leaving only `chrY` & `chrM` broken? | **NUANCED (HSAT2 OVERLAP)** | `22/22` autosomes stay in Phase I in Guard euchromatin, but whole `chr16` (`16.5%` HSat2, `0` flips) enters Phase II (`1.55×`). |
| **H10** | At what exact `chrM` mass / copy number does the embryo cross $`\mathcal{R}_{T/R} = 1`$? | **CONFIRMED (PRE-ZGA CLEAVAGE)** | Strand-invariant $`N_{\mathrm{mt}}^* = 56{,}748`$ (`13.33%` mtDNA mass; `~3.52`-cell at $`N_0 = 200\text{k}`$; `2–8` cell window). |
| **H11** | Does `chrX` euchromatin show excess 6-mer compression beyond low GC? | **REFUTED (GC-CONFOUNDED)** | Raw Guard `Eff6` rank `#4/24` drops to **`#20/24`** under GC-controlled $`R_6 = 6H_1 - H_6`$ (`0.2767` bits, matching `chr5`). |
| **H12** | Can a blind strand-invariant `mod 5` barometer separate Male (`XY`) vs. Female (`XX`)? | **CONFIRMED (STRAND-INV. $`W_{-+}`$)** | `W_mp(11)/W_mp(10)`: `46-chr` Male `2.018×` vs. Female `1.750×` (`+15.3%`); Y-sperm `2.333×` vs. X-sperm `1.750×` (`+33.3%`). |
| **H13** | Does `chrY`'s euchromatic scar survive $`1/L`$ scaling, and is `TSPY` its driver? | **CONFIRMED (TSPY-DRIVEN)** | Autosome OLS $`\alpha = 1.264`$ ($`R^2 = 0.77`$): `chrY` excess drops from `1.81×` to **`0.88×`** after surgical `1.20-Mb` `TSPY` ablation. |
| **H14** | Does Phase II of `chrY` survive natural `Yq12` polymorphism (`45–85 Mb`)? | **CONFIRMED (ROBUST FOR `Yq12 > 0`)** | Locked in Phase II from Short-Y (`45.1 Mb`, `1.33×`) to Long-Y (`85.0 Mb`, `1.15×`); only `Yq12=0` (`27.8 Mb`) exits to Phase I (`8.05×`). |

</details>

<details>
<summary><b>Click to expand Suite 2 Cross-Kingdom Evolutionary Scoreboard (<code>C1–C8</code>, Theorem C6)</b></summary>

| ID | Evolutionary Hypothesis / Paradox | Verdict | Quantitative Evidence (`v2.0.8`) |
|---|---|---|---|
| **C1** | Do ALL animal mtDNAs across Mammals, Birds, Nematodes & Rotifers sit in Phase III? | **CONFIRMED (UNIVERSAL 6/6)** | Human `0.29×`, Chimp `0.30×`, Gorilla `0.31×`, Chicken `0.28×`, *C. elegans* `0.42×`, *P. citrina* `0.34×`. |
| **C2** | Does the blind strand-invariant 1-Mb scanner detect `XTR` ONLY in Human `chrY`? | **CONFIRMED (HUMAN-ONLY NEEDLE)** | Human `chrY` min `0.00108` @ `3–6 Mb` (`350.4×` sharpness) vs. Chimp `0.00441` (`4.1×`) & Gorilla `0.00413` (`3.8×`). |
| **C3** | Without Human's 35-Mb `Yq12`, does Chimp T2T `chrY` stay in Phase II? | **OBSERVED: PHASE II** | Chimp `chrY` (`36.45 Mb`, `39.6%` sat, $`\Phi_{\mathrm{ferro}} = 0.337`$): `T/R = 1.96×`, $`\Psi_S = +6.70\%`$. |
| **C4** | Does Gorilla's satellite-rich `chrY` (`68.1%` sat) enter Phase II? | **OBSERVED: PHASE I (ANTIFERRO)** | Gorilla `chrY` (`67.41 Mb`): `85.4%` antiferromagnetic cancellation ($`\Phi_{\mathrm{ferro}} = 0.146`$, peak $`\Delta_{\mathrm{mir}} = +0.931`$ bits) $`\to`$ `3.95×`. |
| **C5** | In inverted-`ZW` birds, does maternal `chrW` break mirror symmetry more than male `chrZ`? | **CONFIRMED (FLIPS TO MOTHER W)** | Chicken `chrW` (`4.51×`) breaks mirror symmetry **`157.2×`** stronger than male `chrZ` (`687.3×`), at max vocab `3338.8`. |
| **C6** | In self-fertilizing `XX` *C. elegans* (meiosis, no `Y`), does Phase II vanish? | **CONFIRMED (NO PHASE II)** | Nuclear `234.5×` (Phase I; `chrI` hits `1.05×` i.i.d. floor) vs. `chrM` `0.42×` (Phase III). |
| **C7** | After `>40 Myr` without males, does asexual *Adineta vaga* preserve Phase I? | **CONFIRMED (PHASE I PRESERVED)** | All 6 chromosomes (`100.82 Mb`): `741.3×` whole, `762.6×` Guard vs. bdelloid mtDNA `0.34×`. |
| **C8** | How does the Mother (`chrM`) vs. Heterogametic (`Y/W`) skew angle vary across lineages? | **OBSERVED ACROSS SPECIES** | Apes `56.3°–65.3°` (Human `62.9°`, Chimp `56.3°`, Gorilla `65.3°`); Chicken `chrW` `14.7°` (tiny net skew norm `0.0055`). |

</details>

---

## Quick Start

### Requirements
- **Python 3.9 – 3.13+**
- `numpy` (required), `matplotlib` (optional, for regenerating the 8 300-DPI PNG figures)

```bash
pip install numpy matplotlib
```

### 1. Run the AST Zero-RNG Guard + 31/31 Algebraic Self-Tests (`< 2 s`, offline)
```bash
python3 klein_sex_mirror_unified_v2.0.8.py --self-test
```

### 2. Full End-to-End Reproduction (All 3 Suites + All 8 Figures)
```bash
# Downloads public NCBI RefSeq FASTA records automatically on first run
# (deterministic mtime=0 gzip headers) and caches matrices for < 30 s re-runs
python3 klein_sex_mirror_unified_v2.0.8.py --suite all

# Run a single suite if desired
python3 klein_sex_mirror_unified_v2.0.8.py --suite human
python3 klein_sex_mirror_unified_v2.0.8.py --suite comparative

# Offline regeneration of JSON/MD reports & 300-DPI figures from existing caches
python3 klein_sex_mirror_unified_v2.0.8.py --suite all --no-download
```

---

## Repository Structure

```text
klein-sex-mirror-audit/
├── klein_sex_mirror_unified_v2.0.8.py        # Standalone Zero-RNG (p = 0) engine (31/31 self-tests)
├── klein_sex_mirror_unified.tex              # Publication LaTeX manuscript (Paper 5)
├── klein_sex_mirror_unified.pdf              # Compiled 22-page manuscript (300-DPI figures)
├── results_sex_chr_mirror/                   # Suite 1: Human T2T-CHM13v2.0 (25 chr)
│   ├── sex_chr_mirror_audit.json
│   ├── sex_chr_mirror_report.md
│   └── fig1..fig5 (*.png, 300 DPI)
├── results_comparative_sex_mirror/           # Suite 2: 6-Species Comparative Atlas (27 chr)
│   ├── comparative_sex_mirror_audit.json
│   ├── comparative_sex_mirror_report.md
│   └── fig_comp1..fig_comp2 (*.png, 300 DPI)
├── results_unified_klein_v2/                 # Suite 3: Pan-Kingdom Synthesis Laws (THM-U1..U5)
│   ├── unified_pan_kingdom_audit.json
│   ├── unified_pan_kingdom_report.md
│   └── fig8_unified_pan_kingdom_laws.png
├── .github/workflows/verify.yml              # Automated CI: SHA-256 + 31/31 self-test matrix
├── .gitignore                                # Excludes large FASTA/NPZ caches
├── LICENSE                                   # MIT License
└── README.md
```

---

## Verification & Cryptographic Provenance

Verify engine integrity and run all 31 algebraic proofs locally in one command:

```bash
echo "96e4bc16a6b4a18105424a4f41ce683736e0b15a4f40a1022a677dc620901214  klein_sex_mirror_unified_v2.0.8.py" | sha256sum -c - \
  && python3 klein_sex_mirror_unified_v2.0.8.py --self-test
```

- **Script SHA-256 (`klein_sex_mirror_unified_v2.0.8.py`):** `96e4bc16a6b4a18105424a4f41ce683736e0b15a4f40a1022a677dc620901214`
- **Zero-RNG AST Guard (`S0`):** Parses the engine's own Abstract Syntax Tree at startup and aborts on any `random`, `secrets`, `default_rng`, `RandomState`, or `urandom` import or call.
- **Deterministic FASTA Archives:** Fresh downloads write `mtime=0` gzip headers for byte-reproducible `.fna.gz` SHA-256 digests.
- **Runtime Benchmark:** `5555.95 s` fresh end-to-end (`4448.7 s` Human 25-chr + `1072.7 s` Comparative 27-chr + plotting & unified synthesis, Python 3.12.1 / NumPy 2.3.2 / Matplotlib 3.10.6 on macOS x86_64); **`< 30 s`** resuming from cached matrices.

<details>
<summary><b>Click to inspect the full 31/31 Startup Algebraic Verification Matrix (<code>S0–S31</code>)</b></summary>

| Gate | Check Identifier | Observed | Exact Invariant / Analytical Proof |
|---|---|---|---|
| `S0` | `S0_ast_zero_rng_verified` | `true` | AST source audit confirms zero RNG imports or calls. |
| `S1` | `S1_revcomp_equals_R_err` | `0.0` | Exact $`B^{(d)}(\mathrm{rc}(s)) = R(B^{(d)}(s))`$ & `R_FLAT_PERM` identity. |
| `S2` | `S2_X_plus_RX_chiral_zero` | `0.0` | $`X + R(X)`$ annihilates $`W_{+-}, W_{--}`$ and sets $`\mathrm{JSD}_R = 0.0`$. |
| `S3` | `S3_screen_4term_and_PR2_err` | `1.11e-16` | Exact 4-term screen chain, $`\lvert D_{5'} - D_{3'}\rvert = 0`$, & bit-exact fast screen (`0.0` diff). |
| `S4` | `S4_Pi_env_V4_comm_err` | `2.17e-19` | Exact $`V_4`$ commutation and idempotence of $`\Pi_{\mathrm{env}}`$. |
| `S5` | `S5_mirror_dipole_cancellation_ok` | `true` | $`(X, R(X))`$ yields $`\eta_{+-} = \eta_{--} = 0`$, $`\eta_{-+} = 2.0`$. |
| `S6` | `S6_delta_mir_entropy_identity_err` | `2.22e-16` | Exact $`\Delta_{\mathrm{mir}}`$ Shannon entropy difference identity. |
| `S7` | `S7_mod5_DYZ1_aliasing_ok` | `true` | Ideal $`(\texttt{GGAAT})_n`$: $`\Vert W_{-+}\Vert^2 = 0`$ ($`d = 10`$) vs. $`> 10^{-4}`$ ($`d = 11`$). |
| `S8` | `S8_KI_BIC_partition_ok` | `true` | Constrained KI-BIC plateau recovery & zero false positives. |
| `S9` | `S9_palindrome_pos_and_PR2_null_zero_ok` | `true` | Synthetic palindrome $`\Delta_{\mathrm{mir}} > 10^{-4}`$; PR2 null $`= 0.0`$. |
| `S10` | `S10_harmonic_Neff_exact_ok` | `true` | Exact harmonic $`N_{\mathrm{eff}} = 4N_X N_Y / (N_X + N_Y)`$. |
| `S11` | `S11_klein_V4_3orbit_group_closure_ok` | `true` | Exact $`T^2 = R^2 = S^2 = I`$, $`TR = RT = S`$ group closure. |
| `S12` | `S12_chrM_catalog_and_motif_table_ok` | `true` | Compact 16.5-kb mitochondrial catalog & motif table. |
| `S13` | `S13_forensic_GGAAT_ATTCC_mirror_delta_bits` | `1.0` | Ideal $`(\texttt{GGAAT})_n`$ vs. $`(\texttt{ATTCC})_n`$ yields $`\Delta_{\mathrm{mir}} = 1.0`$ bit. |
| `S14` | `S14_guardband_200kb_erosion_ok` | `true` | Exact $`\pm 2`$-sector morphological satellite-boundary erosion. |
| `S15` | `S15_strand_convention_immunity_err` | `8.88e-16` | Strict invariance of $`H_6, \mathrm{JSD}_R, \mathrm{JSD}_T, \mathrm{JSD}_S`$ under $`C \leftrightarrow R(C)`$. |
| `S16` | `S16_orthogonal_PuPy_AmKe_strand_inv_angle_deg` | `90.0°` | Orthogonal $`(\mathrm{Pu/Py}, \mathrm{Am/Ke})`$ axes invariant under $`R`$. |
| `S17` | `S17_physical_copy_number_scale_exact_ok` | `true` | Exact copy-number scale invariance of $`H_6`$ and $`\mathrm{JSD}_R`$. |
| `S18` | `S18_batched_multilag_exact_err` | `0.0` | Batched 10-lag counter bit-identical to single-lag. |
| `S19` | `S19_ontogenetic_bisection_TR_err` | `0.0` | Exact bisection root $`\mathcal{R}_{T/R}(N_{\mathrm{mt}}^*) = 1.0`$. |
| `S20` | `S20_biophysics_and_scaling_OLS_ok` | `true` | Exact dsDNA molecular weights & OLS $`\alpha = 1.0`$ recovery. |
| `S21` | `S21_mod5_barometer_ok` | `true` | Blind lag `11/10` $`\bmod\,5`$ resonance contrast verification. |
| `S22` | `S22_yq12_polymorphism_monotonic_ok` | `true` | Strict monotonicity of $`\mathrm{JSD}_R`$ under `Yq12` expansion. |
| `S23` | `S23_exact_iid_floor_2016_pairs` | `1454.2366` | Independent-draw i.i.d. floor $`2016/(2\ln 2 \cdot N)`$ bits. |
| `S24` | `S24_strand_invariant_cell_budget_err` | `2.22e-16` | $`\overline{\mathrm{JSD}}_R`$ invariant under flipping any subset of chromosomes. |
| `S25` | `S25_ferromagnetism_phi_exact_ok` | `true` | Exact Jensen $`\Phi_{\mathrm{ferro}} = 1.0`$ (aligned) vs. `0.0` (antiferro). |
| `S26` | `S26_blind_XTR_both_strands_ok` | `true` | $`\min(\mathrm{JSD}_{\mathrm{dir}}, \mathrm{JSD}_{\mathrm{mir}})`$ detects both orientations. |
| `S27` | `S27_exact_overlap_iid_floor_GC_inv_nats` | `1000.5` | GC-independent overlapping i.i.d. floor $`2001/(2\ln 2 \cdot N)`$ bits. |
| `S28` | `S28_strand_invariant_ontogenetic_crossing_err` | `0.0` | Closed-form strand-invariant crossing $`\overline{\mathcal{R}}_{T/R}(N_{\mathrm{mt}}^*) = 1.0`$. |
| `S29` | `S29_exact_overlap_floor_3line_proof_err` | `6.37e-12` | Exact 3-line proof of `1000.5` nats across $`g \in \{0.23, 0.41, 0.77\}`$. |
| `S30` | `S30_strand_invariant_PsiS_Qchiral_R6_err` | `1.39e-17` | Strict strand-convention invariance of $`\Psi_S`$, $`\Delta_{AT}\Delta_{GC}`$, $`\mathcal{Q}_{\mathrm{chiral}}`$, & $`H_1`$. |
| `S31` | `S31_strict_jensen_coherence_helper_ok` | `true` | Unified `strict_jensen_coherence()` on aligned (`1.0`), antiferro (`0.0`), & `3:1` mixed. |

</details>

---

## Scope Boundaries & Epistemic Firewall

1. **Composite Human Reference:** T2T-CHM13v2.0 combines haploid-derived `CHM13hTERT` autosomes/`chrX` with the `HG002` male `chrY` and `rCRS` `chrM`.
2. **Annotation-Blind Observables:** Every metric is an exact sequence-level $`V_4`$ invariant computed directly from raw FASTA without RepeatMasker or gene annotations.
3. **Physical Meaning of $`K_{\mathrm{mir}}`$:** The pan-kingdom constant $`K_{\mathrm{mir}} \approx 2.27 \times 10^{-3}\text{ Mb}\cdot\text{bits}`$ (`1.57×` above the exact overlapping i.i.d. floor $`1.443 \times 10^{-3}\text{ Mb}\cdot\text{bits}`$) reflects finite-size megabase isochore/domain heterogeneity superimposed on the exact $`1/N`$ sampling floor.
4. **Module `S22` Baseline Table:** The binomial couples sex-ratio reference table serves solely as an illustrative analytical baseline model and is not inferred from FASTA counts.

---

## Companion Series (*Double-Stranded Codon Torus*)

| Papers | Focus | Repository & Preprints |
|---|---|---|
| **Papers 1–3** | Coding genes, synthetic genomes (`JCVI-syn1.0/3.0`) & therapeutic mRNAs | [Dr-Logvinovich/codon-torus-syntax](https://github.com/Dr-Logvinovich/codon-torus-syntax) · Zenodo: [`23287684`](https://doi.org/10.5281/zenodo.23287684), [`23508080`](https://doi.org/10.5281/zenodo.23508080), [`23695321`](https://doi.org/10.5281/zenodo.23695321) |
| **Paper 4** | Human T2T-CHM13v2.0 24-chromosome toric disk atlas | [Dr-Logvinovich/human-t2t-torus-atlas](https://github.com/Dr-Logvinovich/human-t2t-torus-atlas) |
| **Paper 5** | **Human sex chromosomes & six metazoan genomes (600 Myr) — *this repository*** | [Dr-Logvinovich/klein-sex-mirror-audit](https://github.com/Dr-Logvinovich/klein-sex-mirror-audit) |

---

## Citation

```bibtex
@misc{LogvinovichPerez2026_Paper5,
  author       = {Logvinovich, Victor and Perez, Jean-Claude},
  title        = {A Complete Zero-RNG Klein V4 Mirror and Symmetry-Breaking Audit of Human Sex Chromosomes and Six Metazoan Genomes: Three-Phase Chromosomal Law, Chiral Ferromagnetism, Ontogenetic Cleavage Transition, and Pan-Kingdom 1/L Scaling},
  year         = {2026},
  month        = dec,
  publisher    = {GitHub},
  howpublished = {\url{https://github.com/Dr-Logvinovich/klein-sex-mirror-audit}},
  note         = {Engine v2.0.8 (Zero-RNG, p=0, 31/31 algebraic self-tests, SHA-256: 96e4bc16a6b4a18105424a4f41ce683736e0b15a4f40a1022a677dc620901214)}
}
```
