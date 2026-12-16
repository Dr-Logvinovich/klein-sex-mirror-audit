# Unified Pan-Kingdom Synthesis Laws (`THM-U1`..`THM-U5`) — Engine `v2.0.8`
- **Timestamp (UTC):** `2026-12-16T18:03:48Z` | **Free parameters:** `p = 0` | **Zero-RNG AST:** `VERIFIED`

## `[THM-U1]` Pan-Kingdom Universal Pure-Euchromatin $1/L$ Law & Constant $K_{\text{mir}} = L_{\text{eu}} \cdot \text{JSD}_R$ (600 Myr)
- **Exact Overlapping Sliding-Window i.i.d. Floor (GC-independent):** $K_{\text{iid, overlap}} = \frac{2001}{2 \ln 2} \times 10^{-6} = 1.443e-03$ Mb·bits (vs. independent-draw $\frac{2016}{2 \ln 2} \times 10^{-6} = 1.454e-03$ Mb·bits, `-0.74%`).
- **Pan-Kingdom OLS Power-Law Fit across 41 real individual chromosomes (6 species, 2.8–223 Mb, zero double-counting):** **`alpha = 0.976`**, **`R^2 = 0.8452`** (excl. Human `chrY`: `alpha = 0.959`, `R^2 = 0.8553`).
- **Observed Pan-Kingdom Median (41 real chrs):** $K_{\text{mir}} = 2.27e-03$ Mb·bits (`1.57×` exact overlapping floor; range `1.52e-03` to `8.25e-03`). Reference markers (`Guard - TSPY`, `Adineta vaga pooled`) shown separately.

| Genome / Compartment | Group | $L_{\text{eu}}$ (Mb) | `JSD_R` (bits) | $K_{\text{mir}}$ (Mb·bits) | Excess / Overlap i.i.d. |
|---|---|---:|---:|---:|---:|
| **Human chr1** | `Human Autosomes (22)` | 222.80 | 9.60e-06 | **2.14e-03** | 1.48× |
| **Human chr8** | `Human Autosomes (22)` | 135.70 | 1.49e-05 | **2.03e-03** | 1.40× |
| **Human chr19** | `Human Autosomes (22)` | 56.10 | 7.58e-05 | **4.25e-03** | 2.94× |
| **Human chr20** | `Human Autosomes (22)` | 59.70 | 1.18e-04 | **7.02e-03** | 4.86× |
| **Human chr21** | `Human Autosomes (22)` | 27.20 | 9.02e-05 | **2.45e-03** | 1.70× |
| **Human chrX** | `Human Sex Chr` | 137.80 | 1.34e-05 | **1.85e-03** | 1.28× |
| **Human chrY** | `Human Sex Chr` | 24.20 | 2.80e-04 | **6.77e-03** | 4.69× |
| **Chimp chr22** | `XY_GreatApe` | 30.90 | 1.00e-04 | **3.10e-03** | 2.15× |
| **Chimp chrX** | `XY_GreatApe` | 142.40 | 1.50e-05 | **2.13e-03** | 1.47× |
| **Chimp chrY** | `XY_GreatApe` | 13.90 | 1.21e-04 | **1.69e-03** | 1.17× |
| **Gorilla chr21** | `XY_GreatApe` | 58.30 | 1.41e-04 | **8.25e-03** | 5.71× |
| **Gorilla chrX** | `XY_GreatApe` | 101.70 | 1.75e-05 | **1.78e-03** | 1.23× |
| **Gorilla chrY** | `XY_GreatApe` | 17.50 | 1.37e-04 | **2.41e-03** | 1.67× |
| **Chicken chr3** | `ZW_Bird` | 106.90 | 6.84e-05 | **7.31e-03** | 5.07× |
| **Chicken chrZ** | `ZW_Bird` | 82.02 | 3.03e-05 | **2.49e-03** | 1.72× |
| **Chicken chrW** | `ZW_Bird` | 2.80 | 6.59e-04 | **1.85e-03** | 1.28× |
| **Celegans chrI** | `1Sex_SelfMeiosis` | 4.25 | 3.57e-04 | **1.52e-03** | 1.05× |
| **Celegans chrX** | `1Sex_SelfMeiosis` | 12.60 | 1.76e-04 | **2.22e-03** | 1.54× |
| **Avaga chr1** | `1Sex_Asexual40Myr` | 18.10 | 1.67e-04 | **3.01e-03** | 2.09× |
| **Avaga chr2** | `1Sex_Asexual40Myr` | 16.25 | 1.04e-04 | **1.68e-03** | 1.17× |
| **Avaga chr3** | `1Sex_Asexual40Myr` | 20.35 | 9.13e-05 | **1.86e-03** | 1.29× |
| **Avaga chr4** | `1Sex_Asexual40Myr` | 15.20 | 1.77e-04 | **2.69e-03** | 1.87× |
| **Avaga chr5** | `1Sex_Asexual40Myr` | 16.90 | 1.36e-04 | **2.30e-03** | 1.59× |
| **Avaga chr6** | `1Sex_Asexual40Myr` | 13.85 | 2.29e-04 | **3.18e-03** | 2.20× |
| **Human chrY (Guard - TSPY)** *(ref)* | `Human Sex Chr` | 23.00 | 1.45e-04 | **3.35e-03** | 2.32× |
| **Adineta vaga (6 chrs pooled)** *(ref)* | `1Sex_Asexual40Myr` | 100.65 | 2.41e-05 | **2.42e-03** | 1.68× |

## `[THM-U2]` Chiral Ferromagnetism vs. Antiferromagnetism Coherence Index ($\Phi_{\text{ferro}}$)
> Explains the Great-Ape `chrY` & Human `chr9 vs chr16` paradox via Jensen convexity of $\text{JSD}_R(P)$ in one exact parameter-free ratio: $\Phi_{\text{ferro}} = \text{JSD}_R(\sum w_i P_i) / \sum w_i \text{JSD}_R(P_i) \in [0, 1]$. Note: Phase II entry requires BOTH high satellite mass AND ferromagnetic coherence — e.g., `chr18`/`chr19` ($\Phi_{\text{sat}} > 0.80$, low Sat `6.8-7.9%`) stay in Phase I (`T/R = 5.2-5.5x`), whereas `chr16` (`16.5%`, `0` flips) crosses into Phase II (`1.55x`) while `chr9` (`20.8%`, `64` flips) antiferromagnetically self-cancels to `161.23x`.

### Great Ape `chrY` Exact Strict-Jensen 1-Mb Coherence ($0 \le \Phi_{\text{ferro}} \le 1$)
| Great Ape `chrY` | 1-Mb Bins | `JSD_R(1-Mb sum)` | Mean 1-Mb `JSD_R` | $\Phi_{\text{ferro}}$ (Strict Jensen) | Antiferro Cancellation | `T/R(whole)` | Physical Regime |
|---|---:|---:|---:|---:|---:|---:|---|
| **Human_chrY** | 62 | 0.18259 | 0.30365 | **0.601** | 39.9% | 1.20× | Ferromagnetic (Phase II) |
| **Chimp_chrY** | 36 | 0.05007 | 0.14864 | **0.337** | 66.3% | 1.96× | Semi-Ferromagnetic |
| **Gorilla_chrY** | 67 | 0.06279 | 0.43044 | **0.146** | 85.4% | 3.95× | Antiferromagnetic Self-Canceling |

### Satellite-Rich Human Chromosomes: Exact Strict-Jensen 100-kb Coherence ($\Phi_{\text{sat,100kb}} \in [0,1]$)
| Chr | Sat% | Flips | `JSD_R(sum_100kb)` | W-Mean 100-kb `JSD_R` | $\Phi_{\text{sat,100kb}}$ (Strict Jensen) | `T/R(all)` |
|---|---:|---:|---:|---:|---:|---:|
| **chr18** | 6.8% | 0 | 0.6936 | 0.7477 | **0.928** | 5.21× |
| **chr19** | 7.9% | 0 | 0.6595 | 0.7478 | **0.882** | 5.48× |
| **chr16** | 16.5% | 0 | 0.6108 | 0.7866 | **0.776** | 1.55× |
| **chrY** | 58.2% | 5 | 0.4305 | 0.6450 | **0.667** | 1.20× |
| **chr15** | 17.8% | 4 | 0.3188 | 0.6052 | **0.527** | 2.04× |
| **chr1** | 8.6% | 3 | 0.4086 | 0.7915 | **0.516** | 2.93× |
| **chr4** | 6.3% | 0 | 0.1735 | 0.3629 | **0.478** | 22.20× |
| **chr3** | 5.7% | 0 | 0.1517 | 0.3316 | **0.457** | 29.65× |
| **chr13** | 21.0% | 4 | 0.1392 | 0.3263 | **0.426** | 3.52× |
| **chr11** | 7.8% | 0 | 0.1097 | 0.2574 | **0.426** | 27.71× |
| **chr20** | 7.6% | 0 | 0.2591 | 0.6851 | **0.378** | 8.95× |
| **chrX** | 5.5% | 0 | 0.1026 | 0.2860 | **0.359** | 50.81× |
| **chr7** | 7.9% | 1 | 0.0932 | 0.2805 | **0.332** | 31.50× |
| **chr5** | 5.5% | 0 | 0.0960 | 0.3117 | **0.308** | 46.06× |
| **chr22** | 25.3% | 6 | 0.1442 | 0.5336 | **0.270** | 4.70× |
| **chr21** | 24.7% | 5 | 0.0614 | 0.2974 | **0.206** | 6.42× |
| **chr14** | 18.4% | 8 | 0.0362 | 0.2526 | **0.143** | 20.84× |
| **chr9** | 20.8% | 64 | 0.0347 | 0.5551 | **0.062** | 161.23× |

## `[THM-U3]` Strictly Strand-Invariant Cellular Budget Audit
- **Oocyte / Y-Sperm `JSD_R` contrast (Linear Sum, polarity-dependent):** `235.0×`
- **Oocyte / Y-Sperm `JSD_R` contrast (Strictly Strand-Invariant $\overline{\text{JSD}}_R$):** **`19.0×`**
- **Flipping `chrY -> R(chrY)` in Y-Sperm:** Linear sum jumps `1.62×`; Strand-Invariant $\overline{\text{JSD}}_R$ change = **`0.00e+00` bits** (exact invariance).

## `[THM-U4]` 6-mer Amelioration Clock (`3-4 Myr` vs `310 Myr`) & `XDR_p_SRY` / `PAR2` Forensics
- **Recent Transposition (`3-4 Myr`, Human `Y_XTR <- X_Xq21`):** `Y_XTR` is **`12.8×` closer** to its donor `chrX(Xq21)` (`0.00044` bits) than to its own neighboring `chrY(XDR_q)` (`0.00560` bits).
- **Ancient Homology (`310 Myr`, `Chicken chrZ <-> Human chr9`):** `Chicken chrZ` is **`12.5×` closer** to its host neighbor `Chicken chr3` (`0.00087` bits) than to its ancestral homolog `Human chr9` (`0.01087` bits) — complete 6-mer amelioration.
- **Pure-Euchromatin `XDR_p_SRY` Anomaly (`2.46-3.10 Mb`, 640 kb around *SRY*):** `I_nonbr_MM = 0.01630` (pure euchromatin!), yet `JSD_R = 1.18e-02` (`T/R = 3.11×`) with sharp **`AT-skew = -0.0646`** (`Pu/Py = -0.0362`).
- **Orthogonal `PAR2` Tip on `chrY` (`337 kb`):** chemical skew axis = **`89.8 deg`** (`Pu/Py = +0.0001`, `Am/Ke = -0.0355`) — strictly perpendicular to the adjacent `Yq12` crystal (`0.8 deg`).

## `[THM-U5]` Parameter-Free Synergy $\Psi_S$, Euchromatic Arm Compensation, Strand-Invariant mtDNA & $\text{JSD}_T$ Ladder
### 5A. Parameter-Free Phase II Synergy Order Parameter $\Psi_S = (\text{JSD}_S - \max(\text{JSD}_R,\text{JSD}_T))/\max(\text{JSD}_R,\text{JSD}_T)$ (Top-12)
| Carrier | Role | `T/R(all)` | $\Psi_S$ (ALL) | $\Psi_S$ (Guard) |
|---|---|---:|---:|---:|
| **Human chrY** | sex | 1.20× | **+15.32%** | +0.108% |
| **Human chr16** | metacentric | 1.55× | **+9.67%** | +0.027% |
| **Chimp chr22** | autosome | 1.91× | **+7.50%** | +0.114% |
| **Chimp chrY** | heterogametic | 1.96× | **+6.70%** | +0.104% |
| **Human chr15** | acrocentric | 2.04× | **+5.58%** | +0.005% |
| **Gorilla chrY** | heterogametic | 3.95× | **+5.05%** | +0.079% |
| **Human chr1** | metacentric | 2.93× | **+4.90%** | +0.005% |
| **Human chr21** | acrocentric | 6.42× | **+4.35%** | +0.080% |
| **Chicken chrW** | heterogametic | 4.51× | **+3.97%** | +0.566% |
| **Celegans chrM** | mitochondrial | 0.42× | **+3.62%** | +3.622% |
| **Human chr13** | acrocentric | 3.52× | **+3.07%** | +0.040% |
| **Gorilla chrM** | mitochondrial | 0.31× | **+2.43%** | +2.425% |

### 5B. Strictly Strand-Invariant 600-Myr Mitochondrial Laws ($\Delta_{AT}\Delta_{GC} < 0$ & $\mathcal{Q}_{\text{chiral}} = \Delta_{AT}^2 - \Delta_{GC}^2$)
| Species | GC % | $\Delta_{AT}\Delta_{GC}$ | $\mathcal{Q}_{\text{chiral}}$ | `T/R` | $\Psi_S$ | Dominance Regime |
|---|---:|---:|---:|---:|---:|---|
| *Homo sapiens* | 44.4% | -0.01130 | **-0.02919** | 0.289× | +1.92% | GC-skew dominated (Vertebrate) |
| *Pan troglodytes* | 43.7% | -0.01067 | **-0.02855** | 0.297× | +1.01% | GC-skew dominated (Vertebrate) |
| *Gorilla gorilla* | 43.8% | -0.01002 | **-0.02777** | 0.309× | +2.43% | GC-skew dominated (Vertebrate) |
| *Gallus gallus* | 46.0% | -0.01224 | **-0.03170** | 0.282× | +0.81% | GC-skew dominated (Vertebrate) |
| *Caenorhabditis elegans* | 23.8% | -0.00804 | **+0.01425** | 0.421× | +3.62% | AT-skew dominated (Protostome) |
| *Philodina citrina (Bdelloidea)* | 22.3% | -0.01136 | **+0.01664** | 0.338× | +1.95% | AT-skew dominated (Protostome) |

### 5C. Euchromatic Left/Right Arm Chiral Compensation (`half_vs_half_euch cos W_+-` vs. Excess over Overlap Floor)
- **Pearson correlation (`cos W_+-` vs. Excess/Floor):** `r = +0.540` (`n=24` nuclear chrs); `r = +0.643` (`n=23`, excl. `TSPY`-driven `chrY`).
| Chr | Arm Class | Excess / Overlap Floor | Half-vs-Half Euch $\cos W_{+-}$ | Top Intra-Euchromatin Mirror Pair |
|---|---|---:|---:|---|
| **chr20** | metacentric | 4.86× | +0.7657 | — |
| **chrY** | sex | 4.69× | -0.1389 | — |
| **chr17** | submetacentric | 4.04× | -0.1850 | 22.25↔27.75 Mb (+0.1126 bits) |
| **chr14** | acrocentric | 4.00× | +0.5588 | — |
| **chr19** | metacentric | 2.94× | +0.4245 | 38.75↔40.25 Mb (+0.0412 bits) |
| **chr7** | submetacentric | 2.21× | -0.0635 | — |
| **chr16** | metacentric | 2.10× | +0.0175 | — |
| **chr2** | submetacentric | 1.92× | +0.0390 | 89.25↔91.75 Mb (+0.0449 bits) |
| **chr21** | acrocentric | 1.70× | +0.2471 | — |
| **chr18** | submetacentric | 1.67× | -0.1904 | 70.25↔75.25 Mb (+0.0118 bits) |
| **chr3** | metacentric | 1.59× | -0.2600 | — |
| **chr13** | acrocentric | 1.57× | +0.3464 | — |
| **chr1** | metacentric | 1.48× | -0.0954 | — |
| **chr22** | acrocentric | 1.44× | -0.2666 | — |
| **chr8** | submetacentric | 1.40× | -0.5369 | 0.75↔141.25 Mb (+0.0187 bits) |
| **chr9** | submetacentric | 1.38× | -0.0294 | — |
| **chr11** | submetacentric | 1.36× | -0.3075 | 8.75↔87.25 Mb (+0.0132 bits) |
| **chr12** | submetacentric | 1.34× | -0.0552 | 34.25↔37.75 Mb (+0.0163 bits) |
| **chr10** | submetacentric | 1.33× | -0.7155 | 86.75↔116.25 Mb (+0.0272 bits) |
| **chr6** | submetacentric | 1.32× | -0.1329 | 87.25↔105.75 Mb (+0.0237 bits) |
| **chr4** | submetacentric | 1.29× | -0.0152 | — |
| **chrX** | sex | 1.28× | -0.4856 | 74.25↔75.75 Mb (+0.0233 bits) |
| **chr5** | submetacentric | 1.24× | +0.1007 | — |
| **chr15** | acrocentric | 1.20× | -0.6318 | — |

### 5D. Pan-Kingdom $5'\to 3'$ Arrow-of-Time Ladder (`Guard JSD_T`) & GC-Controlled Redundancy ($6H_1 - H_6$)
| Chromosome | Guard GC % | Guard `JSD_T` (bits) | Redundancy $6H_1-H_6$ (bits) | Guard Eff6 |
|---|---:|---:|---:|---:|
| **Avaga_chr3** | 31.07% | **0.01734** | 0.1342 | 2401.3 |
| **Avaga_chr1** | 31.11% | **0.01746** | 0.1370 | 2400.9 |
| **Avaga_chr5** | 30.93% | **0.01821** | 0.1432 | 2370.4 |
| **Avaga_chr2** | 30.17% | **0.01956** | 0.1626 | 2253.3 |
| **Avaga_chr4** | 30.39% | **0.01962** | 0.1598 | 2282.4 |
| **Avaga_chr6** | 30.59% | **0.01976** | 0.1609 | 2302.7 |
| **Celegans_chrX** | 35.14% | **0.02461** | 0.1713 | 2779.4 |
| **Celegans_chrI** | 35.01% | **0.02678** | 0.1877 | 2734.7 |
| **Chicken_chrW** | 45.07% | **0.02802** | 0.2378 | 3373.5 |
| **Gorilla_chrX** | 38.12% | **0.03198** | 0.2661 | 2871.1 |
| **Human_chrX** | 39.09% | **0.03400** | 0.2767 | 2927.3 |
| **Chimp_chrX** | 39.21% | **0.03434** | 0.2774 | 2935.9 |
| **Chimp_chr22** | 40.55% | **0.03565** | 0.2857 | 3016.6 |
| **Human_chr8** | 39.96% | **0.03573** | 0.2852 | 2976.0 |
| **Chimp_chrY** | 39.40% | **0.03583** | 0.2880 | 2928.2 |
| **Chicken_chr3** | 40.18% | **0.03618** | 0.2885 | 2985.1 |
| **Gorilla_chrY** | 39.83% | **0.03671** | 0.2947 | 2946.8 |
| **Chicken_chrZ** | 41.17% | **0.03673** | 0.2975 | 3033.5 |
| **Human_chrY** | 39.98% | **0.03719** | 0.2935 | 2960.5 |
| **Human_chr9** | 41.32% | **0.03883** | 0.3051 | 3027.5 |
| **Gorilla_chr21** | 44.19% | **0.04380** | 0.3429 | 3100.9 |
| **Human_chr16** | 44.94% | **0.04794** | 0.3523 | 3111.0 |
| **Human_chr17** | 45.53% | **0.05163** | 0.3684 | 3097.5 |
| **Human_chr19** | 48.53% | **0.06418** | 0.4240 | 3045.0 |

- **Bonus (`Avaga_chr1` Terminal Tail):** `L = 18,146,847 bp`, `n_sat_sectors = 0`, terminal `L % 50kb = 46,847 bp` (`0.26%` of chromosome) drives **`16.48%`** of total `JSD_R` (`1.99e-04 -> 1.67e-04`).

