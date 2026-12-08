---
title: Two-stage vs one-stage benchmark
description: Speed and statistical equivalence of DELTA against a one-stage negative-binomial mixed model
---

# Two-stage vs one-stage benchmark

This page reports a single controlled comparison between DELTA's two-stage
estimator and the one-stage negative-binomial mixed model it approximates. The
speed and the equivalence results come from the *same* model fits, so the cost
and the benefit of the architecture are measured on identical data.

Produced by `delta_speed.R`; the generative process lives in
`simulate_delta_nb()` in `delta_nb_sim.R`; figures by `plot_benchmark.R`.

---

## 1. Generative process

Synthetic counts are drawn from exactly the model DELTA assumes — no cell-level
Gaussian noise on the log scale (the NB dispersion *is* the cell-level noise)
and no donor-level covariates inside Stage 1 (those are collinear with the
within-donor intercept and are absorbed into $\Delta_{d0}$).

### Donor level

Genotypes for a cis-window of $S$ SNPs, with SNP 1 the causal variant:

$$G_{ds} \sim \text{Binomial}(2,\ 0.3)$$

Two genotype principal components, with PC1 deliberately correlated with the
causal dosage so the nuisance block has real confounding to remove:

$$\text{gPC}_1 = 0.4\,\widetilde{G}_{d1} + \sqrt{1-0.4^2}\,\varepsilon_d, \qquad \mathbf{H}_d = [1,\ \text{gPC}_1,\ \text{gPC}_2]$$

Donor random effects, with a **diagonal** covariance used both as the generative
truth and as the working structure:

$$\mathbf{b}_d \sim \mathcal{MVN}(\mathbf{0},\ \Sigma), \qquad \Sigma = \mathrm{diag}(0.250,\ 0.2025,\ 0.250)$$

The donor's total contextual effect vector over the $K_1 = K+1$ coordinates
(intercept plus $K$ contexts) is

$$\bf\Delta_d = G_{d}\,\bf\beta \;+\; \Gamma\,\mathbf{H}_d^{T} \;+\; \mathbf{b}_d$$

### Cell level

Per donor, $n_d \sim \text{Poisson}(\bar n)$ cells. Context scores are drawn
with equicorrelation 0.5 and an all-ones intercept column prepended:

$$[X_{di1},\ X_{di2}]^{T} \sim \mathcal{MVN}\left(\mathbf{0},\ \begin{bmatrix} 1 & 0.5 \\ 0.5 & 1\end{bmatrix}\right), \qquad \mathbf{X}_{di} = [1,\ X_{di1},\ X_{di2}]^{T}$$

Size factors are lognormal, normalised to geometric mean 1 (the `normed_sum`
convention), so $e^{\Delta_{d0}}$ is the expected count in a reference-depth
cell:

$$s_{di} = \exp(\mathcal{N}(0,\ 0.35^2)) \big/ \text{geometric mean}$$

Counts follow a negative binomial with a log link and the size factor as a fixed
offset:

$$\log \mu_{di} = \log s_{di} + \mathbf{X}_{di}^{T}\bf\Delta_d, \qquad y_{di} \sim \mathrm{NB}(\mu_{di},\ \alpha)$$

with NB2 variance $\mathrm{Var}(y_{di}) = \mu_{di} + \alpha\,\mu_{di}^2$.

### Parameter values

| Symbol | Meaning | Value |
|---|---|---|
| $D$ | donors | 100 |
| $K$ | contexts | 2 (so $K_1 = 3$ coordinates) |
| $\bar n$ | cells per donor | **50 / 150 / 400** (swept) |
| $S$ | cis-window size | **1 / 10 / 100 / 1000** (swept) |
| $\bf\beta$ | genetic effects | $(0.30,\ 0.00,\ 0.35)$ — main, context 1, context 2 |
| $\Gamma_{\cdot 1}$ | population intercept and context slopes | $(\log 1.5,\ 0.40,\ -0.25)$ |
| $\Gamma_{12},\Gamma_{22},\Gamma_{32}$ | gPC1 main, gPC1 × context | $0.10,\ 0.15,\ 0.20$ |
| $\alpha$ | overdispersion (shared) | 0.25 |
| MAF | minor allele frequency | 0.30 |
| $G$ | genes simulated | 6, all causal |

$\beta_1 = 0$ by construction: **context 1 carries no genetic interaction**,
making it the internal control throughout the results. Cell-level covariates are
switched off (`nZ = 0`) so all three arms have matching fixed and random
structures. Total cells: 5,089 / 14,865 / 40,219.

---

## 2. The three arms

All three are **cold-started** on **identical data** with a diagonal working
covariance. Arms 2 and 3 share a byte-identical Stage 1, so each pairwise
comparison isolates exactly one design choice.

| Arm | Per gene | Per SNP |
|---|---|---|
| **(1) one-stage** | — | one full NB-GLMM refit (RTMB Laplace) |
| **(2) two-stage, per-SNP $\Sigma$** | Stage 1 NB fit per donor | $\Sigma$ re-estimated jointly with $[\mathbf{b},\bf\beta]$ by REML |
| **(3) two-stage, locked $\Sigma$ (DELTA)** | Stage 1 + one REML fit of $\Sigma$ under $\bf\beta = 0$ | closed-form GEMM screen |

**1 vs 2 — the two-stage design, alone.** Both refit per SNP. The only difference 
is a cell-level Laplace GLMM over $N$ cells versus a donor-level Gaussian REML over 
$D$ summary statistics. No lock is involved.

**2 vs 3 — the null-lock, alone.** Identical Stage 1, identical estimand, identical 
Gaussian second stage. The only difference is whether $\Sigma$ is re-estimated at every 
SNP (no reuse, hence iterative) or locked once (reusable, hence the cis-window collapses 
to three GEMMs).

**Arm 1, one-stage GLMM, cannot use the null-lock trick.** $\bf\beta$ enters the 
one-stage likelihood non-linearly, so there is no moment assembly to reuse: the 
IRLS weight $\omega_i = \mu_i/(1+\alpha\mu_i)$ depends on both the genotype and 
the current $\bf\beta$. Hence, we cannot estimate the mixed-effect covariance in 
the null model and applied it to each SNP. For Arm 2 and 3, Stage 1 compresses each 
donor to $(\hat{\bf\Delta}_d, V_d)$ once, after which $\bf\beta$ appears *linearly* 
and the covariance no longer depends on it.

---

## 3. Evaluation

**Computational Cost.** DELTA's Stage 1 is charged from a **separate single-gene fit**,
giving it no credit for batching across genes; the batched figure
(0.119–0.258 s per gene over 6 genes) is recorded alongside and is roughly half
the single-gene cost. The null-lock is per gene; the screen is per gene × $S$,
timed as a median over 25 repeats. Arms 1 and 2 are per-SNP:
$G \times n_{\text{eval}} = 24$ fits measured per setting.

**StatisticalEquivalence.** Every fitted (gene, SNP, coordinate) is compared pairwise
across arms on the estimate, the standard error and the p-value. Results are
split by **causal versus null SNP**, because the lock can only absorb variance
where the genotype actually injects donor-varying slope variance; pooling the
two dilutes its cost.

Single-threaded R 4.6.1. in M1 Macbook.

---

## 4. Results

### 4.1 The two-stage estimator agrees with the one-stage model

![Agreement between one-stage and two-stage estimates](assets/benchmark/fig1_agreement.png)

*Arm 1 versus arm 2, all 216 fitted (gene, SNP, coordinate) triples. (A) effect
estimates, (B) standard errors, dashed line is $y = x$; colour is cells per
donor, symbol is coordinate. (C) mean relative disagreement against cells per
donor, with a $1/n$ reference.*

| cells/donor | $r$ (estimates) | mean rel. diff. | max abs. diff. | SE ratio (1/2) |
|---|---|---|---|---|
| 50  | 1.000 | 2.0 % | 6.9 × 10⁻³ | 0.996 |
| 150 | 1.000 | 0.6 % | 2.1 × 10⁻³ | 0.985 |
| 400 | 1.000 | 0.2 % | 6.4 × 10⁻⁴ | 0.982 |

Effect estimates are indistinguishable: $r = 1.000$ at every setting, with the
largest single disagreement anywhere being $6.9\times10^{-3}$ against effects of
0.30–0.35. p-value agreement is $r(-\log_{10}p) \geq 0.996$ and concordance at
$\alpha = 0.05$ is 1.000 in all but two cells of the grid.

The disagreement that does exist **falls roughly as $1/n_{\text{cells}}$** — 2.0 %
at 50 cells per donor, 0.2 % at 400. That is the expected behaviour and the
honest statement of the method's validity domain: Stage 1's normal approximation
$\hat{\bf\Delta}_d \sim \mathcal{MVN}(\bf\Delta_d, V_d)$ is
asymptotic in cells per donor, so the two-stage estimator converges on the
one-stage one as sequencing depth per donor grows.

??? note "Caveats for this result"

    - **Standard errors differ by a constant ~1.5–1.8 % that does not shrink with
      cells.** Arm 2 uses REML and arm 1 uses ML for the variance components;
      with $D = 100$ and 9 nuisance parameters, REML inflates $\hat\Sigma$ by
      roughly $D/(D-9) \approx 1.10$, which is a couple of percent on the SE and
      depends on $D$ rather than on cells — consistent with what is observed. A
      matched-REML run to confirm this is pending, so the residual gap should be
      read as *probably* a likelihood convention, not *certainly*.
    - **Causal-SNP rows rest on $n = 6$** (one causal SNP × 6 genes); null-SNP
      rows have $n = 18$. The pattern is consistent across all three cells
      settings but a larger $G$ is warranted before treating any single cell as
      precise.
    - **The three cells settings share one random seed.** Genotypes, donors and
      contexts are identical across them and only cell counts differ, making the
      comparison paired and clean — but the trend in panel C is one paired
      experiment, not three independent confirmations.

### 4.2 Locking $\Sigma$ costs a little power, and only where there is signal

![Cost of locking Sigma](assets/benchmark/fig2_lock.png)

*Arm 3 versus arm 2. (A) standard errors, (B) SE ratio by coordinate split by
SNP class with group means as bars, (C) $-\log_{10} p$. Orange is the causal
SNP, blue the null SNPs; dashed lines are $y = x$ and ratio $= 1$.*

Ratio of mean standard errors, locked over per-SNP:

| coordinate | true effect | causal SNP (50 / 150 / 400) | null SNPs |
|---|---|---|---|
| main | 0.30 | 1.052 / 1.078 / 1.073 | 0.999 / 1.000 / 1.003 |
| **context 1** | **0.00** | **0.997 / 0.999 / 1.003** | 1.000 / 1.000 / 0.998 |
| context 2 | 0.35 | 1.096 / 1.111 / 1.090 | 0.998 / 1.000 / 1.003 |

Locking inflates the standard error by **5–11 % on coordinates carrying a true
effect at the causal SNP**, by nothing measurable on the coordinate where
$\beta_1 = 0$, and by nothing measurable on any coordinate of any null SNP. The
effect is flat in cells per donor. Point estimates agree to $3\times10^{-5}$
relative with $r_{\text{est}} = 1.000$, so this is a variance-side cost with no
estimator bias.

This is self-absorption behaving exactly as the mechanism predicts. A causal
genotype injects donor-varying slope variance that the null model, fitted at
$\boldsymbol\beta = 0$, must absorb into $\Sigma$ — and it can only do so on
coordinates where such variance exists.

??? note "Caveats for this result"

    - **The cost is confined to lead SNPs, which is why it is recoverable.** Since
      the inflation appears only at the causal SNP, the two-pass strategy —
      lock-screen genome-wide, then unlock-refit the lead SNP per gene — recovers
      the 5–11 % at negligible extra cost. The locked screen is a screening
      estimator, and reported effect sizes should come from the refit.
    - **Pooling causal and null SNPs understates the cost roughly four-fold.**
      Three of the four evaluated SNPs per gene are null; pooling them gives a
      ratio near 1.02 instead of 1.09. Any summary that does not split by SNP
      class will misstate this.
    - **Power loss, not calibration loss.** A larger SE at a true signal is
      conservative. Null-SNP ratios sit at 1.000, so the lock does not inflate
      type I error — this is the right direction for a screen, but it does mean
      borderline discoveries can be missed before the refit.

### 4.3 Speed

![Speed comparison](assets/benchmark/fig3_speed.png)

*(A) seconds per SNP against cells per donor, both axes log. (B) seconds per
gene against cis-window size, both axes log; line type is cells per donor.*

| cells/donor | total cells | arm 1 per SNP | arm 2 per SNP | arm 3 screen per SNP |
|---|---|---|---|---|
| 50 | 5,089 | 0.909 s | 0.040 s | 2.0 × 10⁻⁵ s |
| 150 | 14,865 | 2.434 s | 0.039 s | 2.0 × 10⁻⁵ s |
| 400 | 40,219 | 7.407 s | 0.039 s | 1.9 × 10⁻⁵ s |

Panel A is the architectural result. The one-stage per-SNP cost grows close to
linearly with the number of cells (≈ $1.8\times10^{-4}$ s per cell), while
**both two-stage arms are flat**. Once Stage 1 has run, the SNP scan reads $D$
summary statistics and never touches a cell again. The lock itself is also flat
in cells (0.061 / 0.067 / 0.061 s).

Panel B separates the two mechanisms. Arm 1 and arm 2 both scale linearly in
$S$, offset by the per-SNP ratio (23× / 62× / 188× as cells grow). Arm 3 is
nearly flat in $S$, because the lock is paid once and the screen costs
microseconds per SNP — giving a further 100–135× over arm 2 at $S = 1000$.

??? note "Caveats for this result"

    - **Projection, not measurement.** Arms 1 and 2 were measured at 24 fits per
      setting; $S = 100$ and $S = 1000$ multiply the measured per-SNP median by
      $S$. Per-SNP fits are independent and near-identical in cost, so the
      projection is sound — but 1,000 one-stage fits were not run, and the
      `src` column of `headtohead_speed.csv` labels every projected cell. Arm 3's
      screen is timed directly at every $S$.
    - **There is a crossover, and DELTA loses it.** At $S = 1$ the locked arm is
      *slower* than per-SNP REML (ratio 0.9), because the lock is a fixed cost
      with nothing to amortise over. The crossover sits between $S = 1$ and
      $S = 10$. The speed advantage is a claim about cis-window scans, not about
      single-variant tests.
    - **Single-threaded, and the screen is pure GEMM.** A threaded BLAS would
      shrink arm 3's screen further while barely touching the GLMM arms, so the
      reported ratios are conservative with respect to hardware.
    - **Stage 1 is charged un-amortised.** Batching across genes roughly halves
      it even at $G = 6$, and the per-gene cost keeps falling at realistic $G$,
      so arm 2 and arm 3 totals are both pessimistic.

### 4.4 Projection to a genome-wide scan

15,000 genes × 1,000 cis-SNPs, single core, charging Stage 1 at the
un-amortised single-gene figure:

| | 50 cells/donor | 150 cells/donor | 400 cells/donor |
|---|---|---|---|
| **DELTA (locked)** | **1.24 h** | **1.25 h** | **1.65 h** |
| two-stage, per-SNP $\Sigma$ | 7.0 days | 6.8 days | 6.8 days |
| one-stage | 158 days | 1.16 years | 3.52 years |

DELTA's total barely moves as the data triples in size, while the one-stage
total triples with it. Batched Stage 1 would bring DELTA under an hour.

??? note "Caveats for this result"

    - These figures inherit the projection in §4.3 and additionally assume the
      per-gene cost is constant across genes. It is not: low-count genes converge
      more slowly. That optimism applies to all three arms, but not necessarily
      equally.
    - Single core. All three arms parallelise trivially over genes, so the
      *ratios* are the durable quantity and the absolute times are not.

---

## Reproducing

```bash
Rscript delta_speed.R quick    # small grid, to check timing
Rscript delta_speed.R          # full grid as reported above
Rscript plot_benchmark.R       # writes figures to docs/assets/benchmark/
```

`delta_speed.R` writes `headtohead_speed.csv`,
`headtohead_equivalence.csv` and `headtohead_equivalence_raw.csv`;
`plot_benchmark.R` reads the first and third of those.

Requires `RTMB`. `glmGamPoi` is used for Stage 1 when available, otherwise a
batched NB-IRLS fallback (the run above used the fallback).