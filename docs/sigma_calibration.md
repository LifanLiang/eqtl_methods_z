---
title: Calibration under mis-modelled biological covariance
description: What ignoring or over-simplifying Sigma costs in type I error, FDR and power
---

# Calibration under mis-modelled biological covariance

DELTA estimates a donor-level biological covariance $\Sigma$ across context
coordinates. This page asks what happens when that covariance is **omitted** or
**over-simplified**, which is what existing single-cell eQTL methods do. Three
treatments of $\Sigma$ are compared on identical data while the ratio of
biological to sampling variance is swept.

Produced by `calibration_sigma.R`; figure by `plot_calibration.R`.

---

## 1. Generative process

The generator is the one described on the
[two-stage benchmark page](two-stage-benchmark.md) — negative binomial counts
with a log link, size factor as a fixed offset, donor random effects on the
intercept and context slopes, and genotype PC1 correlated with the causal
dosage. Only the differences are listed here.

| | benchmark page | this experiment |
|---|---|---|
| donors $D$ | 100 | **982** (OneK1K scale) |
| cells per donor | swept 50 / 150 / 400 | **fixed at ~100** (OneK1K B cells) |
| genes $G$ | 6, all causal | **120, of which 60 causal** |
| cis-SNPs $S$ | 1–1000 | **20** |
| $\bf\beta$ | $(0.30,\ 0,\ 0.35)$ | $(0.12,\ 0,\ 0.12)$ |
| baseline rate | 1.5 | 1.2 |
| swept quantity | cells, $S$ | **$\Sigma_{kk}/\bar V_{kk}$** |

### The swept quantity

The one genuinely new element is that the biological slope variance is
calibrated **against the measured design-base variance** rather than fixed at an
arbitrary value. A pilot Stage 1 is run first with zero slope variance to
measure

$$\bar V_{kk} = \frac{1}{D}\sum_d \big[V_d\big]_{kk}, \qquad k \in \text{context coordinates}$$

and the generative slope SD for a target ratio $r$ is then set to
$\sqrt{r\,\bar V_{kk}}$. The donor random **intercept** variance is held fixed at
$\Sigma_{00} = 0.25$ throughout, so **only the slope variance moves** — which is
precisely the quantity the first arm denies exists.

$$r = \frac{\Sigma_{kk}}{\bar V_{kk}} \in \{0,\ 0.25,\ 0.5,\ 1,\ 2,\ 4\}$$

The achieved ratio is measured on each run rather than assumed, and came out at
0, 0.26, 0.53, 1.05, 2.13, 4.16. Back-solving from the reported standard errors
gives $\bar V_{kk} \approx 0.0164$, which reproduces every observed SE to within
4 %.

$r = 0$ is the built-in control: there the first arm's assumption is exactly
true, so all three arms must agree.

### Signal strength

With $\bf\beta$ fixed across the sweep, total genetic PVE on the latent
log scale drifts slightly downward as the random-slope variance grows:

| $r$ | 0 | 0.26 | 0.53 | 1.05 | 2.13 | 4.16 |
|---|---|---|---|---|---|---|
| genetic PVE | 3.40 % | 3.34 % | 3.29 % | 3.19 % | 3.01 % | 2.70 % |
| of which dynamic | 2.21 % | 2.17 % | 2.14 % | 2.07 % | 1.96 % | 1.75 % |

The 21 % relative drift is small because the fixed donor random intercept
accounts for 49–60 % of total latent variance and dominates the denominator.
The direction matters: signal *weakens* slightly as $r$ grows, so any inflation
reported below is a conservative estimate.

---

## 2. The three arms

All three share one Stage 1, one nuisance design and one set of genotypes. The
only difference is how the donor-level biological covariance is modelled.

| Arm | Model for $\Sigma$ | Free parameters | Corresponds to |
|---|---|---|---|
| **(1) random intercept** | $\mathrm{diag}(\sigma_0^2,\ 0,\ \dots,\ 0)$ | 1 | Nathan et al. PME-style designs |
| **(2) scalar × V** | $\Sigma_d = \phi\,V_d$ | 1 | CellRegMap / CASTIE-style designs |
| **(3) free diagonal** | $\mathrm{diag}(\sigma_0^2,\ \dots,\ \sigma_K^2)$ | $K_1$ | DELTA |

Arm 1 allows donors to differ in baseline expression but asserts they are
identical in context *response*. Arm 2 admits context random effects but gives
them a single variance component multiplied by a shape **taken from the design**
rather than estimated — $V_d$'s shape is the context cross-product structure,
the same assumption CellRegMap makes with $v_1\!\cdot\!K \odot EE^{T}$. Arm 3
measures one variance per coordinate.

### Metrics

Genomic-control $\lambda$ and type I error at $\alpha = 0.05$ are computed **on
null-gene tests only** (60 genes × 20 SNPs = 1,200 per cell), because null SNPs
inside causal genes carry null-lock self-absorption, a separate effect reported
separately. FDR and power use Benjamini–Hochberg at $q < 0.05$ over all 2,400
tests on the signal coordinate, where a true positive is (causal gene) ×
(causal SNP).

---

## 3. Results

### 3.1 The figure

![QQ plots of null p-values by coordinate and Sigma/V ratio](assets/benchmark/fig_qq_sigma.png)

*Null-gene p-values against the uniform expectation. Columns are coordinates
(intercept, context 1 with true effect zero, context 2 the signal coordinate);
rows are the biological-to-sampling variance ratio. Grey band is the pointwise
95 % interval under the null; dashed line is $y = x$. $\lambda$ is printed per
arm per panel.*

Read the figure by column rather than by row. **Arm 3 (blue) tracks the diagonal
in all nine panels.** Arm 1 (red) sits on the diagonal in the top row and lifts
progressively off it in the two context columns as $r$ grows, while staying on
the diagonal in the intercept column. Arm 2 (orange) does the opposite and does
it at every ratio: far above the diagonal in the intercept column, far below it
in both context columns.

### 3.2 DELTA is calibrated across the whole range

| $r$ | 0 | 1.05 | 4.16 |
|---|---|---|---|
| $\lambda$ intercept / ctx1 / signal | 1.006 / 1.036 / 1.016 | 1.016 / 0.986 / 1.092 | 0.971 / 0.972 / 1.011 |
| type I intercept / ctx1 / signal | 0.055 / 0.038 / 0.041 | 0.045 / 0.041 / 0.056 | 0.044 / 0.044 / 0.048 |
| FDR at BH 0.05 | 0.016 | 0.077 | 0.077 |

Over the full six-ratio grid, all eighteen $\lambda$ values fall within
0.88–1.20 and type I error never leaves 0.037–0.058. FDR is controlled at every
ratio.

### 3.3 The random-intercept design inflates p-values, with a dose–response

| $r$ | 0 | 0.26 | 0.53 | 1.05 | 2.13 | 4.16 |
|---|---|---|---|---|---|---|
| $\lambda$ signal | 1.036 | 1.457 | 1.868 | 2.521 | 4.570 | 6.067 |
| type I signal | 0.042 | 0.098 | 0.134 | 0.201 | 0.350 | 0.425 |
| FDR at BH 0.05 | 0.167 | 0.492 | 0.552 | 0.798 | 0.901 | 0.936 |

Donor-to-donor variation in context response has to go somewhere. Denied a
random slope, it is pushed into the interaction test statistic: by
$r \approx 4$, **94 % of discoveries are false**. The intercept coordinate stays
calibrated throughout ($\lambda$ = 0.93–1.01), so this is specifically a failure
on interaction tests, not a global inflation.

**A second mechanism shows up at $r = 0$.** There the arm is correctly specified
and $\lambda$ = 1.036, type I = 0.042 — yet FDR is 0.167 against DELTA's 0.016.
The inflation is confined to null SNPs *inside causal genes*, where
$\lambda = 1.475$ against DELTA's 0.986. Even with zero biological slope
variance, a causal SNP with a dynamic effect injects donor-varying slope
variance of order $\gamma^2\mathrm{Var}(G)$, and a model with
$\Sigma_{\text{slope}} \equiv 0$ has nowhere to put it. So the random-intercept
design is anti-conservative at neighbouring SNPs *even when its assumption about
the biology is exactly true*, provided any variant in the window has a dynamic
effect.

### 3.4 The scalar shortcut fails in both directions at once

| $r$ | 0 | 1.05 | 4.16 |
|---|---|---|---|
| $\lambda$ intercept | 3.463 | 3.009 | 2.134 |
| $\lambda$ context 1 | 0.183 | 0.299 | 0.594 |
| $\lambda$ context 2 | 0.187 | 0.323 | 0.581 |
| type I intercept | 0.281 | 0.248 | 0.186 |
| type I signal | 0.000 | 0.000 | 0.012 |

Arm 2 is **5–6× anti-conservative on the intercept while being so conservative
on the contexts that it makes essentially no false discoveries at all.** The
disparity is extreme: $\lambda_{\max}/\lambda_{\min}$ reaches 18.9 at $r = 0$,
against 1.0–1.4 for DELTA.

The mechanism is algebraic. Writing the per-coordinate ratio of true marginal to
sampling variance as

$$t_k = \frac{\Sigma_{kk} + V_{kk}}{V_{kk}} = 1 + \frac{\Sigma_{kk}}{V_{kk}}$$

the working model asserts $t_k = 1 + \phi$ for every $k$, and REML for a single
scale factor converges on the mean of the $t_k$. The inflation per coordinate is
then approximately $\lambda_k \approx t_k/\bar t$, so **any dispersion in $t_k$
forces some coordinates above 1 and others below it.** Which coordinates land on
which side is predictable: donor baseline expression varies a lot biologically
but is estimated very precisely, since all $n_d$ cells inform the intercept, so
$t_{\text{int}}$ is large. Here $\Sigma_{00} = 0.25$ against
$V_{\text{int}} \approx 0.011$ gives $t_{\text{int}} \approx 24$, while
$t_{\text{slope}} = 1 + r$ by construction. At $r = 0$ that predicts
$\lambda_{\text{int}} = 2.77$ against 3.46 observed and
$\lambda_{\text{slope}} = 0.12$ against 0.18–0.19 observed.

The failure softens as $r$ grows because raising the slope variance pulls
$t_{\text{slope}}$ towards $t_{\text{int}}$ and compresses the dispersion. The
scalar model is exactly right only when $\Sigma \propto V_d$ for all $d$ —
that is, when the biological covariance happens to share the shape of the
sampling covariance. Nothing in the biology makes that true.

!!! warning "Caveats for all three results"

    - **Power is saturated and the conservatism of arm 2 is therefore unpriced.**
      Power at BH 0.05 is 1.000 in every cell of the grid, because $\beta_2 =
      0.12$ at $D = 982$ gives $|z| \approx 8.5$–19.2 on the signal coordinate.
      Arm 2 declares exactly the 60 true positives and nothing else at every
      ratio. Its over-conservatism costs nothing *here*, and the table cannot
      distinguish "well calibrated" from "refuses to reject". Measuring that cost
      needs $\beta_2 \approx 0.025$–0.05, corresponding to roughly 0.1–0.4 %
      dynamic PVE — the regime where real discovery happens. **That run is
      pending, and until it exists the claim about arm 2 is about calibration
      only, not about power.**
    - **Cis-SNPs are drawn independently, so there is no LD.** This makes FDR well
      defined — every non-causal SNP is a genuine null — but optimistic relative
      to a real cis-window, where a null SNP in LD with the causal one inherits
      signal. The optimism applies to all three arms, though not necessarily
      equally.
    - **Arm 2's inflation lands on the coordinate carrying the main genetic
      effect.** In DELTA's parameterisation that is $\beta_0$; CellRegMap handles
      its own main effect differently, so the correspondence is to the
      *variance-component shortcut*, not to the whole method. The transferable
      claim is that a single variance component cannot be calibrated on more
      than one coordinate at once — not that CellRegMap inflates interaction
      FDR, which this table does not show.
    - **One seed per ratio.** Genotypes, donors and contexts are held fixed
      across arms within a ratio, which makes the arm comparison paired and
      clean, but each row is a single realisation of the design.
    - **$\lambda$ and type I can disagree**, since $\lambda$ is a median-based
      statistic and type I is a tail quantity. A conservative centre with a
      correct tail is possible. FDR depends on the tail, so type I and FDR are
      the primary quantities and $\lambda$ is supporting.


## Reproducing

```bash
Rscript calibration_sigma.R quick   # D=200, G=40, r in {0,1,4}
Rscript calibration_sigma.R         # D=982, G=120, r in {0,0.25,0.5,1,2,4}
Rscript plot_calibration.R          # writes fig_qq_sigma.png
```

Writes `calibration_sigma_summary.csv` and `calibration_sigma_raw.csv`.
Requires `RTMB`.
