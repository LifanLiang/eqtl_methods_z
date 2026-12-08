# Donor random slopes are necessary for calibrated dynamic-eQTL testing

OneK1K B cells, chromosome 22, B-cell pseudotime

---

## 1. Data and parameter settings

### 1.1 Cells, donors and contexts

B cells from the OneK1K cohort were restricted to cells assigned to the
principal Slingshot lineage, leaving **123,480 cells from 980 donors**
(median 126 cells per donor).

The cellular context is B-cell pseudotime, entered as an orthogonal polynomial
basis of degree 2, `poly(t, 2)`, computed once on the pooled pseudotime of all
retained cells. Because `poly()` returns columns with unit *total* sum of
squares, each entry is O(N^-1/2); we therefore rescaled both columns by sqrt(N)
so that each has unit per-cell standard deviation. This is an exact
reparameterisation of Theta and V, but it places Sigma in interpretable units —
`Sigma_kk` is the variance of the donor-specific log-fold-change per 1 SD of
basis coordinate k — and keeps the REML log-variance parameters at O(1).

Raw monomials (t, t^2) were deliberately **not** used: they are strongly
collinear globally and near-singular within donors whose cells occupy a narrow
pseudotime window.

The three forwarded coordinates are therefore (intercept, linear pseudotime,
quadratic pseudotime), K1 = 3.

### 1.2 Gene and donor quality control

Genes were restricted to chr22 protein-coding genes (GENCODE v19, matching the
hg19 genotype build) and required to satisfy all of:

- non-zero in at least 5% of cells,
- mean count per cell at least 0.05,
- at least 5 expressing cells in at least 80% of donors.

**59 genes** passed.

Donor QC is applied *per gene*, not globally, because Stage 1 fits an
independent NB regression within each donor. A donor-gene fit is retained only
if the donor has at least 20 cells and at least 5 total counts for that gene,
and if the resulting coefficient covariance is finite and positive-definite.
The number of usable donors therefore varies by gene, from **809 to 979**.
Genes with fewer than 50 usable donors were dropped before the null-lock (none
were, at this scale).

### 1.3 Stage 1: per-donor negative-binomial regression

Within donor d,

```
y_i ~ NB(mu_i, alpha_g),   log mu_i = log s_i + sum_k X_ik Delta_dk + Z_i xi_d
```

- **Size factors** `s_i` are total UMI counts from the *full* transcriptome
  (`nCount_RNA`), divided by their median across all retained cells. They are
  normalised once globally, never per donor: per-donor normalisation would move
  donor-level depth differences out of the offset and into the intercept
  coordinate.
- **Overdispersion** uses a **two-pass pooled** scheme. Pass 1 fits alpha per
  donor per gene; pass 2 takes the per-gene median on the log scale and refits
  every donor at that shared value. Per-donor alpha was rejected because it
  degenerates toward the Poisson boundary at low counts, which shrinks V_d and
  pushes residual variation that V_d should absorb into Sigma instead. The
  pooled convention also matches the one-stage comparator and existing methods.
- **Cell-level covariate** is mitochondrial percentage, centred and scaled
  globally. Detection rate was excluded as near-collinear with log s_i, whose
  coefficient is already fixed at 1 by the offset.

Stage 1 returns, per donor and gene, the K1-vector Theta_d of context
coefficients and its design-based covariance V_d.

### 1.4 Stage 2: nuisance design and the null-lock

```
Theta_d ~ MVN(H_d B, Sigma + V_d)
```

Donor-level covariates H_d are intercept, age, sex, 6 genotype PCs and 10 PEER
factors (19 columns), each interacted with all K1 coordinates, giving 57
nuisance fixed effects. Continuous covariates are standardised.

Sigma is estimated **once per gene under the null** (no genotype) by REML in
RTMB: the fixed effects are declared random with a flat prior, so the Laplace
integral over them is exact and the outer optimisation maximises the restricted
likelihood. Two structures were fitted on every gene, with everything else held
identical:

- **free diagonal** — three free variances (intercept, linear, quadratic);
- **intercept-only** — slope variances constrained to zero. This is the exact
  two-stage analogue of the random-intercept-only mixed model used by existing
  dynamic-eQTL methods: the slope coordinates then draw their weight purely
  from the sampling covariance V_d.

Log-variance parameters were bounded to [-20, 20] (exp(-20) is numerically
zero, so a genuine zero variance remains reachable) and non-converged fits were
retried from a cold start.

### 1.5 Genotypes

chr22 genotypes were filtered to MAF >= 5% and missingness <= 2% in PLINK with
`--keep-allele-order`, exported as A1 dosages, and mean-imputed per SNP. Each
gene's cis window is +/- 1 Mb around the GENCODE v19 TSS, giving **2,487 to
4,655 SNPs per gene** (mean ~3,500).

### 1.6 Permutation scheme

Permutation makes the null **true by construction** while preserving the LD
structure of the cis window, the per-donor Theta and V, and the donor-level
nuisance design.

For each gene:

1. Genotypes were residualised against the donor nuisance design H_d. This is
   immaterial for the real screen (which profiles H_d out per SNP anyway) but
   prevents a permuted genotype from acquiring a spurious correlation with H_d.
2. The **donor-to-genotype assignment** was permuted by shuffling the rows of
   the residualised dosage matrix, keeping the whole cis window intact so that
   LD is preserved within each replicate.
3. The locked Sigma was **reused across replicates without re-estimation**.
   This is valid, and is what makes the whole procedure affordable: Sigma was
   estimated under beta = 0 from Theta and V alone, and a genotype permutation
   changes neither.
4. 500 replicates per gene, with a random subsample of 200 cis-SNPs per gene.
   Calibration is a property of the test, not of the window size.

**Nominal per-SNP p-values were collected, not min-p.** Min-p over S correlated
SNPs is not uniform under the null — that is why FastQTL fits a Beta to it — so
its uniformity is the wrong yardstick for a size claim.

Because SNPs within a window are in LD, p-values within a replicate are
dependent. Rejection rates were therefore computed **per replicate** and
averaged across replicates, which are independent. KS uniformity was assessed
on one randomly chosen SNP per replicate.

Thirteen genes entered the calibration run: those with both slope variances
identified away from the optimiser boundary and with both Sigma structures
converged. These are the genes where the two structures actually differ.

---

## 2. Result 1 — Sigma is non-zero in real data

Per gene, the free-diagonal and intercept-only fits were compared by likelihood
ratio test on 2 degrees of freedom (the two slope variances). Both are REML
with an identical fixed-effect design, so the likelihoods are comparable.
Variance components are tested at the boundary of the parameter space, where
the null is a mixture of chi-squares; the plain 2-df p-value is therefore
**conservative**, which is the correct direction to err.

**Nine of 59 genes reject at BH 5%**: ENSG00000254709, ENSG00000100097,
ENSG00000100316, ENSG00000128218, ENSG00000100300, ENSG00000099956,
ENSG00000128340, ENSG00000100055, ENSG00000128245.

Donor slope standard deviations in the significant genes range from about 1.3%
to 26% on the log scale per 1 SD of basis coordinate.

Two features of the result matter more than the count:

**Significance and identifiability coincide.** Of the 14 genes whose slope
variances are both identified away from the boundary, 8 are significant; of the
45 genes with at least one coordinate at the clamp, only ENSG00000128245 is
(and there the linear coordinate is identified, so it is effectively a 1-df
signal passing a 2-df threshold). The test is not picking up optimiser noise.

**The detection limit tracks expression, not effect size.** Non-boundary genes
average 958 usable donors against 905 for boundary genes, and the strongest
signals come from the best-powered genes — ENSG00000100316 detects slope SDs of
only 1.3% at p = 3e-31. A well-covered gene detects tiny Sigma_slope; a sparse
gene does not detect a large one. The defensible claim is therefore **Sigma is
detectably non-zero wherever there is power to detect it**, and the 45 zeros are
a sensitivity limit rather than evidence against slope heterogeneity.

### Robustness to a freed depth exponent

A natural objection is that residual sequencing-depth dependence, not response
heterogeneity, produces Sigma_slope — and that the cheaper remedy would be to
free the depth coefficient rather than add a random slope. We refitted with
`log s_i` retained as the offset *and* `(log s_i - mean)` added to the covariate
block, so the fitted exponent is 1 + xi_d rather than exactly 1.

Across the 9 genes comparable in both runs, median slope SD ratios were 0.93
(linear) and 0.81 (quadratic); all 9 LRTs decreased (sign test p = 0.004), and
BH 5% hits fell from 9 to 5. **Depth is a real but minority contributor.**
Critically, the genes carrying the calibration result below moved by 1-12%:
ENSG00000254709, ENSG00000100097 and ENSG00000100316 are essentially unchanged.
What drops out is the marginal half of the hit list.

---

## 3. Result 2 — the intercept-only model is anti-conservative; the diagonal is calibrated

Permutation Type I error, pooled over 13 genes (200 SNPs x 500 replicates each):

| coordinate | free-diagonal Sigma | intercept-only Sigma |
|---|---|---|
| intercept | 0.0504 | 0.0508 |
| pseudotime, linear | 0.0469 | 0.1078 |
| pseudotime, quadratic | 0.0482 | 0.1264 |
| joint (3 df) | 0.0503 | 0.1367 |

Nominal size is 0.05.

**The internal control passes.** The intercept-only model is calibrated to three
decimal places on the intercept coordinate — where its variance component is
free — and inflated two- to threefold on exactly the coordinates whose variance
it constrains to zero. This contrast rules out the nuisance design or V_d
misspecification as the explanation: the gap is attributable to the Sigma
structure alone.

**The tail is substantially worse than the centre.** At nominal 0.001 the
intercept-only model rejects at 0.0173 (linear, 17x), 0.0308 (quadratic, 31x)
and 0.0372 (joint, 37x). Dynamic-eQTL mapping operates in the tail, so this is
the practically relevant figure, and it shows the inflation worsens precisely
where multiple-testing correction is applied.

**The inflation scales with the omitted variance.** Per-gene joint-test Type I
error ranges from 0.654 for ENSG00000254709 (slope SDs 0.13 and 0.26) down to
~0.053 for genes with slope SDs near 0.01 — essentially calibrated. The
monotone relationship between Sigma_slope and inflation supports the mechanism,
not merely the association.

KS uniformity agrees: 3 of 52 gene-by-coordinate combinations reject at 0.05
under the free diagonal (5.8%, nominal) against 25 of 52 under intercept-only.

**The free diagonal is slightly conservative on the slope coordinates**:
0.0469 +/- 0.0012 on the linear coordinate is 2.6 SE below nominal, and the
quadratic is 1.6 SE below. The joint test is clean at 0.0503 +/- 0.0009. This is
the expected consequence of holding a Sigma estimated at finite D as if known,
which inflates W_d^-1 slightly. It is small and in the safe direction.

---

## 4. Result 3 — the consequences on real genotypes

Running the same cis screen on unpermuted genotypes under both structures:

**(a) The joint p-value is smaller under intercept-only for all 13 genes.**
Under equal calibration this is a coin flip per gene, so 13/13 is a sign test
at p = 1.2e-4. A merely *different* working covariance would scatter in both
directions; a uniformly anti-conservative one looks exactly like this.

**(b) One gene changes significance status.** For ENSG00000254709 the quadratic
interaction coordinate gives p = 0.057 under the free diagonal and
p = 2.9e-19 under intercept-only — seventeen orders of magnitude from a
variance-structure change alone. At a Bonferroni threshold over its 3,632
cis-SNPs this is the difference between no dynamic effect and a decisive one.
Its permutation Type I error under intercept-only is 0.654, so this is
inflation, not power. The discovery-count gap for the same gene (1,183 SNPs at
p < 1e-4 under intercept-only against 29 under the free diagonal) must be read
only alongside that Type I figure.

**(c) Two genes change lead SNP** — arguably the more damaging failure.
ENSG00000254709 (rs2856876 -> rs73158766) and ENSG00000100055
(22:38449394:A:G -> rs12170237) nominate different lead cis-variants under the
two structures. A miscalibrated working covariance does not merely shift
significance thresholds; it changes **which variant** is carried forward, and
therefore propagates into fine-mapping and colocalisation. A credible set built
on the intercept-only screen can centre on a different variant than one built
on the correctly specified model, and no amount of threshold adjustment
recovers from that.

---

## 5. Computational cost

Measured on one gene (3,000 cis-SNPs, 980 donors, 123,480 cells), single core:

| | fixed cost per gene | marginal cost per SNP |
|---|---|---|
| one-stage NB-GLMM (per-SNP refit) | — | 2,589 s |
| two-stage (this work) | 8.32 s null-lock | 0.55 ms |

Five one-stage fits all converged (`nlminb` relative convergence; 700-840
iterations; per-fit median 2,589 s, sd 208 s), warm-started from the two-stage
Sigma and pooled dispersion. The marginal per-SNP ratio is ~4.7e6.

For context, CASTIE reports a median of 55 s per SNP-gene pair on one core on
the same cohort, and CellRegMap 57 min. Across chr22 (206,500 gene-SNP pairs)
that is ~132 core-days for CASTIE and ~17 core-years for the one-stage NB-GLMM.

> **TO FILL IN.** The two-stage total must include Stage 1, which is the
> dominant two-stage cost and is missing from the automated figure printed by
> the benchmark script. Take the Stage 1 elapsed time from the Sigma run log
> and recompute `total = Stage1 + 59 x (lock + screen)`. The headline
> comparison should be against CASTIE, not against our own one-stage
> implementation: the latter is the exact-estimand reference establishing that
> the locked estimator recovers the full mixed model, not a speed competitor.

---

## 6. What is and is not established

**Established.** On the real OneK1K B-cell pseudotime design, a
random-intercept-only donor covariance has a Type I error of 2-3x nominal at
alpha = 0.05 and up to 37x in the tail for context-interaction tests; the
inflation scales with the omitted slope variance; and the free-diagonal Sigma
that DELTA estimates is calibrated, marginally conservative on the slope
coordinates. This holds regardless of whether Sigma_slope reflects biology,
cell-type composition, or pseudotime scale distortion — the calibration argument
never requires adjudicating that question.

**Not established.**

- Whether Sigma_slope is biological. Composition (donor-varying plasma-cell or
  activated-B fraction tracking trajectory position) remains the most likely
  explanation for ENSG00000254709, whose inflation is an order of magnitude
  beyond any other gene. Headline figures should use the pooled or median gene
  rather than resting on this outlier.
- The permutation calibration was computed on the **original**, offset-only
  Stage 1. It should be repeated on the depth-adjusted Stage 1 before
  publication, since the gene entry filter admits a slightly different set and a
  reader who raised the depth question will want the Type I table under the
  adjusted model.
- Generalisation beyond chr22 and beyond B cells.
- ENSG00000100097 was excluded from the calibration set by the convergence
  filter despite having the second-largest LRT (444). It should be refit, by
  additional starts or an unstructured Sigma, and either included or explicitly
  reported as dropped.
