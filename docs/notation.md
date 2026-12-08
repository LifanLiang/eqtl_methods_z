* $N^C$: number of cells
* $K$: number of contexts
* $N^D$: number of donors
* $D$: a vector of C values, indicating the donor membership of cell i. For example, $D_{647}=7$ means the 647th cell comes from the 7th donor.
* $H$: donor-level covariates, such as age, sex, and genotype PCs. donor-level covariates that may interact with cellular contexts, such as the genotype PCs.
* $Z$: cell-level covariates, such as mitochonria percentage.
* $s$: a vector of C values, dictating the size factor of the cell. Normed sum by default.
* $y_i$: the gene expression of the $i$th cell.
* $\mu$: the mean gene expression.
* $q_i$: proportional to the true gene expression of the $i$th cell, $\mu_i = s_i q_i$.
* \gamma$: the $K+1$ interaction effect between the donor-level covariates and the contexts. Note that the first element of $\gamma$, $\gamma_0$, corresponds to the main effect of the donor-level covariates.
* $\xi$: the $Z$ covariate effect.
* $\eta$: the $H$ covariate effect.
* $\Sigma$: the $K+1$ by $K+1$ covariance matrix of the random effects, $b$. It is estimated across all donors under the null model.
* $V_d$: the $K+1$ by $K+1$ covariance matrix of the estimator, $\hat\Delta_d$. It is estimated for each donor separately in stage 1. This is the leading $(K+1)$ by $(K+1)$ block of the full design matrix including the cell-level covariates. Note that the inverse is also the subblock of the full inverse with FWL.
* $X$: the cell by context matrix dictating the context values for each cell. Note that X has $K+1$ columns. The first column, $X_{.0}$, is 1 for any cell.
* $\alpha$: The overdispersion parameter of the Negative Binomial distribution. It is estimated for each donor separately in the two-stage model, while it is estimated for all donors together in the full model.
* $\omega$: The weight during the IRLS in stage 1.
* $\Delta$: The intermediate contextual effects, the aggregate of genetic effects, the marginal effects, and the donor-level covariates. It is a donor by context matrix, $\Delta_{dk}$ representing the aggregate contextual effects of the $k$th context on the donor $d$.
* $G_i$: the genotype of the $i$th cell. Cell-level genotype.
* $G_d$: the genotype of the $d$th donor. Donor-level genotype.
* $\beta$: the $K+1$ interaction effect between the genotype and the contexts. Note that the first element of $\beta$, $\beta_0$, corresponds to the main genetic effect.
* $b$: the $K+1$ donor-specific random slopes for contexts. Note that the first random slope, $b_{d0}$, corresponds to the donor-specific random intercept for the $d$th donor.
* $\epsilon_i$: the noise for the $i$th cell; It was iid sampled from $\mathcal{N}(0,\tau^2)$ for each cell.
* $\Delta_{D_i k}$: An aggregate of interactions between the $k$th context and the genetic effects, the marginal effects, and the donor-level covariates.
* $W$: The precision weight, inverse of total covariance (biological covariance and design-based covariance combined).