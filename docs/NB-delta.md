# Differential Expression Linked To Alleles (DELTA) QTL mapping

## The full model

Current statistical models for mapping context-dependent molQTLs have three major limitations:

1. Did not introduce random slope to control for the inflation caused at single cell level
2. Used Poisson or Gaussian model at single cell resolution
3. (minor) leave out the main genetic effect to quantify the absolute scale of dynamic effects

To address these issues, the ideal solution is very straightforward. We should use a Negative Binomial model with random slope. Focusing a certain gene-SNP pair, we have:

$$
\begin{align}
y_i &\sim NegativeBinomial(\mu_i, \alpha) \\
E(y_i) &= \mu_i = s_i q_i \\
\log q_i &= \sum^{K}_{k=0} (G_{D_i} X_{ik} \beta_k + X_{ik} b_{D_i k} + X_{ik} H_{D_i} \gamma_k)+ Z_i \xi \label{eq:full}
\end{align}
$$

All the notations are explained [here](notation.md). This model leads to two major issues:

* **Scalability**: it is even worse than the current models and probably takes an hour for 
* **Identifiability**: Overdispersion competes with the mixed effect for the between-donor residual variation.

This is probably why this approach was rarely adopted. Here, we propose a two-stage method to solve these two problems together.

## The two-stage model

Looking closer at the $\log$ linear model of $q_i$, eq $\eqref{eq:full}$, we have:

$$
\begin{align}
\log q_i &= \sum^{K}_{k=0} (G_{D_i} X_{ik} \beta_k + X_{ik} b_{D_i k} + X_{ik} H_{D_i} \gamma_k)+ Z_i \xi + \epsilon_i \\
&= \sum^{K}_{k=0} \left[ X_{ik} (G_{D_i} \beta_k + b_{D_i k} + H_{D_i} \gamma_k)\right]+ Z_i \xi + \epsilon_i \\
&= \sum^{K}_{k=0} \left( X_{ik} \Delta_{D_i k} \right)+ Z_i \xi + \epsilon_i
\end{align}
$$

It is clear that $\Delta$ was constant for cells within the same donor. Hence, we can estimate $\Delta$ as the regression coefficients of multiple contexts. Then we estimate $\beta$ by regressing genotypes against $\Delta$. This is the two-stage scheme.

### Stage 1: Contextual effects per donor

For donor $d$, we run the Negative Binomial model of gene expression at single-cell resolution to estimate $\Delta$. This stage is basically running differential expression analysis within each donor.

$$
\begin{align}
y_i &\sim NegativeBinomial(\mu_i, \alpha_d) \\
log(\mu_i) &= \log s_i + \sum_{K}^{k=0} \left( X_{ik} \Delta_{dk} \right)+ Z_i \xi_d \\
\omega_i &= \frac{\mu_i}{1+\alpha_d \mu_i} \\
V_d &= \left(\sum_{i | D_i = d} W_{i}\, \tilde{x}_{i}\tilde{x}_{i}^T\right)^{-1} \\
\end{align}
$$

### Stage 2: Genotype screening of contextual effects

The first stage yielded two estimand: 

1. $\hat\Delta$ is a donor by context matrix, $\hat\Delta_{dk}$ representing the aggregate contextual effects of the $k$th context on the donor $d$.
2. $V_d$ is the $(K+1) \times (K+1)$ design-based covariance matrix 

We assume the generative process of $\hat\Delta$ is as follow:

1. True genetic effects, $\Delta_d$, are generated as:

$$
\begin{align}
\begin{bmatrix} 
\Delta_{d0} \\
\Delta_{d1} \\
\Delta_{d2} \\
... \\
\Delta_{dK}
\end{bmatrix} = 
G_d \begin{bmatrix}
\beta_0 \\
\beta_1 \\
\beta_2 \\
... \\
\beta_K
\end{bmatrix}  +
H_d \begin{bmatrix} 
\gamma_0 \\
\gamma_1 \\
\gamma_2 \\
... \\
\gamma_K
\end{bmatrix} +
\begin{bmatrix}
b_{d0} \\
b_{d1} \\
b_{d2} \\
... \\
b_{dK}
\end{bmatrix}
\end{align}
$$

Written in a more compact form, we have:

$$
\begin{equation}
\bf{\Delta_d} = G_d \bf{\beta} + \bf{\gamma_d}H^T_d + \bf{b_d}
\end{equation}
$$


The estimated $\hat\Delta_d$ is generated from a multivariate normal distribution with mean $\Delta_d$ and covariance $V_d$:

$$
\begin{equation}
\bf{\hat\Delta_d} \sim MVN(\bf{\Delta_d}, V_d)
\end{equation}
$$

Note that $H_d$ represents the donor-level covariates, such as age, sex, and genotype PCs. With $\gamma_{d0}$, these are the covariates for the main genetic effects. However, for the interaction effects, only a subset of $H_d$ that may interact with cellular contexts is nonzero and needs to be estimated. For example, the genotype PCs are often used both for the interaction effects and the main genetic effect. 

In addition, $H_d$ has the intercept term, which is always one. Hence, the donor-specific random effects, $\bf{b_d}$, follow a Gaussian distribution with zero mean.

$$
\bf{b_d} \sim MVN(0, \Sigma)
$$

We assume normality of the parameters and run Gaussian linear mixed model to estimate $\beta$ and $\gamma$. This is consistent with the full model. The inconsistency lies in the estimation of overdispersion, $\alpha$. The two-stage model estimate $\alpha$ for each donor separately, while the full model estimates $\alpha$ for all donors together. We argue that the two-stage model is more robust to the measurement noise within each donor.

## Inference

### Stage 1: empirical Bayes shrinkage of overdispersion and Cox-Reid adjustment

Stage one is a straightforward Negative Binomial regression. We plan to use glmGamPoi to estimate the coefficients and the covariance. And use empirical Bayes to shrink the estimate of overdispersion, especially for the low-count genes. And we need the Cox-Reid adjustment to correct the bias of the overdispersion estimate, which is the standard practice in the field.

### Stage 2: Generalized Least Squares (GLS) projection

Stage two is similar to the Gaussian linear mixed model. If we integrate out the true genetic effects, $\Delta$, we have:

$$
\begin{equation}
\bf{\hat\Delta_d} \sim MVN(G_d \bf{\beta} + H_d \bf{\gamma}, V_d + \Sigma)
\end{equation}
$$

If the biological covariance $\Sigma$ is known, estimating the joint eQTL effects ($[\hat{\bf{\beta}},\hat\gamma]^T$) is a straightforward Generalized Least Squares (GLS) projection:

$$
[\hat{\bf{\beta}},\hat\gamma]^T = \left( \sum_{d=1}^N \mathbf{G}_d^T \mathbf{W}_d \mathbf{G}_d \right)^{-1} \left( \sum_{d=1}^N \mathbf{G}_d^T \mathbf{W}_d \bf{\hat\Delta_d} \right)
$$

where $\mathbf{W}_d = (\Sigma + V_d)^{-1}$ is the donor-specific precision weight matrix, and the variance of the estimator is:

$$
Var([\hat{\gamma},\hat\phi]^T) = \left( \sum_{d=1}^N \mathbf{G}_d^T \mathbf{W}_d \mathbf{G}_d \right)^{-1}
$$

### Stage 2: Estimating the biological covariance under the null model

The strategy to estimate the biological covariance, $\Sigma$, is to use the null model, which assumes no genetic effects. Under the null model, we have:

$$
\begin{equation}
\bf{\hat\Delta_d} \sim MVN(H_d \bf{\gamma}, V_d + \Sigma)
\end{equation}
$$

Following the restricted estimation of maximum likelihood (REML) approach, we can integrate out $\gamma$ under the flat prior and then estimate $\Sigma$ by maximizing the likelihood of the the null model.

In practice, we use `RTMB` to maximize the likelihood of the null model in terms of $\Sigma$ and treat $\gamma$ as a random parameter to integrate out.

### Stage 2: Schur screen for genetic effects

The donor-level covariates, $H_d$, is used across all SNPs. We can compute its related statistics once per gene and apply Schur complement across all SNPs to save computation. The Schur complement is a standard technique in linear algebra to compute the inverse of a block matrix.

