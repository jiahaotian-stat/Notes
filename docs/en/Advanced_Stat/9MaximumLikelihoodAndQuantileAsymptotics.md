# Chapter 9: Maximum Likelihood, Score Expansion, and Quantile Asymptotics

This chapter develops the large-sample theory of maximum likelihood estimation. The main ideas are KL separation for consistency and score expansion for asymptotic normality. We also study observed information, one-step estimators, sample-quantile asymptotics, and a Cauchy location-scale example connecting robust preliminary estimation with likelihood efficiency.

---

## 1. Why Maximum Likelihood Is Central

Suppose

\[
X_1,\ldots,X_n\overset{\mathrm{iid}}{\sim}P_\theta,
\]

where $P_\theta$ has density $p_\theta(x)=p(x;\theta)$ with respect to a common measure $\mu$. The maximum likelihood estimator is defined by

\[
\widehat{\theta}_n\in\operatorname*{arg\,max}_{\theta\in\Theta}L_n(\theta),
\qquad
L_n(\theta)=\prod_{i=1}^n p(X_i;\theta).
\]

Since the logarithm is increasing, this is equivalent to

\[
\widehat{\theta}_n\in\operatorname*{arg\,max}_{\theta\in\Theta}\ell_n(\theta),
\qquad
\ell_n(\theta)=\sum_{i=1}^n\log p(X_i;\theta).
\]

The MLE is important for three reasons:

1. It is a general estimation principle: choose the parameter value under which the observed data are most likely.

2. Under regularity conditions, it is consistent and asymptotically normal.

3. In regular parametric models, it is asymptotically efficient and attains the inverse Fisher information bound.

MLE theory is also a prototype for M-estimation, empirical risk minimization, generalized estimating equations, variational estimation, and other optimization-based procedures.

---

## 2. Definition, Score Equations, and Invariance

### 2.1 Likelihood and Score

For observed data $x=(x_1,\ldots,x_n)$, the likelihood and log-likelihood are

\[
L_n(\theta;x)=\prod_{i=1}^n p(x_i;\theta),
\]

\[
\ell_n(\theta;x)=\sum_{i=1}^n\log p(x_i;\theta).
\]

For a $k$-dimensional parameter

\[
\theta=(\theta_1,\ldots,\theta_k)^{\mathsf T},
\]

the score vector is

\[
S_n(\theta)
=\frac{\partial}{\partial\theta}\ell_n(\theta)
=\sum_{i=1}^n\frac{\partial}{\partial\theta}\log p(X_i;\theta).
\]

An interior MLE typically satisfies

\[
S_n(\widehat{\theta}_n)=0.
\]

When the maximum occurs on the boundary or the likelihood is not differentiable, this equation may fail even though an MLE exists. Thus the score equation is a device for finding an interior MLE, not the definition of an MLE.

!!! info "Definition 2.1 (Maximum Likelihood Estimator)"

    A statistic $\widehat{\theta}_n=\widehat{\theta}_n(X_1,\ldots,X_n)$ is an MLE if

    \[
    L_n(\widehat{\theta}_n)\geq L_n(\theta),
    \qquad \forall\,\theta\in\Theta.
    \]

If the maximum does not exist, one often uses an approximate MLE satisfying

\[
\ell_n(\widehat{\theta}_n)
\geq
\sup_{\theta\in\Theta}\ell_n(\theta)-o_p(n).
\]

### 2.2 Invariance Property

!!! success "Proposition 2.2 (Invariance of the MLE)"

    If $\widehat{\theta}_n$ is an MLE of $\theta$ and $\eta=g(\theta)$, then $g(\widehat{\theta}_n)$ is an MLE of $\eta$ under the induced likelihood

    \[
    L_n^*(\eta)
    =
    \sup_{\theta:g(\theta)=\eta}L_n(\theta).
    \]

??? proof "Proof (click to expand)"

    Since $\widehat{\theta}_n$ maximizes $L_n(\theta)$,

    \[
    L_n(\widehat{\theta}_n)\geq L_n(\theta)
    \]

    for every $\theta\in\Theta$. Therefore the supremum over the fiber $g(\theta)=g(\widehat{\theta}_n)$ equals the global maximum, so $g(\widehat{\theta}_n)$ maximizes $L_n^*(\eta)$. $\square$

---

## 3. Examples of Likelihood Equations

### 3.1 Poisson Mean

Suppose

\[
X_i\overset{\mathrm{iid}}{\sim}\operatorname{Poisson}(\lambda).
\]

The log-likelihood is

\[
\ell_n(\lambda)
=
\sum_{i=1}^n
\left\{
-\lambda+X_i\log\lambda-\log(X_i!)
\right\}.
\]

The score equation is

\[
\frac{\partial}{\partial\lambda}\ell_n(\lambda)
=
-n+\frac{1}{\lambda}\sum_{i=1}^nX_i
=0.
\]

Hence

\[
\widehat{\lambda}_n=\overline{X}_n.
\]

By invariance, the MLE of $\log\lambda$ is $\log\overline{X}_n$ whenever $\overline{X}_n>0$.

### 3.2 Exponential Rate

Suppose

\[
X_i\overset{\mathrm{iid}}{\sim}\operatorname{Exp}(\lambda),
\]

with density

\[
p(x;\lambda)=\lambda e^{-\lambda x}\mathbf{1}_{\{x\geq0\}}.
\]

Then

\[
\ell_n(\lambda)
=
n\log\lambda-\lambda\sum_{i=1}^nX_i,
\]

and therefore

\[
\widehat{\lambda}_n=\frac{1}{\overline{X}_n}.
\]

This estimator is a smooth function of the sample mean, so its asymptotic distribution follows directly from the delta method.

### 3.3 Normal Mean and Variance

Suppose

\[
X_i\overset{\mathrm{iid}}{\sim}N(\mu,\sigma^2).
\]

The log-likelihood is

\[
\ell_n(\mu,\sigma^2)
=
-\frac{n}{2}\log(2\pi)
-\frac{n}{2}\log\sigma^2
-\frac{1}{2\sigma^2}\sum_{i=1}^n(X_i-\mu)^2.
\]

The MLEs are

\[
\widehat{\mu}_n=\overline{X}_n,
\]

\[
\widehat{\sigma}_n^2
=
\frac{1}{n}\sum_{i=1}^n(X_i-\overline{X}_n)^2.
\]

The MLE of $\sigma^2$ uses denominator $n$, not $n-1$. It is biased but consistent.

---

## 4. Exponential Families: Moment Matching and Uniqueness

Consider the natural exponential family

\[
p_\theta(x)
=
\exp\left\{
\theta^{\mathsf T}T(x)-A(\theta)
\right\}h(x),
\qquad
\theta\in\Theta\subset\mathbb{R}^k,
\]

where $\Theta$ is open and convex and

\[
A(\theta)
=
\log\int_{\mathcal{X}}
e^{\theta^{\mathsf T}T(x)}h(x)\,\mathrm{d}\mu(x).
\]

For an i.i.d. sample,

\[
\ell_n(\theta)
=
n\theta^{\mathsf T}\overline{T}_n
-nA(\theta)
+\sum_{i=1}^n\log h(X_i),
\]

where

\[
\overline{T}_n
=
\frac{1}{n}\sum_{i=1}^nT(X_i).
\]

The score equation is the moment-matching equation

\[
\nabla\ell_n(\theta)
=
n\left\{
\overline{T}_n-\nabla A(\theta)
\right\}
=0,
\]

because

\[
\nabla A(\theta)=E_\theta T(X).
\]

Moreover,

\[
\nabla^2A(\theta)
=
\operatorname{Var}_\theta\{T(X)\},
\]

\[
\nabla^2\ell_n(\theta)
=
-n\operatorname{Var}_\theta\{T(X)\}.
\]

!!! success "Proposition 4.1 (Moment Matching and Uniqueness)"

    If $\operatorname{Var}_\theta\{T(X)\}$ is positive definite for every $\theta\in\Theta$, then the log-likelihood is strictly concave. Consequently, the likelihood equation

    \[
    \nabla A(\theta)=\overline{T}_n
    \]

    has at most one solution; if a solution exists, it is the unique MLE in $\Theta$.

??? proof "Proof (click to expand)"

    The Hessian of the log-likelihood is negative definite, so $\ell_n$ is strictly concave. A stationary point of a differentiable concave function is a global maximizer, and strict concavity makes that maximizer unique. $\square$

!!! note "Minimality and Identifiability"

    A representation is minimal when the components of $T$ have no affine redundancy. In a regular natural exponential family, minimality is equivalent to identifiability of the natural parameter and implies that $\operatorname{Var}_\theta\{T(X)\}$ is positive definite.

Existence is a separate issue. The proposition guarantees at most one solution and uniqueness if it exists, but it does not guarantee a finite solution. A solution exists precisely when

\[
\overline{T}_n\in\nabla A(\Theta),
\]

the mean-parameter space. For example, if all Bernoulli observations equal zero, the natural-parameter MLE tends to $-\infty$ instead of occurring at a finite point.

---

## 5. Consistency of the MLE

Define the empirical criterion

\[
M_n(\theta)
=
\frac{1}{n}\ell_n(\theta)
=
\frac{1}{n}\sum_{i=1}^n\log p(X_i;\theta),
\]

and, under the true parameter $\theta_0$, define the population criterion

\[
M(\theta)
=
E_{\theta_0}\log p(X;\theta).
\]

### 5.1 KL Separation

!!! success "Lemma 5.1 (Expected Log-Likelihood Is Uniquely Maximized at the Truth)"

    Assume that the model is identifiable, the densities are positive on a common support, and

    \[
    E_{\theta_0}
    \left|
    \log p(X;\theta_0)
    \right|
    <\infty.
    \]

    For every $\theta\neq\theta_0$ for which the expectation is well-defined,

    \[
    E_{\theta_0}\log p(X;\theta)
    <
    E_{\theta_0}\log p(X;\theta_0).
    \]

    Equivalently,

    \[
    M(\theta_0)-M(\theta)
    =
    E_{\theta_0}
    \log
    \frac{p(X;\theta_0)}{p(X;\theta)}
    =
    D_{\mathrm{KL}}(P_{\theta_0}\Vert P_\theta)
    >0.
    \]

??? proof "Proof (click to expand)"

    By Jensen's inequality,

    \[
    E_{\theta_0}
    \log
    \frac{p(X;\theta)}{p(X;\theta_0)}
    \leq
    \log
    E_{\theta_0}
    \frac{p(X;\theta)}{p(X;\theta_0)}.
    \]

    Since the densities have common support,

    \[
    E_{\theta_0}
    \frac{p(X;\theta)}{p(X;\theta_0)}
    =
    \int p(x;\theta)\,\mathrm{d}\mu(x)
    =
    1.
    \]

    Thus the preceding logarithm is at most zero. Equality in Jensen's inequality holds only when $p(X;\theta)/p(X;\theta_0)$ is constant $P_{\theta_0}$-almost surely. This implies $P_\theta=P_{\theta_0}$, and identifiability then gives $\theta=\theta_0$. Therefore the inequality is strict for $\theta\neq\theta_0$. $\square$

### 5.2 Argmax Consistency

!!! success "Theorem 5.2 (MLE Consistency: Compact Form)"

    Suppose:

    1. the model is identifiable;

    2. $\Theta$ is compact, or the likelihood can be localized to a compact neighborhood with high probability;

    3. $M(\theta)$ has the unique maximizer $\theta_0$;

    4. $M_n(\theta)$ converges to $M(\theta)$ uniformly in probability over $\Theta$.

    Then every approximate maximizer satisfying

    \[
    M_n(\widehat{\theta}_n)
    \geq
    \sup_{\theta\in\Theta}M_n(\theta)-o_p(1)
    \]

    is consistent:

    \[
    \widehat{\theta}_n
    \overset{p}{\longrightarrow}
    \theta_0.
    \]

    If the uniform convergence is almost sure, then the conclusion also holds almost surely.

??? proof "Proof idea (click to expand)"

    For every $\varepsilon>0$, uniqueness and compactness give the separation

    \[
    M(\theta_0)
    >
    \sup_{\|\theta-\theta_0\|\geq\varepsilon}
    M(\theta).
    \]

    Uniform convergence transfers this strict separation to $M_n$ with probability tending to one. An approximate maximizer therefore cannot lie outside the ball

    \[
    \|\theta-\theta_0\|<\varepsilon.
    \]

    Since $\varepsilon$ is arbitrary, consistency follows. $\square$

This is the same structure as minimum-distance consistency: MLE consistency is an argmax theorem.

---

## 6. Score Expansion and Asymptotic Normality

Assume that $\theta_0$ is an interior point of $\Theta\subset\mathbb{R}^k$. Define the one-observation score

\[
s_\theta(x)
=
\frac{\partial}{\partial\theta}
\log p(x;\theta),
\]

and the sample score

\[
S_n(\theta)
=
\sum_{i=1}^ns_\theta(X_i).
\]

The Fisher information for one observation is

\[
I(\theta)
=
E_\theta
\left\{
s_\theta(X)s_\theta(X)^{\mathsf T}
\right\}.
\]

Under regularity conditions,

\[
E_\theta s_\theta(X)=0,
\]

\[
I(\theta)
=
-E_\theta
\left\{
\frac{\partial^2}{\partial\theta\partial\theta^{\mathsf T}}
\log p(X;\theta)
\right\}.
\]

!!! success "Theorem 6.1 (Asymptotic Normality of the MLE)"

    Assume:

    1. $\theta_0$ is an interior point;

    2. the model is identifiable and $\widehat{\theta}_n$ is consistent;

    3. the log-likelihood is twice continuously differentiable near $\theta_0$;

    4. $I(\theta_0)$ is finite and nonsingular;

    5. a uniform law of large numbers applies to the Hessian near $\theta_0$.

    Then

    \[
    \sqrt{n}
    \left(
    \widehat{\theta}_n-\theta_0
    \right)
    \overset{d}{\longrightarrow}
    N
    \left\{
    0,
    I(\theta_0)^{-1}
    \right\}.
    \]

??? proof "Proof by score expansion (click to expand)"

    For an interior MLE,

    \[
    0=S_n(\widehat{\theta}_n).
    \]

    Taylor expansion around $\theta_0$ gives

    \[
    0
    =
    S_n(\theta_0)
    +
    \frac{\partial}{\partial\theta^{\mathsf T}}
    S_n(\widetilde{\theta}_n)
    \left(
    \widehat{\theta}_n-\theta_0
    \right),
    \]

    where $\widetilde{\theta}_n$ lies between $\widehat{\theta}_n$ and $\theta_0$. Hence

    \[
    \sqrt{n}
    \left(
    \widehat{\theta}_n-\theta_0
    \right)
    =
    -
    \left[
    \frac{1}{n}
    \frac{\partial}{\partial\theta^{\mathsf T}}
    S_n(\widetilde{\theta}_n)
    \right]^{-1}
    \frac{1}{\sqrt n}
    S_n(\theta_0).
    \]

    The multivariate central limit theorem gives

    \[
    \frac{1}{\sqrt n}S_n(\theta_0)
    =
    \frac{1}{\sqrt n}
    \sum_{i=1}^ns_{\theta_0}(X_i)
    \overset{d}{\longrightarrow}
    N\{0,I(\theta_0)\}.
    \]

    Consistency and the uniform law of large numbers for the Hessian imply

    \[
    -
    \frac{1}{n}
    \frac{\partial}{\partial\theta^{\mathsf T}}
    S_n(\widetilde{\theta}_n)
    \overset{p}{\longrightarrow}
    I(\theta_0).
    \]

    Slutsky's theorem yields the result. $\square$

The proof also gives the asymptotic linear representation

\[
\sqrt n
\left(
\widehat{\theta}_n-\theta_0
\right)
=
I(\theta_0)^{-1}
\frac{1}{\sqrt n}
\sum_{i=1}^ns_{\theta_0}(X_i)
+o_p(1).
\]

Therefore the influence function of the MLE is

\[
\psi_{\theta_0}(x)
=
I(\theta_0)^{-1}s_{\theta_0}(x).
\]

---

## 7. Observed Information and Standard Errors

The observed information is

\[
J_n(\theta)
=
-
\frac{\partial^2}{\partial\theta\partial\theta^{\mathsf T}}
\ell_n(\theta).
\]

Under regularity conditions,

\[
\frac{1}{n}J_n(\widehat{\theta}_n)
\overset{p}{\longrightarrow}
I(\theta_0).
\]

Thus an approximate covariance matrix for $\widehat{\theta}_n$ is

\[
\widehat{\operatorname{Cov}}
\left(
\widehat{\theta}_n
\right)
=
J_n(\widehat{\theta}_n)^{-1}.
\]

Equivalently,

\[
\sqrt n
\left(
\widehat{\theta}_n-\theta_0
\right)
\approx
N
\left\{
0,
I(\widehat{\theta}_n)^{-1}
\right\}.
\]

For a scalar parameter, the usual large-sample Wald interval is

\[
\widehat{\theta}_n
\pm
z_{1-\alpha/2}
\sqrt{
\left[
J_n(\widehat{\theta}_n)^{-1}
\right]
}.
\]

!!! note "Choice of Variance Estimator"

    Observed information, expected information, sandwich covariance estimators, and bootstrap standard errors all estimate the variability implied by an asymptotic linear expansion. The appropriate choice depends on whether the model is correctly specified and whether the estimating equation is likelihood-based.

---

## 8. Exponential-Family MLE by Moment Matching

For

\[
p_\theta(x)
=
\exp
\left\{
\theta^{\mathsf T}T(x)-A(\theta)
\right\}h(x),
\]

the score equation is

\[
\nabla A(\widehat{\theta}_n)=\overline{T}_n.
\]

Let

\[
m(\theta)
=
E_\theta T(X)
=
\nabla A(\theta),
\]

\[
I(\theta)
=
\operatorname{Var}_\theta\{T(X)\}
=
\nabla^2A(\theta).
\]

The central limit theorem gives

\[
\sqrt n
\left\{
\overline{T}_n-m(\theta_0)
\right\}
\overset{d}{\longrightarrow}
N\{0,I(\theta_0)\}.
\]

Taylor expansion gives

\[
m(\widehat{\theta}_n)-m(\theta_0)
=
I(\widetilde{\theta}_n)
\left(
\widehat{\theta}_n-\theta_0
\right).
\]

Since $m(\widehat{\theta}_n)=\overline{T}_n$,

\[
\sqrt n
I(\widetilde{\theta}_n)
\left(
\widehat{\theta}_n-\theta_0
\right)
=
\sqrt n
\left\{
\overline{T}_n-m(\theta_0)
\right\}.
\]

Consistency and continuity of $I(\theta)$ therefore imply

\[
\sqrt n
\left(
\widehat{\theta}_n-\theta_0
\right)
\overset{d}{\longrightarrow}
N
\left\{
0,
I(\theta_0)^{-1}
\right\}.
\]

This derivation is particularly transparent: the MLE is a smooth inverse of the sample sufficient statistic.

---

## 9. One-Step MLE

Solving the likelihood equations exactly can be computationally expensive. The Newton-Raphson update for solving $S_n(\theta)=0$ is

\[
\theta^{(k+1)}
=
\theta^{(k)}
-
\left[
\frac{\partial}{\partial\theta^{\mathsf T}}
S_n(\theta^{(k)})
\right]^{-1}
S_n(\theta^{(k)}).
\]

Since the Hessian is usually negative, this is equivalently

\[
\theta^{(k+1)}
=
\theta^{(k)}
+
J_n(\theta^{(k)})^{-1}
S_n(\theta^{(k)}).
\]

!!! success "Theorem 9.1 (One-Step MLE)"

    Suppose the regularity conditions for MLE asymptotic normality hold. Let $\widehat{\theta}_n^{(0)}$ be a preliminary estimator satisfying

    \[
    \sqrt n
    \left(
    \widehat{\theta}_n^{(0)}-\theta_0
    \right)
    =
    O_p(1).
    \]

    Define

    \[
    \widehat{\theta}_n^{(1)}
    =
    \widehat{\theta}_n^{(0)}
    +
    J_n(\widehat{\theta}_n^{(0)})^{-1}
    S_n(\widehat{\theta}_n^{(0)}).
    \]

    Then

    \[
    \sqrt n
    \left(
    \widehat{\theta}_n^{(1)}-\theta_0
    \right)
    \overset{d}{\longrightarrow}
    N
    \left\{
    0,
    I(\theta_0)^{-1}
    \right\}.
    \]

    Thus one Newton step from any root-$n$ consistent starting value is asymptotically efficient.

??? proof "Proof idea (click to expand)"

    Use the integral score expansion

    \[
    S_n(\widehat{\theta}_n^{(0)})
    =
    S_n(\theta_0)
    +
    \left[
    \int_0^1
    \frac{\partial}{\partial\theta^{\mathsf T}}
    S_n
    \left\{
    \theta_0
    +
    t
    \left(
    \widehat{\theta}_n^{(0)}-\theta_0
    \right)
    \right\}
    \,\mathrm{d}t
    \right]
    \left(
    \widehat{\theta}_n^{(0)}-\theta_0
    \right).
    \]

    After multiplication by the inverse observed information, the leading preliminary-estimation error cancels. Hence

    \[
    \sqrt n
    \left(
    \widehat{\theta}_n^{(1)}-\theta_0
    \right)
    =
    I(\theta_0)^{-1}
    \frac{1}{\sqrt n}
    S_n(\theta_0)
    +
    o_p(1).
    \]

    The central limit theorem completes the proof. $\square$

!!! info "Practical Meaning"

    A robust or computationally simple estimator may be used as the initial value. One likelihood-based correction then achieves full first-order efficiency.

---

## 10. Order Statistics and Sample Quantiles

Let

\[
X_{1:n}\leq X_{2:n}\leq\cdots\leq X_{n:n}
\]

denote the order statistics. For $0<p<1$, define the population and sample quantiles by

\[
q_p
=
F^{-1}(p)
=
\inf\{x:F(x)\geq p\},
\]

\[
\widehat{q}_{n,p}
=
X_{\lceil np\rceil:n}.
\]

### 10.1 Distribution of Order Statistics

If $F$ is continuous with density $f$, then the density of the $k$th order statistic is

\[
f_{k:n}(x)
=
\frac{n!}{(k-1)!(n-k)!}
F(x)^{k-1}
\{1-F(x)\}^{n-k}
f(x).
\]

Equivalently,

\[
F(X_{k:n})
\sim
\operatorname{Beta}(k,n-k+1).
\]

When $k/n\approx p$, this variable concentrates near $p$, so $X_{k:n}$ concentrates near $q_p$.

### 10.2 Asymptotic Normality of a Sample Quantile

!!! success "Theorem 10.1 (Asymptotic Normality of Sample Quantiles)"

    Assume that $F$ is differentiable at $q_p$ and

    \[
    f(q_p)>0.
    \]

    Then

    \[
    \sqrt n
    \left(
    \widehat{q}_{n,p}-q_p
    \right)
    \overset{d}{\longrightarrow}
    N
    \left(
    0,
    \frac{p(1-p)}{f(q_p)^2}
    \right).
    \]

A useful asymptotic linear representation is the Bahadur expansion

\[
\widehat{q}_{n,p}-q_p
=
-
\frac{F_n(q_p)-p}{f(q_p)}
+
o_p(n^{-1/2}).
\]

Equivalently,

\[
\sqrt n
\left(
\widehat{q}_{n,p}-q_p
\right)
=
-
\frac{1}{f(q_p)}
\frac{1}{\sqrt n}
\sum_{i=1}^n
\left\{
\mathbf{1}_{\{X_i\leq q_p\}}-p
\right\}
+
o_p(1).
\]

For several quantiles

\[
0<p_1<\cdots<p_m<1,
\]

we have

\[
\sqrt n
\begin{bmatrix}
\widehat{q}_{n,p_1}-q_{p_1}\\
\vdots\\
\widehat{q}_{n,p_m}-q_{p_m}
\end{bmatrix}
\overset{d}{\longrightarrow}
N(0,\Lambda),
\]

where, for $i\leq j$,

\[
\Lambda_{ij}
=
\frac{p_i(1-p_j)}
{f(q_{p_i})f(q_{p_j})},
\qquad
\Lambda_{ji}=\Lambda_{ij}.
\]

---

## 11. Cauchy Location-Scale Example

Suppose

\[
X_1,\ldots,X_n
\overset{\mathrm{iid}}{\sim}
\operatorname{Cauchy}(\mu,\sigma),
\qquad
\theta=(\mu,\sigma),
\]

with density

\[
p(x;\mu,\sigma)
=
\frac{1}{\pi\sigma}
\frac{1}
{1+\{(x-\mu)/\sigma\}^2},
\qquad
\sigma>0.
\]

The mean does not exist, so sample means are inappropriate. Quantiles are natural.

### 11.1 Fisher Information

The score components are

\[
\frac{\partial}{\partial\mu}
\log p(x;\mu,\sigma)
=
\frac{2(x-\mu)}
{\sigma^2+(x-\mu)^2},
\]

\[
\frac{\partial}{\partial\sigma}
\log p(x;\mu,\sigma)
=
\frac{1}{\sigma}
\left\{
\frac{2(x-\mu)^2}
{\sigma^2+(x-\mu)^2}
-1
\right\}.
\]

A direct calculation gives

\[
I(\theta)
=
\begin{bmatrix}
\dfrac{1}{2\sigma^2}&0\\
0&\dfrac{1}{2\sigma^2}
\end{bmatrix},
\qquad
I_n(\theta)=nI(\theta).
\]

Thus the efficient asymptotic covariance at the $\sqrt n$ scale is

\[
I(\theta)^{-1}
=
2\sigma^2I_2.
\]

### 11.2 Quantile-Based Preliminary Estimator

For the Cauchy distribution,

\[
q_{1/2}=\mu,
\qquad
q_{3/4}-q_{1/4}=2\sigma.
\]

A natural preliminary estimator is

\[
\widehat{\theta}_n^{(0)}
=
\left(
\widehat{\mu}_n^{(0)},
\widehat{\sigma}_n^{(0)}
\right)
=
\left(
\widehat{q}_{n,1/2},
\frac{\widehat{q}_{n,3/4}-\widehat{q}_{n,1/4}}{2}
\right).
\]

Since the Cauchy density at its median is

\[
f(\mu)=\frac{1}{\pi\sigma},
\]

the sample median satisfies

\[
\sqrt n
\left(
\widehat{q}_{n,1/2}-\mu
\right)
\overset{d}{\longrightarrow}
N
\left(
0,
\frac{\pi^2\sigma^2}{4}
\right).
\]

A joint quantile calculation gives

\[
\sqrt n
\left(
\frac{\widehat{q}_{n,3/4}-\widehat{q}_{n,1/4}}{2}
-\sigma
\right)
\overset{d}{\longrightarrow}
N
\left(
0,
\frac{\pi^2\sigma^2}{4}
\right).
\]

The asymptotic variance exceeds the efficient benchmark $2\sigma^2$, because

\[
\frac{2\sigma^2}{\pi^2\sigma^2/4}
=
\frac{8}{\pi^2}
\approx
0.81.
\]

Thus the quantile estimators are robust and root-$n$ consistent, but not fully efficient.

### 11.3 One-Step Efficient Improvement

The Cauchy likelihood equations are

\[
\sum_{i=1}^n
\frac{2(X_i-\mu)}
{\sigma^2+(X_i-\mu)^2}
=0,
\]

\[
\frac{1}{\sigma}
\sum_{i=1}^n
\left\{
\frac{2(X_i-\mu)^2}
{\sigma^2+(X_i-\mu)^2}
-1
\right\}
=0.
\]

They generally have no closed-form solution. Since $\widehat{\theta}_n^{(0)}$ is root-$n$ consistent, define

\[
\widehat{\theta}_n^{(1)}
=
\widehat{\theta}_n^{(0)}
+
J_n(\widehat{\theta}_n^{(0)})^{-1}
S_n(\widehat{\theta}_n^{(0)}).
\]

Then

\[
\sqrt n
\left(
\widehat{\theta}_n^{(1)}-\theta
\right)
\overset{d}{\longrightarrow}
N
\left(
0,
\begin{bmatrix}
2\sigma^2&0\\
0&2\sigma^2
\end{bmatrix}
\right).
\]

Robust quantiles provide a stable initial value, while one likelihood correction supplies asymptotic efficiency.

---

## 12. From MLE Asymptotics to Estimation Practice

The score expansion yields a practical workflow:

1. **Estimate the parameter.** Compute the MLE by solving the score equation or maximizing the log-likelihood numerically.

2. **Estimate uncertainty.** Compute

   \[
   J_n(\widehat{\theta}_n)
   =
   -\nabla^2\ell_n(\widehat{\theta}_n)
   \]

   and use $J_n(\widehat{\theta}_n)^{-1}$ as the estimated covariance matrix.

3. **Construct intervals.** For a scalar component,

   \[
   \widehat{\theta}_{n,j}
   \pm
   z_{1-\alpha/2}
   \sqrt{
   \left[
   J_n(\widehat{\theta}_n)^{-1}
   \right]_{jj}
   }
   \]

   gives a Wald interval. For a smooth transformation $g(\theta)$, the delta method gives

   \[
   \sqrt n
   \left\{
   g(\widehat{\theta}_n)-g(\theta_0)
   \right\}
   \overset{d}{\longrightarrow}
   N
   \left\{
   0,
   \nabla g(\theta_0)^{\mathsf T}
   I(\theta_0)^{-1}
   \nabla g(\theta_0)
   \right\}.
   \]

4. **Diagnose regularity.** Standard MLE asymptotic normality may fail for boundary parameters, nonidentifiable models, mixture models, weak signals, nonsmooth likelihoods, parameter-dependent support, or high-dimensional regimes in which the parameter dimension grows with $n$.

5. **Use robust starts and one-step corrections.** When the likelihood is difficult to optimize or sensitive to outliers, begin with a robust root-$n$ preliminary estimator and take one likelihood-based Newton step.

---

## 13. Chapter Summary

!!! success "Main Conclusions"

    1. The MLE maximizes the likelihood or log-likelihood; the score equation characterizes only an interior differentiable optimum.

    2. In a regular minimal exponential family, the score equation is a moment-matching equation and strict concavity gives uniqueness.

    3. Identifiability and KL separation identify the population maximizer, while uniform convergence transfers this maximizer to the empirical criterion.

    4. Score expansion, the central limit theorem, and Hessian convergence yield asymptotic normality with covariance $I(\theta_0)^{-1}$ at the $\sqrt n$ scale.

    5. Observed information supplies asymptotic standard errors and Wald intervals.

    6. One Newton step from any root-$n$ consistent preliminary estimator achieves first-order likelihood efficiency.

    7. Sample quantiles admit a Bahadur expansion and joint asymptotic normality.

    8. In the Cauchy model, robust quantile estimators are root-$n$ consistent but inefficient; one likelihood correction recovers efficiency.
