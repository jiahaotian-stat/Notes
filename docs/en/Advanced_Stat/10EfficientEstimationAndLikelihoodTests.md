# Chapter 10: Efficient Estimation and Likelihood-Based Tests

Course: 0611243 Advanced Mathematical Statistics. Lecturer: Hanxuan Ye.

This chapter uses local asymptotic normality to derive the information bound for regular estimators and explain why likelihood-ratio, Wald, and score tests have the same first-order local power.

---

## 1. From Asymptotic Normality to Efficiency

Let $X_1,\ldots,X_n$ be i.i.d. from $P_\theta$, where $\theta$ is interior to $\Theta\subset\mathbb R^k$. The score and Fisher information per observation are

\[
s_\theta(X)=\frac{\partial}{\partial\theta}\log p_\theta(X),\qquad I(\theta)=E_\theta\{s_\theta(X)s_\theta(X)^{\mathsf T}\}.
\]

Even pointwise convergence $\sqrt n(\widehat\theta_n-\theta)\xrightarrow{d}N(0,V(\theta))$ does not imply $V(\theta)\succeq I(\theta)^{-1}$ at every point. Stability in $n^{-1/2}$ neighborhoods is also needed.

!!! info "Definition 1.1 (Regular estimator)"

    Let $T_n$ estimate a differentiable target $g(\theta)\in\mathbb R^m$. It is regular at $\theta$ if, for every fixed $h\in\mathbb R^k$ such that $\theta+h/\sqrt n$ eventually belongs to $\Theta$,

    \[
    \sqrt n\left\{T_n-g\left(\theta+\frac{h}{\sqrt n}\right)\right\}\xrightarrow{d}L_\theta\quad\text{under }P_{\theta+h/\sqrt n}^{\,n}.\tag{1}
    \]

    The limit law $L_\theta$ does not depend on $h$. Regularity rules out abrupt changes in limiting behavior within a shrinking neighborhood. We focus on $L_\theta=N(0,V(\theta))$.

!!! info "Definition 1.2 (Asymptotic efficiency)"

    A regular estimator of $g(\theta)$ is asymptotically efficient at $\theta$ if it satisfies the following limit, where $\dot g(\theta)$ is the $m\times k$ Jacobian.

    \[
    \sqrt n\{T_n-g(\theta)\}\xrightarrow{d}N\!\left(0,\dot g(\theta)I(\theta)^{-1}\dot g(\theta)^{\mathsf T}\right).
    \]

---

## 2. Local Asymptotic Normality

Define the central sequence $\Delta_{n,\theta}=n^{-1/2}\sum_{i=1}^n s_\theta(X_i)$. Under differentiability in quadratic mean and nonsingular information, let $\Lambda_n=\log(dP_{\theta+h/\sqrt n}^{\,n}/dP_\theta^n)$. Under $P_\theta^n$,

\[
\Lambda_n=h^{\mathsf T}\Delta_{n,\theta}-\tfrac12 h^{\mathsf T}I(\theta)h+o_p(1),\qquad \Delta_{n,\theta}\xrightarrow{d}N(0,I(\theta)).\tag{2}
\]

The limiting local experiment thus amounts to observing $Z\sim N(I(\theta)h,I(\theta))$. The squared signal-to-noise distance from $h=0$ to a fixed $h$ is $h^{\mathsf T}I(\theta)h$.

!!! note "The central sequence under a local alternative"

    The mean-zero limit in (2) holds under the reference law $P_\theta^n$. Under $P_{\theta+h/\sqrt n}^{\,n}$ the limit is $N(I(\theta)h,I(\theta))$. Write $I=I(\theta)$ and let $\phi_I$ be the $N(0,I)$ density. Changing measure by Le Cam's third lemma and completing the square gives

    \[
    \phi_I(z)\exp\!\left\{h^{\mathsf T}z-\tfrac12 h^{\mathsf T}Ih\right\}=\phi_I(z-Ih).
    \]

    LAN avoids redoing the likelihood expansion for each direction and makes contiguity precise: events whose probabilities tend to zero under $P_\theta^n$ also have probabilities tending to zero under each fixed local alternative.

---

## 3. The Regular Information Bound

!!! success "Theorem 1 (Information bound for regular normal limits)"

    Assume LAN at $\theta$. Let $T_n$ be regular for the differentiable target $g(\theta)$, with common limit $N(0,V(\theta))$ in (1). Then

    \[
    V(\theta)\succeq \dot g(\theta)I(\theta)^{-1}\dot g(\theta)^{\mathsf T}.\tag{3}
    \]

??? proof "Proof (click to expand)"

    Fix $b\in\mathbb R^m$ and $h\in\mathbb R^k$, and write $d=b^{\mathsf T}\dot g(\theta)h$ and $\sigma_b^2=b^{\mathsf T}V(\theta)b$. If $\sigma_b=0$, add independent $N(0,\varepsilon^2/n)$ noise to $b^{\mathsf T}T_n$, apply the argument below, and let $\varepsilon\downarrow0$. If $d=0$ the inequality is immediate; otherwise change the sign of $h$ so that $d>0$.

    To test the local null $P_{\theta+h/\sqrt n}^{\,n}$ against $P_\theta^n$, consider

    \[
    \varphi_n=\mathbf1\!\left\{b^{\mathsf T}T_n\le b^{\mathsf T}g\left(\theta+\frac{h}{\sqrt n}\right)\right\}.
    \]

    By regularity, its actual size $\alpha_n$ tends to $1/2$. Under the alternative, differentiability of the target gives

    \[
    \sqrt n\, b^{\mathsf T}\left\{T_n-g\left(\theta+\frac{h}{\sqrt n}\right)\right\}\xrightarrow{d}N(-d,\sigma_b^2).
    \]

    Its limiting power is therefore $\Phi(d/\sigma_b)$. Put $q=h^{\mathsf T}I(\theta)h$; if $q=0$, then $d=0$. Take the Neyman–Pearson test of the same size, randomizing at the cutoff if necessary. It rejects the local null for small $\Lambda_n$. By LAN and change of measure,

    \[
    \Lambda_n\xrightarrow{d}N(q/2,q)\quad\text{under }P_{\theta+h/\sqrt n}^{\,n},\qquad \Lambda_n\xrightarrow{d}N(-q/2,q)\quad\text{under }P_\theta^n.
    \]

    By continuity and $\alpha_n\to1/2$, the lower-tail cutoff satisfies $c_n\to q/2$. The limiting power is $\Phi(\sqrt q)$. Comparing powers for each $n$ and taking limits gives $\Phi(d/\sigma_b)\le\Phi(\sqrt q)$. Monotonicity then yields

    \[
    \{b^{\mathsf T}\dot g(\theta)h\}^2\le \{h^{\mathsf T}I(\theta)h\}\{b^{\mathsf T}V(\theta)b\}.\tag{4}
    \]

    Choose $h=I(\theta)^{-1}\dot g(\theta)^{\mathsf T}b$. If the resulting quadratic form is zero the result is immediate; otherwise cancel the common positive factor.

    \[
    b^{\mathsf T}\dot g(\theta)I(\theta)^{-1}\dot g(\theta)^{\mathsf T}b\le b^{\mathsf T}V(\theta)b.
    \]

    This holds for every $b$, proving (3). $\square$

!!! note "Statistical interpretation"

    If a regular estimator had variance below the bound, thresholding it would distinguish two contiguous parameters better than the most powerful likelihood-ratio test. Estimation efficiency and local testing optimality reflect the same information geometry.

---

## 4. Why Pointwise Super-Efficiency Is Possible

Let the $X_i$ be i.i.d. from $N(\theta,1)$ and define a Hodges-type estimator:

\[
T_n=\begin{cases}\bar X_n/2,&|\bar X_n|<n^{-1/4},\\\bar X_n,&|\bar X_n|\ge n^{-1/4}.\end{cases}\tag{5}
\]

For fixed $\theta\ne0$ the second branch is selected with probability tending to one; at $\theta=0$ the first branch is selected with probability tending to one. Thus

\[
\sqrt n(T_n-\theta)\xrightarrow{d}N(0,1)\quad(\theta\ne0),\qquad \sqrt n T_n\xrightarrow{d}N(0,1/4)\quad(\theta=0).
\]

But under $\theta_n=h/\sqrt n$, the first branch is still selected with probability tending to one, so

\[
\sqrt n(T_n-\theta_n)\xrightarrow{d}N(-h/2,1/4).
\]

The limit depends on $h$, so the estimator is not regular and does not contradict Theorem 1.

---

## 5. MLEs Attain the Information Bound

Under the regularity conditions of Chapter 9, the MLE has the following asymptotic linear expansion. By contiguity, the remainder is still $o_p(1)$ under fixed local alternatives.

\[
\sqrt n(\widehat\theta_{\mathrm{MLE}}-\theta)=I(\theta)^{-1}\Delta_{n,\theta}+o_p(1).\tag{6}
\]

At $\theta$ the limit is $N(0,I(\theta)^{-1})$. Under the local alternative the central sequence shifts the right-hand side by $h$, which is canceled by centering at $\theta+h/\sqrt n$. Hence the MLE is regular. The delta method gives the efficient expansion for a differentiable target:

\[
\sqrt n\{g(\widehat\theta_{\mathrm{MLE}})-g(\theta)\}=\dot g(\theta)I(\theta)^{-1}\Delta_{n,\theta}+o_p(1).
\]

!!! example "Poisson natural parameter"

    For i.i.d. $\operatorname{Poisson}(\lambda)$ observations, let $\theta=\log\lambda$. Then $I(\theta)=e^\theta=\lambda$. Set $\widehat\theta=\log\bar X_n$ when $\bar X_n>0$ and define it arbitrarily when $\bar X_n=0$, an event of probability $e^{-n\lambda}\to0$. The delta method gives

    \[
    \sqrt n(\widehat\theta-\theta)\xrightarrow{d}N(0,e^{-\theta})=N(0,I(\theta)^{-1}).
    \]

### 5.1 Asymptotic Relative Efficiency

For scalar estimators $T_n,S_n$ with asymptotic variances $\tau^2,\sigma^2$, define $\operatorname{ARE}(T,S)=\sigma^2/\tau^2$. Under normal sampling, the median and mean have asymptotic variances $\pi\sigma^2/2$ and $\sigma^2$ at the $\sqrt n$ scale, so the median's efficiency relative to the mean is $2/\pi$.

---

## 6. One Quadratic Expansion, Three Tests

Consider the point null $H_0:\theta=\theta_0$ in a $k$-dimensional regular model. The local log-likelihood satisfies

\[
\ell_n(\theta_0+t/\sqrt n)-\ell_n(\theta_0)=t^{\mathsf T}\Delta_{n,\theta_0}-\tfrac12t^{\mathsf T}I(\theta_0)t+o_p(1).\tag{7}
\]

Maximizing the leading quadratic gives $\sqrt n(\widehat\theta-\theta_0)=I(\theta_0)^{-1}\Delta_{n,\theta_0}+o_p(1)$. Write $U_n(\theta)=\partial\ell_n(\theta)/\partial\theta$. The three statistics are

\[
W_{\mathrm{LR}}=2\{\ell_n(\widehat\theta)-\ell_n(\theta_0)\},\tag{8a}
\]

\[
W_{\mathrm{Wald}}=n(\widehat\theta-\theta_0)^{\mathsf T}I(\widehat\theta)(\widehat\theta-\theta_0),\tag{8b}
\]

\[
W_{\mathrm{Score}}=\frac1n U_n(\theta_0)^{\mathsf T}I(\theta_0)^{-1}U_n(\theta_0).\tag{8c}
\]

Their pairwise differences are $o_p(1)$; see Section 9 for the algebra. Under $H_0$, each has the limit

\[
W_{\mathrm{LR}},\ W_{\mathrm{Wald}},\ W_{\mathrm{Score}}\xrightarrow{d}\chi_k^2.\tag{9}
\]

### 6.1 Smooth Composite Null Hypotheses

If the full model has dimension $k$ and the null is a smooth submodel of dimension $r$, the null imposes $q=k-r$ independent local restrictions. Wilks' theorem gives $W_{\mathrm{LR}}\xrightarrow{d}\chi_q^2$: the degrees of freedom count directions that can leave the null, not the total number of parameters.

A common case is $\theta=(\psi^{\mathsf T},\lambda^{\mathsf T})^{\mathsf T}$ and $H_0:\psi=\psi_0$, where $\psi$ has dimension $q$ and the nuisance parameter $\lambda$ remains free. Partition the information per observation. After adjusting for the nuisance score, the efficient information is the Schur complement:

\[
I=\begin{pmatrix}I_{11}&I_{12}\\I_{21}&I_{22}\end{pmatrix},\qquad I_{\psi\mid\lambda}=I_{11}-I_{12}I_{22}^{-1}I_{21}.\tag{10}
\]

Subtracting the part of the $\psi$-score linearly predictable from the nuisance score gives the efficient score

\[
U_\psi^{\mathrm{eff}}=U_\psi-I_{12}I_{22}^{-1}U_\lambda.
\]

Its first-order covariance is $nI_{\psi\mid\lambda}$. The test is evaluated at the constrained MLE $(\psi_0,\widehat\lambda_0)$. At an interior constrained fit, $U_\lambda=0$, so the score numerically equals $U_\psi$ but must still be standardized by $I_{\psi\mid\lambda}$ rather than $I_{11}$.

\[
W_{\mathrm{Score}}=\frac1n(U_\psi^{\mathrm{eff}})^{\mathsf T}I_{\psi\mid\lambda}^{-1}U_\psi^{\mathrm{eff}}\xrightarrow{d}\chi_q^2.
\]

The Wald test standardizes $\widehat\psi-\psi_0$ using the same efficient information, while LR compares the unrestricted and constrained maximized log-likelihoods. All three have $q=\dim(\psi)$ degrees of freedom under the null.

### 6.2 Local Power

The null distribution controls size. Fixed alternatives eventually become easy to distinguish, so the informative comparison uses local alternatives $\theta_n=\theta_0+h/\sqrt n$ at the estimation scale. For the point null, the three statistics share the limit

\[
\chi_k^2(\nu),\qquad \nu=h^{\mathsf T}I(\theta_0)h.\tag{11}
\]

Here $\chi_k^2(\nu)$ is noncentral chi-square with $k$ degrees of freedom and noncentrality $\nu$, the squared signal-to-noise distance in Fisher information geometry. Under a composite null, write $h=(h_\psi^{\mathsf T},h_\lambda^{\mathsf T})^{\mathsf T}$. In the limiting Gaussian experiment, nuisance adjustment gives

\[
\Delta_{\psi\mid\lambda}=\Delta_\psi-I_{12}I_{22}^{-1}\Delta_\lambda,\qquad E_h\Delta_{\psi\mid\lambda}=I_{\psi\mid\lambda}h_\psi,\qquad \operatorname{Var}_h(\Delta_{\psi\mid\lambda})=I_{\psi\mid\lambda}.
\]

\[
\nu=h_\psi^{\mathsf T}I_{\psi\mid\lambda}h_\psi.
\]

Only the component transverse to the null contributes to noncentrality. If $h_\psi=0$, the direction is tangent to the null and limiting power equals size. For an asymptotic level-$\alpha$ test with $q$ restrictions, local power is

\[
1-F_{\chi_q^2(\nu)}\!\left(\chi_{q,1-\alpha}^2\right).
\]

Here $\chi_{q,1-\alpha}^2$ is the $1-\alpha$ quantile of the central chi-square law. The three tests have the same first-order local power but can differ in finite samples.

| Test | Fits required | Main caution |
| --- | --- | --- |
| Likelihood ratio | Constrained and unrestricted | May require two optimizations |
| Wald | Unrestricted | Sensitive to parameterization and curvature |
| Score | Constrained | Must project out the nuisance score |

---

## 7. Where Regular Likelihood Theory Fails

These results rely on interior parameters, identifiable nuisance parameters, fixed dimension, differentiability in quadratic mean, and nonsingular information. Boundary parameters, mixtures, unidentified nuisance parameters, parameter-dependent support, high dimension, and misspecification can produce nonnormal estimators or non-chi-square likelihood-ratio limits. Under misspecification, inverse Fisher information is generally replaced by a sandwich covariance.

---

## 8. Bahadur's Theorem and the Exceptional Set

!!! success "Bahadur's theorem (Almost-everywhere information bound)"

    Under the model regularity conditions, suppose only that $\sqrt n\{T_n-g(\theta)\}\xrightarrow{d}N(0,V(\theta))$ at each fixed $\theta$, without the local stability in (1). Then there is a Lebesgue-null set $\Theta_0$ such that

    \[
    V(\theta)\succeq\dot g(\theta)I(\theta)^{-1}\dot g(\theta)^{\mathsf T},\qquad \theta\notin\Theta_0.\tag{12}
    \]

    The exceptional set is essential: Hodges-type estimators can beat the bound at isolated points.

??? proof "Proof map (click to expand)"

    Scalarize as in Theorem 1. For fixed rational directions $h,b$, consider the median error (for degenerate limiting variances, first add independent normal noise as in Theorem 1).

    \[
    q_n(\theta)=P_\theta^n\{b^{\mathsf T}T_n\le b^{\mathsf T}g(\theta)\}-\tfrac12.
    \]

    Pointwise normality gives $q_n(\theta)\to0$. Integrating $|q_n(\theta+h/\sqrt n)|$ against a probability density equivalent to Lebesgue measure, a change of variables, dominated convergence, and $L^1$ continuity of translations of the density give a vanishing integral. A subsequence of the shifted median errors therefore converges to zero almost everywhere. At such points the same Neyman–Pearson power comparison as in Theorem 1, along that subsequence, yields

    \[
    \{b^{\mathsf T}\dot g(\theta)h\}^2\le \{h^{\mathsf T}I(\theta)h\}\{b^{\mathsf T}V(\theta)b\}.
    \]

    Take the union of the exceptional sets over the countable dense rational $(h,b)$ pairs (and over a countable sequence of noise levels converging to zero if noise was added). It is still null. Continuity extends the inequality to all directions, and setting $h=I^{-1}\dot g^{\mathsf T}b$ proves (12). In contrast, Theorem 1 assumes regularity and obtains the bound at every regular point.

---

## 9. Quadratic Equivalence of LR, Wald, and Score

Under $H_0$, write $\Delta_n=\Delta_{n,\theta_0}$ and $I=I(\theta_0)$. The quadratic approximation in (7) and maximization give

\[
\widehat t_n:=\sqrt n(\widehat\theta-\theta_0)=I^{-1}\Delta_n+o_p(1).
\]

Substitute into (7), use consistency of $\widehat\theta$ for the Wald statistic, and use $n^{-1/2}U_n(\theta_0)=\Delta_n$ for the score statistic. This gives

\[
W_{\mathrm{LR}}=2\{\widehat t_n^{\mathsf T}\Delta_n-\tfrac12\widehat t_n^{\mathsf T}I\widehat t_n\}+o_p(1)=\Delta_n^{\mathsf T}I^{-1}\Delta_n+o_p(1).
\]

\[
W_{\mathrm{Wald}}=\widehat t_n^{\mathsf T}I(\widehat\theta)\widehat t_n=\Delta_n^{\mathsf T}I^{-1}\Delta_n+o_p(1).
\]

\[
W_{\mathrm{Score}}=\Delta_n^{\mathsf T}I^{-1}\Delta_n.
\]

Since $\Delta_n\xrightarrow{d}N(0,I)$, all three converge to $\chi_k^2$.

---

## Appendix A. Supplementary Derivations for Composite Nulls and Local Power

This appendix derives the composite-null degrees of freedom, the nuisance adjustment in the score test, and local noncentrality. Except for the general reference point $\theta$ in A.1, information matrices are per observation and evaluated at $\theta_0$, with inverses assumed to exist where used.

### A.1 Change of Measure and Le Cam's Third Lemma

!!! success "Lemma 2 (Le Cam's third lemma: change-of-measure form)"

    Let $Q_n\ll P_n$, $L_n=dQ_n/dP_n$, and suppose $(Y_n,L_n)\xrightarrow{d}(Y,L)$ under $P_n$, with $E_{P_n}L_n=EL=1$. Under $Q_n$, the limiting law of $Y_n$ is specified by the following identity for every bounded continuous $f$.

    \[
    E^\star f(Y)=E\{Lf(Y)\}.
    \]

??? proof "Proof (click to expand)"

    Since $L_n\ge0$, convergence in distribution and convergence of expectations to $EL=1$ give uniform integrability of the likelihood ratios. Truncation followed by passage to the limit gives

    \[
    E_{Q_n}f(Y_n)=E_{P_n}\{L_nf(Y_n)\}\longrightarrow E\{Lf(Y)\}.
    \]

    The condition $EL=1$ ensures that the tilted limit is a probability distribution. $\square$

Apply the lemma with $P_n=P_\theta^n$, $Q_n=P_{\theta+h/\sqrt n}^{\,n}$, and $q=h^{\mathsf T}Ih$, where $I=I(\theta)$. Under $P_n$, LAN and the score CLT give

\[
(\Delta_{n,\theta},L_n)\xrightarrow{d}\left(Z,\exp\!\left\{h^{\mathsf T}Z-\tfrac12q\right\}\right),\qquad Z\sim N(0,I).
\]

By the normal moment-generating function, the limiting likelihood ratio has mean one. For bounded continuous $f$, the limiting expectation under the local alternative is

\[
E\!\left[f(Z)\exp\!\left\{h^{\mathsf T}Z-\tfrac12q\right\}\right].
\]

The completed-square density $\phi_I(z-Ih)$ from Section 2 shows that the limit of $\Delta_{n,\theta}$ under the local alternative is $N(Ih,I)$. This is the mean shift used in the local-power calculation.

### A.2 Composite Null: Profiling Out Nuisance Parameters

After a smooth local change of coordinates, write the null as $H_0:\psi=\psi_0$, with $\psi\in\mathbb R^q$ and $\lambda\in\mathbb R^{k-q}$. Introduce $\psi=\psi_0+a/\sqrt n$ and $\lambda=\lambda_0+b/\sqrt n$, and partition $\Delta=(\Delta_\psi^{\mathsf T},\Delta_\lambda^{\mathsf T})^{\mathsf T}$ and $I=I(\theta_0)$ accordingly. For fixed $(a,b)$ the local log-likelihood gain is $Q(a,b)+o_p(1)$, where

\[
Q(a,b)=a^{\mathsf T}\Delta_\psi+b^{\mathsf T}\Delta_\lambda-\tfrac12\!\left(a^{\mathsf T}I_{11}a+2a^{\mathsf T}I_{12}b+b^{\mathsf T}I_{22}b\right).
\]

For fixed $a$, differentiating with respect to $b$ gives the maximizer

\[
\widehat b(a)=I_{22}^{-1}(\Delta_\lambda-I_{21}a).
\]

Substitution gives the profile quadratic

\[
Q_{\mathrm{prof}}(a)=\tfrac12\Delta_\lambda^{\mathsf T}I_{22}^{-1}\Delta_\lambda+a^{\mathsf T}D-\tfrac12a^{\mathsf T}I_{\psi\mid\lambda}a,
\]

\[
D=\Delta_\psi-I_{12}I_{22}^{-1}\Delta_\lambda,\qquad I_{\psi\mid\lambda}=I_{11}-I_{12}I_{22}^{-1}I_{21}.
\]

The null fixes $a=0$, while the unrestricted maximum occurs at $\widehat a=I_{\psi\mid\lambda}^{-1}D$. Twice the profile gain is therefore

\[
2\{Q_{\mathrm{prof}}(\widehat a)-Q_{\mathrm{prof}}(0)\}=D^{\mathsf T}I_{\psi\mid\lambda}^{-1}D.
\]

Under the null, $\Delta$ has limit $N(0,I)$ and $D$ has limit $N(0,I_{\psi\mid\lambda})$. Whitening gives $I_{\psi\mid\lambda}^{-1/2}D\xrightarrow{d}N(0,I_q)$, so the squared norm tends to $\chi_q^2$. Only the $q$ directions that can leave the null remain after profiling.

The same calculation explains the efficient score. Under the null, the fitted nuisance displacement is $\widehat b_0=I_{22}^{-1}\Delta_\lambda$. At $(0,\widehat b_0)$ the nuisance score vanishes and the score for $a$ is

\[
\left.\nabla_aQ(a,b)\right|_{(0,\widehat b_0)}=\Delta_\psi-I_{12}I_{22}^{-1}\Delta_\lambda=D.
\]

The original constrained score has first-order covariance $nI_{\psi\mid\lambda}$, so its statistic is $D^{\mathsf T}I_{\psi\mid\lambda}^{-1}D+o_p(1)$. The unrestricted MLE satisfies

\[
\sqrt n(\widehat\psi-\psi_0)=\widehat a+o_p(1)=I_{\psi\mid\lambda}^{-1}D+o_p(1).
\]

Standardizing by the asymptotic covariance $I_{\psi\mid\lambda}^{-1}$ gives the same quadratic form plus $o_p(1)$ for Wald. Thus all three tests share the same first-order quadratic form under the null.

### A.3 Local Alternatives and Noncentral Chi-Square Power

For local displacement $(a,b)=(h_\psi,h_\lambda)$, Le Cam's third lemma gives $\Delta\sim N(Ih,I)$ in the Gaussian limit experiment. Applying the nuisance adjustment gives

\[
D=\Delta_\psi-I_{12}I_{22}^{-1}\Delta_\lambda\sim N(I_{\psi\mid\lambda}h_\psi,I_{\psi\mid\lambda}).
\]

The contribution of $h_\lambda$ cancels from the mean. The whitened vector has identity covariance and mean $I_{\psi\mid\lambda}^{1/2}h_\psi$. Its squared norm in the limit has distribution

\[
\chi_q^2(\nu),\qquad \nu=h_\psi^{\mathsf T}I_{\psi\mid\lambda}h_\psi.
\]

If $h_\psi=0$, the shift stays in the null to first order; thus $\nu=0$ and limiting power equals size. For a point null take $q=k$, $D=\Delta$, and $I_{\psi\mid\lambda}=I$, giving $\nu=h^{\mathsf T}Ih$. At asymptotic level $\alpha$ the rejection threshold is the $1-\alpha$ central chi-square quantile, so

\[
\Pr\{\chi_q^2(\nu)>\chi_{q,1-\alpha}^2\}=1-F_{\chi_q^2(\nu)}\!\left(\chi_{q,1-\alpha}^2\right).
\]

The three statistics share the same leading quadratic form and hence the same local asymptotic power. Higher-order differences may still matter in finite samples.
