# Chapter 11: Empirical Likelihood and Nonparametric Likelihood

Course: 0611243 Advanced Mathematical Statistics. Lecturer: Hanxuan Ye.

This chapter starts with likelihood over distributions and shows how moment restrictions change the empirical distribution, reduce first-order variance, and yield a Wilks-type limit. It then derives the Kaplan–Meier estimator from a right-censored likelihood.

---

## 1. Likelihood over Distributions

Let $X_1,\ldots,X_n$ be i.i.d. from a distribution $F$ on $\mathbb R^d$. For observations $x_1,\ldots,x_n$, consider the point-mass likelihood over all distributions $G$:

\[
L(G)=\prod_{i=1}^n P_G\{x_i\}.\tag{1}
\]

A continuous true distribution assigns zero mass to each observed point, but the maximizer over all distributions is discrete.

!!! success "Theorem 1 (Unrestricted nonparametric MLE)"

    The empirical distribution $F_n$ maximizes (1). If the distinct observed values are $z_1,\ldots,z_K$ with multiplicities $n_1,\ldots,n_K$, the maximizing masses are

    \[
    P_{\widehat G}\{z_j\}=\frac{n_j}{n},\qquad j=1,\ldots,K.
    \]

??? proof "Proof (click to expand)"

    Put $p_j=P_G\{z_j\}$ and $c=\sum_jp_j\le1$. Then $L(G)=\prod_j p_j^{n_j}$. For fixed $c>0$, maximize $\sum_jn_j\log p_j$ subject to $\sum_jp_j=c$. The first-order equations and strict concavity give the unique solution $p_j=cn_j/n$. The optimized likelihood increases strictly with $c$, so $c=1$, giving exactly $F_n$. $\square$

---

## 2. Moment-Restricted Empirical Likelihood

Suppose the population moment restriction is

\[
E\{u(X)\}=0,\qquad u:\mathbb R^d\to\mathbb R^s.\tag{2}
\]

Empirical likelihood assigns weights to observation indices; weights can be summed at tied values to recover point masses. The optimization problem is

\[
\max_{p_1,\ldots,p_n}\sum_{i=1}^n\log p_i,\qquad p_i>0,\quad \sum_{i=1}^np_i=1,\quad \sum_{i=1}^np_i u(X_i)=0.\tag{3}
\]

### 2.1 Geometry of Feasibility

Strictly positive feasible weights exist if and only if

\[
0\in\operatorname{ri}\operatorname{conv}\{u(X_1),\ldots,u(X_n)\}.\tag{4}
\]

Relative interior is taken in the affine span of the sample moment vectors. Convex-hull membership alone allows zero weights: zero may lie on the relative boundary, so a finite log likelihood is not attainable. If (2) holds and $u(X)$ is nondegenerate in every direction, (4) holds with probability tending to one.

### 2.2 Lagrange Multiplier and Implied Probabilities

Write $u_i=u(X_i)$. The Lagrange first-order conditions give

\[
\widehat p_i=\frac{1}{n(1+\lambda_n^{\mathsf T}u_i)}.\tag{5}
\]

\[
0=\frac1n\sum_{i=1}^n\frac{u_i}{1+\lambda_n^{\mathsf T}u_i},\qquad 1+\lambda_n^{\mathsf T}u_i>0\quad(i=1,\ldots,n).\tag{6}
\]

With multipliers $\gamma$ and $\beta$ for the two constraints, the first-order condition is $1/p_i=\gamma+\beta^{\mathsf T}u_i$. Multiplying by $p_i$ and summing gives $\gamma=n$, so take $\lambda_n=\beta/n$. Conversely, (6) and $1/(1+x)=1-x/(1+x)$ ensure that the weights in (5) sum to one. The constrained empirical CDF is

\[
\widehat F(t)=\sum_{i=1}^n\widehat p_i\mathbf 1\{X_i\le t\}.\tag{7}
\]

For $d>1$, $X_i\le t$ is interpreted coordinatewise.

---

## 3. Order and Expansion of the Multiplier

Write $\bar u_n=n^{-1}\sum_i u_i$ and $U=E(u_i u_i^{\mathsf T})=\operatorname{Var}\{u(X)\}$.

!!! success "Theorem 2 (Multiplier expansion)"

    Assume (2), positive definite $U$, $E\|u(X)\|^{2+\eta}<\infty$ for some $\eta>0$, and (4) with probability tending to one. Then the solution of (6) satisfies

    \[
    \lambda_n=O_p(n^{-1/2}),\qquad \lambda_n=U^{-1}\bar u_n+o_p(n^{-1/2}).\tag{8}
    \]

??? proof "Proof idea (click to expand)"

    The gradient of the concave function $q_n(\lambda)=n^{-1}\sum_i\log(1+\lambda^{\mathsf T}u_i)$ is the sample average in (6). On the ellipsoid $\lambda=MU^{-1/2}a/\sqrt n$ with $\|a\|=1$,

    \[
    n\{q_n(\lambda)-q_n(0)\}=Ma^{\mathsf T}U^{-1/2}\sqrt n\,\bar u_n-\tfrac12M^2+o_p(1).
    \]

    The remainder is uniform in $a$. For a sufficiently large fixed $M$, the negative quadratic dominates with arbitrarily high probability. Concavity puts the maximizer inside the ellipsoid, giving $\lambda_n=O_p(n^{-1/2})$. Expanding (6) yields $0=\bar u_n-U\lambda_n+o_p(n^{-1/2})$. Section 8 gives the remainder details.

---

## 4. The Constrained Empirical CDF

For fixed $t$, define $W(t)=E\{u(X)\mathbf 1(X\le t)\}$. Expanding the weights in (5) and applying the law of large numbers and Theorem 2 gives

\[
\widehat F(t)-F(t)=F_n(t)-F(t)-\lambda_n^{\mathsf T}\frac1n\sum_{i=1}^n u_i\mathbf 1(X_i\le t)+o_p(n^{-1/2}).
\]

\[
\widehat F(t)-F(t)=F_n(t)-F(t)-\bar u_n^{\mathsf T}U^{-1}W(t)+o_p(n^{-1/2}).
\]

\[
\widehat F(t)-F(t)=\frac1n\sum_{i=1}^n\left\{\mathbf 1(X_i\le t)-F(t)-u_i^{\mathsf T}U^{-1}W(t)\right\}+o_p(n^{-1/2}).\tag{9}
\]

!!! success "Theorem 3 (Finite-dimensional limit)"

    For fixed $t_1,\ldots,t_m$, let $W$ be the $s\times m$ matrix with $j$th column $W(t_j)$. Then

    \[
    \sqrt n\,\bigl(\widehat F(t_j)-F(t_j)\bigr)_{j=1}^m\xrightarrow{d}N(0,\Sigma_u).
    \]

    \[
    \Sigma_u=\Sigma-W^{\mathsf T}U^{-1}W,\qquad \Sigma_{ij}=F(t_i\wedge t_j)-F(t_i)F(t_j).\tag{10}
    \]

??? proof "Proof (click to expand)"

    Apply the multivariate central limit theorem to the $m$ influence functions in (9). The covariance of two such functions is

    \[
    \operatorname{Cov}\{\mathbf 1(X\le t_i),\mathbf 1(X\le t_j)\}-W(t_i)^{\mathsf T}U^{-1}W(t_j).
    \]

    This is the corresponding entry of (10). $\square$

!!! note "Projection interpretation"

    The adjustment $u^{\mathsf T}U^{-1}W(t)$ is the linear projection of $\mathbf 1(X\le t)-F(t)$ onto the span of the known moment functions. Since $W^{\mathsf T}U^{-1}W$ is positive semidefinite, the restrictions cannot increase first-order covariance.

---

## 5. The Empirical-Likelihood Wilks Theorem

With the observation-index convention of Section 2, the unrestricted likelihood is $n^{-n}$, so the likelihood ratio under (2) is

\[
R=\prod_{i=1}^n(n\widehat p_i)=\prod_{i=1}^n(1+\lambda_n^{\mathsf T}u_i)^{-1}.\tag{11}
\]

!!! success "Theorem 4 (Wilks phenomenon)"

    Under the assumptions of Theorem 2,

    \[
    -2\log R\xrightarrow{d}\chi_s^2.\tag{12}
    \]

??? proof "Proof (click to expand)"

    The moment condition gives $\max_i\|u_i\|/\sqrt n\xrightarrow{p}0$. Together with $\lambda_n=O_p(n^{-1/2})$ this gives $\max_i|\lambda_n^{\mathsf T}u_i|\xrightarrow{p}0$. With $U_n=n^{-1}\sum_i u_i u_i^{\mathsf T}$, the uniform expansion of (11) is

    \[
    -2\log R=2n\lambda_n^{\mathsf T}\bar u_n-n\lambda_n^{\mathsf T}U_n\lambda_n+o_p(1).
    \]

    The multiplier equation gives $\bar u_n=U_n\lambda_n+o_p(n^{-1/2})$. Combining (8) and $U_n\xrightarrow{p}U$ yields

    \[
    -2\log R=n\bar u_n^{\mathsf T}U^{-1}\bar u_n+o_p(1).
    \]

    Since $\sqrt n\,\bar u_n\xrightarrow{d}N(0,U)$, the quadratic form converges to $\chi_s^2$. $\square$

For the moment functional $\theta=E\{a(X)\}\in\mathbb R^s$, define

\[
R(\theta)=\max\left\{\prod_{i=1}^n(np_i):p_i\ge 0,\ \sum_i p_i=1,\ \sum_i p_i a(X_i)=\theta\right\}.
\]

Set $R(\theta)=0$ when the constraints are infeasible. Inverting the test under the conditions of Theorem 4 gives the asymptotic $1-\alpha$ confidence region

\[
\{\theta:-2\log R(\theta)\le\chi^2_{s,1-\alpha}\}.\tag{13}
\]

Unlike a Wald ellipsoid, this region stays inside the convex hull of the observed $a(X_i)$. A one-to-one reparameterization simply maps the same confidence region into the new coordinates.

---

## 6. Estimating Equations and Overidentification

Suppose the true parameter $\theta_0$ satisfies

\[
E\{m(X,\theta_0)\}=0,\qquad m(X,\theta)\in\mathbb R^{p+q},\quad \theta\in\mathbb R^p.\tag{14}
\]

For fixed $\theta$, define the following empirical likelihood ratio and let $\widetilde\theta$ be a maximizer.

\[
R(\theta)=\max\left\{\prod_{i=1}^n(np_i):p_i\ge 0,\ \sum_i p_i=1,\ \sum_i p_i m(X_i,\theta)=0\right\}.
\]

!!! success "Theorem 5 (Profile empirical likelihood)"

    Under the regularity and moment conditions for the empirical-likelihood expansion, assume local identification, twice differentiable moments with integrable envelopes, and a consistent local maximizer. Set

    \[
    G=E\!\left\{\frac{\partial m(X,\theta_0)}{\partial\theta^{\mathsf T}}\right\},\qquad \Omega=E\{m(X,\theta_0)m(X,\theta_0)^{\mathsf T}\}.
    \]

    If $G$ has full column rank $p$ and $\Omega$ is positive definite, then

    \[
    -2\log\frac{R(\theta_0)}{R(\widetilde\theta)}\xrightarrow{d}\chi_p^2,\qquad -2\log R(\widetilde\theta)\xrightarrow{d}\chi_q^2.\tag{15}
    \]

    \[
    \sqrt n(\widetilde\theta-\theta_0)\xrightarrow{d}N\!\left(0,(G^{\mathsf T}\Omega^{-1}G)^{-1}\right).\tag{16}
    \]

The first statistic gives confidence regions for the $p$-dimensional parameter; the second tests the $q$ overidentifying restrictions. The asymptotic covariance matches that of optimally weighted GMM, but empirical likelihood yields calibrated probability weights and a profile ratio without a separately chosen quadratic criterion. Section 9 gives the quadratic and projection arguments.

---

## 7. Right Censoring and Kaplan–Meier Estimation

Let $T_i$ be a failure time and $C_i$ an independent censoring time. Observe $Z_i=\min(T_i,C_i)$ and $\Delta_i=\mathbf 1\{T_i\le C_i\}$. After dropping factors involving only the censoring law, the likelihood for the failure distribution $F$ is

\[
L(F)\propto\prod_{i=1}^n\{dF(Z_i)\}^{\Delta_i}\{1-F(Z_i)\}^{1-\Delta_i}.\tag{17}
\]

Let $t_1<\cdots<t_K$ be the distinct observed failure times, $d_j$ the number of failures at $t_j$, $Y_j$ the risk-set size just before $t_j$, and $q_j=P(T=t_j\mid T\ge t_j)$ the discrete hazard increment. To maximize the nonparametric likelihood one can put jumps at the failure times and any remaining mass beyond the final observation. Here $dF(t_j)$ denotes a jump mass, not a density value. For $z$ within the observed range,

\[
dF(t_j)=q_j\prod_{\ell<j}(1-q_\ell),\qquad 1-F(z)=\prod_{t_\ell\le z}(1-q_\ell).
\]

The first expression below is the likelihood contribution for a failure at $t_j$; the second is the contribution for censoring at $Z_i$.

\[
L_i=q_j\prod_{\ell<j}(1-q_\ell)\qquad(\Delta_i=1,\ Z_i=t_j).
\]

\[
L_i=\prod_{t_\ell\le Z_i}(1-q_\ell)\qquad(\Delta_i=0).
\]

Multiply the individual contributions and collect terms at each failure time: $d_j$ subjects contribute $q_j$ and the remaining $Y_j-d_j$ at risk contribute $1-q_j$. Hence

\[
L(F)\propto\prod_{j=1}^K q_j^{d_j}(1-q_j)^{Y_j-d_j}.
\]

Separate maximization gives $\widehat q_j=d_j/Y_j$, yielding the Kaplan–Meier product-limit estimator:

\[
\widehat S(t)=\prod_{t_j\le t}\left(1-\frac{d_j}{Y_j}\right),\qquad \widehat F(t)=1-\widehat S(t).\tag{18}
\]

The formula handles ties. When failures and censorings have the same recorded time, failures are conventionally processed first, so subjects censored at that time still count in that risk set.

!!! note "The tail beyond the final observation"

    If the final observation is censored and the survival curve remains positive, the finite-time likelihood does not identify how the remaining mass is distributed beyond that observation. One can place it at $+\infty$, giving a potentially defective Kaplan–Meier CDF on the finite real line.

---

## 8. Remainder Details for the Multiplier Expansion

Finite $(2+\eta)$ moments, the union bound, and the law of large numbers give

\[
\max_{1\le i\le n}\frac{\|u_i\|}{\sqrt n}\xrightarrow{p}0,\qquad U_n=\frac1n\sum_{i=1}^n u_i u_i^{\mathsf T}\xrightarrow{p}U.\tag{19}
\]

Write $\lambda=MU^{-1/2}a/\sqrt n$ with $\|a\|=1$. On this ellipsoid, the largest absolute $x_i=\lambda^{\mathsf T}u_i$ is uniformly $o_p(1)$ and $\sum_i x_i^2=n\lambda^{\mathsf T}U_n\lambda$ is uniformly $O_p(1)$. The summed log remainder is thus bounded by a constant times $\max_i|x_i|\sum_i x_i^2$, which is $o_p(1)$. Consequently,

\[
n\{q_n(\lambda)-q_n(0)\}=n\lambda^{\mathsf T}\bar u_n-\tfrac n2\lambda^{\mathsf T}U_n\lambda+o_p(1).
\]

\[
n\{q_n(\lambda)-q_n(0)\}=Ma^{\mathsf T}U^{-1/2}\sqrt n\,\bar u_n-\tfrac12M^2+o_p(1).\tag{20}
\]

Since $U^{-1/2}\sqrt n\,\bar u_n=O_p(1)$, for any $\varepsilon>0$ a sufficiently large fixed $M$ makes the expression negative over the whole ellipsoid with probability at least $1-\varepsilon$ for large $n$. By (19), $U_n$ is positive definite with probability tending to one, making $q_n$ strictly concave near zero. Since $q_n(0)=0$, the maximizer is inside the ellipsoid and $\lambda_n=O_p(n^{-1/2})$.

Next use the identity

\[
\frac{u_i}{1+\lambda_n^{\mathsf T}u_i}=u_i-u_i u_i^{\mathsf T}\lambda_n+u_i\frac{(\lambda_n^{\mathsf T}u_i)^2}{1+\lambda_n^{\mathsf T}u_i}.
\]

Write $x_i=\lambda_n^{\mathsf T}u_i$. The average norm of the final term is bounded by $\max_i|x_i|/(1-\max_i|x_i|)$ times $\|\lambda_n\|\,n^{-1}\sum_i\|u_i\|^2$, so it is $o_p(n^{-1/2})$. Averaging the identity and using (6) gives

\[
0=\bar u_n-U_n\lambda_n+o_p(n^{-1/2}).
\]

Now $U_n\xrightarrow{p}U$ and Slutsky's theorem give (8).

---

## 9. Supplement: Quadratic Expansion and Overidentification

Let $r=p+q$ and $\bar m_n(\theta)=n^{-1}\sum_i m(X_i,\theta)$. Under the conditions of Section 6, a Taylor expansion at $\theta=\theta_0+a/\sqrt n$ gives the following, uniformly for bounded $a$:

\[
\sqrt n\,\bar m_n(\theta)=\sqrt n\,\bar m_n(\theta_0)+Ga+o_p(1).
\]

On the same local sets, apply the multiplier and log-likelihood expansions of Sections 3 and 5 to $m(X_i,\theta)$:

\[
\lambda(\theta)=\Omega^{-1}\bar m_n(\theta)+o_p(n^{-1/2}).
\]

\[
-2\log R(\theta)=2n\lambda(\theta)^{\mathsf T}\bar m_n(\theta)-n\lambda(\theta)^{\mathsf T}\Omega\lambda(\theta)+o_p(1).
\]

\[
-2\log R(\theta)=n\bar m_n(\theta)^{\mathsf T}\Omega^{-1}\bar m_n(\theta)+o_p(1).
\]

Define $Z_n$ and $A$. The local objective becomes a least-squares quadratic:

\[
Z_n=\Omega^{-1/2}\sqrt n\,\bar m_n(\theta_0)\xrightarrow{d}N(0,I_r),\qquad A=\Omega^{-1/2}G.
\]

\[
-2\log R(\theta_0+a/\sqrt n)=\|Z_n+Aa\|^2+o_p(1).
\]

The matrix $A$ has full column rank. For the consistent solution localized to the root-$n$ scale, minimizing the leading quadratic gives

\[
\sqrt n(\widetilde\theta-\theta_0)=-(A^{\mathsf T}A)^{-1}A^{\mathsf T}Z_n+o_p(1).
\]

\[
\sqrt n(\widetilde\theta-\theta_0)=-(G^{\mathsf T}\Omega^{-1}G)^{-1}G^{\mathsf T}\Omega^{-1}\sqrt n\,\bar m_n(\theta_0)+o_p(1).
\]

The standard normal limit of $Z_n$ gives covariance $(G^{\mathsf T}\Omega^{-1}G)^{-1}$, as in (16). For the testing limits, define the projection

\[
P_A=A(A^{\mathsf T}A)^{-1}A^{\mathsf T},\qquad \operatorname{rank}(P_A)=p,\quad \operatorname{rank}(I_r-P_A)=q.
\]

Fitting the parameter removes the $P_AZ_n$ component of the standardized sample moments but cannot remove $(I_r-P_A)Z_n$. Hence

\[
-2\log R(\theta_0)=\|Z_n\|^2+o_p(1).
\]

\[
-2\log R(\widetilde\theta)=\|(I_r-P_A)Z_n\|^2+o_p(1)\xrightarrow{d}\chi_q^2.
\]

\[
-2\log\frac{R(\theta_0)}{R(\widetilde\theta)}=\|P_AZ_n\|^2+o_p(1)\xrightarrow{d}\chi_p^2.
\]

The projections of a standard normal vector onto the two orthogonal subspaces are independent, and their squared norms have degrees of freedom equal to the respective ranks. The two statistics are therefore independent in the limit: the profile ratio tests the $p$ parameter restrictions within the moment model, while the residual statistic tests the $q$ remaining moment restrictions against the unrestricted empirical distribution. For $q=0$, the residual limit is a point mass at zero.

---

## 10. Kaplan–Meier Likelihood in Hazard Coordinates

Each subject at risk just before $t_j$ either fails at $t_j$ or survives past it. Dropping censoring factors leaves a contribution $q_j^{d_j}(1-q_j)^{Y_j-d_j}$ at that time. Thus the log-likelihood, up to a constant, is

\[
\ell(q_1,\ldots,q_K)=\sum_{j=1}^K\{d_j\log q_j+(Y_j-d_j)\log(1-q_j)\}.
\]

The terms can be maximized separately. For $0<d_j<Y_j$, the first-order condition yields

\[
\frac{\partial\ell}{\partial q_j}=\frac{d_j}{q_j}-\frac{Y_j-d_j}{1-q_j}=0\qquad\Longrightarrow\qquad \widehat q_j=\frac{d_j}{Y_j}.
\]

The formula also covers the boundaries: take 0 when $d_j=0$ and 1 when $d_j=Y_j$. Multiplying the conditional survival probabilities $1-\widehat q_j$ through time $t$ gives (18).
