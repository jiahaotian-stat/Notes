---
tags:
  - Advanced Mathematical Statistics
  - Bayes Estimation
  - Minimaxity
  - Consistency
  - Delta Method
  - Homework
---

# Advanced Mathematical Statistics: Homework 4

## Problem 1: Midrange and minimaxity in a uniform location model

**Problem.** Let $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Unif}(\theta-1/2,\theta+1/2)$, $\theta\in\mathbb R$, $n\ge2$, and consider $M=(X_{(1)}+X_{(n)})/2$ under squared-error loss. (i) Find the formal posterior under a flat prior and show its mean is $M$. (ii) Find the risk of $M$. (iii) Show that the Bayes risk under $\pi_m=\operatorname{Unif}[-m,m]$ tends to this constant and deduce minimaxity.

??? success "Solution (click to expand)"

    **(i) Formal posterior.** The likelihood is the indicator of the interval below, so for a nonempty interval the flat prior $\pi(\theta)\propto1$ gives a uniform posterior whose mean is the midrange.

    \[
    \theta\mid X\sim\operatorname{Unif}\bigl(X_{(n)}-1/2,\ X_{(1)}+1/2\bigr),\qquad E[\theta\mid X]=M.
    \]

    **(ii) Risk.** Write $X_i=\theta-1/2+U_i$ with iid standard uniforms $U_i$. By symmetry, $M-\theta=(U_{(1)}+U_{(n)}-1)/2$ has zero mean. The uniform order statistics give

    \[
    \operatorname{Var}(U_{(1)})=\operatorname{Var}(U_{(n)})=\frac{n}{(n+1)^2(n+2)},\qquad \operatorname{Cov}(U_{(1)},U_{(n)})=\frac{1}{(n+1)^2(n+2)}.
    \]

    \[
    R(\theta,M)=\frac{2n+2}{4(n+1)^2(n+2)}=\boxed{C_n=\frac1{2(n+1)(n+2)}}.
    \]

    **(iii) Minimaxity.** Intersect the posterior interval with $[-m,m]$; the Bayes estimator is

    \[
    \delta_m(X)=\frac{\max\{X_{(n)}-1/2,-m\}+\min\{X_{(1)}+1/2,m\}}2.
    \]

    When $m>1$ and $\theta\in[-m+1,m-1]$, the posterior interval is not truncated, so $\delta_m=M$ almost surely. Integrating its risk gives a lower bound, and using $M$ as a competitor gives an upper bound:

    \[
    \frac{m-1}{m}C_n\le B(\pi_m)\le C_n.
    \]

    For every estimator $\delta$, $\sup_\theta R(\theta,\delta)\ge B(\pi_m)$. Letting $m\to\infty$ gives the lower bound $C_n$, which $M$ attains, proving minimaxity.

## Problem 2: The empirical distribution with missing data

**Problem.** Let $(X_i,\delta_i)$ be iid with $X_i\sim F$, where $\delta_i=1$ indicates observation, $\pi(x)=P(\delta_i=1\mid X_i=x)$, and $\bar\pi=E\pi(X_i)\in(0,1)$. Define

\[
F_1(x)=P(X_i\le x\mid\delta_i=1),\quad K_n=\sum_i\delta_i,\quad \widehat F_n(x)=\frac{\sum_i\delta_i\mathbf 1\{X_i\le x\}}{K_n}\quad(K_n>0).
\]

(i) Characterize when $F_1=F$. (ii) Find the expectation given $K_n=k\ge1$ and prove pointwise strong consistency for $F_1$. (iii) Set the estimate to zero when $K_n=0$, compute its unconditional expectation, and discuss bias and consistency for $F$.

??? success "Solution (click to expand)"

    **(i)** By iterated expectation,

    \[
    F_1(x)=\frac{E[\mathbf1\{X_i\le x\}\pi(X_i)]}{\bar\pi}=\frac1{\bar\pi}\int_{(-\infty,x]}\pi(t)\,dF(t).
    \]

    If $\pi(X_i)=\bar\pi$ almost surely, then $F_1=F$. Conversely, equality implies that the signed measure $(\pi-\bar\pi)dF$ vanishes on all left half-lines, hence on all Borel sets, yielding $\pi=\bar\pi$ almost everywhere under $F$.

    **(ii)** Given the full indicator vector, each observed value has CDF $F_1$. Thus $E[\widehat F_n(x)\mid K_n=k]=F_1(x)$ for $K_n=k\ge1$. The strong law gives

    \[
    n^{-1}\sum_i\delta_i\mathbf1\{X_i\le x\}\xrightarrow{\mathrm{a.s.}}\bar\pi F_1(x),\qquad K_n/n\xrightarrow{\mathrm{a.s.}}\bar\pi>0.
    \]

    Taking the ratio gives almost sure convergence at each fixed $x$.

    **(iii)** Since $K_n\sim\operatorname{Bin}(n,\bar\pi)$,

    \[
    E\widehat F_n(x)=F_1(x)[1-(1-\bar\pi)^n],\qquad \operatorname{Bias}_{F(x)}=F_1(x)[1-(1-\bar\pi)^n]-F(x).
    \]

    Even under value-independent missingness, the zero-observation convention can induce finite-sample bias. If $\pi(X_i)$ is not almost surely constant, the limiting bias is nonzero and the estimator is inconsistent at points where $F_1(x)\ne F(x)$.

## Problem 3: Consistency in a linear density family

**Problem.** For density $f(x\mid\theta)=(1+\theta x)/2$ with $-1<x<1$ and $-1<\theta<1$, construct and verify a consistent estimator.

??? success "Solution (click to expand)"

    By integration and the strong law,

    \[
    E_\theta X=\frac12\int_{-1}^1 x(1+\theta x)\,dx=\frac{\theta}{3},\qquad \boxed{\widehat\theta_n=3\bar X_n\xrightarrow{\mathrm{a.s.}}\theta}.
    \]

    If estimates must stay inside the open parameter space, clip to expanding closed intervals inside it; strong consistency is unchanged.

## Problem 4: The delta method for a Beta model

**Problem.** Let $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Beta}(\theta,1)$ with $\theta>0$. Find the limit law of $\sqrt n(\widehat\theta_n-\theta)$ for $\widehat\theta_n=\bar X_n/(1-\bar X_n)$.

??? success "Solution (click to expand)"

    The density is $\theta x^{\theta-1}$, so $E_\theta[X^j]=\theta/(\theta+j)$. In particular,

    \[
    \mu=\frac{\theta}{\theta+1},\qquad \operatorname{Var}_\theta(X)=\frac{\theta}{(\theta+1)^2(\theta+2)},\qquad \sqrt n(\bar X_n-\mu)\Rightarrow N\!\left(0,\frac{\theta}{(\theta+1)^2(\theta+2)}\right).
    \]

    Set $g(x)=x/(1-x)$. Since $g(\mu)=\theta$ and $g'(\mu)=(1-\mu)^{-2}=(\theta+1)^2$, the delta method yields

    \[
    \boxed{\sqrt n(\widehat\theta_n-\theta)\Rightarrow N\!\left(0,\frac{\theta(\theta+1)^2}{\theta+2}\right)}.
    \]

