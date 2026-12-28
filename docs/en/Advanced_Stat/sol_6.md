---
tags:
  - Advanced Mathematical Statistics
  - Censored Data
  - Kaplan–Meier
  - Monotone Likelihood Ratio
  - UMP Tests
  - Homework
---

# Advanced Mathematical Statistics: Homework 6

## Problem 1: MLE for competing exponential lifetimes

**Problem.** Let independent $Y_i\sim\operatorname{Exp}(\lambda)$ and $Z_i\sim\operatorname{Exp}(\mu)$ be competing lifetimes, with iid pairs. Only $X_i=\min(Y_i,Z_i)$ and $\Delta_i=\mathbf1\{X_i=Y_i\}$ are observed. Find the two rate MLEs.

??? success "Solution (click to expand)"

    For $x>0$, independence gives

    \[
    f_{X,\Delta}(x,1)=\lambda e^{-(\lambda+\mu)x},\qquad f_{X,\Delta}(x,0)=\mu e^{-(\lambda+\mu)x}.
    \]

    Let $D=\sum_i\Delta_i$ and $T=\sum_iX_i$. The log likelihood $D\log\lambda+(n-D)\log\mu-(\lambda+\mu)T$ is concave. Setting its two derivatives to zero gives

    \[
    \boxed{\widehat\lambda=D/T,\qquad \widehat\mu=(n-D)/T}.
    \]

    If either event count is zero, the corresponding value is a boundary solution. With strictly positive rates, the supremum is approached as that coordinate tends to zero.

## Problem 2: The one-sided UMP test for logistic location

**Problem.** Let $f(x\mid\theta)=e^{x-\theta}/(1+e^{x-\theta})^2$ for $x,\theta\in\mathbb R$. (a) Prove MLR. (b) Find the most powerful size-$\alpha$ test of $H_0:\theta=0$ against $H_1:\theta=1$. (c) Prove it is UMP for $H_0:\theta\le0$ against $H_1:\theta>0$.

??? success "Solution (click to expand)"

    **(a)** For $\theta_2>\theta_1$,

    \[
    R(x)=e^{\theta_1-\theta_2}\left(\frac{1+e^{x-\theta_1}}{1+e^{x-\theta_2}}\right)^2,\qquad \frac{d}{dx}\log R(x)=\frac2{1+e^{\theta_1-x}}-\frac2{1+e^{\theta_2-x}}>0.
    \]

    **(b)** The Neyman–Pearson lemma gives a right-tail rejection region. Solving $P_0(X>c)=(1+e^c)^{-1}=\alpha$ yields

    \[
    \boxed{\varphi^*(x)=\mathbf1\{x>c\},\qquad c=\log((1-\alpha)/\alpha)}.
    \]

    **(c)** Power $\beta(\theta)=(1+e^{c-\theta})^{-1}$ increases, so the maximal null rejection probability is attained at the boundary and equals $\alpha$. The Neyman–Pearson lemma gives the same region against each fixed positive alternative; any composite level-$\alpha$ competitor is constrained at the boundary as well. Hence the test is UMP.

## Problem 3: Kaplan–Meier as a product-limit MLE

**Problem.** Let $t_1<\cdots<t_n$ be the ordered observation times, with uncensoring indicators $\delta_i$, and assign masses $p_1,\ldots,p_{n+1}$ to these points and the tail point. Let $q_i=p_i/\sum_{j=i}^{n+1}p_j$. Factor the censored likelihood in terms of $q_i$ and derive Kaplan–Meier.

??? success "Solution (click to expand)"

    An uncensored datum contributes $p_i$, and a right-censored one contributes $\sum_{j>i}p_j$. Set $s_i=\sum_{j\ge i}p_j$; then $s_1=1$, $s_{i+1}=s_i(1-q_i)$, and $p_i=q_i\prod_{j<i}(1-q_j)$. Hence

    \[
    L=\prod_{i=1}^n p_i^{\delta_i}s_{i+1}^{1-\delta_i}=\prod_{i=1}^n q_i^{\delta_i}(1-q_i)^{n-i+1-\delta_i}.
    \]

    Maximize each factor separately: choose zero at a censoring time, and maximize $q_i(1-q_i)^{n-i}$ at an event time, including the boundary case at the final time. Thus

    \[
    \widehat q_i=\frac{\delta_i}{n-i+1},\qquad \boxed{\widehat S(t)=\prod_{t_i\le t}\left(1-\frac{\delta_i}{n-i+1}\right)}.
    \]

## Problem 4: One-sided UMP tests for the Beta family

**Problem.** Let $f(x\mid\theta)=\theta x^{\theta-1}$ for $0<x<1$, $\theta>0$. (a) Find the most powerful test of $H_0:\theta=1$ against $H_1:\theta=2$. (b) Find the UMP test of $H_0:\theta\le1$ against $H_1:\theta>1$. Both should have size $\alpha$.

??? success "Solution (click to expand)"

    **(a)** The ratio $2x$ increases; under $\theta=1$, $X$ is uniform, so set $1-c=\alpha$.

    \[
    \boxed{\varphi^*(x)=\mathbf1\{x>1-\alpha\}}.
    \]

    **(b)** For $\theta_2>\theta_1$, the ratio $(\theta_2/\theta_1)x^{\theta_2-\theta_1}$ increases, so Karlin–Rubin gives the same test. Its power $1-(1-\alpha)^\theta$ increases in $\theta$, so the size is the boundary power $\alpha$.

## Problem 5: Poisson UMP test and sample size

**Problem.** Let $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Poisson}(\lambda)$. (a) Find the UMP test of $H_0:\lambda\le\lambda_0$ versus $H_1:\lambda>\lambda_0$. (b) When $\lambda_0=1$, use the CLT to choose a sample size and cutoff for size approximately $0.05$ and power approximately $0.90$ at $\lambda=2$.

??? success "Solution (click to expand)"

    **(a)** $T=\sum_iX_i\sim\operatorname{Poisson}(n\lambda)$. For $\lambda_2>\lambda_1>0$, the likelihood ratio $e^{-n(\lambda_2-\lambda_1)}(\lambda_2/\lambda_1)^T$ increases. By Karlin–Rubin, reject for $T>c$, accept for $T<c$, and reject with probability $\gamma$ at $T=c$, where

    \[
    P_{\lambda_0}(T>c)\le\alpha\le P_{\lambda_0}(T\ge c),\qquad \gamma=\frac{\alpha-P_{\lambda_0}(T>c)}{P_{\lambda_0}(T=c)}.
    \]

    Power is nondecreasing, so size is attained at the boundary.

    **(b)** Under the normal approximation, choose a continuous cutoff $k$ satisfying

    \[
    k=n+z_{0.95}\sqrt n=2n-z_{0.90}\sqrt{2n},\qquad \sqrt n=z_{0.95}+\sqrt2\,z_{0.90}.
    \]

    This gives $n\approx11.95$ and $k\approx17.64$, so take $n=12$ and reject for $T\ge18$. The continuity-corrected normal size and power are approximately $0.056$ and $0.908$; direct Poisson tails give $0.0630$ and $0.9129$. For size exactly $0.05$, randomize at $T=18$ as in (a), rather than treating the approximation as exact.

## Problem 6: Nonexistence of a one-sided UMP test for Cauchy location

**Problem.** For one observation from $p_\theta(x)=[\pi\{1+(x-\theta)^2\}]^{-1}$, (i) show there is no UMP level-$\alpha$ test for $H_0:\theta=0$ versus $H_1:\theta>0$ and (ii) describe the most powerful region for simple hypotheses with $\theta_1>\theta_0$ as $\alpha$ varies. Assume $0<\alpha<1$.

??? success "Solution (click to expand)"

    **(i)** For each fixed $\theta>0$, every level set of the likelihood ratio $(1+x^2)/(1+(x-\theta)^2)$ contains at most two points. Thus the Neyman–Pearson test is unique up to null sets, and rejects when

    \[
    (1-k)x^2+2k\theta x+1-k(1+\theta^2)>0,
    \]

    where $k>0$ gives exact size $\alpha$. For $k=1$, this is the half-line $(\theta/2,\infty)$. Otherwise the nontrivial size forces distinct real roots $a<b$; reject between them when $k>1$ and outside them when $k<1$. Vieta's formulas give

    \[
    a+b=\frac{2k\theta}{k-1},\qquad ab=1+\frac{k\theta^2}{k-1},\qquad \theta=\frac{2(ab-1)}{a+b}.
    \]

    In every shape the rejection region determines $\theta$ uniquely. The null density is positive everywhere, so the optimal regions for distinct alternatives cannot agree up to null sets. There is no UMP test.

    **(ii)** Put $y=x-\theta_0$ and $d=\theta_1-\theta_0>0$. Replace $\theta,x$ in (i) by $d,y$. At $k=1$ the rule rejects for $y>d/2$, with null probability

    \[
    \alpha_*(d)=\frac12-\frac1\pi\arctan(d/2).
    \]

    For $\alpha<\alpha_*(d)$, $k>1$ gives a bounded interval; equality gives a right half-line starting at the midpoint of the two locations; and $\alpha>\alpha_*(d)$ gives $k<1$ and two exterior tails. Shift the critical roots by $\theta_0$ in the original coordinates.
