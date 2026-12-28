---
tags:
  - Advanced Mathematical Statistics
  - Maximum Likelihood
  - Fisher Information
  - Asymptotic Efficiency
  - One-Step Estimation
  - Homework
---

# Advanced Mathematical Statistics: Homework 5

## Problem 1: MOM and MLE for a uniform model

**Problem.** Let $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Unif}(0,\theta)$ with $\theta>0$. Find the MOM estimator and MLE, compute their means and variances, and compare them.

??? success "Solution (click to expand)"

    Since $E_\theta X=\theta/2$ and $\operatorname{Var}_\theta(X)=\theta^2/12$,

    \[
    \widehat\theta_{\mathrm{MOM}}=2\bar X,\qquad E_\theta\widehat\theta_{\mathrm{MOM}}=\theta,\qquad \operatorname{Var}_\theta(\widehat\theta_{\mathrm{MOM}})=\frac{\theta^2}{3n}.
    \]

    Using the closed-endpoint density version, the likelihood $\theta^{-n}\mathbf1\{\theta\ge X_{(n)}\}$ is maximized at $X_{(n)}$. The sample maximum has

    \[
    P_\theta(X_{(n)}\le x)=(x/\theta)^n,\qquad f_{X_{(n)}}(x)=nx^{n-1}/\theta^n\quad(0<x<\theta).
    \]

    \[
    E_\theta X_{(n)}^j=\frac{n\theta^j}{n+j},\qquad E_\theta\widehat\theta_{\mathrm{MLE}}=\frac{n\theta}{n+1},\qquad \operatorname{Var}_\theta(\widehat\theta_{\mathrm{MLE}})=\frac{n\theta^2}{(n+1)^2(n+2)}.
    \]

    Squared-error risk equals variance plus squared bias. Thus

    \[
    \operatorname{MSE}(\widehat\theta_{\mathrm{MLE}})=\frac{2\theta^2}{(n+1)(n+2)}\le\frac{\theta^2}{3n}=\operatorname{MSE}(\widehat\theta_{\mathrm{MOM}}).
    \]

    The inequality is equivalent to $(n-1)(n-2)\ge0$: equality holds for $n=1,2$, and the MLE is strictly better for $n\ge3$.

## Problem 2: Laplace location MLE

**Problem.** Find the MLE of $\theta$ from an iid sample with $f(x\mid\theta)=\tfrac12e^{-\lvert x-\theta\rvert}$.

??? success "Solution (click to expand)"

    The log likelihood is $-n\log 2-\sum_i\lvert X_i-\theta\rvert$. Away from the data points, the derivative of the sum of absolute deviations is $\#\{i:X_i<\theta\}-\#\{i:X_i>\theta\}$. Convexity gives the minimizing set

    \[
    \boxed{\widehat\theta_{\mathrm{MLE}}\in\begin{cases}\{X_{((n+1)/2)}\},&n\text{ odd},\\ \bigl[X_{(n/2)},X_{(n/2+1)}\bigr],&n\text{ even}.\end{cases}}
    \]

    Thus the usual sample median is always an MLE.

## Problem 3: A normal model with mean equal to variance

**Problem.** Let $X_i\overset{\mathrm{iid}}{\sim}N(\theta,\theta)$ with $\theta>0$ and $W=n^{-1}\sum_iX_i^2$. (a) Derive the MLE equation $\theta^2+\theta-W=0$ and choose the correct root. (b) Use Fisher information to find the approximate variance.

??? success "Solution (click to expand)"

    **(a)** Expand and differentiate the log likelihood:

    \[
    \ell_n(\theta)=-\tfrac n2\log(2\pi\theta)-\tfrac{nW}{2\theta}+\sum_i X_i-\tfrac{n\theta}{2},\qquad \ell_n'(\theta)=\frac{n(W-\theta-\theta^2)}{2\theta^2}.
    \]

    Almost surely $W>0$; the derivative changes from positive to negative at the positive root, and the negative root is outside the parameter space.

    \[
    \boxed{\widehat\theta=\frac{\sqrt{1+4W}-1}{2}}.
    \]

    **(b)** The second derivative for one observation is $1/(2\theta^2)-X^2/\theta^3$. Using $E_\theta X^2=\theta+\theta^2$,

    \[
    I(\theta)=-E_\theta\ell_1''(\theta)=\frac{2\theta+1}{2\theta^2},\qquad \sqrt n(\widehat\theta-\theta)\Rightarrow N\!\left(0,\frac{2\theta^2}{2\theta+1}\right).
    \]

    The usual asymptotic variance approximation is therefore $2\theta^2/[n(2\theta+1)]$.

## Problem 4: Asymptotic relative efficiency of the mean and median

**Problem.** The population has mean $\mu$, finite variance $\sigma^2$, and a density $f$ positive and continuous at its median $m$. Compare the mean and median and evaluate the comparison for common symmetric laws.

??? success "Solution (click to expand)"

    By the CLT and sample-quantile asymptotic normality,

    \[
    \sqrt n(\bar X_n-\mu)\Rightarrow N(0,\sigma^2),\qquad \sqrt n(\widetilde X_n-m)\Rightarrow N\!\left(0,\frac1{4f(m)^2}\right).
    \]

    In symmetric models both estimators target the same center, $m=\mu$. The efficiency of the median relative to the mean is the mean's asymptotic variance divided by the median's:

    \[
    \operatorname{ARE}(\widetilde X_n,\bar X_n)=4\sigma^2 f(\mu)^2=\begin{cases}2/\pi,&N(\mu,\sigma^2),\\1/3,&\operatorname{Unif}(a,b),\\2,&\operatorname{Laplace}(\mu,b).\end{cases}
    \]

    The mean is more efficient for the normal and uniform laws; the median is more efficient for the Laplace law.

## Problem 5: The Hodges estimator and nonuniform asymptotics

**Problem.** For $X_i\overset{\mathrm{iid}}{\sim}N(\theta,1)$, find the root-sample-size limits of the estimator below at $\theta=0$ and at fixed $\theta\ne0$.

\[
\widehat\theta_n^H=\begin{cases}0,&\lvert\bar X_n\rvert\le n^{-1/4},\\\bar X_n,&\lvert\bar X_n\rvert>n^{-1/4}.\end{cases}
\]

??? success "Solution (click to expand)"

    At $\theta=0$, $\sqrt n\bar X_n\sim N(0,1)$ and the threshold on that scale is $n^{1/4}\to\infty$, so the estimator equals zero with probability tending to one. At fixed $\theta\ne0$, $\bar X_n\xrightarrow{P}\theta$ and the threshold vanishes, so the estimator equals the sample mean with probability tending to one.

    \[
    \sqrt n(\widehat\theta_n^H-\theta)\Rightarrow\begin{cases}\delta_0,&\theta=0,\\N(0,1),&\theta\ne0.\end{cases}
    \]

    The pointwise limiting distribution is discontinuous at zero.

## Problem 6: One-step estimation and the Cauchy location model

**Problem.** Let $\Theta\subset\mathbb R^d$ be open and the sample iid from $P_{\theta_0}$. The log density $\ell_\theta$ is twice continuously differentiable, its Hessian is $M(X)$-Lipschitz with $E_{\theta_0}[M(X)^2]<\infty$, and the required interchange of differentiation and expectation is valid. For a $\sqrt n$-consistent pilot $\widehat\theta_n$, let $L_n=\sum_i\ell_\theta(X_i)$ and define the one-step estimator by

\[
\nabla L_n(\widehat\theta_n)+\nabla^2 L_n(\widehat\theta_n)(\delta_n-\widehat\theta_n)=0.
\]

(a) Find its limiting distribution. For the unit-scale Cauchy location family, (b) verify the pilot condition for the sample median and (c) find the one-step limit.

??? success "Solution (click to expand)"

    **(a)** Write $S_n(\theta)=n^{-1}\nabla L_n(\theta)$, $H_n(\theta)=n^{-1}\nabla^2 L_n(\theta)$, and $h_n=\widehat\theta_n-\theta_0$. Assume Fisher information $I=I(\theta_0)$ is finite and nonsingular. Taylor expansion and the law of large numbers give

    \[
    S_n(\widehat\theta_n)=S_n(\theta_0)+H_n(\theta_0)h_n+O_p(n^{-1}),\qquad H_n(\widehat\theta_n)-H_n(\theta_0)=O_p(n^{-1/2}),\qquad H_n(\widehat\theta_n)\xrightarrow{P}-I.
    \]

    Substituting into the one-step equation cancels the pilot's linear term. The score CLT and Slutsky's theorem give

    \[
    \sqrt n(\delta_n-\theta_0)=I^{-1}n^{-1/2}\nabla L_n(\theta_0)+o_p(1)\Rightarrow N_d(0,I^{-1}).
    \]

    **(b)** The Cauchy location density $p_\theta(x)=[\pi(1+(x-\theta)^2)]^{-1}$ equals $1/\pi$ at the population median $\theta_0$, so

    \[
    \sqrt n(\widehat\theta_n-\theta_0)\Rightarrow N(0,\pi^2/4),\qquad \sqrt n(\widehat\theta_n-\theta_0)=O_p(1).
    \]

    **(c)** The score is $2(x-\theta)/(1+(x-\theta)^2)$. The information integral can be evaluated with $y=\tan t$:

    \[
    I(\theta)=\frac4\pi\int_{\mathbb R}\frac{y^2}{(1+y^2)^3}\,dy=\frac4\pi\cdot\frac{\pi}{8}=\frac12.
    \]

    By (a), $\sqrt n(\delta_n-\theta_0)\Rightarrow N(0,2)$, with asymptotic variance approximation $2/n$.
