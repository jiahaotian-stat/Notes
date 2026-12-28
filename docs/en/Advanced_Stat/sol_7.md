---
tags:
  - Advanced Mathematical Statistics
  - UMPU Tests
  - Conditional Tests
  - Normal Linear Models
  - Homework
---

# Advanced Mathematical Statistics: Homework 7

## Problem 1: Two-sided normal test with unknown variance

**Problem.** Let $X_i\overset{\mathrm{iid}}{\sim}N(\theta,\sigma^2)$ with both parameters unknown. For $H_0:\theta=\theta_0$ versus $H_1:\theta\ne\theta_0$, show the usual two-sided $t$ test has size $\alpha$ and derive it as an LRT.

??? success "Solution (click to expand)"

    Let $S^2=(n-1)^{-1}\sum_i(X_i-\bar X)^2$. Independence of the normal sample mean and variance gives

    \[
    T=\frac{\sqrt n(\bar X-\theta_0)}{S}\sim t_{n-1}\quad(H_0).
    \]

    Thus $P_{\theta_0,\sigma^2}(\lvert T\rvert>t_{n-1,1-\alpha/2})=\alpha$ for every $\sigma^2>0$. For the LRT, unrestricted maximization gives $\widehat\theta=\bar X$ and $\widehat\sigma^2=(n-1)S^2/n$; under the null,

    \[
    \widehat\sigma_0^2=\frac1n\sum_i(X_i-\theta_0)^2=\frac{(n-1)S^2+n(\bar X-\theta_0)^2}{n}.
    \]

    At the corresponding variance maximizers the exponential terms agree, so the likelihood ratio is

    \[
    \Lambda=\left(\frac{\widehat\sigma^2}{\widehat\sigma_0^2}\right)^{n/2}=\left(1+\frac{T^2}{n-1}\right)^{-n/2}.
    \]

    It decreases in $T^2$, so the size-$\alpha$ LRT is $\varphi^*=\mathbf1\{\lvert T\rvert>t_{n-1,1-\alpha/2}\}$.

## Problem 2: Power of a general linear-model F test

**Problem.** Let $Y\sim N_n(X\beta,\sigma^2 I_n)$, where $X$ is $n\times p$ of full column rank, $p<n$, and $C$ is $q\times p$ of rank $q$. Test $C\beta=d$. Write $\widehat\beta=(X^{\mathsf T}X)^{-1}X^{\mathsf T}Y$, $\mathrm{RSS}=\lVert Y-X\widehat\beta\rVert^2$, $A=C(X^{\mathsf T}X)^{-1}C^{\mathsf T}$, and define

\[
Q=\frac{(C\widehat\beta-d)^{\mathsf T}A^{-1}(C\widehat\beta-d)}{\sigma^2},\qquad V=\frac{\mathrm{RSS}}{\sigma^2},\qquad F=\frac{Q/q}{V/(n-p)}.
\]

(i) Find the law and noncentrality parameter of $Q$. (ii) Prove $Q,V$ independent and determine the law of $F$. (iii) Give the exact power.

??? success "Solution (click to expand)"

    **(i)** The matrix $A$ is positive definite, and $Z=A^{-1/2}(C\widehat\beta-d)/\sigma$ is normal with covariance $I_q$ and mean $A^{-1/2}(C\beta-d)/\sigma$. Thus

    \[
    Q=Z^{\mathsf T}Z\sim\chi_q^2(\lambda),\qquad \lambda=\frac{(C\beta-d)^{\mathsf T}A^{-1}(C\beta-d)}{\sigma^2}.
    \]

    **(ii)** Let $H=X(X^{\mathsf T}X)^{-1}X^{\mathsf T}$ and $M=I_n-H$. The residual $e=MY$ and $\widehat\beta$ are jointly normal with $\operatorname{Cov}(\widehat\beta,e)=\sigma^2(X^{\mathsf T}X)^{-1}X^{\mathsf T}M=0$. Thus they are independent, as are $Q,V$. The matrix $M$ is an orthogonal projector of rank $n-p$ with $MX=0$, so

    \[
    V\sim\chi^2_{n-p},\qquad F\sim F_{q,n-p}(\lambda).
    \]

    **(iii)** Write $f_\alpha$ for the $1-\alpha$ quantile of the central $F_{q,n-p}$ and $G_{q,n-p,\lambda}$ for the noncentral CDF. The exact power is

    \[
    \boxed{\pi(\beta,\sigma^2)=1-G_{q,n-p,\lambda}(f_\alpha)}.
    \]

    At $C\beta=d$, $\lambda=0$ and the power equals $\alpha$.

## Problem 3: A two-sided UMPU test for geometric observations

**Problem.** Let $P_p(X_i=k)=p(1-p)^k$ for $k=0,1,\ldots$, $0<p<1$, with iid observations. For $H_0:p=p_0$ versus $H_1:p\ne p_0$, (i) give the negative binomial and exponential-family forms for $S=\sum_i X_i$ and (ii) describe the UMPU region and the exact size and zero-derivative conditions.

??? success "Solution (click to expand)"

    **(i)** The single-observation generating function is $p/[1-(1-p)z]$. Raise it to the $n$th power and expand to obtain

    \[
    P_p(S=s)=\binom{s+n-1}{s}p^n(1-p)^s,\qquad s=0,1,\ldots.
    \]

    \[
    \eta=\log(1-p)<0,\qquad f_\eta(s)=\binom{s+n-1}{s}\exp\{\eta s-A(\eta)\},\qquad A(\eta)=-n\log(1-e^\eta).
    \]

    **(ii)** Reject for $s<c_L$ or $s>c_U$, reject at the endpoints with probabilities $\gamma_L,\gamma_U$, and accept between them. Count a coincident endpoint only once. Write $h_0=f_{\eta_0}$ and $\eta_0=\log(1-p_0)$. The exact equations are

    \[
    \sum_{s<c_L\text{ or }s>c_U}h_0(s)+\gamma_L h_0(c_L)+\gamma_U h_0(c_U)=\alpha,
    \]

    \[
    \sum_{s<c_L\text{ or }s>c_U}s h_0(s)+\gamma_L c_L h_0(c_L)+\gamma_U c_U h_0(c_U)=\alpha\frac{n(1-p_0)}{p_0}.
    \]

    Since $\beta'(\eta)=E_\eta[(S-A'(\eta))\varphi(S)]$ and $A'(\eta_0)=n(1-p_0)/p_0$, the second equation together with the first is equivalent to a zero derivative at the null. The two-tail form together with both constraints allows application of the point-null UMPU theorem.

## Problem 4: Two-binomial conditional UMPU test

**Problem.** Let $X\sim\operatorname{Bin}(m,p_1)$ and $Y\sim\operatorname{Bin}(n,p_2)$ be independent. For $H_0:p_1=p_2$ versus $H_1:p_1\ne p_2$, show how conditioning on $X+Y$ yields a UMPU test.

??? success "Solution (click to expand)"

    Use natural parameters $\theta_i=\log(p_i/(1-p_i))$, $\psi=\theta_1-\theta_2$, $\nu=\theta_2$, and $T=X+Y$. The joint mass has parameter factor $\exp\{\psi x+\nu(x+y)-A(\psi+\nu,\nu)\}$, where

    \[
    A(\theta_1,\theta_2)=m\log(1+e^{\theta_1})+n\log(1+e^{\theta_2}).
    \]

    Conditioning on $T=t$ eliminates $\nu$, giving the conditional and null laws

    \[
    P_\psi(X=x\mid T=t)=\frac{\binom mx\binom n{t-x}e^{\psi x}}{\sum_{j=a_t}^{b_t}\binom mj\binom n{t-j}e^{\psi j}},\qquad h_t(x)=\frac{\binom mx\binom n{t-x}}{\binom{m+n}t},
    \]

    where $a_t=\max(0,t-n)$ and $b_t=\min(m,t)$. The hypergeometric null mean is $mt/(m+n)$. In each nondegenerate conditional family, reject in two tails with possible boundary randomization, choosing

    \[
    \sum_{x=a_t}^{b_t}\varphi_t(x)h_t(x)=\alpha,\qquad \sum_{x=a_t}^{b_t}\left(x-\frac{mt}{m+n}\right)\varphi_t(x)h_t(x)=0.
    \]

    Randomize only once if cutoffs coincide; on a degenerate conditional distribution set $\varphi_t=\alpha$. Under the null $T\sim\operatorname{Bin}(m+n,p)$ is complete sufficient. Together with boundary similarity and the zero derivative, completeness forces every unbiased level-$\alpha$ competitor to satisfy the same conditional equations. The conditional UMPU theorem therefore yields $\varphi^*(x,y)=\varphi_{x+y}(x)$; integration gives unconditional size and the power comparison.

## Problem 5: Exact UMPU equations for a variance ratio

**Problem.** Two independent samples of sizes $m,n$ come from $N(\mu_1,\sigma_1^2)$ and $N(\mu_2,\sigma_2^2)$ with unknown means. Test $\sigma_2^2/\sigma_1^2=\Delta_0$ against a two-sided alternative, with $F=(S_Y^2/\Delta_0)/S_X^2$. Give the exact UMPU cutoff equations and compare with equal tails.

??? success "Solution (click to expand)"

    Let $\nu_1=m-1$, $\nu_2=n-1$, and $\theta=\sigma_2^2/(\Delta_0\sigma_1^2)$. The independent chi-squares $\nu_1S_X^2/\sigma_1^2\sim\chi_{\nu_1}^2$ and $\nu_2S_Y^2/\sigma_2^2\sim\chi_{\nu_2}^2$ give $F/\theta\sim F_{\nu_2,\nu_1}$.

    Set $U=\nu_1S_X^2$, $V=\nu_2 S_Y^2/\Delta_0$, and $R=U+V$. Conditional on both sample means and $R=r$, the density of $V$ on $0<v<r$ is proportional to

    \[
    v^{\nu_2/2-1}(r-v)^{\nu_1/2-1}\exp\!\left\{\left(\frac1{2\sigma_1^2}-\frac{\Delta_0}{2\sigma_2^2}\right)v\right\}.
    \]

    Under the null, $(\bar X,\bar Y,R)$ is complete sufficient for the nuisance subfamily: it corresponds bijectively to the two sample sums and the combined sum of squares weighted by $\Delta_0$, which form a natural statistic with open natural parameter space. Let $B=V/R$. Its null conditional law is $\operatorname{Beta}(\nu_2/2,\nu_1/2)$, independent of $r$. The conditional size and moment constraints in $V$ thus reduce to fixed equations in $B$.

    Since $F=(\nu_1/\nu_2)B/(1-B)$ is strictly increasing, the conditional UMPU rule has fixed two-tail cutoffs $c_L,c_U$, with no randomization needed. For the CDF and density $G,g$ of $F_{\nu_2,\nu_1}$,

    \[
    \beta(\theta)=G(c_L/\theta)+1-G(c_U/\theta),\qquad \beta'(\theta)=-\frac{c_L}{\theta^2}g(c_L/\theta)+\frac{c_U}{\theta^2}g(c_U/\theta).
    \]

    The requirements $\beta(1)=\alpha$ and $\beta'(1)=0$ give

    \[
    \boxed{G(c_L)+1-G(c_U)=\alpha,\qquad c_Lg(c_L)=c_Ug(c_U)}.
    \]

    At $\theta=1$, the score of the marginal scale model for $F$ is $(\nu_1+\nu_2)B/2-\nu_2/2$, so the zero derivative is equivalent to the Beta moment constraint. Equal-tail points $G^{-1}(\alpha/2)$ and $G^{-1}(1-\alpha/2)$ generally satisfy only the first equation. If $m=n$, reciprocal symmetry ensures both equations hold.
