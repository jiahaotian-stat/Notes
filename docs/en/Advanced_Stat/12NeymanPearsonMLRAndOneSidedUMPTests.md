# Chapter 12: Neyman–Pearson, Monotone Likelihood Ratios, and One-Sided UMP Tests

Course: 0611243 Advanced Mathematical Statistics. Lecturer: Hanxuan Ye.

!!! note "Terminology: Power function, type-I error probability, and size"

    For $H_0:\theta\le\theta_0$, $\beta_\phi(\theta)=P_\theta(\text{reject }H_0)$ is called the power function throughout the parameter space. When $\theta\le\theta_0$ its value is the type-I error probability at that point. The main theorem minimizes this probability pointwise inside the null, not the size: every competing test has boundary rejection probability $\alpha$. This is distinct from unbiasedness, introduced in Chapter 13.

---

## 1. Testing as a Decision Problem

Let $\mathcal P=\{P_\theta:\theta\in\Theta\}$ and consider

\[
H_0:\theta\in\Theta_0\qquad\text{versus}\qquad H_1:\theta\in\Theta_1.
\]

A test is a measurable function $\phi:\mathcal X\to[0,1]$. After observing $X=x$, reject $H_0$ with probability $\phi(x)$. Nonrandomized tests take only the values 0 and 1. The power function and size are

\[
\beta_\phi(\theta)=E_\theta\phi(X),\qquad \operatorname{size}(\phi)=\sup_{\theta\in\Theta_0}\beta_\phi(\theta).
\]

On $\Theta_0$, $\beta_\phi$ is the type-I error probability; on $\Theta_1$, it is the power. A test has level $\alpha$ if its size is at most $\alpha$.

!!! info "Definition (Uniformly most powerful test)"

    A level-$\alpha$ test $\phi$ is uniformly most powerful (UMP) if the following inequality holds for every other level-$\alpha$ test $\psi$. Uniformity requires the same test to be most powerful at every point in the composite alternative.

    \[
    \beta_\psi(\theta)\le\beta_\phi(\theta),\qquad \theta\in\Theta_1.
    \]

---

## 2. Neyman–Pearson Lemma: Simple versus Simple

Let $P_0,P_1$ have densities $f_0,f_1$ with respect to a common dominating measure $\mu$, and test $H_0:P=P_0$ against $H_1:P=P_1$. Use the extended likelihood ratio $L=f_1/f_0$: take $+\infty$ when $f_0=0<f_1$ and define it arbitrarily when both densities are zero.

!!! success "Theorem 1 (Neyman–Pearson lemma)"

    For every $\alpha\in[0,1]$, there is a cutoff $k\in[0,\infty]$ and a test with $E_0\phi=\alpha$. For finite $k$ its form is

    \[
    \phi(x)=\begin{cases}1,& f_1(x)>kf_0(x),\\0,& f_1(x)<kf_0(x),\end{cases}\tag{NP}
    \]

    Randomization is allowed on the equality set. Such a test is most powerful among tests with $E_0\psi\le\alpha$. Under the usual nondegeneracy conditions the converse holds; two exact-size most powerful tests can differ only on the likelihood-ratio boundary or on null sets. If that boundary has probability zero under both hypotheses, the most powerful test is essentially unique.

??? proof "Proof (click to expand)"

    For $0<\alpha<1$, choose $k$ such that $P_0(L>k)\le\alpha\le P_0(L\ge k)$. If $P_0(L=k)>0$, set

    \[
    \gamma=\frac{\alpha-P_0(L>k)}{P_0(L=k)},\qquad \phi=\mathbf 1\{L>k\}+\gamma\mathbf 1\{L=k\}.
    \]

    If the boundary has zero probability, randomization is unnecessary. The part where $f_0=0<f_1$ is rejected without a size cost. At $\alpha=0$ reject only this part, up to common null sets; at $\alpha=1$ reject everywhere.

    For any test with $E_0\psi\le\alpha$, a finite cutoff gives $(\phi-\psi)(f_1-kf_0)\ge0$ pointwise. Integrating yields

    \[
    E_1\phi-E_1\psi=\int(\phi-\psi)f_1\,\mathrm d\mu\ge k\int(\phi-\psi)f_0\,\mathrm d\mu=k(E_0\phi-E_0\psi)\ge0.
    \]

    If another most powerful test $\widetilde\phi$ also uses exact size $\alpha$, then

    \[
    0=(E_1\phi-E_1\widetilde\phi)-k(E_0\phi-E_0\widetilde\phi)=\int(\phi-\widetilde\phi)(f_1-kf_0)\,\mathrm d\mu.
    \]

    The integrand is nonnegative and strictly positive off the boundary wherever the tests differ. Thus the two tests agree almost everywhere off the boundary.

    Finally, suppose a most powerful test has power less than 1 and size less than $\alpha$. Then $A_m=\{\widetilde\phi\le1-1/m\}$ has positive $P_1$ probability for some integer $m$. Increasing rejection by a small positive constant on $A_m$ strictly improves power while keeping size at most $\alpha$, a contradiction. Thus a most powerful test whose power is below 1 must use the full size. $\square$

!!! success "Corollary 2 (Comparison with a constant test)"

    An exact level-$a$ Neyman–Pearson test has power at least $a$ under the alternative. If $0<a<1$ and $P_0\ne P_1$, its power is strictly greater than $a$.

??? proof "Proof (click to expand)"

    The constant test $\psi\equiv a$ has both size and power $a$. If equality holds, it is also most powerful. Because it lies strictly between 0 and 1 everywhere, the equality condition forces $f_1=kf_0$ almost everywhere. Integration gives $k=1$, hence $P_0=P_1$. $\square$

---

## 3. Warm-Up: A Normal Simple-versus-Simple Test

Let $X_1,\ldots,X_n$ be i.i.d. from $N(\theta,\sigma^2)$ with known $\sigma^2$. For $\theta_1>\theta_0$,

\[
\log\frac{f_{\theta_1}(X)}{f_{\theta_0}(X)}=\frac{n(\theta_1-\theta_0)}{\sigma^2}\bar X-\frac{n(\theta_1^2-\theta_0^2)}{2\sigma^2}.
\]

The ratio increases with $\bar X$. The level-$\alpha$ most powerful rejection rule and its power at any $\theta$ are

\[
\bar X>\theta_0+\frac{\sigma}{\sqrt n}z_{1-\alpha}.
\]

\[
\beta(\theta)=1-\Phi\!\left(z_{1-\alpha}-\frac{\sqrt n(\theta-\theta_0)}{\sigma}\right).
\]

The cutoff does not depend on which $\theta_1>\theta_0$ is chosen. This is how a test most powerful for a single alternative can also be uniformly most powerful over all right-sided alternatives.

---

## 4. Monotone Likelihood Ratios

!!! info "Definition 4.1 (Monotone likelihood ratio, MLR)"

    The family $\{f_\theta:\theta\in\Theta\subseteq\mathbb R\}$ has MLR in a real-valued statistic $T$ if for every $\theta_b>\theta_a$ there is a nondecreasing $g_{a,b}$ such that the following holds on the relevant support, using the extended likelihood ratio when needed. Also assume distinct parameters index distinct distributions.

    \[
    \frac{f_{\theta_b}(x)}{f_{\theta_a}(x)}=g_{a,b}\{T(x)\}.
    \]

Thus larger $T$ is stronger evidence for larger $\theta$. In a one-parameter exponential family $f_\theta(x)=C(\theta)\exp\{Q(\theta)T(x)\}h(x)$ with strictly increasing $Q$,

\[
\frac{f_{\theta_b}(x)}{f_{\theta_a}(x)}=\frac{C(\theta_b)}{C(\theta_a)}\exp\!\left([Q(\theta_b)-Q(\theta_a)]T(x)\right),
\]

which is increasing in $T$.

### 4.1 How MLR Simplifies a Likelihood-Ratio Test

Fix $\theta_b>\theta_a$. Neyman–Pearson ranks observations by $L_{a,b}(x)=g_{a,b}\{T(x)\}$. If the threshold rule has rejection probability strictly between 0 and 1 under $P_{\theta_a}$, take the finite likelihood-ratio cutoff $k=g_{a,b}(c)$. The rule below rejects when $L_{a,b}>k$ and accepts when $L_{a,b}<k$, so it has Neyman–Pearson form.

\[
\phi_{c,\gamma}(x)=\mathbf 1\{T(x)>c\}+\gamma\mathbf 1\{T(x)=c\}.\tag{1}
\]

For strictly increasing $g_{a,b}$ the two threshold comparisons are equivalent. With flat portions, thresholding $T$ is still a most powerful choice, and other most powerful tests may differ on likelihood-ratio ties. This concerns the Neyman–Pearson test for a simple pair; a generalized likelihood ratio for a composite problem is a separate calculation and is not needed for the main theorem.

---

## 5. Main Theorem: Four Conclusions for One-Sided UMP Tests

Consider the right-sided test

\[
H_0:\theta\le\theta_0\qquad\text{versus}\qquad H_1:\theta>\theta_0.\tag{2}
\]

Given $\alpha\in(0,1)$, choose $c$ satisfying the first condition below. If $P_{\theta_0}(T=c)>0$, select $\gamma$ by the second expression; otherwise no randomization is needed. The test in (1) then satisfies $\beta_\phi(\theta_0)=\alpha$.

\[
P_{\theta_0}(T>c)\le\alpha\le P_{\theta_0}(T\ge c),\qquad \gamma=\frac{\alpha-P_{\theta_0}(T>c)}{P_{\theta_0}(T=c)}.
\]

!!! success "Theorem 3 (One-sided UMP theorem under MLR)"

    Assume the model has MLR in $T$ and distinct parameters index distinct distributions. Then the following four conclusions hold.

    **(1) Monotonicity of power.** Every upper-threshold test of form (1) has nondecreasing power, which is strictly increasing on $\{\theta\in\Theta:0<\beta_\phi(\theta)<1\}$.

    **(2) Existence and uniform optimality.** For every $\alpha\in(0,1)$, an upper-threshold test can be chosen with $\beta_\phi(\theta_0)=\alpha$. It has size $\alpha$ and is UMP of level $\alpha$ for (2).

    **(3) Pointwise minimality inside the null.** If $\beta_\psi(\theta_0)=\alpha$, then

    \[
    \beta_\phi(\theta)\le\beta_\psi(\theta),\qquad \theta<\theta_0.\tag{3}
    \]

    Thus, among tests with the same boundary rejection probability, $\phi$ minimizes the type-I error probability at each interior null point.

    **(4) Essential uniqueness.** Suppose for every $\theta_1>\theta_0$ and every finite $k\ge0$ that

    \[
    P_{\theta_1}\{f_{\theta_1}(X)=kf_{\theta_0}(X)\}=0.\tag{4}
    \]

    Then for any $\psi$ satisfying $\beta_\psi(\theta_0)=\alpha$, at each $\theta_1>\theta_0$ either $\beta_\psi(\theta_1)<\beta_\phi(\theta_1)$ or $\psi=\phi$ holds $P_{\theta_1}$-almost surely.

??? proof "Proof (click to expand)"

    **(1)** Fix $\theta_a<\theta_b$ and let $a=\beta_\phi(\theta_a)$. If $0<a<1$, MLR makes $\phi$ an exact level-$a$ Neyman–Pearson test of $P_{\theta_a}$ against $P_{\theta_b}$. Comparison with the constant test gives $\beta_\phi(\theta_b)\ge a$, strictly by Corollary 2 and distinctness. If $a=0$, monotonicity is immediate. If $a=1$, acceptance can occur only on a $P_{\theta_a}$-null set, and MLR ranks any additional $P_{\theta_b}$ support on the rejection side, so $\beta_\phi(\theta_b)=1$.

    **(2)** Quantile calibration gives $\beta_\phi(\theta_0)=\alpha$. By monotonicity in part (1),

    \[
    \sup_{\theta\le\theta_0}\beta_\phi(\theta)=\beta_\phi(\theta_0)=\alpha.
    \]

    For each $\theta_1>\theta_0$, MLR makes $\phi$ most powerful for $P_{\theta_0}$ against $P_{\theta_1}$. Every level-$\alpha$ competitor satisfies $\beta_\psi(\theta_0)\le\alpha$, so $\beta_\psi(\theta_1)\le\beta_\phi(\theta_1)$. Since the cutoff is calibrated only at $\theta_0$, the same $\phi$ works for every $\theta_1>\theta_0$.

    **(3)** Fix $\theta<\theta_0$. Let $q=1-\phi$ and $\widetilde q=1-\psi$, both having expectation $1-\alpha$ under $P_{\theta_0}$. Since $f_\theta/f_{\theta_0}$ is nonincreasing in $T$, the lower-tail rule $q$ is most powerful for testing $P_{\theta_0}$ against $P_\theta$. Hence

    \[
    E_\theta(1-\psi)=E_\theta\widetilde q\le E_\theta q=E_\theta(1-\phi).
    \]

    This is equivalent to (3).

    **(4)** Fix $\theta_1>\theta_0$. If $\psi$ and $\phi$ have equal power there, $\psi$ is also an exact level-$\alpha$ most powerful test for that simple pair. The Neyman–Pearson equality condition confines differences to the likelihood-ratio boundary or common null sets; (4) makes the boundary $P_{\theta_1}$-null. Otherwise the power inequality is strict. $\square$

!!! note "Left-sided version"

    For $H_0:\theta\ge\theta_0$ against $H_1:\theta<\theta_0$, reject for small $T$ and calibrate at $\theta_0$. The power function is nonincreasing, and all four conclusions have symmetric forms.

---

## 6. Core Examples

### 6.1 Normal Mean with Known Variance

Let the $X_i$ be i.i.d. $N(\theta,\sigma^2)$. The joint family has MLR in $T=\sum_i X_i$. The level-$\alpha$ UMP rejection region for (2) is

\[
\frac{\sqrt n(\bar X-\theta_0)}{\sigma}>z_{1-\alpha}.
\]

The power function in Section 3 increases strictly from 0 to 1, with the worst-case null rejection probability at the boundary $\theta_0$.

### 6.2 Binomial Model and Exact Randomization

Let the $X_i$ be i.i.d. $\operatorname{Bernoulli}(\theta)$, so $T=\sum_i X_i\sim\operatorname{Binomial}(n,\theta)$. For $0<\theta_a<\theta_b<1$,

\[
\frac{f_{\theta_b}(t)}{f_{\theta_a}(t)}=\left(\frac{1-\theta_b}{1-\theta_a}\right)^n\left\{\frac{\theta_b(1-\theta_a)}{\theta_a(1-\theta_b)}\right\}^t.
\]

The ratio increases in $t$. The exact UMP test rejects for $T>c$, accepts for $T<c$, and rejects with probability $\gamma$ for $T=c$, where

\[
P_{\theta_0}(T>c)+\gamma P_{\theta_0}(T=c)=\alpha.
\]

Without randomization, choose the smallest integer $c$ with $P_{\theta_0}(T\ge c)\le\alpha$ and reject for $T\ge c$. This controls the level but generally does not attain exact size $\alpha$.

### 6.3 Exponential Lifetime Model

Let the $X_i$ be i.i.d. exponential with scale $\theta$. Their joint density is

\[
f_\theta(x_1,\ldots,x_n)=\theta^{-n}\exp\!\left(-\frac{\sum_i x_i}{\theta}\right)\prod_i\mathbf 1\{x_i>0\}.
\]

For $\theta_b>\theta_a$, the likelihood ratio increases with $T=\sum_i X_i$, so the UMP test for (2) rejects for large $T$. Under $\theta_0$, $2T/\theta_0\sim\chi^2_{2n}$, giving the rejection region

\[
\frac{2T}{\theta_0}>\chi^2_{2n,1-\alpha}.
\]

---

## 7. Optional: Parameter-Dependent Support

Let the $X_i$ be i.i.d. $\operatorname{Uniform}(0,\theta)$. Although support depends on $\theta$, for $\theta_b>\theta_a$ the extended likelihood ratio is nondecreasing in $X_{(n)}=\max_i X_i$: it is constant on the smaller support and $+\infty$ on the added support. The UMP test for (2) therefore rejects when

\[
X_{(n)}>\theta_0(1-\alpha)^{1/n}.
\]

Using $P_\theta(X_{(n)}\le x)=(x/\theta)^n$ for $0\le x\le\theta$, the power at $\theta>\theta_0$ is

\[
\beta(\theta)=1-(1-\alpha)\left(\frac{\theta_0}{\theta}\right)^n.
\]

This example illustrates why the extended likelihood-ratio convention matters.

---

## 8. Where This Theorem Stops

For two-sided alternatives, large $T$ is optimal against $\theta>\theta_0$, while small $T$ is optimal against $\theta<\theta_0$. A single nontrivial test generally cannot attain Neyman–Pearson optimality in both directions. Chapter 13 develops uniformly most powerful unbiased tests and two-tail constructions.
