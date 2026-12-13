# Lecture 13: Unbiased Tests and UMPU Theory

Course: 0611243 Advanced Mathematical Statistics. Lecturer: Hanxuan Ye. Scribe: Course notes.

---

## 1. Why Two-Sided UMP Tests Usually Do Not Exist

If larger $T$ supports larger $\theta$, the Neyman–Pearson test rejects in the right tail against a fixed alternative to the right, and in the left tail against one to the left. Except in degenerate cases, one rejection region cannot be most powerful in both directions.

!!! success "Proposition 1 (An example of nonexistence of a two-sided UMP test)"

    Let $X\sim N(\theta,1)$ and test $H:\theta=0$ against $K:\theta\ne0$. For $0<\alpha<1$, no level-$\alpha$ UMP test exists.

??? proof "Proof (click to expand)"

    Fix $\theta_+>0$. The likelihood ratio $f_{\theta_+}(x)/f_0(x)=\exp\{\theta_+x-\theta_+^2/2\}$ is strictly increasing, so the unique most powerful test up to null sets rejects for $X>z_{1-\alpha}$. For fixed $\theta_-<0$, the ratio is strictly decreasing and the unique most powerful test rejects for $X<z_\alpha$. Here $z_u$ is the standard normal $u$ quantile. The regions differ on a set of positive $P_0$ probability, so a test cannot be both.

Putting $\alpha/2$ in each tail is a symmetric choice, not a proof of UMP: that allocation sacrifices power against each fixed one-sided alternative. UMPU theory instead optimizes over the smaller class of unbiased tests.

---

## 2. Unbiasedness and Boundary Similarity

Consider $H:\theta\in\Theta_0$ versus $K:\theta\in\Theta_1$. A test function $\phi$ takes values in $[0,1]$ and rejects with probability $\phi(x)$ upon observing $X=x$. A nonrandomized test takes only the values 0 and 1; randomization can be necessary for exact size in discrete models.

\[
\beta_\phi(\theta)=E_\theta[\phi(X)],\qquad
\operatorname{size}(\phi)=\sup_{\theta\in\Theta_0}\beta_\phi(\theta).
\]

!!! info "Definition 2.1 (Unbiased level-α tests and UMPU)"

    An unbiased level-$\alpha$ test satisfies

    \[
    \beta_\phi(\theta)\le\alpha\quad(\theta\in\Theta_0),\qquad
    \beta_\phi(\theta)\ge\alpha\quad(\theta\in\Theta_1).
    \]

    It is uniformly most powerful unbiased (UMPU) if at every alternative its power is at least as large as that of every other unbiased level-$\alpha$ test.

The constant randomized test $\phi\equiv\alpha$ is the benchmark: an unbiased test does at least as well at every alternative.

!!! success "Lemma 2 (Boundary similarity)"

    Assume the power functions under consideration are continuous. If $\theta_b$ belongs to the closures of both $\Theta_0$ and $\Theta_1$, then every unbiased level-$\alpha$ test satisfies

    \[
    \beta_\phi(\theta_b)=\alpha.\tag{1}
    \]

??? proof "Proof (click to expand)"

    Take sequences $\theta_{0j}\in\Theta_0$ and $\theta_{1j}\in\Theta_1$ converging to $\theta_b$. Apply continuity to $\beta_\phi(\theta_{0j})\le\alpha\le\beta_\phi(\theta_{1j})$. If $\theta_b$ is isolated in the null, as with a point null, we can take $\theta_{0j}=\theta_b$.

**How to use it.** First optimize over all tests satisfying the boundary equalities, then verify the candidate's level and unbiasedness. Every unbiased competitor belongs to this larger comparison class, but boundary equalities alone do not imply unbiasedness.

---

## 3. The Generalized Neyman–Pearson Lemma

Let $q_0,\ldots,q_m$ be integrable real functions with respect to $\mu$, and let $c_1,\ldots,c_m$ be fixed constants. Constraint functions may be signed, as in the later example $Tf_{\theta_0}$.

!!! success "Theorem 3 (Generalized Neyman–Pearson lemma)"

    Suppose a test $\phi^*$ satisfies

    \[
    \int\phi^*q_j\,d\mu=c_j,\qquad j=1,\ldots,m,\tag{2}
    \]

    and suppose constants $a_1,\ldots,a_m$ give

    \[
    \phi^*(x)=
    \begin{cases}
    1,&q_0(x)>\sum_{j=1}^m a_jq_j(x),\\
    0,&q_0(x)<\sum_{j=1}^m a_jq_j(x).
    \end{cases}\tag{3}
    \]

    Randomization is allowed on equality. Then $\phi^*$ maximizes $\int\phi q_0\,d\mu$ over tests satisfying (2). If the feasible constraints are instead $\int\phi q_j\,d\mu\le c_j$, it is still optimal provided $\phi^*$ attains equality in each constraint and every $a_j\ge0$.

??? proof "Proof (click to expand)"

    For any competitor $\phi$, the threshold form gives $(\phi^*-\phi)(q_0-\sum_{j=1}^m a_jq_j)\ge0$ pointwise. Integrating gives

    \[
    \int(\phi^*-\phi)q_0\,d\mu
    \ge \sum_{j=1}^m a_j\int(\phi^*-\phi)q_j\,d\mu.\tag{4}
    \]

    The right side is zero under equality constraints. Under inequality constraints, the integral differences and the multipliers are all nonnegative. Both cases give the desired optimality.

This is a Lagrange-multiplier argument with a pointwise decision rule. For a fixed alternative $\tilde\theta$, two useful choices are:

- Interval null: $q_0=f_{\tilde\theta}$, $q_1=f_{\theta_1}$, and $q_2=f_{\theta_2}$ fix the rejection probabilities at the two endpoints.

- Point null: $q_0=f_{\tilde\theta}$, $q_1=f_{\theta_0}$, and $q_2=Tf_{\theta_0}$ fix the size and the first derivative of power.

---

## 4. One-Parameter Exponential Families

Consider a one-parameter exponential family with common support, where $\Theta$ is an interval and $C(\theta)>0$. Assume continuity of power, and assume that differentiation under the integral is justified wherever derivatives are used.

\[
f_\theta(x)=C(\theta)e^{\theta T(x)}h(x),\qquad\theta\in\Theta\subseteq\mathbb R.\tag{5}
\]

Differentiating the normalization identity gives $C'(\theta)/C(\theta)=-E_\theta T$, so the natural-parameter score and the derivative of power are

\[
\frac{\partial}{\partial\theta}\log f_\theta(X)
=\frac{C'(\theta)}{C(\theta)}+T=T-E_\theta T.\tag{5a}
\]

\[
\beta_\phi'(\theta)=E_\theta\!\left[\phi(X)(T-E_\theta T)\right]
=\operatorname{Cov}_\theta(\phi(X),T).\tag{5b}
\]

Thus the zero-derivative condition is orthogonality between the test function and the score under the null. The proofs use two geometric facts: a nonconstant exponential lies below its secant between the contacts and above outside; comparing three exponential terms with two contacts selects a central interval or the two outer tails. See Section 9.

---

## 5. An Interval Null versus the Two Outer Alternatives

Consider the testing problem

\[
H:\theta_1\le\theta\le\theta_2,\qquad
K:\theta<\theta_1\ \text{or}\ \theta>\theta_2,\qquad\theta_1<\theta_2.\tag{6}
\]

Allow randomization at the two cutoffs, and define the following two-tail test, where $r_i\in[0,1]$ are the boundary rejection probabilities.

\[
\phi^*(x)=
\begin{cases}
1,&T(x)<c_1\ \text{or}\ T(x)>c_2,\\
r_i,&T(x)=c_i,\ i=1,2,\\
0,&c_1<T(x)<c_2,
\end{cases}
\qquad c_1<c_2.\tag{7}
\]

!!! success "Theorem 4 (UMPU test for an interval null)"

    If the cutoffs and randomization probabilities in (7) can be chosen to satisfy the following equations, then $\phi^*$ is a level-$\alpha$ UMPU test for (6).

    \[
    E_{\theta_1}\phi^*=E_{\theta_2}\phi^*=\alpha.\tag{8}
    \]

??? proof "Proof (click to expand)"

    **Level on the interval.** Fix $\tilde\theta\in(\theta_1,\theta_2)$ and let $\psi^*=1-\phi^*$. It satisfies the two endpoint constraints $E_{\theta_i}\psi^*=1-\alpha$. The interior comparison in Lemma 8 gives positive multipliers and shows that $\psi^*$ maximizes $E_{\tilde\theta}\psi$ under these two equalities. The constant test $\psi_0\equiv1-\alpha$ is feasible, so

    \[
    E_{\tilde\theta}\psi^*\ge1-\alpha,\qquad E_{\tilde\theta}\phi^*\le\alpha.
    \]

    Together with the endpoint equalities, this gives $\phi^*$ size $\alpha$ over the entire null interval.

    **Unbiasedness outside.** Fix $\tilde\theta>\theta_2$ or $\tilde\theta<\theta_1$. The exterior comparison in Lemma 8 gives the threshold form (3), so Theorem 3 shows that $\phi^*$ is most powerful among tests satisfying (8). Comparing with the feasible constant test $\phi_0\equiv\alpha$ yields $E_{\tilde\theta}\phi^*\ge\alpha$.

    **Uniform optimality.** For any unbiased level-$\alpha$ test $\tilde\phi$, Lemma 2 gives $E_{\theta_i}\tilde\phi=\alpha$ at both endpoints. The same generalized Neyman–Pearson comparison at each fixed alternative gives $E_{\tilde\theta}\phi^*\ge E_{\tilde\theta}\tilde\phi$.

**Existence and uniqueness of cutoffs.** The exact test is determined by the endpoint equations, not equal tail probabilities. The theorem assumes a solution exists; it is not a numerical algorithm. In regular continuous models, acceptance probabilities vary continuously with the cutoffs. Under suitable strict MLR and nondegeneracy conditions, the solution is typically unique up to null sets. On a lattice, changing a cutoff causes jumps, and boundary randomization supplies continuous degrees of freedom.

**Shape of the power function.** If the strict-sign regions have positive probability and the candidate differs from the constant test on them, the corresponding integral comparisons are strict. In the usual nondegenerate case, power is strictly below $\alpha$ inside the null interval, strictly above $\alpha$ outside, and equals $\alpha$ at the endpoints.

---

## 6. A Point Null versus a Two-Sided Alternative

Now consider the following problem, with $\theta_0$ an interior point of the natural parameter space:

\[
H:\theta=\theta_0,\qquad K:\theta\ne\theta_0.\tag{9}
\]

Unbiasedness and continuity give exact size, and $\theta_0$ is a minimum of the power function. If power is differentiable, then

\[
\beta_\phi(\theta_0)=\alpha,\qquad \beta_\phi'(\theta_0)=0.\tag{10}
\]

In the exponential family (5), direct differentiation gives $\beta_\phi'(\theta)=(C'(\theta)/C(\theta))E_\theta\phi+E_\theta(T\phi)$. By (5a)–(5b), conditions (10) are equivalent to

\[
E_{\theta_0}\phi=\alpha,\qquad E_{\theta_0}(T\phi)=\alpha E_{\theta_0}T.\tag{11}
\]

!!! success "Theorem 5 (UMPU test for a point null)"

    If a two-tail test $\phi^*$ of the form (7) satisfies the two equations in (11), then it is a level-$\alpha$ UMPU test for (9).

??? proof "Proof (click to expand)"

    Fix $\tilde\theta\ne\theta_0$ and set $b=\tilde\theta-\theta_0\ne0$ and $A=C(\tilde\theta)/C(\theta_0)>0$. After dividing by the null density, the generalized Neyman–Pearson comparison is between $Ae^{bT}$ and $a_1+a_2T$.

    Choose the affine function through the two points of $Ae^{bt}$ at $c_1,c_2$. Strict convexity puts the exponential below its secant between the contacts and above outside. Thus $\phi^*$ has the generalized Neyman–Pearson threshold form, with constraint functions $f_{\theta_0}$ and $Tf_{\theta_0}$, and maximizes power at the fixed alternative subject to (11).

    The constant test $\phi_0\equiv\alpha$ satisfies (11), so $E_{\tilde\theta}\phi^*\ge\alpha$, proving global unbiasedness. Every other unbiased level test $\tilde\phi$ must satisfy (11), so the same comparison yields $E_{\tilde\theta}\phi^*\ge E_{\tilde\theta}\tilde\phi$. The alternative was arbitrary, giving UMPU.

!!! note "Necessary conditions, global unbiasedness, and symmetry"

    Exact size and zero slope are only necessary for an arbitrary test to be unbiased; a zero slope merely identifies a stationary point. Sufficiency comes from the two-tail geometry and comparison with the constant test at each alternative. If $T$ is symmetric about $a$ under the null and $\phi$ is a function of $T$ symmetric about $a$, then $E_{\theta_0}[(T-a)\phi(T)]=0$, so exact size automatically implies the second moment constraint. This explains why equal tails are exact in symmetric models but need not give exact unbiasedness in skewed models.

---

## 7. Examples

### 7.1 Normal Mean with Known Variance

Let $X_i\overset{\mathrm{iid}}{\sim}N(\theta,\sigma^2)$, with $\sigma^2$ known. When testing $\theta=\theta_0$, under the null we have

\[
Z=\frac{\sqrt n(\bar X-\theta_0)}{\sigma}\sim N(0,1).
\]

The symmetric acceptance region $-c\le Z\le c$ satisfies $E_{\theta_0}[Z\mathbf 1\{-c\le Z\le c\}]=0$. Exact size requires $2\{1-\Phi(c)\}=\alpha$, so $c=z_{1-\alpha/2}$. Theorem 5 gives the UMPU test

\[
\phi^*=\mathbf 1\{|Z|>z_{1-\alpha/2}\}.\tag{12}
\]

Symmetry simplifies the cutoff calculation; optimality comes from Theorem 5. If the null is instead $\theta_1\le\theta\le\theta_2$, accept when $c_1\le\sum_iX_i\le c_2$, with the cutoffs satisfying

\[
\Phi\!\left(\frac{c_2-n\theta_j}{\sqrt n\,\sigma}\right)
-\Phi\!\left(\frac{c_1-n\theta_j}{\sqrt n\,\sigma}\right)
=1-\alpha,\qquad j=1,2.\tag{13}
\]

These two boundary-size equations generally do not give equal tail probabilities.

### 7.2 Normal Variance with Known Mean

Let $X_i\overset{\mathrm{iid}}{\sim}N(\mu,\sigma^2)$, with $\mu$ known, and test $\sigma^2=\sigma_0^2$ against the two-sided alternative. Set

\[
V=\frac{\sum_{i=1}^n(X_i-\mu)^2}{\sigma_0^2}.
\]

Under the null, $V\sim\chi_n^2$; denote its CDF and density by $K_n,k_n$. The UMPU acceptance region is $c_1\le V\le c_2$. The natural statistic is proportional to $V$, and $E_0V=n$, so the acceptance probability and moment conditions are

\[
K_n(c_2)-K_n(c_1)=1-\alpha,\qquad
\int_{c_1}^{c_2}v k_n(v)\,dv=n(1-\alpha).\tag{14}
\]

Since $v k_n(v)=n k_{n+2}(v)$, the second condition is equivalently

\[
K_{n+2}(c_2)-K_{n+2}(c_1)=1-\alpha.\tag{15}
\]

Using $K_{n+2}(v)=K_n(v)-(2v/n)k_n(v)$, replace the moment condition with the following equation, retaining the exact-size equation in (14):

\[
c_1k_n(c_1)=c_2k_n(c_2).\tag{16}
\]

One can also differentiate directly with respect to scale. Set $r=\sigma^2/\sigma_0^2$, so $V=rY$, where $Y\sim\chi_n^2$. The acceptance probability and its derivative at $r=1$ are

\[
A(r)=K_n(c_2/r)-K_n(c_1/r),\qquad
A'(1)=-c_2k_n(c_2)+c_1k_n(c_1).
\]

The zero derivative of rejection power at the null is exactly (16). Because the chi-square law is skewed, equal tail probabilities need not balance this derivative. The conventional equal-tail chi-square test need not be unbiased and generally differs from the exact UMPU test; equal tails may approximate it when the null law is nearly symmetric.

### 7.3 Poisson Mean and Boundary Randomization

Let $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Poisson}(\theta)$ and $T=\sum_i X_i\sim\operatorname{Poisson}(\nu)$, where $\nu=n\theta$. For the point null $\theta=\theta_0>0$, let $\nu_0=n\theta_0$ and write

\[
p_0(k)=e^{-\nu_0}\frac{\nu_0^k}{k!},\qquad k\ge0,\qquad p_0(-1)=0.
\]

In (7), write $a_i=1-r_i$ for the acceptance probabilities at the integer cutoffs $c_i$. The acceptance probability and moment conditions are

\[
\sum_{k=c_1+1}^{c_2-1}p_0(k)+\sum_{i=1}^2 a_i p_0(c_i)=1-\alpha,\tag{17}
\]

\[
\sum_{k=c_1+1}^{c_2-1}k p_0(k)+\sum_{i=1}^2 a_i c_i p_0(c_i)=\nu_0(1-\alpha).\tag{18}
\]

Since $k p_0(k)=\nu_0p_0(k-1)$, equation (18) is equivalent to

\[
\sum_{k=c_1}^{c_2-2}p_0(k)+\sum_{i=1}^2 a_i p_0(c_i-1)=1-\alpha.\tag{19}
\]

**Construction.** Choose $c_1<c_2$, starting with an integer pair satisfying $c_1<\nu_0<c_2$. Treat (17)–(18) as a two-variable linear system in $(a_1,a_2)$; if its solution is not in $[0,1]^2$, adjust the cutoffs and solve again. Check both equations after finding a feasible solution. Integer cutoffs alone usually cannot satisfy both equations on a lattice; rounding quantiles does not ensure exact unbiasedness.

### 7.4 Binomial Proportion: The Same Discrete Mechanism

Let $T\sim\operatorname{Binomial}(n,p)$ and test $H:p=p_0$, where $0<p_0<1$. The natural parameter is $\theta=\log\{p/(1-p)\}$ and the natural statistic is $T$. The UMPU two-tail test satisfies

\[
E_{p_0}\phi=\alpha,\qquad E_{p_0}(T\phi)=np_0\alpha.\tag{19a}
\]

To evaluate the acceptance moment, use

\[
k\binom nk p_0^k(1-p_0)^{n-k}
=np_0\binom{n-1}{k-1}p_0^{k-1}(1-p_0)^{n-k},\qquad 1\le k\le n.\tag{19b}
\]

When $p_0=1/2$, symmetry makes the equal-tail rule exact with appropriate randomization. When $p_0$ is close to 0 or 1, the null law is skewed and the exact UMPU tail allocation can differ substantially from equal tails.

---

## 8. The Reverse Interval Problem

Now place the null outside the interval and the alternative inside:

\[
H:\theta\le\theta_1\ \text{or}\ \theta\ge\theta_2,\qquad
K:\theta_1<\theta<\theta_2.\tag{20}
\]

!!! success "Theorem 6 (UMP central-region test)"

    Suppose a test rejects for $c_1<T<c_2$, permits randomization at the cutoffs, and does not reject outside, with $\beta(\theta_1)=\beta(\theta_2)=\alpha$. Then it is a level-$\alpha$ UMP test for (20).

??? proof "Proof (click to expand)"

    Its complement is the level-$1-\alpha$ interval-null two-tail test. The unbiasedness conclusion of Theorem 4 gives $\beta(\theta)\le\alpha$ outside the interval for the original central test, and the endpoints are controlled by equality. At each fixed interior alternative, the interior comparison in Lemma 8 uses positive multipliers. The inequality version of Theorem 3 therefore makes the central test optimal among tests requiring only $\beta(\theta_i)\le\alpha$ ($i=1,2$). Every level-$\alpha$ test for (20) meets those constraints, so the result is ordinary UMP, without restricting competitors to unbiased tests.

---

## 9. Appendix: Two-Crossing Geometry

!!! success "Lemma 7 (Exponential versus its secant)"

    Let $b\ne0$ and $c_1<c_2$. There is a unique affine function $L(t)=u+vt$ satisfying $L(c_i)=e^{bc_i}$ ($i=1,2$), and

    \[
    e^{bt}<L(t)\quad(c_1<t<c_2),\qquad
    e^{bt}>L(t)\quad(t<c_1\ \text{or}\ t>c_2).\tag{21}
    \]

??? proof "Proof (click to expand)"

    Strict convexity gives the interior inequality. If $t>c_2$, the secant slope on $[c_1,c_2]$ is strictly smaller than that on $[c_2,t]$; rearranging gives the exterior inequality. For $t<c_1$, compare the slopes on $[t,c_1]$ and $[c_1,c_2]$ in the same way.

!!! success "Lemma 8 (Three exponential curves)"

    Fix $c_1<c_2$ and let $g(\theta,t)=C(\theta)e^{\theta t}$. **Exterior comparison:** If $\theta_1<\theta_2<\tilde\theta$, there are $a_1<0<a_2$ such that

    \[
    g(\tilde\theta,t)>a_1g(\theta_1,t)+a_2g(\theta_2,t)
    \quad\Longleftrightarrow\quad t\notin[c_1,c_2].\tag{22}
    \]

    If $\tilde\theta<\theta_1<\theta_2$, (22) still holds, now with $a_2<0<a_1$.

    **Interior comparison:** If $\theta_1<\tilde\theta<\theta_2$, there are $a_1,a_2>0$ such that

    \[
    g(\tilde\theta,t)>a_1g(\theta_1,t)+a_2g(\theta_2,t)
    \quad\Longleftrightarrow\quad c_1<t<c_2.\tag{23}
    \]

    In both cases equality holds exactly at $c_1,c_2$.

??? proof "Proof (click to expand)"

    Solve for the multipliers from $g(\tilde\theta,c_i)=a_1g(\theta_1,c_i)+a_2g(\theta_2,c_i)$ ($i=1,2$). The coefficient matrix has determinant

    \[
    D=C(\theta_1)C(\theta_2)e^{\theta_1c_2+\theta_2c_1}
    \left[e^{(\theta_1-\theta_2)(c_1-c_2)}-1\right]>0.\tag{24}
    \]

    For the upper alternative $\theta_1<\theta_2<\tilde\theta$, Cramer's rule gives $a_1<0<a_2$. Move the negative term to the left and divide by $g(\theta_2,t)$. The left side is a strictly convex positive combination of two distinct exponentials, equal to $a_2$ at $c_1,c_2$, below that constant between them, and above it outside. This proves (22). Reverse the parameter order for the lower alternative.

    For the interior alternative $\theta_1<\tilde\theta<\theta_2$, Cramer's rule gives $a_1,a_2>0$. Divide both sides by $g(\tilde\theta,t)$; the right side becomes

    \[
    a_1\frac{C(\theta_1)}{C(\tilde\theta)}e^{(\theta_1-\tilde\theta)t}
    +a_2\frac{C(\theta_2)}{C(\tilde\theta)}e^{(\theta_2-\tilde\theta)t}.
    \]

    This function is strictly convex, equals 1 at the contacts, is below 1 between them, and is above 1 outside. This proves (23).

---

## 10. A UMPU Proof Checklist

1. Find the common boundary of the null and alternative, and verify continuity of power.

2. Turn unbiasedness into boundary equalities; for an interior point null, add the zero-derivative constraint when appropriate.

3. Write down the generalized Neyman–Pearson threshold form for each fixed alternative.

4. Check that the threshold comparison selects the desired tail or central region.

5. Verify level control over the null, then compare with the constant randomized test to prove global unbiasedness.

6. Compare with an arbitrary unbiased level test to establish uniform optimality within the unbiased class.

7. In a discrete model, solve the boundary randomization equations rather than simply rounding the cutoffs.

Keep **correct size, global unbiasedness, and uniform optimality within the unbiased class** separate.
