# Lecture 14: Conditional UMPU Tests with Nuisance Parameters

Course: 0611243 Advanced Mathematical Statistics. Lecturer: Hanxuan Ye. Scribe: Course notes.

---

## 1. The Full-Rank Multiparameter Exponential Family

Consider an exponential family with common support, where $\theta$ is the scalar parameter of interest and $\phi\in\mathbb R^k$ is a nuisance parameter. Assume the natural parameter space contains a nonempty open set.

\[
dP_{\theta,\phi}(x)
=C(\theta,\phi)\exp\{\theta U(x)+\phi^{\mathsf T}T(x)\}\,d\mu(x),
\qquad(\theta,\phi)\in\Theta\subseteq\mathbb R^{k+1}.\tag{1}
\]

!!! success "Theorem 1 (Complete sufficiency of the natural statistic)"

    The statistic $S=(U,T)$ is sufficient for $(\theta,\phi)$. If an integrable function $g(S)$ satisfies $E_{\theta,\phi}g(S)=0$ for every $(\theta,\phi)$ in an open set of natural parameters, then $g(S)=0$ almost surely throughout the family. Thus $S$ is also complete.

??? proof "Proof (click to expand)"

    Sufficiency follows by factorization. For completeness, let $\nu$ be the pushforward of $\mu$ under $S$ and choose a parameter $\eta_0=(\theta_0,\phi_0)$ inside the open set. Define the finite signed measure $dM(s)=g(s)e^{\eta_0^{\mathsf T}s}\,d\nu(s)$. The zero-mean condition gives, for every $h$ in a neighborhood of zero,

    \[
    \int e^{h^{\mathsf T}s}\,dM(s)=0.\tag{2}
    \]

    This is the bilateral Laplace transform of $M$. Uniqueness of the Laplace transform on a neighborhood of zero gives $M=0$, hence $g=0$ $\nu$-almost everywhere. The family has strictly positive densities relative to the common base measure, so the same exceptional set works for all parameters.

**Different roles of sufficiency and completeness.** Sufficiency lets us replace any test $\varphi(X)$ by the parameter-free $E[\varphi(X)\mid U,T]$ without changing power. Completeness is not needed for this reduction. It will turn unconditional constraints valid for every nuisance value into constraints conditional on $T$.

The induced distribution of $(U,T)$ is

\[
dP^*_{\theta,\phi}(u,t)=C(\theta,\phi)e^{\theta u+\phi^{\mathsf T}t}\,d\nu(u,t).\tag{3}
\]

The four testing problems studied throughout this lecture are as follows, with $\theta_1<\theta_2$.

\[
\begin{aligned}
H_1:\ \theta\le\theta_0 &\qquad K_1:\ \theta>\theta_0,\\
H_2:\ \theta=\theta_0 &\qquad K_2:\ \theta\ne\theta_0,\\
H_3:\ \theta_1\le\theta\le\theta_2 &\qquad K_3:\ \theta\notin[\theta_1,\theta_2],\\
H_4:\ \theta\le\theta_1\ \text{or}\ \theta\ge\theta_2
&\qquad K_4:\ \theta_1<\theta<\theta_2.
\end{aligned}
\]

---

## 2. Conditioning Removes the Nuisance Parameter

!!! success "Lemma 2 (Conditional one-parameter family)"

    A version of the regular conditional law of $U$ given $T=t$ has the following form for almost every $t$ and does not involve the nuisance parameter $\phi$:

    \[
    dP_\theta^t(u)=C_t(\theta)e^{\theta u}\,d\nu_t(u).\tag{4}
    \]

??? proof "Proof (click to expand)"

    Disintegrate the common base measure as $\nu(du,dt)=\nu_t(du)\nu_T(dt)$. If a probability measure is needed for disintegration, first choose a reference parameter and then absorb its exponential weights into the base kernel and marginal measure. In (3), with $t$ fixed, $C(\theta,\phi)e^{\phi^{\mathsf T}t}$ is constant in $u$ and cancels on normalization, giving $C_t(\theta)^{-1}=\int e^{\theta u}\,d\nu_t(u)$.

Fix $\theta=\theta_j$ and integrate out $u$ to obtain the nuisance exponential family for $T$:

\[
dP^T_{\theta_j,\phi}(t)=A_j(\phi)e^{\phi^{\mathsf T}t}\,d\nu_j(t),
\qquad
d\nu_j(t)=\left[\int e^{\theta_j u}\,d\nu_t(u)\right]d\nu_T(t).\tag{5}
\]

If the slice $\omega_j=\{\phi:(\theta_j,\phi)\in\Theta\}$ contains a nonempty open set in $\mathbb R^k$, Theorem 1 in dimension $k$ shows that $T$ is complete sufficient for the nuisance subfamily in (5). The main theorem uses completeness on each relevant boundary slice.

---

## 3. Four Conditional Candidate Tests

For fixed $t$, (4) is the one-parameter family of Lectures 12–13. Write $E_\theta^t$ for expectation under (4). The cutoffs and randomization probabilities below are taken to be measurable functions of $t$.

### 3.1 One-Sided Problem

For $H_1$ versus $K_1$, reject in the right tail, with optional randomization at the cutoff:

\[
\varphi_1(u,t)=
\begin{cases}
1,&u>c(t),\\
r(t),&u=c(t),\\
0,&u<c(t),
\end{cases}
\qquad E_{\theta_0}^t\varphi_1=\alpha.\tag{6}
\]

By the monotone likelihood ratio in $u$ and the Karlin–Rubin theorem, this is conditionally UMP of level $\alpha$.

### 3.2 Point Null

For $H_2$ versus $K_2$, reject in both tails:

\[
\varphi_2(u,t)=
\begin{cases}
1,&u<c_1(t)\ \text{or}\ u>c_2(t),\\
r_i(t),&u=c_i(t),\ i=1,2,\\
0,&c_1(t)<u<c_2(t).
\end{cases}\tag{7}
\]

Its conditional size and moment equations are

\[
E_{\theta_0}^t\varphi_2=\alpha,\qquad
E_{\theta_0}^t(U\varphi_2)=\alpha E_{\theta_0}^tU.\tag{8}
\]

By Lecture 13, this test is conditionally UMPU.

### 3.3 Interval and Exterior Nulls

For $H_3$ versus $K_3$, use the two-tail form (7); for $H_4$ versus $K_4$, instead reject in the conditional central interval. Both allow boundary randomization:

\[
E_{\theta_i}^t\varphi_3=\alpha,\qquad i=1,2.\tag{9}
\]

\[
E_{\theta_i}^t\varphi_4=\alpha,\qquad i=1,2.\tag{10}
\]

Lecture 13 gives conditional UMPU for (9) and conditional UMP for (10). Integrating over $T$ immediately gives unconditional level control and unbiasedness; comparison with all unconditionally unbiased tests still needs the completeness argument below.

---

## 4. The Main Conditional UMPU Theorem

!!! success "Theorem 3 (From conditional optimality to unconditional UMPU)"

    Assume (1) and the open-slice conditions after (5). At the relevant boundaries, assume continuity of power and that the required null and alternative limits can be taken at fixed nuisance value. For the point null also assume that $\theta_0$ is interior at fixed nuisance value and that power can be differentiated under the integral. If measurable conditional cutoffs and randomization probabilities exist, then $\varphi_i$ is a level-$\alpha$ UMPU test of $H_i$ versus $K_i$ ($i=1,2,3,4$).

??? proof "Proof (click to expand)"

    **The candidates.** The one-parameter results give level control and unbiasedness given $T=t$. Integrating over the marginal law of $T$ proves these properties for every nuisance value.

    **Conditional size of a competitor.** For any unbiased level-$\alpha$ test, sufficiency lets us write it as $\varphi(U,T)$. At each common boundary $\theta_j$, continuity and unbiasedness give

    \[
    E_{\theta_j,\phi}\varphi(U,T)=\alpha,\qquad \phi\in\omega_j.\tag{11}
    \]

    Let $q_j(t)=E_{\theta_j}^t[\varphi(U,t)]$. By (4), $q_j$ is nuisance-free, and (11) gives $E_{\theta_j,\phi}[q_j(T)-\alpha]=0$ for every $\phi\in\omega_j$. Completeness in (5) yields

    \[
    q_j(t)=\alpha\quad\text{a.e.}\tag{12}
    \]

    All densities are strictly positive relative to the common base measure, so the exceptional set can be chosen null for every parameter.

    **Conditional moment for the point null.** At fixed $\phi$, the power of an unbiased test is minimized at $\theta_0$, so its derivative vanishes. The exponential-family score identity and (11) give

    \[
    0=\left.\frac{\partial}{\partial\theta}E_{\theta,\phi}\varphi\right|_{\theta=\theta_0}
    =E_{\theta_0,\phi}(U\varphi)-\alpha E_{\theta_0,\phi}U.\tag{13}
    \]

    Let $m(t)=E_{\theta_0}^t[U\varphi(U,t)]-\alpha E_{\theta_0}^tU$. By (13), its expectation vanishes at every nuisance value, and completeness gives $m(t)=0$ almost everywhere. Hence every such competitor must satisfy (8).

    **Pointwise comparison followed by integration.** At each fixed alternative, the candidate and competitor satisfy the same conditional equalities for almost every $t$. The one-parameter optimum therefore gives

    \[
    E_\theta^t[\varphi_i(U,t)]\ge E_\theta^t[\varphi(U,t)].
    \]

    Integrating over the alternative marginal law of $T$ gives unconditional power dominance at every nuisance value.

Completeness is used precisely in (12) and after (13). Without it, unconditional similarity at all nuisance values need not imply conditional similarity, so a conditional optimum need not be unconditionally optimal.

---

## 5. Tests of Linear Functions of Natural Parameters

Let the parameter of interest be

\[
\tau=a_0\theta+a^{\mathsf T}\phi,\qquad (a_0,a^{\mathsf T})\ne0.\tag{14}
\]

If $a_0\ne0$, substitute $\theta=(\tau-a^{\mathsf T}\phi)/a_0$ into the exponent to obtain

\[
\tau U^*+\phi^{\mathsf T}T^*,\qquad
U^*=\frac U{a_0},\qquad T^*=T-\frac a{a_0}U.\tag{15}
\]

Thus, under the corresponding conditions, conditioning on $T^*$ lets us apply the four tests to $\tau$. If $a_0=0$, relabel a natural parameter coordinate with nonzero coefficient and make the same change of variables. Zhang's “linear-type” extension in the lecture concerns linear functions of natural parameters, not specifically linear regression.

---

## 6. Transformation of the Statistic and Independence

The conditional rule initially uses $U$ and cutoffs that vary with $t$. When rewriting it in a familiar pivot $V=V(U,T)$, monotonicity preserves only the shape of the rejection region. Constant cutoffs require checking the boundary distributions.

!!! success "Theorem 4 (Transformation and independence)"

    **(i)** If $u\mapsto V(u,t)$ is strictly increasing for each $t$, conditional tail or central regions can be rewritten in terms of $V$. If $V\perp T$ at each relevant boundary $\theta_j$ for all nuisance values, the boundary law of $V$ depends on neither $t$ nor $\phi$. Thus for $H_1,H_3,H_4$, if the cutoff and randomization equations admit a solution, it can be chosen constant on the $V$ scale.

    **(ii)** For the point null $H_2$, suppose in addition that

    \[
    V=a(T)U+b(T),\qquad a(T)>0.\tag{16}
    \]

    Then (8) is equivalent to

    \[
    E_{\theta_0}(\varphi_2\mid T)=\alpha,\qquad
    E_{\theta_0}(V\varphi_2\mid T)=\alpha E_{\theta_0}(V\mid T).\tag{17}
    \]

    If $V\perp T$ at $\theta_0$, the cutoffs and randomization probabilities can be chosen constant on the $V$ scale.

??? proof "Proof (click to expand)"

    Strict monotonicity maps $U>c(t)$ to $V>d(t)$ and preserves interval ordering. Independence gives $\mathcal L_{\theta_j,\phi}(V\mid T=t)=\mathcal L_{\theta_j,\phi}(V)$, and (4) makes the left side nuisance-free, so the common marginal law is also nuisance-free. For the point null, substitute $U=(V-b(T))/a(T)$ into the moment equation of (8) and use the size equation to cancel the terms involving $b(T)$, obtaining (17). Independence then makes both equations independent of $t$.

!!! note "Nonlinear pivots: replacing affinity with symmetry"

    If under the point null the conditional law of $U-m(T)$ is symmetric about zero, $V=v_T(U-m(T))$ is an odd strictly increasing transformation at each $T$, and $V\perp T$, then the symmetric acceptance region satisfies

    \[
    E_{\theta_0}\!\left[(U-m(T))\mathbf 1\{|V|<c\}\mid T\right]=0.
    \]

    Together with exact conditional size, this gives the moment condition in (8); if the boundaries have mass, randomize symmetrically there. The two-sided Student tests use this symmetry argument, not the affine condition in Theorem 4.

**How to prove independence.** On a boundary submodel, (5) makes $T$ complete sufficient for the nuisance parameter. If the boundary marginal distribution of $V$ is nuisance-free, then $V$ is ancillary in the submodel, and Basu's theorem gives $V\perp T$. For the normal examples, the orthogonal decompositions in Section 12 give direct proofs.

---

## 7. Normal Variance with Unknown Mean

Let $X_1,\ldots,X_n\overset{\mathrm{iid}}{\sim}N(a,\sigma^2)$, with $n\ge2$. Up to terms depending only on the parameters, the exponent is $-\sum_i x_i^2/(2\sigma^2)+(a/\sigma^2)\sum_i x_i$, so take

\[
\theta=-\frac1{2\sigma^2},\qquad \phi=\frac a{\sigma^2},
\qquad U=\sum_{i=1}^n X_i^2,\qquad T=\sum_{i=1}^n X_i.\tag{18}
\]

Given $T$, the residual sum of squares is an increasing affine function of $U$:

\[
R=\sum_{i=1}^n(X_i-\bar X)^2=U-\frac{T^2}{n}.\tag{19}
\]

The normal projection decomposition gives $R\perp T$. At $\sigma^2=\sigma_0^2$,

\[
Q=\frac R{\sigma_0^2}\sim\chi^2_{n-1}.\tag{20}
\]

### 7.1 One-Sided Variance Test

Since $\sigma^2\le\sigma_0^2$ is equivalent to $\theta\le\theta_0=-1/(2\sigma_0^2)$, the level-$\alpha$ UMPU test against $\sigma^2>\sigma_0^2$ rejects when

\[
Q>\chi^2_{n-1,1-\alpha}.\tag{21}
\]

The cutoff does not involve the unknown mean; the final subscript on the distribution symbol denotes the quantile level.

### 7.2 Two-Sided Variance Test

For $H:\sigma^2=\sigma_0^2$ versus $K:\sigma^2\ne\sigma_0^2$, reject when $Q<c_1$ or $Q>c_2$. Let $K_d,k_d$ be the CDF and density of $\chi_d^2$. By (17), the acceptance probability and moment satisfy

\[
K_{n-1}(c_2)-K_{n-1}(c_1)=1-\alpha,\tag{22}
\]

\[
\int_{c_1}^{c_2} qk_{n-1}(q)\,dq=(n-1)(1-\alpha).\tag{23}
\]

Since $qk_{n-1}(q)=(n-1)k_{n+1}(q)$, (23) is equivalent to

\[
K_{n+1}(c_2)-K_{n+1}(c_1)=1-\alpha.\tag{24}
\]

Keeping (22), the moment condition can also be written as

\[
c_1k_{n-1}(c_1)=c_2k_{n-1}(c_2).\tag{25}
\]

The usual equal-tail chi-square test can be a close approximation at large degrees of freedom, but is not generally exact UMPU. Compared with the known-mean case in Lecture 13, estimating the mean removes one orthogonal direction and reduces the degrees of freedom from $n$ to $n-1$.

---

## 8. Normal Mean with Unknown Variance

In the same one-sample normal model, write the exponent as $n(a-a_0)(\bar X-a_0)/\sigma^2-\sum_i(X_i-a_0)^2/(2\sigma^2)$ up to parameter-only terms. Take

\[
\theta=\frac{n(a-a_0)}{\sigma^2},\qquad \phi=-\frac1{2\sigma^2},
\qquad U=\bar X-a_0,\qquad T=\sum_{i=1}^n(X_i-a_0)^2.\tag{26}
\]

The sample variance is $S^2=\sum_i(X_i-\bar X)^2/(n-1)=(T-nU^2)/(n-1)$, and the Student statistic is

\[
V=\frac{\sqrt n(\bar X-a_0)}S
=\frac{\sqrt{n-1}\,U}{\sqrt{T/n-U^2}}.\tag{27}
\]

For fixed $T=t$, $V$ is a strictly increasing odd function of $U$. Under $a=a_0$, $T/\sigma^2$ is the squared radius of a spherical standard normal vector, while $V$ depends only on its direction, so

\[
V\sim t_{n-1},\qquad V\perp T.\tag{28}
\]

### 8.1 One-Sided Student Test

The null $a\le a_0$ is equivalent to $\theta\le0$. By monotonicity, independence, and Theorem 3, the UMPU test rejects when

\[
V>t_{n-1,1-\alpha}.\tag{29}
\]

Theorem 3 is what turns the conditional candidate expressed through the pivot into an unconditional UMPU test.

### 8.2 Two-Sided Student Test

Under the null $a=a_0$, the conditional law of $U$ given $T=t$ is symmetric about zero. Although $V$ is not affine, it is odd and strictly increasing, so the symmetry argument in Section 6 gives the two-sided UMPU rejection region:

\[
|V|>t_{n-1,1-\alpha/2}.\tag{30}
\]

---

## 9. Ratio of Two Independent Normal Variances

Let $X_1,\ldots,X_m\overset{\mathrm{iid}}{\sim}N(a,\sigma_1^2)$ and $Y_1,\ldots,Y_n\overset{\mathrm{iid}}{\sim}N(b,\sigma_2^2)$ be independent samples with unknown means and $m,n\ge2$. Compare the variance ratio with $\Delta_0>0$. Up to parameter-only terms, the likelihood exponent is

\[
\begin{aligned}
&-\frac1{2\sigma_1^2}\left(\sum_iX_i^2+\frac1{\Delta_0}\sum_jY_j^2\right)
+\left(\frac1{2\sigma_1^2\Delta_0}-\frac1{2\sigma_2^2}\right)\sum_jY_j^2\\
&\qquad+\frac{ma}{\sigma_1^2}\bar X+\frac{nb}{\sigma_2^2}\bar Y.
\end{aligned}
\]

Thus take

\[
\theta=\frac1{2\sigma_1^2\Delta_0}-\frac1{2\sigma_2^2},\qquad
U=\sum_jY_j^2,\qquad
T=\left(\sum_iX_i^2+\frac1{\Delta_0}\sum_jY_j^2,\bar X,\bar Y\right).\tag{31}
\]

The boundary $\sigma_2^2/\sigma_1^2=\Delta_0$ is equivalent to $\theta=0$. Let $S_X^2,S_Y^2$ be the usual unbiased sample variances, and define

\[
W=\frac{(n-1)S_Y^2/\Delta_0}{(m-1)S_X^2+(n-1)S_Y^2/\Delta_0}.\tag{32}
\]

Given $T$, the denominator is fixed and the numerator is an increasing affine function of $U$. At the boundary,

\[
W\sim\operatorname{Beta}\!\left(\frac{n-1}{2},\frac{m-1}{2}\right),
\qquad W\perp T.\tag{33}
\]

Both parts of Theorem 4 therefore apply to $W$. The usual $F$ statistic is strictly increasing in $W$ and has the $F_{n-1,m-1}$ law at the boundary:

\[
F=\frac{S_Y^2/\Delta_0}{S_X^2}
=\frac{W/(n-1)}{(1-W)/(m-1)}.\tag{34}
\]

### 9.1 One-Sided Variance-Ratio Test

Because $\sigma_2^2/\sigma_1^2\le\Delta_0$ is equivalent to $\theta\le0$, the UMPU test against the right-sided alternative rejects when

\[
F>F_{n-1,m-1,1-\alpha}.\tag{35}
\]

### 9.2 Two-Sided Variance-Ratio Test

For the point null that the variance ratio equals $\Delta_0$, the exact UMPU acceptance region is $w_1<W<w_2$. Writing $b_{r,s}$ for the Beta density, the cutoffs satisfy

\[
\int_{w_1}^{w_2}b_{(n-1)/2,(m-1)/2}(w)\,dw=1-\alpha,\tag{36}
\]

\[
\int_{w_1}^{w_2}w b_{(n-1)/2,(m-1)/2}(w)\,dw
=(1-\alpha)\frac{n-1}{m+n-2}.\tag{37}
\]

Transform $w_i$ by (34) to obtain cutoffs $c_i$ on the $F$ scale. Let $G,g$ be the CDF and density of $F_{n-1,m-1}$. The equivalent equations are

\[
G(c_2)-G(c_1)=1-\alpha,\qquad c_1g(c_1)=c_2g(c_2).\tag{38}
\]

To see the second equation directly, set $\gamma=\Delta_0\sigma_1^2/\sigma_2^2$. Then $\gamma F$ has the boundary $F$ law, and the acceptance probability is $G(\gamma c_2)-G(\gamma c_1)$. Its derivative at $\gamma=1$ is $c_2g(c_2)-c_1g(c_1)$, which unbiasedness requires to be zero. Conversely, under the boundary law $c g(c)=w(1-w)b_{(n-1)/2,(m-1)/2}(w)$; differentiate and integrate $w(1-w)b_{(n-1)/2,(m-1)/2}(w)$ and use the size equation to recover (37) from the second equation. The usual equal-tail $F$ test is not generally exact UMPU.

---

## 10. Two Normal Means with a Common Unknown Variance

Let $X_1,\ldots,X_m\overset{\mathrm{iid}}{\sim}N(a,\sigma^2)$ and $Y_1,\ldots,Y_n\overset{\mathrm{iid}}{\sim}N(b,\sigma^2)$ be independent samples. The natural parameter and statistic of interest are

\[
\theta=\frac{b-a}{\sigma^2/n+\sigma^2/m},\qquad U=\bar Y-\bar X.\tag{39}
\]

Take the nuisance statistic

\[
T=\left(m\bar X+n\bar Y,\ \sum_iX_i^2+\sum_jY_j^2\right).\tag{40}
\]

The corresponding nuisance natural parameters are $(ma+nb)/\{(m+n)\sigma^2\}$ and $-1/(2\sigma^2)$, giving the form (1). The pooled variance and Student statistic are

\[
S_p^2=\frac{\sum_i(X_i-\bar X)^2+\sum_j(Y_j-\bar Y)^2}{m+n-2},
\qquad
V=\frac{\bar Y-\bar X}{S_p\sqrt{1/n+1/m}}.\tag{41}
\]

Given $T$, the within-group residual sum of squares is the total squared length less the squared length in the grand-mean direction and $(mn/(m+n))U^2$, so $V$ is odd and strictly increasing in $U$. At $b=a$,

\[
V\sim t_{m+n-2},\qquad V\perp T.\tag{42}
\]

The one-sided UMPU test of $b\le a$ against $b>a$ rejects for

\[
V>t_{m+n-2,1-\alpha}.\tag{43}
\]

Conditional symmetry gives the two-sided UMPU rejection region for testing $b=a$ against $b\ne a$:

\[
|V|>t_{m+n-2,1-\alpha/2}.\tag{44}
\]

The common-variance assumption is essential. Welch's test addresses a different problem and does not inherit this exact UMPU result.

---

## 11. Direct Extensions to Normal Linear Models

Let $Y\sim N_n(X\beta,\sigma^2 I_n)$, where $X$ is an $n\times p$ matrix of full column rank and $p<n$. Orthogonal projection gives

\[
\widehat\beta=(X^{\mathsf T}X)^{-1}X^{\mathsf T}Y,\qquad
\frac{\mathrm{RSS}}{\sigma^2}\sim\chi^2_{n-p},\qquad
\widehat\beta\perp\mathrm{RSS}.\tag{45}
\]

For a single nonzero contrast $a^{\mathsf T}\beta=a_0$, under the null we have

\[
T_a=\frac{a^{\mathsf T}\widehat\beta-a_0}
{\widehat\sigma\sqrt{a^{\mathsf T}(X^{\mathsf T}X)^{-1}a}}
\sim t_{n-p},\qquad
\widehat\sigma^2=\frac{\mathrm{RSS}}{n-p}.\tag{46}
\]

The one- and two-sided tests use $T_a>t_{n-p,1-\alpha}$ and $|T_a|>t_{n-p,1-\alpha/2}$, respectively, with the one-sided alternative pointing toward larger contrasts. The conditional UMPU argument is the same: split the design space into the contrast direction and its orthogonal complement, then condition on the other fitted coordinates and on the combined squared length of the centered contrast component and the residual. Under the null the latter two components form a centered spherical normal vector, so $T_a$ is independent of the conditioning statistics, and the conditional contrast coordinate is symmetric about zero.

For $q$ linearly independent restrictions $C\beta=d$, under the null,

\[
F=\frac{(C\widehat\beta-d)^{\mathsf T}
[C(X^{\mathsf T}X)^{-1}C^{\mathsf T}]^{-1}
(C\widehat\beta-d)/q}{\mathrm{RSS}/(n-p)}
\sim F_{q,n-p}.\tag{47}
\]

This is the exact likelihood-ratio test in the normal linear model and the corresponding invariant test. If $q>1$, the alternatives are vector-valued and the one-parameter theorem does not justify labeling it UMPU. One-way ANOVA is the special case in which $C\beta=d$ encodes equality of group means.

---

## 12. Appendix: Normal Geometry and Proofs of Independence

### 12.1 One Sample: Mean Direction and Residual Subspace

Let $\mathbf 1=(1,\ldots,1)^{\mathsf T}$ and $P=\mathbf 1\mathbf 1^{\mathsf T}/n$. For $X\sim N_n(a\mathbf 1,\sigma^2 I_n)$,

\[
PX=\bar X\mathbf 1,\qquad (I-P)X=X-\bar X\mathbf 1,\qquad
\operatorname{Cov}(PX,(I-P)X)=\sigma^2 P(I-P)=0.
\]

The two vectors are jointly normal and uncorrelated, hence independent. In an orthonormal basis of the residual subspace of dimension $n-1$, the residual coordinates are independent $N(0,\sigma^2)$, so

\[
\frac{\|(I-P)X\|^2}{\sigma^2}
=\frac{\sum_i(X_i-\bar X)^2}{\sigma^2}\sim\chi^2_{n-1},
\qquad \|(I-P)X\|^2\perp\bar X.
\]

For the mean test at $a=a_0$, write $Z=(X-a_0\mathbf 1)/\sigma=R_0\Omega$, where $R_0=\|Z\|$ and $\Omega=Z/\|Z\|$. Spherical symmetry gives $R_0\perp\Omega$ and $R_0^2=T/\sigma^2$. Since (27) depends only on $\Omega$, we have $V\perp T$. Also,

\[
\frac{\sqrt n(\bar X-a_0)}{\sigma}\sim N(0,1),\qquad
\frac{(n-1)S^2}{\sigma^2}\sim\chi^2_{n-1}.
\]

They are independent, and their ratio with the usual degrees-of-freedom scaling has the $t_{n-1}$ law.

### 12.2 Two Sample Variances

Apply the one-sample projection separately to obtain variables independent of each other and of both sample means:

\[
A=\frac{(n-1)S_Y^2}{\sigma_2^2}\sim\chi^2_{n-1},\qquad
B=\frac{(m-1)S_X^2}{\sigma_1^2}\sim\chi^2_{m-1}.
\]

At $\sigma_2^2/\sigma_1^2=\Delta_0$, the ratio $W=A/(A+B)$ is Beta with parameters $(n-1)/2,(m-1)/2$ and is independent of $A+B$. The first nuisance statistic in (31) is $\sigma_1^2(A+B)+m\bar X^2+n\bar Y^2/\Delta_0$, and the other two are sample means, so $W\perp T$. Moreover,

\[
\frac{W/(n-1)}{(1-W)/(m-1)}=\frac{A/(n-1)}{B/(m-1)}.
\]

The right-hand side has the boundary $F_{n-1,m-1}$ law.

### 12.3 Two Sample Means, Pooled Residuals, and Spherical Symmetry

The contrast $\bar Y-\bar X$ has variance $\sigma^2(1/n+1/m)$. Its direction is orthogonal to the grand-mean direction $m\bar X+n\bar Y$ and to both within-group residual subspaces. The standardized contrast is independent of the pooled residual sum of squares divided by $\sigma^2$, which has a $\chi^2_{m+n-2}$ law. Their Student ratio has the $t_{m+n-2}$ law in (42).

To verify $V\perp T$, note that under $b=a$, the vector obtained by removing the grand-mean component is centered spherical normal on its orthogonal complement and is independent of the grand-mean coordinate. The statistic $V$ depends only on its direction, whereas (40) depends only on its radius and the grand-mean coordinate. The same symmetry makes the conditional contrast symmetric about zero.

### 12.4 General Linear Model

Let $P_X=X(X^{\mathsf T}X)^{-1}X^{\mathsf T}$. The vectors $P_XY$ and $(I-P_X)Y$ are jointly normal with zero covariance, hence independent. The first determines $\widehat\beta$, and the squared length of the second is $\mathrm{RSS}$. In an orthonormal basis of the residual subspace, $\mathrm{RSS}/\sigma^2$ is the sum of squares of $n-p$ independent standard normals. This proves (45), and standardizing a single normal contrast by the independent residual scale gives (46).

For $q$ restrictions, the quadratic form in the numerator of (47) divided by $\sigma^2$ has a $\chi_q^2$ law and is independent of the residual $\chi^2_{n-p}$ variable. Dividing each by its degrees of freedom and taking the ratio gives $F_{q,n-p}$.

---

## 13. A Proof Checklist for Conditional UMPU Tests

1. Verify parameter-independent support and that the required natural-parameter slices contain open sets.

2. Prove sufficiency of $(U,T)$ and verify completeness of $T$ in each boundary nuisance subfamily.

3. Derive the nuisance-free conditional law given $T=t$.

4. Verify the candidate's conditional size and, for a point null, the conditional moment equation.

5. Use completeness to show that every unbiased competitor must satisfy those same conditional equalities.

6. When changing to a pivot, verify monotonicity in $U$ given $T$.

7. Justify constant cutoffs using $V\perp T$ or an equivalent argument; monotonicity alone is insufficient.

8. For two-sided tests, an affine transformation preserves the moment equation. For a nonlinear pivot, verify the moment constraint separately, for example by conditional symmetry.
