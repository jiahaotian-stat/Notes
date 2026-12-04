# 第九章：最大似然、得分展开与分位数渐近理论

本章建立最大似然估计的大样本理论。相合性的核心是 KL 分离，渐近正态性的核心是得分函数展开。我们还将讨论观测信息、一步估计、样本分位数的渐近理论，以及一个把稳健初始估计与似然效率联系起来的 Cauchy 位置-尺度模型。

---

## 1. 为什么最大似然估计如此重要

设

\[
X_1,\ldots,X_n\overset{\mathrm{iid}}{\sim}P_\theta,
\]

其中 $P_\theta$ 关于共同测度 $\mu$ 的密度为 $p_\theta(x)=p(x;\theta)$。最大似然估计量定义为

\[
\widehat{\theta}_n\in\operatorname*{arg\,max}_{\theta\in\Theta}L_n(\theta),
\qquad
L_n(\theta)=\prod_{i=1}^n p(X_i;\theta).
\]

由于对数函数单调递增，这等价于

\[
\widehat{\theta}_n\in\operatorname*{arg\,max}_{\theta\in\Theta}\ell_n(\theta),
\qquad
\ell_n(\theta)=\sum_{i=1}^n\log p(X_i;\theta).
\]

最大似然估计的重要性主要体现在三个方面：

1. 它给出了一条一般估计原则：选择使观测数据最可能出现的参数值。

2. 在正则条件下，它具有相合性与渐近正态性。

3. 在正则参数模型中，它是渐近有效的，并达到 Fisher 信息逆所给出的界。

MLE 理论也是 M-估计、经验风险最小化、广义估计方程、变分估计以及其他基于优化的估计方法的基本原型。

---

## 2. 定义、得分方程与不变性

### 2.1 似然函数与得分函数

对观测数据 $x=(x_1,\ldots,x_n)$，似然函数与对数似然函数分别为

\[
L_n(\theta;x)=\prod_{i=1}^n p(x_i;\theta),
\]

\[
\ell_n(\theta;x)=\sum_{i=1}^n\log p(x_i;\theta).
\]

对 $k$ 维参数

\[
\theta=(\theta_1,\ldots,\theta_k)^{\mathsf T},
\]

得分向量定义为

\[
S_n(\theta)
=\frac{\partial}{\partial\theta}\ell_n(\theta)
=\sum_{i=1}^n\frac{\partial}{\partial\theta}\log p(X_i;\theta).
\]

内点处的 MLE 通常满足

\[
S_n(\widehat{\theta}_n)=0.
\]

当最大值出现在参数空间边界，或者似然函数不可微时，即使 MLE 存在，得分方程也可能不成立。因此，得分方程是寻找内点 MLE 的方法，而不是 MLE 的定义。

!!! info "定义 2.1（最大似然估计量）"

    若统计量 $\widehat{\theta}_n=\widehat{\theta}_n(X_1,\ldots,X_n)$ 满足

    \[
    L_n(\widehat{\theta}_n)\geq L_n(\theta),
    \qquad \forall\,\theta\in\Theta.
    \]

    则称其为最大似然估计量。

若最大值不存在，通常考虑满足下式的近似 MLE：

\[
\ell_n(\widehat{\theta}_n)
\geq
\sup_{\theta\in\Theta}\ell_n(\theta)-o_p(n).
\]

### 2.2 不变性

!!! success "命题 2.2（最大似然估计的不变性）"

    若 $\widehat{\theta}_n$ 是 $\theta$ 的 MLE，且 $\eta=g(\theta)$，则在诱导似然

    \[
    L_n^*(\eta)
    =
    \sup_{\theta:g(\theta)=\eta}L_n(\theta).
    \]

    下，$g(\widehat{\theta}_n)$ 是 $\eta$ 的 MLE。

??? proof "证明（点击展开）"

    因为 $\widehat{\theta}_n$ 最大化 $L_n(\theta)$，所以对任意 $\theta\in\Theta$，

    \[
    L_n(\widehat{\theta}_n)\geq L_n(\theta)
    \]

    成立。因此，在纤维 $g(\theta)=g(\widehat{\theta}_n)$ 上取得的上确界等于全局最大值，故 $g(\widehat{\theta}_n)$ 最大化 $L_n^*(\eta)$。$\square$

---

## 3. 似然方程的例子

### 3.1 Poisson 均值

设

\[
X_i\overset{\mathrm{iid}}{\sim}\operatorname{Poisson}(\lambda).
\]

对数似然函数为

\[
\ell_n(\lambda)
=
\sum_{i=1}^n
\left\{
-\lambda+X_i\log\lambda-\log(X_i!)
\right\}.
\]

得分方程为

\[
\frac{\partial}{\partial\lambda}\ell_n(\lambda)
=
-n+\frac{1}{\lambda}\sum_{i=1}^nX_i
=0.
\]

因此

\[
\widehat{\lambda}_n=\overline{X}_n.
\]

由不变性，当 $\overline{X}_n>0$ 时，$\log\lambda$ 的 MLE 为 $\log\overline{X}_n$。

### 3.2 指数分布的率参数

设

\[
X_i\overset{\mathrm{iid}}{\sim}\operatorname{Exp}(\lambda),
\]

其密度为

\[
p(x;\lambda)=\lambda e^{-\lambda x}\mathbf{1}_{\{x\geq0\}}.
\]

于是

\[
\ell_n(\lambda)
=
n\log\lambda-\lambda\sum_{i=1}^nX_i,
\]

从而

\[
\widehat{\lambda}_n=\frac{1}{\overline{X}_n}.
\]

该估计量是样本均值的光滑函数，因此其渐近分布可直接由 Delta 方法得到。

### 3.3 正态分布的均值与方差

设

\[
X_i\overset{\mathrm{iid}}{\sim}N(\mu,\sigma^2).
\]

对数似然函数为

\[
\ell_n(\mu,\sigma^2)
=
-\frac{n}{2}\log(2\pi)
-\frac{n}{2}\log\sigma^2
-\frac{1}{2\sigma^2}\sum_{i=1}^n(X_i-\mu)^2.
\]

相应的 MLE 为

\[
\widehat{\mu}_n=\overline{X}_n,
\]

\[
\widehat{\sigma}_n^2
=
\frac{1}{n}\sum_{i=1}^n(X_i-\overline{X}_n)^2.
\]

$\sigma^2$ 的 MLE 使用分母 $n$ 而不是 $n-1$。它是有偏的，但具有相合性。

---

## 4. 指数族：矩匹配与唯一性

考虑自然指数族

\[
p_\theta(x)
=
\exp\left\{
\theta^{\mathsf T}T(x)-A(\theta)
\right\}h(x),
\qquad
\theta\in\Theta\subset\mathbb{R}^k,
\]

其中 $\Theta$ 是开凸集，并且

\[
A(\theta)
=
\log\int_{\mathcal{X}}
e^{\theta^{\mathsf T}T(x)}h(x)\,\mathrm{d}\mu(x).
\]

对 i.i.d. 样本，

\[
\ell_n(\theta)
=
n\theta^{\mathsf T}\overline{T}_n
-nA(\theta)
+\sum_{i=1}^n\log h(X_i),
\]

其中

\[
\overline{T}_n
=
\frac{1}{n}\sum_{i=1}^nT(X_i).
\]

得分方程就是矩匹配方程

\[
\nabla\ell_n(\theta)
=
n\left\{
\overline{T}_n-\nabla A(\theta)
\right\}
=0,
\]

因为

\[
\nabla A(\theta)=E_\theta T(X).
\]

此外，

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

!!! success "命题 4.1（矩匹配与唯一性）"

    若对每个 $\theta\in\Theta$，$\operatorname{Var}_\theta\{T(X)\}$ 都正定，则对数似然函数严格凹。因此，似然方程

    \[
    \nabla A(\theta)=\overline{T}_n
    \]

    至多有一个解；若解存在，则它是 $\Theta$ 中唯一的 MLE。

??? proof "证明（点击展开）"

    对数似然的 Hessian 负定，因此 $\ell_n$ 严格凹。可微凹函数的驻点是全局最大值，而严格凹性保证最大值唯一。$\square$

!!! note "极小表示与可识别性"

    若 $T$ 的各个分量之间不存在仿射冗余，则称该表示是极小的。在正则自然指数族中，极小性等价于自然参数的可识别性，并蕴含 $\operatorname{Var}_\theta\{T(X)\}$ 正定。

解的存在性是另一个问题。上述命题只保证至多存在一个解，并保证存在时的唯一性，却不保证有限解必然存在。有限解存在当且仅当

\[
\overline{T}_n\in\nabla A(\Theta),
\]

即 $\overline{T}_n$ 属于均值参数空间。例如，若所有 Bernoulli 观测均为零，则自然参数的 MLE 趋向 $-\infty$，而不是在有限点取得。

---

## 5. 最大似然估计的相合性

定义经验准则函数

\[
M_n(\theta)
=
\frac{1}{n}\ell_n(\theta)
=
\frac{1}{n}\sum_{i=1}^n\log p(X_i;\theta),
\]

并在真实参数 $\theta_0$ 下定义总体准则函数

\[
M(\theta)
=
E_{\theta_0}\log p(X;\theta).
\]

### 5.1 KL 分离

!!! success "引理 5.1（期望对数似然在真实参数处唯一最大）"

    假设模型可识别，所有密度在共同支撑上为正，并且

    \[
    E_{\theta_0}
    \left|
    \log p(X;\theta_0)
    \right|
    <\infty.
    \]

    对任意使期望有定义的 $\theta\neq\theta_0$，

    \[
    E_{\theta_0}\log p(X;\theta)
    <
    E_{\theta_0}\log p(X;\theta_0).
    \]

    等价地，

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

??? proof "证明（点击展开）"

    由 Jensen 不等式，

    \[
    E_{\theta_0}
    \log
    \frac{p(X;\theta)}{p(X;\theta_0)}
    \leq
    \log
    E_{\theta_0}
    \frac{p(X;\theta)}{p(X;\theta_0)}.
    \]

    由于密度具有共同支撑，

    \[
    E_{\theta_0}
    \frac{p(X;\theta)}{p(X;\theta_0)}
    =
    \int p(x;\theta)\,\mathrm{d}\mu(x)
    =
    1.
    \]

    因而上式右端至多为零。Jensen 不等式取等号仅当 $p(X;\theta)/p(X;\theta_0)$ 在 $P_{\theta_0}$-几乎处处意义下为常数。这蕴含 $P_\theta=P_{\theta_0}$，再由可识别性得到 $\theta=\theta_0$。因此当 $\theta\neq\theta_0$ 时不等式严格成立。$\square$

### 5.2 Argmax 相合性

!!! success "定理 5.2（MLE 相合性：紧参数空间形式）"

    假设：

    1. 模型可识别；

    2. $\Theta$ 是紧集，或者似然函数能够以高概率局部化到某个紧邻域；

    3. $M(\theta)$ 在 $\theta_0$ 处取得唯一最大值；

    4. $M_n(\theta)$ 在 $\Theta$ 上依概率一致收敛到 $M(\theta)$。

    则任意满足

    \[
    M_n(\widehat{\theta}_n)
    \geq
    \sup_{\theta\in\Theta}M_n(\theta)-o_p(1)
    \]

    的近似最大化解都是相合的：

    \[
    \widehat{\theta}_n
    \overset{p}{\longrightarrow}
    \theta_0.
    \]

    若一致收敛几乎处处成立，则结论也几乎处处成立。

??? proof "证明思路（点击展开）"

    对任意 $\varepsilon>0$，唯一性与紧性给出分离条件

    \[
    M(\theta_0)
    >
    \sup_{\|\theta-\theta_0\|\geq\varepsilon}
    M(\theta).
    \]

    一致收敛以趋于一的概率把这一严格分离传递给 $M_n$。因此，近似最大化解不可能位于球

    \[
    \|\theta-\theta_0\|<\varepsilon.
    \]

    的外部。由于 $\varepsilon$ 任意，相合性得证。$\square$

这与最小距离估计相合性的结构相同：MLE 的相合性本质上是一个 argmax 定理。

---

## 6. 得分展开与渐近正态性

假设 $\theta_0$ 是 $\Theta\subset\mathbb{R}^k$ 的内点。定义单个观测的得分函数

\[
s_\theta(x)
=
\frac{\partial}{\partial\theta}
\log p(x;\theta),
\]

以及样本得分函数

\[
S_n(\theta)
=
\sum_{i=1}^ns_\theta(X_i).
\]

单个观测的 Fisher 信息为

\[
I(\theta)
=
E_\theta
\left\{
s_\theta(X)s_\theta(X)^{\mathsf T}
\right\}.
\]

在正则条件下，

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

!!! success "定理 6.1（MLE 的渐近正态性）"

    假设：

    1. $\theta_0$ 是参数空间的内点；

    2. 模型可识别且 $\widehat{\theta}_n$ 相合；

    3. 对数似然在 $\theta_0$ 的邻域内二次连续可微；

    4. $I(\theta_0)$ 有限且非奇异；

    5. Hessian 在 $\theta_0$ 邻域内满足一致大数定律。

    则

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

??? proof "利用得分展开的证明（点击展开）"

    对内点 MLE，

    \[
    0=S_n(\widehat{\theta}_n).
    \]

    在 $\theta_0$ 处作 Taylor 展开，得到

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

    其中 $\widetilde{\theta}_n$ 位于 $\widehat{\theta}_n$ 与 $\theta_0$ 之间。因此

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

    多元中心极限定理给出

    \[
    \frac{1}{\sqrt n}S_n(\theta_0)
    =
    \frac{1}{\sqrt n}
    \sum_{i=1}^ns_{\theta_0}(X_i)
    \overset{d}{\longrightarrow}
    N\{0,I(\theta_0)\}.
    \]

    相合性以及 Hessian 的一致大数定律给出

    \[
    -
    \frac{1}{n}
    \frac{\partial}{\partial\theta^{\mathsf T}}
    S_n(\widetilde{\theta}_n)
    \overset{p}{\longrightarrow}
    I(\theta_0).
    \]

    由 Slutsky 定理即得结论。$\square$

上述证明还给出了渐近线性表示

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

因此 MLE 的影响函数为

\[
\psi_{\theta_0}(x)
=
I(\theta_0)^{-1}s_{\theta_0}(x).
\]

---

## 7. 观测信息与标准误

观测信息定义为

\[
J_n(\theta)
=
-
\frac{\partial^2}{\partial\theta\partial\theta^{\mathsf T}}
\ell_n(\theta).
\]

在正则条件下，

\[
\frac{1}{n}J_n(\widehat{\theta}_n)
\overset{p}{\longrightarrow}
I(\theta_0).
\]

因此，$\widehat{\theta}_n$ 的近似协方差矩阵为

\[
\widehat{\operatorname{Cov}}
\left(
\widehat{\theta}_n
\right)
=
J_n(\widehat{\theta}_n)^{-1}.
\]

等价地，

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

对标量参数，通常的大样本 Wald 置信区间为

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

!!! note "方差估计方法的选择"

    观测信息、期望信息、三明治协方差估计以及 Bootstrap 标准误，都是对渐近线性展开所蕴含变异性的估计。具体选择取决于模型是否正确设定，以及估计方程是否基于似然。

---

## 8. 指数族 MLE：由矩匹配推导渐近分布

对

\[
p_\theta(x)
=
\exp
\left\{
\theta^{\mathsf T}T(x)-A(\theta)
\right\}h(x),
\]

得分方程为

\[
\nabla A(\widehat{\theta}_n)=\overline{T}_n.
\]

令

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

中心极限定理给出

\[
\sqrt n
\left\{
\overline{T}_n-m(\theta_0)
\right\}
\overset{d}{\longrightarrow}
N\{0,I(\theta_0)\}.
\]

Taylor 展开给出

\[
m(\widehat{\theta}_n)-m(\theta_0)
=
I(\widetilde{\theta}_n)
\left(
\widehat{\theta}_n-\theta_0
\right).
\]

由于 $m(\widehat{\theta}_n)=\overline{T}_n$，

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

结合相合性及 $I(\theta)$ 的连续性，得到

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

这一推导尤其直观：MLE 是样本充分统计量的光滑逆映射。

---

## 9. 一步最大似然估计

精确求解似然方程可能具有较高计算成本。求解 $S_n(\theta)=0$ 的 Newton-Raphson 迭代为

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

由于 Hessian 通常为负，也可等价地写成

\[
\theta^{(k+1)}
=
\theta^{(k)}
+
J_n(\theta^{(k)})^{-1}
S_n(\theta^{(k)}).
\]

!!! success "定理 9.1（一步 MLE）"

    假设 MLE 渐近正态性所需的正则条件成立。设初始估计量 $\widehat{\theta}_n^{(0)}$ 满足

    \[
    \sqrt n
    \left(
    \widehat{\theta}_n^{(0)}-\theta_0
    \right)
    =
    O_p(1).
    \]

    定义一步估计量

    \[
    \widehat{\theta}_n^{(1)}
    =
    \widehat{\theta}_n^{(0)}
    +
    J_n(\widehat{\theta}_n^{(0)})^{-1}
    S_n(\widehat{\theta}_n^{(0)}).
    \]

    则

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

    因此，从任意根号 $n$ 相合的初始值出发，只进行一次 Newton 迭代便可达到渐近有效性。

??? proof "证明思路（点击展开）"

    使用得分函数的积分型展开：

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

    乘以观测信息的逆后，初始估计误差的一阶主项相消。因此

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

    再由中心极限定理即可得到结论。$\square$

!!! info "实际意义"

    可以选取稳健或计算简单的估计量作为初始值，再用一次基于似然的修正达到一阶渐近效率。

---

## 10. 次序统计量与样本分位数

记

\[
X_{1:n}\leq X_{2:n}\leq\cdots\leq X_{n:n}
\]

为次序统计量。对 $0<p<1$，总体分位数与样本分位数定义为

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

### 10.1 次序统计量的分布

若 $F$ 连续且具有密度 $f$，则第 $k$ 个次序统计量的密度为

\[
f_{k:n}(x)
=
\frac{n!}{(k-1)!(n-k)!}
F(x)^{k-1}
\{1-F(x)\}^{n-k}
f(x).
\]

等价地，

\[
F(X_{k:n})
\sim
\operatorname{Beta}(k,n-k+1).
\]

当 $k/n\approx p$ 时，该变量集中在 $p$ 附近，因此 $X_{k:n}$ 集中在 $q_p$ 附近。

### 10.2 样本分位数的渐近正态性

!!! success "定理 10.1（样本分位数的渐近正态性）"

    假设 $F$ 在 $q_p$ 处可微，并且

    \[
    f(q_p)>0.
    \]

    则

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

一个重要的渐近线性表示是 Bahadur 展开：

\[
\widehat{q}_{n,p}-q_p
=
-
\frac{F_n(q_p)-p}{f(q_p)}
+
o_p(n^{-1/2}).
\]

等价地，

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

对多个分位数

\[
0<p_1<\cdots<p_m<1,
\]

有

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

其中，当 $i\leq j$ 时，

\[
\Lambda_{ij}
=
\frac{p_i(1-p_j)}
{f(q_{p_i})f(q_{p_j})},
\qquad
\Lambda_{ji}=\Lambda_{ij}.
\]

---

## 11. Cauchy 位置-尺度模型

设

\[
X_1,\ldots,X_n
\overset{\mathrm{iid}}{\sim}
\operatorname{Cauchy}(\mu,\sigma),
\qquad
\theta=(\mu,\sigma),
\]

其密度为

\[
p(x;\mu,\sigma)
=
\frac{1}{\pi\sigma}
\frac{1}
{1+\{(x-\mu)/\sigma\}^2},
\qquad
\sigma>0.
\]

Cauchy 分布的均值不存在，因此样本均值不适用，而分位数估计则十分自然。

### 11.1 Fisher 信息

得分函数的两个分量为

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

直接计算得到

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

因此，在 $\sqrt n$ 尺度下，有效估计量的渐近协方差为

\[
I(\theta)^{-1}
=
2\sigma^2I_2.
\]

### 11.2 基于分位数的初始估计量

对 Cauchy 分布，

\[
q_{1/2}=\mu,
\qquad
q_{3/4}-q_{1/4}=2\sigma.
\]

因此，一个自然的初始估计量为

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

由于 Cauchy 密度在中位数处满足

\[
f(\mu)=\frac{1}{\pi\sigma},
\]

样本中位数满足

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

联合分位数渐近理论给出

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

其渐近方差大于有效性基准 $2\sigma^2$，因为

\[
\frac{2\sigma^2}{\pi^2\sigma^2/4}
=
\frac{8}{\pi^2}
\approx
0.81.
\]

因此，分位数估计量稳健且根号 $n$ 相合，但没有达到完全渐近有效。

### 11.3 一步有效性改进

Cauchy 模型的似然方程为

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

它们通常没有闭式解。由于 $\widehat{\theta}_n^{(0)}$ 根号 $n$ 相合，定义

\[
\widehat{\theta}_n^{(1)}
=
\widehat{\theta}_n^{(0)}
+
J_n(\widehat{\theta}_n^{(0)})^{-1}
S_n(\widehat{\theta}_n^{(0)}).
\]

则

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

稳健分位数估计提供稳定的初始值，而一次似然修正带来渐近有效性。

---

## 12. 从 MLE 渐近理论到估计实践

得分展开给出了一套实际工作流程：

1. **估计参数。** 通过求解得分方程或数值最大化对数似然来计算 MLE。

2. **估计不确定性。** 计算

    $$
    J_n(\widehat{\theta}_n) = -\nabla^2\ell_n(\widehat{\theta}_n)
    $$

    并用 $J_n(\widehat{\theta}_n)^{-1}$ 作为协方差矩阵的估计。

3. **构造区间。** 对标量分量，

    $$
    \widehat{\theta}_{n,j} \pm z_{1-\alpha/2} \sqrt{ \left[ J_n(\widehat{\theta}_n)^{-1} \right]_{jj} }
    $$

    给出 Wald 区间。对光滑变换 $g(\theta)$，Delta 方法给出

    $$
    \sqrt{n} \left\{ g(\widehat{\theta}_n)-g(\theta_0) \right\} \overset{d}{\longrightarrow} N \left\{ 0, \nabla g(\theta_0)^{\mathsf T} I(\theta_0)^{-1} \nabla g(\theta_0) \right\}.
    $$


4. **诊断正则性。** 当参数位于边界、模型不可识别、模型为混合模型、信号较弱、似然不光滑、支撑依赖参数，或者参数维数随 $n$ 增长时，标准 MLE 渐近正态性可能失效。

5. **采用稳健初始值与一步修正。** 当似然难以优化或对异常值敏感时，可先求根号 $n$ 相合的稳健初始估计，再进行一次基于似然的 Newton 修正。

---

## 13. 本章总结

!!! success "核心结论"

    1. MLE 最大化似然或对数似然；得分方程只刻画可微似然的内点最优解。

    2. 在正则极小指数族中，得分方程就是矩匹配方程，严格凹性保证解的唯一性。

    3. 可识别性与 KL 分离确定总体准则的唯一最大值，一致收敛则把这一最大值传递给经验准则。

    4. 得分展开、中心极限定理与 Hessian 收敛共同给出渐近正态性；在 $\sqrt n$ 尺度下，渐近协方差为 $I(\theta_0)^{-1}$。

    5. 观测信息可用于构造渐近标准误与 Wald 区间。

    6. 从任意根号 $n$ 相合的初始估计出发，一次 Newton 迭代即可达到一阶似然效率。

    7. 样本分位数具有 Bahadur 展开与联合渐近正态性。

    8. 在 Cauchy 模型中，稳健的分位数估计量根号 $n$ 相合但并非有效；一次似然修正可以恢复渐近有效性。
