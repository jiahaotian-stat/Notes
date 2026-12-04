# 第十二章：Neyman–Pearson 引理、单调似然比与单侧 UMP 检验

课程：0611243 高等数理统计。主讲：Hanxuan Ye。

!!! note "术语：功效函数、第一类错误概率与检验大小"

    对 $H_0:\theta\le\theta_0$，$\beta_\phi(\theta)=P_\theta(\text{reject }H_0)$ 在整个参数空间上都称为功效函数；当 $\theta\le\theta_0$ 时，其值是该点的第一类错误概率。本章主定理中的最小化针对原假设内部的逐点第一类错误概率，不是检验大小：参与比较的检验在边界的拒绝概率均为 $\alpha$。这也不是第十三章所说的无偏性。

---

## 1. 作为决策问题的假设检验

设 $\mathcal P=\{P_\theta:\theta\in\Theta\}$，考虑

\[
H_0:\theta\in\Theta_0\qquad\text{versus}\qquad H_1:\theta\in\Theta_1.
\]

检验是可测函数 $\phi:\mathcal X\to[0,1]$。观测 $X=x$ 后，以概率 $\phi(x)$ 拒绝 $H_0$。非随机化检验仅取 0 和 1。功效函数、检验大小分别为

\[
\beta_\phi(\theta)=E_\theta\phi(X),\qquad \operatorname{size}(\phi)=\sup_{\theta\in\Theta_0}\beta_\phi(\theta).
\]

在 $\Theta_0$ 上，$\beta_\phi$ 表示第一类错误概率；在 $\Theta_1$ 上，它表示功效。若检验大小不超过 $\alpha$，则称其为水平 $\alpha$ 的检验。

!!! info "定义（一致最强检验）"

    若水平 $\alpha$ 的检验 $\phi$ 对任意其他水平 $\alpha$ 的检验 $\psi$ 都满足以下不等式，则称 $\phi$ 为一致最强（UMP）检验。这里“一致”要求同一个检验在复合备择的每个参数点都最强。

    \[
    \beta_\psi(\theta)\le\beta_\phi(\theta),\qquad \theta\in\Theta_1.
    \]

---

## 2. Neyman–Pearson 引理：简单假设对简单假设

设 $P_0,P_1$ 关于共同支配测度 $\mu$ 的密度为 $f_0,f_1$，检验 $H_0:P=P_0$ 对 $H_1:P=P_1$。用扩展似然比 $L=f_1/f_0$：当 $f_0=0<f_1$ 时取 $+\infty$，当二者都为零时任意定义。

!!! success "定理 1（Neyman–Pearson 引理）"

    对每个 $\alpha\in[0,1]$，存在临界值 $k\in[0,\infty]$ 与满足 $E_0\phi=\alpha$ 的检验。对有限 $k$，其形式为

    \[
    \phi(x)=\begin{cases}1,& f_1(x)>kf_0(x),\\0,& f_1(x)<kf_0(x),\end{cases}\tag{NP}
    \]

    在等号集合上可随机化。这样的检验在所有满足 $E_0\psi\le\alpha$ 的检验中最强。在通常的非退化条件下，反之亦然；两个精确大小的最强检验只能在似然比边界或零测集上不同。如果边界在两个假设下都为零概率，则最强检验本质唯一。

??? proof "证明（点击展开）"

    对 $0<\alpha<1$，选取 $k$ 满足 $P_0(L>k)\le\alpha\le P_0(L\ge k)$。若 $P_0(L=k)>0$，令

    \[
    \gamma=\frac{\alpha-P_0(L>k)}{P_0(L=k)},\qquad \phi=\mathbf 1\{L>k\}+\gamma\mathbf 1\{L=k\}.
    \]

    若边界概率为零，则不需要随机化。$f_0=0<f_1$ 的部分可全部拒绝而不增加大小。端点 $\alpha=0$ 时只拒绝这一部分（忽略共同零测集），$\alpha=1$ 时处处拒绝。

    对任何 $E_0\psi\le\alpha$ 的检验，有限 $k$ 下逐点有 $(\phi-\psi)(f_1-kf_0)\ge0$。积分得到

    \[
    E_1\phi-E_1\psi=\int(\phi-\psi)f_1\,\mathrm d\mu\ge k\int(\phi-\psi)f_0\,\mathrm d\mu=k(E_0\phi-E_0\psi)\ge0.
    \]

    若另一最强检验 $\widetilde\phi$ 也用满大小 $\alpha$，则

    \[
    0=(E_1\phi-E_1\widetilde\phi)-k(E_0\phi-E_0\widetilde\phi)=\int(\phi-\widetilde\phi)(f_1-kf_0)\,\mathrm d\mu.
    \]

    被积函数非负，在边界之外只要两检验不同就严格为正，因此两检验在边界之外几乎处处相同。

    最后，若一个最强检验的功效小于 1 且大小小于 $\alpha$，则存在某个整数 $m$，使得 $A_m=\{\widetilde\phi\le1-1/m\}$ 的 $P_1$ 概率为正。在 $A_m$ 上将拒绝概率增加一个充分小的常数，可在不超过 $\alpha$ 的同时严格提高功效，矛盾。因此，功效尚未达到 1 的最强检验必须用满大小。$\square$

!!! success "推论 2（与常数检验的比较）"

    精确水平 $a$ 的 Neyman–Pearson 检验在备择下功效至少为 $a$。若 $0<a<1$ 且 $P_0\ne P_1$，则功效严格大于 $a$。

??? proof "证明（点击展开）"

    常数检验 $\psi\equiv a$ 的大小与功效均为 $a$。若达到等号，此检验也最强。由上面的等号条件，因它处处严格介于 0 与 1，必有 $f_1=kf_0$ 几乎处处。积分得 $k=1$，从而 $P_0=P_1$。$\square$

---

## 3. 热身例子：正态均值的简单假设检验

设 $X_1,\ldots,X_n$ 独立同分布于 $N(\theta,\sigma^2)$，$\sigma^2$ 已知。对 $\theta_1>\theta_0$，

\[
\log\frac{f_{\theta_1}(X)}{f_{\theta_0}(X)}=\frac{n(\theta_1-\theta_0)}{\sigma^2}\bar X-\frac{n(\theta_1^2-\theta_0^2)}{2\sigma^2}.
\]

该式随 $\bar X$ 递增。水平 $\alpha$ 的最强检验及其在任意 $\theta$ 处的功效为

\[
\bar X>\theta_0+\frac{\sigma}{\sqrt n}z_{1-\alpha}.
\]

\[
\beta(\theta)=1-\Phi\!\left(z_{1-\alpha}-\frac{\sqrt n(\theta-\theta_0)}{\sigma}\right).
\]

临界值不依赖于具体的 $\theta_1>\theta_0$，因此针对一个简单备择最强的检验，也有可能对整个右侧备择一致最强。

---

## 4. 单调似然比

!!! info "定义 4.1（单调似然比，MLR）"

    对参数族 $\{f_\theta:\theta\in\Theta\subseteq\mathbb R\}$，若任意 $\theta_b>\theta_a$ 都存在非减函数 $g_{a,b}$，使似然比在相关支撑上满足下式（必要时采用扩展似然比），则称该族在实值统计量 $T$ 上具有 MLR。另假定不同参数对应不同分布。

    \[
    \frac{f_{\theta_b}(x)}{f_{\theta_a}(x)}=g_{a,b}\{T(x)\}.
    \]

因此，较大的 $T$ 是支持较大 $\theta$ 的更强证据。对单参数指数族 $f_\theta(x)=C(\theta)\exp\{Q(\theta)T(x)\}h(x)$，若 $Q$ 严格递增，则

\[
\frac{f_{\theta_b}(x)}{f_{\theta_a}(x)}=\frac{C(\theta_b)}{C(\theta_a)}\exp\!\left([Q(\theta_b)-Q(\theta_a)]T(x)\right),
\]

该似然比随 $T$ 递增。

### 4.1 MLR 如何化简似然比检验

固定 $\theta_b>\theta_a$。Neyman–Pearson 按 $L_{a,b}(x)=g_{a,b}\{T(x)\}$ 排序。若阈值检验在 $P_{\theta_a}$ 下的拒绝概率严格介于 0 与 1，则可取有限的似然比临界值 $k=g_{a,b}(c)$。下式在 $L_{a,b}>k$ 时拒绝、在 $L_{a,b}<k$ 时接受，故具有 Neyman–Pearson 形式。

\[
\phi_{c,\gamma}(x)=\mathbf 1\{T(x)>c\}+\gamma\mathbf 1\{T(x)=c\}.\tag{1}
\]

若 $g_{a,b}$ 严格递增，两种阈值比较完全等价；若有平坦区间，按 $T$ 设阈值仍是一个最强选择，其他最强检验可在似然比并列集合上不同。这里讨论的是简单假设对的 Neyman–Pearson 检验；复合问题的广义似然比是另一项计算，并非主定理的必要条件。

---

## 5. 主定理：单侧 UMP 的四个结论

考虑右侧检验

\[
H_0:\theta\le\theta_0\qquad\text{versus}\qquad H_1:\theta>\theta_0.\tag{2}
\]

给定 $\alpha\in(0,1)$，选取 $c$ 满足下式第一个条件；若 $P_{\theta_0}(T=c)>0$，按第二式选取 $\gamma$，否则无需随机化。由此，式 (1) 的检验满足 $\beta_\phi(\theta_0)=\alpha$。

\[
P_{\theta_0}(T>c)\le\alpha\le P_{\theta_0}(T\ge c),\qquad \gamma=\frac{\alpha-P_{\theta_0}(T>c)}{P_{\theta_0}(T=c)}.
\]

!!! success "定理 3（MLR 下的单侧 UMP 定理）"

    假设模型在 $T$ 上具有 MLR，且不同参数对应不同分布。则有以下四个结论。

    **(1) 功效单调性。** 任意形如 (1) 的上尾阈值检验的功效函数非减，并在 $\{\theta\in\Theta:0<\beta_\phi(\theta)<1\}$ 上严格递增。

    **(2) 存在性与一致最强性。** 对每个 $\alpha\in(0,1)$，可选取使 $\beta_\phi(\theta_0)=\alpha$ 的上尾检验。它的大小为 $\alpha$，且是 (2) 的水平 $\alpha$ UMP 检验。

    **(3) 原假设内部的逐点最小性。** 若 $\beta_\psi(\theta_0)=\alpha$，则

    \[
    \beta_\phi(\theta)\le\beta_\psi(\theta),\qquad \theta<\theta_0.\tag{3}
    \]

    因此，在边界拒绝概率相同的检验中，$\phi$ 在每个内部原假设点都最小化第一类错误概率。

    **(4) 本质唯一性。** 若对每个 $\theta_1>\theta_0$ 和每个有限 $k\ge0$ 都有

    \[
    P_{\theta_1}\{f_{\theta_1}(X)=kf_{\theta_0}(X)\}=0.\tag{4}
    \]

    则对满足 $\beta_\psi(\theta_0)=\alpha$ 的 $\psi$，在每个 $\theta_1>\theta_0$ 处，要么 $\beta_\psi(\theta_1)<\beta_\phi(\theta_1)$，要么 $\psi=\phi$ 在 $P_{\theta_1}$ 下几乎处处成立。

??? proof "证明（点击展开）"

    **(1)** 固定 $\theta_a<\theta_b$，记 $a=\beta_\phi(\theta_a)$。若 $0<a<1$，由 MLR，$\phi$ 是 $P_{\theta_a}$ 对 $P_{\theta_b}$ 的精确水平 $a$ Neyman–Pearson 检验。与常数检验比较，$\beta_\phi(\theta_b)\ge a$；由推论 2 及分布互异，实际上严格大于 $a$。若 $a=0$，非减性显然；若 $a=1$，接受概率只能集中在 $P_{\theta_a}$ 零测部分，而 MLR 将 $P_{\theta_b}$ 的新增支撑排在拒绝端，故 $\beta_\phi(\theta_b)=1$。

    **(2)** 分位数构造保证 $\beta_\phi(\theta_0)=\alpha$，由 (1) 的单调性，

    \[
    \sup_{\theta\le\theta_0}\beta_\phi(\theta)=\beta_\phi(\theta_0)=\alpha.
    \]

    对每个 $\theta_1>\theta_0$，MLR 使 $\phi$ 成为 $P_{\theta_0}$ 对 $P_{\theta_1}$ 的最强检验。任意水平 $\alpha$ 的竞争检验满足 $\beta_\psi(\theta_0)\le\alpha$，故 $\beta_\psi(\theta_1)\le\beta_\phi(\theta_1)$。临界值只在 $\theta_0$ 校准，所以同一个 $\phi$ 对所有 $\theta_1>\theta_0$ 都最强。

    **(3)** 固定 $\theta<\theta_0$。令 $q=1-\phi$、$\widetilde q=1-\psi$，两者在 $P_{\theta_0}$ 下的期望均为 $1-\alpha$。由于 $f_\theta/f_{\theta_0}$ 随 $T$ 非增，下尾规则 $q$ 是检验 $P_{\theta_0}$ 对 $P_\theta$ 的最强检验。故

    \[
    E_\theta(1-\psi)=E_\theta\widetilde q\le E_\theta q=E_\theta(1-\phi).
    \]

    这等价于 (3)。

    **(4)** 固定 $\theta_1>\theta_0$。若 $\psi$ 与 $\phi$ 在该点功效相同，则 $\psi$ 也是此简单假设对的精确水平 $\alpha$ 最强检验。Neyman–Pearson 的等号条件表明两者只能在似然比边界或共同零测集上不同；由 (4)，边界在 $P_{\theta_1}$ 下为零概率。否则，功效不等式严格成立。$\square$

!!! note "左侧版本"

    对 $H_0:\theta\ge\theta_0$ 与 $H_1:\theta<\theta_0$，改为在 $T$ 较小时拒绝，仍在 $\theta_0$ 校准，功效函数非增。上述四个结论均有相应的对称形式。

---

## 6. 核心例子

### 6.1 已知方差的正态均值

设 $X_i$ 独立同分布于 $N(\theta,\sigma^2)$。联合分布族在 $T=\sum_i X_i$ 上具有 MLR。检验 (2) 的水平 $\alpha$ UMP 拒绝域是

\[
\frac{\sqrt n(\bar X-\theta_0)}{\sigma}>z_{1-\alpha}.
\]

第 3 节的功效函数严格递增，从 0 趋向 1；原假设下最大拒绝概率出现在边界 $\theta_0$。

### 6.2 二项模型与精确随机化

设 $X_i$ 独立同分布于 $\operatorname{Bernoulli}(\theta)$，则 $T=\sum_i X_i\sim\operatorname{Binomial}(n,\theta)$。对 $0<\theta_a<\theta_b<1$，

\[
\frac{f_{\theta_b}(t)}{f_{\theta_a}(t)}=\left(\frac{1-\theta_b}{1-\theta_a}\right)^n\left\{\frac{\theta_b(1-\theta_a)}{\theta_a(1-\theta_b)}\right\}^t.
\]

该比值随 $t$ 递增。精确 UMP 检验在 $T>c$ 时拒绝，在 $T<c$ 时接受，在 $T=c$ 时以概率 $\gamma$ 拒绝，满足

\[
P_{\theta_0}(T>c)+\gamma P_{\theta_0}(T=c)=\alpha.
\]

不用随机化时，可以选取满足 $P_{\theta_0}(T\ge c)\le\alpha$ 的最小整数 $c$，并在 $T\ge c$ 时拒绝。这样保证水平不超过 $\alpha$，但通常不能用满 $\alpha$。

### 6.3 指数寿命模型

设 $X_i$ 独立同分布于尺度参数为 $\theta$ 的指数分布。联合密度为

\[
f_\theta(x_1,\ldots,x_n)=\theta^{-n}\exp\!\left(-\frac{\sum_i x_i}{\theta}\right)\prod_i\mathbf 1\{x_i>0\}.
\]

对 $\theta_b>\theta_a$，似然比随 $T=\sum_i X_i$ 递增，因此 (2) 的 UMP 检验在 $T$ 较大时拒绝。在 $\theta_0$ 下，$2T/\theta_0\sim\chi^2_{2n}$，所以拒绝域为

\[
\frac{2T}{\theta_0}>\chi^2_{2n,1-\alpha}.
\]

---

## 7. 选读：支撑依赖参数

设 $X_i$ 独立同分布于 $\operatorname{Uniform}(0,\theta)$。虽然支撑依赖于 $\theta$，但对 $\theta_b>\theta_a$，扩展似然比随 $X_{(n)}=\max_i X_i$ 非减：在小支撑内为常数，在新增支撑上为 $+\infty$。因此 (2) 的 UMP 检验在下式成立时拒绝：

\[
X_{(n)}>\theta_0(1-\alpha)^{1/n}.
\]

由 $P_\theta(X_{(n)}\le x)=(x/\theta)^n$（$0\le x\le\theta$），当 $\theta>\theta_0$ 时功效为

\[
\beta(\theta)=1-(1-\alpha)\left(\frac{\theta_0}{\theta}\right)^n.
\]

这个例子说明了扩展似然比约定的作用。

---

## 8. 定理的适用边界

在双侧备择中，较大的 $T$ 对 $\theta>\theta_0$ 最优，而较小的 $T$ 对 $\theta<\theta_0$ 最优。通常不存在一个非平凡检验可以同时在两个方向上达到 Neyman–Pearson 最优性。第十三章将讨论一致最强无偏检验与双尾构造。
