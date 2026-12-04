# 第十一章：经验似然与非参数似然

课程：0611243 高等数理统计。主讲：Hanxuan Ye。

本章从分布空间上的似然出发，讨论矩约束如何改变经验分布、降低一阶方差并产生 Wilks 型极限。最后从右删失似然推导 Kaplan–Meier 估计量。

---

## 1. 分布空间上的似然

设 $X_1,\ldots,X_n$ 独立同分布于 $\mathbb R^d$ 上的分布 $F$。对观测 $x_1,\ldots,x_n$，在所有分布 $G$ 上考虑点质量似然

\[
L(G)=\prod_{i=1}^n P_G\{x_i\}.\tag{1}
\]

若真实分布连续，则它给每个观测点的质量为零；但在所有分布上，最大化解是离散分布。

!!! success "定理 1（无约束非参数最大似然估计）"

    经验分布 $F_n$ 最大化 (1)。若相异观测值为 $z_1,\ldots,z_K$，重复次数为 $n_1,\ldots,n_K$，则最大化的点质量为

    \[
    P_{\widehat G}\{z_j\}=\frac{n_j}{n},\qquad j=1,\ldots,K.
    \]

??? proof "证明（点击展开）"

    令 $p_j=P_G\{z_j\}$、$c=\sum_jp_j\le1$。则 $L(G)=\prod_j p_j^{n_j}$。对固定 $c>0$，在 $\sum_jp_j=c$ 下最大化 $\sum_jn_j\log p_j$，一阶条件和严格凹性给出唯一解 $p_j=cn_j/n$。代回后似然随 $c$ 严格增加，故 $c=1$，恰得 $F_n$。 $\square$

---

## 2. 矩约束下的经验似然

设已知总体矩条件

\[
E\{u(X)\}=0,\qquad u:\mathbb R^d\to\mathbb R^s.\tag{2}
\]

经验似然在观测索引上分配权重；相同观测值的权重可加总为该点的质量。所求优化问题为

\[
\max_{p_1,\ldots,p_n}\sum_{i=1}^n\log p_i,\qquad p_i>0,\quad \sum_{i=1}^np_i=1,\quad \sum_{i=1}^np_i u(X_i)=0.\tag{3}
\]

### 2.1 可行性的几何刻画

存在全为正的可行权重，当且仅当

\[
0\in\operatorname{ri}\operatorname{conv}\{u(X_1),\ldots,u(X_n)\}.\tag{4}
\]

这里相对内部是在样本矩向量的仿射张成空间中取的。只要求属于凸包允许零权重，此时零点可能处在相对边界，无法得到有限的对数似然。若 (2) 成立且 $u(X)$ 在每个方向上非退化，则 (4) 的概率趋于一。

### 2.2 拉格朗日乘子与隐含概率

记 $u_i=u(X_i)$。拉格朗日一阶条件给出

\[
\widehat p_i=\frac{1}{n(1+\lambda_n^{\mathsf T}u_i)}.\tag{5}
\]

\[
0=\frac1n\sum_{i=1}^n\frac{u_i}{1+\lambda_n^{\mathsf T}u_i},\qquad 1+\lambda_n^{\mathsf T}u_i>0\quad(i=1,\ldots,n).\tag{6}
\]

若给两个约束的乘子分别记为 $\gamma$ 和 $\beta$，则一阶条件为 $1/p_i=\gamma+\beta^{\mathsf T}u_i$。乘以 $p_i$ 再求和得 $\gamma=n$，故可取 $\lambda_n=\beta/n$。反过来，(6) 与恒等式 $1/(1+x)=1-x/(1+x)$ 保证 (5) 的权重和为一。约束经验分布函数为

\[
\widehat F(t)=\sum_{i=1}^n\widehat p_i\mathbf 1\{X_i\le t\}.\tag{7}
\]

当 $d>1$ 时，$X_i\le t$ 按坐标解释。

---

## 3. 乘子的渐近阶与展开

记 $\bar u_n=n^{-1}\sum_i u_i$、$U=E(u_i u_i^{\mathsf T})=\operatorname{Var}\{u(X)\}$。

!!! success "定理 2（乘子展开）"

    假设 (2) 成立，$U$ 正定，对某个 $\eta>0$ 有 $E\|u(X)\|^{2+\eta}<\infty$，且 (4) 以趋于一的概率成立。则 (6) 的解满足

    \[
    \lambda_n=O_p(n^{-1/2}),\qquad \lambda_n=U^{-1}\bar u_n+o_p(n^{-1/2}).\tag{8}
    \]

??? proof "证明思路（点击展开）"

    凹函数 $q_n(\lambda)=n^{-1}\sum_i\log(1+\lambda^{\mathsf T}u_i)$ 的梯度即 (6) 中的样本平均。在椭球面 $\lambda=MU^{-1/2}a/\sqrt n$、$\|a\|=1$ 上，

    \[
    n\{q_n(\lambda)-q_n(0)\}=Ma^{\mathsf T}U^{-1/2}\sqrt n\,\bar u_n-\tfrac12M^2+o_p(1).
    \]

    余项对 $a$ 一致。固定充分大的 $M$，负二次项以任意高的概率支配线性项，凹性使最大化解位于椭球内部，从而 $\lambda_n=O_p(n^{-1/2})$。再展开 (6) 得 $0=\bar u_n-U\lambda_n+o_p(n^{-1/2})$。余项细节见第 8 节。

---

## 4. 约束经验分布函数

对固定 $t$，定义 $W(t)=E\{u(X)\mathbf 1(X\le t)\}$。展开权重 (5)，再用大数定律和定理 2，得到

\[
\widehat F(t)-F(t)=F_n(t)-F(t)-\lambda_n^{\mathsf T}\frac1n\sum_{i=1}^n u_i\mathbf 1(X_i\le t)+o_p(n^{-1/2}).
\]

\[
\widehat F(t)-F(t)=F_n(t)-F(t)-\bar u_n^{\mathsf T}U^{-1}W(t)+o_p(n^{-1/2}).
\]

\[
\widehat F(t)-F(t)=\frac1n\sum_{i=1}^n\left\{\mathbf 1(X_i\le t)-F(t)-u_i^{\mathsf T}U^{-1}W(t)\right\}+o_p(n^{-1/2}).\tag{9}
\]

!!! success "定理 3（有限维极限）"

    对固定 $t_1,\ldots,t_m$，记 $W$ 为以 $W(t_j)$ 为第 $j$ 列的 $s\times m$ 矩阵，则

    \[
    \sqrt n\,\bigl(\widehat F(t_j)-F(t_j)\bigr)_{j=1}^m\xrightarrow{d}N(0,\Sigma_u).
    \]

    \[
    \Sigma_u=\Sigma-W^{\mathsf T}U^{-1}W,\qquad \Sigma_{ij}=F(t_i\wedge t_j)-F(t_i)F(t_j).\tag{10}
    \]

??? proof "证明（点击展开）"

    对 (9) 的 $m$ 个影响函数应用多元中心极限定理。任意两个影响函数的协方差为

    \[
    \operatorname{Cov}\{\mathbf 1(X\le t_i),\mathbf 1(X\le t_j)\}-W(t_i)^{\mathsf T}U^{-1}W(t_j).
    \]

    这正是 (10) 的对应元素。$\square$

!!! note "投影解释"

    调整项 $u^{\mathsf T}U^{-1}W(t)$ 是中心化指标函数 $\mathbf 1(X\le t)-F(t)$ 在已知矩函数张成空间上的线性投影。因为 $W^{\mathsf T}U^{-1}W$ 半正定，矩约束不会增大一阶协方差。

---

## 5. 经验似然的 Wilks 定理

按第 2 节的索引权重定义，无约束似然为 $n^{-n}$，故 (2) 下的似然比为

\[
R=\prod_{i=1}^n(n\widehat p_i)=\prod_{i=1}^n(1+\lambda_n^{\mathsf T}u_i)^{-1}.\tag{11}
\]

!!! success "定理 4（Wilks 现象）"

    在定理 2 的假设下，

    \[
    -2\log R\xrightarrow{d}\chi_s^2.\tag{12}
    \]

??? proof "证明（点击展开）"

    由矩条件有 $\max_i\|u_i\|/\sqrt n\xrightarrow{p}0$，再由 $\lambda_n=O_p(n^{-1/2})$ 得 $\max_i|\lambda_n^{\mathsf T}u_i|\xrightarrow{p}0$。令 $U_n=n^{-1}\sum_i u_i u_i^{\mathsf T}$，统一展开 (11) 得

    \[
    -2\log R=2n\lambda_n^{\mathsf T}\bar u_n-n\lambda_n^{\mathsf T}U_n\lambda_n+o_p(1).
    \]

    乘子方程给出 $\bar u_n=U_n\lambda_n+o_p(n^{-1/2})$。结合 (8) 与 $U_n\xrightarrow{p}U$ 得

    \[
    -2\log R=n\bar u_n^{\mathsf T}U^{-1}\bar u_n+o_p(1).
    \]

    由 $\sqrt n\,\bar u_n\xrightarrow{d}N(0,U)$，右侧二次型趋于 $\chi_s^2$。$\square$

对矩泛函 $\theta=E\{a(X)\}\in\mathbb R^s$，定义

\[
R(\theta)=\max\left\{\prod_{i=1}^n(np_i):p_i\ge 0,\ \sum_i p_i=1,\ \sum_i p_i a(X_i)=\theta\right\}.
\]

若约束不可行，约定 $R(\theta)=0$。在定理 4 的条件下反演检验，得到渐近 $1-\alpha$ 置信域

\[
\{\theta:-2\log R(\theta)\le\chi^2_{s,1-\alpha}\}.\tag{13}
\]

与 Wald 椭球不同，该区域不会越出观测到的 $a(X_i)$ 的凸包；一对一重参数化时，只需对同一个置信域作相应变换。

---

## 6. 估计方程与过度识别

设真实参数 $\theta_0$ 满足

\[
E\{m(X,\theta_0)\}=0,\qquad m(X,\theta)\in\mathbb R^{p+q},\quad \theta\in\mathbb R^p.\tag{14}
\]

对固定 $\theta$ 定义如下经验似然比，令 $\widetilde\theta$ 为其最大化解。

\[
R(\theta)=\max\left\{\prod_{i=1}^n(np_i):p_i\ge 0,\ \sum_i p_i=1,\ \sum_i p_i m(X_i,\theta)=0\right\}.
\]

!!! success "定理 5（剖面经验似然）"

    在经验似然展开的正则与矩条件下，假设局部可识别，矩函数二次可微且有可积包络，所取最大化解是相合的局部解。记

    \[
    G=E\!\left\{\frac{\partial m(X,\theta_0)}{\partial\theta^{\mathsf T}}\right\},\qquad \Omega=E\{m(X,\theta_0)m(X,\theta_0)^{\mathsf T}\}.
    \]

    若 $G$ 的列秩为 $p$，且 $\Omega$ 正定，则

    \[
    -2\log\frac{R(\theta_0)}{R(\widetilde\theta)}\xrightarrow{d}\chi_p^2,\qquad -2\log R(\widetilde\theta)\xrightarrow{d}\chi_q^2.\tag{15}
    \]

    \[
    \sqrt n(\widetilde\theta-\theta_0)\xrightarrow{d}N\!\left(0,(G^{\mathsf T}\Omega^{-1}G)^{-1}\right).\tag{16}
    \]

第一个统计量用于构造 $p$ 维参数的置信域，第二个统计量用于检验 $q$ 个过度识别约束。渐近协方差与最优加权 GMM 相同，但经验似然直接给出校准后的概率权重与剖面似然比，不需要另选一个二次准则。二次展开与投影推导见第 9 节。

---

## 7. 右删失与 Kaplan–Meier 估计

设 $T_i$ 为失效时间，$C_i$ 为与之独立的删失时间，观测到 $Z_i=\min(T_i,C_i)$ 与 $\Delta_i=\mathbf 1\{T_i\le C_i\}$。去掉只涉及删失分布的因子后，失效分布 $F$ 的似然为

\[
L(F)\propto\prod_{i=1}^n\{dF(Z_i)\}^{\Delta_i}\{1-F(Z_i)\}^{1-\Delta_i}.\tag{17}
\]

令 $t_1<\cdots<t_K$ 为相异观测失效时刻，$d_j$ 为 $t_j$ 处的失效数，$Y_j$ 为该时刻之前的风险集人数，$q_j=P(T=t_j\mid T\ge t_j)$ 为离散风险增量。最大化非参数似然时，可令 $F$ 在这些失效时刻跳跃，剩余质量放在最后一次观测之后。这里 $dF(t_j)$ 是跳跃质量，不是密度值。对观测时间范围内的 $z$，

\[
dF(t_j)=q_j\prod_{\ell<j}(1-q_\ell),\qquad 1-F(z)=\prod_{t_\ell\le z}(1-q_\ell).
\]

因此，若个体在 $t_j$ 失效，其似然贡献为第一式；若在 $Z_i$ 删失，则为第二式。

\[
L_i=q_j\prod_{\ell<j}(1-q_\ell)\qquad(\Delta_i=1,\ Z_i=t_j).
\]

\[
L_i=\prod_{t_\ell\le Z_i}(1-q_\ell)\qquad(\Delta_i=0).
\]

将所有个体的贡献相乘，并按失效时刻整理：$d_j$ 人贡献 $q_j$，风险集中的其余 $Y_j-d_j$ 人贡献 $1-q_j$。因此

\[
L(F)\propto\prod_{j=1}^K q_j^{d_j}(1-q_j)^{Y_j-d_j}.
\]

分别最大化得到 $\widehat q_j=d_j/Y_j$，进而得到 Kaplan–Meier 乘积极限估计量：

\[
\widehat S(t)=\prod_{t_j\le t}\left(1-\frac{d_j}{Y_j}\right),\qquad \widehat F(t)=1-\widehat S(t).\tag{18}
\]

该公式允许并列时间。若同一记录时刻既有失效也有删失，通常约定先处理失效，因而同一时刻删失的个体仍计入该时刻的风险集。

!!! note "最后观测时间之后的尾部"

    若最后观测是删失且生存曲线仍为正，有限时间似然不能确定剩余质量在最后观测之后如何分布。可把剩余质量放在 $+\infty$；这样，Kaplan–Meier 曲线在有限实数轴上对应可能亏损的分布函数。

---

## 8. 乘子展开的余项细节

有限的 $(2+\eta)$ 阶矩结合并集界、大数定律给出

\[
\max_{1\le i\le n}\frac{\|u_i\|}{\sqrt n}\xrightarrow{p}0,\qquad U_n=\frac1n\sum_{i=1}^n u_i u_i^{\mathsf T}\xrightarrow{p}U.\tag{19}
\]

写 $\lambda=MU^{-1/2}a/\sqrt n$，其中 $\|a\|=1$。在该椭球面上，$x_i=\lambda^{\mathsf T}u_i$ 的最大绝对值一致为 $o_p(1)$，而 $\sum_i x_i^2=n\lambda^{\mathsf T}U_n\lambda$ 一致为 $O_p(1)$。因此对数展开的余项之和可由常数乘以 $\max_i|x_i|\sum_i x_i^2$ 控制，为 $o_p(1)$。由此，

\[
n\{q_n(\lambda)-q_n(0)\}=n\lambda^{\mathsf T}\bar u_n-\tfrac n2\lambda^{\mathsf T}U_n\lambda+o_p(1).
\]

\[
n\{q_n(\lambda)-q_n(0)\}=Ma^{\mathsf T}U^{-1/2}\sqrt n\,\bar u_n-\tfrac12M^2+o_p(1).\tag{20}
\]

由于 $U^{-1/2}\sqrt n\,\bar u_n=O_p(1)$，对任意 $\varepsilon>0$ 可选取充分大的固定 $M$，使上式以至少 $1-\varepsilon$ 的概率在整个椭球面上为负。由 (19)，以趋于一的概率 $U_n$ 正定，因而 $q_n$ 在零点附近严格凹。结合 $q_n(0)=0$，最大化解位于椭球内部，故 $\lambda_n=O_p(n^{-1/2})$。

接下来利用恒等式

\[
\frac{u_i}{1+\lambda_n^{\mathsf T}u_i}=u_i-u_i u_i^{\mathsf T}\lambda_n+u_i\frac{(\lambda_n^{\mathsf T}u_i)^2}{1+\lambda_n^{\mathsf T}u_i}.
\]

记 $x_i=\lambda_n^{\mathsf T}u_i$。末项的平均范数由 $\max_i|x_i|/(1-\max_i|x_i|)$ 乘以 $\|\lambda_n\|\,n^{-1}\sum_i\|u_i\|^2$ 控制，故为 $o_p(n^{-1/2})$。对恒等式求平均并利用 (6)，得到

\[
0=\bar u_n-U_n\lambda_n+o_p(n^{-1/2}).
\]

由 $U_n\xrightarrow{p}U$ 和 Slutsky 定理得到 (8)。

---

## 9. 补充：二次展开与过度识别

令 $r=p+q$、$\bar m_n(\theta)=n^{-1}\sum_i m(X_i,\theta)$。沿用第 6 节的条件，对 $\theta=\theta_0+a/\sqrt n$ 作矩函数的 Taylor 展开，以下余项对有界 $a$ 一致：

\[
\sqrt n\,\bar m_n(\theta)=\sqrt n\,\bar m_n(\theta_0)+Ga+o_p(1).
\]

在这些局部参数上，对 $m(X_i,\theta)$ 应用第 3、5 节的乘子与对数似然展开，得到

\[
\lambda(\theta)=\Omega^{-1}\bar m_n(\theta)+o_p(n^{-1/2}).
\]

\[
-2\log R(\theta)=2n\lambda(\theta)^{\mathsf T}\bar m_n(\theta)-n\lambda(\theta)^{\mathsf T}\Omega\lambda(\theta)+o_p(1).
\]

\[
-2\log R(\theta)=n\bar m_n(\theta)^{\mathsf T}\Omega^{-1}\bar m_n(\theta)+o_p(1).
\]

定义 $Z_n$ 和 $A$，则局部目标化为最小二乘二次型：

\[
Z_n=\Omega^{-1/2}\sqrt n\,\bar m_n(\theta_0)\xrightarrow{d}N(0,I_r),\qquad A=\Omega^{-1/2}G.
\]

\[
-2\log R(\theta_0+a/\sqrt n)=\|Z_n+Aa\|^2+o_p(1).
\]

$A$ 满列秩。对位于根号 $n$ 局部尺度内的相合解，最小化二次主项给出

\[
\sqrt n(\widetilde\theta-\theta_0)=-(A^{\mathsf T}A)^{-1}A^{\mathsf T}Z_n+o_p(1).
\]

\[
\sqrt n(\widetilde\theta-\theta_0)=-(G^{\mathsf T}\Omega^{-1}G)^{-1}G^{\mathsf T}\Omega^{-1}\sqrt n\,\bar m_n(\theta_0)+o_p(1).
\]

由 $Z_n$ 的标准正态极限，渐近协方差为 $(G^{\mathsf T}\Omega^{-1}G)^{-1}$，即 (16)。为得到检验的极限，定义投影

\[
P_A=A(A^{\mathsf T}A)^{-1}A^{\mathsf T},\qquad \operatorname{rank}(P_A)=p,\quad \operatorname{rank}(I_r-P_A)=q.
\]

拟合参数能够消去标准化样本矩的 $P_AZ_n$ 分量，但无法消去 $(I_r-P_A)Z_n$，所以

\[
-2\log R(\theta_0)=\|Z_n\|^2+o_p(1).
\]

\[
-2\log R(\widetilde\theta)=\|(I_r-P_A)Z_n\|^2+o_p(1)\xrightarrow{d}\chi_q^2.
\]

\[
-2\log\frac{R(\theta_0)}{R(\widetilde\theta)}=\|P_AZ_n\|^2+o_p(1)\xrightarrow{d}\chi_p^2.
\]

标准正态向量在两个正交子空间上的投影相互独立，平方范数的自由度分别等于投影秩。这里两个统计量也因此在极限中独立：剖面比检验矩模型内的 $p$ 个参数约束，残差统计量则相对于无约束经验分布检验拟合后剩余的 $q$ 个矩约束。若 $q=0$，残差极限退化在零点。

---

## 10. 风险增量坐标下的 Kaplan–Meier 似然

在 $t_j$ 前处于风险集中的个体，要么在 $t_j$ 失效，要么生存超过 $t_j$。忽略删失分布因子后，该时刻贡献 $q_j^{d_j}(1-q_j)^{Y_j-d_j}$。所以对数似然（差一个常数）为

\[
\ell(q_1,\ldots,q_K)=\sum_{j=1}^K\{d_j\log q_j+(Y_j-d_j)\log(1-q_j)\}.
\]

各项可分别最大化。对 $0<d_j<Y_j$，一阶条件给出

\[
\frac{\partial\ell}{\partial q_j}=\frac{d_j}{q_j}-\frac{Y_j-d_j}{1-q_j}=0\qquad\Longrightarrow\qquad \widehat q_j=\frac{d_j}{Y_j}.
\]

边界情形同样满足该公式：$d_j=0$ 时取 0，$d_j=Y_j$ 时取 1。将直到 $t$ 的条件生存概率 $1-\widehat q_j$ 相乘，即得 (18)。
