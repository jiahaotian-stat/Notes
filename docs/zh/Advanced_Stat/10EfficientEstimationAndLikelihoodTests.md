# 第十章：有效估计与基于似然的检验

课程：0611243 高等数理统计。主讲：Hanxuan Ye。

本章从局部渐近正态性出发，推导正则估计量的信息下界，并说明似然比、Wald 和得分检验为什么具有相同的一阶局部功效。

---

## 1. 从渐近正态性到有效性

设 $X_1,\ldots,X_n$ 独立同分布于 $P_\theta$，$\theta$ 是 $\Theta\subset\mathbb R^k$ 的内点。单个观测的得分函数与 Fisher 信息为

\[
s_\theta(X)=\frac{\partial}{\partial\theta}\log p_\theta(X),\qquad I(\theta)=E_\theta\{s_\theta(X)s_\theta(X)^{\mathsf T}\}.
\]

即使 $\sqrt n(\widehat\theta_n-\theta)\xrightarrow{d}N(0,V(\theta))$ 逐点成立，也不能推出每一点都有 $V(\theta)\succeq I(\theta)^{-1}$。还需考察估计量在 $n^{-1/2}$ 邻域内的稳定性。

!!! info "定义 1.1（正则估计量）"

    设 $T_n$ 估计可微目标 $g(\theta)\in\mathbb R^m$。若对每个固定的 $h\in\mathbb R^k$，只要 $\theta+h/\sqrt n$ 最终属于 $\Theta$，便有

    \[
    \sqrt n\left\{T_n-g\left(\theta+\frac{h}{\sqrt n}\right)\right\}\xrightarrow{d}L_\theta\quad\text{under }P_{\theta+h/\sqrt n}^{\,n}.\tag{1}
    \]

    其中极限分布 $L_\theta$ 不依赖于 $h$。正则性排除了估计量的极限行为在收缩邻域内突变的情形。本讲主要考虑 $L_\theta=N(0,V(\theta))$。

!!! info "定义 1.2（渐近有效性）"

    若 $g(\theta)$ 的正则估计量满足下式，则称它在 $\theta$ 处渐近有效。这里 $\dot g(\theta)$ 是 $m\times k$ 的 Jacobian 矩阵。

    \[
    \sqrt n\{T_n-g(\theta)\}\xrightarrow{d}N\!\left(0,\dot g(\theta)I(\theta)^{-1}\dot g(\theta)^{\mathsf T}\right).
    \]

---

## 2. 局部渐近正态性

定义中心序列 $\Delta_{n,\theta}=n^{-1/2}\sum_{i=1}^n s_\theta(X_i)$。在二次均方可微且信息矩阵非奇异的条件下，令 $\Lambda_n=\log(dP_{\theta+h/\sqrt n}^{\,n}/dP_\theta^n)$，则在 $P_\theta^n$ 下有

\[
\Lambda_n=h^{\mathsf T}\Delta_{n,\theta}-\tfrac12 h^{\mathsf T}I(\theta)h+o_p(1),\qquad \Delta_{n,\theta}\xrightarrow{d}N(0,I(\theta)).\tag{2}
\]

局部实验因此等价于在极限中观测 $Z\sim N(I(\theta)h,I(\theta))$。$h=0$ 与固定 $h$ 之间的平方信噪距离是 $h^{\mathsf T}I(\theta)h$。

!!! note "局部备择下的中心序列"

    式 (2) 的零均值极限是在基准分布 $P_\theta^n$ 下得到的。局部备择 $P_{\theta+h/\sqrt n}^{\,n}$ 下，极限改为 $N(I(\theta)h,I(\theta))$。写 $I=I(\theta)$，令 $\phi_I$ 为 $N(0,I)$ 的密度。由 Le Cam 第三引理进行测度变换，再配方，有

    \[
    \phi_I(z)\exp\!\left\{h^{\mathsf T}z-\tfrac12 h^{\mathsf T}Ih\right\}=\phi_I(z-Ih).
    \]

    LAN 无需针对每个方向重新展开似然比，也刻画了邻接性：在 $P_\theta^n$ 下概率趋于零的事件，在每个固定局部备择下概率也趋于零。

---

## 3. 正则估计量的信息下界

!!! success "定理 1（正则正态极限的信息下界）"

    假设模型在 $\theta$ 处满足 LAN，$T_n$ 是可微目标 $g(\theta)$ 的正则估计量，且式 (1) 的共同极限为 $N(0,V(\theta))$。则

    \[
    V(\theta)\succeq \dot g(\theta)I(\theta)^{-1}\dot g(\theta)^{\mathsf T}.\tag{3}
    \]

??? proof "证明（点击展开）"

    固定 $b\in\mathbb R^m$ 和 $h\in\mathbb R^k$，令 $d=b^{\mathsf T}\dot g(\theta)h$、$\sigma_b^2=b^{\mathsf T}V(\theta)b$。若 $\sigma_b=0$，可给 $b^{\mathsf T}T_n$ 加上独立 $N(0,\varepsilon^2/n)$ 扰动，应用下面的证明后令 $\varepsilon\downarrow0$。若 $d=0$ 则不等式显然成立；否则改变 $h$ 的符号使 $d>0$。

    检验局部原假设 $P_{\theta+h/\sqrt n}^{\,n}$ 对备择 $P_\theta^n$，考虑统计量

    \[
    \varphi_n=\mathbf1\!\left\{b^{\mathsf T}T_n\le b^{\mathsf T}g\left(\theta+\frac{h}{\sqrt n}\right)\right\}.
    \]

    由正则性，其实际水平 $\alpha_n$ 趋于 $1/2$。在备择下，目标函数可微性给出

    \[
    \sqrt n\, b^{\mathsf T}\left\{T_n-g\left(\theta+\frac{h}{\sqrt n}\right)\right\}\xrightarrow{d}N(-d,\sigma_b^2).
    \]

    因此极限功效为 $\Phi(d/\sigma_b)$。令 $q=h^{\mathsf T}I(\theta)h$；若 $q=0$ 则 $d=0$。取与 $\varphi_n$ 同水平的 Neyman–Pearson 检验，必要时在临界点随机化。当 $\Lambda_n$ 较小时拒绝局部原假设。由 LAN 和测度变换，

    \[
    \Lambda_n\xrightarrow{d}N(q/2,q)\quad\text{under }P_{\theta+h/\sqrt n}^{\,n},\qquad \Lambda_n\xrightarrow{d}N(-q/2,q)\quad\text{under }P_\theta^n.
    \]

    因为极限连续且 $\alpha_n\to1/2$，下尾临界值 $c_n\to q/2$。于是该检验的极限功效为 $\Phi(\sqrt q)$。逐个 $n$ 比较功效，再取极限，可得 $\Phi(d/\sigma_b)\le\Phi(\sqrt q)$。由 $\Phi$ 的单调性，

    \[
    \{b^{\mathsf T}\dot g(\theta)h\}^2\le \{h^{\mathsf T}I(\theta)h\}\{b^{\mathsf T}V(\theta)b\}.\tag{4}
    \]

    取 $h=I(\theta)^{-1}\dot g(\theta)^{\mathsf T}b$。若得到的二次型为零则结论显然，否则消去共同的正因子。

    \[
    b^{\mathsf T}\dot g(\theta)I(\theta)^{-1}\dot g(\theta)^{\mathsf T}b\le b^{\mathsf T}V(\theta)b.
    \]

    对所有 $b$ 成立，故得到 (3)。 $\square$

!!! note "统计解释"

    若正则估计量的方差低于下界，用它构造的阈值检验就会比最强似然比检验更能区分两个相邻参数。估计效率与局部检验最优性体现的是同一套信息几何。

---

## 4. 为什么会有逐点超有效性

设 $X_i$ 独立同分布于 $N(\theta,1)$，定义 Hodges 型估计量

\[
T_n=\begin{cases}\bar X_n/2,&|\bar X_n|<n^{-1/4},\\\bar X_n,&|\bar X_n|\ge n^{-1/4}.\end{cases}\tag{5}
\]

固定 $\theta\ne0$ 时，第二个分支以趋于一的概率被选中；$\theta=0$ 时，第一个分支以趋于一的概率被选中。故分别有

\[
\sqrt n(T_n-\theta)\xrightarrow{d}N(0,1)\quad(\theta\ne0),\qquad \sqrt n T_n\xrightarrow{d}N(0,1/4)\quad(\theta=0).
\]

但在 $\theta_n=h/\sqrt n$ 下，仍几乎总是选中第一个分支，因此

\[
\sqrt n(T_n-\theta_n)\xrightarrow{d}N(-h/2,1/4).
\]

极限依赖 $h$，因此估计量不正则，与定理 1 不矛盾。

---

## 5. MLE 达到信息下界

在第九章的正则条件下，MLE 满足下述渐近线性展开，且由邻接性，余项在固定局部备择下仍是 $o_p(1)$。

\[
\sqrt n(\widehat\theta_{\mathrm{MLE}}-\theta)=I(\theta)^{-1}\Delta_{n,\theta}+o_p(1).\tag{6}
\]

在 $\theta$ 处，它收敛于 $N(0,I(\theta)^{-1})$；在局部备择下，中心序列的均值漂移使右侧增加 $h$，而改用 $\theta+h/\sqrt n$ 中心化恰好扣除 $h$，故 MLE 正则。由 Delta 方法，可微目标的有效影响展开为

\[
\sqrt n\{g(\widehat\theta_{\mathrm{MLE}})-g(\theta)\}=\dot g(\theta)I(\theta)^{-1}\Delta_{n,\theta}+o_p(1).
\]

!!! example "Poisson 分布的自然参数"

    若 $X_i$ 独立同分布于 $\operatorname{Poisson}(\lambda)$，令 $\theta=\log\lambda$，则 $I(\theta)=e^\theta=\lambda$。在 $\bar X_n>0$ 时取 $\widehat\theta=\log\bar X_n$；在 $\bar X_n=0$ 时可任意定义，因为该事件概率为 $e^{-n\lambda}\to0$。Delta 方法给出

    \[
    \sqrt n(\widehat\theta-\theta)\xrightarrow{d}N(0,e^{-\theta})=N(0,I(\theta)^{-1}).
    \]

### 5.1 渐近相对效率

若标量估计量 $T_n,S_n$ 的渐近方差分别为 $\tau^2,\sigma^2$，定义 $\operatorname{ARE}(T,S)=\sigma^2/\tau^2$。在正态抽样下，中位数与均值在 $\sqrt n$ 尺度下的渐近方差分别为 $\pi\sigma^2/2$ 和 $\sigma^2$，故中位数相对于均值的效率为 $2/\pi$。

---

## 6. 一个二次展开，三种检验

考虑 $k$ 维正则模型中的点原假设 $H_0:\theta=\theta_0$。局部对数似然满足

\[
\ell_n(\theta_0+t/\sqrt n)-\ell_n(\theta_0)=t^{\mathsf T}\Delta_{n,\theta_0}-\tfrac12t^{\mathsf T}I(\theta_0)t+o_p(1).\tag{7}
\]

最大化二次主项给出 $\sqrt n(\widehat\theta-\theta_0)=I(\theta_0)^{-1}\Delta_{n,\theta_0}+o_p(1)$。令 $U_n(\theta)=\partial\ell_n(\theta)/\partial\theta$，三种统计量为

\[
W_{\mathrm{LR}}=2\{\ell_n(\widehat\theta)-\ell_n(\theta_0)\},\tag{8a}
\]

\[
W_{\mathrm{Wald}}=n(\widehat\theta-\theta_0)^{\mathsf T}I(\widehat\theta)(\widehat\theta-\theta_0),\tag{8b}
\]

\[
W_{\mathrm{Score}}=\frac1n U_n(\theta_0)^{\mathsf T}I(\theta_0)^{-1}U_n(\theta_0).\tag{8c}
\]

三者两两之差是 $o_p(1)$，具体代数推导见第 9 节。在 $H_0$ 下，三者均有以下极限：

\[
W_{\mathrm{LR}},\ W_{\mathrm{Wald}},\ W_{\mathrm{Score}}\xrightarrow{d}\chi_k^2.\tag{9}
\]

### 6.1 光滑复合原假设

若完整参数空间维数为 $k$，原假设是维数为 $r$ 的光滑子模型，则它施加了 $q=k-r$ 个独立局部约束。Wilks 定理给出 $W_{\mathrm{LR}}\xrightarrow{d}\chi_q^2$：自由度计算的是可以离开原假设的方向数，而非参数总数。

常见情形是 $\theta=(\psi^{\mathsf T},\lambda^{\mathsf T})^{\mathsf T}$，$H_0:\psi=\psi_0$，其中 $\psi$ 维数为 $q$，干扰参数 $\lambda$ 在原假设下仍可变化。将每个观测的信息矩阵分块，消除干扰得分后的有效信息是 Schur 补：

\[
I=\begin{pmatrix}I_{11}&I_{12}\\I_{21}&I_{22}\end{pmatrix},\qquad I_{\psi\mid\lambda}=I_{11}-I_{12}I_{22}^{-1}I_{21}.\tag{10}
\]

从 $\psi$ 的得分中减去可由干扰得分线性预测的部分，得到有效得分

\[
U_\psi^{\mathrm{eff}}=U_\psi-I_{12}I_{22}^{-1}U_\lambda.
\]

其协方差一阶近似为 $nI_{\psi\mid\lambda}$。检验在约束 MLE $(\psi_0,\widehat\lambda_0)$ 处计算；若该点为约束模型的内点，则 $U_\lambda=0$，所以得分数值上等于 $U_\psi$，但仍须用 $I_{\psi\mid\lambda}$ 而不是 $I_{11}$ 标准化。

\[
W_{\mathrm{Score}}=\frac1n(U_\psi^{\mathrm{eff}})^{\mathsf T}I_{\psi\mid\lambda}^{-1}U_\psi^{\mathrm{eff}}\xrightarrow{d}\chi_q^2.
\]

Wald 检验用同一有效信息标准化 $\widehat\psi-\psi_0$，LR 检验则比较无约束与约束的最大对数似然。三者在原假设下的自由度都是 $q=\dim(\psi)$。

### 6.2 局部功效

原假设下的分布控制检验水平。固定备择最终容易区分，因而更有意义的是考察估计尺度上的局部备择 $\theta_n=\theta_0+h/\sqrt n$。对点原假设，三种统计量在局部备择下的共同极限为

\[
\chi_k^2(\nu),\qquad \nu=h^{\mathsf T}I(\theta_0)h.\tag{11}
\]

这里 $\chi_k^2(\nu)$ 是自由度为 $k$、非中心参数为 $\nu$ 的卡方分布；$\nu$ 是 Fisher 信息几何下的平方信噪距离。对复合原假设，设 $h=(h_\psi^{\mathsf T},h_\lambda^{\mathsf T})^{\mathsf T}$，则高斯极限实验中的干扰调整为

\[
\Delta_{\psi\mid\lambda}=\Delta_\psi-I_{12}I_{22}^{-1}\Delta_\lambda,\qquad E_h\Delta_{\psi\mid\lambda}=I_{\psi\mid\lambda}h_\psi,\qquad \operatorname{Var}_h(\Delta_{\psi\mid\lambda})=I_{\psi\mid\lambda}.
\]

\[
\nu=h_\psi^{\mathsf T}I_{\psi\mid\lambda}h_\psi.
\]

只有横离原假设的分量对非中心参数有贡献。若 $h_\psi=0$，局部方向与原假设相切，极限功效恰为检验水平。对于有 $q$ 个约束的渐近水平 $\alpha$ 检验，局部功效为

\[
1-F_{\chi_q^2(\nu)}\!\left(\chi_{q,1-\alpha}^2\right).
\]

其中 $\chi_{q,1-\alpha}^2$ 为中心卡方分布的 $1-\alpha$ 分位数。三种检验的一阶局部功效相同，但有限样本功效可以不同。

| 检验 | 需要拟合的模型 | 注意事项 |
| --- | --- | --- |
| 似然比 | 约束与无约束模型 | 可能需要两次优化 |
| Wald | 无约束模型 | 对参数化与曲率敏感 |
| 得分 | 约束模型 | 需要剔除干扰得分的影响 |

---

## 7. 正则似然理论何时失效

上述结果依赖于参数位于内点、干扰参数可识别、维数固定、二次均方可微及信息矩阵非奇异。边界参数、混合模型、不可识别的干扰参数、参数依赖支撑、高维以及模型误设，都可能产生非正态估计量或非卡方的似然比极限。模型误设时，Fisher 信息的逆通常要换成三明治协方差。

---

## 8. Bahadur 定理与例外集

!!! success "Bahadur 定理（几乎处处的信息下界）"

    在模型的正则条件下，若只知道 $\sqrt n\{T_n-g(\theta)\}\xrightarrow{d}N(0,V(\theta))$ 在每个固定 $\theta$ 处成立，不假设式 (1) 的局部稳定性，则存在 Lebesgue 零测集 $\Theta_0$，使得

    \[
    V(\theta)\succeq\dot g(\theta)I(\theta)^{-1}\dot g(\theta)^{\mathsf T},\qquad \theta\notin\Theta_0.\tag{12}
    \]

    例外集不可省略：Hodges 型估计量可在孤立点突破下界。

??? proof "证明路线（点击展开）"

    沿用定理 1 的标量化。对固定有理方向 $h,b$，考虑中位数误差（若极限方差退化，可先按定理 1 加入独立正态扰动）。

    \[
    q_n(\theta)=P_\theta^n\{b^{\mathsf T}T_n\le b^{\mathsf T}g(\theta)\}-\tfrac12.
    \]

    逐点正态极限给出 $q_n(\theta)\to0$。对与 Lebesgue 测度等价的概率密度，平移换元后，利用支配收敛与该密度在 $L^1$ 中的平移连续性，可知 $|q_n(\theta+h/\sqrt n)|$ 的积分趋于零。因此存在一个子序列，使位移后的中位数误差几乎处处趋于零。在这些点，沿该子序列可用定理 1 中相同的 Neyman–Pearson 功效比较，得到

    \[
    \{b^{\mathsf T}\dot g(\theta)h\}^2\le \{h^{\mathsf T}I(\theta)h\}\{b^{\mathsf T}V(\theta)b\}.
    \]

    对可数稠密的有理 $(h,b)$ 取零测集的并（若引入扰动，也只需沿可数序列令扰动方差趋零），仍是零测集。通过连续性扩展到所有方向，再取 $h=I^{-1}\dot g^{\mathsf T}b$，即得到 (12)。相比之下，定理 1 假设正则性，因此在每个正则点直接得到下界。

---

## 9. LR、Wald 与得分检验的二次型等价

在 $H_0$ 下记 $\Delta_n=\Delta_{n,\theta_0}$、$I=I(\theta_0)$。由 (7) 的二次近似与最大化，得到

\[
\widehat t_n:=\sqrt n(\widehat\theta-\theta_0)=I^{-1}\Delta_n+o_p(1).
\]

将其代入 (7)，并对 Wald 统计量使用 $\widehat\theta$ 的相合性、对得分统计量使用 $n^{-1/2}U_n(\theta_0)=\Delta_n$，分别得到

\[
W_{\mathrm{LR}}=2\{\widehat t_n^{\mathsf T}\Delta_n-\tfrac12\widehat t_n^{\mathsf T}I\widehat t_n\}+o_p(1)=\Delta_n^{\mathsf T}I^{-1}\Delta_n+o_p(1).
\]

\[
W_{\mathrm{Wald}}=\widehat t_n^{\mathsf T}I(\widehat\theta)\widehat t_n=\Delta_n^{\mathsf T}I^{-1}\Delta_n+o_p(1).
\]

\[
W_{\mathrm{Score}}=\Delta_n^{\mathsf T}I^{-1}\Delta_n.
\]

由 $\Delta_n\xrightarrow{d}N(0,I)$，三者均趋于 $\chi_k^2$。

---

## 附录 A. 复合原假设与局部功效的补充推导

本附录推导复合原假设的自由度、得分检验中的干扰调整和局部非中心参数。除 A.1 的一般基准点记为 $\theta$ 外，信息矩阵均在 $\theta_0$ 处计算，按单个观测计量，并假设所用逆矩阵存在。

### A.1 测度变换与 Le Cam 第三引理

!!! success "引理 2（Le Cam 第三引理：测度变换形式）"

    设 $Q_n\ll P_n$，$L_n=dQ_n/dP_n$，且在 $P_n$ 下 $(Y_n,L_n)\xrightarrow{d}(Y,L)$，满足 $E_{P_n}L_n=EL=1$。则在 $Q_n$ 下，$Y_n$ 的极限分布由下式确定，其中 $f$ 为任意有界连续函数。

    \[
    E^\star f(Y)=E\{Lf(Y)\}.
    \]

??? proof "证明（点击展开）"

    因为 $L_n\ge0$，依分布收敛且期望收敛到 $EL=1$ 保证似然比一致可积。于是可先截断再取极限，得到

    \[
    E_{Q_n}f(Y_n)=E_{P_n}\{L_nf(Y_n)\}\longrightarrow E\{Lf(Y)\}.
    \]

    条件 $EL=1$ 保证重新加权的极限是概率分布。 $\square$

应用引理，令 $P_n=P_\theta^n$、$Q_n=P_{\theta+h/\sqrt n}^{\,n}$、$q=h^{\mathsf T}Ih$，其中 $I=I(\theta)$。在 $P_n$ 下，由 LAN 与得分 CLT，

\[
(\Delta_{n,\theta},L_n)\xrightarrow{d}\left(Z,\exp\!\left\{h^{\mathsf T}Z-\tfrac12q\right\}\right),\qquad Z\sim N(0,I).
\]

由正态矩母函数，极限似然比的期望为 1。故对有界连续 $f$，局部备择下的极限期望为

\[
E\!\left[f(Z)\exp\!\left\{h^{\mathsf T}Z-\tfrac12q\right\}\right].
\]

由第 2 节配方后的密度 $\phi_I(z-Ih)$ 可知，$\Delta_{n,\theta}$ 在局部备择下的极限是 $N(Ih,I)$。这就是局部功效推导中的均值漂移。

### A.2 复合原假设：剖面消除干扰参数

经光滑局部坐标变换，可将原假设写成 $H_0:\psi=\psi_0$，其中 $\psi\in\mathbb R^q$，$\lambda\in\mathbb R^{k-q}$。引入局部坐标 $\psi=\psi_0+a/\sqrt n$、$\lambda=\lambda_0+b/\sqrt n$，并相应分块中心序列 $\Delta=(\Delta_\psi^{\mathsf T},\Delta_\lambda^{\mathsf T})^{\mathsf T}$ 与 $I=I(\theta_0)$。对固定 $(a,b)$，局部对数似然增量为 $Q(a,b)+o_p(1)$，其中

\[
Q(a,b)=a^{\mathsf T}\Delta_\psi+b^{\mathsf T}\Delta_\lambda-\tfrac12\!\left(a^{\mathsf T}I_{11}a+2a^{\mathsf T}I_{12}b+b^{\mathsf T}I_{22}b\right).
\]

固定 $a$，对 $b$ 求导并令导数为零，得到

\[
\widehat b(a)=I_{22}^{-1}(\Delta_\lambda-I_{21}a).
\]

将其代回，整理得到剖面二次型

\[
Q_{\mathrm{prof}}(a)=\tfrac12\Delta_\lambda^{\mathsf T}I_{22}^{-1}\Delta_\lambda+a^{\mathsf T}D-\tfrac12a^{\mathsf T}I_{\psi\mid\lambda}a,
\]

\[
D=\Delta_\psi-I_{12}I_{22}^{-1}\Delta_\lambda,\qquad I_{\psi\mid\lambda}=I_{11}-I_{12}I_{22}^{-1}I_{21}.
\]

原假设固定 $a=0$，无约束最大值在 $\widehat a=I_{\psi\mid\lambda}^{-1}D$ 处取得。因此两倍剖面增量为

\[
2\{Q_{\mathrm{prof}}(\widehat a)-Q_{\mathrm{prof}}(0)\}=D^{\mathsf T}I_{\psi\mid\lambda}^{-1}D.
\]

原假设下，$\Delta$ 的极限是 $N(0,I)$，因此 $D$ 的极限为 $N(0,I_{\psi\mid\lambda})$。白化后有 $I_{\psi\mid\lambda}^{-1/2}D\xrightarrow{d}N(0,I_q)$，其平方范数趋于 $\chi_q^2$。这说明去除干扰方向后，只保留能离开原假设的 $q$ 个方向。

同一计算也解释了有效得分。原假设下，约束干扰拟合的局部位移是 $\widehat b_0=I_{22}^{-1}\Delta_\lambda$。在 $(0,\widehat b_0)$ 处干扰得分为零，而 $a$ 的得分为

\[
\left.\nabla_aQ(a,b)\right|_{(0,\widehat b_0)}=\Delta_\psi-I_{12}I_{22}^{-1}\Delta_\lambda=D.
\]

原样本中的约束得分协方差一阶近似为 $nI_{\psi\mid\lambda}$，所以得分统计量是 $D^{\mathsf T}I_{\psi\mid\lambda}^{-1}D+o_p(1)$。无约束 MLE 满足

\[
\sqrt n(\widehat\psi-\psi_0)=\widehat a+o_p(1)=I_{\psi\mid\lambda}^{-1}D+o_p(1).
\]

用渐近协方差 $I_{\psi\mid\lambda}^{-1}$ 标准化后，Wald 统计量也是该二次型加 $o_p(1)$。因此三种检验在原假设下具有相同的一阶二次型。

### A.3 局部备择与非中心卡方功效

对局部位移 $(a,b)=(h_\psi,h_\lambda)$，Le Cam 第三引理给出高斯极限实验中的 $\Delta\sim N(Ih,I)$。对其作干扰调整，得到

\[
D=\Delta_\psi-I_{12}I_{22}^{-1}\Delta_\lambda\sim N(I_{\psi\mid\lambda}h_\psi,I_{\psi\mid\lambda}).
\]

均值中的 $h_\lambda$ 相消，因此白化后的向量具有单位协方差、均值为 $I_{\psi\mid\lambda}^{1/2}h_\psi$。其平方范数在极限中服从下列分布：

\[
\chi_q^2(\nu),\qquad \nu=h_\psi^{\mathsf T}I_{\psi\mid\lambda}h_\psi.
\]

若 $h_\psi=0$，一阶方向仍在原假设内，故 $\nu=0$，极限功效等于水平。对点原假设，取 $q=k$、$D=\Delta$、$I_{\psi\mid\lambda}=I$，便得到 $\nu=h^{\mathsf T}Ih$。对渐近水平 $\alpha$ 的检验，拒绝阈值为中心卡方分布的 $1-\alpha$ 分位数，所以

\[
\Pr\{\chi_q^2(\nu)>\chi_{q,1-\alpha}^2\}=1-F_{\chi_q^2(\nu)}\!\left(\chi_{q,1-\alpha}^2\right).
\]

三种统计量的主导二次型相同，所以局部渐近功效相同。差异来自更高阶项，在有限样本中仍可能重要。
