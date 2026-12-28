---
tags:
  - 高等数理统计
  - 删失数据
  - Kaplan–Meier
  - 单调似然比
  - UMP 检验
  - 课后习题
---

# 高等数理统计第六次作业

## 习题 1：竞争指数寿命的极大似然估计

**题目。** 设独立的 $Y_i\sim\operatorname{Exp}(\lambda)$、$Z_i\sim\operatorname{Exp}(\mu)$ 是两种寿命，各对独立同分布。只观测 $X_i=\min(Y_i,Z_i)$、$\Delta_i=\mathbf1\{X_i=Y_i\}$，求两种率的 MLE。

??? success "解答（点击展开）"

    对 $x>0$，独立性给出

    \[
    f_{X,\Delta}(x,1)=\lambda e^{-(\lambda+\mu)x},\qquad f_{X,\Delta}(x,0)=\mu e^{-(\lambda+\mu)x}.
    \]

    令 $D=\sum_i\Delta_i$、$T=\sum_iX_i$。对数似然为 $D\log\lambda+(n-D)\log\mu-(\lambda+\mu)T$，是凹函数。令两偏导为零，得

    \[
    \boxed{\widehat\lambda=D/T,\qquad \widehat\mu=(n-D)/T}.
    \]

    若某类事件的计数为零，对应值是边界解；若仅允许严格正率，则该坐标趋于零时逼近上确界。

## 习题 2：Logistic 位置族的单侧 UMP 检验

**题目。** 设 $f(x\mid\theta)=e^{x-\theta}/(1+e^{x-\theta})^2$，$x,\theta\in\mathbb R$。(a) 证明单调似然比；(b) 求 $H_0:\theta=0$ 对 $H_1:\theta=1$ 的最强大小 $\alpha$ 检验；(c) 证明它对 $H_0:\theta\le0$ 对 $H_1:\theta>0$ 也 UMP。

??? success "解答（点击展开）"

    **(a)** 当 $\theta_2>\theta_1$ 时，

    \[
    R(x)=e^{\theta_1-\theta_2}\left(\frac{1+e^{x-\theta_1}}{1+e^{x-\theta_2}}\right)^2,\qquad \frac{d}{dx}\log R(x)=\frac2{1+e^{\theta_1-x}}-\frac2{1+e^{\theta_2-x}}>0.
    \]

    **(b)** Neyman–Pearson 引理给出右尾拒绝。利用 $P_0(X>c)=(1+e^c)^{-1}=\alpha$，得

    \[
    \boxed{\varphi^*(x)=\mathbf1\{x>c\},\qquad c=\log((1-\alpha)/\alpha)}.
    \]

    **(c)** 功效 $\beta(\theta)=(1+e^{c-\theta})^{-1}$ 递增，故复合原假设上的最大拒绝概率在边界达到且为 $\alpha$。对每个固定正备择，Neyman–Pearson 引理仍给出同一个右尾区域；任一复合水平 $\alpha$ 的竞争检验也受边界约束，因此该检验 UMP。

## 习题 3：Kaplan–Meier 乘积极限估计

**题目。** 令 $t_1<\cdots<t_n$ 为排序观测时间，$\delta_i$ 指示未删失，对各点和尾部点赋质量 $p_1,\ldots,p_{n+1}$。令 $q_i=p_i/\sum_{j=i}^{n+1}p_j$。将删失似然写成 $q_i$ 的乘积并推出 Kaplan–Meier 估计。

??? success "解答（点击展开）"

    未删失贡献 $p_i$，右删失贡献 $\sum_{j>i}p_j$。令 $s_i=\sum_{j\ge i}p_j$；则 $s_1=1$、$s_{i+1}=s_i(1-q_i)$、$p_i=q_i\prod_{j<i}(1-q_j)$。于是

    \[
    L=\prod_{i=1}^n p_i^{\delta_i}s_{i+1}^{1-\delta_i}=\prod_{i=1}^n q_i^{\delta_i}(1-q_i)^{n-i+1-\delta_i}.
    \]

    各项独立最大化：删失点取零，事件点最大化 $q_i(1-q_i)^{n-i}$，包括最后一点的边界情形。因此

    \[
    \widehat q_i=\frac{\delta_i}{n-i+1},\qquad \boxed{\widehat S(t)=\prod_{t_i\le t}\left(1-\frac{\delta_i}{n-i+1}\right)}.
    \]

## 习题 4：Beta 族的单侧 UMP 检验

**题目。** 设 $f(x\mid\theta)=\theta x^{\theta-1}$，$0<x<1$、$\theta>0$。(a) 求 $H_0:\theta=1$ 对 $H_1:\theta=2$ 的最强检验；(b) 求 $H_0:\theta\le1$ 对 $H_1:\theta>1$ 的 UMP 检验。两者均要求大小 $\alpha$。

??? success "解答（点击展开）"

    **(a)** 似然比 $2x$ 递增；在 $\theta=1$ 时 $X$ 均匀，故令 $1-c=\alpha$。

    \[
    \boxed{\varphi^*(x)=\mathbf1\{x>1-\alpha\}}.
    \]

    **(b)** 对 $\theta_2>\theta_1$，似然比 $(\theta_2/\theta_1)x^{\theta_2-\theta_1}$ 递增，故 Karlin–Rubin 定理给出同一检验。其功效 $1-(1-\alpha)^\theta$ 随 $\theta$ 增加，故大小为边界功效 $\alpha$。

## 习题 5：Poisson UMP 检验与样本量

**题目。** 设 $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Poisson}(\lambda)$。(a) 求 $H_0:\lambda\le\lambda_0$ 对 $H_1:\lambda>\lambda_0$ 的 UMP 检验；(b) 在 $\lambda_0=1$ 时用 CLT 设计样本量与临界点，使大小约为 $0.05$，在 $\lambda=2$ 的功效约为 $0.90$。

??? success "解答（点击展开）"

    **(a)** $T=\sum_iX_i\sim\operatorname{Poisson}(n\lambda)$。对 $\lambda_2>\lambda_1>0$，似然比 $e^{-n(\lambda_2-\lambda_1)}(\lambda_2/\lambda_1)^T$ 递增。由 Karlin–Rubin，在 $T>c$ 时拒绝、$T<c$ 时不拒绝，并在 $T=c$ 以概率 $\gamma$ 拒绝，其中

    \[
    P_{\lambda_0}(T>c)\le\alpha\le P_{\lambda_0}(T\ge c),\qquad \gamma=\frac{\alpha-P_{\lambda_0}(T>c)}{P_{\lambda_0}(T=c)}.
    \]

    功效非减，故大小在边界达到。

    **(b)** 正态近似下，令连续临界点 $k$ 同时满足

    \[
    k=n+z_{0.95}\sqrt n=2n-z_{0.90}\sqrt{2n},\qquad \sqrt n=z_{0.95}+\sqrt2\,z_{0.90}.
    \]

    由此 $n\approx11.95$、$k\approx17.64$，可取 $n=12$ 且 $T\ge18$ 时拒绝。连续性校正后的近似大小及功效为 $0.056$、$0.908$；直接用 Poisson 尾概率核算则为 $0.0630$、$0.9129$。若要大小精确等于 $0.05$，应按 (a) 在 $T=18$ 随机化，而不是把近似结果当成精确大小。

## 习题 6：Cauchy 位置族不存在单侧 UMP 检验

**题目。** 对 $p_\theta(x)=[\pi\{1+(x-\theta)^2\}]^{-1}$ 的单个观测，(i) 证明 $H_0:\theta=0$ 对 $H_1:\theta>0$ 无 UMP 水平 $\alpha$ 检验；(ii) 对 $\theta_1>\theta_0$ 的简单假设，描述随 $\alpha$ 变化的最强拒绝域。设 $0<\alpha<1$。

??? success "解答（点击展开）"

    **(i)** 对固定 $\theta>0$，似然比 $(1+x^2)/(1+(x-\theta)^2)$ 的各水平集至多含两点。因此 Neyman–Pearson 最强检验在忽略零测集后唯一，其拒绝域由下式给出：

    \[
    (1-k)x^2+2k\theta x+1-k(1+\theta^2)>0,
    \]

    其中 $k>0$ 使大小恰为 $\alpha$。当 $k=1$ 时，为半直线 $(\theta/2,\infty)$。否则，由非平凡大小知二次式有两不同实根 $a<b$；当 $k>1$ 时在两根之间拒绝，当 $k<1$ 时在两根之外拒绝。Vieta 公式给出

    \[
    a+b=\frac{2k\theta}{k-1},\qquad ab=1+\frac{k\theta^2}{k-1},\qquad \theta=\frac{2(ab-1)}{a+b}.
    \]

    无论哪种形状，拒绝域都唯一决定备择 $\theta$。因原假设密度处处正，两不同备择的最强域不能仅差零测集，故无 UMP。

    **(ii)** 令 $y=x-\theta_0$、$d=\theta_1-\theta_0>0$。以 $d,y$ 代替 (i) 的 $\theta,x$。当 $k=1$ 时拒绝条件是 $y>d/2$，其原假设概率为

    \[
    \alpha_*(d)=\frac12-\frac1\pi\arctan(d/2).
    \]

    若 $\alpha<\alpha_*(d)$，则 $k>1$，是有界区间；若相等，则是从两位置中点出发的右半直线；若 $\alpha>\alpha_*(d)$，则 $k<1$，是有界区间外的两尾。临界根在原坐标中平移 $\theta_0$。
