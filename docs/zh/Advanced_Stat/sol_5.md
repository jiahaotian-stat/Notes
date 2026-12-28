---
tags:
  - 高等数理统计
  - 最大似然估计
  - Fisher 信息
  - 渐近效率
  - 一步估计
  - 课后习题
---

# 高等数理统计第五次作业

## 习题 1：均匀模型的矩估计与极大似然估计

**题目。** 设 $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Unif}(0,\theta)$，$\theta>0$。求矩估计与 MLE，计算均值、方差，并比较。

??? success "解答（点击展开）"

    由 $E_\theta X=\theta/2$ 和 $\operatorname{Var}_\theta(X)=\theta^2/12$，

    \[
    \widehat\theta_{\mathrm{MOM}}=2\bar X,\qquad E_\theta\widehat\theta_{\mathrm{MOM}}=\theta,\qquad \operatorname{Var}_\theta(\widehat\theta_{\mathrm{MOM}})=\frac{\theta^2}{3n}.
    \]

    采用端点处的闭区间密度版本，似然 $\theta^{-n}\mathbf1\{\theta\ge X_{(n)}\}$ 在 $X_{(n)}$ 处最大。最大值统计量的分布为

    \[
    P_\theta(X_{(n)}\le x)=(x/\theta)^n,\qquad f_{X_{(n)}}(x)=nx^{n-1}/\theta^n\quad(0<x<\theta).
    \]

    \[
    E_\theta X_{(n)}^j=\frac{n\theta^j}{n+j},\qquad E_\theta\widehat\theta_{\mathrm{MLE}}=\frac{n\theta}{n+1},\qquad \operatorname{Var}_\theta(\widehat\theta_{\mathrm{MLE}})=\frac{n\theta^2}{(n+1)^2(n+2)}.
    \]

    平方误差风险等于方差加偏差平方。所以

    \[
    \operatorname{MSE}(\widehat\theta_{\mathrm{MLE}})=\frac{2\theta^2}{(n+1)(n+2)}\le\frac{\theta^2}{3n}=\operatorname{MSE}(\widehat\theta_{\mathrm{MOM}}).
    \]

    不等式等价于 $(n-1)(n-2)\ge0$：$n=1,2$ 时相等，$n\ge3$ 时 MLE 严格更优。

## 习题 2：Laplace 位置参数的 MLE

**题目。** 设样本来自 $f(x\mid\theta)=\tfrac12e^{-\lvert x-\theta\rvert}$，求 $\theta$ 的 MLE。

??? success "解答（点击展开）"

    对数似然为 $-n\log 2-\sum_i\lvert X_i-\theta\rvert$。在非样本点，绝对偏差和的导数为 $\#\{i:X_i<\theta\}-\#\{i:X_i>\theta\}$。目标凸，故最优集合为

    \[
    \boxed{\widehat\theta_{\mathrm{MLE}}\in\begin{cases}\{X_{((n+1)/2)}\},&n\text{ odd},\\ \bigl[X_{(n/2)},X_{(n/2+1)}\bigr],&n\text{ even}.\end{cases}}
    \]

    所以通常定义的样本中位数总是一个 MLE。

## 习题 3：均值等于方差的正态模型

**题目。** 设 $X_i\overset{\mathrm{iid}}{\sim}N(\theta,\theta)$，$\theta>0$，令 $W=n^{-1}\sum_iX_i^2$。(a) 推导 MLE 方程 $\theta^2+\theta-W=0$ 并选择正确根；(b) 用 Fisher 信息求近似方差。

??? success "解答（点击展开）"

    **(a)** 展开对数似然并求导，

    \[
    \ell_n(\theta)=-\tfrac n2\log(2\pi\theta)-\tfrac{nW}{2\theta}+\sum_i X_i-\tfrac{n\theta}{2},\qquad \ell_n'(\theta)=\frac{n(W-\theta-\theta^2)}{2\theta^2}.
    \]

    $W>0$ 几乎必然成立，正根处导数由正变负；负根在参数空间外。

    \[
    \boxed{\widehat\theta=\frac{\sqrt{1+4W}-1}{2}}.
    \]

    **(b)** 单个观测的二阶导数为 $1/(2\theta^2)-X^2/\theta^3$。利用 $E_\theta X^2=\theta+\theta^2$，

    \[
    I(\theta)=-E_\theta\ell_1''(\theta)=\frac{2\theta+1}{2\theta^2},\qquad \sqrt n(\widehat\theta-\theta)\Rightarrow N\!\left(0,\frac{2\theta^2}{2\theta+1}\right).
    \]

    因此通常的渐近方差近似为 $2\theta^2/[n(2\theta+1)]$。

## 习题 4：均值与中位数的渐近相对效率

**题目。** 设总体具有均值 $\mu$、有限方差 $\sigma^2$，密度 $f$ 在中位数 $m$ 处正且连续。比较样本均值与样本中位数，计算常见对称分布的结果。

??? success "解答（点击展开）"

    由 CLT 和样本分位数渐近正态性，

    \[
    \sqrt n(\bar X_n-\mu)\Rightarrow N(0,\sigma^2),\qquad \sqrt n(\widetilde X_n-m)\Rightarrow N\!\left(0,\frac1{4f(m)^2}\right).
    \]

    对称模型中两者估计同一中心，即 $m=\mu$。中位数相对于均值的效率定义为均值渐近方差除以中位数渐近方差：

    \[
    \operatorname{ARE}(\widetilde X_n,\bar X_n)=4\sigma^2 f(\mu)^2=\begin{cases}2/\pi,&N(\mu,\sigma^2),\\1/3,&\operatorname{Unif}(a,b),\\2,&\operatorname{Laplace}(\mu,b).\end{cases}
    \]

    故正态和均匀模型中均值更有效，Laplace 模型中中位数更有效。

## 习题 5：Hodges 估计与非一致渐近行为

**题目。** 对 $X_i\overset{\mathrm{iid}}{\sim}N(\theta,1)$，求以下估计量在 $\theta=0$ 以及固定 $\theta\ne0$ 时的根号样本量极限分布。

\[
\widehat\theta_n^H=\begin{cases}0,&\lvert\bar X_n\rvert\le n^{-1/4},\\\bar X_n,&\lvert\bar X_n\rvert>n^{-1/4}.\end{cases}
\]

??? success "解答（点击展开）"

    当 $\theta=0$ 时，$\sqrt n\bar X_n\sim N(0,1)$，阈值在此尺度上为 $n^{1/4}\to\infty$，故估计以趋于一的概率等于零。固定 $\theta\ne0$ 时，$\bar X_n\xrightarrow{P}\theta$，阈值趋于零，故估计以趋于一的概率等于样本均值。

    \[
    \sqrt n(\widehat\theta_n^H-\theta)\Rightarrow\begin{cases}\delta_0,&\theta=0,\\N(0,1),&\theta\ne0.\end{cases}
    \]

    极限分布在零点不连续。

## 习题 6：一步估计与 Cauchy 位置模型

**题目。** 设 $\Theta\subset\mathbb R^d$ 为开集，样本独立同分布于 $P_{\theta_0}$。对数密度 $\ell_\theta$ 二阶连续可微，其 Hessian 满足 $M(X)$-Lipschitz 条件，且 $E_{\theta_0}[M(X)^2]<\infty$；允许所需的微分与期望交换。设初值 $\widehat\theta_n$ 为 $\sqrt n$-相合，令 $L_n=\sum_i\ell_\theta(X_i)$，一步估计由下式定义：

\[
\nabla L_n(\widehat\theta_n)+\nabla^2 L_n(\widehat\theta_n)(\delta_n-\widehat\theta_n)=0.
\]

(a) 求其极限分布；对标准尺度 Cauchy 位置族，(b) 证明样本中位数满足初值条件；(c) 求一步估计的极限分布。

??? success "解答（点击展开）"

    **(a)** 记 $S_n(\theta)=n^{-1}\nabla L_n(\theta)$、$H_n(\theta)=n^{-1}\nabla^2 L_n(\theta)$、$h_n=\widehat\theta_n-\theta_0$。假设 Fisher 信息 $I=I(\theta_0)$ 有限非奇异。Taylor 展开与大数定律给出

    \[
    S_n(\widehat\theta_n)=S_n(\theta_0)+H_n(\theta_0)h_n+O_p(n^{-1}),\qquad H_n(\widehat\theta_n)-H_n(\theta_0)=O_p(n^{-1/2}),\qquad H_n(\widehat\theta_n)\xrightarrow{P}-I.
    \]

    代回一步方程，初值的线性项相消；得分 CLT 与 Slutsky 定理给出

    \[
    \sqrt n(\delta_n-\theta_0)=I^{-1}n^{-1/2}\nabla L_n(\theta_0)+o_p(1)\Rightarrow N_d(0,I^{-1}).
    \]

    **(b)** Cauchy 位置密度 $p_\theta(x)=[\pi(1+(x-\theta)^2)]^{-1}$ 在总体中位数 $\theta_0$ 处为 $1/\pi$，故

    \[
    \sqrt n(\widehat\theta_n-\theta_0)\Rightarrow N(0,\pi^2/4),\qquad \sqrt n(\widehat\theta_n-\theta_0)=O_p(1).
    \]

    **(c)** 得分为 $2(x-\theta)/(1+(x-\theta)^2)$。积分可用 $y=\tan t$ 计算：

    \[
    I(\theta)=\frac4\pi\int_{\mathbb R}\frac{y^2}{(1+y^2)^3}\,dy=\frac4\pi\cdot\frac{\pi}{8}=\frac12.
    \]

    由 (a)，$\sqrt n(\delta_n-\theta_0)\Rightarrow N(0,2)$，渐近方差近似为 $2/n$。
