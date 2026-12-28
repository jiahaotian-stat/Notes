---
tags:
  - 高等数理统计
  - Bayes 估计
  - 极小极大性
  - 相合性
  - Delta 方法
  - 课后习题
---

# 高等数理统计第四次作业

## 习题 1：均匀位置模型中的中程数与极小极大性

**题目。** 设 $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Unif}(\theta-1/2,\theta+1/2)$，$\theta\in\mathbb R$，$n\ge2$，平方误差损失下考虑 $M=(X_{(1)}+X_{(n)})/2$。(i) 求平坦先验下的形式后验并证明其均值为 $M$；(ii) 求 $M$ 的风险；(iii) 证明 $\pi_m=\operatorname{Unif}[-m,m]$ 的 Bayes 风险趋于该常数，推出极小极大性。

??? success "解答（点击展开）"

    **(i) 形式后验。** 似然是下列区间的示性函数，因此在区间非空时，平坦先验 $\pi(\theta)\propto1$ 给出均匀后验，其均值是中程数。

    \[
    \theta\mid X\sim\operatorname{Unif}\bigl(X_{(n)}-1/2,\ X_{(1)}+1/2\bigr),\qquad E[\theta\mid X]=M.
    \]

    **(ii) 风险。** 写 $X_i=\theta-1/2+U_i$，其中 $U_i$ 独立同分布于标准均匀分布。由对称性，$M-\theta=(U_{(1)}+U_{(n)}-1)/2$ 的均值为零。均匀顺序统计量给出

    \[
    \operatorname{Var}(U_{(1)})=\operatorname{Var}(U_{(n)})=\frac{n}{(n+1)^2(n+2)},\qquad \operatorname{Cov}(U_{(1)},U_{(n)})=\frac{1}{(n+1)^2(n+2)}.
    \]

    \[
    R(\theta,M)=\frac{2n+2}{4(n+1)^2(n+2)}=\boxed{C_n=\frac1{2(n+1)(n+2)}}.
    \]

    **(iii) 极小极大性。** 后验区间与 $[-m,m]$ 相交，Bayes 估计为

    \[
    \delta_m(X)=\frac{\max\{X_{(n)}-1/2,-m\}+\min\{X_{(1)}+1/2,m\}}2.
    \]

    当 $m>1$ 且 $\theta\in[-m+1,m-1]$ 时后验区间不被截断，故 $\delta_m=M$ 几乎必然成立。对其风险积分给出下界；用 $M$ 作为 Bayes 风险的竞争估计给出上界：

    \[
    \frac{m-1}{m}C_n\le B(\pi_m)\le C_n.
    \]

    对任意估计量 $\delta$，$\sup_\theta R(\theta,\delta)\ge B(\pi_m)$。令 $m\to\infty$，下界趋于 $C_n$，而 $M$ 达到该上界，因此 $M$ 极小极大。

## 习题 2：缺失数据的经验分布

**题目。** 设 $(X_i,\delta_i)$ 独立同分布，$X_i\sim F$，$\delta_i=1$ 表示观测，$\pi(x)=P(\delta_i=1\mid X_i=x)$，$\bar\pi=E\pi(X_i)\in(0,1)$。定义

\[
F_1(x)=P(X_i\le x\mid\delta_i=1),\quad K_n=\sum_i\delta_i,\quad \widehat F_n(x)=\frac{\sum_i\delta_i\mathbf 1\{X_i\le x\}}{K_n}\quad(K_n>0).
\]

(i) 刻画 $F_1=F$ 的充要条件；(ii) 求给定 $K_n=k\ge1$ 的期望并证明逐点强一致性（目标为 $F_1$）；(iii) 令 $K_n=0$ 时估计为零，计算无条件期望并说明对 $F$ 的偏差与相合性。

??? success "解答（点击展开）"

    **(i)** 由迭代期望，

    \[
    F_1(x)=\frac{E[\mathbf1\{X_i\le x\}\pi(X_i)]}{\bar\pi}=\frac1{\bar\pi}\int_{(-\infty,x]}\pi(t)\,dF(t).
    \]

    若 $\pi(X_i)=\bar\pi$ 几乎必然成立，则 $F_1=F$。反过来，若 $F_1=F$，有符号测度 $(\pi-\bar\pi)dF$ 在所有左半直线上为零，因此在所有 Borel 集上为零，推出 $\pi=\bar\pi$ 在 $F$ 下几乎处处。

    **(ii)** 给定整个观测指标向量，有观测的样本各服从 $F_1$。所以给定 $K_n=k\ge1$，仍有 $E[\widehat F_n(x)\mid K_n=k]=F_1(x)$。强大数定律给出

    \[
    n^{-1}\sum_i\delta_i\mathbf1\{X_i\le x\}\xrightarrow{\mathrm{a.s.}}\bar\pi F_1(x),\qquad K_n/n\xrightarrow{\mathrm{a.s.}}\bar\pi>0.
    \]

    取比值，得到对每个固定 $x$ 的几乎必然收敛。

    **(iii)** 因 $K_n\sim\operatorname{Bin}(n,\bar\pi)$，

    \[
    E\widehat F_n(x)=F_1(x)[1-(1-\bar\pi)^n],\qquad \operatorname{Bias}_{F(x)}=F_1(x)[1-(1-\bar\pi)^n]-F(x).
    \]

    即使缺失与样本值无关，零观测约定也可带来有限样本偏差。若 $\pi(X_i)$ 非几乎处处常数，则在 $F_1(x)\ne F(x)$ 的点，极限偏差不为零且估计不相合。

## 习题 3：线性密度族中的相合估计

**题目。** 对密度 $f(x\mid\theta)=(1+\theta x)/2$，其中 $-1<x<1$、$-1<\theta<1$，构造并证明一个相合估计量。

??? success "解答（点击展开）"

    由积分与强大数定律，

    \[
    E_\theta X=\frac12\int_{-1}^1 x(1+\theta x)\,dx=\frac{\theta}{3},\qquad \boxed{\widehat\theta_n=3\bar X_n\xrightarrow{\mathrm{a.s.}}\theta}.
    \]

    若要求估计值总在开参数空间内，可再截到逐渐扩大的内部闭区间，强相合性不变。

## 习题 4：Beta 模型的 Delta 方法

**题目。** 设 $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Beta}(\theta,1)$、$\theta>0$，求 $\sqrt n(\widehat\theta_n-\theta)$ 的极限分布，其中 $\widehat\theta_n=\bar X_n/(1-\bar X_n)$。

??? success "解答（点击展开）"

    密度为 $\theta x^{\theta-1}$，故 $E_\theta[X^j]=\theta/(\theta+j)$。特别地，

    \[
    \mu=\frac{\theta}{\theta+1},\qquad \operatorname{Var}_\theta(X)=\frac{\theta}{(\theta+1)^2(\theta+2)},\qquad \sqrt n(\bar X_n-\mu)\Rightarrow N\!\left(0,\frac{\theta}{(\theta+1)^2(\theta+2)}\right).
    \]

    令 $g(x)=x/(1-x)$。由 $g(\mu)=\theta$、$g'(\mu)=(1-\mu)^{-2}=(\theta+1)^2$ 及 Delta 方法，

    \[
    \boxed{\sqrt n(\widehat\theta_n-\theta)\Rightarrow N\!\left(0,\frac{\theta(\theta+1)^2}{\theta+2}\right)}.
    \]

