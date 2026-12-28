---
tags:
  - 高等数理统计
  - UMPU 检验
  - 条件检验
  - 正态线性模型
  - 课后习题
---

# 高等数理统计第七次作业

## 习题 1：方差未知的双侧正态检验

**题目。** 设 $X_i\overset{\mathrm{iid}}{\sim}N(\theta,\sigma^2)$，两参数均未知。对 $H_0:\theta=\theta_0$ 与 $H_1:\theta\ne\theta_0$，证明通常的双侧 $t$ 检验大小为 $\alpha$，并从 LRT 推导它。

??? success "解答（点击展开）"

    令 $S^2=(n-1)^{-1}\sum_i(X_i-\bar X)^2$。正态样本均值与样本方差独立，所以

    \[
    T=\frac{\sqrt n(\bar X-\theta_0)}{S}\sim t_{n-1}\quad(H_0).
    \]

    因此对所有 $\sigma^2>0$，$P_{\theta_0,\sigma^2}(\lvert T\rvert>t_{n-1,1-\alpha/2})=\alpha$。为推导 LRT，自由最大化得 $\widehat\theta=\bar X$、$\widehat\sigma^2=(n-1)S^2/n$；限制在原假设时，

    \[
    \widehat\sigma_0^2=\frac1n\sum_i(X_i-\theta_0)^2=\frac{(n-1)S^2+n(\bar X-\theta_0)^2}{n}.
    \]

    在对应的方差极大值处，指数项相同，似然比为

    \[
    \Lambda=\left(\frac{\widehat\sigma^2}{\widehat\sigma_0^2}\right)^{n/2}=\left(1+\frac{T^2}{n-1}\right)^{-n/2}.
    \]

    它随 $T^2$ 递减，故大小 $\alpha$ 的 LRT 正是 $\varphi^*=\mathbf1\{\lvert T\rvert>t_{n-1,1-\alpha/2}\}$。

## 习题 2：一般线性模型的 F 检验功效

**题目。** 设 $Y\sim N_n(X\beta,\sigma^2 I_n)$，$X$ 为满列秩的 $n\times p$ 矩阵，$p<n$；$C$ 为秩 $q$ 的 $q\times p$ 矩阵。检验 $C\beta=d$。记 $\widehat\beta=(X^{\mathsf T}X)^{-1}X^{\mathsf T}Y$、$\mathrm{RSS}=\lVert Y-X\widehat\beta\rVert^2$、$A=C(X^{\mathsf T}X)^{-1}C^{\mathsf T}$，并定义

\[
Q=\frac{(C\widehat\beta-d)^{\mathsf T}A^{-1}(C\widehat\beta-d)}{\sigma^2},\qquad V=\frac{\mathrm{RSS}}{\sigma^2},\qquad F=\frac{Q/q}{V/(n-p)}.
\]

(i) 求 $Q$ 的分布与非中心参数；(ii) 证明 $Q,V$ 独立并求 $F$ 的分布；(iii) 写出精确功效。

??? success "解答（点击展开）"

    **(i)** $A$ 正定，且 $Z=A^{-1/2}(C\widehat\beta-d)/\sigma$ 为协方差 $I_q$ 的正态向量，均值为 $A^{-1/2}(C\beta-d)/\sigma$。所以

    \[
    Q=Z^{\mathsf T}Z\sim\chi_q^2(\lambda),\qquad \lambda=\frac{(C\beta-d)^{\mathsf T}A^{-1}(C\beta-d)}{\sigma^2}.
    \]

    **(ii)** 令 $H=X(X^{\mathsf T}X)^{-1}X^{\mathsf T}$、$M=I_n-H$。残差 $e=MY$ 与 $\widehat\beta$ 联合正态，且 $\operatorname{Cov}(\widehat\beta,e)=\sigma^2(X^{\mathsf T}X)^{-1}X^{\mathsf T}M=0$。因此二者独立，$Q,V$ 也独立。$M$ 是秩 $n-p$ 的正交投影，且 $MX=0$，故

    \[
    V\sim\chi^2_{n-p},\qquad F\sim F_{q,n-p}(\lambda).
    \]

    **(iii)** 记 $f_\alpha$ 为中心分布 $F_{q,n-p}$ 的 $1-\alpha$ 分位数，$G_{q,n-p,\lambda}$ 为非中心分布函数。精确功效为

    \[
    \boxed{\pi(\beta,\sigma^2)=1-G_{q,n-p,\lambda}(f_\alpha)}.
    \]

    在 $C\beta=d$ 时 $\lambda=0$，功效恰为 $\alpha$。

## 习题 3：几何分布的双侧 UMPU 检验

**题目。** 设 $P_p(X_i=k)=p(1-p)^k$，$k=0,1,\ldots$，$0<p<1$，样本独立同分布。对 $H_0:p=p_0$ 与 $H_1:p\ne p_0$，(i) 写出 $S=\sum_i X_i$ 的负二项分布及指数族形式；(ii) 写出 UMPU 拒绝域、精确大小与零导数条件。

??? success "解答（点击展开）"

    **(i)** 单个观测的概率生成函数为 $p/[1-(1-p)z]$；取 $n$ 次幂并展开得到

    \[
    P_p(S=s)=\binom{s+n-1}{s}p^n(1-p)^s,\qquad s=0,1,\ldots.
    \]

    \[
    \eta=\log(1-p)<0,\qquad f_\eta(s)=\binom{s+n-1}{s}\exp\{\eta s-A(\eta)\},\qquad A(\eta)=-n\log(1-e^\eta).
    \]

    **(ii)** 在 $s<c_L$ 或 $s>c_U$ 时拒绝，在两个端点分别以概率 $\gamma_L,\gamma_U$ 拒绝，中间接受。若端点重合，仅计一次。记 $h_0=f_{\eta_0}$、$\eta_0=\log(1-p_0)$。精确方程为

    \[
    \sum_{s<c_L\text{ or }s>c_U}h_0(s)+\gamma_L h_0(c_L)+\gamma_U h_0(c_U)=\alpha,
    \]

    \[
    \sum_{s<c_L\text{ or }s>c_U}s h_0(s)+\gamma_L c_L h_0(c_L)+\gamma_U c_U h_0(c_U)=\alpha\frac{n(1-p_0)}{p_0}.
    \]

    由 $\beta'(\eta)=E_\eta[(S-A'(\eta))\varphi(S)]$ 和 $A'(\eta_0)=n(1-p_0)/p_0$，第二式与第一式合起来等价于边界零导数。双尾形状加上这两个约束，才可应用点原假设 UMPU 定理。

## 习题 4：两个二项比例的条件 UMPU 检验

**题目。** 设独立的 $X\sim\operatorname{Bin}(m,p_1)$、$Y\sim\operatorname{Bin}(n,p_2)$。检验 $H_0:p_1=p_2$ 对 $H_1:p_1\ne p_2$，说明如何给定 $X+Y$ 构造 UMPU 检验。

??? success "解答（点击展开）"

    取自然参数 $\theta_i=\log(p_i/(1-p_i))$、$\psi=\theta_1-\theta_2$、$\nu=\theta_2$、$T=X+Y$，则联合质量函数的参数项为 $\exp\{\psi x+\nu(x+y)-A(\psi+\nu,\nu)\}$，其中

    \[
    A(\theta_1,\theta_2)=m\log(1+e^{\theta_1})+n\log(1+e^{\theta_2}).
    \]

    给定 $T=t$ 消去 $\nu$，条件分布及其原假设形式分别为

    \[
    P_\psi(X=x\mid T=t)=\frac{\binom mx\binom n{t-x}e^{\psi x}}{\sum_{j=a_t}^{b_t}\binom mj\binom n{t-j}e^{\psi j}},\qquad h_t(x)=\frac{\binom mx\binom n{t-x}}{\binom{m+n}t},
    \]

    其中 $a_t=\max(0,t-n)$、$b_t=\min(m,t)$。超几何原假设均值为 $mt/(m+n)$。在每个非退化的条件族中，两尾拒绝、边界可随机化，令

    \[
    \sum_{x=a_t}^{b_t}\varphi_t(x)h_t(x)=\alpha,\qquad \sum_{x=a_t}^{b_t}\left(x-\frac{mt}{m+n}\right)\varphi_t(x)h_t(x)=0.
    \]

    若临界点重合只随机化一次；退化条件分布中令 $\varphi_t=\alpha$。原假设下 $T\sim\operatorname{Bin}(m+n,p)$ 完全充分；结合边界相似性与零导数，任一无偏水平 $\alpha$ 的竞争检验也满足相同条件方程。条件 UMPU 定理遂给出 $\varphi^*(x,y)=\varphi_{x+y}(x)$；逐层积分给出无条件大小和功效比较。

## 习题 5：方差比检验的精确 UMPU 方程

**题目。** 设两个独立样本来自 $N(\mu_1,\sigma_1^2)$ 与 $N(\mu_2,\sigma_2^2)$，大小为 $m,n$，均值未知。检验 $\sigma_2^2/\sigma_1^2=\Delta_0$ 对双侧备择，令 $F=(S_Y^2/\Delta_0)/S_X^2$。求精确 UMPU 临界点方程，并与等尾检验比较。

??? success "解答（点击展开）"

    令 $\nu_1=m-1$、$\nu_2=n-1$、$\theta=\sigma_2^2/(\Delta_0\sigma_1^2)$。由独立卡方 $\nu_1 S_X^2/\sigma_1^2\sim\chi_{\nu_1}^2$、$\nu_2 S_Y^2/\sigma_2^2\sim\chi_{\nu_2}^2$，有 $F/\theta\sim F_{\nu_2,\nu_1}$。

    置 $U=\nu_1S_X^2$、$V=\nu_2 S_Y^2/\Delta_0$、$R=U+V$。给定两样本均值及 $R=r$ 后，$V$ 的条件密度在 $0<v<r$ 上正比于

    \[
    v^{\nu_2/2-1}(r-v)^{\nu_1/2-1}\exp\!\left\{\left(\frac1{2\sigma_1^2}-\frac{\Delta_0}{2\sigma_2^2}\right)v\right\}.
    \]

    在原假设下，给定的统计量 $(\bar X,\bar Y,R)$ 在干扰子族中完全充分：它与两样本和及其按 $\Delta_0$ 加权的总平方和一一对应，后者是开放自然参数空间下的自然统计量。令 $B=V/R$，则原假设条件下 $B\sim\operatorname{Beta}(\nu_2/2,\nu_1/2)$，不随 $r$ 变化。条件大小和关于 $V$ 的矩约束因此化为关于 $B$ 的固定方程。

    由于 $F=(\nu_1/\nu_2)B/(1-B)$ 严格递增，条件 UMPU 检验是固定临界值 $c_L,c_U$ 的双尾检验，连续分布无需随机化。设 $G,g$ 为 $F_{\nu_2,\nu_1}$ 的 CDF 和密度，则

    \[
    \beta(\theta)=G(c_L/\theta)+1-G(c_U/\theta),\qquad \beta'(\theta)=-\frac{c_L}{\theta^2}g(c_L/\theta)+\frac{c_U}{\theta^2}g(c_U/\theta).
    \]

    由 $\beta(1)=\alpha$ 和 $\beta'(1)=0$，得到

    \[
    \boxed{G(c_L)+1-G(c_U)=\alpha,\qquad c_Lg(c_L)=c_Ug(c_U)}.
    \]

    在 $\theta=1$，$F$ 边际尺度模型的得分为 $(\nu_1+\nu_2)B/2-\nu_2/2$，所以零导数条件等价于上述 Beta 矩约束。等尾点 $G^{-1}(\alpha/2)$ 与 $G^{-1}(1-\alpha/2)$ 一般只满足第一个方程；若 $m=n$，倒数对称性使两式同时成立。
