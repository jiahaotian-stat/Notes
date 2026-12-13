# 第十三章：无偏检验与 UMPU 理论

课程：0611243 高等数理统计。主讲：Hanxuan Ye。讲义整理：课程笔记。

---

## 1. 为什么双侧 UMP 检验通常不存在

若较大的 $T$ 支持较大的 $\theta$，则对固定的右侧备择，Neyman–Pearson 检验在右尾拒绝；对固定的左侧备择，则在左尾拒绝。除退化情形外，同一个拒绝域不能同时在两个方向都最强。

!!! success "命题 1（双侧 UMP 检验不存在的例子）"

    设 $X\sim N(\theta,1)$，检验 $H:\theta=0$ 对 $K:\theta\ne0$。当 $0<\alpha<1$ 时，不存在水平 $\alpha$ 的 UMP 检验。

??? proof "证明（点击展开）"

    固定 $\theta_+>0$，似然比 $f_{\theta_+}(x)/f_0(x)=\exp\{\theta_+x-\theta_+^2/2\}$ 严格递增，因此唯一的最强检验（忽略零概率集）在 $X>z_{1-\alpha}$ 时拒绝。若固定 $\theta_-<0$，则似然比严格递减，唯一的最强检验在 $X<z_\alpha$ 时拒绝。这里 $z_u$ 是标准正态分布的 $u$ 分位数。两拒绝域在正的 $P_0$ 概率下不同，故一个检验不可能同时是两者。

两端各放 $\alpha/2$ 是对称的选择，但不能据此证明 UMP：这种分配牺牲了对每个固定单侧备择的功效。UMPU 理论改为在较小的无偏检验类中优化。

---

## 2. 无偏性与边界相似性

考虑 $H:\theta\in\Theta_0$ 对 $K:\theta\in\Theta_1$。检验函数 $\phi$ 取值于 $[0,1]$，表示观测到 $X=x$ 后以概率 $\phi(x)$ 拒绝。非随机化检验只取 0 和 1；离散模型中，为取得精确大小，有时需要随机化。

\[
\beta_\phi(\theta)=E_\theta[\phi(X)],\qquad
\operatorname{size}(\phi)=\sup_{\theta\in\Theta_0}\beta_\phi(\theta).
\]

!!! info "定义 2.1（水平 α 的无偏检验与 UMPU）"

    水平 $\alpha$ 的无偏检验满足

    \[
    \beta_\phi(\theta)\le\alpha\quad(\theta\in\Theta_0),\qquad
    \beta_\phi(\theta)\ge\alpha\quad(\theta\in\Theta_1).
    \]

    若它在每个备择点的功效均不低于任何其他水平 $\alpha$ 的无偏检验，则称为一致最强无偏（UMPU）检验。

常数随机化检验 $\phi\equiv\alpha$ 是基准：无偏检验在每个备择点至少和这个基准一样强。

!!! success "引理 2（边界相似性）"

    假设所考虑的检验的功效函数连续。若 $\theta_b$ 同时属于 $\Theta_0$ 与 $\Theta_1$ 的闭包，则每个水平 $\alpha$ 的无偏检验都满足

    \[
    \beta_\phi(\theta_b)=\alpha.\tag{1}
    \]

??? proof "证明（点击展开）"

    取 $\theta_{0j}\in\Theta_0$ 与 $\theta_{1j}\in\Theta_1$ 分别趋向 $\theta_b$。由 $\beta_\phi(\theta_{0j})\le\alpha\le\beta_\phi(\theta_{1j})$，利用连续性取极限即得结论。若 $\theta_b$ 是原假设中的孤立点（例如点原假设），可取 $\theta_{0j}=\theta_b$。

**用法。** 先在所有满足边界等式的检验中求最强检验，再验证候选检验本身满足水平和无偏性。任何无偏竞争者都在这个较大的比较类中；但满足边界等式本身不等于无偏。

---

## 3. 广义 Neyman–Pearson 引理

设 $q_0,\ldots,q_m$ 为关于测度 $\mu$ 的可积实函数，$c_1,\ldots,c_m$ 为给定常数。约束函数可以取负值，例如后面用到的 $Tf_{\theta_0}$。

!!! success "定理 3（广义 Neyman–Pearson 引理）"

    若检验 $\phi^*$ 满足

    \[
    \int\phi^*q_j\,d\mu=c_j,\qquad j=1,\ldots,m,\tag{2}
    \]

    且存在常数 $a_1,\ldots,a_m$ 使

    \[
    \phi^*(x)=
    \begin{cases}
    1,&q_0(x)>\sum_{j=1}^m a_jq_j(x),\\
    0,&q_0(x)<\sum_{j=1}^m a_jq_j(x).
    \end{cases}\tag{3}
    \]

    在等号处可随机化。则 $\phi^*$ 在满足（2）的检验中最大化 $\int\phi q_0\,d\mu$。若可行约束改成 $\int\phi q_j\,d\mu\le c_j$，并且 $\phi^*$ 使各约束取等号、各 $a_j\ge0$，则同样最优。

??? proof "证明（点击展开）"

    对任一竞争检验 $\phi$，阈值形式逐点给出 $(\phi^*-\phi)(q_0-\sum_{j=1}^m a_jq_j)\ge0$。积分后得到

    \[
    \int(\phi^*-\phi)q_0\,d\mu
    \ge \sum_{j=1}^m a_j\int(\phi^*-\phi)q_j\,d\mu.\tag{4}
    \]

    等式约束下右侧为零；不等式约束下每个积分差与乘子均非负。两种情形都得到所需的最优性。

这可以理解为带逐点判别规则的拉格朗日乘子法。对固定备择 $\tilde\theta$，两个常见选择如下：

- 区间原假设：$q_0=f_{\tilde\theta}$、$q_1=f_{\theta_1}$、$q_2=f_{\theta_2}$，固定两个端点的拒绝概率。

- 点原假设：$q_0=f_{\tilde\theta}$、$q_1=f_{\theta_0}$、$q_2=Tf_{\theta_0}$，固定大小与功效的一阶导数。

---

## 4. 单参数指数族

考虑具有共同支撑的单参数指数族，其中 $\Theta$ 是区间、$C(\theta)>0$。假设功效连续；使用导数时，假定可在积分号下求导。

\[
f_\theta(x)=C(\theta)e^{\theta T(x)}h(x),\qquad\theta\in\Theta\subseteq\mathbb R.\tag{5}
\]

对归一化恒等式求导，得 $C'(\theta)/C(\theta)=-E_\theta T$，因此自然参数的得分与功效导数分别为

\[
\frac{\partial}{\partial\theta}\log f_\theta(X)
=\frac{C'(\theta)}{C(\theta)}+T=T-E_\theta T.\tag{5a}
\]

\[
\beta_\phi'(\theta)=E_\theta\!\left[\phi(X)(T-E_\theta T)\right]
=\operatorname{Cov}_\theta(\phi(X),T).\tag{5b}
\]

故零导数条件等价于检验函数与原假设下的得分正交。后面的证明使用两个几何事实：非平凡指数曲线在两接触点之间低于割线、在外侧高于割线；三个指数项的双交点比较可选出中央区间或外侧两尾。详见第 9 节。

---

## 5. 区间原假设与外侧备择

考虑以下检验问题：

\[
H:\theta_1\le\theta\le\theta_2,\qquad
K:\theta<\theta_1\ \text{or}\ \theta>\theta_2,\qquad\theta_1<\theta_2.\tag{6}
\]

允许在两个临界点随机化，定义双尾检验如下，其中 $r_i\in[0,1]$ 是边界拒绝概率。

\[
\phi^*(x)=
\begin{cases}
1,&T(x)<c_1\ \text{or}\ T(x)>c_2,\\
r_i,&T(x)=c_i,\ i=1,2,\\
0,&c_1<T(x)<c_2,
\end{cases}
\qquad c_1<c_2.\tag{7}
\]

!!! success "定理 4（区间原假设的 UMPU 检验）"

    若式（7）的临界点和随机化概率可选成使下式成立，则 $\phi^*$ 是问题（6）的水平 $\alpha$ 的 UMPU 检验。

    \[
    E_{\theta_1}\phi^*=E_{\theta_2}\phi^*=\alpha.\tag{8}
    \]

??? proof "证明（点击展开）"

    **区间内的水平。** 固定 $\tilde\theta\in(\theta_1,\theta_2)$，令 $\psi^*=1-\phi^*$。它满足两个端点约束 $E_{\theta_i}\psi^*=1-\alpha$。引理 8 的内侧比较给出正乘子，说明 $\psi^*$ 在这两个等式约束下最大化 $E_{\tilde\theta}\psi$。常数检验 $\psi_0\equiv1-\alpha$ 可行，因此

    \[
    E_{\tilde\theta}\psi^*\ge1-\alpha,\qquad E_{\tilde\theta}\phi^*\le\alpha.
    \]

    加上两个端点等式，$\phi^*$ 在整个原假设区间内的大小为 $\alpha$。

    **外侧的无偏性。** 固定 $\tilde\theta>\theta_2$ 或 $\tilde\theta<\theta_1$。引理 8 的外侧比较给出式（3）的阈值形式，因此定理 3 说明 $\phi^*$ 在满足（8）的检验中最强。与可行常数检验 $\phi_0\equiv\alpha$ 比较，得 $E_{\tilde\theta}\phi^*\ge\alpha$。

    **一致最优性。** 任取无偏水平 $\alpha$ 检验 $\tilde\phi$，由引理 2，两个端点都满足 $E_{\theta_i}\tilde\phi=\alpha$。在每个固定备择点重复同一广义 Neyman–Pearson 比较，得 $E_{\tilde\theta}\phi^*\ge E_{\tilde\theta}\tilde\phi$。

**临界点的存在与唯一性。** 精确检验由两个端点等式决定，不由等尾概率决定。定理以等式有解为前提，并不提供数值求解算法。正规连续模型中，接受概率随临界点连续变化；在适当的严格 MLR 和非退化条件下，解通常在零测集意义下唯一。格点模型中，移动临界点会使概率跳跃，边界随机化补充了连续调节的自由度。

**功效的形状。** 若比较中的严格符号区域有正概率，且候选检验与常数检验在其上不同，则相应积分不等式严格。在通常的非退化情形下，功效在原假设区间内部严格小于 $\alpha$，在两侧严格大于 $\alpha$，在端点等于 $\alpha$。

---

## 6. 点原假设与双侧备择

现考虑如下问题，并假设 $\theta_0$ 是自然参数空间的内点：

\[
H:\theta=\theta_0,\qquad K:\theta\ne\theta_0.\tag{9}
\]

无偏性和连续性给出精确大小；同时，$\theta_0$ 是功效函数的最小点。若功效可微，则

\[
\beta_\phi(\theta_0)=\alpha,\qquad \beta_\phi'(\theta_0)=0.\tag{10}
\]

在指数族（5）中，直接求导得到 $\beta_\phi'(\theta)=(C'(\theta)/C(\theta))E_\theta\phi+E_\theta(T\phi)$。用式（5a）–（5b），条件（10）等价于

\[
E_{\theta_0}\phi=\alpha,\qquad E_{\theta_0}(T\phi)=\alpha E_{\theta_0}T.\tag{11}
\]

!!! success "定理 5（点原假设的 UMPU 检验）"

    若式（7）的双尾检验 $\phi^*$ 满足式（11）的两个等式，则它是问题（9）的水平 $\alpha$ 的 UMPU 检验。

??? proof "证明（点击展开）"

    固定 $\tilde\theta\ne\theta_0$，令 $b=\tilde\theta-\theta_0\ne0$、$A=C(\tilde\theta)/C(\theta_0)>0$。以原假设密度相除后，广义 Neyman–Pearson 比较化为 $Ae^{bT}$ 与 $a_1+a_2T$ 的比较。

    取仿射函数经过 $Ae^{bt}$ 在 $c_1,c_2$ 处的两点。严格凸性保证指数曲线在两点之间低于割线、外侧高于割线。因此 $\phi^*$ 有广义 Neyman–Pearson 阈值形式，约束函数为 $f_{\theta_0}$ 与 $Tf_{\theta_0}$，在式（11）的约束下最大化给定备择点的功效。

    常数检验 $\phi_0\equiv\alpha$ 满足式（11），故 $E_{\tilde\theta}\phi^*\ge\alpha$，证明全局无偏。任意其他无偏水平检验 $\tilde\phi$ 又都必须满足式（11），所以同一比较给出 $E_{\tilde\theta}\phi^*\ge E_{\tilde\theta}\tilde\phi$。备择点是任意的，故得到 UMPU。

!!! note "必要条件、全局无偏与对称性"

    精确大小与零斜率只是一般检验无偏的必要条件；零斜率仅表示局部驻点。充分性来自双尾几何及在每个备择点与常数检验的比较。若原假设下 $T$ 关于 $a$ 对称，且 $\phi$ 是关于 $a$ 对称的 $T$ 的函数，则 $E_{\theta_0}[(T-a)\phi(T)]=0$，精确大小自动蕴含第二个矩约束。这就是对称模型中等尾精确、而偏斜模型中等尾未必精确无偏的原因。

---

## 7. 例子

### 7.1 方差已知的正态均值

设 $X_i\overset{\mathrm{iid}}{\sim}N(\theta,\sigma^2)$，$\sigma^2$ 已知。检验 $\theta=\theta_0$ 时，原假设下有

\[
Z=\frac{\sqrt n(\bar X-\theta_0)}{\sigma}\sim N(0,1).
\]

对称接受域 $-c\le Z\le c$ 满足 $E_{\theta_0}[Z\mathbf 1\{-c\le Z\le c\}]=0$。精确大小要求 $2\{1-\Phi(c)\}=\alpha$，所以 $c=z_{1-\alpha/2}$。由定理 5，UMPU 检验为

\[
\phi^*=\mathbf 1\{|Z|>z_{1-\alpha/2}\}.\tag{12}
\]

对称性简化了临界点的计算；最优性来自定理 5。若原假设改为 $\theta_1\le\theta\le\theta_2$，则在 $c_1\le\sum_iX_i\le c_2$ 时接受，两个临界点满足

\[
\Phi\!\left(\frac{c_2-n\theta_j}{\sqrt n\,\sigma}\right)
-\Phi\!\left(\frac{c_1-n\theta_j}{\sqrt n\,\sigma}\right)
=1-\alpha,\qquad j=1,2.\tag{13}
\]

这两个边界大小方程通常并不产生等尾概率。

### 7.2 均值已知的正态方差

设 $X_i\overset{\mathrm{iid}}{\sim}N(\mu,\sigma^2)$，$\mu$ 已知，检验 $\sigma^2=\sigma_0^2$ 对双侧备择。令

\[
V=\frac{\sum_{i=1}^n(X_i-\mu)^2}{\sigma_0^2}.
\]

原假设下 $V\sim\chi_n^2$，其 CDF 与密度分别记为 $K_n,k_n$。UMPU 接受域为 $c_1\le V\le c_2$。由于自然统计量与 $V$ 成正比，且 $E_0V=n$，接受概率与接受矩的条件为

\[
K_n(c_2)-K_n(c_1)=1-\alpha,\qquad
\int_{c_1}^{c_2}v k_n(v)\,dv=n(1-\alpha).\tag{14}
\]

因 $v k_n(v)=n k_{n+2}(v)$，第二个条件也可写为

\[
K_{n+2}(c_2)-K_{n+2}(c_1)=1-\alpha.\tag{15}
\]

利用 $K_{n+2}(v)=K_n(v)-(2v/n)k_n(v)$，可将矩条件换为下式，同时仍需保留式（14）中的精确大小方程：

\[
c_1k_n(c_1)=c_2k_n(c_2).\tag{16}
\]

也可以直接求尺度导数。令 $r=\sigma^2/\sigma_0^2$，则 $V=rY$，其中 $Y\sim\chi_n^2$。接受概率与在 $r=1$ 的导数为

\[
A(r)=K_n(c_2/r)-K_n(c_1/r),\qquad
A'(1)=-c_2k_n(c_2)+c_1k_n(c_1).
\]

拒绝功效在原假设处的零导数正是式（16）。卡方分布偏斜，等尾概率不一定平衡这个导数，因此通常的等尾卡方检验不一定无偏，也一般不同于精确 UMPU 检验；原假设分布近似对称时，等尾可作近似。

### 7.3 Poisson 均值与边界随机化

设 $X_i\overset{\mathrm{iid}}{\sim}\operatorname{Poisson}(\theta)$，$T=\sum_i X_i\sim\operatorname{Poisson}(\nu)$，其中 $\nu=n\theta$。对点原假设 $\theta=\theta_0>0$，令 $\nu_0=n\theta_0$，并记

\[
p_0(k)=e^{-\nu_0}\frac{\nu_0^k}{k!},\qquad k\ge0,\qquad p_0(-1)=0.
\]

对式（7），用 $a_i=1-r_i$ 表示在整数临界点 $c_i$ 的接受概率。接受概率与接受矩条件分别为

\[
\sum_{k=c_1+1}^{c_2-1}p_0(k)+\sum_{i=1}^2 a_i p_0(c_i)=1-\alpha,\tag{17}
\]

\[
\sum_{k=c_1+1}^{c_2-1}k p_0(k)+\sum_{i=1}^2 a_i c_i p_0(c_i)=\nu_0(1-\alpha).\tag{18}
\]

因 $k p_0(k)=\nu_0p_0(k-1)$，式（18）等价于

\[
\sum_{k=c_1}^{c_2-2}p_0(k)+\sum_{i=1}^2 a_i p_0(c_i-1)=1-\alpha.\tag{19}
\]

**求解方法。** 选择 $c_1<c_2$，从满足 $c_1<\nu_0<c_2$ 的整数对开始尝试。将式（17）–（18）看作以 $(a_1,a_2)$ 为未知量的二元线性方程组；若解不在 $[0,1]^2$ 中，调整临界点再求。找到可行解后核对两条方程。格点分布通常不能仅靠整数临界点同时满足两个条件；直接把分位数取整不能保证精确无偏。

### 7.4 二项比例：同样的离散机制

设 $T\sim\operatorname{Binomial}(n,p)$，检验 $H:p=p_0$，其中 $0<p_0<1$。自然参数为 $\theta=\log\{p/(1-p)\}$，自然统计量为 $T$。UMPU 双尾检验满足

\[
E_{p_0}\phi=\alpha,\qquad E_{p_0}(T\phi)=np_0\alpha.\tag{19a}
\]

计算接受矩时，可用

\[
k\binom nk p_0^k(1-p_0)^{n-k}
=np_0\binom{n-1}{k-1}p_0^{k-1}(1-p_0)^{n-k},\qquad 1\le k\le n.\tag{19b}
\]

当 $p_0=1/2$ 时，对称性使带适当随机化的等尾规则精确；当 $p_0$ 接近 0 或 1 时，原假设分布偏斜，精确 UMPU 的两尾分配可能明显不同于等尾。

---

## 8. 反向区间问题

现把原假设与备择的位置交换：

\[
H:\theta\le\theta_1\ \text{or}\ \theta\ge\theta_2,\qquad
K:\theta_1<\theta<\theta_2.\tag{20}
\]

!!! success "定理 6（中央拒绝域的 UMP 检验）"

    假设某检验在 $c_1<T<c_2$ 时拒绝、在两端可随机化、在区间外不拒绝，且 $\beta(\theta_1)=\beta(\theta_2)=\alpha$。则该检验是问题（20）的水平 $\alpha$ 的 UMP 检验。

??? proof "证明（点击展开）"

    其补检验是水平 $1-\alpha$ 的区间原假设双尾检验。定理 4 的无偏性结论保证原中央检验在区间外满足 $\beta(\theta)\le\alpha$；端点由等式控制。对固定的区间内部备择，引理 8 的内侧比较使用正乘子。于是定理 3 的不等式版本表明，中央检验在仅要求 $\beta(\theta_i)\le\alpha$（$i=1,2$）的检验中最强。问题（20）的所有水平 $\alpha$ 检验都满足这些约束，因此结论是普通的 UMP，不必限制比较对象为无偏检验。

---

## 9. 附录：双交点几何

!!! success "引理 7（指数函数与割线）"

    设 $b\ne0$、$c_1<c_2$。存在唯一仿射函数 $L(t)=u+vt$ 满足 $L(c_i)=e^{bc_i}$（$i=1,2$），并且

    \[
    e^{bt}<L(t)\quad(c_1<t<c_2),\qquad
    e^{bt}>L(t)\quad(t<c_1\ \text{or}\ t>c_2).\tag{21}
    \]

??? proof "证明（点击展开）"

    严格凸性直接给出区间内不等式。若 $t>c_2$，则 $[c_1,c_2]$ 上的割线斜率严格小于 $[c_2,t]$ 上的割线斜率；移项即得外侧不等式。若 $t<c_1$，同理比较 $[t,c_1]$ 和 $[c_1,c_2]$ 上的割线斜率。

!!! success "引理 8（三条指数曲线）"

    固定 $c_1<c_2$，令 $g(\theta,t)=C(\theta)e^{\theta t}$。**外侧比较：** 若 $\theta_1<\theta_2<\tilde\theta$，则存在 $a_1<0<a_2$ 使

    \[
    g(\tilde\theta,t)>a_1g(\theta_1,t)+a_2g(\theta_2,t)
    \quad\Longleftrightarrow\quad t\notin[c_1,c_2].\tag{22}
    \]

    若 $\tilde\theta<\theta_1<\theta_2$，同样有式（22），但此时 $a_2<0<a_1$。

    **内侧比较：** 若 $\theta_1<\tilde\theta<\theta_2$，则存在 $a_1,a_2>0$ 使

    \[
    g(\tilde\theta,t)>a_1g(\theta_1,t)+a_2g(\theta_2,t)
    \quad\Longleftrightarrow\quad c_1<t<c_2.\tag{23}
    \]

    两种情形均恰在 $c_1,c_2$ 处取等号。

??? proof "证明（点击展开）"

    由 $g(\tilde\theta,c_i)=a_1g(\theta_1,c_i)+a_2g(\theta_2,c_i)$（$i=1,2$）解出两个乘子。系数矩阵的行列式是

    \[
    D=C(\theta_1)C(\theta_2)e^{\theta_1c_2+\theta_2c_1}
    \left[e^{(\theta_1-\theta_2)(c_1-c_2)}-1\right]>0.\tag{24}
    \]

    对上侧备择 $\theta_1<\theta_2<\tilde\theta$，Cramer 法则给出 $a_1<0<a_2$。把负项移到左边，再除以 $g(\theta_2,t)$。左边是两个不同指数项的正线性组合，严格凸，在 $c_1,c_2$ 处均等于常数 $a_2$，所以中间低于该常数、两侧高于该常数。从而得到式（22）。下侧备择按反向的参数顺序同理处理。

    对内侧备择 $\theta_1<\tilde\theta<\theta_2$，Cramer 法则给出 $a_1,a_2>0$。两边除以 $g(\tilde\theta,t)$，右侧成为

    \[
    a_1\frac{C(\theta_1)}{C(\tilde\theta)}e^{(\theta_1-\tilde\theta)t}
    +a_2\frac{C(\theta_2)}{C(\tilde\theta)}e^{(\theta_2-\tilde\theta)t}.
    \]

    这是严格凸函数，在两接触点处等于 1，在两点之间小于 1，在外侧大于 1，从而得到式（23）。

---

## 10. UMPU 证明检查表

1. 找到原假设和备择的共同边界，验证功效函数连续。

2. 把无偏性转化为边界上的等式；若为内点处的点原假设，适当时加上零导数约束。

3. 对每个固定备择，写出广义 Neyman–Pearson 阈值形式。

4. 检查阈值比较是否给出所需的双尾或中央区域。

5. 验证原假设下的水平控制，再与常数随机化检验比较以证明全局无偏。

6. 与任意其他无偏水平检验比较，建立无偏类中的一致最优性。

7. 对离散模型，解边界随机化方程，不要直接把临界点取整。

始终将**正确的大小、全局无偏、无偏类中的一致最优**区分开来。
