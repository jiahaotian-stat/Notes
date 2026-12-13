# 第十四章：含干扰参数的条件 UMPU 检验

课程：0611243 高等数理统计。主讲：Hanxuan Ye。讲义整理：课程笔记。

---

## 1. 全秩多参数指数族

考虑共同支撑上的指数族，其中 $\theta$ 是感兴趣的标量参数，$\phi\in\mathbb R^k$ 是干扰参数。假设自然参数空间包含非空开集。

\[
dP_{\theta,\phi}(x)
=C(\theta,\phi)\exp\{\theta U(x)+\phi^{\mathsf T}T(x)\}\,d\mu(x),
\qquad(\theta,\phi)\in\Theta\subseteq\mathbb R^{k+1}.\tag{1}
\]

!!! success "定理 1（自然统计量的完全充分性）"

    $S=(U,T)$ 对 $(\theta,\phi)$ 充分。若可积函数 $g(S)$ 对某个自然参数开集上每个 $(\theta,\phi)$ 都满足 $E_{\theta,\phi}g(S)=0$，则 $g(S)=0$ 在整个族下几乎处处成立。因此 $S$ 也完全。

??? proof "证明（点击展开）"

    充分性由因子分解定理得到。为证明完全性，令 $\nu$ 是 $\mu$ 在 $S$ 下的像测度，并取该开集内的参数 $\eta_0=(\theta_0,\phi_0)$。定义有限有符号测度 $dM(s)=g(s)e^{\eta_0^{\mathsf T}s}\,d\nu(s)$。对零点邻域内任意 $h$，零期望条件给出

    \[
    \int e^{h^{\mathsf T}s}\,dM(s)=0.\tag{2}
    \]

    这是 $M$ 的双边 Laplace 变换。由零点邻域上 Laplace 变换的唯一性，$M=0$，从而 $g=0$ 在 $\nu$ 下几乎处处成立。由于指数族密度相对于共同基准测度严格为正，同一个零测集适用于所有参数。

**充分性和完全性的分工。** 由充分性，任意检验 $\varphi(X)$ 可替换为与参数无关的 $E[\varphi(X)\mid U,T]$ 而不改变功效。这里不需要完全性。完全性在后面用于把对每个干扰参数成立的无条件约束变成给定 $T$ 的约束。

$(U,T)$ 的诱导分布为

\[
dP^*_{\theta,\phi}(u,t)=C(\theta,\phi)e^{\theta u+\phi^{\mathsf T}t}\,d\nu(u,t).\tag{3}
\]

贯穿本章的四类问题如下，其中 $\theta_1<\theta_2$。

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

## 2. 条件化消去干扰参数

!!! success "引理 2（条件单参数指数族）"

    给定 $T=t$，$U$ 的正则条件分布可取如下形式（对几乎所有 $t$），不含干扰参数 $\phi$：

    \[
    dP_\theta^t(u)=C_t(\theta)e^{\theta u}\,d\nu_t(u).\tag{4}
    \]

??? proof "证明（点击展开）"

    将共同基准测度分解为 $\nu(du,dt)=\nu_t(du)\nu_T(dt)$。如需使用概率测度作分解，可先选一个参考参数得到参考联合分布，再将对应的指数权重吸收到基准核与边际测度中。由式（3），固定 $t$ 时，$C(\theta,\phi)e^{\phi^{\mathsf T}t}$ 不随 $u$ 变化，归一化时抵消，故 $C_t(\theta)^{-1}=\int e^{\theta u}\,d\nu_t(u)$。

固定 $\theta=\theta_j$，将 $u$ 积掉，得到 $T$ 的干扰参数指数族：

\[
dP^T_{\theta_j,\phi}(t)=A_j(\phi)e^{\phi^{\mathsf T}t}\,d\nu_j(t),
\qquad
d\nu_j(t)=\left[\int e^{\theta_j u}\,d\nu_t(u)\right]d\nu_T(t).\tag{5}
\]

若切片 $\omega_j=\{\phi:(\theta_j,\phi)\in\Theta\}$ 包含 $\mathbb R^k$ 中的非空开集，则定理 1 在维数 $k$ 下表明：$T$ 对式（5）的干扰子族完全充分。主定理真正用到的是每个相关边界切片上的完全性。

---

## 3. 四类条件候选检验

对给定 $t$，式（4）回到第十二、十三章的单参数指数族。用 $E_\theta^t$ 表示式（4）下的期望。下列临界值及随机化概率均取为 $t$ 的可测函数。

### 3.1 单侧问题

对 $H_1$ 与 $K_1$，在右尾拒绝，临界点可随机化：

\[
\varphi_1(u,t)=
\begin{cases}
1,&u>c(t),\\
r(t),&u=c(t),\\
0,&u<c(t),
\end{cases}
\qquad E_{\theta_0}^t\varphi_1=\alpha.\tag{6}
\]

由 $u$ 的单调似然比及 Karlin–Rubin 定理，这是条件水平 $\alpha$ 的 UMP 检验。

### 3.2 点原假设

对 $H_2$ 与 $K_2$，在两尾拒绝：

\[
\varphi_2(u,t)=
\begin{cases}
1,&u<c_1(t)\ \text{or}\ u>c_2(t),\\
r_i(t),&u=c_i(t),\ i=1,2,\\
0,&c_1(t)<u<c_2(t).
\end{cases}\tag{7}
\]

其条件大小与矩方程为

\[
E_{\theta_0}^t\varphi_2=\alpha,\qquad
E_{\theta_0}^t(U\varphi_2)=\alpha E_{\theta_0}^tU.\tag{8}
\]

由第十三章，这是条件 UMPU 检验。

### 3.3 区间原假设与外侧原假设

对 $H_3$ 与 $K_3$，仍用式（7）的双尾形式；对 $H_4$ 与 $K_4$，改在条件中央区间拒绝，两类检验都允许边界随机化：

\[
E_{\theta_i}^t\varphi_3=\alpha,\qquad i=1,2.\tag{9}
\]

\[
E_{\theta_i}^t\varphi_4=\alpha,\qquad i=1,2.\tag{10}
\]

第十三章给出式（9）的条件 UMPU 性及式（10）的条件 UMP 性。对 $T$ 积分立刻给出无条件的水平控制和无偏性；要与所有无条件无偏检验比较，还需要下面的完全性论证。

---

## 4. 条件 UMPU 主定理

!!! success "定理 3（从条件最优到无条件 UMPU）"

    假设式（1）成立，相关边界切片满足式（5）后的开集条件；在这些边界，固定干扰参数时可从所需的原假设与备择一侧逼近，且功效连续。对点原假设，还要求 $\theta_0$ 是固定干扰参数时的内点，且可对功效在积分号下求导。若存在可测的条件临界点及随机化概率，则 $\varphi_i$ 是 $H_i$ 对 $K_i$ 的水平 $\alpha$ 的 UMPU 检验（$i=1,2,3,4$）。

??? proof "证明（点击展开）"

    **候选检验。** 单参数结果给出给定 $T=t$ 时的水平和无偏性。按 $T$ 的边际分布积分，该结论对每个干扰参数值均成立。

    **竞争检验的条件大小。** 任取无偏水平 $\alpha$ 检验，由充分性不妨写成 $\varphi(U,T)$。对每个共同边界 $\theta_j$，连续性与无偏性给出

    \[
    E_{\theta_j,\phi}\varphi(U,T)=\alpha,\qquad \phi\in\omega_j.\tag{11}
    \]

    令 $q_j(t)=E_{\theta_j}^t[\varphi(U,t)]$。式（4）使 $q_j$ 不含干扰参数，而式（11）给出 $E_{\theta_j,\phi}[q_j(T)-\alpha]=0$ 对所有 $\phi\in\omega_j$ 成立。由式（5）的完全性，

    \[
    q_j(t)=\alpha\quad\text{a.e.}\tag{12}
    \]

    各分布相对于共同基准测度的密度严格为正，因此可取对所有参数均为零概率的例外集。

    **点原假设的条件矩。** 固定 $\phi$，无偏检验的功效在 $\theta_0$ 取最小值，因此导数为零。由指数族的得分公式及式（11）得

    \[
    0=\left.\frac{\partial}{\partial\theta}E_{\theta,\phi}\varphi\right|_{\theta=\theta_0}
    =E_{\theta_0,\phi}(U\varphi)-\alpha E_{\theta_0,\phi}U.\tag{13}
    \]

    令 $m(t)=E_{\theta_0}^t[U\varphi(U,t)]-\alpha E_{\theta_0}^tU$。由式（13），其期望对每个干扰参数均为零，再用完全性得到 $m(t)=0$ 几乎处处成立。因此竞争检验必满足式（8）。

    **逐点比较再积分。** 在每个固定备择点，对几乎所有 $t$，候选与竞争检验满足同样的条件等式。单参数最优性给出

    \[
    E_\theta^t[\varphi_i(U,t)]\ge E_\theta^t[\varphi(U,t)].
    \]

    按备择下 $T$ 的边际分布积分，即得任意干扰参数值下的无条件功效支配。

完全性只在式（12）及式（13）之后使用。没有完全性，对每个干扰参数都成立的无条件相似性未必推出条件相似性，因而条件最优不自动推出无条件最优。

---

## 5. 自然参数线性函数的检验

设感兴趣的参数为

\[
\tau=a_0\theta+a^{\mathsf T}\phi,\qquad (a_0,a^{\mathsf T})\ne0.\tag{14}
\]

若 $a_0\ne0$，将 $\theta=(\tau-a^{\mathsf T}\phi)/a_0$ 代入指数项，得到

\[
\tau U^*+\phi^{\mathsf T}T^*,\qquad
U^*=\frac U{a_0},\qquad T^*=T-\frac a{a_0}U.\tag{15}
\]

因此在相应条件成立时，对 $T^*$ 条件化即可将四类检验用于 $\tau$。若 $a_0=0$，则选一个系数非零的自然参数坐标重新标记，再作同样的变换。讲义所说的 Zhang 的「线性型」推广针对自然参数的线性函数，并不特指线性回归模型。

---

## 6. 统计量变换与独立性

条件规则最初由 $U$ 与随 $t$ 变化的临界点表示。用熟悉的枢轴量 $V=V(U,T)$ 替换时，单调性只保留拒绝域的形状。临界点能否取常数，还需验证边界分布。

!!! success "定理 4（变换与独立性）"

    **(i)** 若每个 $t$ 下 $u\mapsto V(u,t)$ 严格递增，则条件尾部或中央拒绝域可改写为 $V$ 的区域。若在每个相关边界 $\theta_j$、对所有干扰参数都有 $V\perp T$，则 $V$ 的边界分布不依赖于 $t$ 或 $\phi$。因此对 $H_1,H_3,H_4$，若临界点与随机化方程有解，可在 $V$ 的尺度上取常数解。

    **(ii)** 对点原假设 $H_2$，若进一步满足

    \[
    V=a(T)U+b(T),\qquad a(T)>0.\tag{16}
    \]

    则条件（8）等价于

    \[
    E_{\theta_0}(\varphi_2\mid T)=\alpha,\qquad
    E_{\theta_0}(V\varphi_2\mid T)=\alpha E_{\theta_0}(V\mid T).\tag{17}
    \]

    若在 $\theta_0$ 时 $V\perp T$，则可以在 $V$ 的尺度上选取常数临界点及随机化概率。

??? proof "证明（点击展开）"

    严格单调使 $U>c(t)$ 对应于 $V>d(t)$，也保持区间的次序。独立性给出 $\mathcal L_{\theta_j,\phi}(V\mid T=t)=\mathcal L_{\theta_j,\phi}(V)$，左边由式（4）不含干扰参数，因此公共边际分布也不含干扰参数。在点原假设情形，用 $U=(V-b(T))/a(T)$ 代入式（8）的矩方程，并用大小方程消去含 $b(T)$ 的项，即得式（17）。独立性使大小和矩方程都不再随 $t$ 改变。

!!! note "非线性枢轴量：用对称性替代仿射性"

    若点原假设下 $U-m(T)$ 的条件分布关于零对称，$V=v_T(U-m(T))$ 对每个 $T$ 都是严格递增奇函数的变换，且 $V\perp T$，则对称接受域满足

    \[
    E_{\theta_0}\!\left[(U-m(T))\mathbf 1\{|V|<c\}\mid T\right]=0.
    \]

    结合精确条件大小，即得到式（8）的矩条件；若有边界质量，可对两端作对称随机化。双侧 Student 检验靠的是该对称性论证，而不是定理 4 的仿射条件。

**如何证明独立性。** 在边界子模型中，式（5）使 $T$ 对干扰参数完全充分。若 $V$ 的边界边际分布不含干扰参数，则 $V$ 是该子模型的辅助统计量，Basu 定理推出 $V\perp T$。本章的正态例子也可用第 12 节的正交分解直接证明。

---

## 7. 均值未知的正态方差

设 $X_1,\ldots,X_n\overset{\mathrm{iid}}{\sim}N(a,\sigma^2)$，$n\ge2$。密度的指数项（略去只依赖参数的项）为 $-\sum_i x_i^2/(2\sigma^2)+(a/\sigma^2)\sum_i x_i$，故取

\[
\theta=-\frac1{2\sigma^2},\qquad \phi=\frac a{\sigma^2},
\qquad U=\sum_{i=1}^n X_i^2,\qquad T=\sum_{i=1}^n X_i.\tag{18}
\]

给定 $T$，残差平方和是 $U$ 的递增仿射函数：

\[
R=\sum_{i=1}^n(X_i-\bar X)^2=U-\frac{T^2}{n}.\tag{19}
\]

由正态投影分解，$R\perp T$。在 $\sigma^2=\sigma_0^2$ 时，

\[
Q=\frac R{\sigma_0^2}\sim\chi^2_{n-1}.\tag{20}
\]

### 7.1 单侧方差检验

因为 $\sigma^2\le\sigma_0^2$ 等价于 $\theta\le\theta_0=-1/(2\sigma_0^2)$，所以对备择 $\sigma^2>\sigma_0^2$，水平 $\alpha$ 的 UMPU 检验在下式成立时拒绝：

\[
Q>\chi^2_{n-1,1-\alpha}.\tag{21}
\]

临界值不依赖于未知均值；这里分布符号的最后一个下标表示分位数水平。

### 7.2 双侧方差检验

对 $H:\sigma^2=\sigma_0^2$ 和 $K:\sigma^2\ne\sigma_0^2$，在 $Q<c_1$ 或 $Q>c_2$ 时拒绝。记 $K_d,k_d$ 为 $\chi_d^2$ 的分布函数与密度。由式（17），接受概率与接受矩分别满足

\[
K_{n-1}(c_2)-K_{n-1}(c_1)=1-\alpha,\tag{22}
\]

\[
\int_{c_1}^{c_2} qk_{n-1}(q)\,dq=(n-1)(1-\alpha).\tag{23}
\]

由于 $qk_{n-1}(q)=(n-1)k_{n+1}(q)$，式（23）等价于

\[
K_{n+1}(c_2)-K_{n+1}(c_1)=1-\alpha.\tag{24}
\]

保留式（22），矩条件还可改写成

\[
c_1k_{n-1}(c_1)=c_2k_{n-1}(c_2).\tag{25}
\]

通常的等尾卡方检验在自由度较大时可作近似，但一般不是精确 UMPU 检验。相比第十三章的已知均值情形，估计均值移除一个正交方向，故自由度由 $n$ 变为 $n-1$。

---

## 8. 方差未知的正态均值

沿用单样本正态模型，将似然指数写成 $n(a-a_0)(\bar X-a_0)/\sigma^2-\sum_i(X_i-a_0)^2/(2\sigma^2)$（略去只依赖参数的项）。取

\[
\theta=\frac{n(a-a_0)}{\sigma^2},\qquad \phi=-\frac1{2\sigma^2},
\qquad U=\bar X-a_0,\qquad T=\sum_{i=1}^n(X_i-a_0)^2.\tag{26}
\]

样本方差为 $S^2=\sum_i(X_i-\bar X)^2/(n-1)=(T-nU^2)/(n-1)$，Student 统计量为

\[
V=\frac{\sqrt n(\bar X-a_0)}S
=\frac{\sqrt{n-1}\,U}{\sqrt{T/n-U^2}}.\tag{27}
\]

给定 $T=t$，$V$ 是 $U$ 的严格递增奇函数。在 $a=a_0$ 下，$T/\sigma^2$ 是球对称标准正态向量的平方半径，而 $V$ 只依赖其方向，故

\[
V\sim t_{n-1},\qquad V\perp T.\tag{28}
\]

### 8.1 单侧 Student 检验

原假设 $a\le a_0$ 等价于 $\theta\le0$。由单调性、独立性与定理 3，UMPU 检验在以下情形拒绝：

\[
V>t_{n-1,1-\alpha}.\tag{29}
\]

定理 3 是从枢轴量表示的条件候选得到无条件 UMPU 结论的关键。

### 8.2 双侧 Student 检验

原假设 $a=a_0$ 下，给定 $T=t$，$U$ 的条件分布关于零对称。$V$ 虽不是仿射函数，但它是严格递增奇函数，故第 6 节的对称性论证给出双侧 UMPU 拒绝域：

\[
|V|>t_{n-1,1-\alpha/2}.\tag{30}
\]

---

## 9. 两个独立正态样本的方差比

设两组独立样本 $X_1,\ldots,X_m\overset{\mathrm{iid}}{\sim}N(a,\sigma_1^2)$、$Y_1,\ldots,Y_n\overset{\mathrm{iid}}{\sim}N(b,\sigma_2^2)$，两均值未知，且 $m,n\ge2$。将方差比与 $\Delta_0>0$ 比较。略去仅依赖参数的项，似然指数为

\[
\begin{aligned}
&-\frac1{2\sigma_1^2}\left(\sum_iX_i^2+\frac1{\Delta_0}\sum_jY_j^2\right)
+\left(\frac1{2\sigma_1^2\Delta_0}-\frac1{2\sigma_2^2}\right)\sum_jY_j^2\\
&\qquad+\frac{ma}{\sigma_1^2}\bar X+\frac{nb}{\sigma_2^2}\bar Y.
\end{aligned}
\]

因此可取

\[
\theta=\frac1{2\sigma_1^2\Delta_0}-\frac1{2\sigma_2^2},\qquad
U=\sum_jY_j^2,\qquad
T=\left(\sum_iX_i^2+\frac1{\Delta_0}\sum_jY_j^2,\bar X,\bar Y\right).\tag{31}
\]

边界 $\sigma_2^2/\sigma_1^2=\Delta_0$ 等价于 $\theta=0$。令 $S_X^2,S_Y^2$ 为通常的无偏样本方差，定义

\[
W=\frac{(n-1)S_Y^2/\Delta_0}{(m-1)S_X^2+(n-1)S_Y^2/\Delta_0}.\tag{32}
\]

给定 $T$，分母固定、分子是 $U$ 的递增仿射函数。边界上有

\[
W\sim\operatorname{Beta}\!\left(\frac{n-1}{2},\frac{m-1}{2}\right),
\qquad W\perp T.\tag{33}
\]

因此定理 4 的两部分都适用于 $W$。通常的 $F$ 统计量是 $W$ 的严格递增变换，在边界上服从 $F_{n-1,m-1}$ 分布：

\[
F=\frac{S_Y^2/\Delta_0}{S_X^2}
=\frac{W/(n-1)}{(1-W)/(m-1)}.\tag{34}
\]

### 9.1 单侧方差比检验

因为 $\sigma_2^2/\sigma_1^2\le\Delta_0$ 等价于 $\theta\le0$，对右侧备择，UMPU 检验在下式成立时拒绝：

\[
F>F_{n-1,m-1,1-\alpha}.\tag{35}
\]

### 9.2 双侧方差比检验

对方差比等于 $\Delta_0$ 的点原假设，精确 UMPU 接受域为 $w_1<W<w_2$。记 $b_{r,s}$ 为 Beta 密度，则

\[
\int_{w_1}^{w_2}b_{(n-1)/2,(m-1)/2}(w)\,dw=1-\alpha,\tag{36}
\]

\[
\int_{w_1}^{w_2}w b_{(n-1)/2,(m-1)/2}(w)\,dw
=(1-\alpha)\frac{n-1}{m+n-2}.\tag{37}
\]

用式（34）把 $w_i$ 变换为 $F$ 尺度上的 $c_i$。记 $G,g$ 为 $F_{n-1,m-1}$ 的分布函数和密度，则等价条件为

\[
G(c_2)-G(c_1)=1-\alpha,\qquad c_1g(c_1)=c_2g(c_2).\tag{38}
\]

为直接看出第二式，令 $\gamma=\Delta_0\sigma_1^2/\sigma_2^2$，则 $\gamma F$ 服从边界 $F$ 分布，接受概率为 $G(\gamma c_2)-G(\gamma c_1)$。其在 $\gamma=1$ 的导数是 $c_2g(c_2)-c_1g(c_1)$，无偏性要求其为零。反之，边界下 $c g(c)=w(1-w)b_{(n-1)/2,(m-1)/2}(w)$；对右侧中 $w(1-w)b_{(n-1)/2,(m-1)/2}(w)$ 求导并积分，即可用大小方程将第二式还原为式（37）。通常的等尾 $F$ 检验并非一般的精确 UMPU 检验。

---

## 10. 公共方差未知的两个正态均值

设 $X_1,\ldots,X_m\overset{\mathrm{iid}}{\sim}N(a,\sigma^2)$ 与 $Y_1,\ldots,Y_n\overset{\mathrm{iid}}{\sim}N(b,\sigma^2)$ 是独立样本。感兴趣的自然参数及统计量为

\[
\theta=\frac{b-a}{\sigma^2/n+\sigma^2/m},\qquad U=\bar Y-\bar X.\tag{39}
\]

取干扰统计量

\[
T=\left(m\bar X+n\bar Y,\ \sum_iX_i^2+\sum_jY_j^2\right).\tag{40}
\]

对应的两个干扰自然参数为 $(ma+nb)/\{(m+n)\sigma^2\}$ 和 $-1/(2\sigma^2)$，故符合式（1）。合并样本方差与 Student 统计量为

\[
S_p^2=\frac{\sum_i(X_i-\bar X)^2+\sum_j(Y_j-\bar Y)^2}{m+n-2},
\qquad
V=\frac{\bar Y-\bar X}{S_p\sqrt{1/n+1/m}}.\tag{41}
\]

给定 $T$，组内残差平方和等于总平方和减去总均值方向的平方长度及 $(mn/(m+n))U^2$，故 $V$ 关于 $U$ 严格递增且为奇函数。在 $b=a$ 时，

\[
V\sim t_{m+n-2},\qquad V\perp T.\tag{42}
\]

检验 $b\le a$ 对 $b>a$ 的单侧 UMPU 拒绝域为

\[
V>t_{m+n-2,1-\alpha}.\tag{43}
\]

条件对称性给出检验 $b=a$ 对 $b\ne a$ 的双侧 UMPU 拒绝域：

\[
|V|>t_{m+n-2,1-\alpha/2}.\tag{44}
\]

公共方差假设不可省略。Welch 检验处理的是不同的问题，不继承这里的精确 UMPU 结论。

---

## 11. 正态线性模型中的直接推广

设 $Y\sim N_n(X\beta,\sigma^2 I_n)$，$X$ 为列满秩的 $n\times p$ 矩阵，且 $p<n$。由正交投影，

\[
\widehat\beta=(X^{\mathsf T}X)^{-1}X^{\mathsf T}Y,\qquad
\frac{\mathrm{RSS}}{\sigma^2}\sim\chi^2_{n-p},\qquad
\widehat\beta\perp\mathrm{RSS}.\tag{45}
\]

对单个非零对比 $a^{\mathsf T}\beta=a_0$，在原假设下有

\[
T_a=\frac{a^{\mathsf T}\widehat\beta-a_0}
{\widehat\sigma\sqrt{a^{\mathsf T}(X^{\mathsf T}X)^{-1}a}}
\sim t_{n-p},\qquad
\widehat\sigma^2=\frac{\mathrm{RSS}}{n-p}.\tag{46}
\]

单侧与双侧检验分别用 $T_a>t_{n-p,1-\alpha}$ 与 $|T_a|>t_{n-p,1-\alpha/2}$（单侧备择朝较大对比值）。条件 UMPU 论证同前：在设计空间内沿对比方向与其正交补分解，再给定其余拟合坐标以及中心化的对比分量与残差的总平方长度。在原假设下，后两部分合成的向量为零均值球对称正态，故 $T_a$ 与给定的统计量独立，且条件对比坐标关于零对称。

若有 $q$ 个线性独立约束 $C\beta=d$，则原假设下

\[
F=\frac{(C\widehat\beta-d)^{\mathsf T}
[C(X^{\mathsf T}X)^{-1}C^{\mathsf T}]^{-1}
(C\widehat\beta-d)/q}{\mathrm{RSS}/(n-p)}
\sim F_{q,n-p}.\tag{47}
\]

这是正态线性模型的精确似然比检验，也是相应的不变检验。若 $q>1$，备择是向量，不能直接用单参数定理称其为 UMPU。单因素方差分析正是 $C\beta=d$ 表示各组均值相等的特例。

---

## 12. 附录：正态几何及独立性的证明

### 12.1 单样本：均值方向与残差子空间

令 $\mathbf 1=(1,\ldots,1)^{\mathsf T}$、$P=\mathbf 1\mathbf 1^{\mathsf T}/n$。对 $X\sim N_n(a\mathbf 1,\sigma^2 I_n)$，

\[
PX=\bar X\mathbf 1,\qquad (I-P)X=X-\bar X\mathbf 1,\qquad
\operatorname{Cov}(PX,(I-P)X)=\sigma^2 P(I-P)=0.
\]

这两个向量联合正态且不相关，故独立。残差在 $n-1$ 维子空间的正交规范基下有独立的 $N(0,\sigma^2)$ 坐标，因此

\[
\frac{\|(I-P)X\|^2}{\sigma^2}
=\frac{\sum_i(X_i-\bar X)^2}{\sigma^2}\sim\chi^2_{n-1},
\qquad \|(I-P)X\|^2\perp\bar X.
\]

对均值检验，在 $a=a_0$ 时令 $Z=(X-a_0\mathbf 1)/\sigma=R_0\Omega$，其中 $R_0=\|Z\|$、$\Omega=Z/\|Z\|$。球对称性给出 $R_0\perp\Omega$，且 $R_0^2=T/\sigma^2$。式（27）只由 $\Omega$ 决定，所以 $V\perp T$。另一方面，

\[
\frac{\sqrt n(\bar X-a_0)}{\sigma}\sim N(0,1),\qquad
\frac{(n-1)S^2}{\sigma^2}\sim\chi^2_{n-1}.
\]

二者独立，按自由度标准化后构造比值即得 $t_{n-1}$ 分布。

### 12.2 两样本方差

分别应用单样本投影，得到相互独立且与两样本均值独立的变量

\[
A=\frac{(n-1)S_Y^2}{\sigma_2^2}\sim\chi^2_{n-1},\qquad
B=\frac{(m-1)S_X^2}{\sigma_1^2}\sim\chi^2_{m-1}.
\]

在 $\sigma_2^2/\sigma_1^2=\Delta_0$ 下，$W=A/(A+B)$ 服从参数为 $(n-1)/2,(m-1)/2$ 的 Beta 分布，且与 $A+B$ 独立。式（31）中的首个干扰统计量为 $\sigma_1^2(A+B)+m\bar X^2+n\bar Y^2/\Delta_0$；其余两个为样本均值，故 $W\perp T$。此外，

\[
\frac{W/(n-1)}{(1-W)/(m-1)}=\frac{A/(n-1)}{B/(m-1)}.
\]

右侧给出边界 $F_{n-1,m-1}$ 分布。

### 12.3 两样本均值、合并残差与球对称性

对比 $\bar Y-\bar X$ 的方差为 $\sigma^2(1/n+1/m)$。它的方向与总均值方向 $m\bar X+n\bar Y$ 和两组的残差子空间均正交。标准化的对比与合并残差平方和除以 $\sigma^2$ 后得到的 $\chi^2_{m+n-2}$ 变量独立，构造比值即得式（42）的 $t_{m+n-2}$ 分布。

为验证 $V\perp T$，注意在 $b=a$ 下，去掉总均值方向后的向量在其正交补上是零均值球对称正态，且独立于总均值坐标。$V$ 只依赖这个向量的方向，而式（40）只依赖其半径及总均值坐标；同一球对称性也给出条件对比关于零对称。

### 12.4 一般线性模型

令 $P_X=X(X^{\mathsf T}X)^{-1}X^{\mathsf T}$。$P_XY$ 与 $(I-P_X)Y$ 联合正态且协方差为零，因而独立。前者决定 $\widehat\beta$，后者的平方长度为 $\mathrm{RSS}$；在残差子空间的正交规范基下，$\mathrm{RSS}/\sigma^2$ 是 $n-p$ 个独立标准正态变量的平方和。这证明了式（45），再用独立的残差尺度标准化单个正态对比，得到式（46）。

对 $q$ 个约束，式（47）分子中的二次型除以 $\sigma^2$ 后服从 $\chi_q^2$，且独立于残差的 $\chi^2_{n-p}$ 变量；分别再除以对应的自由度并取比值得到 $F_{q,n-p}$ 分布。

---

## 13. 条件 UMPU 证明检查表

1. 验证共同支撑，以及所需的自然参数切片包含开集。

2. 证明 $(U,T)$ 充分，并验证边界干扰子族中 $T$ 的完全性。

3. 推导给定 $T=t$ 时不含干扰参数的条件分布。

4. 验证候选检验的条件大小；对点原假设，还要验证条件矩方程。

5. 用完全性证明所有无偏竞争检验都必须满足同一组条件等式。

6. 若换用枢轴量，验证它在给定 $T$ 时关于 $U$ 单调。

7. 用 $V\perp T$ 等理由说明为什么临界值可取常数；单调性本身并不充分。

8. 对双侧检验，用仿射变换保留矩方程；若枢轴量非线性，则需单独验证矩条件，例如用条件对称性。
