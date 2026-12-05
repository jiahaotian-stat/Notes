# 第十一节：特征值扰动与 QR 迭代

本节接续上一节的 Schur 分解与 Gershgorin 圆盘定理：先估计矩阵扰动造成的特征值变化，再从幂法、反幂法和正交迭代推导 QR 迭代。

---

## 1. 特征值扰动（5.2 续）

### 1.1 Bauer–Fike 定理

!!! success "定理（Bauer–Fike）"

    设 $A,E\in\mathbb C^{n\times n}$，$A$ 可对角化，且 $X^{-1}AX=D=\operatorname{diag}(\lambda_1,\ldots,\lambda_n)$。对任意 $\mu\in\lambda(A+E)$，以及任意由向量 $p$ 范数诱导的矩阵范数（$1\le p\le\infty$），有

    \[
    \min_{\lambda\in\lambda(A)}|\lambda-\mu|\le\kappa_p(X)\|E\|_p,\qquad
    \kappa_p(X)=\|X\|_p\|X^{-1}\|_p.
    \]

??? proof "证明（点击展开）"

    若 $\mu\in\lambda(A)$，左端为零。否则，令 $\delta=\min_{\lambda\in\lambda(A)}|\lambda-\mu|>0$。由于 $A+E-\mu I$ 奇异，与它相似的矩阵也奇异，而

    \[
    X^{-1}(A+E-\mu I)X=(D-\mu I)\bigl(I+(D-\mu I)^{-1}X^{-1}EX\bigr).
    \]

    因为 $D-\mu I$ 可逆，所以 $-1$ 是 $(D-\mu I)^{-1}X^{-1}EX$ 的特征值。又因为 $(D-\mu I)^{-1}$ 是对角矩阵，其诱导范数等于对角元绝对值的最大值，即 $1/\delta$。故

    \[
    1\le\|(D-\mu I)^{-1}X^{-1}EX\|_p\le\frac{\kappa_p(X)\|E\|_p}{\delta}.
    \]

这给出每个扰动后特征值到原谱的距离界，不声称两个谱之间存在逐个匹配。若 $A$ 正规，可取酉矩阵 $X$，此时 $\kappa_2(X)=1$。

### 1.2 基于 Schur 分解的扰动界

!!! success "定理 5.2.3（Schur 扰动界）"

    设 $Q^HAQ=D+N$ 是 Schur 分解，$D$ 为对角矩阵，$N$ 为严格上三角矩阵。令 $|N|=(|n_{ij}|)$ 为逐元素取绝对值所得的矩阵，并取使 $|N|^p=0$ 的最小正整数 $p$（必有 $p\le n$）。则任意 $\mu\in\lambda(A+E)$ 满足

    \[
    \min_{\lambda\in\lambda(A)}|\lambda-\mu|\le\max\{\theta,\theta^{1/p}\},
    \qquad \theta=\|E\|_2\sum_{j=0}^{p-1}\|N\|_2^j.
    \]

??? proof "证明（点击展开）"

    若 $\mu\in\lambda(A)$，结论显然。否则令 $\delta=\min_{\lambda\in\lambda(A)}|\lambda-\mu|$，并写 $M=\mu I-D$。由 $\mu I-A-E$ 奇异以及酉不变性，

    \[
    1\le\|(\mu I-A)^{-1}E\|_2
    \le\|(\mu I-A)^{-1}\|_2\|E\|_2
    =\|(M-N)^{-1}\|_2\|E\|_2.
    \]

    因为 $M^{-1}$ 是对角矩阵，逐元素有 $|M^{-1}N|\le\delta^{-1}|N|$。由 $|N|^p=0$ 得 $|(M^{-1}N)^p|\le\delta^{-p}|N|^p=0$。再利用有限几何级数及 $\|M^{-1}\|_2=1/\delta$，有

    \[
    (M-N)^{-1}=(I-M^{-1}N)^{-1}M^{-1}
    =\sum_{j=0}^{p-1}(M^{-1}N)^jM^{-1}.
    \]

    \[
    1\le\|E\|_2\sum_{j=0}^{p-1}\frac{\|N\|_2^j}{\delta^{j+1}}
    \le
    \begin{cases}
    \theta/\delta,&\delta\ge1,\\
    \theta/\delta^p,&0<\delta\le1.
    \end{cases}
    \]

    两种情形合起来即得所需的界。

!!! note "为什么不能只用原矩阵的幂零指数？"

    这里需要的是 $|N|^p=0$，而不只是 $N^p=0$。后者可能来自乘积项之间的抵消，而左乘对角矩阵会改变这种抵消。由于 $|N|$ 仍严格上三角，取 $p=n$ 总是安全的。如果 $N=0$，则 $p=1$，界简化为 $\|E\|_2$。

---

## 2. 幂迭代（5.3.1）

### 2.1 幂法

设 $A$ 可对角化，$X=[x_1,\ldots,x_n]$ 的列为右特征向量，且

\[
X^{-1}AX=\operatorname{diag}(\lambda_1,\ldots,\lambda_n),
\qquad |\lambda_1|>|\lambda_2|\ge\cdots\ge|\lambda_n|,
\qquad \rho(A)=|\lambda_1|.
\]

从单位向量 $q^{(0)}$ 出发，对 $k=1,2,\ldots$，计算

\[
z^{(k)}=Aq^{(k-1)},\qquad
q^{(k)}=\frac{z^{(k)}}{\|z^{(k)}\|_2},\qquad
\lambda^{(k)}=(q^{(k)})^H A q^{(k)}.
\]

这里 $\lambda^{(k)}$ 是 Rayleigh 商。若 $q^{(0)}=\sum_{i=1}^n a_i x_i$ 且 $a_1\ne0$，则

\[
q^{(k)}=\frac{A^kq^{(0)}}{\|A^kq^{(0)}\|_2}
=\frac{a_1\lambda_1^k}{\|A^kq^{(0)}\|_2}
\left(x_1+\sum_{i=2}^n\frac{a_i}{a_1}
\left(\frac{\lambda_i}{\lambda_1}\right)^k x_i\right).
\]

括号内的误差按 $|\lambda_2/\lambda_1|^k$ 衰减。因此 $q^{(k)}$ 的方向趋于 $\operatorname{span}\{x_1\}$，且 $\lambda^{(k)}\to\lambda_1$。在复数域，单位迭代向量本身可能带有随步数变化的相位；在实数情形也可能交替变号。

### 2.2 反幂法

设 $A$ 可逆，且绝对值最小的特征值满足 $|\lambda_{n-1}|>|\lambda_n|>0$。将幂法用于 $A^{-1}$，但每步只解线性方程，不显式形成逆矩阵：

\[
Az^{(k)}=q^{(k-1)},\qquad
q^{(k)}=\frac{z^{(k)}}{\|z^{(k)}\|_2},\qquad
\lambda^{(k)}=(q^{(k)})^HAq^{(k)}.
\]

若起始向量在 $x_n$ 方向的特征向量展开系数非零，则迭代趋向该特征方向；误差因子是 $|\lambda_n/\lambda_{n-1}|$，而 Rayleigh 商趋于 $A$ 的特征值 $\lambda_n$。

### 2.3 带位移的反幂法

要找靠近给定位移 $\mu\in\mathbb C$ 的特征值，在 $\mu\notin\lambda(A)$ 时对 $A-\mu I$ 做反幂迭代：

\[
(A-\mu I)z^{(k)}=q^{(k-1)},\qquad
q^{(k)}=\frac{z^{(k)}}{\|z^{(k)}\|_2}.
\]

因为 $(A-\mu I)^{-1}$ 的特征值是 $(\lambda_i-\mu)^{-1}$，它的最大模特征值对应于离 $\mu$ 最近的原特征值。若最近者 $\lambda_j$ 唯一且初值含有相应分量，则迭代逼近 $x_j$ 的方向，并可用 $(q^{(k)})^HAq^{(k)}$ 估计 $\lambda_j$。若最近的两个距离相同，或者位移恰好等于特征值，上述单方向收敛论证不适用。

---

## 3. 正交投影与子空间距离（回顾 2.5.1）

### 3.1 正交投影的定义、唯一性与构造

设 $S\subseteq\mathbb C^n$ 是子空间。若 $\operatorname{Ran}(P)=S$、$P^2=P$、$P^H=P$，则 $P$ 是到 $S$ 的**正交投影**。对任意 $x$，有 $Px\in S$，而 $(I-P)x\in S^\perp$：因为 $P(I-P)x=0$，它与每个形如 $Py$ 的向量都正交。

若 $P_1,P_2$ 都是到 $S$ 的正交投影，则两种正交分解给出 $(P_1-P_2)x$ 同时属于 $S$ 和 $S^\perp$，所以投影唯一。等价地，也可以用正交性直接计算：

\[
\|(P_1-P_2)x\|_2^2
=(P_1x)^H(I-P_2)x+(P_2x)^H(I-P_1)x=0.
\]

若 $S=\operatorname{Ran}(B)$，且 $r=\operatorname{rank}(B)$，可从完整 SVD $B=U\Sigma V^H$ 中取 $U$ 的前 $r$ 列为 $U_r$。因为 $U_r^HU_r=I$ 且 $B=U_rU_r^HB$，所以

\[
P=U_rU_r^H,\qquad P^H=P,\qquad P^2=P,\qquad\operatorname{Ran}(P)=S.
\]

### 3.2 等维子空间的距离

设 $S_1,S_2$ 是两个同为 $r$ 维的子空间，$P_1,P_2$ 是对应的正交投影，定义

\[
\operatorname{dist}(S_1,S_2)=\|P_1-P_2\|_2.
\]

!!! success "定理 2.5.1（子空间距离的计算）"

    设 $1\le r<n$，$W=[W_1\ W_2]$ 和 $Z=[Z_1\ Z_2]$ 均为酉矩阵，且 $S_1=\operatorname{Ran}(W_1)$、$S_2=\operatorname{Ran}(Z_1)$。则

    \[
    \operatorname{dist}(S_1,S_2)
    =\|W_1^HZ_2\|_2=\|Z_1^HW_2\|_2
    =\sqrt{1-\sigma_{\min}(W_1^HZ_1)^2}.
    \]

??? proof "证明（点击展开）"

    令 $G=W^HZ=(G_{ij})$，按前 $r$ 列和后 $n-r$ 列分块。由 $P_1=W_1W_1^H$、$P_2=Z_1Z_1^H$，得到

    \[
    W^H(P_1-P_2)Z=\begin{pmatrix}0&G_{12}\\-G_{21}&0\end{pmatrix}.
    \]

    右侧的谱范数是 $\max\{\|G_{12}\|_2,\|G_{21}\|_2\}$。对任意单位向量 $x\in\mathbb C^r$，$G$ 的酉性给出 $\|G_{11}x\|_2^2+\|G_{21}x\|_2^2=1$。对 $x$ 取极值，得到 $\|G_{21}\|_2^2=1-\sigma_{\min}(G_{11})^2$。再对 $G^H$ 使用同一论证，因 $G_{11}$ 与 $G_{11}^H$ 的奇异值相同，得到 $\|G_{12}\|_2=\|G_{21}\|_2$。

因此距离总在 $[0,1]$ 内，且距离为零当且仅当 $S_1=S_2$。距离为 $1$ 当且仅当 $W_1^HZ_1$ 奇异，也等价于 $S_2\cap S_1^\perp\ne\{0\}$，或 $S_1\cap S_2^\perp\ne\{0\}$。这只要求存在一个正交方向，并不要求两个子空间整体正交。

**例。** 取 $S_1=\operatorname{span}\{(0,1)^{\mathsf T}\}$、$S_2=\operatorname{span}\{(1,1)^{\mathsf T}/\sqrt2\}$，则

\[
\operatorname{dist}(S_1,S_2)
=\left|(0,1)\frac{(1,-1)^{\mathsf T}}{\sqrt2}\right|
=\frac{\sqrt2}{2}=\cos(\pi/4).
\]

---

## 4. 正交迭代（5.3.2）

### 4.1 算法与主不变子空间

给定 $A\in\mathbb C^{n\times n}$，选取列正交归一的 $Q_0\in\mathbb C^{n\times r}$，其中 $1\le r\le n$。对 $k=1,2,\ldots$ 作薄 QR 分解，并计算投影后的谱：

\[
Z_k=AQ_{k-1},\qquad Z_k=Q_kR_k,\qquad
\{\lambda_1^{(k)},\ldots,\lambda_r^{(k)}\}=\lambda(Q_k^HAQ_k).
\]

这里 $R_k\in\mathbb C^{r\times r}$，投影矩阵 $Q_k^HAQ_k$ 的特征值称为 Ritz 值。当 $r=1$ 时，算法化为幂法；当每一步的 $Z_k$ 都满列秩时，$R_k$ 可逆，于是 $\operatorname{Ran}(Q_k)=\operatorname{Ran}(A^kQ_0)$。QR 分解在推进整个子空间的同时重新正交化，避免各列在数值上都塌缩到同一个方向。

按特征值模长递减的顺序作 Schur 分解。若 $1\le r<n$ 且 $|\lambda_r|>|\lambda_{r+1}|$，写 $Q=[Q_\alpha\ Q_\beta]$，其中 $Q_\alpha$ 有 $r$ 列：

\[
Q^HAQ=T=D+N=\begin{pmatrix}T_{11}&T_{12}\\0&T_{22}\end{pmatrix},\qquad
D_r(A)=\operatorname{Ran}(Q_\alpha),\qquad d_k=\operatorname{dist}(D_r(A),\operatorname{Ran}(Q_k)).
\]

$D_r(A)$ 称为 **$r$ 维主不变子空间**。由子空间距离公式，$d_0<1$ 等价于 $\operatorname{Ran}(Q_0)\cap D_r(A)^\perp=\{0\}$，也等价于 $Q_\alpha^HQ_0$ 可逆。

### 4.2 收敛条件与速率

!!! success "定理 5.3.1（正交迭代的收敛，补充初始条件）"

    沿用前述模长间隙。设 $S_{\mathrm{sub}}$ 是与较小模长特征值对应的不变直和补空间，即由这些特征值的广义特征子空间合成。假设 $\operatorname{Ran}(Q_0)\cap S_{\mathrm{sub}}=\{0\}$。则 $d_k\to0$，并且

    \[
    \limsup_{k\to\infty} d_k^{1/k}\le\frac{|\lambda_{r+1}|}{|\lambda_r|}.
    \]

    特别地，记 $a=|\lambda_r|$、$b=|\lambda_{r+1}|$、$\varepsilon_\eta=\|N\|_2/(1+\eta)$，其中 $\eta>0$ 且 $\varepsilon_\eta<a$。存在与 $k$ 无关的常数 $C$，使得

    \[
    d_k\le C\left(\frac{b+\varepsilon_\eta}{a-\varepsilon_\eta}\right)^k.
    \]

    第二式是原笔记给出的形式。取 $\eta$ 足够大可使括号内的比值小于 $1$，且该比值随 $\eta\to\infty$ 趋于 $b/a$；这不意味着常数 $C$ 与 $\eta$ 无关。若 $A$ 正规，可取 $N=0$，初值条件也简化为 $d_0<1$。

??? proof "证明（点击展开）"

    由于两个对角块的谱不交，利用上一节的分块对角分解，可取 $X=[Q_\alpha\ X_\beta]$ 使 $AX=X\operatorname{diag}(T_{11},T_{22})$，其中 $\operatorname{Ran}(X_\beta)=S_{\mathrm{sub}}$。写 $X^{-1}Q_0=\binom{C_0}{B_0}$。初值条件等价于 $C_0$ 可逆，而模长间隙保证 $T_{11}$ 可逆。于是

    \[
    A^kQ_0=(Q_\alpha+X_\beta F_k)\,T_{11}^k C_0,\qquad
    F_k=T_{22}^k B_0 C_0^{-1}T_{11}^{-k}.
    \]

    因此 $A^kQ_0$ 始终满列秩。由 $\rho(T_{22})=b$ 和 $\rho(T_{11}^{-1})=1/a$，对略大于 $b/a$ 的任意比值 $\gamma$，矩阵幂的谱半径公式给出 $\|F_k\|_2\le C_\gamma\gamma^k$。取 $\gamma<1$ 得 $F_k\to0$。再令 $V_k=Q_\alpha+X_\beta F_k$、$P=Q_\alpha Q_\alpha^H$；对充分大的 $k$，$\sigma_{\min}(V_k)\ge 1/2$。对 $V_k$ 的列空间取正交基并使用子空间距离公式，即有

    \[
    d_k\le\frac{\|(I-P)V_k\|_2}{\sigma_{\min}(V_k)}
    \le 2\|(I-P)X_\beta\|_2\|F_k\|_2.
    \]

    让 $\gamma$ 从上方趋于 $b/a$，即得根式速率界。若 $\varepsilon_\eta>0$，第二个界的比值严格大于 $b/a$，可选 $\gamma$ 介于两者之间；若 $\varepsilon_\eta=0$，则 $N=0$，此时直接对对角块取幂便得 $b/a$ 的因子。

!!! note "为什么非正规情形不能只检查初始距离？"

    手写笔记以 $d_0<1$ 表述初值条件。对正规矩阵，$S_{\mathrm{sub}}=D_r(A)^\perp$，两种条件等价；对一般非正规矩阵则不同。例如取

    \[
    A=\begin{pmatrix}2&1\\0&1\end{pmatrix},\qquad
    q_0=\frac{1}{\sqrt2}\binom{-1}{1}.
    \]

    虽然 $d_0=1/\sqrt2<1$，但 $Aq_0=q_0$，迭代停在较小特征值 $1$ 的方向，不会趋向特征值 $2$ 的方向。

---

## 5. QR 迭代（5.3.3）

### 5.1 从全维正交迭代导出 QR 迭代

取 $r=n$，则正交迭代中的 $Q_k$ 为方形酉矩阵。定义 $T_k=Q_k^HAQ_k$；由 $AQ_{k-1}=Q_kR_k$，令一步酉变换为 $U_k=Q_{k-1}^HQ_k$，于是

\[
T_{k-1}=Q_{k-1}^HAQ_{k-1}=U_kR_k,\qquad
T_k=U_k^HT_{k-1}U_k=R_kU_k.
\]

因此无需显式计算累计的 $Q_k$ 就可以更新 $T_k$。

!!! note "算法（无位移 QR 迭代）"

    选取酉矩阵 $Q_0$，通常取 $Q_0=I$。令 $T_0=Q_0^HAQ_0$。对 $k=1,2,\ldots$，先对 $T_{k-1}$ 作 QR 分解，再以相反次序相乘：

    \[
    T_{k-1}=U_kR_k,\qquad T_k=R_kU_k,
    \qquad Q_k=Q_0U_1\cdots U_k.
    \]

这里 $U_k$ 是一步 QR 分解的酉因子，$Q_k$ 是累计酉矩阵。每步的 $T_k$ 都与 $A$ 酉相似，故保持全部特征值。讲义中全矩阵的直接实现，每轮 QR 分解以及全矩阵相乘通常都需要 $O(n^3)$ 运算。

### 5.2 与 Schur 形式的关系

若 $A$ 可逆，则在全维正交迭代中，$Q_k$ 的前 $r$ 列所张成的空间，正是从 $Q_0$ 的前 $r$ 列出发所得到的 $r$ 维正交迭代空间。这是因为 $R_k$ 上三角，前 $r$ 列只涉及前 $r$ 个新基向量。记 $P_{k,r}$ 为到该空间的正交投影。

若每个相邻模长之间都有严格间隙，且每个初始列空间都满足上一节的收敛条件，则 $P_{k,r}$ 趋于 $D_r(A)$ 的正交投影。由 $D_r(A)$ 的不变性，

\[
\|T_k(r+1:n,1:r)\|_2=\|(I-P_{k,r})AP_{k,r}\|_2\longrightarrow0.
\]

因此 $T_k$ 的严格下三角部分趋于零，其对角元依模长顺序趋于各特征值。一种看法是：前 $r$ 个对角元之和等于 $\operatorname{tr}(AP_{k,r})$，其极限是 $A$ 限制到 $D_r(A)$ 的迹；相邻两项部分和相减，即得到第 $r$ 个对角元的极限。若 $Q_k$ 也收敛到 $Q_\infty$，则 $Q_\infty^HAQ_\infty$ 就是对应的 Schur 形式。子空间收敛本身不保证基向量的相位不变，也不保证整个 $T_k$ 逐项收敛。

---

## 6. 课后作业

原笔记所列题号：**P7.2.4、P7.2.8、P7.3.1**。

