# 第十四节：正交迭代、对称 QR 迭代与奇异值分解

本节把第十三节的幂法从一个向量推广到一个子空间，再通过满维正交迭代理解 QR 迭代。最后将奇异值问题转化为对称特征值问题，并推导奇异值的扰动界、交错定理和极小极大公式。

---

## 1. 对称矩阵的正交迭代（6.2.4）

给定实对称矩阵 $A\in\mathbb R^{n\times n}$ 和列正交归一的 $Q_0\in\mathbb R^{n\times r}$。每步先乘以 $A$，再作薄 QR 分解：

\[
Z_k=AQ_{k-1},\qquad Z_k=Q_kR_k,\qquad k=1,2,\ldots.
\]

设 $1\le r<n$，将特征值按模长由大到小排列，取正交特征基 $Q=[Q_\alpha\ Q_\beta]$，其中 $Q_\alpha$ 含前 $r$ 列。

\[
Q^{\mathsf T}AQ=D=\operatorname{diag}(D_1,D_2),\qquad
D_1=\operatorname{diag}(\lambda_1,\ldots,\lambda_r),\qquad
D_2=\operatorname{diag}(\lambda_{r+1},\ldots,\lambda_n),\qquad
|\lambda_1|\ge\cdots\ge|\lambda_n|.
\]

当 $|\lambda_r|>|\lambda_{r+1}|$ 时，$\mathcal D_r(A)=\operatorname{Ran}(Q_\alpha)$ 是 $r$ 维主不变子空间。对同维子空间 $\mathcal S,\mathcal T$，用 $\operatorname{dist}(\mathcal S,\mathcal T)=\|P_{\mathcal S}-P_{\mathcal T}\|_2$ 表示正交投影之差的谱范数。

!!! success "定理（正交迭代的收敛界）"

    假设存在上述模长间隙，记 $d_k=\operatorname{dist}(\mathcal D_r(A),\operatorname{Ran}(Q_k))$。若 $d_0<1$，则所有薄 QR 分解均有满列秩，并且对 $k\ge1$，

    \[
    d_k\le
    \left|\frac{\lambda_{r+1}}{\lambda_r}\right|^k
    \frac{d_0}{\sqrt{1-d_0^2}}.
    \]

??? proof "证明（点击展开）"

    令 $C_k=R_kR_{k-1}\cdots R_1$。把迭代关系连乘，再投影到两组特征向量上。记 $V_k=Q_\alpha^{\mathsf T}Q_k$、$W_k=Q_\beta^{\mathsf T}Q_k$，则

    \[
    Q_kC_k=A^kQ_0,\qquad V_kC_k=D_1^kV_0,\qquad W_kC_k=D_2^kW_0.
    \]

    由等维子空间的距离公式，$d_k=\|W_k\|_2$。由于 $Q^{\mathsf T}Q_k$ 列正交归一，$V_k^{\mathsf T}V_k+W_k^{\mathsf T}W_k=I_r$，所以

    \[
    \sigma_{\min}(V_k)^2=1-\|W_k\|_2^2=1-d_k^2.
    \]

    因 $d_0<1$，$V_0$ 可逆；又因模长间隙，$D_1$ 可逆。于是 $A^kQ_0$ 的上方特征坐标块 $D_1^kV_0$ 可逆，故 $A^kQ_0$ 满列秩，使 $C_k$ 可逆。由第一组坐标关系得到 $C_k^{-1}=V_0^{-1}D_1^{-k}V_k$，代入第二组坐标关系：

    \[
    W_k=D_2^kW_0V_0^{-1}D_1^{-k}V_k.
    \]

    利用 $\|V_k\|_2\le1$、$\|W_0\|_2=d_0$、$\|V_0^{-1}\|_2=(1-d_0^2)^{-1/2}$，以及对角矩阵的谱范数，即得

    \[
    \|W_k\|_2\le
    |\lambda_{r+1}|^k d_0(1-d_0^2)^{-1/2}|\lambda_r|^{-k}.
    \]

**与幂法的对应。** 当 $r=1$ 时，设单位初值 $q^{(0)}=\sum_i a_iq_i$，它与主特征方向的无向夹角为 $\theta_0$。此时

\[
d_0=\|[q_2,\ldots,q_n]^{\mathsf T}q^{(0)}\|_2
=\left(\sum_{i=2}^n a_i^2\right)^{1/2}=\sin\theta_0,\qquad
\frac{d_0}{\sqrt{1-d_0^2}}=\tan\theta_0.
\]

因此 $d_0<1$ 就是初值在主特征方向上有非零分量，收敛界退化为第十三节的幂法方向误差界。

---

## 2. 从满维正交迭代到对称 QR 迭代

取 $r=n$，此时整个列空间一直是 $\mathbb R^n$，其子空间距离恒为零；这并不意味着矩阵已经对角化。为区分累计正交基 $Q_k$ 与每步的 QR 因子，令 $T_0=Q_0^{\mathsf T}AQ_0$、$U_k=Q_{k-1}^{\mathsf T}Q_k$。由 $AQ_{k-1}=Q_kR_k$ 得

\[
T_{k-1}=U_kR_k,\qquad
T_k=R_kU_k=U_k^{\mathsf T}T_{k-1}U_k=Q_k^{\mathsf T}AQ_k.
\]

这就是 QR 迭代：先分解 $T_{k-1}$，再反序相乘。若先用正交相似将 $A$ 化为上 Hessenberg 形，那么 $T_0$ 同时对称且上 Hessenberg，因而是三对角矩阵。Hessenberg QR 步保持上 Hessenberg 形，正交相似保持对称性，所以后续 $T_k$ 也都是三对角矩阵。

满维距离本身不提供收敛信息。要使用上一节的收敛界，应考察 $Q_k$ 的前 $j$ 列张成的子空间：由于 $R_k$ 上三角，这些列对应宽度为 $j$ 的正交迭代，因而可在相应谱间隙和初值条件下分析。

---

## 3. 用对称特征值问题计算 SVD（6.3）

设 $A\in\mathbb R^{m\times n}$，先考虑 $m\ge n$。目标是求实正交矩阵 $U,V$，使 $U^{\mathsf T}AV=\Sigma$，其中 $\Sigma$ 是带有降序非负对角元 $\sigma_1,\ldots,\sigma_n$ 的矩形对角矩阵。写 $U=[U_1\ U_2]$，其中 $U_1$ 含前 $n$ 列，并记 $\Sigma_n=\operatorname{diag}(\sigma_1,\ldots,\sigma_n)$。标准恒等式为

\[
\Sigma=\begin{pmatrix}\Sigma_n\\0\end{pmatrix},\qquad
V^{\mathsf T}(A^{\mathsf T}A)V=\Sigma_n^2,\qquad
U^{\mathsf T}(AA^{\mathsf T})U=\operatorname{diag}(\Sigma_n^2,0_{m-n}).
\]

右奇异向量对应 $A^{\mathsf T}A$，左奇异向量对应 $AA^{\mathsf T}$；两个矩阵的尺寸分别是 $n\times n$ 和 $m\times m$。两式可由 $AV=U_1\Sigma_n$ 及 $A^{\mathsf T}U_1=V\Sigma_n$ 直接得到。

### 3.1 对称增广矩阵

定义对称增广矩阵 $S(A)$，并由 $U,V$ 构造正交矩阵 $Q$：

\[
S(A)=\begin{pmatrix}0&A^{\mathsf T}\\A&0\end{pmatrix}
\in\mathbb R^{(m+n)\times(m+n)},\qquad
Q=\frac{1}{\sqrt2}
\begin{pmatrix}
 V&V&0\\
 U_1&-U_1&\sqrt2\,U_2
\end{pmatrix}.
\]

对每个配对的左右奇异向量 $u_i,v_i$，有 $Av_i=\sigma_i u_i$、$A^{\mathsf T}u_i=\sigma_i v_i$。因此 $(v_i,u_i)/\sqrt2$ 和 $(v_i,-u_i)/\sqrt2$ 分别是对应 $\sigma_i$ 和 $-\sigma_i$ 的特征向量；另外，$A^{\mathsf T}U_2=0$ 给出剩余零特征向量。

\[
Q^{\mathsf T}S(A)Q=\operatorname{diag}(\Sigma_n,-\Sigma_n,0_{m-n}).
\]

这个表示包括秩亏的情况：零奇异值在两组配对项中均贡献零。若 $m<n$，可先对 $A^{\mathsf T}$ 使用同样的分解再交换左右；设 $p=\min(m,n)$，增广谱由 $p$ 对 $\pm\sigma_i(A)$ 和另外 $|m-n|$ 个零组成。

### 3.2 从一个 Gram 矩阵恢复另一侧

例如先对 $A^{\mathsf T}A$ 做正交谱分解，获得 $v_i$ 和 $\sigma_i^2$，再取非负平方根。由 $AV=U_1\Sigma_n$，对 $\sigma_i>0$ 可用

\[
u_i=\frac{Av_i}{\sigma_i}.
\]

这些 $u_i$ 正交归一，因为 $(Av_i)^{\mathsf T}(Av_j)=\sigma_j^2v_i^{\mathsf T}v_j$。对 $\sigma_i=0$ 不作除法；把已求出的左奇异向量用 $\ker(A^{\mathsf T})$ 的正交规范基补齐即可。此处给出的是精确算术下的构造；显式形成 Gram 矩阵会把非零奇异值平方，可能损失小奇异值的相对精度。

---

## 4. 奇异值扰动与列增广交错

!!! success "推论（奇异值的谱范数扰动界）"

    对同尺寸矩阵 $A,E$，奇异值按降序排列。对 $1\le k\le\min(m,n)$，

    \[
    |\sigma_k(A+E)-\sigma_k(A)|\le\sigma_1(E)=\|E\|_2.
    \]

??? proof "证明（点击展开）"

    由上节的增广谱结论，$S(A)$ 的前 $\min(m,n)$ 个降序特征值恰好是 $A$ 的奇异值，包括可能的零值。又有 $S(A+E)=S(A)+S(E)$ 以及 $\|S(E)\|_2=\|E\|_2$。对这两个对称矩阵用 Weyl 扰动界即可。

!!! success "推论（增添一列时的交错）"

    写 $A_r=[a_1,\ldots,a_r]=A(:,1:r)$。把奇异值列表补零到列数长度（若列数超过行数），则对 $r\ge2$，

    \[
    \sigma_1(A_r)\ge\sigma_1(A_{r-1})\ge\sigma_2(A_r)
    \ge\cdots\ge\sigma_{r-1}(A_{r-1})\ge\sigma_r(A_r).
    \]

??? proof "证明（点击展开）"

    $A_{r-1}^{\mathsf T}A_{r-1}$ 是 $A_r^{\mathsf T}A_r$ 的首部主子矩阵。用对称矩阵的 Cauchy 交错定理，再对非负特征值取平方根。

---

## 5. 奇异值的极小极大刻画

!!! success "定理（奇异值的极小极大公式）"

    设 $A\in\mathbb R^{m\times n}$、$1\le k\le\min(m,n)$，且 $L$ 遍历 $\mathbb R^n$ 的线性子空间，则

    \[
    \sigma_k(A)=
    \max_{\dim L=k}\ \min_{0\ne x\in L}\frac{\|Ax\|_2}{\|x\|_2}
    =
    \min_{\dim L=n-k+1}\ \max_{0\ne x\in L}\frac{\|Ax\|_2}{\|x\|_2}.
    \]

    也可把后一式写成双线性形式：

    \[
    \sigma_k(A)=
    \min_{\dim L=n-k+1}\ \max_{\substack{0\ne x\in L\\0\ne y\in\mathbb R^m}}
    \frac{y^{\mathsf T}Ax}{\|x\|_2\|y\|_2}.
    \]

??? proof "证明（点击展开）"

    利用 $\sigma_k(A)^2=\lambda_k(A^{\mathsf T}A)$，对 $A^{\mathsf T}A$ 应用 Courant–Fischer 的两种形式。其 Rayleigh 商为

    \[
    \frac{x^{\mathsf T}A^{\mathsf T}Ax}{x^{\mathsf T}x}
    =\frac{\|Ax\|_2^2}{\|x\|_2^2}.
    \]

    在非负实数上开平方保序，得到范数商的两个公式。对于双线性形式，固定 $x$ 后由 Cauchy–Schwarz 不等式得

    \[
    \max_{0\ne y\in\mathbb R^m}\frac{y^{\mathsf T}Ax}{\|y\|_2}=\|Ax\|_2.
    \]

    若 $Ax\ne0$，最大值在 $y=Ax$ 处达到；若 $Ax=0$，任意非零 $y$ 都给出零。代回范数商的对偶公式即得结论。
