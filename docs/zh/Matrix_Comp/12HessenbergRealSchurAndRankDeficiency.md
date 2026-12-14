# 第十二节：Hessenberg 形、实 Schur 分解与秩亏问题

上一节从正交迭代导出了 QR 迭代。本节先讨论如何通过正交相似变换降低每步 QR 的开销，再利用 Hessenberg 结构研究隐式 Q 定理和 Krylov 子空间，最后用随机秩一更新求一维零空间。

---

## 1. QR 迭代与实 Schur 分解（5.4、5.4.1）

先取正交矩阵 $U_0$，将 $A$ 化为上 Hessenberg 矩阵 $H_0=U_0^{\mathsf T}AU_0$。随后每步对当前矩阵作 QR 分解，并以相反次序将两个因子相乘：

\[
H_{k-1}=U_kR_k,\qquad H_k=R_kU_k=U_k^{\mathsf T}H_{k-1}U_k,
\qquad k=1,2,\ldots.
\]

每一步都是实正交相似变换，保持特征值。实矩阵有可能出现非实共轭特征值，因此在实数域中不能总把它化成上三角形；实 Schur 形允许对角线上出现二阶块。

!!! success "定理（实 Schur 分解）"

    对每个 $A\in\mathbb R^{n\times n}$，存在实正交矩阵 $Q$，使得

    \[
    Q^{\mathsf T}AQ=
    \begin{pmatrix}
    R_{11}&R_{12}&\cdots&R_{1s}\\
    0&R_{22}&\cdots&R_{2s}\\
    \vdots&\ddots&\ddots&\vdots\\
    0&\cdots&0&R_{ss}
    \end{pmatrix}.
    \]

    每个对角块 $R_{ii}$ 要么是代表实特征值的一阶块，要么是特征值为一对非实共轭数的二阶实块。

??? proof "证明（点击展开）"

    对矩阵阶数归纳。若全部特征值为实数，可依次取实特征向量、补成实正交基，并对右下块重复，得到实上三角形式。

    若存在 $\lambda=\gamma+\mathrm i\mu$（$\mu\ne0$），取其特征向量 $y+\mathrm i z$，其中 $y,z$ 为实向量。取实部与虚部得

    \[
    Ay=\gamma y-\mu z,\qquad Az=\mu y+\gamma z,\qquad
    A[y\ z]=[y\ z]\begin{pmatrix}\gamma&\mu\\-\mu&\gamma\end{pmatrix}.
    \]

    $y,z$ 线性无关：否则该非实特征对会给出一个非零实特征向量，矛盾。因此它们张成二维实不变子空间。取其正交规范基并补成正交矩阵 $U$，得到

    \[
    U^{\mathsf T}AU=\begin{pmatrix}B&C\\0&D\end{pmatrix},
    \qquad \lambda(B)=\{\lambda,\overline{\lambda}\},\qquad
    D\in\mathbb R^{(n-2)\times(n-2)}.
    \]

    这里 $B$ 是该二维限制在新基下的矩阵。对右下块 $D$ 用归纳假设即可。

---

## 2. Hessenberg 矩阵上的 QR 步（5.4.2）

矩阵 $H=(h_{ij})$ 称为**上 Hessenberg 矩阵**，若 $h_{ij}=0$ 对 $i>j+1$ 成立。与上三角矩阵相比，它在主对角线下方只多保留一条可能非零的次对角线。四阶情形的结构如下：

\[
H=\begin{pmatrix}
*&*&*&*\\
*&*&*&*\\
0&*&*&*\\
0&0&*&*
\end{pmatrix}.
\]

### 2.1 用 Givens 旋转做 QR 分解

Givens 矩阵 $G(i,j,\theta)$ 除第 $i,j$ 个坐标上的二阶块外与单位阵相同。令 $c=\cos\theta$、$s=\sin\theta$，被选坐标在 $G^{\mathsf T}x$ 中变为

\[
\begin{pmatrix}c&-s\\s&c\end{pmatrix}
\binom{x_i}{x_j}
=\binom{cx_i-sx_j}{sx_i+cx_j}.
\]

若 $\rho=\sqrt{x_i^2+x_j^2}>0$，取 $c=x_i/\rho$、$s=-x_j/\rho$ 即消去第二个分量；若两分量都为零，则取恒等旋转。

从第一列开始，依次左乘 $G_1^{\mathsf T},\ldots,G_{n-1}^{\mathsf T}$，其中 $G_i$ 作用于相邻坐标 $i,i+1$，以消去当前的 $(i+1,i)$ 元素。四阶时只需旋转行对 $(1,2),(2,3),(3,4)$。每次两行在已消元的左侧列都为零，不会破坏先前的消元。

\[
R=G_{n-1}^{\mathsf T}\cdots G_1^{\mathsf T}H,\qquad U=G_1\cdots G_{n-1},
\qquad H=UR.
\]

### 2.2 反序相乘保持 Hessenberg 结构

从 $R$ 出发，依次右乘 $G_1,\ldots,G_{n-1}$。第 $i$ 次只混合第 $i,i+1$ 列，可能在第 $i$ 列新增 $(i+1,i)$ 元素，但不会在其下方产生非零元：在这一步开始前，第 $i+1$ 列尚未被先前的旋转修改，仍在第 $i+1$ 行以下全为零。归纳得到 $RU$ 仍为上 Hessenberg 矩阵。

每侧至多施加 $n-1$ 个旋转，每次更新两行或两列，所需工作量至多为 $O(n)$。因此，**一次上 Hessenberg 矩阵的 QR 步只需 $O(n^2)$ 运算**；这里将旋转直接施加到矩阵上，不显式进行稠密矩阵乘法。

---

## 3. Householder Hessenberg 化（5.4.3）

对稠密实矩阵 $A$，用 Householder 反射同时从左、右施加相似变换。设当前矩阵为 $A^{(j-1)}$。第 $j$ 步选反射 $\widehat P_j$，把第 $j$ 列的尾部 $A^{(j-1)}(j+1:n,j)$ 映成 $\gamma_j e_1$，并嵌入全矩阵：

\[
P_j=\operatorname{diag}(I_j,\widehat P_j),\qquad
A^{(j)}=P_j^{\mathsf T}A^{(j-1)}P_j,\qquad j=1,\ldots,n-2.
\]

右乘 $P_j$ 保持前 $j$ 列；左乘只混合第 $j+1$ 行及以下的行。因此左边的反射把第 $j$ 列化到目标形状，两侧的更新都不会破坏前 $j-1$ 列已有的结构零。

**四阶例。** 先按 $1+3$ 分块。令 $B_{21}$ 为第一列的下三项，取 $\widehat P_1B_{21}=(\gamma_1,0,0)^{\mathsf T}$。再对更新后第二列的下两项作反射，使 $\widehat P_2(x_1,x_2)^{\mathsf T}=(\gamma_2,0)^{\mathsf T}$。两次完整相似变换的非零位置如下：

\[
A\ \longmapsto\
\begin{pmatrix}*&*&*&*\\ *&*&*&*\\ 0&*&*&*\\ 0&*&*&*\end{pmatrix}
\ \longmapsto\
\begin{pmatrix}*&*&*&*\\ *&*&*&*\\ 0&*&*&*\\ 0&0&*&*\end{pmatrix}.
\]

令 $U_0=P_1P_2\cdots P_{n-2}$，则 $H_0=U_0^{\mathsf T}AU_0$。利用反射的秩一形式更新，初始约化需要 $O(n^3)$ 运算；这一成本只支付一次，此后每轮 QR 步是 $O(n^2)$。

---

## 4. Hessenberg 矩阵的性质（5.4.4）

### 4.1 隐式 Q 定理

!!! success "定理 5.4.2（隐式 Q 定理）"

    设实正交矩阵 $Q=[q_1,\ldots,q_n]$、$V=[v_1,\ldots,v_n]$ 满足 $H=Q^{\mathsf T}AQ$ 与 $G=V^{\mathsf T}AV$ 都是上 Hessenberg 矩阵。令 $k$ 是使 $h_{k+1,k}=0$ 的最小下标，若无此下标则令 $k=n$。若 $q_1=v_1$，则

    \[
    q_i=\pm v_i,\qquad |h_{i,i-1}|=|g_{i,i-1}|,\qquad i=2,\ldots,k.
    \]

    若 $k<n$，则也有 $g_{k+1,k}=0$。特别地，若整条次对角线都非零，则由第一列决定整个正交基，至多差各列的符号。

??? proof "证明（点击展开）"

    令 $W=V^{\mathsf T}Q=[w_1,\ldots,w_n]$，则 $W$ 正交、$w_1=e_1$，且 $GW=WH$。第 $i-1$ 列给出

    \[
    h_{i,i-1}w_i=Gw_{i-1}-\sum_{j=1}^{i-1}h_{j,i-1}w_j.
    \]

    对 $2\le i\le k$，假设 $w_j=\pm e_j$ 对 $j<i$ 成立。因为 $G$ 为上 Hessenberg，右侧落在 $\operatorname{span}\{e_1,\ldots,e_i\}$。又因为 $h_{i,i-1}\ne0$，$w_i$ 也在该子空间中。$w_i$ 是单位向量且与 $w_1,\ldots,w_{i-1}$ 正交，所以 $w_i=\pm e_i$。因此 $q_i=\pm v_i$，并有

    \[
    |h_{i,i-1}|=|q_i^{\mathsf T}Aq_{i-1}|
    =|v_i^{\mathsf T}Av_{i-1}|=|g_{i,i-1}|.
    \]

    若 $k<n$，则 $GW=WH$ 的第 $k$ 列右侧只用到 $w_1,\ldots,w_k$，因 $h_{k+1,k}=0$。取第 $k+1$ 个分量，得到 $0=e_{k+1}^{\mathsf T}Gw_k=\pm g_{k+1,k}$。

**为何不能略去非零条件？** 若 $A=I$，任意正交矩阵都把它变为同一个上 Hessenberg 矩阵 $I$。此时首个次对角元已经是零，固定第一列也不一定能确定后面的列。

### 4.2 不可约上 Hessenberg 矩阵的特征空间

!!! info "定义（不可约上 Hessenberg 矩阵）"

    若上 Hessenberg 矩阵 $H$ 的所有次对角元 $h_{i,i-1}$（$i=2,\ldots,n$）都非零，就称它为**不可约**（unreduced）。

!!! success "定理（几何重数）"

    对不可约上 Hessenberg 矩阵 $H$ 的任意特征值 $\lambda$，有 $\dim\ker(H-\lambda I)=1$。这不表示其代数重数一定为一。

??? proof "证明（点击展开）"

    由于 $\lambda$ 是特征值，$H-\lambda I$ 的秩至多为 $n-1$。而取其第 $2$ 至 $n$ 行、第一至第 $n-1$ 列得到的子矩阵是上三角的，其对角元为 $h_{21},h_{32},\ldots,h_{n,n-1}$，均非零。因此秩至少为 $n-1$，再用秩–零度定理即可。若 $\lambda$ 非实，在复数域上作同样的论证。

### 4.3 Krylov 矩阵与正交基

给定 $A\in\mathbb R^{n\times n}$、$v\in\mathbb R^n$，定义 $j$ 步 Krylov 矩阵和子空间：

\[
K_j(A,v)=[v,\ Av,\ A^2v,\ldots,A^{j-1}v],\qquad
\mathcal K_j(A,v)=\operatorname{span}\{v,Av,\ldots,A^{j-1}v\}.
\]

!!! success "定理（Hessenberg 基给出 Krylov 矩阵的 QR 分解）"

    设 $Q=[q_1,\ldots,q_n]$ 正交，且 $H=Q^{\mathsf T}AQ$ 是不可约上 Hessenberg 矩阵。则 $K_n(A,q_1)=QR$，其中 $R=K_n(H,e_1)$ 是非奇异的上三角矩阵。因而对每个 $j$，$Q$ 的前 $j$ 列是 $\mathcal K_j(A,q_1)$ 的正交规范基。

??? proof "证明（点击展开）"

    由 $Q^{\mathsf T}A^\ell Q=H^\ell$ 与 $q_1=Qe_1$，

    \[
    Q^{\mathsf T}K_n(A,q_1)=[e_1,\ He_1,\ldots,H^{n-1}e_1]=R.
    \]

    上 Hessenberg 结构保证 $H$ 作用在只可能前 $j$ 项非零的向量上，结果只可能前 $j+1$ 项非零。因此第 $j$ 列 $H^{j-1}e_1$ 在第 $j$ 行以下为零，且第 $j+1$ 列对角元满足 $r_{j+1,j+1}=h_{j+1,j}r_{jj}$。于是

    \[
    r_{11}=1,\qquad r_{jj}=\prod_{i=1}^{j-1}h_{i+1,i}\ne0,\qquad j=2,\ldots,n.
    \]

    所以 $R$ 上三角且非奇异。其每个首部主子块也非奇异，故前 $j$ 列的张成空间一致。

若首个零次对角元是 $h_{k+1,k}$，则前 $k$ 个基向量张成的不变子空间已不能再由乘 $A$ 扩展：$\mathcal K_k(A,q_1)=\operatorname{span}\{q_1,\ldots,q_k\}$，且 $\mathcal K_{k+1}(A,q_1)=\mathcal K_k(A,q_1)$。

---

## 5. 秩亏线性系统的随机方法（5.5）

设 $A=\widetilde A-\lambda I\in\mathbb R^{n\times n}$ 是秩为 $n-1$ 的奇异矩阵。求 $\ker(A)$ 等价于求 $\widetilde A$ 对应于 $\lambda$ 的特征向量。思路是用随机秩一更新构造一个非奇异系统，再取两个相容解之差。

!!! note "算法（随机秩一更新）"

    独立抽取服从绝对连续分布的向量 $x,p,q\in\mathbb R^n$，例如标准高斯向量。构造右端并求解更新后的系统：

    \[
    b=Ax,\qquad (A+pq^{\mathsf T})y=b,\qquad z=x-y.
    \]

    以概率一，更新矩阵非奇异且 $z\ne0$，所以 $\ker(A)=\operatorname{span}\{z\}$。需要单位向量时输出 $z/\|z\|_2$。

??? proof "证明（点击展开）"

    由于 $\operatorname{rank}(A)=n-1$，$\operatorname{Ran}(A)$ 是真子空间，而 $\ker(A)=\operatorname{span}\{u\}$，其中 $u\ne0$。绝对连续抽样以概率一给出 $p\notin\operatorname{Ran}(A)$ 和 $q^{\mathsf T}u\ne0$。

    **非奇异性。** 若 $(A+pq^{\mathsf T})w=0$，则

    \[
    Aw=-(q^{\mathsf T}w)p\in\operatorname{Ran}(A).
    \]

    因为 $p\notin\operatorname{Ran}(A)$，必有 $q^{\mathsf T}w=0$。于是 $Aw=0$，故 $w$ 是 $u$ 的倍数，再由 $q^{\mathsf T}u\ne0$ 得 $w=0$。由此 $A+pq^{\mathsf T}$ 非奇异。

    **零空间向量。** 更新后的方程给出

    \[
    A(x-y)=b-Ay=(q^{\mathsf T}y)p.
    \]

    由同样的列空间论证，$q^{\mathsf T}y=0$ 且 $Az=0$。固定非零的 $q$ 后，由 $x$ 的独立绝对连续性，以概率一有 $q^{\mathsf T}x\ne0$。故 $q^{\mathsf T}z=q^{\mathsf T}x\ne0$，即 $z$ 是非零零空间向量。实际上，

    \[
    z=\frac{q^{\mathsf T}x}{q^{\mathsf T}u}\,u.
    \]

**数值注意。** 这是精确算术下的概率一结论，并不保证更新后的线性系统总是良态。浮点计算中，可检查归一化后的零空间残差；若更新后的求解不可靠，应重新抽样或改用 SVD 等秩揭示方法。

---

## 6. 课后作业

原笔记所列题号：**7.4.4、7.4.5**。
