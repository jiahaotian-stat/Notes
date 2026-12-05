# 第七节：二维 Poisson 方程、正交变换与 QR 分解

本节先完成二维 Poisson 方程的快速求解，再进入课程的「正交化与最小二乘」单元（原笔记第 4 章），讨论 Householder 反射、Givens 旋转和 QR 分解。

---

## 1. 二维 Poisson 方程

在矩形 $\Omega=[\alpha_x,\beta_x]\times[\alpha_y,\beta_y]$ 上考虑 Dirichlet 问题。内部满足 Poisson 方程，边界值由 $g$ 给定。

\[
\Delta u=u_{xx}+u_{yy}=-f(x,y),\qquad u|_{\partial\Omega}=g(x,y).
\]

沿两个方向分别划分 $m_x,m_y$ 个区间，记内部节点数为 $n_1=m_x-1$、$n_2=m_y-1$。网格步长与节点为

\[
h_x=\frac{\beta_x-\alpha_x}{m_x},\qquad h_y=\frac{\beta_y-\alpha_y}{m_y},\qquad x_i=\alpha_x+ih_x,\quad y_j=\alpha_y+jh_y.
\]

记 $u_{ij}\approx u(x_i,y_j)$、$f_{ij}=f(x_i,y_j)$。内部节点的五点差分为

\[
\frac{u_{i-1,j}-2u_{ij}+u_{i+1,j}}{h_x^2}+\frac{u_{i,j-1}-2u_{ij}+u_{i,j+1}}{h_y^2}=-f_{ij}.
\]

将已知边界值移到右端并取负 Laplace 算子。设 $T_n^{(DD)}=\operatorname{tridiag}(-1,2,-1)$，即两端为 Dirichlet 条件时的一维差分矩阵（不含步长因子）。按列堆叠内部网格值，令 $U=(u_{ij})\in\mathbb R^{n_1\times n_2}$、$u=\operatorname{vec}(U)$，则

\[
Au=b,\qquad A=I_{n_2}\otimes A_1+A_2\otimes I_{n_1},\qquad A_1=h_x^{-2}T_{n_1}^{(DD)},\quad A_2=h_y^{-2}T_{n_2}^{(DD)}.
\]

右端 $b$ 由 $f_{ij}$ 加上相邻的边界值乘以相应的 $h_x^{-2}$ 或 $h_y^{-2}$ 组成。例如，$i=1$ 时应加上 $h_x^{-2}g(\alpha_x,y_j)$。若 $h_x=h_y=h$，可将方程整体乘以 $h^2$，左端即原笔记中的无步长因子 Kronecker 和：其第一项为含 $T_{n_1}^{(DD)}$ 的块对角矩阵，第二项为块三对角矩阵，对角块为 $2I_{n_1}$，相邻非对角块为 $-I_{n_1}$。

### 1.1 化为 Sylvester 方程

将 $b$ 重排成同样大小的矩阵 $B$。利用 $\operatorname{vec}(MUN^{\mathsf T})=(N\otimes M)\operatorname{vec}(U)$，可将方程写成

\[
A_1U+UA_2^{\mathsf T}=B.
\]

若 $V^{-1}A_1V=D_1=\operatorname{diag}(\lambda_1,\ldots,\lambda_{n_1})$，$W^{-1}A_2W=D_2=\operatorname{diag}(\mu_1,\ldots,\mu_{n_2})$，令

\[
\widetilde U=V^{-1}UW^{-\mathsf T},\qquad \widetilde B=V^{-1}BW^{-\mathsf T}.
\]

将 Sylvester 方程左乘 $V^{-1}$、右乘 $W^{-\mathsf T}$，得到

\[
D_1\widetilde U+\widetilde U D_2^{\mathsf T}=\widetilde B.
\]

因此，若每个 $\lambda_i+\mu_j\ne0$，只需逐元素相除，再变换回来：

\[
\widetilde u_{ij}=\frac{\widetilde b_{ij}}{\lambda_i+\mu_j},\qquad U=V\widetilde U W^{\mathsf T}.
\]

### 1.2 正弦特征向量与 FFT

以 $n_1=n_2=n$ 为例。令 $\theta_j=j\pi/(n+1)$，则一维差分矩阵的特征向量及特征值为

\[
s^{(j)}=(\sin\theta_j,\sin(2\theta_j),\ldots,\sin(n\theta_j))^{\mathsf T},\qquad T_n^{(DD)}s^{(j)}=4\sin^2(\theta_j/2)s^{(j)}.
\]

??? proof "正弦特征向量的验证（点击展开）"

    写 $s_k=\sin(k\theta_j)$，则 $s_0=s_{n+1}=0$。第一行用 $2s_1-s_2$，内部行用 $-s_{k-1}+2s_k-s_{k+1}$，最后一行用 $-s_{n-1}+2s_n$。这三种形式可统一写为

    \[
    -s_{k-1}+2s_k-s_{k+1}=2(1-\cos\theta_j)s_k=4\sin^2(\theta_j/2)s_k.
    \]

    第一个等号来自正弦加法公式，端点也成立。因 $j=1,\ldots,n$，特征值均为正。$\square$

将特征向量乘以 $\sqrt{2/(n+1)}$ 即得到正交的 DST-I 正弦基。沿两个方向分别作离散正弦变换，计算 $\widetilde B$；除以相应的特征值之和，再沿两个方向作逆变换。用 FFT 实现一维 DST-I 时，每条长度为 $n$ 的网格线花费 $O(n\log n)$，整个 $n\times n$ 内部网格花费 $O(n^2\log n)$。

---

## 2. Householder 反射

!!! info "定义（Householder 矩阵）"

    对非零 $v\in\mathbb R^m$，定义 $\beta=2/(v^{\mathsf T}v)$ 与

    \[
    P=I-\beta vv^{\mathsf T}.
    \]

    $P$ 对称且正交。因为 $(vv^{\mathsf T})^2=(v^{\mathsf T}v)vv^{\mathsf T}$，展开 $P^2$ 得 $P^2=I$。几何上，$P$ 保持 $v^\perp$ 上的分量不变，并翻转 $v$ 方向的分量。

### 2.1 将向量化到第一坐标轴

给定 $x\ne0$，希望 $Px$ 仅第一分量非零。取 $v=x+\alpha e_1$；由 $v^{\mathsf T}x=\|x\|_2^2+\alpha x_1$、$v^{\mathsf T}v=\|x\|_2^2+2\alpha x_1+\alpha^2$，可得

\[
Px=\frac{\alpha^2-\|x\|_2^2}{v^{\mathsf T}v}x-\frac{2\alpha v^{\mathsf T}x}{v^{\mathsf T}v}e_1.
\]

取 $\alpha=\pm\|x\|_2$ 且 $v\ne0$，则 $v^{\mathsf T}v=2v^{\mathsf T}x$，从而 $Px=-\alpha e_1$。数值计算中可取 $\alpha=\operatorname{sign}(x_1)\|x\|_2$（约定 $\operatorname{sign}(0)=1$）以避免首分量的相消。反射向量可缩放而不改变 $P$；当 $v_1\ne0$ 时可将首分量缩放为 1。

实际计算不显式形成 $P$，而采用秩一更新：

\[
Px=x-\beta v(v^{\mathsf T}x),\qquad PA=A-\beta v(v^{\mathsf T}A).
\]

### 2.2 多个反射的分块表示

!!! success "命题（紧凑分块表示）"

    若 $Q=P_1\cdots P_r$ 是 $r$ 个 Householder 矩阵的乘积，则存在 $W,Y\in\mathbb R^{m\times r}$，使

    \[
    Q=I+WY^{\mathsf T}.
    \]

    若反射向量 $v_j$ 预先归一化，$Y$ 的各列可取为这些单位向量；不要求各列相互正交。

??? proof "追加一次反射的递推（点击展开）"

    若已知 $Q=I+WY^{\mathsf T}$，追加 $P=I-\beta vv^{\mathsf T}$ 可得

    \[
    QP=Q-\beta Qvv^{\mathsf T}=I+WY^{\mathsf T}-\beta Qvv^{\mathsf T}.
    \]

    令 $z=-\beta Qv$，并取 $W_+=[W\ z]$、$Y_+=[Y\ v]$，则 $QP=I+W_+Y_+^{\mathsf T}$。从 $Q=I$ 开始归纳即得结论。$\square$

这一表示使反射的乘积可以用矩阵乘法施加到一组列上：$QA=A+W(Y^{\mathsf T}A)$。

---

## 3. Givens 旋转

$G=G(i,k,\theta)$ 与单位矩阵相同，只有第 $i,k$ 行列张成平面上的 $2\times2$ 子块不同。令 $c=\cos\theta$、$s=\sin\theta$，取如下符号约定：

\[
G_{\{i,k\},\{i,k\}}=\begin{pmatrix}c&s\\-s&c\end{pmatrix}.
\]

对 $y=G^{\mathsf T}x$，除 $i,k$ 外其余分量不变，而

\[
y_i=cx_i-sx_k,\qquad y_k=sx_i+cx_k.
\]

若 $r=\sqrt{x_i^2+x_k^2}>0$，取 $c=x_i/r$、$s=-x_k/r$，则 $y_i=r$、$y_k=0$。若两分量均为零，取 $c=1$、$s=0$。实际计算可用稳定的 $\operatorname{hypot}(x_i,x_k)$ 求 $r$。相比一次消去一段分量的 Householder 反射，Givens 旋转只修改两个坐标，适合逐个消元。

---

## 4. QR 分解

!!! success "定理（完整 QR 分解）"

    任意 $A\in\mathbb R^{m\times n}$ 都可写成

    \[
    A=QR,\qquad Q\in\mathbb R^{m\times m},\quad Q^{\mathsf T}Q=I_m,\quad R\in\mathbb R^{m\times n},\quad r_{ij}=0\ (i>j).
    \]

    矩形情形下称 $R$ 为上梯形矩阵。若 $A$ 为方阵，则 $\det(A)=\det(Q)\det(R)=\pm\det(R)$。

??? proof "用 Householder 反射证明（点击展开）"

    单列情形下，选取 $Q_1$ 使 $Q_1^{\mathsf T}a_1=r_{11}e_1$；若 $a_1=0$，直接取单位矩阵即可。一般情形下，将 $A=[a_1\ A_2]$ 左乘 $Q_1^{\mathsf T}$，分块写为

    \[
    Q_1^{\mathsf T}A=\begin{pmatrix}r_{11}&w^{\mathsf T}\\0&C\end{pmatrix}.
    \]

    对尾部子块作分解 $C=Q_2R_2$，得到

    \[
    Q=Q_1\begin{pmatrix}1&0\\0&Q_2\end{pmatrix},\qquad R=\begin{pmatrix}r_{11}&w^{\mathsf T}\\0&R_2\end{pmatrix}.
    \]

    于是 $A=QR$。递归直到没有可处理的行或列，便得到完整分解。$\square$

### 4.1 满列秩时的列空间

!!! success "命题（前缀列空间与正交补）"

    若 $\operatorname{rank}(A)=n$ 且 $m\ge n$，写 $A=[a_1,\ldots,a_n]$、$Q=[q_1,\ldots,q_m]$，则 $r_{kk}\ne0$（$k=1,\ldots,n$），并且

    \[
    \operatorname{span}\{a_1,\ldots,a_k\}=\operatorname{span}\{q_1,\ldots,q_k\},\qquad k=1,\ldots,n.
    \]

    \[
    \operatorname{Ran}(A)=\operatorname{span}\{q_1,\ldots,q_n\},\qquad \operatorname{Ran}(A)^\perp=\operatorname{span}\{q_{n+1},\ldots,q_m\}.
    \]

??? proof "证明（点击展开）"

    $R$ 的前 $n$ 行构成一个可逆上三角矩阵，因为 $Q$ 可逆且 $A$ 满列秩。故所有 $r_{kk}$ 非零。由 $a_j=\sum_{i=1}^{j}r_{ij}q_i$，左侧前缀列空间包含于右侧；两侧维数均为 $k$，所以相等。取 $k=n$ 得到列空间，余下正交列张成其正交补。$\square$

!!! example "形状示例：五行三列"

    对 $A\in\mathbb R^{5\times3}$，完整分解使用 $5\times5$ 的 $Q$，且 $R$ 的最后两行为零。

    \[
    [a_1\ a_2\ a_3]=[q_1\ q_2\ q_3\ q_4\ q_5]\begin{pmatrix}r_{11}&r_{12}&r_{13}\\0&r_{22}&r_{23}\\0&0&r_{33}\\0&0&0\\0&0&0\end{pmatrix}.
    \]

    \[
    a_1=r_{11}q_1,\qquad a_2=r_{12}q_1+r_{22}q_2,\qquad a_3=r_{13}q_1+r_{23}q_2+r_{33}q_3.
    \]

---

## 5. 作业

原笔记所列习题：P5.1.2、P5.1.8。
