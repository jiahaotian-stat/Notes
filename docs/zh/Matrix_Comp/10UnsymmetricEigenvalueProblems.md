# 第十节：非对称特征值问题

---

## 1. 谱、不变子空间与相似变换

设 $A\in\mathbb C^{n\times n}$。特征多项式的根称为 $A$ 的特征值；全体特征值构成 $A$ 的谱，记为 $\lambda(A)$。下面将特征值列为 $\lambda_1,\ldots,\lambda_n$ 时，按代数重数计。

\[
p_A(z)=\det(zI-A)=\prod_{i=1}^n(z-\lambda_i),\qquad
\lambda(A)=\{z\in\mathbb C:p_A(z)=0\}.
\]

比较常数项和 $z^{n-1}$ 的系数，得到行列式与迹的公式；谱半径则是特征值模长的最大值。

\[
\det A=\prod_{i=1}^n\lambda_i,\qquad
\operatorname{tr}(A)=\sum_{i=1}^n a_{ii}=\sum_{i=1}^n\lambda_i,\qquad
\rho(A)=\max_{1\le i\le n}|\lambda_i|.
\]

!!! note "定义（不变子空间）"

    若子空间 $S\subseteq\mathbb C^n$ 满足 $x\in S\Rightarrow Ax\in S$，则称 $S$ 为 $A$ 的不变子空间。

设 $X\in\mathbb C^{n\times p}$、$B\in\mathbb C^{p\times p}$，且 $AX=XB$。对任意 $v\in\mathbb C^p$，有 $A(Xv)=X(Bv)$，所以 $\operatorname{Ran}(X)$ 是 $A$ 的不变子空间。

如果 $X$ 满列秩，那么对任意非零向量 $y$，若 $By=\lambda y$，则 $Xy\ne0$，而且

\[
A(Xy)=X(By)=\lambda Xy,\qquad\Longrightarrow\qquad \lambda(B)\subseteq\lambda(A).
\]

这里满列秩用来排除 $Xy=0$。如果 $X$ 还是方阵且可逆，则 $B=X^{-1}AX$，称 $A$ 与 $B$ **相似**。由于 $zI-B=X^{-1}(zI-A)X$，两者特征多项式相同，因而谱和各特征值的代数重数都相同。

实数域上的正交矩阵满足 $Q^{\mathsf T}Q=I$。在复数域上，对应的概念是**酉矩阵**，满足 $Q^HQ=I$，其中 $Q^H=\overline Q^{\mathsf T}$ 是共轭转置。

---

## 2. 分块解耦（5.1.1）

!!! success "引理（分块上三角矩阵的谱）"

    设 $T_{11}$ 和 $T_{22}$ 分别为 $p\times p$ 和 $(n-p)\times(n-p)$ 的方块，且

    \[
    T=\begin{pmatrix}T_{11}&T_{12}\\0&T_{22}\end{pmatrix}.
    \]

    则 $\lambda(T)=\lambda(T_{11})\cup\lambda(T_{22})$。若按代数重数计，共有的特征值在两个块中的重数相加。

??? proof "证明（点击展开）"

    按块分解特征向量 $x=\binom{x_1}{x_2}\ne0$。若 $x_2\ne0$，则 $T_{22}x_2=\lambda x_2$；若 $x_2=0$，则 $x_1\ne0$ 且 $T_{11}x_1=\lambda x_1$。这给出一个方向的谱包含关系。要同时得到反向包含和重数结论，直接使用分块行列式：

    \[
    \det(zI-T)=\det(zI-T_{11})\det(zI-T_{22}).
    \]

---

## 3. 基本酉分解（5.1.2）

### 3.1 从不变子空间得到酉分块

!!! success "引理（酉分块）"

    若 $AX=XB$，其中 $X\in\mathbb C^{n\times p}$、$B\in\mathbb C^{p\times p}$、$\operatorname{rank}(X)=p$，则存在酉矩阵 $Q$，使

    \[
    T=Q^HAQ=\begin{pmatrix}T_{11}&T_{12}\\0&T_{22}\end{pmatrix},
    \qquad T_{11}\in\mathbb C^{p\times p},\qquad
    \lambda(T_{11})=\lambda(B).
    \]

??? proof "证明（点击展开）"

    作完整 QR 分解 $X=Q\binom{R}{0}$，其中 $R$ 是可逆的 $p\times p$ 上三角矩阵。由 $AX=XB$ 得

    \[
    \begin{pmatrix}T_{11}&T_{12}\\T_{21}&T_{22}\end{pmatrix}\binom R0=\binom R0 B.
    \]

    比较两侧的对应块，得 $T_{21}R=0$ 和 $T_{11}R=RB$，所以 $T_{21}=0$、$R^{-1}T_{11}R=B$。由相似性，$T_{11}$ 与 $B$ 的谱及代数重数相同。

### 3.2 Schur 分解

!!! success "定理（复 Schur 分解）"

    设 $A\in\mathbb C^{n\times n}$。存在酉矩阵 $Q$，使得

    \[
    Q^HAQ=T=D+N,\qquad D=\operatorname{diag}(\lambda_1,\ldots,\lambda_n),
    \]

    其中 $T$ 为上三角矩阵，$N$ 为严格上三角矩阵，且 $\lambda_i$ 是 $A$ 的特征值。

??? proof "证明（点击展开）"

    当 $n=1$ 时结论显然。对 $n>1$，取一个特征对 $(\lambda,x)$。由上一引理的 $p=1$ 情形，存在酉矩阵 $U$，使

    \[
    U^HAU=\begin{pmatrix}\lambda&w^H\\0&C\end{pmatrix}.
    \]

    对 $C$ 使用归纳假设，取酉矩阵 $\widehat U$ 使 $\widehat U^HC\widehat U$ 上三角，再取

    \[
    Q=U\begin{pmatrix}1&0\\0&\widehat U\end{pmatrix}.
    \]

    此时 $Q^HAQ$ 上三角。由相似性和上三角矩阵的特征值公式，其对角元正是 $A$ 的特征值。每一步均可先选取当前尾块中所需的特征值，因此也可按指定顺序排列对角元。

写 $Q=[q_1,\ldots,q_n]$，取 $Q_k=[q_1,\ldots,q_k]$。由 $AQ=QT$ 得

\[
Aq_k=\lambda_k q_k+\sum_{i=1}^{k-1}n_{ik}q_i,\qquad k=1,\ldots,n.
\]

因此 $S_k=\operatorname{span}\{q_1,\ldots,q_k\}=\operatorname{Ran}(Q_k)$ 是不变子空间，且

\[
Q_k^H A Q_k=T(1:k,1:k),\qquad
\lambda(Q_k^H A Q_k)=\{\lambda_1,\ldots,\lambda_k\}.
\]

一般而言，Schur 向量 $q_k$ 不一定各自是特征向量；分解保证的是前 $k$ 列所张成的子空间不变。

### 3.3 正规矩阵与酉对角化

若 $A^HA=AA^H$，则称 $A$ 为**正规矩阵**。Hermitian 矩阵（$A^H=A$）是一个特例。

!!! success "推论（正规性等价于酉对角化）"

    $A$ 正规，当且仅当存在酉矩阵 $Q$，使 $Q^HAQ=D$ 为对角矩阵。

??? proof "证明（点击展开）"

    若 $A=QDQ^H$，则 $A^H=QD^HQ^H$。对角矩阵 $D$ 与 $D^H$ 可交换，故

    \[
    A^HA=QD^HDQ^H=QDD^HQ^H=AA^H.
    \]

    反之，对正规矩阵 $A$ 作 Schur 分解，所得上三角矩阵 $T=Q^HAQ$ 仍正规。比较 $T^HT$ 与 $TT^H$ 的第一对角元，得到

    \[
    |t_{11}|^2=|t_{11}|^2+\sum_{j=2}^n|t_{1j}|^2.
    \]

    因此第一行非对角元均为零。剩下的右下角块仍是正规上三角矩阵，逐步重复即可得到 $T$ 为对角矩阵。

**二阶例子。** 写 $T=\begin{pmatrix}a&b\\0&c\end{pmatrix}$，直接相乘得到

\[
T^HT=\begin{pmatrix}|a|^2&\overline a b\\\overline b a&|b|^2+|c|^2\end{pmatrix},
\qquad
TT^H=\begin{pmatrix}|a|^2+|b|^2&b\overline c\\c\overline b&|c|^2\end{pmatrix}.
\]

若 $T$ 正规，则比较左上角元素即得 $b=0$。另外，在 $A=QDQ^H$ 中，若 $D$ 为实对角矩阵，则 $A=A^H$；若 $Q$ 也为实矩阵，则 $A=A^{\mathsf T}$。

对一般 Schur 分解，酉不变性以及 $D$ 与 $N$ 的非零位置互不重叠，给出

\[
\|N\|_F^2=\|T\|_F^2-\|D\|_F^2=\|A\|_F^2-\sum_{i=1}^n|\lambda_i|^2.
\]

所以 $\|N\|_F$ 不依赖于 Schur 分解的选取，且恰在 $A$ 正规时为零。

---

## 4. 非酉相似约化（5.1.3）

### 4.1 Sylvester 方程与两个块的解耦

!!! success "引理（Sylvester 算子）"

    设 $T=\begin{pmatrix}T_{11}&T_{12}\\0&T_{22}\end{pmatrix}$，其中 $T_{11}$、$T_{22}$ 的大小分别为 $p\times p$、$q\times q$，定义

    \[
    \Phi:\mathbb C^{p\times q}\longrightarrow\mathbb C^{p\times q},
    \qquad \Phi(X)=T_{11}X-XT_{22}.
    \]

    $\Phi$ 可逆当且仅当 $\lambda(T_{11})\cap\lambda(T_{22})=\varnothing$。此时取唯一解 $Z$ 使 $\Phi(Z)=-T_{12}$，并令 $Y=\begin{pmatrix}I_p&Z\\0&I_q\end{pmatrix}$，则

    \[
    Y^{-1}TY=\begin{pmatrix}T_{11}&0\\0&T_{22}\end{pmatrix}.
    \]

??? proof "证明（点击展开）"

    **谱相交时。** 若 $\lambda$ 是公共特征值，取右特征向量 $x$（对应 $T_{11}$）和左特征向量 $y^H$（对应 $T_{22}$），即 $T_{11}x=\lambda x$ 且 $y^HT_{22}=\lambda y^H$。于是 $xy^H\ne0$，且

    \[
    \Phi(xy^H)=T_{11}xy^H-xy^HT_{22}=\lambda xy^H-\lambda xy^H=0.
    \]

    **谱不相交时。** 反设存在非零 $X$，使 $T_{11}X=XT_{22}$。令 $r=\operatorname{rank}(X)>0$，作完整 SVD：$X=U\Sigma V^H$，其中 $\Sigma=\begin{pmatrix}\Sigma_r&0\\0&0\end{pmatrix}$，$\Sigma_r=\operatorname{diag}(\sigma_1,\ldots,\sigma_r)$ 可逆。令 $C=U^HT_{11}U$、$E=V^HT_{22}V$，并按前 $r$ 个坐标分块，则 $C\Sigma=\Sigma E$，即

    \[
    \begin{pmatrix}C_{11}\Sigma_r&0\\C_{21}\Sigma_r&0\end{pmatrix}
    =
    \begin{pmatrix}\Sigma_r E_{11}&\Sigma_r E_{12}\\0&0\end{pmatrix}.
    \]

    因而 $C_{21}=0$、$E_{12}=0$，且 $C_{11}$ 与 $E_{11}$ 相似。由分块三角行列式公式，这两个 $r\times r$ 块的公共特征值也是 $T_{11}$ 和 $T_{22}$ 的公共特征值，矛盾。故 $\ker\Phi=\{0\}$；定义域和值域维数相同，所以 $\Phi$ 可逆。

    **消去右上块。** 由于 $Y^{-1}=\begin{pmatrix}I_p&-Z\\0&I_q\end{pmatrix}$，有

    \[
    Y^{-1}TY=\begin{pmatrix}T_{11}&T_{11}Z-ZT_{22}+T_{12}\\0&T_{22}\end{pmatrix}.
    \]

    代入 $\Phi(Z)=-T_{12}$ 即得结论。

### 4.2 分块对角分解

!!! success "定理 5.1.6（分块对角分解）"

    设 $Q^HAQ=T=(T_{ij})_{i,j=1}^s$ 是分块上三角的 Schur 形式。若 $\lambda(T_{ii})\cap\lambda(T_{jj})=\varnothing$ 对所有 $i\ne j$ 成立，则存在可逆矩阵 $Y$，使

    \[
    Y^{-1}TY=(QY)^{-1}A(QY)=\operatorname{diag}(T_{11},\ldots,T_{ss}).
    \]

??? proof "证明（点击展开）"

    将 $T$ 分为首块 $T_{11}$ 与其余对角块组成的尾部块 $\widehat T$。由分块解耦引理，$\lambda(\widehat T)=\bigcup_{i=2}^s\lambda(T_{ii})$，所以 $\widehat T$ 的谱与 $T_{11}$ 的谱不交。由 Sylvester 算子引理，可将 $T$ 相似变换为 $\operatorname{diag}(T_{11},\widehat T)$。对 $\widehat T$ 递归应用同样的步骤即可。

**推论。** 设 $\lambda_1,\ldots,\lambda_q$ 是 $A$ 的互异特征值，代数重数分别为 $n_1,\ldots,n_q$，且 $n_1+\cdots+n_q=n$。先在 Schur 形式中把相同特征值排到一起，再应用分块对角分解，则存在可逆矩阵 $X$，使

\[
X^{-1}AX=\operatorname{diag}(\lambda_1 I_{n_1}+N_1,\ldots,\lambda_q I_{n_q}+N_q),
\]

其中每个 $N_i$ 都是严格上三角矩阵，因而是幂零矩阵。

### 4.3 重数、亏损与可对角化

**代数重数** $a(\lambda_i)$ 是特征值 $\lambda_i$ 作为 $p_A$ 的根的重数；**几何重数** $g(\lambda_i)$ 是对应特征子空间的维数。用上面的分块对角形式可见：当 $j\ne i$ 时，$(\lambda_j-\lambda_i)I_{n_j}+N_j$ 可逆，因此只有第 $i$ 块对 $\ker(A-\lambda_i I)$ 有贡献。于是

\[
a(\lambda_i)=n_i,\qquad
g(\lambda_i)=\dim\ker(A-\lambda_i I)=\dim\ker N_i,\qquad
1\le g(\lambda_i)\le a(\lambda_i).
\]

!!! note "定义（亏损特征值与亏损矩阵）"

    若 $g(\lambda_i)<a(\lambda_i)$，则称 $\lambda_i$ 为亏损特征值。存在亏损特征值的矩阵称为亏损矩阵。

**例。** 下面的矩阵只有特征值 $1$，且 $a(1)=2$、$g(1)=1$，因此它是亏损矩阵：

\[
A=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
\ker(A-I)=\operatorname{span}\left\{\binom10\right\}.
\]

!!! success "推论（可对角化的充要条件）"

    $A$ 无亏损特征值，当且仅当存在可逆矩阵 $X$，使 $X^{-1}AX$ 为对角矩阵。

??? proof "证明（点击展开）"

    若 $A$ 无亏损特征值，则都有 $\dim\ker N_i=n_i$（对每个 $i$），所以 $N_i=0$。上述分块对角形式因此已是对角矩阵。反之，对角矩阵的每个特征值的几何重数与代数重数相等，而相似变换保持这两种重数。

### 4.4 Jordan 分解

!!! success "定理（Jordan 分解）"

    对任意 $A\in\mathbb C^{n\times n}$，存在可逆矩阵 $X$，使

    \[
    X^{-1}AX=\operatorname{diag}(J_1,\ldots,J_\ell),\qquad
    J_j=J_{m_j}(\mu_j).
    \]

    每个 $J_{m_j}(\mu_j)$ 在主对角线上都等于 $\mu_j$，在紧邻主对角线的上方对角线上都等于 $1$，其余元素为零。各块对应的 $\mu_j$ 可以相同。

    \[
    J_m(\mu)=\mu I_m+\sum_{k=1}^{m-1}e_ke_{k+1}^{\mathsf T},
    \]

    其中 $e_1,\ldots,e_m$ 是标准基向量。

对固定的 $\mu$，对应 Jordan 块的大小之和是 $a(\mu)$，块的个数是 $g(\mu)$，因为每个这样的块在减去 $\mu I$ 后恰贡献一个零空间方向。因此 $A$ 可对角化等价于所有 Jordan 块均为一阶。

---

## 5. 扰动理论：Gershgorin 圆盘定理（5.2）

!!! success "定理 5.2.1（Gershgorin 圆盘定理）"

    设 $X$ 可逆，且 $X^{-1}AX=D+F$，其中 $D=\operatorname{diag}(d_1,\ldots,d_n)$，$F=(f_{ij})$ 的对角元均为零。令 $r_i=\sum_{j\ne i}|f_{ij}|$，则

    \[
    \lambda(A)\subseteq\bigcup_{i=1}^n\mathcal D_i,\qquad
    \mathcal D_i=\{z\in\mathbb C:|z-d_i|\le r_i\}.
    \]

??? proof "证明（点击展开）"

    取 $\lambda\in\lambda(A)$。若 $\lambda=d_i$ 对某个 $i$ 成立，则它已在第 $i$ 个圆盘内。否则 $D-\lambda I$ 可逆，而 $D+F-\lambda I$ 奇异。由分解

    \[
    D+F-\lambda I=(D-\lambda I)\bigl(I+(D-\lambda I)^{-1}F\bigr),
    \]

    可知 $I+M$ 奇异，其中 $M=(D-\lambda I)^{-1}F$。此时 $-1$ 是 $M$ 的特征值，故 $1\le\|M\|_\infty$。选取达到最大绝对行和的行 $k$，得到

    \[
    1\le\|M\|_\infty=\max_{1\le i\le n}\frac{\sum_{j\ne i}|f_{ij}|}{|d_i-\lambda|}
    =\frac{r_k}{|d_k-\lambda|}.
    \]

    因而 $|\lambda-d_k|\le r_k$，即 $\lambda\in\mathcal D_k$。

**例。** 对下列矩阵取 $X=I$。三个圆盘的中心分别为 $1,4,6$，半径分别是 $5,7,8$：

\[
A=\begin{pmatrix}1&2&3\\2&4&5\\7&1&6\end{pmatrix},\qquad
\lambda(A)\subseteq
\{z\in\mathbb C:|z-1|\le5\}\cup
\{z\in\mathbb C:|z-4|\le7\}\cup
\{z\in\mathbb C:|z-6|\le8\}.
\]

手写笔记中的区间对应于圆盘与实轴的交集。三个区间分别为 $[-4,6]$、$[-3,11]$、$[-2,14]$，因此

\[
\lambda(A)\cap\mathbb R\subseteq[1-5,1+5]\cup[4-7,4+7]\cup[6-8,6+8]=[-4,14].
\]

---

## 6. 课后作业

原笔记所列题号：**7.1.3、7.1.5、7.1.12**。
