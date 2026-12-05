# 第八节：薄 QR、最小二乘与列主元 QR

---

## 1. 薄 QR 分解

!!! success "定理 4.2.3（薄 QR 的唯一性）"

    设 $A\in\mathbb R^{m\times n}$ 满列秩，$m\ge n$。将完整 QR 的因子分块，得到

    \[
    A=QR=[Q_1\ Q_2]\begin{pmatrix}R_1\\0\end{pmatrix}=Q_1R_1,\qquad Q_1^{\mathsf T}Q_1=I_n.
    \]

    若规定上三角矩阵 $R_1$ 的对角元为正，则薄 QR 唯一。若 $A^{\mathsf T}A=LL^{\mathsf T}$ 是下三角 Cholesky 分解，则 $R_1=L^{\mathsf T}$。

??? proof "证明（点击展开）"

    满列秩保证对任意 $x\ne0$ 有 $x^{\mathsf T}A^{\mathsf T}Ax=\|Ax\|_2^2>0$。同时

    \[
    A^{\mathsf T}A=R_1^{\mathsf T}Q_1^{\mathsf T}Q_1R_1=R_1^{\mathsf T}R_1.
    \]

    可同时改变 $Q_1$ 的列与 $R_1$ 对应行的符号，使 $R_1$ 的对角元为正。Cholesky 分解的唯一性确定 $R_1$，再由 $Q_1=AR_1^{-1}$ 确定 $Q_1$。若不约定符号，则不唯一。$\square$

### 1.1 Householder QR

从左到右逐列处理。第 $k$ 步在第 $k$ 至 $m$ 个坐标上选取反射，消去第 $k$ 列的对角元以下部分，并保持前 $k-1$ 列中已经得到的零不变。将这些反射嵌入为 $m\times m$ 矩阵 $H_k$ 后，

\[
R=H_n\cdots H_2H_1A,\qquad Q=H_1H_2\cdots H_n.
\]

实际可只保存反射向量和系数，不必显式形成 $Q$。

### 1.2 经典 Gram–Schmidt 与数值正交性

令 $a_k$ 为第 $k$ 列，已求得 $q_1,\ldots,q_{k-1}$。经典 Gram–Schmidt（CGS）计算

\[
r_{ik}=q_i^{\mathsf T}a_k\quad(i<k),\qquad z_k=a_k-\sum_{i=1}^{k-1}r_{ik}q_i,\qquad r_{kk}=\|z_k\|_2,\qquad q_k=z_k/r_{kk}.
\]

满列秩保证精确算术下 $r_{kk}>0$。两种稠密算法的量级均为 $O(mn^2)$（若 $m$ 与 $n$ 同阶则为 $O(n^3)$）；比较常数时应区分是否显式形成 $Q$。数值上，Householder QR 通常更能保持列正交性。

!!! note "舍入误差与正交性"

    记 $\widehat Q_1^{\mathsf T}\widehat Q_1=I+E$。Householder 方法的 $\|E\|_2$ 通常是单位舍入误差 $u$ 的量级（略去维数因子）。Gram–Schmidt 的误差会随 $\kappa_2(A)=\sigma_1(A)/\sigma_n(A)$ 放大。课堂笔记中的线性量级可作为条件数放大的提示；更细致地说，经典 GS 在常见误差界中可出现 $u\kappa_2(A)^2$，而改进 GS 常对应线性依赖。

---

## 2. 满列秩最小二乘

考虑 $\min_{x\in\mathbb R^n}\|Ax-b\|_p$。例如，当 $A=(1,1,1)^{\mathsf T}$、$b=(b_1,b_2,b_3)^{\mathsf T}$、$b_1\ge b_2\ge b_3>0$ 时，三种范数给出不同解：

\[
x_{p=1}=b_2,\qquad x_{p=2}=\frac{b_1+b_2+b_3}{3},\qquad x_{p=\infty}=\frac{b_1+b_3}{2}.
\]

它们分别最小化绝对误差之和、平方误差之和与最大绝对误差。选择 $p=2$ 的两个重要原因是平方目标可微、且二范数在正交变换下保持不变。

### 2.1 正规方程

令 $x_{\rm LS}$ 为最小二乘解。对任意方向 $z$ 和标量 $\alpha$，目标函数随 $\alpha$ 的变化为

\[
\|A(x_{\rm LS}+\alpha z)-b\|_2^2=\|Ax_{\rm LS}-b\|_2^2+2\alpha z^{\mathsf T}A^{\mathsf T}(Ax_{\rm LS}-b)+\alpha^2\|Az\|_2^2.
\]

由于 $\alpha=0$ 对所有方向都是最小点，一次项为零；反过来，这也足以保证最小。满列秩时解唯一：

\[
A^{\mathsf T}(Ax_{\rm LS}-b)=0,\qquad x_{\rm LS}=(A^{\mathsf T}A)^{-1}A^{\mathsf T}b.
\]

### 2.2 SVD 的坐标解释

令 $A=U\Sigma V^{\mathsf T}$ 为完整 SVD，$y=V^{\mathsf T}x$、$c=U^{\mathsf T}b$。则

\[
\|Ax-b\|_2^2=\|\Sigma y-c\|_2^2=\sum_{i=1}^n(\sigma_i y_i-c_i)^2+\sum_{i=n+1}^m c_i^2.
\]

前一项可通过取 $y_i=c_i/\sigma_i$ 消去；后一项是任何 $x$ 都无法消去的残差平方。

### 2.3 正规方程与 QR 的计算差异

在浮点计算中，正规方程可能等效为求解 $(A^{\mathsf T}A+E)\widehat x=A^{\mathsf T}b+f$。其系数矩阵的条件数是

\[
\kappa_2(A^{\mathsf T}A)=\kappa_2(A)^2.
\]

因此正规方程作为线性系统会承受条件数平方导致的舍入误差放大。例：取 $\delta=10^{-8}$，

\[
A=\begin{pmatrix}1&1\\\delta&0\\0&\delta\end{pmatrix},\qquad A^{\mathsf T}A=\begin{pmatrix}1+\delta^2&1\\1&1+\delta^2\end{pmatrix}.
\]

$A$ 的奇异值为 $\sqrt{2+\delta^2}$ 和 $\delta$。虽然 $A$ 满列秩，但若 $1+\delta^2$ 舍入到 $1$，计算出的 Gram 矩阵就成为奇异矩阵。

用 QR 时，将 $Q^{\mathsf T}b$ 分成前 $n$ 项 $c$ 与其余项 $d$，则

\[
Q^{\mathsf T}b=\begin{pmatrix}c\\d\end{pmatrix},\qquad \|Ax-b\|_2^2=\|R_1x-c\|_2^2+\|d\|_2^2.
\]

因此只需回代解 $R_1x_{\rm LS}=c$，最小残差范数是 $\|d\|_2$。因为 $\kappa_2(R_1)=\kappa_2(A)$，三角求解不会像正规方程那样把条件数平方；但整体最小二乘解对数据扰动的敏感性仍依赖残差，见下一节。

---

## 3. 最小二乘的敏感性

### 3.1 投影与范数恒等式

设 $A$ 满列秩，记 $A^+=(A^{\mathsf T}A)^{-1}A^{\mathsf T}$、$P=AA^+$。若 $U_1,V$ 为薄 SVD 的左右奇异向量矩阵，$\Sigma_1=\operatorname{diag}(\sigma_1,\ldots,\sigma_n)$，则

\[
A^+=V\Sigma_1^{-1}U_1^{\mathsf T},\qquad P=U_1U_1^{\mathsf T},\qquad (A^{\mathsf T}A)^{-1}=V\Sigma_1^{-2}V^{\mathsf T}.
\]

因此，$P$ 是到 $\operatorname{Ran}(A)$ 的正交投影，$I-P$ 投影到其正交补。由 SVD 和投影的特征值，得到

\[
\|P\|_2=1,\qquad \|A^+\|_2=\frac1{\sigma_n(A)},\qquad \|(A^{\mathsf T}A)^{-1}\|_2=\frac1{\sigma_n(A)^2}.
\]

若 $m>n$，则 $\|I-P\|_2=1$；若 $m=n$，则 $I-P=0$。

### 3.2 原问题与扰动问题

记原问题解与残差为 $x=x_{\rm LS}$、$r=b-Ax$。设 $\widehat x$ 最小化 $\|(A+\delta A)\widehat x-(b+\delta b)\|_2$，并令 $\widehat r=(b+\delta b)-(A+\delta A)\widehat x$。假定 $b,r,x$ 均非零，且

\[
\|\delta A\|_2<\sigma_n(A),\qquad \varepsilon=\max\left\{\frac{\|\delta A\|_2}{\|A\|_2},\frac{\|\delta b\|_2}{\|b\|_2}\right\}.
\]

以上扰动条件保证新的系数矩阵仍满列秩。定义角度 $\theta$、尺度因子 $\nu$ 和条件数 $\kappa$：

\[
\sin\theta=\frac{\|r\|_2}{\|b\|_2},\qquad \cos\theta=\frac{\|Ax\|_2}{\|b\|_2},\qquad \nu=\frac{\|Ax\|_2}{\sigma_n(A)\|x\|_2},\qquad \kappa=\kappa_2(A).
\]

因 $Ax\perp r$，上述正弦、余弦对应同一个 $\theta\in(0,\pi/2)$。由奇异值界，$1\le\nu\le\kappa$。

!!! success "定理 4.3.1（解与残差的一阶扰动界）"

    \[
    \frac{\|\widehat x-x\|_2}{\|x\|_2}\le\varepsilon\left\{\frac{\nu}{\cos\theta}+\kappa(1+\nu\tan\theta)\right\}+O(\varepsilon^2).
    \]

    \[
    \frac{\|\widehat r-r\|_2}{\|r\|_2}\le\varepsilon\left\{\frac1{\sin\theta}+\kappa\left(1+\frac1{\nu\tan\theta}\right)\right\}+O(\varepsilon^2).
    \]

    这里余项是对固定原问题而言的二阶项。

??? proof "对正规方程求导（点击展开）"

    若 $\varepsilon>0$，置 $E=\delta A/\varepsilon$、$f=\delta b/\varepsilon$，使 $\|E\|_2\le\|A\|_2$、$\|f\|_2\le\|b\|_2$。沿路径 $A(t)=A+tE$、$b(t)=b+tf$，由正规方程定义光滑的解 $x(t)$，其中 $x(0)=x$、$x(\varepsilon)=\widehat x$。在 $t=0$ 求导并整理，得到

    \[
    A^{\mathsf T}A\,x'(0)=A^{\mathsf T}(f-Ex)+E^{\mathsf T}r.
    \]

    \[
    x'(0)=A^+f-A^+Ex+(A^{\mathsf T}A)^{-1}E^{\mathsf T}r.
    \]

    利用前面的范数恒等式，记 $\sigma_n=\sigma_n(A)$，得

    \[
    \|x'(0)\|_2\le\frac{\|b\|_2}{\sigma_n}+\frac{\|A\|_2\|x\|_2}{\sigma_n}+\frac{\|A\|_2\|r\|_2}{\sigma_n^2}.
    \]

    除以 $\|x\|_2$ 后，三项依次是 $\nu/\cos\theta$、$\kappa$、$\kappa\nu\tan\theta$。与 $\widehat x-x=\varepsilon x'(0)+O(\varepsilon^2)$ 结合，得到第一式。

    对 $r(t)=b(t)-A(t)x(t)$ 求导，再代入 $x'(0)$：

    \[
    r'(0)=f-Ex-Ax'(0)=(I-P)(f-Ex)-(A^+)^{\mathsf T}E^{\mathsf T}r.
    \]

    因而

    \[
    \frac{\|r'(0)\|_2}{\|r\|_2}\le\frac{\|b\|_2}{\|r\|_2}+\frac{\|A\|_2\|x\|_2}{\|r\|_2}+\frac{\|A\|_2}{\sigma_n}.
    \]

    三项依次为 $1/\sin\theta$、$\kappa/(\nu\tan\theta)$、$\kappa$。再用 $\widehat r-r=\varepsilon r'(0)+O(\varepsilon^2)$ 即得第二式。若 $\varepsilon=0$ 则两式显然。$\square$

!!! note "怎样读这两个界"

    例如 $\theta=\pi/4$ 时，$\sin\theta=\cos\theta=1/\sqrt2$ 且 $\tan\theta=1$。由 $1\le\nu\le\kappa$，解的一阶相对误差可包含 $\varepsilon\kappa^2$ 项，而残差的一阶相对误差上界为 $O(\varepsilon\kappa)$。所以 QR 避免构造 Gram 矩阵，并不能消除最小二乘问题本身固有的敏感性。

---

## 4. 秩亏情形与列主元 QR

普通 QR 在秩亏时不一定把有效方向排在前面。例如，设 $q_1,\ldots,q_4$ 正交归一，并考虑

\[
A=[q_1\ q_2\ q_3\ q_4]\begin{pmatrix}1&1&1&1\\0&0&1&1\\0&0&0&1\\0&0&0&1\end{pmatrix}.
\]

此时 $\operatorname{rank}(A)=3$，但 $\operatorname{Ran}(A)=\operatorname{span}\{q_1,q_2,q_3+q_4\}$，并非 $\operatorname{span}\{q_1,q_2,q_3\}$。原因是原列序列中的线性相关可能在前面就出现。

### 4.1 选择主元与更新尾部列范数

完成 $k-1$ 步之后，写已变换矩阵为

\[
R^{(k-1)}=\begin{pmatrix}R_{11}^{(k-1)}&R_{12}^{(k-1)}\\0&R_{22}^{(k-1)}\end{pmatrix},\qquad R_{22}^{(k-1)}=[z_k\ \cdots\ z_n].
\]

在尾部子块中选择二范数最大的列 $z_p$，用列交换矩阵 $\Pi_k$ 把它移到第 $k$ 列，再用 Householder 矩阵 $H_k$ 消去该列对角元以下的分量：

\[
p\in\operatorname*{arg\,max}_{j\ge k}\|z_j\|_2,\qquad R^{(k)}=H_kR^{(k-1)}\Pi_k.
\]

对其他尾部列，若一次正交变换把 $z$ 变成 $(\alpha,w^{\mathsf T})^{\mathsf T}$，就可用范数守恒更新剩余部分：

\[
\|w\|_2^2=\|z\|_2^2-\alpha^2.
\]

### 4.2 揭示秩的分块形式

在精确算术中，若 $A$ 的秩为 $r$，前 $r$ 步都能选到非零主元，此后尾部块为零。设 $\Pi=\Pi_1\cdots\Pi_r$ 为累计列置换，则

\[
Q^{\mathsf T}A\Pi=\begin{pmatrix}R_{11}&R_{12}\\0&0\end{pmatrix},
\]

其中 $R_{11}\in\mathbb R^{r\times r}$ 是非奇异上三角矩阵。因此 $Q$ 的前 $r$ 列张成 $\operatorname{Ran}(A)$。在浮点计算中可用阈值判断尾部是否足够小；精确的零块不应直接当作浮点判据。

---

## 5. 作业

原笔记所列习题：P5.2.6、P5.3.1、P5.3.2。
