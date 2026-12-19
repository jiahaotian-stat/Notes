# 第十三节：对称特征值问题、谱扰动与幂法

本节进入教材第 6 章。先用对称谱分解和 Rayleigh 商刻画特征值，再推导特征值扰动界、交错性质与惯性定律，最后分析对称矩阵幂法的收敛速度。

---

## 1. 对称谱分解与极小极大定理（6.1）

!!! success "定理（对称 Schur 分解）"

    若 $A\in\mathbb R^{n\times n}$ 是实对称矩阵，则存在实正交矩阵 $Q=[q_1,\ldots,q_n]$，使

    \[
    Q^{\mathsf T}AQ=\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_n),
    \qquad Aq_i=\lambda_iq_i.
    \]

    按代数值降序排列 $\lambda_1\ge\cdots\ge\lambda_n$，则

    \[
    \|A\|_2=\max_{1\le i\le n}|\lambda_i|=\max\{|\lambda_1|,|\lambda_n|\}.
    \]

??? proof "证明（点击展开）"

    实对称矩阵的所有特征值均为实数。对 $A$ 作实 Schur 分解，所得上三角矩阵仍对称，因此必为对角矩阵。谱范数在正交变换下不变，故等于最大特征值模长。

对任意 $y\ne0$，定义 **Rayleigh 商**。若 $y=\sum_{i=1}^n a_iq_i$，它是按平方系数加权的特征值平均：

\[
\rho_A(y)=\frac{y^{\mathsf T}Ay}{y^{\mathsf T}y}
=\frac{\sum_{i=1}^n\lambda_i a_i^2}{\sum_{i=1}^n a_i^2}.
\]

例如，对一维空间 $S=\operatorname{span}\{q_1\}$，每个非零向量的 Rayleigh 商都等于 $\lambda_1$。对任意一维空间 $S=\operatorname{span}\{y\}$，商在该直线上恒等于 $\rho_A(y)\le\lambda_1$。

!!! success "定理（Courant–Fischer 极小极大原理）"

    对降序排列的特征值，有

    \[
    \lambda_k(A)=\max_{\dim S=k}\ \min_{0\ne y\in S}\rho_A(y),
    \qquad k=1,\ldots,n,
    \]

    其中 $S$ 遍历 $\mathbb R^n$ 的线性子空间。等价的对偶形式为

    \[
    \lambda_k(A)=\min_{\dim S=n-k+1}\ \max_{0\ne y\in S}\rho_A(y).
    \]

??? proof "证明（点击展开）"

    取 $S_*=\operatorname{span}\{q_1,\ldots,q_k\}$。其中的 Rayleigh 商均不小于 $\lambda_k$，且在 $q_k$ 处取等号。反过来，对任意 $k$ 维子空间 $S$，由于 $k+(n-k+1)>n$，$S$ 与 $\operatorname{span}\{q_k,\ldots,q_n\}$ 的交集含有非零向量 $z$。其 Rayleigh 商不超过 $\lambda_k$，故 $S$ 上的最小值不超过 $\lambda_k$。对偶形式可对 $-A$ 应用同一结论得到。

---

## 2. 对称特征值的扰动界

!!! success "定理（Hoffman–Wielandt 不等式）"

    若 $A$ 与 $B=A+E$ 均为实对称矩阵，且各自的特征值按降序配对，则

    \[
    \sum_{i=1}^n\bigl(\lambda_i(B)-\lambda_i(A)\bigr)^2\le\|E\|_F^2.
    \]

??? proof "证明：迹与重排不等式（点击展开）"

    分别写 $A=Q_A\operatorname{diag}(\alpha_i)Q_A^{\mathsf T}$ 和 $B=Q_B\operatorname{diag}(\beta_i)Q_B^{\mathsf T}$。令 $W=Q_A^{\mathsf T}Q_B$。因为 $W$ 正交，$P=(w_{ij}^2)$ 是双随机矩阵，即各元素非负且每行、每列之和均为一。由双随机矩阵的置换矩阵凸组合表示及重排不等式，

    \[
    \operatorname{tr}(AB)=\sum_{i,j}\alpha_i\beta_jw_{ij}^2
    \le\sum_i\alpha_i\beta_i.
    \]

    将其代入下式即得结论：

    \[
    \|A-B\|_F^2=\sum_i\alpha_i^2+\sum_i\beta_i^2-2\operatorname{tr}(AB).
    \]

??? proof "讲义中的路径论证（点击展开）"

    沿 $A(t)=A+tE$，令 $D(t)$ 为降序特征值组成的对角矩阵。下面的 Weyl 界表明每条有序特征值曲线是 Lipschitz 的，因而绝对连续、几乎处处可微。对于单特征值，微分特征方程给出 $\lambda_i'(t)=q_i(t)^{\mathsf T}Eq_i(t)$。若有重特征值，取对应特征子空间的一组正交基，在其中对 $E$ 的压缩对角化；在有序特征值均可微的点，各导数就是这个压缩的特征值。

    上述重根结论也可直接由特征方程看出：将 $A(t+h)$ 的簇内正交特征向量投影到 $A(t)$ 的对应特征空间，将方程减去原特征值并除以 $h$，再令 $h\to0$。沿收敛子列，特征向量的极限构成该空间的正交基，投影方程就变成压缩矩阵的特征方程。

    因此几乎处处可取正交特征基 $Q(t)$，使 $D'(t)=\operatorname{diag}(Q(t)^{\mathsf T}EQ(t))$，其中右端表示只保留对角部分。由积分三角不等式，

    \[
    \|D(1)-D(0)\|_F
    \le\int_0^1\|D'(t)\|_F\,dt
    \le\int_0^1\|Q(t)^{\mathsf T}EQ(t)\|_F\,dt=\|E\|_F.
    \]

!!! success "定理（Weyl 扰动界）"

    对实对称矩阵 $A,E$ 及降序排列的特征值，

    \[
    \lambda_k(A)+\lambda_n(E)\le\lambda_k(A+E)
    \le\lambda_k(A)+\lambda_1(E),\qquad k=1,\ldots,n.
    \]

    特别地，$|\lambda_k(A+E)-\lambda_k(A)|\le\|E\|_2$。

??? proof "证明（点击展开）"

    对任意非零 $y$，有 $\rho_{A+E}(y)=\rho_A(y)+\rho_E(y)$ 且 $\lambda_n(E)\le\rho_E(y)\le\lambda_1(E)$。在每个 $k$ 维子空间上取最小值，再对所有此类空间取最大值，即得上下界。也可先证上界，再令 $B=A+E$，对 $A=B-E$ 用上界并利用 $\lambda_1(-E)=-\lambda_n(E)$，得到下界。

---

## 3. 主子矩阵与秩一扰动的谱交错

!!! success "定理（Cauchy 交错定理）"

    设 $A\in\mathbb R^{n\times n}$ 实对称，$B=A(1:m,1:m)$ 是前 $m$ 阶主子矩阵，其降序特征值记为 $\beta_1\ge\cdots\ge\beta_m$。则

    \[
    \lambda_i(A)\ge\beta_i\ge\lambda_{i+n-m}(A),\qquad i=1,\ldots,m.
    \]

    特别地，写 $A_r=A(1:r,1:r)$，则相邻两阶主子矩阵满足

    \[
    \lambda_1(A_{r+1})\ge\lambda_1(A_r)\ge\lambda_2(A_{r+1})\ge\cdots
    \ge\lambda_r(A_{r+1})\ge\lambda_r(A_r)\ge\lambda_{r+1}(A_{r+1}).
    \]

??? proof "证明（点击展开）"

    写 $A=\begin{pmatrix}B&X\\X^{\mathsf T}&Z\end{pmatrix}$，定义坐标子空间 $M=\{(w,0):w\in\mathbb R^m\}$。对 $w\ne0$，补零向量满足 $\rho_A((w,0))=\rho_B(w)$。

    为证上界，取 $A$ 的尾部特征向量张成的空间 $V=\operatorname{span}\{q_i,\ldots,q_n\}$，并令 $\widehat W$ 为 $B$ 的前 $i$ 个特征向量补零后的张成空间。两者维数之和为 $n+1$，故有非零交向量 $z=(w,0)$，且

    \[
    \beta_i\le\rho_B(w)=\rho_A(z)\le\lambda_i(A).
    \]

    再取 $V=\operatorname{span}\{q_1,\ldots,q_{i+n-m}\}$，并取 $B$ 的第 $i$ 至第 $m$ 个特征向量补零得到新的 $\widehat W$。维数之和仍为 $n+1$，交向量 $z=(w,0)$ 满足

    \[
    \lambda_{i+n-m}(A)\le\rho_A(z)=\rho_B(w)\le\beta_i.
    \]

    如果采用讲义证明中从小到大的编号，记两组特征值为 $\lambda_i^\uparrow(A)$ 与 $\beta_i^\uparrow$，同一结论写成 $\lambda_i^\uparrow(A)\le\beta_i^\uparrow\le\lambda_{i+n-m}^\uparrow(A)$。

**三阶例。** 取下列矩阵及其二阶首部主子矩阵：

\[
A=\begin{pmatrix}1&2&3\\2&5&4\\3&4&6\end{pmatrix},
\qquad B=\begin{pmatrix}1&2\\2&5\end{pmatrix},
\qquad \lambda_1(A)\ge\beta_1\ge\lambda_2(A)\ge\beta_2\ge\lambda_3(A).
\]

!!! success "定理（对称秩一更新）"

    设 $B=A+\tau cc^{\mathsf T}$，其中 $A$ 实对称、$c\in\mathbb R^n$、$\|c\|_2=1$。仍按降序排列。若 $\tau>0$，则

    \[
    \lambda_i(A)\le\lambda_i(B)\quad(1\le i\le n),\qquad
    \lambda_i(B)\le\lambda_{i-1}(A)\quad(2\le i\le n).
    \]

    若 $\tau<0$，则

    \[
    \lambda_i(B)\le\lambda_i(A)\quad(1\le i\le n),\qquad
    \lambda_{i+1}(A)\le\lambda_i(B)\quad(1\le i<n).
    \]

    任意 $\tau\in\mathbb R$ 下，都存在 $m_i\ge0$ 且 $\sum_i m_i=1$，使 $\lambda_i(B)=\lambda_i(A)+\tau m_i$。

??? proof "证明（点击展开）"

    若 $\tau>0$，因 $\rho_B(x)=\rho_A(x)+\tau(c^{\mathsf T}x)^2/(x^{\mathsf T}x)\ge\rho_A(x)$，极小极大原理即给出同下标的下界。对 $i\ge2$，令 $S_i$ 为 $B$ 的前 $i$ 个正交特征向量张成的空间。$S_i\cap c^\perp$ 中至少有一个 $i-1$ 维子空间 $L$；其上 $\rho_A=\rho_B$，所以

    \[
    \lambda_{i-1}(A)\ge\min_{0\ne x\in L}\rho_A(x)
    =\min_{0\ne x\in L}\rho_B(x)
    \ge\min_{0\ne x\in S_i}\rho_B(x)=\lambda_i(B).
    \]

    当 $\tau<0$，对 $A=B+(-\tau)cc^{\mathsf T}$ 应用正更新结论。若 $\tau\ne0$，取 $m_i=(\lambda_i(B)-\lambda_i(A))/\tau$，同下标的单调性保证 $m_i\ge0$，迹恒等式给出

    \[
    \sum_{i=1}^n(\lambda_i(B)-\lambda_i(A))
    =\operatorname{tr}(B)-\operatorname{tr}(A)=\tau.
    \]

    因此 $\sum_i m_i=1$；$\tau=0$ 时取任意一组非负、和为一的权重即可。

---

## 4. Sylvester 惯性定律

!!! success "定理（惯性定律）"

    若 $A$ 实对称，$X$ 是同阶可逆实矩阵，则 $A$ 与 $B=X^{\mathsf T}AX$ 的正、负、零特征值的个数分别相同（按重数计）。这叫作合同变换保持惯性，并不意味着保持每个特征值。

??? proof "证明（点击展开）"

    若 $\lambda_r(A)>0$，令 $L=\operatorname{span}\{q_1,\ldots,q_r\}$，取 $S=X^{-1}L$。对 $0\ne y\in S$，令 $v=Xy$，则

    \[
    \frac{y^{\mathsf T}By}{y^{\mathsf T}y}
    =\frac{v^{\mathsf T}Av}{v^{\mathsf T}v}\frac{\|Xy\|_2^2}{\|y\|_2^2}
    \ge\lambda_r(A)\sigma_{\min}(X)^2>0.
    \]

    对 $B$ 使用极小极大原理得 $\lambda_r(B)>0$。反过来由 $A=(X^{-1})^{\mathsf T}BX^{-1}$ 得同样的正特征值个数。对 $-A,-B$ 重复即得相同的负特征值个数，剩余的零特征值个数也相同。

---

## 5. 对称矩阵的幂法（6.2）

这里改按**绝对值**为特征值排序，设 $n\ge2$ 且 $|\lambda_1|>|\lambda_2|\ge\cdots\ge|\lambda_n|$。给定单位初始向量 $q^{(0)}$，重复

\[
z^{(k)}=Aq^{(k-1)},\qquad
q^{(k)}=\frac{z^{(k)}}{\|z^{(k)}\|_2},\qquad
\lambda^{(k)}=(q^{(k)})^{\mathsf T}Aq^{(k)},\qquad k=1,2,\ldots.
\]

!!! success "定理（方向误差与 Rayleigh 商误差）"

    设 $Q=[q_1,\ldots,q_n]$ 是正交特征基。取无向夹角 $\theta_k\in[0,\pi/2]$，使 $\cos\theta_k=|q_1^{\mathsf T}q^{(k)}|$，并假设 $\cos\theta_0\ne0$。令 $r=|\lambda_2/\lambda_1|$、$\Delta=\max_{2\le i\le n}|\lambda_i-\lambda_1|$。则对 $k\ge1$，

    \[
    \sin\theta_k\le \tan\theta_0\,r^k,\qquad
    |\lambda^{(k)}-\lambda_1|\le\Delta\sin^2\theta_k
    \le\Delta\tan^2\theta_0\,r^{2k}.
    \]

    由于 $\Delta\le 2\max_i|\lambda_i|=2\|A\|_2$，可用 $2\|A\|_2$ 替代误差界中的 $\Delta$。特征向量方向以 $r$ 为收敛因子，而 Rayleigh 商误差界的因子是 $r^2$。

??? proof "证明（点击展开）"

    展开 $q^{(0)}=\sum_{i=1}^n a_iq_i$，其中 $\sum_i a_i^2=1$、$|a_1|=\cos\theta_0>0$。于是所有归一化步骤均有定义，且

    \[
    q^{(k)}=\frac{A^kq^{(0)}}{\|A^kq^{(0)}\|_2}
    =\frac{\sum_i a_i\lambda_i^kq_i}{\sqrt{\sum_i a_i^2\lambda_i^{2k}}}.
    \]

    在正交基下计算垂直于 $q_1$ 的分量。分母只保留第一项给出上界：

    \[
    \sin^2\theta_k
    =1-\frac{a_1^2\lambda_1^{2k}}{\sum_i a_i^2\lambda_i^{2k}}
    =\frac{\sum_{i=2}^n a_i^2\lambda_i^{2k}}{\sum_i a_i^2\lambda_i^{2k}}
    \le\frac{1-a_1^2}{a_1^2}r^{2k}=\tan^2\theta_0\,r^{2k}.
    \]

    Rayleigh 商在正交特征基中也按平方系数加权，因此

    \[
    \lambda^{(k)}
    =\frac{\sum_i a_i^2\lambda_i^{2k+1}}{\sum_i a_i^2\lambda_i^{2k}},\qquad
    \lambda^{(k)}-\lambda_1
    =\frac{\sum_{i=2}^n(\lambda_i-\lambda_1)a_i^2\lambda_i^{2k}}
    {\sum_i a_i^2\lambda_i^{2k}}.
    \]

    取绝对值后，将每个 $|\lambda_i-\lambda_1|$ 用 $\Delta$ 控制，即得 $\Delta\sin^2\theta_k$。这解释了为何对称情形下 Rayleigh 商误差对方向误差是二阶的。

若 $\lambda_1<0$，归一化的迭代向量可能交替变号，故结论说的是直线 $\operatorname{span}\{q^{(k)}\}$ 趋于 $\operatorname{span}\{q_1\}$。Rayleigh 商不受符号影响，仍趋于 $\lambda_1$。若初始向量与 $q_1$ 正交，迭代始终无法产生这个方向的分量。

---

## 6. 课后作业

原笔记所列题号：**8.1.4、8.1.5**。
