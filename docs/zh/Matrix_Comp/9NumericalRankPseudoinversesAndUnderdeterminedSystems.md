# 第九节：数值秩、伪逆与欠定系统

---

## 1. 数值秩与列主元 QR（4.4.2）

列主元 QR 进行到第 $k$ 步时，设累计列置换为 $\Pi$，计算结果满足

\[
\widehat R^{(k)}=\begin{pmatrix}\widehat R_{11}^{(k)}&\widehat R_{12}^{(k)}\\0&\widehat R_{22}^{(k)}\end{pmatrix},\qquad Q\widehat R^{(k)}=A\Pi+E,\qquad \|E\|_2\le\varepsilon_2\|A\|_2.
\]

若 $\|\widehat R_{22}^{(k)}\|_2\le\varepsilon_1\|A\|_2$，可停止并以 $k$ 作为数值秩候选。这说明第 $k+1$ 个奇异值很小；要断言阈值意义下的秩恰好为 $k$，还须确认前 $k$ 个方向没有被同一阈值截掉。

??? proof "尾块给出的奇异值界（点击展开）"

    令 $B$ 为将 $\widehat R^{(k)}$ 的尾块置零后得到的矩阵，则 $\operatorname{rank}(B)\le k$。由 Eckart–Young 定理，

    \[
    \sigma_{k+1}(\widehat R^{(k)})=\min_{\operatorname{rank}(C)\le k}\|\widehat R^{(k)}-C\|_2\le\|\widehat R_{22}^{(k)}\|_2.
    \]

    正交变换和置换保持奇异值，且奇异值的扰动不超过 $\|E\|_2$，故

    \[
    \sigma_{k+1}(A)\le\sigma_{k+1}(\widehat R^{(k)})+\|E\|_2\le(\varepsilon_1+\varepsilon_2)\|A\|_2.
    \]

---

## 2. 完全正交分解（4.4.3）

设 $A\in\mathbb R^{m\times n}$ 的精确秩为 $r>0$。列主元 QR 给出

\[
Q^{\mathsf T}A\Pi=\begin{pmatrix}R_{11}&R_{12}\\0&0\end{pmatrix},\qquad R_{11}\in\mathbb R^{r\times r}.
\]

再对上部行块的转置作完整 QR：取正交矩阵 $Z\in\mathbb R^{n\times n}$，使

\[
Z^{\mathsf T}\begin{pmatrix}R_{11}^{\mathsf T}\\R_{12}^{\mathsf T}\end{pmatrix}=\begin{pmatrix}T_{11}^{\mathsf T}\\0\end{pmatrix}.
\]

取 $V=\Pi Z$，得到完全正交分解，其中 $T_{11}$ 是可逆下三角矩阵：

\[
Q^{\mathsf T}AV=T=\begin{pmatrix}T_{11}&0\\0&0\end{pmatrix},\qquad A=QTV^{\mathsf T}.
\]

写 $Q=[Q_1\ Q_2]$、$V=[V_1\ V_2]$，其中 $Q_1,V_1$ 各取前 $r$ 列。列空间由 $Q_1$ 张成，零空间由 $V_2=\Pi Z(:,r+1:n)$ 张成；后一个基必须包含列置换。

---

## 3. 秩亏最小二乘与最小范数解（4.4.4–4.4.5）

考虑 $\min_x\|Ax-b\|_2$，其中 $r=\operatorname{rank}(A)<\min(m,n)$。若 $x$ 是最优解、$z\in\ker(A)$，则 $x+z$ 也是最优解。反过来，任意两个最优解的差都在零空间内，因为二者都满足正规方程。

!!! success "引理（解集凸，最小范数解唯一）"

    最小二乘解集非空且闭，在其中恰有一个二范数最小的解。

??? proof "证明（点击展开）"

    将 $b$ 投影到 $\operatorname{Ran}(A)$ 可得最佳拟合值，因此解集非空；它是一个闭仿射集。也可由三角不等式直接验证凸性：若 $x_1,x_2$ 的残差范数均为最优值 $\rho$，对 $s\in[0,1]$ 有

    \[
    \|A(sx_1+(1-s)x_2)-b\|_2\le s\rho+(1-s)\rho=\rho.
    \]

    由于平方范数的下水平集有界，最小值可以取得。若两个不同的解均达到最小范数，则其中点仍为最小二乘解，但平方范数严格更小，矛盾。$\square$

### 3.1 用完全正交分解求解

设 $V^{\mathsf T}x=(u^{\mathsf T},y^{\mathsf T})^{\mathsf T}$、$Q^{\mathsf T}b=(c^{\mathsf T},d^{\mathsf T})^{\mathsf T}$，其中 $u,c$ 均有 $r$ 个分量。则

\[
\|Ax-b\|_2^2=\|TV^{\mathsf T}x-Q^{\mathsf T}b\|_2^2=\|T_{11}u-c\|_2^2+\|d\|_2^2.
\]

最优时 $u=T_{11}^{-1}c$，$y$ 任意；由于 $\|x\|_2^2=\|u\|_2^2+\|y\|_2^2$，最小范数解取 $y=0$：

\[
x_{\min}=V\begin{pmatrix}T_{11}^{-1}c\\0\end{pmatrix}.
\]

### 3.2 SVD、伪逆与 Moore–Penrose 条件

设完整 SVD 为 $A=U\Sigma V^{\mathsf T}$，$\Sigma_r=\operatorname{diag}(\sigma_1,\ldots,\sigma_r)$ 包含全部正奇异值。将这些奇异值取倒数，保留零块并转置矩形形状，得到 $\Sigma^+\in\mathbb R^{n\times m}$，从而

\[
A^+=V\Sigma^+U^{\mathsf T},\qquad x_{\min}=A^+b=V\begin{pmatrix}\Sigma_r^{-1}U_1^{\mathsf T}b\\0\end{pmatrix},
\]

其中 $U_1$ 取 $U$ 的前 $r$ 列。如果 $A=0$，则 $A^+=0$ 且最小范数解为零。$A^+$ 是满足以下四个 Moore–Penrose 条件的唯一矩阵 $X$：

\[
AXA=A,\qquad XAX=X,\qquad(AX)^{\mathsf T}=AX,\qquad(XA)^{\mathsf T}=XA.
\]

??? proof "存在性与唯一性（点击展开）"

    SVD 公式直接满足四式。对任意满足四式的 $X$，令 $Y=V^{\mathsf T}XU$ 并按秩 $r$ 分块。由 $\Sigma Y\Sigma=\Sigma$ 得到 $Y_{11}=\Sigma_r^{-1}$；由 $\Sigma Y$ 和 $Y\Sigma$ 对称得到 $Y_{12}=0$、$Y_{21}=0$；最后由 $Y\Sigma Y=Y$ 得 $Y_{22}=0$。故只能有 $X=A^+$。$\square$

### 3.3 伪逆对秩变化的敏感性

令 $B=A+\delta A$。原笔记给出 Frobenius 范数扰动界

\[
\|B^+-A^+\|_F\le 2\|\delta A\|_F\max\{\|A^+\|_2^2,\|B^+\|_2^2\}.
\]

该界的右端包含扰动后的伪逆范数。若新出现了很小的非零奇异值，伪逆可能剧变。例如对 $\epsilon\ne0$，

\[
A=\begin{pmatrix}1&0\\0&0\\0&0\end{pmatrix},\qquad B=\begin{pmatrix}1&0\\0&\epsilon\\0&0\end{pmatrix},\qquad A^+=\begin{pmatrix}1&0&0\\0&0&0\end{pmatrix},\qquad B^+=\begin{pmatrix}1&0&0\\0&1/\epsilon&0\end{pmatrix}.
\]

虽然 $\|\delta A\|_2=|\epsilon|\to0$，但 $\|B^+-A^+\|_2=1/|\epsilon|\to\infty$。

---

## 4. 欠定系统（4.5）

设 $Ax=b$，其中 $A\in\mathbb R^{m\times n}$、$b\in\mathbb R^m$、$m<n$。有解当且仅当 $\operatorname{rank}(A)=\operatorname{rank}([A\ b])$。一旦有解，由于 $\dim\ker(A)\ge n-m>0$，解有无穷多个，但最小范数解唯一。若 $A$ 满行秩，则对每个 $b$ 都有解。

### 4.1 对 $A$ 做列主元 QR：得到一个特解

假设 $A$ 满行秩，写 $Q^{\mathsf T}A\Pi=[R_1\ R_2]$，$R_1$ 为可逆的 $m\times m$ 上三角矩阵。令 $\Pi^{\mathsf T}x=(z_1^{\mathsf T},z_2^{\mathsf T})^{\mathsf T}$，则

\[
R_1z_1+R_2z_2=Q^{\mathsf T}b,\qquad x_{\rm part}=\Pi\begin{pmatrix}R_1^{-1}Q^{\mathsf T}b\\0\end{pmatrix}.
\]

第二式由设定 $z_2=0$ 得到。这给出一个特解，但不一定是最小范数解。

### 4.2 对 $A^{\mathsf T}$ 做 QR：得到最小范数解

若 $A$ 满行秩，则可写 $A^{\mathsf T}=Q\binom{R_1}{0}$，其中 $Q$ 为 $n\times n$ 正交矩阵，$R_1$ 为 $m\times m$ 非奇异上三角矩阵。令 $Q^{\mathsf T}x=(z_1^{\mathsf T},z_2^{\mathsf T})^{\mathsf T}$。等式约束只固定 $R_1^{\mathsf T}z_1=b$，而 $\|x\|_2^2=\|z_1\|_2^2+\|z_2\|_2^2$，故最优时 $z_2=0$：

\[
x_{\min}=Q\begin{pmatrix}R_1^{-\mathsf T}b\\0\end{pmatrix}=A^{\mathsf T}(AA^{\mathsf T})^{-1}b=A^+b.
\]

其中第二个等号来自 $AA^{\mathsf T}=R_1^{\mathsf T}R_1$。注意区分满行秩的 $A^+=A^{\mathsf T}(AA^{\mathsf T})^{-1}$ 与满列秩的 $A^+=(A^{\mathsf T}A)^{-1}A^{\mathsf T}$。

---

## 5. 欠定系统的扰动（4.5.2）

!!! success "定理（最小范数解的一阶相对扰动界）"

    设 $A\in\mathbb R^{m\times n}$ 满行秩、$m\le n$，且 $b\ne0$。设 $x,\widehat x$ 分别是 $Ax=b$ 与 $(A+\delta A)\widehat x=b+\delta b$ 的最小范数解。若 $\|\delta A\|_2<\sigma_m(A)$，记

    \[
    \varepsilon_A=\frac{\|\delta A\|_2}{\|A\|_2},\qquad \varepsilon_b=\frac{\|\delta b\|_2}{\|b\|_2},\qquad \varepsilon=\max\{\varepsilon_A,\varepsilon_b\}.
    \]

    \[
    \frac{\|\widehat x-x\|_2}{\|x\|_2}\le\kappa_2(A)\bigl[\min\{1,n-m\}+1\bigr]\varepsilon_A+\kappa_2(A)\varepsilon_b+O(\varepsilon^2).
    \]

    记 $\kappa_2(A)=\|A\|_2/\sigma_m(A)$。进一步用 $\varepsilon$ 统一控制，可得原笔记中的系数 $\min\{2,n-m+1\}+1$。

??? proof "沿扰动路径求导（点击展开）"

    若 $\varepsilon>0$，令 $E=\delta A/\varepsilon$、$f=\delta b/\varepsilon$，并设 $A(t)=A+tE$、$b(t)=b+tf$。路径上 $A(t)$ 保持满行秩。令 $F(t)=[A(t)A(t)^{\mathsf T}]^{-1}b(t)$，则 $x(t)=A(t)^{\mathsf T}F(t)$，且 $x(0)=x$、$x(\varepsilon)=\widehat x$。

    对 $A(t)A(t)^{\mathsf T}F(t)=b(t)$ 在零点求导，得到

    \[
    F'(0)=(AA^{\mathsf T})^{-1}\bigl[f-(EA^{\mathsf T}+AE^{\mathsf T})F(0)\bigr].
    \]

    再对 $x(t)=A(t)^{\mathsf T}F(t)$ 求导，得到

    \[
    x'(0)=(I-A^+A)E^{\mathsf T}F(0)+A^+(f-Ex).
    \]

    由于 $x=A^{\mathsf T}F(0)$，有 $\|F(0)\|_2\le\|x\|_2/\sigma_m(A)$；由于 $b=Ax$，有 $\|b\|_2\le\|A\|_2\|x\|_2$。此外，$I-A^+A$ 是到 $\ker(A)$ 的正交投影，因此其范数等于 $\min\{1,n-m\}$，且 $\|A^+\|_2=1/\sigma_m(A)$。代入导数式，

    \[
    \frac{\|x'(0)\|_2}{\|x\|_2}\le\frac{(\min\{1,n-m\}+1)\|E\|_2}{\sigma_m(A)}+\frac{\|f\|_2\|A\|_2}{\sigma_m(A)\|b\|_2}.
    \]

    由 $x(\varepsilon)-x(0)=\varepsilon x'(0)+O(\varepsilon^2)$ 即得结论；无扰动时显然成立。$\square$

---

## 6. 作业

原笔记所列习题：P5.5.1、P5.5.2。
