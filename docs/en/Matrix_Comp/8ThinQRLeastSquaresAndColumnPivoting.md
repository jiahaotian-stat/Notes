# Lecture 8: Thin QR, Least Squares, and Column-Pivoted QR

---

## 1. Thin QR Factorization

!!! success "Theorem 4.2.3 (Uniqueness of thin QR)"

    Let $A\in\mathbb R^{m\times n}$ have full column rank, with $m\ge n$. Partitioning its full QR factors gives

    \[
    A=QR=[Q_1\ Q_2]\begin{pmatrix}R_1\\0\end{pmatrix}=Q_1R_1,\qquad Q_1^{\mathsf T}Q_1=I_n.
    \]

    If the upper triangular matrix $R_1$ is required to have positive diagonal entries, the thin QR factorization is unique. If $A^{\mathsf T}A=LL^{\mathsf T}$ is its lower triangular Cholesky factorization, then $R_1=L^{\mathsf T}$.

??? proof "Proof (click to expand)"

    Full column rank ensures $x^{\mathsf T}A^{\mathsf T}Ax=\|Ax\|_2^2>0$ for every $x\ne0$. Also,

    \[
    A^{\mathsf T}A=R_1^{\mathsf T}Q_1^{\mathsf T}Q_1R_1=R_1^{\mathsf T}R_1.
    \]

    One may flip a column of $Q_1$ and the matching row of $R_1$ together to obtain positive diagonal entries. Cholesky uniqueness fixes $R_1$, and $Q_1=AR_1^{-1}$ then fixes $Q_1$. Without the sign convention the factorization is not unique. $\square$

### 1.1 Householder QR

Proceed column by column. At step $k$, choose a reflector on coordinates $k$ through $m$ to zero the entries below the diagonal in column $k$, preserving existing zeros in earlier columns. Embedding the reflectors as $m\times m$ matrices $H_k$ gives

\[
R=H_n\cdots H_2H_1A,\qquad Q=H_1H_2\cdots H_n.
\]

In practice, store the reflector vectors and coefficients instead of forming $Q$ explicitly.

### 1.2 Classical Gram–Schmidt and Numerical Orthogonality

Let $a_k$ be column $k$ and suppose $q_1,\ldots,q_{k-1}$ are available. Classical Gram–Schmidt (CGS) computes

\[
r_{ik}=q_i^{\mathsf T}a_k\quad(i<k),\qquad z_k=a_k-\sum_{i=1}^{k-1}r_{ik}q_i,\qquad r_{kk}=\|z_k\|_2,\qquad q_k=z_k/r_{kk}.
\]

Full column rank gives $r_{kk}>0$ in exact arithmetic. Both dense algorithms have order $O(mn^2)$, or $O(n^3)$ when $m$ and $n$ are comparable; comparisons of constants depend on whether $Q$ is formed explicitly. Numerically, Householder QR generally preserves column orthogonality better.

!!! note "Rounding and orthogonality"

    Write $\widehat Q_1^{\mathsf T}\widehat Q_1=I+E$. For Householder QR, $\|E\|_2$ is typically of order unit roundoff $u$, apart from dimension factors. In Gram–Schmidt the error can grow with $\kappa_2(A)=\sigma_1(A)/\sigma_n(A)$. The linear scale in the handwritten notes illustrates condition-number amplification; more precisely, common bounds for classical GS can involve $u\kappa_2(A)^2$, while modified GS often has linear dependence.

---

## 2. Full-Column-Rank Least Squares

Consider $\min_{x\in\mathbb R^n}\|Ax-b\|_p$. For example, with $A=(1,1,1)^{\mathsf T}$ and $b=(b_1,b_2,b_3)^{\mathsf T}$, where $b_1\ge b_2\ge b_3>0$, three norms give different solutions:

\[
x_{p=1}=b_2,\qquad x_{p=2}=\frac{b_1+b_2+b_3}{3},\qquad x_{p=\infty}=\frac{b_1+b_3}{2}.
\]

These minimize the sum of absolute errors, the sum of squared errors, and the largest absolute error, respectively. Two advantages of $p=2$ are that the squared objective is differentiable and the Euclidean norm is invariant under orthogonal transformations.

### 2.1 Normal Equations

Let $x_{\rm LS}$ be the least-squares solution. In any direction $z$ and for a scalar $\alpha$, the squared objective changes according to

\[
\|A(x_{\rm LS}+\alpha z)-b\|_2^2=\|Ax_{\rm LS}-b\|_2^2+2\alpha z^{\mathsf T}A^{\mathsf T}(Ax_{\rm LS}-b)+\alpha^2\|Az\|_2^2.
\]

The linear term must vanish because $\alpha=0$ minimizes the expression in every direction. Conversely, its vanishing suffices for optimality. With full column rank the solution is unique:

\[
A^{\mathsf T}(Ax_{\rm LS}-b)=0,\qquad x_{\rm LS}=(A^{\mathsf T}A)^{-1}A^{\mathsf T}b.
\]

### 2.2 Interpretation in SVD Coordinates

Let $A=U\Sigma V^{\mathsf T}$ be the full SVD and write $y=V^{\mathsf T}x$ and $c=U^{\mathsf T}b$. Then

\[
\|Ax-b\|_2^2=\|\Sigma y-c\|_2^2=\sum_{i=1}^n(\sigma_i y_i-c_i)^2+\sum_{i=n+1}^m c_i^2.
\]

The first sum can be eliminated by taking $y_i=c_i/\sigma_i$; the second is the squared residual that cannot be eliminated by any choice of $x$.

### 2.3 Numerical Difference Between Normal Equations and QR

In floating-point arithmetic, the computed normal equations may behave like $(A^{\mathsf T}A+E)\widehat x=A^{\mathsf T}b+f$. The coefficient matrix has condition number

\[
\kappa_2(A^{\mathsf T}A)=\kappa_2(A)^2.
\]

Thus the normal equations, viewed as a linear system, suffer rounding-error amplification from squaring the condition number. For example, take $\delta=10^{-8}$:

\[
A=\begin{pmatrix}1&1\\\delta&0\\0&\delta\end{pmatrix},\qquad A^{\mathsf T}A=\begin{pmatrix}1+\delta^2&1\\1&1+\delta^2\end{pmatrix}.
\]

The singular values of $A$ are $\sqrt{2+\delta^2}$ and $\delta$. Although $A$ has full column rank, its computed Gram matrix becomes singular if $1+\delta^2$ rounds to $1$.

With QR, split $Q^{\mathsf T}b$ into its first $n$ entries $c$ and the remaining entries $d$. Then

\[
Q^{\mathsf T}b=\begin{pmatrix}c\\d\end{pmatrix},\qquad \|Ax-b\|_2^2=\|R_1x-c\|_2^2+\|d\|_2^2.
\]

Solve $R_1x_{\rm LS}=c$ by back substitution; the minimum residual norm is $\|d\|_2$. Because $\kappa_2(R_1)=\kappa_2(A)$, the triangular solve avoids squaring the condition number. The sensitivity of the full least-squares problem to data perturbations still depends on the residual, as explained next.

---

## 3. Sensitivity of Least Squares

### 3.1 Projection and Norm Identities

Let $A$ have full column rank and write $A^+=(A^{\mathsf T}A)^{-1}A^{\mathsf T}$ and $P=AA^+$. If $U_1,V$ are the left and right singular-vector matrices in the thin SVD and $\Sigma_1=\operatorname{diag}(\sigma_1,\ldots,\sigma_n)$, then

\[
A^+=V\Sigma_1^{-1}U_1^{\mathsf T},\qquad P=U_1U_1^{\mathsf T},\qquad (A^{\mathsf T}A)^{-1}=V\Sigma_1^{-2}V^{\mathsf T}.
\]

Thus $P$ is the orthogonal projector onto $\operatorname{Ran}(A)$, and $I-P$ projects onto its orthogonal complement. The SVD and the eigenvalues of the projectors give

\[
\|P\|_2=1,\qquad \|A^+\|_2=\frac1{\sigma_n(A)},\qquad \|(A^{\mathsf T}A)^{-1}\|_2=\frac1{\sigma_n(A)^2}.
\]

If $m>n$, then $\|I-P\|_2=1$; if $m=n$, then $I-P=0$.

### 3.2 Original and Perturbed Problems

Write $x=x_{\rm LS}$ and $r=b-Ax$. Let $\widehat x$ minimize $\|(A+\delta A)\widehat x-(b+\delta b)\|_2$ and write $\widehat r=(b+\delta b)-(A+\delta A)\widehat x$. Assume $b,r,x$ are nonzero and

\[
\|\delta A\|_2<\sigma_n(A),\qquad \varepsilon=\max\left\{\frac{\|\delta A\|_2}{\|A\|_2},\frac{\|\delta b\|_2}{\|b\|_2}\right\}.
\]

The perturbation condition ensures that the new coefficient matrix still has full column rank. Define the angle $\theta$, scale factor $\nu$, and condition number $\kappa$ by

\[
\sin\theta=\frac{\|r\|_2}{\|b\|_2},\qquad \cos\theta=\frac{\|Ax\|_2}{\|b\|_2},\qquad \nu=\frac{\|Ax\|_2}{\sigma_n(A)\|x\|_2},\qquad \kappa=\kappa_2(A).
\]

Because $Ax\perp r$, these sine and cosine values correspond to the same $\theta\in(0,\pi/2)$. The singular-value bounds give $1\le\nu\le\kappa$.

!!! success "Theorem 4.3.1 (First-order bounds for the solution and residual)"

    \[
    \frac{\|\widehat x-x\|_2}{\|x\|_2}\le\varepsilon\left\{\frac{\nu}{\cos\theta}+\kappa(1+\nu\tan\theta)\right\}+O(\varepsilon^2).
    \]

    \[
    \frac{\|\widehat r-r\|_2}{\|r\|_2}\le\varepsilon\left\{\frac1{\sin\theta}+\kappa\left(1+\frac1{\nu\tan\theta}\right)\right\}+O(\varepsilon^2).
    \]

    The remainder is second order for the fixed original problem.

??? proof "Proof by differentiating the normal equations (click to expand)"

    If $\varepsilon>0$, set $E=\delta A/\varepsilon$ and $f=\delta b/\varepsilon$, so $\|E\|_2\le\|A\|_2$ and $\|f\|_2\le\|b\|_2$. Along $A(t)=A+tE$ and $b(t)=b+tf$, the normal equations define a smooth solution $x(t)$ with $x(0)=x$ and $x(\varepsilon)=\widehat x$. Differentiation at zero gives

    \[
    A^{\mathsf T}A\,x'(0)=A^{\mathsf T}(f-Ex)+E^{\mathsf T}r.
    \]

    \[
    x'(0)=A^+f-A^+Ex+(A^{\mathsf T}A)^{-1}E^{\mathsf T}r.
    \]

    Using the preceding norm identities, and writing $\sigma_n=\sigma_n(A)$, gives

    \[
    \|x'(0)\|_2\le\frac{\|b\|_2}{\sigma_n}+\frac{\|A\|_2\|x\|_2}{\sigma_n}+\frac{\|A\|_2\|r\|_2}{\sigma_n^2}.
    \]

    Dividing by $\|x\|_2$ gives $\nu/\cos\theta$, $\kappa$, and $\kappa\nu\tan\theta$, respectively. Together with $\widehat x-x=\varepsilon x'(0)+O(\varepsilon^2)$ this gives the first bound.

    Differentiate $r(t)=b(t)-A(t)x(t)$ and substitute $x'(0)$:

    \[
    r'(0)=f-Ex-Ax'(0)=(I-P)(f-Ex)-(A^+)^{\mathsf T}E^{\mathsf T}r.
    \]

    Consequently,

    \[
    \frac{\|r'(0)\|_2}{\|r\|_2}\le\frac{\|b\|_2}{\|r\|_2}+\frac{\|A\|_2\|x\|_2}{\|r\|_2}+\frac{\|A\|_2}{\sigma_n}.
    \]

    These terms are $1/\sin\theta$, $\kappa/(\nu\tan\theta)$, and $\kappa$, respectively. Use $\widehat r-r=\varepsilon r'(0)+O(\varepsilon^2)$ for the second bound. Both bounds are immediate if $\varepsilon=0$. $\square$

!!! note "How to interpret the two bounds"

    For example, when $\theta=\pi/4$, $\sin\theta=\cos\theta=1/\sqrt2$ and $\tan\theta=1$. Since $1\le\nu\le\kappa$, the first-order relative solution error can contain an $\varepsilon\kappa^2$ term, whereas the first-order relative residual error is bounded by $O(\varepsilon\kappa)$. Thus avoiding the Gram matrix with QR does not remove sensitivity inherent in the least-squares problem itself.

---

## 4. Rank Deficiency and Column-Pivoted QR

Ordinary QR need not put all independent directions first when the matrix is rank deficient. For example, take orthonormal $q_1,\ldots,q_4$ and consider

\[
A=[q_1\ q_2\ q_3\ q_4]\begin{pmatrix}1&1&1&1\\0&0&1&1\\0&0&0&1\\0&0&0&1\end{pmatrix}.
\]

Here $\operatorname{rank}(A)=3$, but $\operatorname{Ran}(A)=\operatorname{span}\{q_1,q_2,q_3+q_4\}$ rather than $\operatorname{span}\{q_1,q_2,q_3\}$. The original column order can encounter a dependent column before all independent directions have been found.

### 4.1 Selecting Pivots and Updating Trailing Column Norms

After $k-1$ steps, write the transformed matrix as

\[
R^{(k-1)}=\begin{pmatrix}R_{11}^{(k-1)}&R_{12}^{(k-1)}\\0&R_{22}^{(k-1)}\end{pmatrix},\qquad R_{22}^{(k-1)}=[z_k\ \cdots\ z_n].
\]

Choose a column $z_p$ of maximum Euclidean norm in the trailing block, move it into column $k$ with a column swap $\Pi_k$, then use a Householder reflector $H_k$ to zero entries below its diagonal:

\[
p\in\operatorname*{arg\,max}_{j\ge k}\|z_j\|_2,\qquad R^{(k)}=H_kR^{(k-1)}\Pi_k.
\]

For another trailing column, if the orthogonal transformation sends $z$ to $(\alpha,w^{\mathsf T})^{\mathsf T}$, norm preservation gives the update for the remaining part:

\[
\|w\|_2^2=\|z\|_2^2-\alpha^2.
\]

### 4.2 Block Form Revealing the Rank

In exact arithmetic, if $A$ has rank $r$, the first $r$ steps can choose nonzero pivots and the trailing block then vanishes. Let $\Pi=\Pi_1\cdots\Pi_r$ be the accumulated column permutation. Then

\[
Q^{\mathsf T}A\Pi=\begin{pmatrix}R_{11}&R_{12}\\0&0\end{pmatrix},
\]

Here $R_{11}\in\mathbb R^{r\times r}$ is nonsingular and upper triangular. Hence the first $r$ columns of $Q$ span $\operatorname{Ran}(A)$. In floating-point arithmetic a tolerance is needed to decide when the trailing block is sufficiently small; exact zero is not a practical criterion.

---

## 5. Homework

Exercises listed in the notes: P5.2.6, P5.3.1, and P5.3.2.
