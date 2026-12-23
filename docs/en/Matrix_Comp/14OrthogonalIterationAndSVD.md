# Lecture 14: Orthogonal Iteration, Symmetric QR Iteration, and the SVD

This lecture extends the power method from a single vector to a subspace and connects full-dimensional orthogonal iteration to QR iteration. It then reduces the singular value problem to a symmetric eigenvalue problem and derives perturbation, interlacing, and min–max results for singular values.

---

## 1. Orthogonal Iteration for Symmetric Matrices (6.2.4)

Given a real symmetric matrix $A\in\mathbb R^{n\times n}$ and $Q_0\in\mathbb R^{n\times r}$ with orthonormal columns, multiply by $A$ and take a thin QR factorization at each step:

\[
Z_k=AQ_{k-1},\qquad Z_k=Q_kR_k,\qquad k=1,2,\ldots.
\]

Let $1\le r<n$. Order the eigenvalues by decreasing magnitude and take an orthogonal eigenbasis $Q=[Q_\alpha\ Q_\beta]$, with the first $r$ columns in $Q_\alpha$.

\[
Q^{\mathsf T}AQ=D=\operatorname{diag}(D_1,D_2),\qquad
D_1=\operatorname{diag}(\lambda_1,\ldots,\lambda_r),\qquad
D_2=\operatorname{diag}(\lambda_{r+1},\ldots,\lambda_n),\qquad
|\lambda_1|\ge\cdots\ge|\lambda_n|.
\]

When $|\lambda_r|>|\lambda_{r+1}|$, the space $\mathcal D_r(A)=\operatorname{Ran}(Q_\alpha)$ is the dominant invariant subspace of dimension $r$. For equal-dimensional subspaces $\mathcal S,\mathcal T$, write $\operatorname{dist}(\mathcal S,\mathcal T)=\|P_{\mathcal S}-P_{\mathcal T}\|_2$ for the spectral norm of the difference of their orthogonal projectors.

!!! success "Theorem (Convergence bound for orthogonal iteration)"

    Assume the magnitude gap above and let $d_k=\operatorname{dist}(\mathcal D_r(A),\operatorname{Ran}(Q_k))$. If $d_0<1$, then each thin QR factorization has a full-column-rank input and, for $k\ge1$,

    \[
    d_k\le
    \left|\frac{\lambda_{r+1}}{\lambda_r}\right|^k
    \frac{d_0}{\sqrt{1-d_0^2}}.
    \]

??? proof "Proof (click to expand)"

    Set $C_k=R_kR_{k-1}\cdots R_1$. Multiply the iteration identities together and project onto the two sets of eigenvectors. With $V_k=Q_\alpha^{\mathsf T}Q_k$ and $W_k=Q_\beta^{\mathsf T}Q_k$, we obtain

    \[
    Q_kC_k=A^kQ_0,\qquad V_kC_k=D_1^kV_0,\qquad W_kC_k=D_2^kW_0.
    \]

    The equal-dimensional subspace distance formula gives $d_k=\|W_k\|_2$. The columns of $Q^{\mathsf T}Q_k$ are orthonormal, so $V_k^{\mathsf T}V_k+W_k^{\mathsf T}W_k=I_r$ and

    \[
    \sigma_{\min}(V_k)^2=1-\|W_k\|_2^2=1-d_k^2.
    \]

    Because $d_0<1$, $V_0$ is invertible, and the magnitude gap makes $D_1$ invertible. The upper eigen-coordinate block $D_1^kV_0$ of $A^kQ_0$ is therefore invertible, so $A^kQ_0$ has full column rank and $C_k$ is invertible. The first coordinate identity gives $C_k^{-1}=V_0^{-1}D_1^{-k}V_k$; substitute into the second:

    \[
    W_k=D_2^kW_0V_0^{-1}D_1^{-k}V_k.
    \]

    Using $\|V_k\|_2\le1$, $\|W_0\|_2=d_0$, $\|V_0^{-1}\|_2=(1-d_0^2)^{-1/2}$, and the spectral norm of a diagonal matrix gives

    \[
    \|W_k\|_2\le
    |\lambda_{r+1}|^k d_0(1-d_0^2)^{-1/2}|\lambda_r|^{-k}.
    \]

**Connection to the power method.** When $r=1$, write the unit starting vector as $q^{(0)}=\sum_i a_iq_i$ and let $\theta_0$ be its unsigned angle to the dominant eigendirection. Then

\[
d_0=\|[q_2,\ldots,q_n]^{\mathsf T}q^{(0)}\|_2
=\left(\sum_{i=2}^n a_i^2\right)^{1/2}=\sin\theta_0,\qquad
\frac{d_0}{\sqrt{1-d_0^2}}=\tan\theta_0.
\]

Thus $d_0<1$ means the initial vector has a nonzero component in the dominant eigendirection, and the bound reduces to the directional bound for the power method in Lecture 13.

---

## 2. From Full-Dimensional Orthogonal Iteration to Symmetric QR Iteration

For $r=n$, the full column space is always $\mathbb R^n$ and its subspace distance is zero; this does not mean the matrix has been diagonalized. To distinguish the accumulated basis $Q_k$ from the QR factor at one step, let $T_0=Q_0^{\mathsf T}AQ_0$ and $U_k=Q_{k-1}^{\mathsf T}Q_k$. From $AQ_{k-1}=Q_kR_k$ we get

\[
T_{k-1}=U_kR_k,\qquad
T_k=R_kU_k=U_k^{\mathsf T}T_{k-1}U_k=Q_k^{\mathsf T}AQ_k.
\]

This is QR iteration: factor $T_{k-1}$ and multiply the factors in reverse order. If an orthogonal similarity first reduces $A$ to upper Hessenberg form, then $T_0$ is both symmetric and upper Hessenberg, hence tridiagonal. A Hessenberg QR step preserves upper Hessenberg form, and orthogonal similarity preserves symmetry, so subsequent $T_k$ are tridiagonal as well.

Full-dimensional distance alone gives no convergence information. To use the preceding bound, track the span of the first $j$ columns of $Q_k$: the upper triangular structure of $R_k$ makes these columns correspond to orthogonal iteration of width $j$, which can be analyzed under the relevant gap and initial-overlap conditions.

---

## 3. Computing the SVD via Symmetric Eigenvalue Problems (6.3)

Let $A\in\mathbb R^{m\times n}$ and first take $m\ge n$. The objective is to find real orthogonal matrices $U,V$ such that $U^{\mathsf T}AV=\Sigma$, where $\Sigma$ is rectangular diagonal with nonnegative entries $\sigma_1,\ldots,\sigma_n$ in descending order. Write $U=[U_1\ U_2]$, with the first $n$ columns in $U_1$, and put $\Sigma_n=\operatorname{diag}(\sigma_1,\ldots,\sigma_n)$. Then

\[
\Sigma=\begin{pmatrix}\Sigma_n\\0\end{pmatrix},\qquad
V^{\mathsf T}(A^{\mathsf T}A)V=\Sigma_n^2,\qquad
U^{\mathsf T}(AA^{\mathsf T})U=\operatorname{diag}(\Sigma_n^2,0_{m-n}).
\]

Right singular vectors correspond to $A^{\mathsf T}A$ and left singular vectors to $AA^{\mathsf T}$; the matrices are $n\times n$ and $m\times m$, respectively. The identities also follow from $AV=U_1\Sigma_n$ and $A^{\mathsf T}U_1=V\Sigma_n$.

### 3.1 The Symmetric Augmented Matrix

Define the symmetric augmented matrix $S(A)$ and form an orthogonal matrix $Q$ from $U,V$:

\[
S(A)=\begin{pmatrix}0&A^{\mathsf T}\\A&0\end{pmatrix}
\in\mathbb R^{(m+n)\times(m+n)},\qquad
Q=\frac{1}{\sqrt2}
\begin{pmatrix}
 V&V&0\\
 U_1&-U_1&\sqrt2\,U_2
\end{pmatrix}.
\]

For each paired set of left and right singular vectors $u_i,v_i$, we have $Av_i=\sigma_i u_i$ and $A^{\mathsf T}u_i=\sigma_i v_i$. Thus $(v_i,u_i)/\sqrt2$ and $(v_i,-u_i)/\sqrt2$ are eigenvectors for $\sigma_i$ and $-\sigma_i$, respectively; $A^{\mathsf T}U_2=0$ gives the remaining zero eigenvectors.

\[
Q^{\mathsf T}S(A)Q=\operatorname{diag}(\Sigma_n,-\Sigma_n,0_{m-n}).
\]

This representation includes rank deficiency: a zero singular value contributes zero in both paired groups. For $m<n$, apply the same decomposition to $A^{\mathsf T}$ and swap left and right. With $p=\min(m,n)$, the augmented spectrum consists of $p$ pairs $\pm\sigma_i(A)$ and another $|m-n|$ zeros.

### 3.2 Recovering the Other Side from One Gram Matrix

For example, first orthogonally diagonalize $A^{\mathsf T}A$ to obtain $v_i$ and $\sigma_i^2$, then take nonnegative square roots. From $AV=U_1\Sigma_n$, for $\sigma_i>0$ use

\[
u_i=\frac{Av_i}{\sigma_i}.
\]

These $u_i$ are orthonormal because $(Av_i)^{\mathsf T}(Av_j)=\sigma_j^2v_i^{\mathsf T}v_j$. Do not divide when $\sigma_i=0$; complete the computed left singular vectors using an orthonormal basis of $\ker(A^{\mathsf T})$. This is an exact-arithmetic construction; explicitly forming the Gram matrix squares the nonzero singular values and can lose relative accuracy for small ones.

---

## 4. Singular Value Perturbation and Column Interlacing

!!! success "Corollary (Spectral-norm perturbation bound for singular values)"

    Let $A,E$ have the same dimensions and order the singular values in descending order. For $1\le k\le\min(m,n)$,

    \[
    |\sigma_k(A+E)-\sigma_k(A)|\le\sigma_1(E)=\|E\|_2.
    \]

??? proof "Proof (click to expand)"

    By the augmented-spectrum result, the first $\min(m,n)$ eigenvalues of $S(A)$ in descending order are exactly the singular values of $A$, including possible zeros. Also $S(A+E)=S(A)+S(E)$ and $\|S(E)\|_2=\|E\|_2$. Apply Weyl's bound to the symmetric matrices.

!!! success "Corollary (Interlacing when a column is appended)"

    Write $A_r=[a_1,\ldots,a_r]=A(:,1:r)$. Pad each singular value list with zeros to the column count when there are more columns than rows. For $r\ge2$,

    \[
    \sigma_1(A_r)\ge\sigma_1(A_{r-1})\ge\sigma_2(A_r)
    \ge\cdots\ge\sigma_{r-1}(A_{r-1})\ge\sigma_r(A_r).
    \]

??? proof "Proof (click to expand)"

    The matrix $A_{r-1}^{\mathsf T}A_{r-1}$ is the leading principal submatrix of $A_r^{\mathsf T}A_r$. Apply Cauchy interlacing for symmetric matrices and take square roots of the nonnegative eigenvalues.

---

## 5. Min–Max Characterizations of Singular Values

!!! success "Theorem (Min–max formulas for singular values)"

    Let $A\in\mathbb R^{m\times n}$ and $1\le k\le\min(m,n)$, with $L$ ranging over linear subspaces of $\mathbb R^n$. Then

    \[
    \sigma_k(A)=
    \max_{\dim L=k}\ \min_{0\ne x\in L}\frac{\|Ax\|_2}{\|x\|_2}
    =
    \min_{\dim L=n-k+1}\ \max_{0\ne x\in L}\frac{\|Ax\|_2}{\|x\|_2}.
    \]

    The second formula can also be written in bilinear form:

    \[
    \sigma_k(A)=
    \min_{\dim L=n-k+1}\ \max_{\substack{0\ne x\in L\\0\ne y\in\mathbb R^m}}
    \frac{y^{\mathsf T}Ax}{\|x\|_2\|y\|_2}.
    \]

??? proof "Proof (click to expand)"

    Use $\sigma_k(A)^2=\lambda_k(A^{\mathsf T}A)$ and apply both forms of the Courant–Fischer theorem to $A^{\mathsf T}A$. Its Rayleigh quotient is

    \[
    \frac{x^{\mathsf T}A^{\mathsf T}Ax}{x^{\mathsf T}x}
    =\frac{\|Ax\|_2^2}{\|x\|_2^2}.
    \]

    Taking square roots preserves order on the nonnegative reals and gives the two norm-quotient formulas. For the bilinear form, fix $x$ and apply Cauchy–Schwarz to get

    \[
    \max_{0\ne y\in\mathbb R^m}\frac{y^{\mathsf T}Ax}{\|y\|_2}=\|Ax\|_2.
    \]

    If $Ax\ne0$, the maximum is attained by $y=Ax$; if $Ax=0$, every nonzero $y$ gives zero. Substituting into the dual norm-quotient formula proves the result.
