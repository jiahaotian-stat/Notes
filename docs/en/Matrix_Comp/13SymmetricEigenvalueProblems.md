# Lecture 13: Symmetric Eigenvalue Problems, Spectral Perturbations, and the Power Method

This lecture begins Chapter 6 of the textbook. We use the symmetric spectral decomposition and Rayleigh quotient to characterize eigenvalues, derive perturbation bounds, interlacing, and the law of inertia, and then analyze the convergence rate of the power method for symmetric matrices.

---

## 1. Symmetric Spectral Decomposition and the Min–Max Theorem (6.1)

!!! success "Theorem (Symmetric Schur decomposition)"

    If $A\in\mathbb R^{n\times n}$ is real symmetric, then there exists a real orthogonal matrix $Q=[q_1,\ldots,q_n]$ such that

    \[
    Q^{\mathsf T}AQ=\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_n),
    \qquad Aq_i=\lambda_iq_i.
    \]

    With the eigenvalues ordered algebraically as $\lambda_1\ge\cdots\ge\lambda_n$,

    \[
    \|A\|_2=\max_{1\le i\le n}|\lambda_i|=\max\{|\lambda_1|,|\lambda_n|\}.
    \]

??? proof "Proof (click to expand)"

    Every eigenvalue of a real symmetric matrix is real. The upper triangular factor in a real Schur decomposition of $A$ is still symmetric and hence diagonal. Orthogonal invariance of the spectral norm makes it equal to the largest eigenvalue magnitude.

For $y\ne0$, define the **Rayleigh quotient**. If $y=\sum_{i=1}^n a_iq_i$, it is an average of the eigenvalues with squared coefficients as weights:

\[
\rho_A(y)=\frac{y^{\mathsf T}Ay}{y^{\mathsf T}y}
=\frac{\sum_{i=1}^n\lambda_i a_i^2}{\sum_{i=1}^n a_i^2}.
\]

For example, on the line $S=\operatorname{span}\{q_1\}$, every nonzero vector has quotient $\lambda_1$. On any line $S=\operatorname{span}\{y\}$, the quotient is constant and equals $\rho_A(y)\le\lambda_1$.

!!! success "Theorem (Courant–Fischer min–max principle)"

    For the eigenvalues ordered in descending order,

    \[
    \lambda_k(A)=\max_{\dim S=k}\ \min_{0\ne y\in S}\rho_A(y),
    \qquad k=1,\ldots,n,
    \]

    where $S$ ranges over linear subspaces of $\mathbb R^n$. The equivalent dual form is

    \[
    \lambda_k(A)=\min_{\dim S=n-k+1}\ \max_{0\ne y\in S}\rho_A(y).
    \]

??? proof "Proof (click to expand)"

    Take $S_*=\operatorname{span}\{q_1,\ldots,q_k\}$. All Rayleigh quotients there are at least $\lambda_k$, with equality at $q_k$. Conversely, for any $k$-dimensional subspace $S$, the inequality $k+(n-k+1)>n$ ensures that $S$ intersects $\operatorname{span}\{q_k,\ldots,q_n\}$ in a nonzero vector $z$. Its quotient is at most $\lambda_k$, so the minimum on $S$ is at most $\lambda_k$. Apply the same result to $-A$ to obtain the dual form.

---

## 2. Perturbation Bounds for Symmetric Eigenvalues

!!! success "Theorem (Hoffman–Wielandt inequality)"

    If $A$ and $B=A+E$ are real symmetric and their eigenvalues are paired in descending order, then

    \[
    \sum_{i=1}^n\bigl(\lambda_i(B)-\lambda_i(A)\bigr)^2\le\|E\|_F^2.
    \]

??? proof "Proof by traces and rearrangement (click to expand)"

    Write $A=Q_A\operatorname{diag}(\alpha_i)Q_A^{\mathsf T}$ and $B=Q_B\operatorname{diag}(\beta_i)Q_B^{\mathsf T}$. Set $W=Q_A^{\mathsf T}Q_B$. Since $W$ is orthogonal, $P=(w_{ij}^2)$ is doubly stochastic: its entries are nonnegative and every row and column sums to one. By the convex-combination representation of a doubly stochastic matrix in terms of permutation matrices and the rearrangement inequality,

    \[
    \operatorname{tr}(AB)=\sum_{i,j}\alpha_i\beta_jw_{ij}^2
    \le\sum_i\alpha_i\beta_i.
    \]

    Substitute this into the following identity to obtain the bound:

    \[
    \|A-B\|_F^2=\sum_i\alpha_i^2+\sum_i\beta_i^2-2\operatorname{tr}(AB).
    \]

??? proof "The path argument from the notes (click to expand)"

    Along $A(t)=A+tE$, let $D(t)$ be the diagonal matrix of ordered eigenvalues. The Weyl bound below makes each ordered eigenvalue curve Lipschitz, hence absolutely continuous and differentiable almost everywhere. For a simple eigenvalue, differentiating the eigenvalue equation gives $\lambda_i'(t)=q_i(t)^{\mathsf T}Eq_i(t)$. At a repeated eigenvalue, choose an orthonormal basis of its eigenspace that diagonalizes the compression of $E$; wherever all ordered eigenvalues are differentiable, the derivatives in that cluster are the eigenvalues of this compression.

    To see the repeated-eigenvalue claim directly, project the eigenvalue equations for the orthonormal eigenvectors in the cluster at $A(t+h)$ into the corresponding eigenspace of $A(t)$. Subtract the original eigenvalue term, divide by $h$, and let $h\to0$. Along a convergent subsequence, the limiting eigenvectors form an orthonormal basis of that eigenspace, and the projected equations become the eigenvalue equations of the compression.

    Thus almost everywhere an orthogonal eigenbasis $Q(t)$ can be chosen such that $D'(t)=\operatorname{diag}(Q(t)^{\mathsf T}EQ(t))$, where the right side retains only the diagonal part. The triangle inequality for integrals gives

    \[
    \|D(1)-D(0)\|_F
    \le\int_0^1\|D'(t)\|_F\,dt
    \le\int_0^1\|Q(t)^{\mathsf T}EQ(t)\|_F\,dt=\|E\|_F.
    \]

!!! success "Theorem (Weyl perturbation bound)"

    For real symmetric matrices $A,E$ and eigenvalues ordered in descending order,

    \[
    \lambda_k(A)+\lambda_n(E)\le\lambda_k(A+E)
    \le\lambda_k(A)+\lambda_1(E),\qquad k=1,\ldots,n.
    \]

    In particular, $|\lambda_k(A+E)-\lambda_k(A)|\le\|E\|_2$.

??? proof "Proof (click to expand)"

    For every nonzero $y$, we have $\rho_{A+E}(y)=\rho_A(y)+\rho_E(y)$ and $\lambda_n(E)\le\rho_E(y)\le\lambda_1(E)$. Minimize on each $k$-dimensional subspace and then maximize over such subspaces to get both bounds. Alternatively, prove the upper bound first, then write $B=A+E$ and apply it to $A=B-E$ using $\lambda_1(-E)=-\lambda_n(E)$ to derive the lower bound.

---

## 3. Spectral Interlacing for Principal Submatrices and Rank-One Updates

!!! success "Theorem (Cauchy interlacing)"

    Let $A\in\mathbb R^{n\times n}$ be real symmetric and $B=A(1:m,1:m)$ its leading principal submatrix of order $m$, with eigenvalues $\beta_1\ge\cdots\ge\beta_m$. Then

    \[
    \lambda_i(A)\ge\beta_i\ge\lambda_{i+n-m}(A),\qquad i=1,\ldots,m.
    \]

    In particular, writing $A_r=A(1:r,1:r)$, consecutive leading principal submatrices satisfy

    \[
    \lambda_1(A_{r+1})\ge\lambda_1(A_r)\ge\lambda_2(A_{r+1})\ge\cdots
    \ge\lambda_r(A_{r+1})\ge\lambda_r(A_r)\ge\lambda_{r+1}(A_{r+1}).
    \]

??? proof "Proof (click to expand)"

    Write $A=\begin{pmatrix}B&X\\X^{\mathsf T}&Z\end{pmatrix}$ and let $M=\{(w,0):w\in\mathbb R^m\}$ be the coordinate subspace. For $w\ne0$, the zero-padded vector satisfies $\rho_A((w,0))=\rho_B(w)$.

    To prove the upper bound, let $V=\operatorname{span}\{q_i,\ldots,q_n\}$ be the trailing eigenspace span of $A$, and let $\widehat W$ be the span of the first $i$ eigenvectors of $B$ padded with zeros. The dimensions sum to $n+1$, so there is a nonzero common vector $z=(w,0)$, and

    \[
    \beta_i\le\rho_B(w)=\rho_A(z)\le\lambda_i(A).
    \]

    Next take $V=\operatorname{span}\{q_1,\ldots,q_{i+n-m}\}$ and let the new $\widehat W$ be spanned by the eigenvectors of $B$ numbered from $i$ through $m$, padded with zeros. Again the dimensions sum to $n+1$, and a common vector $z=(w,0)$ satisfies

    \[
    \lambda_{i+n-m}(A)\le\rho_A(z)=\rho_B(w)\le\beta_i.
    \]

    In the ascending convention used in the notes' proof, write the two lists as $\lambda_i^\uparrow(A)$ and $\beta_i^\uparrow$. The same result is $\lambda_i^\uparrow(A)\le\beta_i^\uparrow\le\lambda_{i+n-m}^\uparrow(A)$.

**Three-by-three example.** Take the following matrix and its leading two-by-two principal submatrix:

\[
A=\begin{pmatrix}1&2&3\\2&5&4\\3&4&6\end{pmatrix},
\qquad B=\begin{pmatrix}1&2\\2&5\end{pmatrix},
\qquad \lambda_1(A)\ge\beta_1\ge\lambda_2(A)\ge\beta_2\ge\lambda_3(A).
\]

!!! success "Theorem (Symmetric rank-one update)"

    Let $B=A+\tau cc^{\mathsf T}$, where $A$ is real symmetric, $c\in\mathbb R^n$, and $\|c\|_2=1$. Continue to order eigenvalues in descending order. If $\tau>0$, then

    \[
    \lambda_i(A)\le\lambda_i(B)\quad(1\le i\le n),\qquad
    \lambda_i(B)\le\lambda_{i-1}(A)\quad(2\le i\le n).
    \]

    If $\tau<0$, then

    \[
    \lambda_i(B)\le\lambda_i(A)\quad(1\le i\le n),\qquad
    \lambda_{i+1}(A)\le\lambda_i(B)\quad(1\le i<n).
    \]

    For any $\tau\in\mathbb R$, there are $m_i\ge0$ with $\sum_i m_i=1$ such that $\lambda_i(B)=\lambda_i(A)+\tau m_i$.

??? proof "Proof (click to expand)"

    If $\tau>0$, then $\rho_B(x)=\rho_A(x)+\tau(c^{\mathsf T}x)^2/(x^{\mathsf T}x)\ge\rho_A(x)$, so the min–max principle gives the same-index lower bound. For $i\ge2$, let $S_i$ be the span of the first $i$ orthonormal eigenvectors of $B$. The intersection $S_i\cap c^\perp$ contains a subspace $L$ of dimension $i-1$, on which $\rho_A=\rho_B$. Thus

    \[
    \lambda_{i-1}(A)\ge\min_{0\ne x\in L}\rho_A(x)
    =\min_{0\ne x\in L}\rho_B(x)
    \ge\min_{0\ne x\in S_i}\rho_B(x)=\lambda_i(B).
    \]

    If $\tau<0$, apply the positive-update result to $A=B+(-\tau)cc^{\mathsf T}$. For $\tau\ne0$, set $m_i=(\lambda_i(B)-\lambda_i(A))/\tau$. Monotonicity at each index gives $m_i\ge0$, and the trace identity gives

    \[
    \sum_{i=1}^n(\lambda_i(B)-\lambda_i(A))
    =\operatorname{tr}(B)-\operatorname{tr}(A)=\tau.
    \]

    Thus $\sum_i m_i=1$. When $\tau=0$, any nonnegative weights summing to one will do.

---

## 4. Sylvester's Law of Inertia

!!! success "Theorem (Law of inertia)"

    If $A$ is real symmetric and $X$ is an invertible real matrix of the same order, then $A$ and $B=X^{\mathsf T}AX$ have the same numbers of positive, negative, and zero eigenvalues, counted with multiplicity. Congruence preserves inertia, not necessarily the individual eigenvalues.

??? proof "Proof (click to expand)"

    If $\lambda_r(A)>0$, let $L=\operatorname{span}\{q_1,\ldots,q_r\}$ and take $S=X^{-1}L$. For $0\ne y\in S$, set $v=Xy$. Then

    \[
    \frac{y^{\mathsf T}By}{y^{\mathsf T}y}
    =\frac{v^{\mathsf T}Av}{v^{\mathsf T}v}\frac{\|Xy\|_2^2}{\|y\|_2^2}
    \ge\lambda_r(A)\sigma_{\min}(X)^2>0.
    \]

    The min–max principle for $B$ gives $\lambda_r(B)>0$. Conversely, use $A=(X^{-1})^{\mathsf T}BX^{-1}$ to obtain equality of the positive counts. Repeat for $-A,-B$ to obtain equality of the negative counts; the remaining zero counts must also agree.

---

## 5. The Power Method for Symmetric Matrices (6.2)

Here the eigenvalues are ordered by **magnitude**. Assume $n\ge2$ and $|\lambda_1|>|\lambda_2|\ge\cdots\ge|\lambda_n|$. Starting from a unit vector $q^{(0)}$, repeat

\[
z^{(k)}=Aq^{(k-1)},\qquad
q^{(k)}=\frac{z^{(k)}}{\|z^{(k)}\|_2},\qquad
\lambda^{(k)}=(q^{(k)})^{\mathsf T}Aq^{(k)},\qquad k=1,2,\ldots.
\]

!!! success "Theorem (Directional and Rayleigh quotient errors)"

    Let $Q=[q_1,\ldots,q_n]$ be an orthogonal eigenbasis. Define the unsigned angle $\theta_k\in[0,\pi/2]$ by $\cos\theta_k=|q_1^{\mathsf T}q^{(k)}|$, and assume $\cos\theta_0\ne0$. Put $r=|\lambda_2/\lambda_1|$ and $\Delta=\max_{2\le i\le n}|\lambda_i-\lambda_1|$. Then for $k\ge1$,

    \[
    \sin\theta_k\le \tan\theta_0\,r^k,\qquad
    |\lambda^{(k)}-\lambda_1|\le\Delta\sin^2\theta_k
    \le\Delta\tan^2\theta_0\,r^{2k}.
    \]

    Since $\Delta\le 2\max_i|\lambda_i|=2\|A\|_2$, the error bound can use $2\|A\|_2$ in place of $\Delta$. The directional error bound has factor $r$, whereas the Rayleigh quotient error bound has factor $r^2$.

??? proof "Proof (click to expand)"

    Expand $q^{(0)}=\sum_{i=1}^n a_iq_i$, where $\sum_i a_i^2=1$ and $|a_1|=\cos\theta_0>0$. Then each normalization is well defined, and

    \[
    q^{(k)}=\frac{A^kq^{(0)}}{\|A^kq^{(0)}\|_2}
    =\frac{\sum_i a_i\lambda_i^kq_i}{\sqrt{\sum_i a_i^2\lambda_i^{2k}}}.
    \]

    Compute the component perpendicular to $q_1$ in the orthogonal basis. Keeping only the first term in the denominator gives an upper bound:

    \[
    \sin^2\theta_k
    =1-\frac{a_1^2\lambda_1^{2k}}{\sum_i a_i^2\lambda_i^{2k}}
    =\frac{\sum_{i=2}^n a_i^2\lambda_i^{2k}}{\sum_i a_i^2\lambda_i^{2k}}
    \le\frac{1-a_1^2}{a_1^2}r^{2k}=\tan^2\theta_0\,r^{2k}.
    \]

    The Rayleigh quotient is also weighted by the squared coefficients in the orthogonal eigenbasis, so

    \[
    \lambda^{(k)}
    =\frac{\sum_i a_i^2\lambda_i^{2k+1}}{\sum_i a_i^2\lambda_i^{2k}},\qquad
    \lambda^{(k)}-\lambda_1
    =\frac{\sum_{i=2}^n(\lambda_i-\lambda_1)a_i^2\lambda_i^{2k}}
    {\sum_i a_i^2\lambda_i^{2k}}.
    \]

    Take absolute values and bound each $|\lambda_i-\lambda_1|$ by $\Delta$ to obtain $\Delta\sin^2\theta_k$. This explains why the Rayleigh quotient error is second order in the directional error for a symmetric matrix.

If $\lambda_1<0$, the normalized iterates may alternate in sign, so convergence concerns the line $\operatorname{span}\{q^{(k)}\}$ approaching $\operatorname{span}\{q_1\}$. The Rayleigh quotient is unaffected by sign and still converges to $\lambda_1$. If the starting vector is orthogonal to $q_1$, the iteration cannot create a component in that direction.

---

## 6. Homework

Exercise numbers listed in the notes: **8.1.4 and 8.1.5**.
