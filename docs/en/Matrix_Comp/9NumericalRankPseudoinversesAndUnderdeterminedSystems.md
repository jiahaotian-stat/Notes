# Lecture 9: Numerical Rank, Pseudoinverses, and Underdetermined Systems

---

## 1. Numerical Rank and Column-Pivoted QR (4.4.2)

After $k$ steps of column-pivoted QR, let $\Pi$ denote the accumulated column permutation and suppose the computed factors satisfy

\[
\widehat R^{(k)}=\begin{pmatrix}\widehat R_{11}^{(k)}&\widehat R_{12}^{(k)}\\0&\widehat R_{22}^{(k)}\end{pmatrix},\qquad Q\widehat R^{(k)}=A\Pi+E,\qquad \|E\|_2\le\varepsilon_2\|A\|_2.
\]

If $\|\widehat R_{22}^{(k)}\|_2\le\varepsilon_1\|A\|_2$, one can stop and use $k$ as a candidate numerical rank. This shows that the $(k+1)$st singular value is small; to assert that the thresholded rank is exactly $k$, also verify that the first $k$ directions survive the threshold.

??? proof "Singular-value bound from the trailing block (click to expand)"

    Let $B$ be obtained by zeroing the trailing block of $\widehat R^{(k)}$, so $\operatorname{rank}(B)\le k$. By the Eckart–Young theorem,

    \[
    \sigma_{k+1}(\widehat R^{(k)})=\min_{\operatorname{rank}(C)\le k}\|\widehat R^{(k)}-C\|_2\le\|\widehat R_{22}^{(k)}\|_2.
    \]

    Orthogonal transformations and permutations preserve singular values, and perturbation changes each singular value by at most $\|E\|_2$. Hence

    \[
    \sigma_{k+1}(A)\le\sigma_{k+1}(\widehat R^{(k)})+\|E\|_2\le(\varepsilon_1+\varepsilon_2)\|A\|_2.
    \]

---

## 2. Complete Orthogonal Decomposition (4.4.3)

Let $A\in\mathbb R^{m\times n}$ have exact rank $r>0$. Column-pivoted QR gives

\[
Q^{\mathsf T}A\Pi=\begin{pmatrix}R_{11}&R_{12}\\0&0\end{pmatrix},\qquad R_{11}\in\mathbb R^{r\times r}.
\]

Take a full QR factorization of the transpose of the leading row block: choose an orthogonal $Z\in\mathbb R^{n\times n}$ such that

\[
Z^{\mathsf T}\begin{pmatrix}R_{11}^{\mathsf T}\\R_{12}^{\mathsf T}\end{pmatrix}=\begin{pmatrix}T_{11}^{\mathsf T}\\0\end{pmatrix}.
\]

Set $V=\Pi Z$ to obtain the complete orthogonal decomposition, with $T_{11}$ nonsingular and lower triangular:

\[
Q^{\mathsf T}AV=T=\begin{pmatrix}T_{11}&0\\0&0\end{pmatrix},\qquad A=QTV^{\mathsf T}.
\]

Write $Q=[Q_1\ Q_2]$ and $V=[V_1\ V_2]$, with $Q_1,V_1$ each containing the first $r$ columns. The range is spanned by $Q_1$ and the null space by $V_2=\Pi Z(:,r+1:n)$; the column permutation is needed in the latter basis.

---

## 3. Rank-Deficient Least Squares and the Minimum-Norm Solution (4.4.4–4.4.5)

Consider $\min_x\|Ax-b\|_2$, where $r=\operatorname{rank}(A)<\min(m,n)$. If $x$ is a minimizer and $z\in\ker(A)$, then $x+z$ is also a minimizer. Conversely, the difference of any two minimizers is in the null space because both satisfy the normal equations.

!!! success "Lemma (Convex solution set and unique minimum-norm solution)"

    The least-squares solution set is nonempty and closed, and exactly one member has minimum Euclidean norm.

??? proof "Proof (click to expand)"

    Projecting $b$ onto $\operatorname{Ran}(A)$ gives the best fitted value, so the solution set is a nonempty closed affine set. Convexity also follows from the triangle inequality: if both $x_1,x_2$ attain the optimal residual norm $\rho$, then for $s\in[0,1]$,

    \[
    \|A(sx_1+(1-s)x_2)-b\|_2\le s\rho+(1-s)\rho=\rho.
    \]

    The squared norm attains a minimum because its sublevel sets are bounded. If two distinct minimizers both attained the smallest norm, their midpoint would still be a least-squares solution with a strictly smaller squared norm, a contradiction. $\square$

### 3.1 Solving via Complete Orthogonal Decomposition

Let $V^{\mathsf T}x=(u^{\mathsf T},y^{\mathsf T})^{\mathsf T}$ and $Q^{\mathsf T}b=(c^{\mathsf T},d^{\mathsf T})^{\mathsf T}$, where $u,c$ each have $r$ entries. Then

\[
\|Ax-b\|_2^2=\|TV^{\mathsf T}x-Q^{\mathsf T}b\|_2^2=\|T_{11}u-c\|_2^2+\|d\|_2^2.
\]

At the optimum $u=T_{11}^{-1}c$ and $y$ is free. Since $\|x\|_2^2=\|u\|_2^2+\|y\|_2^2$, the minimum-norm choice is $y=0$:

\[
x_{\min}=V\begin{pmatrix}T_{11}^{-1}c\\0\end{pmatrix}.
\]

### 3.2 SVD, the Pseudoinverse, and the Moore–Penrose Conditions

Let $A=U\Sigma V^{\mathsf T}$ be a full SVD and let $\Sigma_r=\operatorname{diag}(\sigma_1,\ldots,\sigma_r)$ contain all positive singular values. Reciprocate those singular values and keep the zero block, with transposed rectangular dimensions, to obtain $\Sigma^+\in\mathbb R^{n\times m}$. Then

\[
A^+=V\Sigma^+U^{\mathsf T},\qquad x_{\min}=A^+b=V\begin{pmatrix}\Sigma_r^{-1}U_1^{\mathsf T}b\\0\end{pmatrix},
\]

where $U_1$ contains the first $r$ columns of $U$. If $A=0$, then $A^+=0$ and the minimum-norm solution is zero. The matrix $A^+$ is the unique $X$ satisfying the four Moore–Penrose conditions:

\[
AXA=A,\qquad XAX=X,\qquad(AX)^{\mathsf T}=AX,\qquad(XA)^{\mathsf T}=XA.
\]

??? proof "Existence and uniqueness (click to expand)"

    The SVD formula satisfies all four equations directly. For any $X$ satisfying them, set $Y=V^{\mathsf T}XU$ and partition at rank $r$. The equation $\Sigma Y\Sigma=\Sigma$ gives $Y_{11}=\Sigma_r^{-1}$; symmetry of $\Sigma Y$ and $Y\Sigma$ gives $Y_{12}=0$ and $Y_{21}=0$; finally $Y\Sigma Y=Y$ gives $Y_{22}=0$. Thus $X=A^+$. $\square$

### 3.3 Sensitivity of the Pseudoinverse to Rank Changes

Let $B=A+\delta A$. The notes give the Frobenius-norm perturbation bound

\[
\|B^+-A^+\|_F\le 2\|\delta A\|_F\max\{\|A^+\|_2^2,\|B^+\|_2^2\}.
\]

The bound includes the norm of the perturbed pseudoinverse. If a small nonzero singular value appears, the pseudoinverse can change dramatically. For example, for $\epsilon\ne0$,

\[
A=\begin{pmatrix}1&0\\0&0\\0&0\end{pmatrix},\qquad B=\begin{pmatrix}1&0\\0&\epsilon\\0&0\end{pmatrix},\qquad A^+=\begin{pmatrix}1&0&0\\0&0&0\end{pmatrix},\qquad B^+=\begin{pmatrix}1&0&0\\0&1/\epsilon&0\end{pmatrix}.
\]

Although $\|\delta A\|_2=|\epsilon|\to0$, we have $\|B^+-A^+\|_2=1/|\epsilon|\to\infty$.

---

## 4. Underdetermined Systems (4.5)

Let $Ax=b$ with $A\in\mathbb R^{m\times n}$, $b\in\mathbb R^m$, and $m<n$. It is consistent if and only if $\operatorname{rank}(A)=\operatorname{rank}([A\ b])$. A consistent system has infinitely many solutions because $\dim\ker(A)\ge n-m>0$, but its minimum-norm solution is unique. Full row rank ensures consistency for every $b$.

### 4.1 Column-Pivoted QR of $A$: A Particular Solution

Assume full row rank and write $Q^{\mathsf T}A\Pi=[R_1\ R_2]$, with $R_1$ a nonsingular $m\times m$ upper triangular matrix. Write $\Pi^{\mathsf T}x=(z_1^{\mathsf T},z_2^{\mathsf T})^{\mathsf T}$. Then

\[
R_1z_1+R_2z_2=Q^{\mathsf T}b,\qquad x_{\rm part}=\Pi\begin{pmatrix}R_1^{-1}Q^{\mathsf T}b\\0\end{pmatrix}.
\]

The second expression sets $z_2=0$. It gives a particular solution, but not necessarily the minimum-norm solution.

### 4.2 QR of $A^{\mathsf T}$: The Minimum-Norm Solution

For full row rank, factor $A^{\mathsf T}=Q\binom{R_1}{0}$, where $Q$ is $n\times n$ orthogonal and $R_1$ is $m\times m$ upper triangular and nonsingular. Write $Q^{\mathsf T}x=(z_1^{\mathsf T},z_2^{\mathsf T})^{\mathsf T}$. The constraint only fixes $R_1^{\mathsf T}z_1=b$, while $\|x\|_2^2=\|z_1\|_2^2+\|z_2\|_2^2$. Hence the optimum takes $z_2=0$:

\[
x_{\min}=Q\begin{pmatrix}R_1^{-\mathsf T}b\\0\end{pmatrix}=A^{\mathsf T}(AA^{\mathsf T})^{-1}b=A^+b.
\]

The second equality follows from $AA^{\mathsf T}=R_1^{\mathsf T}R_1$. Distinguish the full-row-rank formula $A^+=A^{\mathsf T}(AA^{\mathsf T})^{-1}$ from the full-column-rank formula $A^+=(A^{\mathsf T}A)^{-1}A^{\mathsf T}$.

---

## 5. Perturbation of Underdetermined Systems (4.5.2)

!!! success "Theorem (First-order relative sensitivity of the minimum-norm solution)"

    Let $A\in\mathbb R^{m\times n}$ have full row rank, $m\le n$, and let $b\ne0$. Let $x,\widehat x$ be the minimum-norm solutions of $Ax=b$ and $(A+\delta A)\widehat x=b+\delta b$, respectively. If $\|\delta A\|_2<\sigma_m(A)$, write

    \[
    \varepsilon_A=\frac{\|\delta A\|_2}{\|A\|_2},\qquad \varepsilon_b=\frac{\|\delta b\|_2}{\|b\|_2},\qquad \varepsilon=\max\{\varepsilon_A,\varepsilon_b\}.
    \]

    \[
    \frac{\|\widehat x-x\|_2}{\|x\|_2}\le\kappa_2(A)\bigl[\min\{1,n-m\}+1\bigr]\varepsilon_A+\kappa_2(A)\varepsilon_b+O(\varepsilon^2).
    \]

    Here $\kappa_2(A)=\|A\|_2/\sigma_m(A)$. Bounding both relative perturbations by $\varepsilon$ gives the coefficient $\min\{2,n-m+1\}+1$ used in the notes.

??? proof "Proof by differentiating along the perturbation path (click to expand)"

    For $\varepsilon>0$, set $E=\delta A/\varepsilon$ and $f=\delta b/\varepsilon$, and write $A(t)=A+tE$, $b(t)=b+tf$. Full row rank holds throughout the path. Let $F(t)=[A(t)A(t)^{\mathsf T}]^{-1}b(t)$, so $x(t)=A(t)^{\mathsf T}F(t)$, with $x(0)=x$ and $x(\varepsilon)=\widehat x$.

    Differentiate $A(t)A(t)^{\mathsf T}F(t)=b(t)$ at zero:

    \[
    F'(0)=(AA^{\mathsf T})^{-1}\bigl[f-(EA^{\mathsf T}+AE^{\mathsf T})F(0)\bigr].
    \]

    Differentiating $x(t)=A(t)^{\mathsf T}F(t)$ then gives

    \[
    x'(0)=(I-A^+A)E^{\mathsf T}F(0)+A^+(f-Ex).
    \]

    Since $x=A^{\mathsf T}F(0)$, we have $\|F(0)\|_2\le\|x\|_2/\sigma_m(A)$; since $b=Ax$, we have $\|b\|_2\le\|A\|_2\|x\|_2$. Also, $I-A^+A$ is the orthogonal projector onto $\ker(A)$, so its norm is $\min\{1,n-m\}$, and $\|A^+\|_2=1/\sigma_m(A)$. Substitution yields

    \[
    \frac{\|x'(0)\|_2}{\|x\|_2}\le\frac{(\min\{1,n-m\}+1)\|E\|_2}{\sigma_m(A)}+\frac{\|f\|_2\|A\|_2}{\sigma_m(A)\|b\|_2}.
    \]

    Use $x(\varepsilon)-x(0)=\varepsilon x'(0)+O(\varepsilon^2)$ to finish. The no-perturbation case is immediate. $\square$

---

## 6. Homework

Exercises listed in the notes: P5.5.1 and P5.5.2.
