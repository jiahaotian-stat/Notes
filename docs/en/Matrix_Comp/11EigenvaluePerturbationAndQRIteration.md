# Lecture 11: Eigenvalue Perturbation and QR Iteration

This lecture continues from the Schur decomposition and Gershgorin disk theorem: we first bound the change in eigenvalues caused by a matrix perturbation, then derive QR iteration from power iteration, inverse iteration, and orthogonal iteration.

---

## 1. Eigenvalue Perturbation (5.2, continued)

### 1.1 Bauer–Fike theorem

!!! success "Theorem (Bauer–Fike)"

    Let $A,E\in\mathbb C^{n\times n}$, with $A$ diagonalizable and $X^{-1}AX=D=\operatorname{diag}(\lambda_1,\ldots,\lambda_n)$. For any $\mu\in\lambda(A+E)$ and any matrix norm induced by a vector $p$-norm ($1\le p\le\infty$), we have

    \[
    \min_{\lambda\in\lambda(A)}|\lambda-\mu|\le\kappa_p(X)\|E\|_p,\qquad
    \kappa_p(X)=\|X\|_p\|X^{-1}\|_p.
    \]

??? proof "Proof (click to expand)"

    If $\mu\in\lambda(A)$, the left-hand side is zero. Otherwise, let $\delta=\min_{\lambda\in\lambda(A)}|\lambda-\mu|>0$. Since $A+E-\mu I$ is singular, so is the matrix similar to it, and

    \[
    X^{-1}(A+E-\mu I)X=(D-\mu I)\bigl(I+(D-\mu I)^{-1}X^{-1}EX\bigr).
    \]

    Since $D-\mu I$ is invertible, $-1$ is an eigenvalue of $(D-\mu I)^{-1}X^{-1}EX$. Moreover, $(D-\mu I)^{-1}$ is diagonal, so its induced norm is the largest absolute diagonal entry, namely $1/\delta$. Thus

    \[
    1\le\|(D-\mu I)^{-1}X^{-1}EX\|_p\le\frac{\kappa_p(X)\|E\|_p}{\delta}.
    \]

This bounds the distance of each perturbed eigenvalue to the original spectrum; it does not assert a one-to-one matching between the spectra. If $A$ is normal, we can take $X$ unitary, in which case $\kappa_2(X)=1$.

### 1.2 A perturbation bound based on the Schur decomposition

!!! success "Theorem 5.2.3 (Schur perturbation bound)"

    Let $Q^HAQ=D+N$ be a Schur decomposition, where $D$ is diagonal and $N$ is strictly upper triangular. Let $|N|=(|n_{ij}|)$ denote the entrywise absolute value, and take the smallest positive integer $p$ for which $|N|^p=0$ (necessarily $p\le n$). Then every $\mu\in\lambda(A+E)$ satisfies

    \[
    \min_{\lambda\in\lambda(A)}|\lambda-\mu|\le\max\{\theta,\theta^{1/p}\},
    \qquad \theta=\|E\|_2\sum_{j=0}^{p-1}\|N\|_2^j.
    \]

??? proof "Proof (click to expand)"

    The result is immediate if $\mu\in\lambda(A)$. Otherwise, let $\delta=\min_{\lambda\in\lambda(A)}|\lambda-\mu|$ and write $M=\mu I-D$. Since $\mu I-A-E$ is singular, unitary invariance gives

    \[
    1\le\|(\mu I-A)^{-1}E\|_2
    \le\|(\mu I-A)^{-1}\|_2\|E\|_2
    =\|(M-N)^{-1}\|_2\|E\|_2.
    \]

    Since $M^{-1}$ is diagonal, we have $|M^{-1}N|\le\delta^{-1}|N|$ entrywise. From $|N|^p=0$ we get $|(M^{-1}N)^p|\le\delta^{-p}|N|^p=0$. Using a finite geometric series and $\|M^{-1}\|_2=1/\delta$ then gives

    \[
    (M-N)^{-1}=(I-M^{-1}N)^{-1}M^{-1}
    =\sum_{j=0}^{p-1}(M^{-1}N)^jM^{-1}.
    \]

    \[
    1\le\|E\|_2\sum_{j=0}^{p-1}\frac{\|N\|_2^j}{\delta^{j+1}}
    \le
    \begin{cases}
    \theta/\delta,&\delta\ge1,\\
    \theta/\delta^p,&0<\delta\le1.
    \end{cases}
    \]

    Combining the two cases gives the desired bound.

!!! note "Why is the nilpotency index of the original matrix not enough?"

    The condition here is $|N|^p=0$, not merely $N^p=0$. The latter can result from cancellations among product terms, and left multiplication by a diagonal matrix can change those cancellations. Since $|N|$ is still strictly upper triangular, taking $p=n$ is always safe. If $N=0$, then $p=1$, and the bound reduces to $\|E\|_2$.

---

## 2. Power Iteration (5.3.1)

### 2.1 Power method

Suppose $A$ is diagonalizable and the columns of $X=[x_1,\ldots,x_n]$ are right eigenvectors, with

\[
X^{-1}AX=\operatorname{diag}(\lambda_1,\ldots,\lambda_n),
\qquad |\lambda_1|>|\lambda_2|\ge\cdots\ge|\lambda_n|,
\qquad \rho(A)=|\lambda_1|.
\]

Starting from a unit vector $q^{(0)}$, for $k=1,2,\ldots$ compute

\[
z^{(k)}=Aq^{(k-1)},\qquad
q^{(k)}=\frac{z^{(k)}}{\|z^{(k)}\|_2},\qquad
\lambda^{(k)}=(q^{(k)})^H A q^{(k)}.
\]

Here $\lambda^{(k)}$ is the Rayleigh quotient. If $q^{(0)}=\sum_{i=1}^n a_i x_i$ and $a_1\ne0$, then

\[
q^{(k)}=\frac{A^kq^{(0)}}{\|A^kq^{(0)}\|_2}
=\frac{a_1\lambda_1^k}{\|A^kq^{(0)}\|_2}
\left(x_1+\sum_{i=2}^n\frac{a_i}{a_1}
\left(\frac{\lambda_i}{\lambda_1}\right)^k x_i\right).
\]

The error inside the parentheses decays at the rate $|\lambda_2/\lambda_1|^k$. Thus the direction of $q^{(k)}$ approaches $\operatorname{span}\{x_1\}$, and $\lambda^{(k)}\to\lambda_1$. Over the complex field, the normalized iterate can carry a phase that varies with the iteration count; over the reals, its sign can also alternate.

### 2.2 Inverse iteration

Suppose $A$ is invertible and its smallest-modulus eigenvalue satisfies $|\lambda_{n-1}|>|\lambda_n|>0$. Apply the power method to $A^{-1}$ by solving a linear system at each step, without explicitly forming the inverse:

\[
Az^{(k)}=q^{(k-1)},\qquad
q^{(k)}=\frac{z^{(k)}}{\|z^{(k)}\|_2},\qquad
\lambda^{(k)}=(q^{(k)})^HAq^{(k)}.
\]

If the starting vector has a nonzero coefficient on $x_n$ in its eigenvector expansion, the iterates approach that eigendirection, with error factor $|\lambda_n/\lambda_{n-1}|$. The Rayleigh quotient approaches the eigenvalue $\lambda_n$ of $A$.

### 2.3 Shifted inverse iteration

To find an eigenvalue close to a given shift $\mu\in\mathbb C$, apply inverse iteration to $A-\mu I$ when $\mu\notin\lambda(A)$:

\[
(A-\mu I)z^{(k)}=q^{(k-1)},\qquad
q^{(k)}=\frac{z^{(k)}}{\|z^{(k)}\|_2}.
\]

The eigenvalues of $(A-\mu I)^{-1}$ are $(\lambda_i-\mu)^{-1}$, so its largest-modulus eigenvalue corresponds to the original eigenvalue nearest to $\mu$. If the nearest eigenvalue $\lambda_j$ is unique and the initial vector has the corresponding component, the iterates approach the direction of $x_j$, and $(q^{(k)})^HAq^{(k)}$ estimates $\lambda_j$. If the two nearest distances are equal, or the shift itself is an eigenvalue, this single-direction convergence argument does not apply.

---

## 3. Orthogonal Projectors and Subspace Distance (Review of 2.5.1)

### 3.1 Definition, uniqueness, and construction of orthogonal projectors

Let $S\subseteq\mathbb C^n$ be a subspace. If $\operatorname{Ran}(P)=S$, $P^2=P$, and $P^H=P$, then $P$ is the **orthogonal projector** onto $S$. For any $x$, we have $Px\in S$ and $(I-P)x\in S^\perp$: since $P(I-P)x=0$, the latter is orthogonal to every vector of the form $Py$.

If $P_1,P_2$ are both orthogonal projectors onto $S$, the two orthogonal decompositions show that $(P_1-P_2)x$ belongs to both $S$ and $S^\perp$, so the projector is unique. Equivalently, orthogonality gives the direct calculation

\[
\|(P_1-P_2)x\|_2^2
=(P_1x)^H(I-P_2)x+(P_2x)^H(I-P_1)x=0.
\]

If $S=\operatorname{Ran}(B)$ and $r=\operatorname{rank}(B)$, take the first $r$ columns $U_r$ of $U$ in a full SVD $B=U\Sigma V^H$. Since $U_r^HU_r=I$ and $B=U_rU_r^HB$, we have

\[
P=U_rU_r^H,\qquad P^H=P,\qquad P^2=P,\qquad\operatorname{Ran}(P)=S.
\]

### 3.2 Distance between equal-dimensional subspaces

Let $S_1,S_2$ be two subspaces of the same dimension $r$, with orthogonal projectors $P_1,P_2$. Define

\[
\operatorname{dist}(S_1,S_2)=\|P_1-P_2\|_2.
\]

!!! success "Theorem 2.5.1 (Computing subspace distance)"

    Let $1\le r<n$, let $W=[W_1\ W_2]$ and $Z=[Z_1\ Z_2]$ be unitary, and suppose $S_1=\operatorname{Ran}(W_1)$ and $S_2=\operatorname{Ran}(Z_1)$. Then

    \[
    \operatorname{dist}(S_1,S_2)
    =\|W_1^HZ_2\|_2=\|Z_1^HW_2\|_2
    =\sqrt{1-\sigma_{\min}(W_1^HZ_1)^2}.
    \]

??? proof "Proof (click to expand)"

    Set $G=W^HZ=(G_{ij})$ and partition at the first $r$ and last $n-r$ columns. From $P_1=W_1W_1^H$ and $P_2=Z_1Z_1^H$, we obtain

    \[
    W^H(P_1-P_2)Z=\begin{pmatrix}0&G_{12}\\-G_{21}&0\end{pmatrix}.
    \]

    The spectral norm on the right is $\max\{\|G_{12}\|_2,\|G_{21}\|_2\}$. For any unit vector $x\in\mathbb C^r$, unitarity of $G$ gives $\|G_{11}x\|_2^2+\|G_{21}x\|_2^2=1$. Optimizing over $x$ yields $\|G_{21}\|_2^2=1-\sigma_{\min}(G_{11})^2$. Applying the same argument to $G^H$ gives $\|G_{12}\|_2=\|G_{21}\|_2$, since $G_{11}$ and $G_{11}^H$ have the same singular values.

Thus the distance always lies in $[0,1]$ and is zero if and only if $S_1=S_2$. The distance is $1$ if and only if $W_1^HZ_1$ is singular, or equivalently if $S_2\cap S_1^\perp\ne\{0\}$, or if $S_1\cap S_2^\perp\ne\{0\}$. This requires one orthogonal direction, not that the two entire subspaces be orthogonal.

**Example.** For $S_1=\operatorname{span}\{(0,1)^{\mathsf T}\}$ and $S_2=\operatorname{span}\{(1,1)^{\mathsf T}/\sqrt2\}$, we have

\[
\operatorname{dist}(S_1,S_2)
=\left|(0,1)\frac{(1,-1)^{\mathsf T}}{\sqrt2}\right|
=\frac{\sqrt2}{2}=\cos(\pi/4).
\]

---

## 4. Orthogonal Iteration (5.3.2)

### 4.1 Algorithm and dominant invariant subspace

Given $A\in\mathbb C^{n\times n}$, choose $Q_0\in\mathbb C^{n\times r}$ with orthonormal columns, where $1\le r\le n$. For $k=1,2,\ldots$, take a thin QR factorization and compute the spectrum of the projected matrix:

\[
Z_k=AQ_{k-1},\qquad Z_k=Q_kR_k,\qquad
\{\lambda_1^{(k)},\ldots,\lambda_r^{(k)}\}=\lambda(Q_k^HAQ_k).
\]

Here $R_k\in\mathbb C^{r\times r}$, and the eigenvalues of the projected matrix $Q_k^HAQ_k$ are called Ritz values. For $r=1$, the algorithm reduces to the power method. If $Z_k$ has full column rank at every step, $R_k$ is nonsingular and $\operatorname{Ran}(Q_k)=\operatorname{Ran}(A^kQ_0)$. QR reorthogonalizes the columns as the whole subspace advances, preventing them from numerically collapsing onto the same direction.

Order the Schur decomposition by decreasing eigenvalue modulus. If $1\le r<n$ and $|\lambda_r|>|\lambda_{r+1}|$, write $Q=[Q_\alpha\ Q_\beta]$, where $Q_\alpha$ has $r$ columns:

\[
Q^HAQ=T=D+N=\begin{pmatrix}T_{11}&T_{12}\\0&T_{22}\end{pmatrix},\qquad
D_r(A)=\operatorname{Ran}(Q_\alpha),\qquad d_k=\operatorname{dist}(D_r(A),\operatorname{Ran}(Q_k)).
\]

The subspace $D_r(A)$ is the **$r$-dimensional dominant invariant subspace**. By the subspace distance formula, $d_0<1$ is equivalent to $\operatorname{Ran}(Q_0)\cap D_r(A)^\perp=\{0\}$, or equivalently to $Q_\alpha^HQ_0$ being nonsingular.

### 4.2 Convergence condition and rate

!!! success "Theorem 5.3.1 (Convergence of orthogonal iteration, with the initial condition clarified)"

    Retain the modulus gap above. Let $S_{\mathrm{sub}}$ be the invariant direct-sum complement associated with the smaller-modulus eigenvalues, formed by their generalized eigenspaces. Assume $\operatorname{Ran}(Q_0)\cap S_{\mathrm{sub}}=\{0\}$. Then $d_k\to0$, and

    \[
    \limsup_{k\to\infty} d_k^{1/k}\le\frac{|\lambda_{r+1}|}{|\lambda_r|}.
    \]

    In particular, let $a=|\lambda_r|$, $b=|\lambda_{r+1}|$, and $\varepsilon_\eta=\|N\|_2/(1+\eta)$, where $\eta>0$ and $\varepsilon_\eta<a$. There is a constant $C$ independent of $k$ such that

    \[
    d_k\le C\left(\frac{b+\varepsilon_\eta}{a-\varepsilon_\eta}\right)^k.
    \]

    The second formula is the form given in the notes. Taking $\eta$ large enough makes the ratio in parentheses less than $1$, and the ratio tends to $b/a$ as $\eta\to\infty$; this does not mean that $C$ is independent of $\eta$. If $A$ is normal, one can take $N=0$, and the initial condition reduces to $d_0<1$.

??? proof "Proof (click to expand)"

    Since the two diagonal blocks have disjoint spectra, the block diagonal decomposition from the previous lecture provides $X=[Q_\alpha\ X_\beta]$ with $AX=X\operatorname{diag}(T_{11},T_{22})$ and $\operatorname{Ran}(X_\beta)=S_{\mathrm{sub}}$. Write $X^{-1}Q_0=\binom{C_0}{B_0}$. The initial condition is equivalent to $C_0$ being nonsingular, and the modulus gap makes $T_{11}$ nonsingular. Thus

    \[
    A^kQ_0=(Q_\alpha+X_\beta F_k)\,T_{11}^k C_0,\qquad
    F_k=T_{22}^k B_0 C_0^{-1}T_{11}^{-k}.
    \]

    Thus $A^kQ_0$ always has full column rank. Since $\rho(T_{22})=b$ and $\rho(T_{11}^{-1})=1/a$, the spectral radius formula for matrix powers gives $\|F_k\|_2\le C_\gamma\gamma^k$ for any ratio $\gamma$ slightly larger than $b/a$. Taking $\gamma<1$ yields $F_k\to0$. Let $V_k=Q_\alpha+X_\beta F_k$ and $P=Q_\alpha Q_\alpha^H$; for sufficiently large $k$, $\sigma_{\min}(V_k)\ge 1/2$. Taking an orthonormal basis of the column space of $V_k$ and applying the subspace distance formula gives

    \[
    d_k\le\frac{\|(I-P)V_k\|_2}{\sigma_{\min}(V_k)}
    \le 2\|(I-P)X_\beta\|_2\|F_k\|_2.
    \]

    Letting $\gamma$ decrease to $b/a$ gives the root-rate bound. If $\varepsilon_\eta>0$, the ratio in the second bound is strictly larger than $b/a$, so choose $\gamma$ between them. If $\varepsilon_\eta=0$, then $N=0$, and taking powers of the diagonal blocks directly gives the factor $b/a$.

!!! note "Why is the initial distance alone insufficient in the nonnormal case?"

    The notes state the initial condition as $d_0<1$. For a normal matrix, $S_{\mathrm{sub}}=D_r(A)^\perp$, so the two conditions are equivalent. They differ for general nonnormal matrices. For example, take

    \[
    A=\begin{pmatrix}2&1\\0&1\end{pmatrix},\qquad
    q_0=\frac{1}{\sqrt2}\binom{-1}{1}.
    \]

    Although $d_0=1/\sqrt2<1$, we have $Aq_0=q_0$: the iteration stays in the direction for the smaller eigenvalue $1$ and does not approach the direction for eigenvalue $2$.

---

## 5. QR Iteration (5.3.3)

### 5.1 Deriving QR iteration from full-dimensional orthogonal iteration

Take $r=n$, so the matrices $Q_k$ in orthogonal iteration are square and unitary. Define $T_k=Q_k^HAQ_k$. From $AQ_{k-1}=Q_kR_k$, define the one-step unitary factor $U_k=Q_{k-1}^HQ_k$. Then

\[
T_{k-1}=Q_{k-1}^HAQ_{k-1}=U_kR_k,\qquad
T_k=U_k^HT_{k-1}U_k=R_kU_k.
\]

Thus $T_k$ can be updated without explicitly forming the accumulated matrix $Q_k$.

!!! note "Algorithm (Unshifted QR iteration)"

    Choose a unitary matrix $Q_0$, typically $Q_0=I$. Set $T_0=Q_0^HAQ_0$. For $k=1,2,\ldots$, first factor $T_{k-1}$ by QR, then multiply the factors in reverse order:

    \[
    T_{k-1}=U_kR_k,\qquad T_k=R_kU_k,
    \qquad Q_k=Q_0U_1\cdots U_k.
    \]

Here $U_k$ is the unitary factor from one QR step, whereas $Q_k$ is the accumulated unitary matrix. Every $T_k$ is unitarily similar to $A$, so each step preserves all eigenvalues. In the direct dense implementation in the notes, both the QR factorization and the dense matrix multiplication typically take $O(n^3)$ operations per step.

### 5.2 Connection to Schur form

If $A$ is nonsingular, the first $r$ columns of $Q_k$ in full-dimensional orthogonal iteration span the same space as $r$-dimensional orthogonal iteration started from the first $r$ columns of $Q_0$. This follows because $R_k$ is upper triangular, so its first $r$ columns use only the first $r$ new basis vectors. Let $P_{k,r}$ denote the orthogonal projector onto this space.

If there is a strict gap between every pair of adjacent eigenvalue moduli and every initial column space satisfies the convergence condition above, then $P_{k,r}$ tends to the orthogonal projector onto $D_r(A)$. By invariance of $D_r(A)$,

\[
\|T_k(r+1:n,1:r)\|_2=\|(I-P_{k,r})AP_{k,r}\|_2\longrightarrow0.
\]

Thus the strictly lower triangular part of $T_k$ vanishes asymptotically, and its diagonal entries approach the eigenvalues in modulus order. To see this, the sum of the first $r$ diagonal entries is $\operatorname{tr}(AP_{k,r})$, which tends to the trace of the restriction of $A$ to $D_r(A)$; subtract successive partial sums to obtain the limit of the $r$th diagonal entry. If $Q_k$ also converges to $Q_\infty$, then $Q_\infty^HAQ_\infty$ is the corresponding Schur form. Convergence of the subspaces alone does not fix the phases of the basis vectors or imply entrywise convergence of the entire $T_k$.

---

## 6. Homework

Exercise numbers listed in the notes: **P7.2.4, P7.2.8, and P7.3.1**.

