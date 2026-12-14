# Lecture 12: Hessenberg Form, Real Schur Decomposition, and Rank Deficiency

The previous lecture derived QR iteration from orthogonal iteration. We now use orthogonal similarity to reduce the cost of a QR step, study the implicit Q theorem and Krylov subspaces through the Hessenberg structure, and finish by finding a one-dimensional nullspace using a random rank-one update.

---

## 1. QR Iteration and the Real Schur Decomposition (5.4 and 5.4.1)

First choose an orthogonal $U_0$ reducing $A$ to upper Hessenberg form $H_0=U_0^{\mathsf T}AU_0$. At each step, factor the current matrix by QR and multiply the factors in reverse order:

\[
H_{k-1}=U_kR_k,\qquad H_k=R_kU_k=U_k^{\mathsf T}H_{k-1}U_k,
\qquad k=1,2,\ldots.
\]

Each step is a real orthogonal similarity and preserves the eigenvalues. Since a real matrix can have nonreal conjugate eigenvalues, it cannot always be made triangular over the reals. Real Schur form allows two-by-two blocks on the diagonal.

!!! success "Theorem (Real Schur decomposition)"

    For every $A\in\mathbb R^{n\times n}$, there is a real orthogonal matrix $Q$ such that

    \[
    Q^{\mathsf T}AQ=
    \begin{pmatrix}
    R_{11}&R_{12}&\cdots&R_{1s}\\
    0&R_{22}&\cdots&R_{2s}\\
    \vdots&\ddots&\ddots&\vdots\\
    0&\cdots&0&R_{ss}
    \end{pmatrix}.
    \]

    Each diagonal block $R_{ii}$ is either one-by-one, representing a real eigenvalue, or a real two-by-two block with a nonreal conjugate pair of eigenvalues.

??? proof "Proof (click to expand)"

    Induct on the matrix dimension. If all eigenvalues are real, choose a real eigenvector, complete it to a real orthonormal basis, and repeat on the trailing block to obtain real upper triangular form.

    If there is an eigenvalue $\lambda=\gamma+\mathrm i\mu$ ($\mu\ne0$), take an eigenvector $y+\mathrm i z$ with real $y,z$. Equating real and imaginary parts gives

    \[
    Ay=\gamma y-\mu z,\qquad Az=\mu y+\gamma z,\qquad
    A[y\ z]=[y\ z]\begin{pmatrix}\gamma&\mu\\-\mu&\gamma\end{pmatrix}.
    \]

    The vectors $y,z$ are linearly independent: otherwise the nonreal eigenpair would yield a nonzero real eigenvector for a nonreal eigenvalue, a contradiction. They therefore span a two-dimensional real invariant subspace. Take an orthonormal basis of it and complete to an orthogonal matrix $U$ to obtain

    \[
    U^{\mathsf T}AU=\begin{pmatrix}B&C\\0&D\end{pmatrix},
    \qquad \lambda(B)=\{\lambda,\overline{\lambda}\},\qquad
    D\in\mathbb R^{(n-2)\times(n-2)}.
    \]

    Here $B$ represents the restriction to the two-dimensional subspace in its new basis. Apply the induction hypothesis to the trailing block $D$.

---

## 2. A Hessenberg QR Step (5.4.2)

A matrix $H=(h_{ij})$ is **upper Hessenberg** if $h_{ij}=0$ for $i>j+1$. Compared with an upper triangular matrix, it keeps only one potentially nonzero subdiagonal. In dimension four, its pattern is

\[
H=\begin{pmatrix}
*&*&*&*\\
*&*&*&*\\
0&*&*&*\\
0&0&*&*
\end{pmatrix}.
\]

### 2.1 QR Factorization with Givens Rotations

A Givens matrix $G(i,j,\theta)$ equals the identity except for its block on coordinates $i,j$. Let $c=\cos\theta$ and $s=\sin\theta$. The two selected coordinates in $G^{\mathsf T}x$ become

\[
\begin{pmatrix}c&-s\\s&c\end{pmatrix}
\binom{x_i}{x_j}
=\binom{cx_i-sx_j}{sx_i+cx_j}.
\]

If $\rho=\sqrt{x_i^2+x_j^2}>0$, choose $c=x_i/\rho$ and $s=-x_j/\rho$ to eliminate the second component. If both components vanish, use the identity rotation.

Starting in the first column, left multiply successively by $G_1^{\mathsf T},\ldots,G_{n-1}^{\mathsf T}$, where $G_i$ acts on adjacent coordinates $i,i+1$ and annihilates the current $(i+1,i)$ entry. In dimension four, only the row pairs $(1,2),(2,3),(3,4)$ are needed. Both rows are zero in columns already eliminated to the left, so earlier eliminations are preserved.

\[
R=G_{n-1}^{\mathsf T}\cdots G_1^{\mathsf T}H,\qquad U=G_1\cdots G_{n-1},
\qquad H=UR.
\]

### 2.2 Reversing the Factors Preserves Hessenberg Form

Starting from $R$, right multiply successively by $G_1,\ldots,G_{n-1}$. Step $i$ mixes only columns $i,i+1$. It can create an entry at $(i+1,i)$ in column $i$, but none below it: before this step, column $i+1$ has not been touched by earlier rotations and is zero below row $i+1$. Induction shows that $RU$ is still upper Hessenberg.

There are at most $n-1$ rotations on each side, and updating two rows or columns takes at most $O(n)$ work per rotation. Hence **a QR step on an upper Hessenberg matrix costs only $O(n^2)$ operations**, provided we apply the rotations directly rather than multiplying dense matrices.

---

## 3. Householder Hessenberg Reduction (5.4.3)

For a dense real matrix $A$, use Householder reflections on both sides to obtain a similarity. Let $A^{(j-1)}$ be the current matrix. At step $j$, choose a reflector $\widehat P_j$ mapping the tail of column $j$, namely $A^{(j-1)}(j+1:n,j)$, to $\gamma_j e_1$, and embed it in the full matrix:

\[
P_j=\operatorname{diag}(I_j,\widehat P_j),\qquad
A^{(j)}=P_j^{\mathsf T}A^{(j-1)}P_j,\qquad j=1,\ldots,n-2.
\]

Right multiplication by $P_j$ leaves the first $j$ columns unchanged; left multiplication mixes only rows $j+1$ and below. Thus the left reflector gives column $j$ its desired shape, and neither update disturbs the structural zeros already formed in the first $j-1$ columns.

**Four-by-four example.** First partition at $1+3$. Let $B_{21}$ be the last three entries of the first column, and choose $\widehat P_1B_{21}=(\gamma_1,0,0)^{\mathsf T}$. Then reflect the last two entries of the updated second column so that $\widehat P_2(x_1,x_2)^{\mathsf T}=(\gamma_2,0)^{\mathsf T}$. The nonzero patterns after the two full similarities are

\[
A\ \longmapsto\
\begin{pmatrix}*&*&*&*\\ *&*&*&*\\ 0&*&*&*\\ 0&*&*&*\end{pmatrix}
\ \longmapsto\
\begin{pmatrix}*&*&*&*\\ *&*&*&*\\ 0&*&*&*\\ 0&0&*&*\end{pmatrix}.
\]

Set $U_0=P_1P_2\cdots P_{n-2}$ to obtain $H_0=U_0^{\mathsf T}AU_0$. Updating with the rank-one form of each reflector makes the initial reduction cost $O(n^3)$ operations. That cost is paid once, after which each QR step costs $O(n^2)$.

---

## 4. Properties of Hessenberg Matrices (5.4.4)

### 4.1 The Implicit Q Theorem

!!! success "Theorem 5.4.2 (Implicit Q theorem)"

    Let $Q=[q_1,\ldots,q_n]$ and $V=[v_1,\ldots,v_n]$ be real orthogonal matrices such that $H=Q^{\mathsf T}AQ$ and $G=V^{\mathsf T}AV$ are both upper Hessenberg. Let $k$ be the first index with $h_{k+1,k}=0$, or take $k=n$ if there is none. If $q_1=v_1$, then

    \[
    q_i=\pm v_i,\qquad |h_{i,i-1}|=|g_{i,i-1}|,\qquad i=2,\ldots,k.
    \]

    If $k<n$, then $g_{k+1,k}=0$ as well. In particular, if the entire subdiagonal is nonzero, the first column determines the whole orthogonal basis up to column signs.

??? proof "Proof (click to expand)"

    Let $W=V^{\mathsf T}Q=[w_1,\ldots,w_n]$. Then $W$ is orthogonal, $w_1=e_1$, and $GW=WH$. Column $i-1$ gives

    \[
    h_{i,i-1}w_i=Gw_{i-1}-\sum_{j=1}^{i-1}h_{j,i-1}w_j.
    \]

    For $2\le i\le k$, assume $w_j=\pm e_j$ for $j<i$. Since $G$ is upper Hessenberg, the right-hand side lies in $\operatorname{span}\{e_1,\ldots,e_i\}$. As $h_{i,i-1}\ne0$, so does $w_i$. The unit vector $w_i$ is orthogonal to $w_1,\ldots,w_{i-1}$, forcing $w_i=\pm e_i$. Thus $q_i=\pm v_i$, and

    \[
    |h_{i,i-1}|=|q_i^{\mathsf T}Aq_{i-1}|
    =|v_i^{\mathsf T}Av_{i-1}|=|g_{i,i-1}|.
    \]

    If $k<n$, the right-hand side in column $k$ of $GW=WH$ uses only $w_1,\ldots,w_k$, because $h_{k+1,k}=0$. Its component at index $k+1$ therefore gives $0=e_{k+1}^{\mathsf T}Gw_k=\pm g_{k+1,k}$.

**Why the nonzero condition matters.** If $A=I$, every orthogonal matrix transforms it to the same upper Hessenberg matrix $I$. The very first subdiagonal entry is zero, and fixing the first column need not determine any later columns.

### 4.2 Eigenspaces of an Unreduced Upper Hessenberg Matrix

!!! info "Definition (Unreduced upper Hessenberg matrix)"

    An upper Hessenberg matrix $H$ is **unreduced** if every subdiagonal entry $h_{i,i-1}$ ($i=2,\ldots,n$) is nonzero.

!!! success "Theorem (Geometric multiplicity)"

    For every eigenvalue $\lambda$ of an unreduced upper Hessenberg matrix $H$, we have $\dim\ker(H-\lambda I)=1$. This does not imply that its algebraic multiplicity is one.

??? proof "Proof (click to expand)"

    Since $\lambda$ is an eigenvalue, $H-\lambda I$ has rank at most $n-1$. Its submatrix in rows $2$ through $n$ and columns one through $n-1$ is upper triangular, with nonzero diagonal entries $h_{21},h_{32},\ldots,h_{n,n-1}$. Thus the rank is at least $n-1$, and rank–nullity gives the claim. For nonreal $\lambda$, use the same argument over the complex field.

### 4.3 Krylov Matrices and Orthonormal Bases

Given $A\in\mathbb R^{n\times n}$ and $v\in\mathbb R^n$, define the $j$-step Krylov matrix and subspace by

\[
K_j(A,v)=[v,\ Av,\ A^2v,\ldots,A^{j-1}v],\qquad
\mathcal K_j(A,v)=\operatorname{span}\{v,Av,\ldots,A^{j-1}v\}.
\]

!!! success "Theorem (A Hessenberg basis gives a QR factorization of the Krylov matrix)"

    Suppose $Q=[q_1,\ldots,q_n]$ is orthogonal and $H=Q^{\mathsf T}AQ$ is unreduced upper Hessenberg. Then $K_n(A,q_1)=QR$, where $R=K_n(H,e_1)$ is nonsingular and upper triangular. Thus for each $j$, the first $j$ columns of $Q$ form an orthonormal basis of $\mathcal K_j(A,q_1)$.

??? proof "Proof (click to expand)"

    Since $Q^{\mathsf T}A^\ell Q=H^\ell$ and $q_1=Qe_1$,

    \[
    Q^{\mathsf T}K_n(A,q_1)=[e_1,\ He_1,\ldots,H^{n-1}e_1]=R.
    \]

    The upper Hessenberg structure ensures that applying $H$ to a vector supported on its first $j$ coordinates produces a vector supported on its first $j+1$ coordinates. Thus column $j$, namely $H^{j-1}e_1$, vanishes below row $j$, and the diagonal entry for column $j+1$ satisfies $r_{j+1,j+1}=h_{j+1,j}r_{jj}$. Hence

    \[
    r_{11}=1,\qquad r_{jj}=\prod_{i=1}^{j-1}h_{i+1,i}\ne0,\qquad j=2,\ldots,n.
    \]

    Thus $R$ is upper triangular and nonsingular. Its leading principal blocks are nonsingular as well, giving equality of the subspaces spanned by the first $j$ columns.

If the first zero subdiagonal entry is $h_{k+1,k}$, multiplication by $A$ no longer expands the invariant subspace spanned by the first $k$ basis vectors: $\mathcal K_k(A,q_1)=\operatorname{span}\{q_1,\ldots,q_k\}$ and $\mathcal K_{k+1}(A,q_1)=\mathcal K_k(A,q_1)$.

---

## 5. Randomized Methods for Rank-Deficient Linear Systems (5.5)

Let $A=\widetilde A-\lambda I\in\mathbb R^{n\times n}$ be singular of rank $n-1$. Finding $\ker(A)$ is equivalent to finding an eigenvector of $\widetilde A$ for $\lambda$. The idea is to construct a nonsingular system with a random rank-one update and then subtract two solutions of the original consistent system.

!!! note "Algorithm (Random rank-one update)"

    Draw independent vectors $x,p,q\in\mathbb R^n$ from absolutely continuous distributions, for example standard Gaussian distributions. Form the right-hand side and solve the updated system:

    \[
    b=Ax,\qquad (A+pq^{\mathsf T})y=b,\qquad z=x-y.
    \]

    With probability one the updated matrix is nonsingular and $z\ne0$, so $\ker(A)=\operatorname{span}\{z\}$. If a unit vector is needed, return $z/\|z\|_2$.

??? proof "Proof (click to expand)"

    Since $\operatorname{rank}(A)=n-1$, $\operatorname{Ran}(A)$ is a proper subspace and $\ker(A)=\operatorname{span}\{u\}$ with $u\ne0$. Absolute continuity gives $p\notin\operatorname{Ran}(A)$ and $q^{\mathsf T}u\ne0$ with probability one.

    **Nonsingularity.** If $(A+pq^{\mathsf T})w=0$, then

    \[
    Aw=-(q^{\mathsf T}w)p\in\operatorname{Ran}(A).
    \]

    Because $p\notin\operatorname{Ran}(A)$, we must have $q^{\mathsf T}w=0$. Then $Aw=0$, so $w$ is a multiple of $u$, and $q^{\mathsf T}u\ne0$ forces $w=0$. Hence $A+pq^{\mathsf T}$ is nonsingular.

    **The null vector.** The updated system gives

    \[
    A(x-y)=b-Ay=(q^{\mathsf T}y)p.
    \]

    The same range argument gives $q^{\mathsf T}y=0$ and $Az=0$. Conditional on a nonzero $q$, independence and absolute continuity of $x$ give $q^{\mathsf T}x\ne0$ with probability one. Thus $q^{\mathsf T}z=q^{\mathsf T}x\ne0$, so $z$ is a nonzero null vector. In fact,

    \[
    z=\frac{q^{\mathsf T}x}{q^{\mathsf T}u}\,u.
    \]

**Numerical caveat.** This is a probability-one result in exact arithmetic; it does not guarantee that the updated system is well conditioned. In floating-point arithmetic, check the nullspace residual after normalization. If the updated solve is unreliable, resample or use a rank-revealing method such as the SVD.

---

## 6. Homework

Exercise numbers listed in the notes: **7.4.4 and 7.4.5**.
