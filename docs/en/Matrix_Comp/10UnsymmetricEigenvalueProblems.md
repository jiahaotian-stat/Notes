# Lecture 10: Unsymmetric Eigenvalue Problems

---

## 1. Spectrum, Invariant Subspaces, and Similarity

Let $A\in\mathbb C^{n\times n}$. The roots of the characteristic polynomial of $A$ are the eigenvalues of $A$; the set of all eigenvalues is its spectrum, denoted by $\lambda(A)$. When the eigenvalues are listed as $\lambda_1,\ldots,\lambda_n$ below, they are counted with algebraic multiplicity.

\[
p_A(z)=\det(zI-A)=\prod_{i=1}^n(z-\lambda_i),\qquad
\lambda(A)=\{z\in\mathbb C:p_A(z)=0\}.
\]

Comparing the constant term and the coefficient of $z^{n-1}$ gives the determinant and trace formulas; the spectral radius is the largest eigenvalue modulus.

\[
\det A=\prod_{i=1}^n\lambda_i,\qquad
\operatorname{tr}(A)=\sum_{i=1}^n a_{ii}=\sum_{i=1}^n\lambda_i,\qquad
\rho(A)=\max_{1\le i\le n}|\lambda_i|.
\]

!!! note "Definition (Invariant subspace)"

    If a subspace $S\subseteq\mathbb C^n$ satisfies $x\in S\Rightarrow Ax\in S$, then $S$ is invariant under $A$.

Let $X\in\mathbb C^{n\times p}$ and $B\in\mathbb C^{p\times p}$ satisfy $AX=XB$. For any $v\in\mathbb C^p$, we have $A(Xv)=X(Bv)$, so $\operatorname{Ran}(X)$ is invariant under $A$.

If $X$ has full column rank, then for any nonzero vector $y$ with $By=\lambda y$, we have $Xy\ne0$ and

\[
A(Xy)=X(By)=\lambda Xy,\qquad\Longrightarrow\qquad \lambda(B)\subseteq\lambda(A).
\]

Full column rank rules out $Xy=0$. If $X$ is square and nonsingular, then $B=X^{-1}AX$, and $A$ and $B$ are **similar**. Since $zI-B=X^{-1}(zI-A)X$, they have the same characteristic polynomial, hence the same spectrum and algebraic multiplicities.

Over the reals, an orthogonal matrix satisfies $Q^{\mathsf T}Q=I$. Its complex counterpart is a **unitary matrix**, which satisfies $Q^HQ=I$, where $Q^H=\overline Q^{\mathsf T}$ is the conjugate transpose.

---

## 2. Block Decoupling (5.1.1)

!!! success "Lemma (Spectrum of a block upper triangular matrix)"

    Let $T_{11}$ and $T_{22}$ be square blocks of sizes $p\times p$ and $(n-p)\times(n-p)$, respectively, and suppose

    \[
    T=\begin{pmatrix}T_{11}&T_{12}\\0&T_{22}\end{pmatrix}.
    \]

    Then $\lambda(T)=\lambda(T_{11})\cup\lambda(T_{22})$. When algebraic multiplicities are counted, the multiplicities of an eigenvalue shared by the blocks add.

??? proof "Proof (click to expand)"

    Partition an eigenvector as $x=\binom{x_1}{x_2}\ne0$. If $x_2\ne0$, then $T_{22}x_2=\lambda x_2$; if $x_2=0$, then $x_1\ne0$ and $T_{11}x_1=\lambda x_1$. This gives one inclusion. The block determinant gives the reverse inclusion as well as the multiplicity statement:

    \[
    \det(zI-T)=\det(zI-T_{11})\det(zI-T_{22}).
    \]

---

## 3. Basic Unitary Decompositions (5.1.2)

### 3.1 Unitary block form from an invariant subspace

!!! success "Lemma (Unitary block form)"

    If $AX=XB$, where $X\in\mathbb C^{n\times p}$, $B\in\mathbb C^{p\times p}$, and $\operatorname{rank}(X)=p$, then there is a unitary matrix $Q$ such that

    \[
    T=Q^HAQ=\begin{pmatrix}T_{11}&T_{12}\\0&T_{22}\end{pmatrix},
    \qquad T_{11}\in\mathbb C^{p\times p},\qquad
    \lambda(T_{11})=\lambda(B).
    \]

??? proof "Proof (click to expand)"

    Take a full QR factorization $X=Q\binom{R}{0}$, where $R$ is a nonsingular $p\times p$ upper triangular matrix. The identity $AX=XB$ gives

    \[
    \begin{pmatrix}T_{11}&T_{12}\\T_{21}&T_{22}\end{pmatrix}\binom R0=\binom R0 B.
    \]

    Comparing blocks gives $T_{21}R=0$ and $T_{11}R=RB$, so $T_{21}=0$ and $R^{-1}T_{11}R=B$. By similarity, $T_{11}$ and $B$ have the same spectrum and algebraic multiplicities.

### 3.2 Schur decomposition

!!! success "Theorem (Complex Schur decomposition)"

    Let $A\in\mathbb C^{n\times n}$. There exists a unitary matrix $Q$ such that

    \[
    Q^HAQ=T=D+N,\qquad D=\operatorname{diag}(\lambda_1,\ldots,\lambda_n),
    \]

    where $T$ is upper triangular, $N$ is strictly upper triangular, and the $\lambda_i$ are the eigenvalues of $A$.

??? proof "Proof (click to expand)"

    The result is immediate for $n=1$. For $n>1$, choose an eigenpair $(\lambda,x)$. Applying the preceding lemma with $p=1$ gives a unitary matrix $U$ such that

    \[
    U^HAU=\begin{pmatrix}\lambda&w^H\\0&C\end{pmatrix}.
    \]

    Apply the induction hypothesis to $C$ to obtain a unitary matrix $\widehat U$ for which $\widehat U^HC\widehat U$ is upper triangular, and set

    \[
    Q=U\begin{pmatrix}1&0\\0&\widehat U\end{pmatrix}.
    \]

    Then $Q^HAQ$ is upper triangular. By similarity and the eigenvalue formula for triangular matrices, its diagonal entries are the eigenvalues of $A$. At each step one can choose the desired eigenvalue of the current trailing block, so the diagonal entries can also be arranged in a prescribed order.

Write $Q=[q_1,\ldots,q_n]$ and let $Q_k=[q_1,\ldots,q_k]$. From $AQ=QT$ we get

\[
Aq_k=\lambda_k q_k+\sum_{i=1}^{k-1}n_{ik}q_i,\qquad k=1,\ldots,n.
\]

Thus $S_k=\operatorname{span}\{q_1,\ldots,q_k\}=\operatorname{Ran}(Q_k)$ is invariant, and

\[
Q_k^H A Q_k=T(1:k,1:k),\qquad
\lambda(Q_k^H A Q_k)=\{\lambda_1,\ldots,\lambda_k\}.
\]

In general, the Schur vectors $q_k$ need not each be eigenvectors; the decomposition guarantees invariance of the subspace spanned by the first $k$ columns.

### 3.3 Normal matrices and unitary diagonalization

If $A^HA=AA^H$, then $A$ is **normal**. Hermitian matrices ($A^H=A$) are a special case.

!!! success "Corollary (Normality is equivalent to unitary diagonalizability)"

    A matrix $A$ is normal if and only if there is a unitary matrix $Q$ such that $Q^HAQ=D$ is diagonal.

??? proof "Proof (click to expand)"

    If $A=QDQ^H$, then $A^H=QD^HQ^H$. The diagonal matrices $D$ and $D^H$ commute, so

    \[
    A^HA=QD^HDQ^H=QDD^HQ^H=AA^H.
    \]

    Conversely, take a Schur decomposition of a normal matrix $A$. The resulting upper triangular matrix $T=Q^HAQ$ is still normal. Comparing the first diagonal entries of $T^HT$ and $TT^H$ gives

    \[
    |t_{11}|^2=|t_{11}|^2+\sum_{j=2}^n|t_{1j}|^2.
    \]

    Thus the off-diagonal entries in the first row all vanish. The trailing block is again normal and upper triangular. Repeating the argument shows that $T$ is diagonal.

**A two-by-two example.** Write $T=\begin{pmatrix}a&b\\0&c\end{pmatrix}$. Direct multiplication gives

\[
T^HT=\begin{pmatrix}|a|^2&\overline a b\\\overline b a&|b|^2+|c|^2\end{pmatrix},
\qquad
TT^H=\begin{pmatrix}|a|^2+|b|^2&b\overline c\\c\overline b&|c|^2\end{pmatrix}.
\]

If $T$ is normal, comparing the top-left entries gives $b=0$. Also, in $A=QDQ^H$, if $D$ is real diagonal, then $A=A^H$; if $Q$ is real as well, then $A=A^{\mathsf T}$.

For a general Schur decomposition, unitary invariance and the disjoint supports of $D$ and $N$ give

\[
\|N\|_F^2=\|T\|_F^2-\|D\|_F^2=\|A\|_F^2-\sum_{i=1}^n|\lambda_i|^2.
\]

Thus $\|N\|_F$ is independent of the chosen Schur decomposition and is zero exactly when $A$ is normal.

---

## 4. Nonunitary Reductions (5.1.3)

### 4.1 The Sylvester equation and decoupling two blocks

!!! success "Lemma (Sylvester operator)"

    Let $T=\begin{pmatrix}T_{11}&T_{12}\\0&T_{22}\end{pmatrix}$, where $T_{11}$ and $T_{22}$ have sizes $p\times p$ and $q\times q$, respectively, and define

    \[
    \Phi:\mathbb C^{p\times q}\longrightarrow\mathbb C^{p\times q},
    \qquad \Phi(X)=T_{11}X-XT_{22}.
    \]

    The map $\Phi$ is invertible if and only if $\lambda(T_{11})\cap\lambda(T_{22})=\varnothing$. In that case, take the unique solution $Z$ of $\Phi(Z)=-T_{12}$ and set $Y=\begin{pmatrix}I_p&Z\\0&I_q\end{pmatrix}$. Then

    \[
    Y^{-1}TY=\begin{pmatrix}T_{11}&0\\0&T_{22}\end{pmatrix}.
    \]

??? proof "Proof (click to expand)"

    **Intersecting spectra.** If $\lambda$ is a common eigenvalue, take a right eigenvector $x$ of $T_{11}$ and a left eigenvector $y^H$ of $T_{22}$, so that $T_{11}x=\lambda x$ and $y^HT_{22}=\lambda y^H$. Then $xy^H\ne0$ and

    \[
    \Phi(xy^H)=T_{11}xy^H-xy^HT_{22}=\lambda xy^H-\lambda xy^H=0.
    \]

    **Disjoint spectra.** Suppose instead that there is a nonzero $X$ with $T_{11}X=XT_{22}$. Let $r=\operatorname{rank}(X)>0$ and take a full SVD $X=U\Sigma V^H$, where $\Sigma=\begin{pmatrix}\Sigma_r&0\\0&0\end{pmatrix}$ and $\Sigma_r=\operatorname{diag}(\sigma_1,\ldots,\sigma_r)$ is invertible. Set $C=U^HT_{11}U$ and $E=V^HT_{22}V$ and partition them at the first $r$ coordinates. Then $C\Sigma=\Sigma E$, i.e.,

    \[
    \begin{pmatrix}C_{11}\Sigma_r&0\\C_{21}\Sigma_r&0\end{pmatrix}
    =
    \begin{pmatrix}\Sigma_r E_{11}&\Sigma_r E_{12}\\0&0\end{pmatrix}.
    \]

    Thus $C_{21}=0$, $E_{12}=0$, and $C_{11}$ and $E_{11}$ are similar. By the block triangular determinant formula, a common eigenvalue of these two $r\times r$ blocks is also common to $T_{11}$ and $T_{22}$, a contradiction. Hence $\ker\Phi=\{0\}$; the domain and codomain have the same dimension, so $\Phi$ is invertible.

    **Eliminating the upper-right block.** Since $Y^{-1}=\begin{pmatrix}I_p&-Z\\0&I_q\end{pmatrix}$, we have

    \[
    Y^{-1}TY=\begin{pmatrix}T_{11}&T_{11}Z-ZT_{22}+T_{12}\\0&T_{22}\end{pmatrix}.
    \]

    Substituting $\Phi(Z)=-T_{12}$ proves the claim.

### 4.2 Block diagonal decomposition

!!! success "Theorem 5.1.6 (Block diagonal decomposition)"

    Let $Q^HAQ=T=(T_{ij})_{i,j=1}^s$ be a block upper triangular Schur form. If $\lambda(T_{ii})\cap\lambda(T_{jj})=\varnothing$ for all $i\ne j$, then there exists a nonsingular matrix $Y$ such that

    \[
    Y^{-1}TY=(QY)^{-1}A(QY)=\operatorname{diag}(T_{11},\ldots,T_{ss}).
    \]

??? proof "Proof (click to expand)"

    Split $T$ into the first block $T_{11}$ and a trailing block $\widehat T$ containing the remaining diagonal blocks. By the block decoupling lemma, $\lambda(\widehat T)=\bigcup_{i=2}^s\lambda(T_{ii})$, so the spectrum of $\widehat T$ is disjoint from that of $T_{11}$. The Sylvester operator lemma makes $T$ similar to $\operatorname{diag}(T_{11},\widehat T)$. Apply the same step recursively to $\widehat T$.

**Corollary.** Let $\lambda_1,\ldots,\lambda_q$ be the distinct eigenvalues of $A$ with algebraic multiplicities $n_1,\ldots,n_q$, where $n_1+\cdots+n_q=n$. Group equal eigenvalues in the Schur form and apply the block diagonal decomposition. Then there is a nonsingular matrix $X$ such that

\[
X^{-1}AX=\operatorname{diag}(\lambda_1 I_{n_1}+N_1,\ldots,\lambda_q I_{n_q}+N_q),
\]

where each $N_i$ is strictly upper triangular, hence nilpotent.

### 4.3 Multiplicity, defectiveness, and diagonalizability

The **algebraic multiplicity** $a(\lambda_i)$ is the multiplicity of $\lambda_i$ as a root of $p_A$; the **geometric multiplicity** $g(\lambda_i)$ is the dimension of its eigenspace. In the block diagonal form above, when $j\ne i$, the block $(\lambda_j-\lambda_i)I_{n_j}+N_j$ is invertible, so only block $i$ contributes to $\ker(A-\lambda_i I)$. Therefore

\[
a(\lambda_i)=n_i,\qquad
g(\lambda_i)=\dim\ker(A-\lambda_i I)=\dim\ker N_i,\qquad
1\le g(\lambda_i)\le a(\lambda_i).
\]

!!! note "Definition (Defective eigenvalues and matrices)"

    If $g(\lambda_i)<a(\lambda_i)$, then $\lambda_i$ is a defective eigenvalue. A matrix with a defective eigenvalue is called defective.

**Example.** The matrix below has just one eigenvalue, $1$, with $a(1)=2$ and $g(1)=1$. It is therefore defective:

\[
A=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
\ker(A-I)=\operatorname{span}\left\{\binom10\right\}.
\]

!!! success "Corollary (Criterion for diagonalizability)"

    The matrix $A$ has no defective eigenvalues if and only if there is a nonsingular matrix $X$ such that $X^{-1}AX$ is diagonal.

??? proof "Proof (click to expand)"

    If $A$ has no defective eigenvalues, then $\dim\ker N_i=n_i$ for every $i$, so $N_i=0$. The block diagonal form above is therefore diagonal. Conversely, each eigenvalue of a diagonal matrix has equal geometric and algebraic multiplicities, and similarity preserves both multiplicities.

### 4.4 Jordan decomposition

!!! success "Theorem (Jordan decomposition)"

    For every $A\in\mathbb C^{n\times n}$, there is a nonsingular matrix $X$ such that

    \[
    X^{-1}AX=\operatorname{diag}(J_1,\ldots,J_\ell),\qquad
    J_j=J_{m_j}(\mu_j).
    \]

    Each $J_{m_j}(\mu_j)$ has $\mu_j$ on its diagonal, entries equal to $1$ on its first superdiagonal, and zeros elsewhere. Different blocks may have the same eigenvalue $\mu_j$.

    \[
    J_m(\mu)=\mu I_m+\sum_{k=1}^{m-1}e_ke_{k+1}^{\mathsf T},
    \]

    where $e_1,\ldots,e_m$ are the standard basis vectors.

For a fixed $\mu$, the sizes of its Jordan blocks sum to $a(\mu)$, and the number of those blocks is $g(\mu)$, since each contributes one nullspace direction after subtracting $\mu I$. Thus $A$ is diagonalizable exactly when all its Jordan blocks have size one.

---

## 5. Perturbation Theory: The Gershgorin Disk Theorem (5.2)

!!! success "Theorem 5.2.1 (Gershgorin disk theorem)"

    Suppose $X$ is nonsingular and $X^{-1}AX=D+F$, where $D=\operatorname{diag}(d_1,\ldots,d_n)$ and $F=(f_{ij})$ has zero diagonal. Set $r_i=\sum_{j\ne i}|f_{ij}|$. Then

    \[
    \lambda(A)\subseteq\bigcup_{i=1}^n\mathcal D_i,\qquad
    \mathcal D_i=\{z\in\mathbb C:|z-d_i|\le r_i\}.
    \]

??? proof "Proof (click to expand)"

    Take $\lambda\in\lambda(A)$. If $\lambda=d_i$ for some $i$, it is already in disk $i$. Otherwise, $D-\lambda I$ is nonsingular while $D+F-\lambda I$ is singular. By the factorization

    \[
    D+F-\lambda I=(D-\lambda I)\bigl(I+(D-\lambda I)^{-1}F\bigr),
    \]

    the matrix $I+M$ is singular, where $M=(D-\lambda I)^{-1}F$. Thus $-1$ is an eigenvalue of $M$ and $1\le\|M\|_\infty$. Choose a row $k$ attaining the maximum absolute row sum to get

    \[
    1\le\|M\|_\infty=\max_{1\le i\le n}\frac{\sum_{j\ne i}|f_{ij}|}{|d_i-\lambda|}
    =\frac{r_k}{|d_k-\lambda|}.
    \]

    It follows that $|\lambda-d_k|\le r_k$, so $\lambda\in\mathcal D_k$.

**Example.** Take $X=I$ for the matrix below. The three disks have centers $1,4,6$ and radii $5,7,8$, respectively:

\[
A=\begin{pmatrix}1&2&3\\2&4&5\\7&1&6\end{pmatrix},\qquad
\lambda(A)\subseteq
\{z\in\mathbb C:|z-1|\le5\}\cup
\{z\in\mathbb C:|z-4|\le7\}\cup
\{z\in\mathbb C:|z-6|\le8\}.
\]

The intervals in the handwritten notes are the intersections of the disks with the real axis. The three intervals are $[-4,6]$, $[-3,11]$, and $[-2,14]$, respectively, so

\[
\lambda(A)\cap\mathbb R\subseteq[1-5,1+5]\cup[4-7,4+7]\cup[6-8,6+8]=[-4,14].
\]

---

## 6. Homework

Exercise numbers listed in the original notes: **7.1.3, 7.1.5, and 7.1.12**.
