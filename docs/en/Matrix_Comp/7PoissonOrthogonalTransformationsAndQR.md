# Lecture 7: Two-Dimensional Poisson Equations, Orthogonal Transformations, and QR Factorization

This lecture finishes the fast solver for the two-dimensional Poisson equation, then begins the course unit on orthogonalization and least squares (Chapter 4 in the handwritten notes), covering Householder reflectors, Givens rotations, and QR factorization.

---

## 1. The Two-Dimensional Poisson Equation

Consider the Dirichlet problem on the rectangle $\Omega=[\alpha_x,\beta_x]\times[\alpha_y,\beta_y]$. The Poisson equation holds in the interior, and $g$ prescribes the boundary values.

\[
\Delta u=u_{xx}+u_{yy}=-f(x,y),\qquad u|_{\partial\Omega}=g(x,y).
\]

Divide the two coordinate intervals into $m_x$ and $m_y$ subintervals, with $n_1=m_x-1$ and $n_2=m_y-1$ interior nodes, respectively. The mesh sizes and nodes are

\[
h_x=\frac{\beta_x-\alpha_x}{m_x},\qquad h_y=\frac{\beta_y-\alpha_y}{m_y},\qquad x_i=\alpha_x+ih_x,\quad y_j=\alpha_y+jh_y.
\]

Write $u_{ij}\approx u(x_i,y_j)$ and $f_{ij}=f(x_i,y_j)$. At the interior nodes the five-point stencil is

\[
\frac{u_{i-1,j}-2u_{ij}+u_{i+1,j}}{h_x^2}+\frac{u_{i,j-1}-2u_{ij}+u_{i,j+1}}{h_y^2}=-f_{ij}.
\]

Move the known boundary terms to the right and use the negative Laplacian. Let $T_n^{(DD)}=\operatorname{tridiag}(-1,2,-1)$ be the one-dimensional difference matrix with Dirichlet conditions at both ends, without the mesh factor. Stack the interior grid values by columns and write $U=(u_{ij})\in\mathbb R^{n_1\times n_2}$ and $u=\operatorname{vec}(U)$. Then

\[
Au=b,\qquad A=I_{n_2}\otimes A_1+A_2\otimes I_{n_1},\qquad A_1=h_x^{-2}T_{n_1}^{(DD)},\quad A_2=h_y^{-2}T_{n_2}^{(DD)}.
\]

The right-hand side $b$ contains $f_{ij}$ plus adjacent boundary values multiplied by $h_x^{-2}$ or $h_y^{-2}$ as appropriate. For instance, at $i=1$ add $h_x^{-2}g(\alpha_x,y_j)$. If $h_x=h_y=h$, multiply the system by $h^2$ to obtain the unscaled Kronecker sum in the notes: its first term is block diagonal with $T_{n_1}^{(DD)}$ blocks; the second is block tridiagonal with diagonal blocks $2I_{n_1}$ and neighboring blocks $-I_{n_1}$.

### 1.1 Reduction to a Sylvester Equation

Reshape $b$ into a matrix $B$ of the same size as $U$. Using $\operatorname{vec}(MUN^{\mathsf T})=(N\otimes M)\operatorname{vec}(U)$ gives

\[
A_1U+UA_2^{\mathsf T}=B.
\]

If $V^{-1}A_1V=D_1=\operatorname{diag}(\lambda_1,\ldots,\lambda_{n_1})$ and $W^{-1}A_2W=D_2=\operatorname{diag}(\mu_1,\ldots,\mu_{n_2})$, set

\[
\widetilde U=V^{-1}UW^{-\mathsf T},\qquad \widetilde B=V^{-1}BW^{-\mathsf T}.
\]

Multiply the Sylvester equation on the left by $V^{-1}$ and on the right by $W^{-\mathsf T}$ to obtain

\[
D_1\widetilde U+\widetilde U D_2^{\mathsf T}=\widetilde B.
\]

Thus, if every $\lambda_i+\mu_j\ne0$, divide entrywise and transform back:

\[
\widetilde u_{ij}=\frac{\widetilde b_{ij}}{\lambda_i+\mu_j},\qquad U=V\widetilde U W^{\mathsf T}.
\]

### 1.2 Sine Eigenvectors and FFT

Take $n_1=n_2=n$ as an example. Let $\theta_j=j\pi/(n+1)$. The eigenvectors and eigenvalues of the one-dimensional difference matrix are

\[
s^{(j)}=(\sin\theta_j,\sin(2\theta_j),\ldots,\sin(n\theta_j))^{\mathsf T},\qquad T_n^{(DD)}s^{(j)}=4\sin^2(\theta_j/2)s^{(j)}.
\]

??? proof "Verification of the sine eigenvectors (click to expand)"

    Write $s_k=\sin(k\theta_j)$, so $s_0=s_{n+1}=0$. The first row uses $2s_1-s_2$, the interior rows use $-s_{k-1}+2s_k-s_{k+1}$, and the last row uses $-s_{n-1}+2s_n$. All three take the form

    \[
    -s_{k-1}+2s_k-s_{k+1}=2(1-\cos\theta_j)s_k=4\sin^2(\theta_j/2)s_k.
    \]

    The first equality follows from the sine addition formula and holds at the endpoints as well. Since $j=1,\ldots,n$, all eigenvalues are positive. $\square$

Scaling the vectors by $\sqrt{2/(n+1)}$ gives the orthonormal DST-I sine basis. Apply discrete sine transforms along both directions to obtain $\widetilde B$, divide by the corresponding eigenvalue sums, and apply the inverse transforms. With FFT-based DST-I on lines of length $n$, each line costs $O(n\log n)$ and the full $n\times n$ interior grid costs $O(n^2\log n)$.

---

## 2. Householder Reflectors

!!! info "Definition (Householder matrix)"

    For nonzero $v\in\mathbb R^m$, define $\beta=2/(v^{\mathsf T}v)$ and

    \[
    P=I-\beta vv^{\mathsf T}.
    \]

    The matrix $P$ is symmetric and orthogonal. Since $(vv^{\mathsf T})^2=(v^{\mathsf T}v)vv^{\mathsf T}$, expanding $P^2$ gives $P^2=I$. Geometrically it fixes the component in $v^\perp$ and reverses the component along $v$.

### 2.1 Mapping a Vector to the First Coordinate Axis

Given $x\ne0$, we want $Px$ to be zero except in the first coordinate. Set $v=x+\alpha e_1$. Using $v^{\mathsf T}x=\|x\|_2^2+\alpha x_1$ and $v^{\mathsf T}v=\|x\|_2^2+2\alpha x_1+\alpha^2$ gives

\[
Px=\frac{\alpha^2-\|x\|_2^2}{v^{\mathsf T}v}x-\frac{2\alpha v^{\mathsf T}x}{v^{\mathsf T}v}e_1.
\]

Choose $\alpha=\pm\|x\|_2$ with $v\ne0$. Then $v^{\mathsf T}v=2v^{\mathsf T}x$, so $Px=-\alpha e_1$. Numerically, choosing $\alpha=\operatorname{sign}(x_1)\|x\|_2$, with $\operatorname{sign}(0)=1$, avoids cancellation in the first component. Scaling $v$ does not change $P$; if $v_1\ne0$, it may be scaled to 1.

In practice, do not form $P$ explicitly; apply the rank-one update:

\[
Px=x-\beta v(v^{\mathsf T}x),\qquad PA=A-\beta v(v^{\mathsf T}A).
\]

### 2.2 Block Representation of Multiple Reflectors

!!! success "Proposition (Compact block representation)"

    If $Q=P_1\cdots P_r$ is a product of $r$ Householder matrices, there are $W,Y\in\mathbb R^{m\times r}$ such that

    \[
    Q=I+WY^{\mathsf T}.
    \]

    If the reflector vectors $v_j$ are normalized beforehand, the columns of $Y$ may be taken to be these unit vectors; they need not be mutually orthogonal.

??? proof "Recursion for appending one reflector (click to expand)"

    If $Q=I+WY^{\mathsf T}$, appending $P=I-\beta vv^{\mathsf T}$ gives

    \[
    QP=Q-\beta Qvv^{\mathsf T}=I+WY^{\mathsf T}-\beta Qvv^{\mathsf T}.
    \]

    Set $z=-\beta Qv$, $W_+=[W\ z]$, and $Y_+=[Y\ v]$. Then $QP=I+W_+Y_+^{\mathsf T}$. Induction from $Q=I$ proves the result. $\square$

This representation applies a product of reflectors to a block of columns through matrix products: $QA=A+W(Y^{\mathsf T}A)$.

---

## 3. Givens Rotations

The matrix $G=G(i,k,\theta)$ equals the identity except for its $2\times2$ block in the coordinate plane spanned by $i,k$. With $c=\cos\theta$ and $s=\sin\theta$, use the convention

\[
G_{\{i,k\},\{i,k\}}=\begin{pmatrix}c&s\\-s&c\end{pmatrix}.
\]

For $y=G^{\mathsf T}x$, coordinates other than $i,k$ are unchanged, and

\[
y_i=cx_i-sx_k,\qquad y_k=sx_i+cx_k.
\]

If $r=\sqrt{x_i^2+x_k^2}>0$, set $c=x_i/r$ and $s=-x_k/r$ to obtain $y_i=r$ and $y_k=0$. If both coordinates vanish, take $c=1$ and $s=0$. In practice a stable $\operatorname{hypot}(x_i,x_k)$ can be used for $r$. Unlike a Householder reflector that can eliminate an entire segment at once, a Givens rotation changes just two coordinates and is suited to eliminating entries individually.

---

## 4. The QR Factorization

!!! success "Theorem (Full QR factorization)"

    Every $A\in\mathbb R^{m\times n}$ can be written as

    \[
    A=QR,\qquad Q\in\mathbb R^{m\times m},\quad Q^{\mathsf T}Q=I_m,\quad R\in\mathbb R^{m\times n},\quad r_{ij}=0\ (i>j).
    \]

    In the rectangular case $R$ is upper trapezoidal. If $A$ is square, then $\det(A)=\det(Q)\det(R)=\pm\det(R)$.

??? proof "Proof using Householder reflectors (click to expand)"

    For one column, choose $Q_1$ so that $Q_1^{\mathsf T}a_1=r_{11}e_1$; if $a_1=0$, take the identity. For the general case, premultiply $A=[a_1\ A_2]$ by $Q_1^{\mathsf T}$ and partition:

    \[
    Q_1^{\mathsf T}A=\begin{pmatrix}r_{11}&w^{\mathsf T}\\0&C\end{pmatrix}.
    \]

    Factor the trailing block as $C=Q_2R_2$. Then

    \[
    Q=Q_1\begin{pmatrix}1&0\\0&Q_2\end{pmatrix},\qquad R=\begin{pmatrix}r_{11}&w^{\mathsf T}\\0&R_2\end{pmatrix}.
    \]

    Hence $A=QR$. Recursing until no rows or columns remain yields the full factorization. $\square$

### 4.1 Column Spaces under Full Column Rank

!!! success "Proposition (Leading column spans and orthogonal complement)"

    If $\operatorname{rank}(A)=n$ and $m\ge n$, write $A=[a_1,\ldots,a_n]$ and $Q=[q_1,\ldots,q_m]$. Then $r_{kk}\ne0$ for $k=1,\ldots,n$, and

    \[
    \operatorname{span}\{a_1,\ldots,a_k\}=\operatorname{span}\{q_1,\ldots,q_k\},\qquad k=1,\ldots,n.
    \]

    \[
    \operatorname{Ran}(A)=\operatorname{span}\{q_1,\ldots,q_n\},\qquad \operatorname{Ran}(A)^\perp=\operatorname{span}\{q_{n+1},\ldots,q_m\}.
    \]

??? proof "Proof (click to expand)"

    The top $n$ rows of $R$ form an invertible upper triangular matrix because $Q$ is invertible and $A$ has full column rank. Thus every $r_{kk}$ is nonzero. The formula $a_j=\sum_{i=1}^{j}r_{ij}q_i$ gives inclusion of the leading column spans, and both have dimension $k$, giving equality. Take $k=n$ for the column space; the remaining orthogonal columns span its orthogonal complement. $\square$

!!! example "Shape example: five rows and three columns"

    For $A\in\mathbb R^{5\times3}$ the full factorization uses a $5\times5$ matrix $Q$, and the final two rows of $R$ vanish.

    \[
    [a_1\ a_2\ a_3]=[q_1\ q_2\ q_3\ q_4\ q_5]\begin{pmatrix}r_{11}&r_{12}&r_{13}\\0&r_{22}&r_{23}\\0&0&r_{33}\\0&0&0\\0&0&0\end{pmatrix}.
    \]

    \[
    a_1=r_{11}q_1,\qquad a_2=r_{12}q_1+r_{22}q_2,\qquad a_3=r_{13}q_1+r_{23}q_2+r_{33}q_3.
    \]

---

## 5. Homework

Exercises listed in the notes: P5.1.2 and P5.1.8.
