# Free-end cylinder at the nearest-neighbor critical point

Let $N$ be the number of sites around each row and $M$ the number of rows. Use $N,M\ge3$ of either parity, $u=M/N$, and let $\varepsilon=+1$ for periodic spins and $-1$ for antiperiodic spins. The latter reverses precisely the $M$ bonds across one horizontal period seam. There are no bonds between the first and last rows. The weight is the exponential of $K_c$ times the sum of the signed nearest-neighbor products, with
$$
 K_c=\tfrac12\log(1+\sqrt2),\qquad x=\tanh K_c=\sqrt2-1.
$$
Use the actual site count $NM$ for the bulk and the length $N$ for each free end.

## 1. Exact determinant

In the polynomial identity (S1) of [signs.md](signs.md), set all vertical wrap weights to zero and the other weights to $x$. Every surviving even subgraph has $h_2=0$. Its Pfaffian sign with horizontal twist $\alpha$ is $(-\alpha)^{h_1}$. Thus the spin partition function is
$$
 Z_\varepsilon=2^{NM}(\cosh K_c)^{2NM-N}
       \operatorname{Pf} K^{\rm cyl}_{-\varepsilon}.                 \tag{C1}
$$
The Pfaffian is positive since the spin sum is positive. The horizontal Fourier grid for the matrix is
$$
 k=2\pi(j+\delta)/N,\qquad 0\le j<N,\qquad
 \delta=\begin{cases}1/2&\varepsilon=+1,\\0&\varepsilon=-1.\end{cases}
$$
In particular the zero momentum belongs to the **antiperiodic spin** partition function.

For a given $k$, write $a=1+xe^{ik}$, $P=|a|^2$, $Q=|1-xe^{ik}|^2$, and let $S_{m,m+1}=1$ for $1\le m<M$ with other entries zero. Order the internal labels $0,2$ (horizontal) before $1,3$ (vertical). The Fourier matrix in this order is
$$
 \begin{pmatrix}H&C\\-C^{\mathsf T}&V\end{pmatrix},\qquad
 H=\begin{pmatrix}0&a\\-\bar a&0\end{pmatrix}\otimes I_M,\quad
 C=\begin{pmatrix}1&1\\-1&1\end{pmatrix}\otimes I_M,\quad
 V=\begin{pmatrix}0&I_M+xS\\-I_M-xS^{\mathsf T}&0\end{pmatrix}.
$$
Direct multiplication gives
$$
 V+C^{\mathsf T}H^{-1}C
 =\begin{pmatrix}i t I_M&T\\-T^{\mathsf T}&-i t I_M\end{pmatrix},
 \qquad
 t=\frac{2x\sin k}{P},\quad T=-\frac{1-x^2}{P}I_M+xS .
$$
Hence the determinant of the whole $k$ block is the determinant of $P(t^2 I_M+T^{\mathsf T}T)$. This follows by eliminating the top left block in the last display, then using continuity at $t=0$ and $\det H=P^M$.

The resulting tridiagonal matrix has off-diagonals $-c$, $c=x(1-x^2)=2x^2$, first diagonal entry $Q$ and all subsequent ones $Q+x^2P$. Indeed $PQ=(1-x^2)^2+4x^2\sin^2 k$. Put
$$
 \gamma=\gamma(k)=2\operatorname{arsinh}|\sin(k/2)|,\qquad
 \cosh\gamma=2-\cos k .
$$
Then $Q+x^2P=2c\cosh\gamma$ and $Q/c=\cosh\gamma+\sqrt2(\cosh\gamma-1)$. Dividing the determinant of the first $m$ rows and columns by $c^m$ gives $W_0=1$, $W_1=Q/c$ and $W_m=2\cosh\gamma\,W_{m-1}-W_{m-2}$. Thus
$$
 W_M(k)=\cosh(M\gamma)+\sqrt2\,\tanh(\gamma/2)\sinh(M\gamma).
                                                                  \tag{C2}
$$
This formula includes $W_M(0)=1$. Define
$$
 A(k)=\frac{1+\sqrt2\tanh(\gamma/2)}2,\qquad
 B(k)=\frac{1-A(k)}{A(k)} .
$$
Here $1/2\le A\le1$ and $0\le B\le1$. We have $W_M=e^{M\gamma}A(1+B e^{-2M\gamma})$. The determinant of the full matrix is the product over the $N$ modes by Fourier similarity. Taking the positive square root in (C1), and using $2\cosh^2 K_c\sqrt c=\sqrt2$, gives the exact identity
$$
 \log Z_\varepsilon
 =\frac{NM}2\log 2-N\log\cosh K_c
 +\frac12\sum_k\left[M\gamma(k)+\log A(k)
              +\log(1+B(k)e^{-2M\gamma(k)})\right].                \tag{C3}
$$
No pairing convention is needed for self-inverse momenta. In particular a momentum $\pi$ contributes with its usual single multiplicity.

## 2. Bulk, surface and finite-size remainder

Define $p_0$ and the coefficient $s_0$ of **one** end by
$$
 p_0=\frac12\log2+\frac1{4\pi}\int_0^{2\pi}\gamma(k)\,dk,\qquad
 2s_0=-\log\cosh K_c+\frac1{4\pi}\int_0^{2\pi}\log A(k)\,dk .
                                                                  \tag{C4}
$$
With $\ell_*=1/\sqrt2$ the result, including a first finite-size shift, is
$$
 \log Z_\varepsilon=p_0 NM+2s_0N
       + z_\varepsilon\left(\frac{M+\ell_*}{N}\right)+O(N^{-2})
 =p_0 NM+2s_0 N+z_\varepsilon(u)+O(N^{-1}).                       \tag{C5}
$$
The bounds are uniform for $u$ in compact subintervals of $(0,\infty)$. Dividing by $NM$ identifies $p_0$ as the bulk pressure. Cutting or reversing a seam changes the exponent by at most a constant times its length. Thus this pressure is the same as in free squares and tori.

Here is the estimate. For any $F$ smooth up to both endpoints of $[0,2\pi]$ with equal values and second derivatives there, four integrations by parts give
$$
 \widehat F_n=\frac{F'(2\pi)-F'(0)}{2\pi n^2}+O(|n|^{-4})
 \qquad(n\ne0).
$$
Use one-sided derivatives. The shifted grid retains only frequencies $n$ divisible by $N$, with phase $e^{2\pi i(n/N)\delta}$. For $\gamma$ the endpoint derivatives are $1,-1$, so
$$
 \sum_k\gamma(k)-N\widehat\gamma_0
 =-\frac{2\pi}{N}B_2(\delta)+O(N^{-3}),\qquad
 B_2(v)=v^2-v+\tfrac16.
$$
We used $\sum_{j\ne0}e^{2\pi ijv}/j^2=2\pi^2B_2(v)$ for $0\le v\le1$, obtained by two integrations by parts. The function $\log A-\ell_*\gamma$ has both endpoint derivatives zero and equal second derivatives by reflection. Its grid sum differs from $N$ times its average by $O(N^{-3})$. The first two terms under the sum in (C3) therefore contribute, after subtraction of their integrals,
$$
 -\pi v B_2(\delta)+O(N^{-2}),\qquad v=(M+\ell_*)/N.
$$

For the remaining logarithm choose $j+\delta$ in $[-N/2,N/2)$ and write $t=|j+\delta|$. On $[-\pi,\pi]$ one has $\gamma\ge c_1|k|$ for some $c_1>0$, $\gamma=|k|+O(|k|^3)$ and
$$
 B(k)=e^{-2\ell_*\gamma(k)}+O(\gamma(k)^3).
$$
The latter expansion follows by expanding $(1-\sqrt2\tanh(\gamma/2))/(1+\sqrt2\tanh(\gamma/2))$ at zero. First replace $B$ by its exponential and then use the mean value theorem for the exponentials and the cubic error in $\gamma$. Since $\log(1+y)$ is 1-Lipschitz on $y\ge0$, replacing $B e^{-2M\gamma}$ by $e^{-4\pi vt}$ inside the logarithm costs at most $C e^{-c_2 t} t^3/N^2$. This bound sums to $O(N^{-2})$. Extending the shifted integer sum to infinity costs an exponentially small tail. Thus
$$
 z_\varepsilon(v)
 =-\pi v B_2(\delta)+\frac12\sum_{j\in\mathbb Z}
                       \log(1+e^{-4\pi v |j+\delta|}).
                                                                  \tag{C6}
$$
The series is smooth on positive compact intervals, yielding both forms of (C5).

## 3. Theta constants and the zero-momentum factor

At any $v>0$ use $q=e^{-2\pi v}$, $\eta=q^{1/12}\prod_{n\ge1}(1-q^{2n})$, and the theta constants
$$
 \theta_2=\sum_{n\in\mathbb Z}q^{(n+1/2)^2},\qquad
 \theta_3=\sum_{n\in\mathbb Z}q^{n^2},\qquad
 \theta_4=\sum_{n\in\mathbb Z}(-1)^n q^{n^2}.
$$
The Jacobi triple products give $2\eta^3=\theta_2\theta_3\theta_4$ and
$$
 \begin{aligned}
 e^{z_+(v)}&=q^{-1/24}\prod_{n\ge1}(1+q^{2n-1})
              =\sqrt{\theta_3/\eta},\\
 e^{z_-(v)}&=\sqrt2\,q^{1/12}\prod_{n\ge1}(1+q^{2n})
              =\sqrt{\theta_2/\eta}.
 \end{aligned}                                                   \tag{C7}
$$
In particular $Z_-/Z_+\to\sqrt{\theta_2/\theta_3}$ when $M/N\to v$. The factor $\sqrt2$ in the second product comes from $j=0$ in (C6).

For comparison, [Greenblatt, arXiv:2407.03100v3, (2), (12)](https://arxiv.org/pdf/2407.03100v3#page=2) uses $2N$ sites around and $2M$ along the cylinder in that paper's notation, so the isotropic aspect ratio agrees. Rewriting (C7) gives
$$
 z_+=\tfrac16\log\frac{2\theta_3^2}{\theta_2\theta_4},\qquad
 z_-=\tfrac16\log\frac{2\theta_2^2}{\theta_3\theta_4}.
$$
The periodic answer agrees with [(44) of that version](https://arxiv.org/pdf/2407.03100v3#page=8). The same two expressions occur in [the published version, SciPost Phys. Core 8, 017 (2025), p. 8, (44)](https://art.torvergata.it/bitstream/2108/409524/1/Cylinder%20disorder%20observable%202025.pdf#page=8). For antiperiodic spins the answer here is **larger by $\frac12\log2$**. To locate the difference, [the step immediately before (38)–(39)](https://arxiv.org/pdf/2407.03100v3#page=7) assigns the value one to the residual factor at zero. With the continuous surface amplitude used in summing the smooth-side values, the zero mode must instead give $\sqrt2$ in that residual factor. Indeed $W_M(0)=1$ exactly, $A(0)=1/2$, and $(1+B(0))^{1/2}=\sqrt2$. Assigning the whole zero mode to the surface product would equally require adding $\frac12\log 2$ to its sum relative to the continuous-amplitude quadrature. This correction follows from the spin normalization (C1), without choosing a value for a singular eigenvector ratio.

[The finite checks](cylinder_check.py) compare both signs with direct spin sums and test (C5) against independent theta series. [Sample output](cylinder_check.txt) is included.
