# Critical free square lattice at fixed aspect ratio

Let $V=\ell L$, $\xi=L/\ell$, and $x=\sqrt2-1$. Use horizontal and vertical boundary signs $(\alpha,\beta)$ with offsets $\delta_+=0$, $\delta_-=1/2$ in
$$
 k=\frac{2\pi(j+\delta_\alpha)}{\ell},\qquad
 p=\frac{2\pi(l+\delta_\beta)}{L}
$$
for $j,l$ running over complete residue systems. We use the [four-leg convention](signs.md) with external weights $+y$, $y=\tanh\kappa$, where $\kappa$ is the dimensionless nearest-neighbor ferromagnetic coupling. Let $P_{\alpha\beta}(y)$ be its real Pfaffians, normalized to one at $y=0$. For the spin weight $\exp(\kappa\sum_{\{a,b\}}\sigma_a\sigma_b)$ each bond occurs once. The exact spin partition function is
$$
 Z_0(y)=\left(\frac{2}{1-y^2}\right)^V
   \frac{-P_{++}(y)+P_{+-}(y)+P_{-+}(y)+P_{--}(y)}2 .
                                                               \tag{F1}
$$
All asymptotic relative errors below are uniform for the **actual** aspect ratio $\xi$ in any compact subinterval of $(0,\infty)$. Neither period needs to be even.

## 1. Two different zero-mode deletions

The skew matrix acts on plane waves by
$$
 K_y(k,p)=
 \begin{pmatrix}
 0&1&1+ye^{ik}&1\\
 -1&0&1&1+ye^{ip}\\
 -1-ye^{-ik}&-1&0&1\\
 -1&-1-ye^{-ip}&-1&0
 \end{pmatrix}.
$$
Its determinant is
$$
 D_y(k,p)=(1-2y-y^2)^2+2y(1-y^2)(2-\cos k-\cos p).
$$
At $y=x$, the three sectors other than $++$ have $P_{\alpha\beta}=\prod_{k,p}\sqrt{D_x(k,p)}>0$. In the periodic-periodic sector the zero-momentum block has Pfaffian $1-2y-y^2$, and
$$
 P_{++}(y)=(1-2y-y^2)P^\circ(y),\qquad
 P^\circ(y)=\prod_{(k,p)\ne(0,0)}\sqrt{D_y(k,p)}
                                                               \tag{F2}
$$
on the periodic grid. Indeed the determinant of the full matrix is the product of the determinants by Fourier similarity. The signs follow by continuation from $y=0$, since $D_y>0$ for all nonzero momenta on $0\le y<1$, and the right side of (F2) is analytic through $x$.

The quantity $P^\circ$ deletes the **whole four-dimensional** constant block. To delete just the two null directions at criticality, define unit vectors in the internal coordinates
$$
 v=(0,-1/2,1/\sqrt2,-1/2)^{\mathsf T},\qquad
 u=(1/\sqrt2,-1/2,0,1/2)^{\mathsf T}.
$$
Use them in order $v,u$ with constant spatial profile $V^{-1/2}$, writing $v_0,u_0$ for the resulting real orthonormal vectors. Direct multiplication gives
$$
 K_y(0,0)u=(x-y)v,\qquad K_y(0,0)v=-(x-y)u .
$$
The plane and its orthogonal complement are invariant. In a positively oriented orthonormal basis starting with $v_0,u_0$, denote the Pfaffian on the complement by $P^+(y)$. Thus
$$
 P_{++}(y)=(x-y)P^+(y),\qquad
 P^+(y)=(1+\sqrt2+y)P^\circ(y),\qquad
 P^+(x)=2\sqrt2\,P^\circ(x)=-P'_{++}(x).                      \tag{F3}
$$
Here the derivative is with respect to $y$. In particular the complementary constant pair is nonsingular. Equivalently, adding $s(v_0u_0^{\mathsf T}-u_0v_0^{\mathsf T})$ to the critical matrix gives Pfaffian $sP^+(x)$. This fixes the sign and size of a normalized zero-mode insertion. Each constant leg evaluated at a specified site carries $V^{-1/2}$.

## 2. Exact products

From now on all Pfaffians are evaluated at $x$. Set
$$
 d=\sqrt{x(1-x^2)}=\sqrt2\,x,\qquad
 \gamma(k)=\operatorname{arcosh}(2-\cos k)
          =2\operatorname{arsinh}|\sin(k/2)|.
$$
Since $1-x^2=2x$, the spin prefactor per site in (F1) is $1/x$. The critical determinant factors as
$$
 D_x(k,p)=2x(1-x^2)(2-\cos k-\cos p)
         =d^2 e^{\gamma(k)}|1-e^{-\gamma(k)}e^{ip}|^2 .
$$
The vertical phases are the $L$ roots of $z^L=\beta$, so $\prod_p(1-r e^{ip})=1-\beta r^L$. Taking the product of the positive square roots, with the zero included for $++$, gives
$$
 P_{\alpha\beta}
  =d^V\exp\left(\frac L2\sum_{k\in\alpha}\gamma(k)\right)
        \prod_{k\in\alpha}(1-\beta e^{-L\gamma(k)}).             \tag{F4}
$$
For $k=0$ in the periodic grid the product over $p\ne0$ instead equals $L d^{L-1}$ by evaluating $(z^L-1)/(z-1)$ at one. This yields
$$
 P^\circ=\frac Ld\,d^V
 \exp\left(\frac L2\sum_{k\in+}\gamma(k)\right)
 \prod_{k\in+,\ k\ne0}(1-e^{-L\gamma(k)}).                      \tag{F5}
$$
In particular the factor from removing a single momentum in the determinant square root is $L/d$. The products (F4) and (F5) use each grid point once, including any unpaired momentum at $\pi$.

## 3. Uniform finite-size estimates

Define the pressure constant and normalized Pfaffians by
$$
 p_0=\tfrac12\log2+\frac1{4\pi}\int_0^{2\pi}\gamma(k)\,dk,
 \qquad \mathcal P=x^{-V}e^{-Vp_0}P
                                                               \tag{F6}
$$
for each of the quantities $P$ above. The $\frac12\log 2$ is $\log(d/x)$. We identify $p_0$ as the bulk spin pressure below.

The periodic Fourier coefficients of $\gamma$ satisfy
$$
 \widehat\gamma_n=-\frac1{\pi n^2}+O(|n|^{-4})\qquad(n\ne0).
$$
Indeed $\gamma(k)=2\operatorname{arsinh}(\sin(k/2))$ on $[0,2\pi]$ is smooth up to the endpoints, with equal values, first derivatives $1,-1$, and equal second derivatives there. Four integrations by parts give the estimate. Summing its absolutely convergent Fourier series over the shifted grid retains precisely frequencies divisible by $\ell$. Hence for $\delta=\delta_\alpha$,
$$
 \sum_{k\in\alpha}\gamma(k)-\ell\widehat\gamma_0
 =-\frac{2\pi}{\ell} B_2(\delta)+O(\ell^{-3}),\qquad
 B_2(t)=t^2-t+\tfrac16 .
$$
Here $\sum_{n\ne0} e^{2\pi int}/n^2=2\pi^2B_2(t)$ on $[0,1]$, also by two integrations by parts. After the normalization (F6), the common exponential in (F4) or (F5), including $d^V$, thus becomes
$$
 e^{-\pi\xi B_2(\delta)}(1+O(\ell^{-2})).                      \tag{F7}
$$

Use representatives $a\in\mathbb Z+\delta$ in $[-\ell/2,\ell/2)$ with $k=2\pi a/\ell$. Uniformly on $[-\pi,\pi]$ we have $\gamma(k)\ge c|k|$ for some $c>0$ and $\gamma(k)=|k|+O(|k|^3)$. For each $a\ne0$ the two arguments $L\gamma(k)$ and $2\pi\xi|a|$ differ by $O(|a|^3/\ell^2)$ and both exceed $c'|a|$ for a fixed $c'>0$. On the interval between them the derivative of $\log(1-\beta e^{-s})$ is bounded in absolute value by $C e^{-c'|a|}$, since $|a|\ge1/2$. Thus in the sum of logarithms the replacement costs $O(\ell^{-2})$ in total. Extending to the full shifted integer lattice adds an exponentially small tail. The $a=0$ factor is separately two for $+-$, zero for $++$, and omitted in (F5). This argument also controls the end of the grid when only one of the two representatives at $|k|=\pi$ is present.

## 4. Theta constants and the periodic zero pair

Write $q=e^{-\pi\xi}$ and define
$$
 \eta=q^{1/12}\prod_{n\ge1}(1-q^{2n}),\qquad
 \theta_2=\sum_{n\in\mathbb Z}q^{(n+1/2)^2},\quad
 \theta_3=\sum_{n\in\mathbb Z}q^{n^2},\quad
 \theta_4=\sum_{n\in\mathbb Z}(-1)^n q^{n^2}.
$$
Put $\rho=1+O(\ell^{-2})$ with the error allowed to differ between formulas. Equations (F4)–(F7) and the Jacobi triple product give
$$
 \begin{aligned}
 \mathcal P_{+-}
  &=2q^{1/6}\prod_{n\ge1}(1+q^{2n})^2\,\rho
    =\frac{\theta_2}{\eta}\,\rho,\\
 \mathcal P_{-+}
  &=q^{-1/12}\prod_{n\ge1}(1-q^{2n-1})^2\,\rho
    =\frac{\theta_4}{\eta}\,\rho,\\
 \mathcal P_{--}
  &=q^{-1/12}\prod_{n\ge1}(1+q^{2n-1})^2\,\rho
    =\frac{\theta_3}{\eta}\,\rho,\\
 \mathcal P_{++}&=0,\qquad
 \mathcal P^\circ=\frac Ld\,\eta^2\,\rho,\qquad
 \mathcal P^+=\frac{2L}{x}\,\eta^2\,\rho .
 \end{aligned}                                                \tag{F8}
$$
For example the product left in (F5) contributes $\prod_{n\ge1}(1-q^{2n})^2$ up to relative error $O(\ell^{-2})$, which together with $q^{1/6}$ gives $\eta^2$. For any nonzero sector $s$ and the corresponding index $j$ in (F8),
$$
 \frac{P^+}{P_s}=\frac{2L}{x}\frac{\eta^3}{\theta_j}
              (1+O(\ell^{-2}))=\Theta(\ell).                  \tag{F9}
$$
All the products defining the limiting positive factors converge uniformly on the specified aspect-ratio sets and are bounded away from zero there.

Finally $\theta_2\theta_3\theta_4=2\eta^3$ by multiplying the triple products. Substitution into (F1) gives
$$
 \log Z_0(x)-Vp_0
 =\log\frac{\theta_2+\theta_3+\theta_4}
             {(4\theta_2\theta_3\theta_4)^{1/3}}
   +O(\ell^{-2}).                                             \tag{F10}
$$
This proves the fixed-shape limit also along sequences of aspect ratios tending to a positive finite value, by continuity. The error displayed uses the actual ratio. Equation (F10) identifies $p_0$ as the thermodynamic pressure along squares. To see independence of how both periods diverge, tile a large rectangle by squares of fixed side $b$, leaving strips of area at most $b(\ell+L)$. Remove the bonds between squares and all bonds touching the strips, and close the individual squares periodically. The change of $\log Z$ is bounded by $|\kappa|$ times the number of bond changes, $O(V/b+b(\ell+L))$. The free spins in the strips contribute at most $b(\ell+L)\log 2$. After division by $V$ take both lengths to infinity and then $b$ to infinity. This gives the same $p_0$.
