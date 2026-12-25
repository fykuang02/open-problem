# Five-dimensional proof with an angular-momentum dependent boundary layer

**Theorem.** Every nonempty bounded open $\Omega\subset\mathbb R^5$ satisfies
$$
 \lambda_{m+1}(\Omega)\le
 \frac{j_{5/2,1}^2}{j_{3/2,1}^2}\lambda_m(\Omega)
 \qquad(m\ge1).
$$
Use the notation of the [main proof](README.md) and the [four-dimensional appendix](appendix4.md), here with $A=j_{3/2,1}^2$, $B=j_{5/2,1}^2$, $\delta=B-A$ and $\tau=11/20$. Besides the different compression, the important change is in high harmonic degrees. A pointwise estimate in the interior can leave a negative term. We bound its support and use a boundary trace controlled by the exterior form.

## 1. Topological step

Write $\omega=(x,t)\in\mathbb S^4\subset\mathbb R^4\times\mathbb R$, let $X(x)$ be the quaternion matrix of the four-dimensional proof, and set
$$
 S(\omega)=\begin{pmatrix}tI_2&X(x)\\X(x)^*&-tI_2\end{pmatrix}.
$$
This is Hermitian, linear in $\omega$, and $S^2=I_4$ on the sphere. Its negative eigenbundle has frames on the complements of the south and north poles, respectively, given by the columns
$$
 \frac{1}{\sqrt{2(1+t)}}\binom{-X(x)}{(1+t)I_2},
 \qquad
 \frac{1}{\sqrt{2(1-t)}}\binom{(1-t)I_2}{-X(x)^*}.
$$
On the equator the first frame is the second multiplied on the right by $-X(x)$. For $m$ copies the transition is $I_m\otimes[-X(x)]$. Its integral of the closed matrix three-form of Appendix 4, §1, is nonzero, so the transition is not null-homotopic. Indeed a continuous extension to the ball into the general linear group could be approximated uniformly by a smooth one, followed by a straight homotopy at the boundary, contrary to that integral. A trivialization of the bundle would express the transition as a product of maps each extending to a hemisphere, making it null-homotopic. Thus the bundle is nontrivial.

With $\lambda_m=A$ the Hermitian compression of $h(r)S(\omega)$ on $E\otimes_{\mathbb R}\mathbb C^4$ therefore has a kernel at some center. Otherwise its positive spectral bundle on a large ball would be trivial and restrict on the sphere to the nontrivial bundle just described, by the projection argument of the main text. Take a nonzero $U$ in this kernel. Use a unit $e$ in $\mathbb C^4$ viewed as $\mathbb R^8$ and the corresponding real complement $v$ as before, taking the ball integral against the ground state $\phi$ below. It suffices to prove (9) of Appendix 4.

## 2. Scalar forms and low degrees

Use the functions $\Phi$ of Appendix 4, §2, now with $\phi(r)=\Phi_{5,A}(r^2)$ and $\psi(r)=\Phi_{7,B}(r^2)$. Set $f=r^2\phi$ and take $h$ to be $r\psi/\phi$ normalized at one inside, and one outside. Set $H=h^2$, $a=1-H$. Then $-f''+2f/r^2=Af$ and $hf$ satisfies the equation with eigenvalue $B$ and centrifugal coefficient $6$. In particular $h'(1)=0$.

For degree $k$ let $L=k(k+3)$, $l=L+2$, and use radial unknown $Y=r^2U$. The coefficient matrices of $S$ satisfy the identities for $T_j$ in Appendix 4, by polarization. In the angular derivation $DX^*=5+2\mathcal E-X\bar D$ with $X$ now the linear extension of $S$. This gives $S^*\Lambda S=\Lambda+4+2K$ and $K^2+3K=\Lambda$. Thus the two-copy matrix has lower right entry $-3$ and off-diagonal $\sqrt L$. For $k\ge1$ the angular bound (6) holds whenever
$$
 c_0>0,\qquad c_1\ge\max(2k,4L/c_0-6).
 \tag{12}
$$
It is a bound on the angular integral at each $r$, so the costs may depend on $r$. The form (10) of Appendix 4 becomes
$$
\begin{aligned}
 &\int_0^1 \big\{(a+\eta)|y'|^2+
 [(a+\eta)(l/r^2-A)+a'f'/f-c H/r^2]|y|^2\big\}\,dr\\
 &+\int_1^\infty\{\eta|y'|^2+
 [\delta-\eta A+(\eta l-4-c)/r^2]|y|^2\}\,dr ,
\end{aligned}
\tag{13}
$$
for $(\eta,c)=(0,c_0)$ along $e$ and $(\tau,c_1)$ on its complement.

For $0\le k\le3$ take $c_0=c_1=2k$, using $K=0$ on constants. In degree zero the argument for (11) of Appendix 4 applies verbatim with $T=-\partial_r^2+2/r^2$. In particular the part with coefficient $\eta$ inside is nonnegative under the zero-mean constraint against $f$. The remaining interior part is the nonnegative ground-state form.

For degrees one to three use $g=r^{k+2}\exp(-d r^2-b r^4)$ with these values.

| Degree | Component | $d$ | $b$ |
|---|---|---|---|
| 1 | along $e$ | 2 | 0 |
| 1 | complement | $151/100$ | $9/50$ |
| 2 | both | $3/2$ | 0 |
| 3 | along $e$ | 1 | 0 |
| 3 | complement | $5/2$ | 0 |

The completed interior form is
$$
 \int_0^1 \{(a+\eta)g^2|(y/g)'|^2+W|y|^2\}\,dr
 +\eta(k+2-2d-4b)|y(1)|^2
$$
where, with $s=r^2$ and $Z=d+2bs$,
$$
 W=(a+\eta)\{2Z(2k+5)+8bs-4Z^2s-A\}
  +a'\{f'/f-(k+2)/r+2Zr\}-2kH/r^2 .
$$
The certificate proves $W>0$. Only the complementary degree-one term has negative interface coefficient. On the exterior the potential is positive by endpoint checks except possibly for the complementary components in degrees zero and one. For these two use the exterior square completion of Appendix 4 with
$$
 J_0=3/2-7/(5r^2),\qquad J_1=9/5-21/(20r^2).
$$
The checked residual is $V_{\rm out}+\tau(J_k'-J_k^2)>0$ for the exterior potential of (13). The interface is covered because $J_0(1)>0$ and $3-2(151/100)-4(9/50)+J_1(1)=1/100$.

## 3. All higher degrees

Let $k\ge4$, $\lambda=L-18=(k-3)(k+6)\ge10$, and $q=\sqrt{\lambda}$. We compare (13) to its degree-three expressions on the same radial test functions. The profile check below gives
$$
 a/H\ \ge\ \tfrac52(1-r)^2\qquad(0<r<1).
 \tag{14}
$$
In the interior take
$$
 c_0=6+\lambda a/H,\qquad
 c_1=\max(2k,4L/c_0-6).
$$
The degree-three lower bound along $e$ is unchanged, since $a\lambda=(c_0-6)H$. The apparent singularity of $c_0$ at zero cancels in $c_0H=6H+\lambda a$. Only the potential uses these costs, so no derivatives of them occur. For $v$ the extra potential times $r^2$ is
$$
 (a+\tau)\lambda-(c_1-6)H .
$$
On the $2k$ branch it is nonnegative since $2(k-3)/\lambda=2/(k+6)\le1/5$. On the other branch $c_1-6\le4\lambda/c_0$, because $c_0\ge6$. Thus the extra potential is at least $\lambda(\tau-4/c_0)/r^2$ on that branch. By (14) it can be negative only in $1-D<r<1$, $D=3/(4q)$, since $6+(5/2)(3/4)^2>4/\tau$. In that layer $r>3/4$ and it is bounded below by
$$
 -\lambda (2/3-11/20)\,16/9=-28\lambda/135 .
$$

To pay for this term use **only** the derivative square remaining after the degree-three completion and the exterior estimate below. For $v$ in degree three, $g=r^5\exp(-5r^2/2)$ is increasing on $(0,1)$. Writing $y=g(y/g)$, integrating towards one and using $g(r)/g(t)\le1$ for $r\le t\le1$ gives
$$
 |y(r)|^2\le \tfrac54 |y(1)|^2+
 5(1-r)\int_r^1 g^2|(y/g)'|^2\,dt .
$$
Integrating over the layer and multiplying by $28\lambda/135$ bounds the loss by
$$
 \tfrac7{36}q|y(1)|^2+\tfrac7{24}\int_0^1 g^2|(y/g)'|^2\,dr .
$$
The second coefficient is less than $\tau$. The degree-three complementary interface term is zero.

In the exterior take $c_0=9$ and $c_1=\max(2k,4L/9-6)$. The term along $e$ is nonnegative since $\delta>13$. For the complement, $c_1-6\le4\lambda/9$ on either branch. The degree-three potential is $\delta-\tau A+1/r^2\ge 2/r^2$, since $\delta-\tau A>1$. Hence the exterior complement dominates
$$
 \int_1^\infty \left(\tau|y'|^2+
    (2+19\lambda/180)|y|^2/r^2\right)\,dr
 \ \ge\ \tfrac15 q|y(1)|^2 .
$$
For the last step use the square with $y'+4q y/(11r)$. The potential left over, multiplied by $r^2$, is $2+13q^2/396-q/5>0$. Since $1/5>7/36$, this covers the entire interface loss. The argument is valid on each harmonic degree with finite form norm and the original angular sum converges, proving (9) for arbitrary $U$ with the stated mean condition.

## 4. Finite certificate

Run `python -B -I check5.py` using standard Python 3. See the [source](check5.py) and [output](output5.txt). The algorithm of Appendix 4, §5, applies with the following explicit changes.

* The brackets for $A,B$ are $[20.19072855642662997452,20.19072855642662997453]$ and $[33.21746191426836885992,33.21746191426836885993]$. The slope at one of each $\Phi$ as a function of $s$ is below $-1/5$. The uniform endpoint series bound uses $34$ in place of $27$ and hence $2\cdot61\cdot34^{61}/123!$ for the tail.
* Use $n=5,7$ for the regularized functions $P,Q$ of $u=1-s$. The normalization factor is below five. The common tail for value, derivative and divided derivative at degree 22 is $20(j+2)68^{j+1}/(2j+3)!$ at $j=23$, by the same binomial expansion and ratio test. Positivity of $P,Q$ identifies the first roots.
* With the same regular $V=(da/du)/u$ as in the main text, $a'\{f'/f-(k+2)/r+2Zr\}=2V\{u[k+2s(P'/P-Z)]+2s\}$ where $P'$ is a derivative in $u$. All six interior checks, plus the two exterior checks in $1/r$, use 4,096 equal closed intervals with integer outward rounding. The smallest certified interior margin is $171/100000$.
* On these same cells the script proves $V>7/5$ and $H<(7/25)(1+r)^2$, using an integer square root to lower-bound $r=\sqrt s$. Integration from $u=0$ gives $a\ge(7/10)u^2$. Since $u=(1-r)(1+r)$, this proves (14).

These bounds close the high-degree argument and the five-dimensional theorem.
