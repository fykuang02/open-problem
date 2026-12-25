# Exact covariance of the auxiliary-spin charges

This supplement derives the closed Cauchy kernel in [Ilievski, Medenjak and Prosen, supplemental Eq. (S32)](https://arxiv.org/pdf/1506.05049#page=8) for the open-interval charge representatives defined in (X1). The expression was given there with a general derivation left open. We do not require identification of finite periodic transfer matrices with these interval operators or a spectral-gap assertion about the periodic construction. The finite-length bound (X6) is proved independently.

Let $s\le S$ be positive half-integral spins (integers included), $u,v$ real parameters, $n=2s+1,\ m=2S+1,\ a=S-s,\ b=S+s+1$. Thus $b-a=n$ and $a+b=m$. Use $t=s(s+1),t'=S(S+1),d=u^2+n^2/4,d'=v^2+m^2/4$. For the full scalar charges of [the transfer calculation](laxoverlap.md) one has
$$
 \begin{aligned}
  \lim_{N\to\infty}\frac1N\langle Z_{[1,N]}^s(u),Z_{[1,N]}^S(v)\rangle
 &=\frac{\kappa_{s,S}(u-v)}{\sqrt{t t'}},\\
 \kappa_{s,S}(z)
 &=\frac1{nm}\sum_{x=a+1}^{b-1}
      (x^2-a^2)(b^2-x^2)\frac{x}{x^2+z^2}.
 \end{aligned}                                                    \tag{K1}
$$
In particular the change of normalization $Z^s\mapsto\sqrt t\,Z^s/d$ gives $\kappa/(dd')$. The sum has unit steps. Writing $x=a+l$ gives exactly the four linear factors of (S32).

## 1. The mixed propagation matrix

Use the rank paths in (X6) and the channel blocks computed in (Y3) of [the conductance proof](conductance.md). They apply without $u=s$. The absorption tail goes to zero at every fixed spin and real spectral parameter, since the finite chain of ranks has all downward probabilities positive. Thus summing path amplitudes times their conjugate partners is absolutely convergent by Cauchy–Schwarz. By orthogonality of first sites the spatially normalized interval limit is the Cesàro average of common-anchor sums and equals the infinite common-anchor sum.

We specify phases for the mixed calculation. Identify rank one in the two spaces by the normalized generators and rank zero by the identity. Choose each subsequent rank's phase to make the up block of the Hermitian left multipliers $X\mapsto T_c X$ have the same normalized intertwiner for both auxiliary spins. This is possible by multiplicity one and the nonzero up norms. The down blocks then also have matching phases by adjointness in each Cartesian component. The common factors in the vector channel are $-l$ on moving up and $l+1$ on moving down, divided by the corresponding $d$. Within a rank the vector channel is $-iu$ times the rotation generators divided by $d$, by (Y3). The two initial singlets agree with these phase choices. Hence the mixed positive-rank matrix $R$ of products of coefficients, **without** absolute values, has rows indexed by the input rank $l=1,\ldots,n-1$:
$$
 \begin{aligned}
 R_{ll}&=(1-c_l/(2d))(1-c_l/(2d'))+uv c_l/(dd'),\\
 R_{l,l+1}&=l^2\sqrt{B_l B'_l}/(dd'),\\
 R_{l,l-1}&=(l+1)^2\sqrt{A_l A'_l}/(dd'),
 \qquad c_l=l(l+1).
 \end{aligned}                                                    \tag{K2}
$$
Here $A,B$ are as in the conductance proof and primes change the auxiliary spin. The entry at $l=1$ going to zero equals $4\sqrt{tt'}/(3dd')$ and is extracted separately. The absolute matrix has spectral radius less than one, since its surviving row sums after many steps are bounded by the geometric mean of the corresponding single-spin survival probabilities.

Write $C=\operatorname{diag}(c_l)$. The matrix $2dd'C^{-1}(1-R)$ is similar by diagonal rescaling to $(u-v)^2+H$. The symmetric tridiagonal $H$ has
$$
 H_{ll}=\frac{n^2+m^2}4-\frac{l(l+1)}2,\quad
 H_{l,l+1}=-\frac12\sqrt{\frac{l(l+2)(n^2-(l+1)^2)(m^2-(l+1)^2)}
                                  {(2l+1)(2l+3)}} .             \tag{K3}
$$
This follows by taking the geometric mean of the two off-diagonals. The desired overlap is the absorption coefficient times $[(1-R)^{-1}]_{11}$, or
$$
          \frac{4\sqrt{tt'}}3[(z^2+H)^{-1}]_{11},
                  \qquad z=u-v,                                  \tag{K4}
$$
since $c_1=2$.

## 2. An elementary diagonalization on a quadratic grid

We prove that the spectral measure of $H$ at its first coordinate is proportional to $x(x^2-a^2)(b^2-x^2)$ at eigenvalues $x^2$. To verify all the coefficients define for $l=1,\ldots,n-1$
$$
 \begin{aligned}
 w_l(x)&=\prod_{r=-(l-1)/2}^{(l-1)/2}
          (x^2-(a+r)^2)((b+r)^2-x^2),\\
 \Lambda_l&=\{a+(l+1)/2,\ldots,b-(l+1)/2\},\qquad
 W_l=\sum_{x\in\Lambda_l}x w_l(x).
 \end{aligned}
$$
All steps are one. Use the scalar product with weights $x w_l(x)$ and monic orthogonal polynomials $P_{l,k}(y)$ in $y=x^2$ of degree $k$. Include the final monic polynomial vanishing on the grid, of degree $n-l$. The finite difference
$$
 \Delta P(x)=\frac{P((x+1/2)^2)-P((x-1/2)^2)}{2x}
$$
maps degree $k$ at level $l$ to degree $k-1$ at level $l+1$. For $F(z)=(z^2-a^2)(b^2-z^2)$ and $h=(l+1)/2$ its adjoint sends $Q$ to
$$
 \frac{F(x-h)Q((x-1/2)^2)-F(x+h)Q((x+1/2)^2)}{2x}.
$$
To see the shift identity, first note $w_l(x)=\prod_r F(x+r)$ by pairing the factors with $r$ and $-r$. Thus $w_{l+1}(x\pm1/2)=w_l(x)F(x\pm h)$ and the extra boundary values vanish. This sends monic degree $r$ to degree $r+1$ with leading coefficient $2(l+1)+r$. Orthogonality therefore gives
$$
 \Delta P_{l,k}=k P_{l+1,k-1},\qquad
 \|P_{l,k}\|^2=\frac{k!}{(2l+k+1)_k}\,W_{l+k}                    \tag{K5}
$$
where the norm formula is for nonvanishing grid polynomials and $(z)_k$ denotes a rising factorial. The first formula also holds for the vanishing polynomial by evaluation on the next grid.

For the mean of $y$ at level $l$ apply the adjoint to 1. The answer is $2(l+1)(y-\mu_l)$ with $\mu_l=(a^2+b^2)/2-h^2$. Its weighted mean vanishes, also on the last one-point grid. Applying the adjoint to $y$ gives
$$
      2(l+1)(y+1/4)(y-\mu_l)-[F(x-h)+F(x+h)]/2.
$$
This again has mean zero. The averaged $F$ is quadratic in $y$ with leading coefficient $-1$ and value $(n^2-(l+1)^2)(m^2-(l+1)^2)/4$ at $y=\mu_l$. Consequently
$$
 \frac{W_{l+1}}{W_l}=2(l+1)\operatorname{Var}_l(y)
    =\frac{2(l+1)(n^2-(l+1)^2)(m^2-(l+1)^2)}{4(2l+3)} .
$$
By (K5) the successive squared norm ratios at level one equal the squares of the off-diagonal entries in (K3).

For the diagonal let $b_{l,k}$ be the coefficient just below the leading term of $P_{l,k}$. We have $b_{l,1}=-\mu_l$ and (K5) gives for $k\ge2$
$$
        b_{l,k}/k=b_{l+1,k-1}/(k-1)-(2k-1)/12
$$
by expanding the difference of $x^{2k}$. Thus
$$
        b_{1,k}=-k\left[(n^2+m^2)/4-(k+1)(k+2)/6\right].
$$
Taking $b_{1,0}=0$ the differences $b_{1,l-1}-b_{1,l}$ are (K3)'s diagonal. These are precisely the multiplication-by-$y$ coefficients because terms more than one degree below the leading input vanish by orthogonality, and symmetry fixes the subdiagonal by the norm ratio. Alternating the signs of the normalized polynomials makes the off-diagonals negative. This proves the asserted spectral measure. Finally $W_1=nm(n^2-1)(m^2-1)/12=4nmtt'/3$ by summing the degree-five polynomial over $x=a+1,\ldots,b-1$. Substitution in (K4) proves (K1).
