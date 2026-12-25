# The first filling dependence of the spin profile

Use the conventions of (1), (3) and (6) in [the width argument](lower.md). In particular $H=g\sum_i P_{i,i+1}$, $s=(E^{++}-E^{--})/2$, $p_+=p_-=p$ and $\chi=p/2$. Write $d_a$ for the eigenvalue of $s$ on color $a$ and $z_a=(-1)^{|a|}p_a$. The extra colors have the opposite parity from the doublet. Denote their probabilities by $q_i=q\alpha_i$ with $\sum_i\alpha_i=1$ and $\alpha_i\ge0$. Thus $2p=1-q$. In the $t$–$J$ example $q$ is the vacancy probability. For EKS with the double occupancy and vacancy doublet it is the single-occupancy probability.

Normalize the step gradient by the susceptibility and set
$$
 \begin{aligned}
 f_x(t)&=C(x,t)/\chi,\qquad F(k,t)=\sum_x e^{ikx}f_x(t),\\
 u&=gt,\qquad \Delta=2-2\cos k,\qquad
 A=\sum_i q_i(p+q_i)^2 .
 \end{aligned}
$$
The first dependence on $q$ is at order four,
$$
 F(k,t)=1-\Delta u^2+
          \frac{\Delta}{24}\big[4(1-A)+6\Delta\big]u^4
          +O(\Delta |u|^6).                                      \tag{S1}
$$
In particular the signed normalized second moment and the normalized amount transferred through a cut in linear response to a step of unit height satisfy
$$
 \begin{aligned}
 M_2(t)&=2u^2-\tfrac13(1-A)u^4+O(|u|^6),\\
 \sum_{x\ge1}x f_x(t)&=u^2-
              \left[\tfrac12+\tfrac16(1-A)\right]u^4+O(|u|^6).
 \end{aligned}                                                    \tag{S2}
$$
The second formula counts the $x$ initial sites on the left that shift across the cut by displacement $x$. All errors also hold after a derivative in $q$ at fixed $\alpha_i$, uniformly in $0\le q<1$ and in the color split. At probabilities zero these statements use the continuous extensions detailed below.

For $t$–$J$, $A=q(1+q)^2/4$. For EKS with equal spin populations, $A=q/4$. In fact with at most two extra colors,
$$
 A=\frac q4 + q^2\left(\sum_i\alpha_i^2-\frac12\right)
            +q^3\sum_i\alpha_i(\alpha_i-1/2)^2 ,
$$
so $A'(q)\ge1/4$. At every sufficiently small $0<|u|<u_0$, increasing the extra density at fixed color split strictly increases both terms on the left of (S2) and strictly decreases $F(k,t)$ for every $k\notin 2\pi\mathbb Z$. It also strictly decreases $f_0$ and strictly increases $f_{\pm1}$. These statements refer to the response normalized by the initial step. They concern the approach away from the initial ballistic second moment and do not identify the long-time scaling function or the cause of its finite-time corrections.

## 1. The first two current moments in each fiber

Put $P_i=P_{i,i+1}$ and $\mathcal L=[\sum_i P_i,\cdot]$, so $L=g\mathcal L$. Define
$$
 B_i=[P_i,s_i]=(s_{i+1}-s_i)P_i,\qquad j_i^s=-igB_i .
$$
An unadorned $B(k)$ denotes the fiber of $B_0$. The expectation of $B_i$ over either of its sites vanishes since the weighted one-site contraction of $P_i$ is the diagonal matrix with entries $z_a$, commuting with $s$. Therefore
$$
       \|B(k)\|^2=\omega((s_0-s_1)^2)=2\chi .
$$
The continuity equation gives $\mathcal L(k)s_0(k)=(1-e^{ik})B(k)$. Translation and reflection invariance give $F(k,t)=\chi^{-1}\langle s_0(k),e^{iu\mathcal L(k)}s_0(k)\rangle$. The correlation is real since $s_0$ commutes with the product density, and even in $x$ by reflection. In particular it is even in time by stationarity and commutation of the unevolved spin with the density. The second and fourth spectral moments of the normalized spin vector are consequently $2\Delta$ and $\Delta\|\mathcal L(k)B(k)\|^2/\chi$.

We evaluate the latter norm. The same-bond commutator is $[P_i,B_i]=2(s_i-s_{i+1})$. For three consecutive sites numbered $1,2,3$ put
$$
     U=[P_2,B_1],\qquad V=[P_1,B_2],\qquad
     R=P_1P_2,\qquad R^{-1}=P_2P_1 .
$$
Both $U,V$ are Hermitian. In the formal translation sum for the $k$ fiber the coefficient of $B_i$ is $e^{iki}$, so each triple starting at $i$ contributes $e^{iki}(U_i+e^{ik}V_i)$ with the translated $U,V$. This convention is simply the inverse of (3). On a three-color basis state $|a,b,c\rangle$ the two operators act as follows, with the graded signs included in $R$ and $R^{-1}$,
$$
 \begin{aligned}
 U|a,b,c\rangle &=
  \big[(d_c-d_a)R+(d_a-d_b)R^{-1}\big]|a,b,c\rangle,\\
 V|a,b,c\rangle &=
  \big[(d_b-d_c)R+(d_c-d_a)R^{-1}\big]|a,b,c\rangle.
 \end{aligned}                                                    \tag{S3}
$$
Indeed $R$ has output colors $c,a,b$ and sign $(-1)^{|c|(|a|+|b|)}$, while $R^{-1}$ has output $b,c,a$ and sign $(-1)^{|a|(|b|+|c|)}$. Substituting the formula for $B_i$ gives (S3). The outputs of the cycles are orthogonal except when $a=b=c$, in which case all amplitudes vanish. Averaging over independent colors, with $\mathbb E d_a=0$ and $\mathbb E d_a^2=\chi$, gives
$$
    \omega(U^2)=\omega(V^2)=4\chi,\qquad
    \omega(UV)=-2\chi .
$$

For the shifted overlaps let $\mathbb E_j$ denote the partial expectation over site $j$ with its one-site weight. Directly from the definitions $\mathbb E_1 U=\mathbb E_3 V=0$. The other two partial expectations on the remaining ordered pair are
$$
 \mathbb E_1 V=K,\quad \mathbb E_3 U=-K,\qquad
 K|b,c\rangle=(d_b-d_c)(z_c-z_b)(-1)^{|b||c|}|c,b\rangle .
$$
Indeed in $\mathbb E_1 V$ the two cycles require $a=c$ and $a=b$ respectively, giving the factors $z_c$ and $z_b$ with opposite signs. Contracting site three instead in $U$ gives the negative. The matrix $K$ is Hermitian, with both one-site contractions zero. Therefore no triple pairs with a one-site term, and triples at distance two or more have zero overlap. In particular, these computations can be made with ordinary weighted partial traces on adjacent tensor sites, since all the operators considered in this calculation are even.

For $T=U+e^{ik}V$ the nearest translated overlap is
$$
            \omega(T_1^\dagger T_2)=-e^{-ik}\omega(K^2).
$$
The phase $e^{ik}$ from translating the second triple cancels this phase in the norm calculation. The same-bond terms contribute $4\chi\Delta$. Altogether
$$
 \begin{aligned}
 \|\mathcal L(k)B(k)\|^2
   &= 4\chi\Delta+(8-4\cos k)\chi-2\omega(K^2),\\
 \omega(K^2)&=\sum_{b,c}p_b p_c(d_b-d_c)^2(z_b-z_c)^2=2\chi A.
 \end{aligned}
$$
Only pairs consisting of one doublet member and one extra color contribute to the last sum. Thus the squared norm is $\chi[4(1-A)+6\Delta]$, proving the coefficient in (S1).

## 2. Uniformity under variation of the filling

Write $\omega_\pm$ for the product state conditioned on the origin being $+$ or $-$ respectively, keeping all other site weights unchanged. Direct expansion in the origin color gives
$$
                    f_x(t)=(\omega_+-\omega_-)(\alpha_t s_x).
$$
This also defines its continuous extension when $q=1$. In particular no estimate requires division by a probability tending to zero.

The coefficient of $u^n$ is the difference of these two expectations on $i^n\mathcal L^n s_x/n!$. The operator is supported on $[x-n,x+n]$, and its norm is at most $C^{n+1}$ with an absolute $C$. Indeed the next commutator uses at most $2n+2$ bonds with individual commutator norms bounded by two, and the factorial compensates the product of these bounds. The expansion represents the dynamics for sufficiently small $|u|$ by finite-interval Taylor expansion with the same bound on the integrated remainder. Coefficients and their $q$ derivatives are zero for $|x|>n$. Differentiating the product state on the indicated interval costs at most $4n+2$ times the norm per conditional expectation, since each differentiated one-site density has trace norm at most two and the conditioned site is fixed. Hence for small $|u|$ the sum of the remainders through degree five, in $\ell^1$ weighted by $1+x^2$, is $O(|u|^6)$ also after differentiation. Odd coefficients vanish. The profile has total mass one and is reflection symmetric. Thus the Fourier remainder and its derivative gain a factor $\Delta$ by $1-\cos(kx)\le x^2\Delta/2$.

Fourier inversion gives
$$
 \begin{aligned}
 f_0(t)&=1-2u^2+\left[\tfrac32+\tfrac13(1-A)\right]u^4+O(|u|^6),\\
 f_{\pm1}(t)&=u^2-\left[1+\tfrac16(1-A)\right]u^4+O(|u|^6),\\
 f_{\pm2}(t)&=\tfrac14u^4+O(|u|^6).
 \end{aligned}
$$
All other sites have zero coefficients through degree five. This proves (S2) and the asserted strict comparisons by the uniform derivative estimate.
