# Filling-uniform lower bounds and a sharp-time consequence

Use the [width argument](lower.md), with $g\ne0$ fixed and at most two colors outside the distinguished doublet. In particular $p_+=p_-=p$, $\chi=p/2$, and each outside color has parity opposite to that of the doublet. Define
$$
 \begin{aligned}
  V(t)&=\sqrt{M_2(t)}=w(t)/\sqrt\chi,\qquad
  U(t)=\sup_{0\le v\le t} V(v)=W(t)/\sqrt\chi,\\
  r_*&=1-\max_a p_a,\qquad
  \mathcal D=\sum_{c\ne+,-}\frac{\sqrt{p_c(1-p-p_c)}}{p+p_c}.
 \end{aligned}
$$
The time-averaged root mean square in (2) is comparable to $U(t)$ with absolute constants, by the spectral comparison in the width argument.

We prove for $t\ge1$, with constants **independent of all color probabilities**,
$$
 \begin{aligned}
  V(t)&\ge \frac{c t}{1+r_*U(t)},\\
  U(t)&\ge c\max\left\{
       \frac{t}{1+\sqrt{r_*t}},\
       \min\left(t^{3/4},p^{-1/10}t^{3/5},
                               \mathcal D^{-1/3}t^{2/3}\right)
                       \right\}.                                  \tag{N1}
 \end{aligned}
$$
Omit the $\mathcal D$ term when it vanishes. In particular
$$
       U(t)\ge c\min(t,r_*^{-1/10}t^{3/5}).                        \tag{N2}
$$
For the $t$–$J$ chain near the empty-electron limit, $r_*=2p$. The first line of (N1) already forces $V(t)$ to be of order $t$ up to times of order $1/p$, since $U(t)\le\sqrt2|g|t$. In EKS the same conclusion applies when the background is nearly a single color. The additional dependence on $p$ in (N1) is useful even when the two outside colors both have substantial weights.

At **fixed filling**, if the [upper bound](upper.md) holds with $0<\gamma<1/2$, we also have
$$
                    V(t)\ge c_{\rm fill}t^{3\gamma/(1+2\gamma)}
                         \qquad(t\ge1).                            \tag{N3}
$$
This is a sharp-time bound with a weaker exponent than the time-averaged bound.

## 1. A test using the conserved energy current

Let $P_x=P_{x,x+1}$ and
$$
   k_x=i[P_x,P_{x+1}],\qquad
   T_x=[P_{x-1},[P_x,P_{x+1}]],\qquad
   l_x=g(2P_{x+1}-T_{x+1}).
$$
With $D=i[H,\cdot]$ one has $Dk_x=l_{x-1}-l_x$. Indeed the two inner double commutators sum to $2(P_{x+1}-P_x)$ using the braid relation. The outer ones are $T_x$ and $-T_{x+1}$ by Jacobi. The current $k_x$ is centered. Replace $l_x$ by its centered part without affecting continuity. Then
$$
              \|k_x\|_{2,\omega}+\|l_x\|_{2,\omega}\le C\sqrt{r_*}.
$$
On the configuration with all local colors equal to a most probable color, $k_x$ and $T_x$ annihilate the state and $P_{x+1}$ acts as a scalar. All other configurations have combined probability $O(r_*)$ on this fixed support. Subtracting a scalar before bounding a variance gives the estimate.

For a smooth even $\phi$ equal to one on $[-1,1]$ and zero outside $[-2,2]$, take the zero-momentum vector
$$
          A_R=\sum_{x,n}\phi((n-x)/R) k_x s_n,\qquad R\ge R_0.
$$
One can use the product in the indicated order. For absolute large enough $R_0$,
$$
 \begin{aligned}
 \|A_R\|&\le C\sqrt\chi(1+\sqrt{r_*R}),\\
 \|D A_R\|&\le C\sqrt{\chi r_*/R},\\
 |\langle\mathcal J^s,A_R\rangle|
       &=4|g|\chi\left(2p(1-p)+\sum_{c\ne+,-}p_c^2\right)
         \ge2|g|\chi .                                            \tag{N4}
 \end{aligned}
$$
To bound the norm, exclude a fixed number of nearby offsets. Each excluded product is bounded in state norm by $\|k_x\|_\infty\|s_n\|_{2,\omega}\le C\sqrt\chi$, and its support is bounded. For every other offset the two factors are separated and centered. Split offsets into the two signs. In the squared fiber norm only matched pairs of supports can contribute, with a bounded number of relative translations and matching offsets for each original offset. Cauchy-Schwarz bounds each pairing by $C\chi r_*$. This proves the first line. Applying both continuity equations to $D A_R$ and shifting the relevant sums gives products $l_x s_n$ and $k_x j_n^s$ with first differences of the weight. The offsets are now all far apart and the squared weights sum to $O(1/R)$. This gives the second line since $\|j_n^s\|_{2,\omega}^2=2g^2\chi$.

For the overlap one may differentiate the [energy-current identity (B1)](ballistic.md) for $d=s$ at the product weights proportional to $p_a e^{h s_a}$, where $s_a$ is the value of $s$ on color $a$. The derivative of the product expectation inserts $\sum_n s_n$ on the right at $h=0$. Only the two bonds of the triple of $k_x$ can contribute, because each end of a nonzero spin current is off diagonal and the insertion is diagonal. Then only $n$ on that triple contributes, where the cutoff equals one. Explicitly
$$
 \left.\frac{d}{dh}\right|_{0}4g\,{\rm Cov}_{\rho(h)}
                  (s,\operatorname{diag}(\epsilon_a p_a(h)))
       =4g\chi\left(2\epsilon_+ p-\sum_a\epsilon_a p_a^2\right).
$$
Using the parities yields (N4), since the sum of squares of at most two outside probabilities is at least $(1-2p)^2/2$.

Insert (N4) into (12), retaining the sharp-time endpoint term. This gives
$$
 t\le C\left[V(t)(1+\sqrt{r_*R})+t U(t)\sqrt{r_*/R}\right].        \tag{N5}
$$
Taking $R=R_0+t$ and $V(t)\le U(t)$ proves the first entry of the maximum in (N1). Taking instead $R=R_0+C' r_* U(t)^2$ with $C'$ sufficiently large absorbs the last term of (N5) and proves the sharp-time assertion there.

## 2. Normalized estimates for a color-changing current

Here we keep all constants in (8)–(17) of the width argument uniform. For $a\ne b$ the centered two-site part of $Y_{ij}^{ab}$ has squared state norm
$$
                    2p_b\big(1-(z_a-z_b)^2\big).                  \tag{N6}
$$
Indeed $\|Y_{ij}^{ab}\|_{2,\omega}^2=2p_b$ by the unitary permutation and product invariance. The linear part (7) is orthogonal to the centered two-site part and has squared norm $2p_b(z_b-z_a)^2$. On a diagonal color $\|j_x^{aa}\|_{2,\omega}^2=2g^2p_a(1-p_a)$.

For $a,b$ of opposite parities let $h=p_a+p_b=|z_a-z_b|$ and $v=1-h$. In the cases used here precisely one of $a,b$ belongs to the distinguished doublet. Its probability $p$ is at most $v$, since the other member lies outside $\{a,b\}$. Hence $p_i(1-p_i)\le 2v$ for both $i=a,b$. Equation (N6) and (9) imply
$$
  \|Q_R^{ab}\|\le C\sqrt{p_b v R},\qquad
  \|B_R^{ab}\|\le C\sqrt{p_b v/R}.                                 \tag{N7}
$$
For the second estimate inspect the intermediate index $c$ in (9). If $c\notin\{a,b\}$, each separated product has squared norm at most $C p_c p_b$, and $\sum_{c\notin\{a,b\}}p_c=v$. If $c=a$ or $b$, one factor is a centered diagonal density or a diagonal current of squared norm at most $Cv$, and the other has squared norm at most $Cp_b$. Distinct offsets have only bounded overlap multiplicity as in (N4). These estimates hold in either orientation of the color pair.

Using (11) with $R=\max(T,R_0)$ and then the inhomogeneous fiber equation before (14) gives
$$
  \sup_{0\le u\le T}\frac{\|I^{ab}(k,u)\|}{\sqrt{p_b}}
       \le C\left[\frac{\sqrt{v T}}{h}(1+T|k|)+T|k|\right],
           \qquad T\ge1.                                          \tag{N8}
$$
Here $\|j^{ab}(k)-j^{ab}(0)\|\le C\sqrt{p_b}|k|$ by the initial two-site support. The final $T|k|$ term retains the effect of the linear part at nonzero momentum. The bound on $L(k)-L(0)$ in (5) is uniform since a single bond permutation acts unitarily on both sides in the product-state norm. There is no need for a uniform bound on the full unbounded generator.

For the two doublet raising and lowering currents, divide instead by $\sqrt p$ and use the doublet rotations as in Section 4 of the width argument. The right side can be replaced by $C U(T)(1+T|k|)$ because $U(T)\ge c\sqrt T$ by (N5). A density $X^{ab}$ with $a\ne b$ and its instantaneous current have norms bounded by $C\sqrt{p_b}$ in every fiber at any time by unitarity.

## 3. Keeping the two-end estimate uniform

To track errors in (15) when some probabilities go to zero, note that (4) also holds in the product-state norm with $\|X\|_{2,\omega}$ in place of $\|X\|_\infty$ on the right. The same boundary expansion works since internal evolutions are isometries and each bond commutator has norm at most $2|g|$ in this Hilbert space. For a matrix unit density, its current or integrated current with input color $b$, this gains a factor $\sqrt{p_b}$ in the shell estimates. This factor is also present in their single-factor fiber norms and fiber error bounds by (3).

In each ordered product for $B_R^{aa}$ and its time integration, with $a$ in the doublet and $c\ne a$, the two labels in the order written are $ac,ca$. Thus the **right** factor always has incoming probability $p$. This is true in both orders of placing the integrated current relative to the spectator. To telescope in radius use the operator norm on the left factor, the product-state norm on the right, and exponential decay on whichever factor changes. The product error in the vector norm is then $O(\sqrt p\, e^{-c_0R})$. On the Fourier side of (15) the corresponding square root of the integral has the same error bound, by the single-factor estimates. Likewise the error in pairing the evolved products with the initial current in (18) is $O(p e^{-c_0R})$. The light-cone constant and the choice $T=\delta R$ can consequently be made independently of filling.

We repeat the integration in Section 6 of the width argument. For the raising and lowering contribution to $D A_R$ there, (16)–(17) with the normalized estimates just given bound its norm by $C p U(R)R^{-3/2}$. For each outside color $c$, (N8) and the instantaneous spectator norms bound its contribution by
$$
  C\sqrt{p p_c}\,R^{-3/2}
            \left(1+\frac{\sqrt{(1-p-p_c) R}}{p+p_c}\right)
       + C\sqrt p\,e^{-c_0 R}.
$$
Indeed the endpoint term has the weight bound $C/\sqrt R$ and is divided by $T$, and the integrated term has the weight bound $C/R^{3/2}$ after time averaging. The single factor $1+T|k|$ fits the weighted Parseval estimate (16) in both terms. Calling this time-averaged bilinear test vector $A_R^{\rm bil}$ to distinguish it from the test of Section 1 here, we have
$$
 \begin{aligned}
   \|A_R^{\rm bil}\|&\le C\sqrt{\chi R},\qquad
   |\langle\mathcal J^s,A_R^{\rm bil}\rangle|\ge |g|\chi,\\
   \|D A_R^{\rm bil}\|
       &\le \frac{C\sqrt\chi}{R^{3/2}}
                    (1+\sqrt p\,U(R)+\mathcal D\sqrt R).
 \end{aligned}
$$
The first two bounds use (8) with $\|Q_R^s\|^2=2\chi\sum_{a\ge1}f_a^2$ and the normalized pairing error above. Equation (12) now gives
$$
   t\le C\left[V(t)\sqrt R+
          \frac{tU(t)}{R^{3/2}}(1+\sqrt p\,U(R)+\mathcal D\sqrt R)
                  \right] \quad(R\ge R_0).                         \tag{N9}
$$

## 4. Optimization

If $\mathcal D>\sqrt t$, then $\mathcal D^{-1/3}t^{2/3}<\sqrt t$, already covered by (N5). Otherwise for sufficiently large $t$ take
$$
             R=\max\left(t^{1/2},p^{1/5}t^{4/5},
                                      \mathcal D^{2/3}t^{2/3}\right).
$$
Then $R\le t$, so $U(R)\le U(t)$. Set $y=U(t)\sqrt R/t$. After division by $t$, (N9) gives $1\le C(y+y^2)$ since $t/R^2$, $t\mathcal D/R^{3/2}$ and $\sqrt p\,t^2/R^{5/2}$ are all at most one. This proves the remaining part of (N1), using (N5) for bounded times.

To check (N2), first $p\le r_*$. Each outside color $c$ satisfies
$$
   r_*=1-\max_a p_a\ \le\ 2p+p_c\ \le\ 2(p+p_c).
$$
For two outside colors the first inequality follows by taking the *other* outside color as a lower bound on the maximum. With one outside color $2p+p_c=1$. Thus each term of $\mathcal D$ is at most $(p+p_c)^{-1/2}\le\sqrt{2/r_*}$. This remains valid when one outside color has probability near one and the other has probability much larger than $p$. If $t\le r_*^{-1}$ the first entry of the maximum in (N1) suffices. For $r_*^{-1}\le t\le r_*^{-4}$ use $\sqrt{t/r_*}\ge r_*^{-1/10}t^{3/5}$. Above $r_*^{-4}$ all three terms of the minimum in (N1) dominate $c r_*^{-1/10}t^{3/5}$, proving (N2).

Finally, at fixed probabilities use $U(t)\le C_{\rm fill}t^{1-\gamma}$ for $t\ge1$. Choose $R=C'_{\rm fill}t^{(1-\gamma)/(1/2+\gamma)}$ in (N9). With $C'_{\rm fill}$ sufficiently large the second term including its constant is at most $t/2$, since $R^{-3/2}(1+\sqrt p\,U(R)+\mathcal D\sqrt R)\le C_{\rm fill} R^{-1/2-\gamma}$. This gives $V(t)\ge c_{\rm fill}t/\sqrt R$ and proves (N3).
