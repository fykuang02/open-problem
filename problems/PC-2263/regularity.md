# Upper tests away from the cut

Take exchange one and the infinite-temperature product trace $\omega$. The time variable here is $|J|$ times physical time. The transfer variance is unchanged by reversing time. Set $\chi=1/4$, $D=i[H,\cdot]$ and use the trace inner product. Fix an arbitrary unit spin axis $a$, write $C_{xy}^a=(\mathbf S_x\times\mathbf S_y)^a$ for $x<y$, and take positive current to the right,
$$
 j_x^a=C_{x,x+1}^a,\qquad DS_x^a=j_{x-1}^a-j_x^a,\qquad
 I_x^a(t)=\int_0^t e^{sD}j_x^a\,ds,\qquad V(t)=\|I_0^a(t)\|_2^2 .
$$
We suppress $a$ on the currents and transfers. No direction is preferred. The bounds concern $V_*(T)=\sup_{0\le s\le T}V(s)$ and use a **prescribed** spatial scale, without requiring knowledge of $V(T)$ or positivity of a real-space density response.

We give two ways to obtain $V_*(T)=O(T^{2/3})$.

* A sufficient condition controls changes of **spatially averaged** three-spin correlations as the distance between two sites varies. It allows cancellations in both space and time. It requires no estimates of a single entry, no spatial tail bound and no assumptions about a second moment.
* An alternative uses **only four-site test operators** paired with the time-averaged transfer. There is no regularity hypothesis on the three-spin correlations, including at nearest neighbors. The resulting signed test is quantitatively equivalent to the upper bound. A sufficient condition on sums of squares is then obtained by orthogonality.

Both are conditional criteria. The operator inequalities leading to them hold at finite times. All spin sums used to define test operators below have finite support. The time integrals of the cut current exist in the thermodynamic limit by locality for finite-range dynamics. The commutator calculations with time integrals can first be made in open chains and then passed to this limit at fixed time.

## 1. Spatial and temporal averages with a lower bound

Define
$$
 G_x(s)=\langle I_0(s),I_x(s)\rangle,\quad
 \overline G_x=T^{-1}\int_0^T G_x(s)\,ds,\quad
 v=\overline G_0,\quad
 Y_T=T^{-1}\int_0^T(1-s/T) I_0(s)\,ds .
$$
We have
$$
 \boxed{\quad V_*(T)\le6v,\qquad
 \|Y_T\|_2\le\sqrt{v/3},\qquad
 2T\langle Y_T,j_x\rangle=\overline G_x,\qquad
 0\le v-\overline G_x\le2\chi |x|.\quad}                     \tag{R1}
$$
Indeed for $0\le u,s\le T$, stationary increments imply $V(u)\le2V(s)+2V(u-s)$. Averaging in $s$ and using evenness proves the first estimate, and Cauchy–Schwarz gives the second. Spin time reversal fixes the current as a product of two spins and reverses the dynamics. Thus
$G_x'(s)=2\langle I_0(s),j_x\rangle$
by differentiating the double integral in the stationary state. Integration by parts gives the third relation. Finally $I_0(s)-I_x(s)$ is, up to sign, the change of the spin on the intervening $|x|$ sites. Its squared norm is at most $4\chi |x|$ by unitarity and the product trace. By translation invariance this squared norm equals $2(V(s)-G_x(s))$. In particular an entire interval of translates must retain a large average signal whenever $v$ is large.

## 2. One relative coordinate and one-sided variation

Write
$$
 Z_{x,r}=\langle Y_T,C_{x,x+r}^a\rangle
     =\frac1T\int_0^T(1-s/T)\langle I_0(s),C_{x,x+r}^a\rangle\,ds
     \qquad (r\ge1).
$$
Since the two-site test vectors are mutually orthogonal with squared norm $2\chi^2$, Bessel's inequality gives
$$
 \sum_{x\in\mathbb Z,r\ge1}|Z_{x,r}|^2\le 2\chi^2 v/3.            \tag{R2}
$$
It already suffices that $\|Z_{\cdot,1}\|_{\ell^2}$ be bounded uniformly in $T$. Indeed (R1) gives $Z_{x,1}\ge v/(4T)$ for $|x|\le v/(4\chi)$, so this norm is at least a constant times $v^{3/2}/T$ when $v\ge1$.

A more local criterion uses just $R\le x<2R$, spatially separated from the cut. For an integer $R\ge2$ put
$$
 b_r=R^{-1/2}\sum_{x=R}^{2R-1}Z_{x,r},\qquad
 m_h=h^{-1}\sum_{r=1}^h b_r .
$$
Then
$$
 \sum_{r\ge1} b_r^2\le 2\chi^2v/3,\qquad
 b_1\ge\frac{\sqrt R}{2T}(v-4\chi R)
$$
by (R2) and (R1). For *any* increasing list of integer resolutions $1=h_0<h_1<\cdots<h_k=R$, let
$$
 \mathcal A=\sum_{j=0}^{k-1}(m_{h_j}-m_{h_{j+1}})_+,
 \qquad x_+=\max(x,0).
$$
The telescope gives $b_1\le m_R+\mathcal A$ and $|m_R|\le\sqrt{2\chi^2v/(3R)}$. Consequently
$$
 \boxed{\quad
 v\le 8\chi R+\frac{8\chi^2T^2}{3R^2}
             +\frac{4T}{\sqrt R}\mathcal A .
 \quad}                                                        \tag{R3}
$$
Here we absorb a term proportional to $\sqrt v$ by $A\sqrt v\le v/2+A^2/2$. For example, at a dyadic $R$ comparable to $T^{2/3}$ it suffices that the positive drops of the means over successive doublings have bounded sum. A sufficient square-sum test at $h_j=2^j$, $R=2^k$, is
$$
 \sum_{j=0}^{k-1}(1+k-j)^{1+\epsilon}
       (m_{2^j}-m_{2^{j+1}})_+^2=O(1)
 \quad\text{for some }\epsilon>0.                              \tag{R4}
$$
Apply Cauchy–Schwarz with the reciprocal weights. At $\epsilon=0$ the same argument costs only $O(\sqrt{\log(2+k)})$ in $\mathcal A$.

For a version measuring discrete derivatives, in (R3) one may replace $\mathcal A$ by $\sum_{r=1}^{R-1}(b_r-b_{r+1})_+$, since each $b_1-b_h$ is at most this sum. Thus it also suffices that
$$
 \sum_{r=1}^{R-1}r(1+\log(R/r))^{1+\epsilon}
                (b_r-b_{r+1})_+^2=O(1) \qquad (\epsilon>0).
 \tag{R5}
$$
The reciprocal weights again have bounded sum, by grouping $r$ into dyadic intervals. For instance any bound
$(b_r-b_{r+1})_+\le C R^{-\theta}r^{\theta-1}$
with $\theta>0$ implies (R5), even with an unbounded derivative in the rescaled coordinate $r/R$ at zero. The one-sided conditions do not constrain negative drops. If only $\sum_{r<R}r(b_r-b_{r+1})_+^2=O(1)$ is known, the cost in the variation bound is $O(\sqrt{\log(2R)})$. If this last condition holds at $R=\lceil T^{2/3}(1+\log T)^{1/3}\rceil$, (R3) still yields $V_*(T)=O(T^{2/3}(1+\log T)^{1/3})$.

## 3. An alternative using no two-site test at all

Here we eliminate the nearest-neighbor entries of $Z$ from the criterion. The replacement is a rotation-covariant identity on a finite block in the original infinite chain, with its two boundary bonds included.

Take an integer $R\ge8$ and the tent
$$
 g_i=(1-|i-2R|/R)_+,\quad \delta_i=g_{i+1}-g_{i-1},\quad
 w_i=g_i g_{i+1}(g_{i-1}+g_{i+2})/2,\quad W_R=\sum_i w_i .
$$
Thus $g_i$ is supported in $[R,3R]$, $0\le w_i\le1$ and $R/16\le W_R\le2R$, since $w_i\ge1/8$ whenever $i-1$ through $i+2$ lie in $[3R/2,5R/2]$. Define on commuting spin slots
$$
 M(A,B,C)=\tfrac12\big[A^a(B\cdot C)-(A\cdot B)C^a\big],\qquad
 T_R=\sum_{i<j<k}g_i g_j g_k M(\mathbf S_i,\mathbf S_j,\mathbf S_k).
$$
For a bond $(x,x+1)$ and two sites $y<z$ outside that bond, let $M_{x;y,z}$ be $M$ evaluated at the three vector arguments
$\mathbf j_x=\mathbf S_x\times\mathbf S_{x+1},\mathbf S_y,\mathbf S_z$
in their left-to-right order. Use the explicit four-site observable
$$
 B_R=\frac1{\sqrt R}\sum_{x,y<z}^{*}
       (g_{x+1}-g_x)g_y g_z\,M_{x;y,z},
 \tag{R6}
$$
where the star imposes distinctness of all four sites and $x$ runs independently of $y<z$.

The local identity and size estimates are
$$
\begin{aligned}
 DT_R&=\chi\sum_x w_x j_x + E_R+\sqrt R\,B_R,\\
 E_R&=\frac{\chi}{2}\sum_{y\ge x+2}g_xg_y(\delta_y-\delta_x)C_{xy}^a,\\
 \|T_R\|_2&\le 2\chi^{3/2}R^{3/2},\qquad
 \|E_R\|_2\le4\chi^2,\qquad \|B_R\|_2\le10\chi^2 .
\end{aligned}                                                   \tag{R7}
$$

To prove the identity fix a cyclic permutation $(a,b,c)$ of $(1,2,3)$. The $a$ terms in the two dot products cancel. First consider
$S_i^a S_j^b S_k^b-S_i^b S_j^b S_k^a$,
and then average with the expression with $b$ replaced by $c$. A bond hitting two of the three occupied sites gives
$$
 \chi\,\mathbf1_{j=i+1}(S_i^c-S_j^c)S_k^b+
 \chi\,\mathbf1_{k=j+1}S_i^b(S_j^c-S_k^c).
$$
This follows from $i[\mathbf S_i\cdot\mathbf S_j,S_i^a S_j^b]=\chi(S_i^c-S_j^c)$ for distinct cyclic components and zero for equal components, using the spin-half anticommutator. After multiplying by $g_i g_j g_k$ and summing, the coefficients divided by $\chi$ for two sites $x<y$ are
$$
\begin{array}{c|cc}
 & S_x^c S_y^b & S_x^b S_y^c\\ \hline
 y=x+1 &-g_{x-1}g_xg_{x+1}&g_xg_{x+1}g_{x+2}\\
 y\ge x+2 &g_xg_y\delta_x &g_xg_y\delta_y .
\end{array}
$$
For example $S_x^c S_y^b$ comes from $i=x,j=x+1,k=y$ and $i=x-1,j=x,k=y$ with opposite signs, the first absent at $y=x+1$. On replacing $b$ by $c$, the cyclic third component changes from $c$ to $-b$ in the commutator. Averaging now gives precisely the two-site terms of (R7). For a bond hitting just one spin, contributions with that spin at $x$ or $x+1$ have opposite sign by the continuity law. The slot order stays fixed. Their sum gives (R6). No other bonds contribute.

For the norm bounds use the product trace and the orthogonality of distinct Pauli supports. Each ordered triple in $T_R$ has unweighted squared norm $\chi^3$ from four distinct words with coefficients of absolute value $1/2$. There are at most $(2R)^3/6$ triples. Each coefficient in $E_R$ has modulus at most $2\chi/R$ and there are at most $2R^2$ pairs with squared norm $2\chi^2$. In $B_R$ the coefficients are bounded by $R^{-3/2}$ with at most $4R^3$ choices. The norm of $M_{x;y,z}$ is at most $2\sqrt2\chi^2$ by the triangle inequality. A four-site support can arise at most three times, according to the choice of neighboring bond among four ordered points. Cauchy–Schwarz over this multiplicity proves the last estimate of (R7).

## 4. The four-site test, including deletion of close configurations

Pair (R7) with $Y_T$. By integration by parts,
$$
 DY_T=T^{-2}\int_0^T I_0(s)\,ds-\tfrac12j_0 .
$$
Since $D$ is skew for the trace pairing and $j_0$ is orthogonal to the cubic, this implies
$|\langle Y_T,DT_R\rangle|\le 2\chi^{3/2}R^{3/2}\sqrt v/T$.
Using (R1) on the weighted sum of translates, we obtain the finite estimate
$$
 \boxed{\quad
 \left|\langle Y_T,B_R\rangle+
      \frac{\chi W_R}{2T\sqrt R}\,v\right|
 \le \frac{6\chi^2R^{3/2}}{T}
       +4\chi^2\sqrt{\frac v{3R}}
       +\frac{2\chi^{3/2}R\sqrt v}{T}.
 \quad}                                                        \tag{R8}
$$
The first error uses $|x|\le3R$ and $W_R\le2R$. In particular the two-site remainder in (R7) costs only the second term, without a regularity hypothesis on its pairing.

There is freedom to discard summands from (R6). If $B_R'$ is obtained by deleting at most $K R^2$ summands for a constant $K$, the multiplicity estimate in (R7) gives
$$
 \|B_R-B_R'\|_2\le\sqrt{24K/R}\,\chi^2 .
$$
Thus (R8) holds with $B_R'$ upon adding just $\chi^2\sqrt{8Kv/R}$ to the error. In particular one may simultaneously delete the following configurations.

* Any two of the three slots (the bond viewed as a two-site slot and the two spectator sites) are closer than a fixed number of sites. For each bond there are $O(R)$ such choices of the other slots.
* The four sites have diameter at most $\sqrt R$. For each bond the two spectator positions then have only $O(\sqrt R)$ choices each.

The current slot itself always uses two adjacent sites. This is a four-spin probe containing one local current and two additional spins. It does not sample a pair of spins alone.

Now fix $R=\lceil T^{2/3}\rceil$ for large $T$. For any allowed deletions, put $b(T)=\langle Y_T,B_R'\rangle$. Then
$$
 \boxed{\qquad
 1+\frac{V_*(T)}{T^{2/3}}\ \asymp_K\
       1+(-b(T))_+\ \asymp_K\ 1+|b(T)|.
 \qquad}                                                       \tag{R9}
$$
Indeed for $z=v/R$ the main term in (R8) is a positive multiple of $z$, with coefficient bounded above and away from zero since $W_R\asymp R$ and $R^{3/2}/T\asymp1$. The error is $O_K(1+\sqrt z)$, which can be absorbed for large $z$. Finish by $v\le V_*(T)\le6v$. This also specifies the sign required if the test diverges along a sequence.

Here is a sufficient test involving no particular coefficient signs. For a four-site support $A=\{x_1<x_2<x_3<x_4\}$ let $\mathcal P_A$ project onto the real span of the $3^4$ products $\prod_{k=1}^4 \sigma_{x_k}^{d_k}$ with $d_k\in\{1,2,3\}$ and $\sigma^d=2S^d$. Write $\mathcal S_R$ for the supports remaining in (R6) after any allowed deletion. It suffices that
$$
 \boxed{\qquad
 \sum_{A\in\mathcal S_R}\|\mathcal P_A Y_T\|_2^2=O(1),
 \qquad R=\lceil T^{2/3}\rceil .
 \qquad}                                                       \tag{R10}
$$
Indeed the projections have orthogonal ranges and $\|B_R'\|_2\le10\chi^2$ by the same counting as before. Equations (R9)–(R10) give $V_*(T)=O(T^{2/3})$. The left side of (R10) is a sum of squared time-averaged Pauli correlations and can also be bounded above by a time average of the corresponding sums of squares for $I_0(s)$ by Cauchy–Schwarz.

A scale-relative version avoids prescribing an absolute size for any individual correlation. The following condition at the same $R$ also suffices,
$$
 \sum_{A\in\mathcal S_R}\|\mathcal P_A Y_T\|_2^2
        \le C\left(1+\frac{\|Y_T\|_2^2}{R}\right).
 \tag{R11}
$$
Indeed (R1) and (R11) imply $|b(T)|\le C'(1+\sqrt z)$, again absorbed by (R9). This tests whether the four-site sector places excessive squared weight on the small set with a current slot. Such supports have count $O(R^3)$ among $O(R^4)$ general four-site supports in the same block. One may replace $\|Y_T\|_2^2$ on the right by the larger $v/3$. No assumption on pointwise decay away from the cut in the original chain is needed.

Conversely, let $T$ run along any sequence for which $V_*(T)/T^{2/3}\to\infty$. Equation (R9) then forces
$$
 \sum_{A\in\mathcal S_R}\|\mathcal P_A Y_T\|_2^2
        \ \gtrsim_K\ \left(\frac{V_*(T)}{T^{2/3}}\right)^2 .
 \tag{R12}
$$
Thus failure of the upper power must be accompanied by a specific concentration in a separate sector of operator space. Orthogonality alone bounds the sum by $v/3$ and does not establish (R11). The estimates isolate what further dynamical control would have to supply.

## 5. A sparse test with a fixed three-site cluster

A different cubic gives an alternative which does not even require estimates for four sites forming two widely separated neighboring pairs. Here the test uses exclusively four sites of shape
$$
 \mathcal C_R=\big\{\{x,x+1,x+2,y\}\subset[R,3R]\cap\mathbb Z
                         \ \big|\ y\ge x+3\big\}.
$$
There are $O(R^2)$ such supports. At $R=\lceil T^{2/3}\rceil$ the sufficient condition is
$$
 \boxed{\qquad
 \sum_{A\in\mathcal C_R}\|\mathcal P_A Y_T\|_2^2
             \le C\left(\frac1R+\frac{v}{R^2}\right).
 \qquad}                                                       \tag{R13}
$$
In particular the relative factor is now $R^{-2}$, the counting fraction of these supports in the four-site sector on a block. This hypothesis and (R11) control different sets of correlations. They need not be assumed together.

Keep the tent $g$ and define
$$
 \begin{aligned}
 h_{xy}&=g_xg_y(1+\mathbf1_{y=x+2}),\\
 Q_R&=\sum_{y\ge x+2}h_{xy}(\mathbf j_x\times\mathbf S_y)^a,\qquad
 u_x=g_{x-1}g_{x+1}-\tfrac12g_xg_{x+2}.
 \end{aligned}
$$
The weight of two at the shortest admissible separation is essential. Directly,
$$
 \begin{aligned}
 DQ_R={}&-\sum_x u_x j_x+E_R'+U_R',\\
 E_R'={}&\tfrac12\sum_{y\ge x+2}(g_x-g_{x-1})g_y C_{xy}^a\\
       &+\sum_{y\ge x+2} g_x(g_{y+1}-g_y)
                                    (\mathbf j_x\times\mathbf j_y)^a,\\
 U_R'={}&\sum_{y\ge x+2}h_{xy}
       [(\mathbf j_{x-1}\times\mathbf S_{x+1})\times\mathbf S_y]^a\\
       &-\sum_{y\ge x+3}h_{xy}
       [(\mathbf S_x\times\mathbf j_{x+1})\times\mathbf S_y]^a
        -\sum_x g_x g_{x+2}(\mathbf j_x\times\mathbf j_{x+2})^a .
 \end{aligned}                                                  \tag{R14}
$$
To verify the two-site terms, the bond internal to $\mathbf j_x$ gives
$(C_{xy}^a-C_{x+1,y}^a)/2$ per summand. When $y=x+2$ the bond $(x+1,x+2)$ gives an additional
$\chi(j_x-C_{x,x+2}^a)$.
For the latter identity use
$(\mathbf j_x\times\mathbf S_y)^a
 =S_{x+1}^a(\mathbf S_x\cdot\mathbf S_y)
   -S_x^a(\mathbf S_{x+1}\cdot\mathbf S_y)$
and the two-site commutator in Section 3. At separation two the two contributions give a coefficient on $C_{x,x+2}^a$ of
$$
 (1/2-\chi)\,2g_xg_{x+2}-g_{x-1}g_{x+2}/2
                 =(g_x-g_{x-1})g_{x+2}/2 .
$$
Without doubling $h_{x,x+2}$ a leading second-neighbor term would remain. The coefficient on $j_x$ is $-u_x$ and at all greater separations one directly gets the first difference in $E_R'$.

Among the four-site terms, the external bonds of $\mathbf j_x$ supply
$\mathbf j_{x-1}\times\mathbf S_{x+1}$ and
$-\mathbf S_x\times\mathbf j_{x+1}$, the latter only when $y\ge x+3$. The bonds of the last spin give the coefficient $h_{x,y+1}-h_{xy}$ on $(\mathbf j_x\times\mathbf j_y)^a$ for $y\ge x+2$. This is the second gradient in $E_R'$ plus the last local correction in $U_R'$. These statements exhaust the bonds meeting the triple.

It follows that
$$
 \|Q_R\|_2+\|U_R'\|_2\le C R,\qquad
 \|E_R'\|_2\le C,\qquad
 U_R'\in\bigoplus_{A\in\mathcal C_R}\operatorname{ran}\mathcal P_A .
$$
Indeed each sum has $O(R^2)$ terms on distinct-site supports with bounded multiplicities, the local spin products have bounded norms, and all coefficients of $E_R'$ are $O(1/R)$. Also $\sum|u_x|\le3R$, while
$\sum u_x=\tfrac12\sum g_xg_{x+2}\gtrsim R$
by restricting to the middle half of the tent. Using (R1) and moving $D$ in (R14) onto $Y_T$ as before gives
$$
 \left|\left\langle Y_T,\frac{U_R'}{\sqrt R}\right\rangle
       -\frac{\sum_xu_x}{2T\sqrt R}\,v\right|
 \le C\left(\frac{R^{3/2}}T+\sqrt{\frac vR}
                            +\frac{\sqrt{Rv}}T\right).
 \tag{R15}
$$
At the prescribed $R$, (R13) bounds the first pairing in modulus by
$C\sqrt R\,(1/R+v/R^2)^{1/2}$. Therefore $v/R\le C(1+\sqrt{v/R})$ and the desired upper bound follows. Conversely if $v/R\to\infty$ along a sequence, (R15) forces the left side of (R13) to be at least $c\,v^2/R^3$ there.

A useful distinction in this version is that the three consecutive spins can be grouped into a fixed local observable. All remaining separations are sampled by one distant single-spin slot, apart from the explicit four-consecutive correction. No claim about their actual rates of decay follows from charge conservation alone.

## 6. The same sparse geometry for the signed second moment

Work now in the **zero-momentum** space of the signed-width calculation, using its normalization (S1)–(S3). Translates of a word represent the same vector. Write $j_0=C_{0,1}^a$ as before, but use
$$
 c_1=\sqrt8\,j_0,\qquad I(t)=\int_0^t U(s)c_1\,ds,\qquad
 M(t)=\tfrac12\|I(t)\|_0^2,\qquad \ell(t)=\sqrt{1+M(t)} .
$$
In this section $M(t)$ is the signed moment. We have $M'(t)=\langle c_1,I(t)\rangle_0$ and $\|D I(t)\|_0\le2$. Let $\mathcal L_R$ be the orthogonal projection onto all anchored four-site Pauli words on
$\{0,1,2,r\}$ with $3\le r\le R+2$. Then
$$
 |M'(t)|\le C\left[\sqrt R+\frac{\ell(t)}{\sqrt R}
                 +\sqrt R\|\mathcal L_R I(t)\|_0\right]
 \qquad (R\ge2).
 \tag{R16}
$$
In particular $\|\mathcal L_R I(t)\|_0=O(1)$ at $R=\max(2,\lceil\ell(t)\rceil)$ suffices for $\ell(t)=O((1+t)^{2/3})$. Indeed $|M'|\le C\sqrt\ell$ gives $(\ell^{3/2})'\le C'$ by differentiation. The projection bound tests $O(R)$ four-site shapes among $O(R^3)$ four-site shapes of diameter at most $R+2$. It does not require control of the full separation gradient in (S4).

For the proof put $f_r=(1-(r-2)/R)_+$ for $r\ge2$ and take the anchored cubic
$$
 Q=\sum_{r\ge2} f_r(1+\mathbf1_{r=2})(\mathbf j_0\times\mathbf S_r)^a .
$$
The bond computation of (R14) with $g_xg_y$ replaced by $f_{y-x}$ yields
$$
 DQ=-\tfrac12 j_0+E+U,\qquad
 E=\sum_{r\ge2}(f_r-f_{r+1})
              \left[\tfrac12 C_{0,r}^a-(\mathbf j_0\times\mathbf j_r)^a\right].
$$
Here $U$ is the last three sums in (R14) with $x=0$, $h_{0y}=f_y(1+\mathbf1_{y=2})$, and $g_0g_2$ replaced by $f_2=1$. Indeed the internal-bond contact is $-f_2j_1$ and the neighboring-bond contact is $f_2j_0/2$, giving the displayed coefficient upon anchoring. When the first site is shifted left by one, the separation increases from $r$ to $r+1$, producing the first difference for $C_{0,r}^a$. Shifting the last site right gives the opposite first difference for $(\mathbf j_0\times\mathbf j_r)^a$, with the doubling correction still in $U$. Thus $\mathcal L_R U=U$, including the first sum where reanchoring adds one to the spectator position. By bounded multiplicity of anchored words,
$$
 \|Q\|_0+\|U\|_0\le C\sqrt R,\qquad
 \|E\|_0\le C/\sqrt R .
$$
Pair with $I(t)$ and move $D$ onto $I(t)$ to obtain (R16). As in the preceding section, boundedness of this sparse projection is a remaining dynamical condition.

The accompanying Python check tests both finite-block identities (R7) and (R14), including the contact coefficient and the doubling term used above, in open chains of five through seven sites. It uses all three spin axes and weights vanishing at the two endpoints. This tests the local commutators, independently of any large-time bounds.
