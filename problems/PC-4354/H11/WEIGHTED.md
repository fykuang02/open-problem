# H11 · Giving the two corners greater transfer amplitude

## Main statement

For the open 8 by 8 Hubbard square with $U=8$, zero flux and nearest-neighbor hopping one, we obtain
$$
 \boxed{\min\operatorname{spec}\big[H-\mu(N-56)\big]/64>-0.808900 .}
$$
Here $\mu=1041466727786596844/576460752303423488$. At 56 electrons the shift vanishes. This proves the stated lower bound in the balanced sector and in every other spin sector at that total count. Using **only terms through two simultaneous transfers** gives the separate bound $-0.809900$ on an open array of just 25 boxes. Section 6 gives the finite comparison for this truncation.

The proof uses the H13 implication [for all open rectangles](AFFINE.md) reviewed in [AUDIT.md](AUDIT.md), and the positive matrices and matching argument in [JOINT.md](JOINT.md). The numerical input is a list of integers. Run [verify_weighted.py](verify_weighted.py) to verify the constants using exact arithmetic. The auxiliary arrays are explicit variational constructions. Their full Hamiltonian matrices need never be assembled.

## 1. Combining two cuts

Use (J0)–(J3) and their notation with $E$ the shifted minimum and $A=0.813065$. For a proposed improvement $t$ assume $E/64\le -A+t$. Write $m_i=1$ at either end of one side, $m_i=0$ otherwise. For $0\le \theta\le1$ put
$$
 s_i=1-\theta m_i/2,\qquad n_i'=1-\theta m_i,\qquad
 C=8A+7\mu-32t-\theta(A+7\mu/8-16t).
$$
Then
$$
 C-2\operatorname{Tr}(A_8P)+\sum_i
 [s_i(8p_i^2-2\mu p_i-h_i)-4n_i' v_i]\le0 . \tag{W1}
$$
At $\theta=0$ this is (J1) from the 6 by 8 interior. At $\theta=1$, remove all 28 boundary sites and apply (J0) on the middle 6 by 6 square. Divide the remaining terms into four equivalent sides by symmetry. Split the onsite term at each corner equally between its two sides. Each side then owns seven sites in weight, seven tangential bonds, and six bonds into the middle square. The two neighbors of a corner both lie on the perimeter, so its inward term must be omitted in this cut. The permitted total excess $64t$ is now divided by four. Interpolating the inequalities yields (W1).

## 2. Weighted seam moments

For a seam $e$ between two boxes let $B_e$ be its hopping operator with coefficients $r_i=1+m_i/2$, retaining the usual negative sign. Let $W_e$ still be the unweighted physical hopping and $R=\operatorname{diag}(r_i)$. In the product state $\Omega$ of the boxes define $f=\Omega(B_e^2)$, $g=\Omega(W_e B_e)$ and $d=\Omega(B_e(H_0-k^2E)B_e)$, where $H_0$ is the sum of the shifted box Hamiltonians on a $k$ by $k$ array. Then
$$
\begin{aligned}
 f/4&=\operatorname{Tr}(RPR(I-P))
 =\sum_i r_i^2 D_{ii}+\sum_{i<j}(r_i-r_j)^2P_{ij}^2,\\
 g/4&=\operatorname{Tr}(RD),\\
 d/4&=\sum_i r_i^2(h_i+v_i)+
        \sum_{i=1}^7 (r_i-r_{i+1})^2P_{i,i+1}.
\end{aligned}\tag{W2}
$$
In particular the last sum has a plus sign.

To derive these formulas use a single direction of transfer and one spin. Different directions and spins are orthogonal by the changes of spin counts in each box, exactly as in [the seam audit](AUDIT.md). In the norm the two boxes contribute the matrices $P$ and $I-P$, with a weight at both ends of the product. In the overlap one weight is replaced by the identity. These give the first two traces. For the moment put $G_0=H-\mu(N-56)$, $C_{ij}'=\omega(c_i^\dagger[c_j,G_0])$ and $L_{ij}=\omega(\{[c_i,G_0],c_j^\dagger\})$. The matrix $C'$ is real symmetric by stationarity, or by $C'_{ij}=-\omega(c_i^\dagger(G_0-E)c_j)$. The addition and removal forms are $A^+=L-(C')^T$ and $A^-=-C'$. For one oriented spin transfer the source and destination contributions sum to
$$
 \sum_{ij}r_i r_j\big[P_{ij}A^+_{ij}+(\delta_{ij}-P_{ji})A^-_{ij}\big].
$$
The two interior odd factors of a transfer and its adjoint can be grouped across the other box with an even number of exchanges. Both boundary matrices are identical in aligned order by reflection. Hence the directed moment is
$$
 \operatorname{Tr}(RPRL)-\operatorname{Tr}(R^2 C').
$$
Indeed the two occurrences of $C'$ carry the complementary weights $RPR$ and $R(I-P)R$. Now $L=-A_8+\operatorname{diag}(8p_i-\mu)$ and
$$
 C'_{ii}=-\sum_{j\sim i\ {\rm along\ side}} P_{ij}-v_i+
 8\omega(n_{i\uparrow}n_{i\downarrow})-\mu p_i.
$$
All chemical-potential terms cancel. Each side bond has coefficient $r_i^2+r_j^2-2r_ir_j$, as in (W2). The four choices of spin and direction give the factor four.

Let $\xi_i=m_i/4$. Since $(r_i-r_j)^2\le\xi_i+\xi_j$ and $\sum_{j\ne i}P_{ij}^2=q_i-D_{ii}$,
$$
 f/4\le\sum_i[(r_i^2-\xi_i)D_{ii}+\xi_i q_i],\qquad
 f\le\sum_i r_i^2=21/2. \tag{W3}
$$
For the second estimate use $D_{ii}\le q_i\le1/4$.

## 3. An exact matrix certificate

Take $d_0=17$, $z=1/d_0$, $x=z^2 f$ and $u_*=21/578$. In particular $0\le x\le u_*$. The principal estimate, established below, is
$$
 2zg-z^2d > 32t(1+12x)+\frac{4}{25d_0^2} . \tag{W4}
$$

| Cut parameter $\theta$ | $t$ | Integers for the certificate |
|---|---|---|
| $0$ | $4065/10^6$ | [weighted.json](weighted.json) |
| $1/2$ | $4165/10^6$ | [perimeter.json](perimeter.json) |

Divide the stored integers by the file's scale. The seven scalar parameters are $l,b,w,\alpha_1,\ldots,\alpha_4$. Extend $\alpha$ by reflection. For each of $G,Y$ the final four rows are the first four in reverse order with every row reversed. The checker verifies symmetry, $G\succ0$ and $l,b>0$. Set
$$
 \pi_0=384t,\quad k_i=2d_0r_i-\pi_0(r_i^2-\xi_i),\quad
 T=2G+\operatorname{diag}(k_i-bm_i).
$$
Here $\pi_0$ is a rational coefficient. Let $M$ have diagonal $-\alpha_i$, adjacent entries
$$
 M_{ij}=l+\frac{(r_i-r_j)^2+w(m_i+m_j)}4\quad (|i-j|=1)
$$
and all other entries zero. With $R_0=M+G-GY-YG$ and $F=2[\operatorname{Tr}(GY^2)+\sum_{ij}|(R_0)_{ij}|]$, expansion of $\operatorname{Tr}(G(P-Y)^2)\ge0$ gives
$$
 -2\operatorname{Tr}(MP)\ge2\operatorname{Tr}(GD)-F .
$$

Multiply the difference $2zg-z^2 d-32t(1+12x)$ by $d_0^2/4$. Use (W2) and the upper bound (W3) on the term $-8\cdot12t f$. Add $l$ times the nonpositive left side of (W1). The tangential hopping and the extra bond term in $d$ are collected in $-2\operatorname{Tr}(MP)$, with $-2\alpha_i p_i$ and $+w m_i v_i$ restored by (J3). The result is bounded below by
$$
\begin{aligned}
 &lC-F-8td_0^2+\operatorname{Tr}(TD)+\sum_i bm_iD_{ii}\\
 &+\sum_i\big[8l s_i p_i^2-2(l\mu s_i+\alpha_i)p_i
  -(r_i^2+l s_i)h_i-(r_i^2+4l n_i'-wm_i)v_i-\pi_0\xi_i q_i\big].
\end{aligned}
$$

The checker proves $T\succ0$. Use (J2) in the trace and (J3) in $bm_i D_{ii}$, as in the proof of (J5). For $y_i=(T^{-1})_{ii}$ define
$$
 H_i=\frac{16(r_i^2+l s_i)^2 y_i}{1+bm_i y_i/2}-bm_i/2+\pi_0\xi_i,\qquad
 V_i=r_i^2+4l n_i'-wm_i .
$$
These scalar symbols are local to this calculation. Minimizing the two vector squares leaves $-H_i q_i-V_i^2 y_i/4$ in addition to the two explicit $p_i$ terms. Finally use $q_i=p_i-p_i^2$ and complete the scalar squares. The required lower bound is
$$
 L_* =lC-F-8td_0^2-\sum_i\left[
 \frac{V_i^2 y_i}{4}+
 \frac{[2(l\mu s_i+\alpha_i)+H_i]^2}{4(8l s_i+H_i)}
 \right]>\frac1{25}. \tag{W5}
$$
All denominators are positive. At $\theta=1/2$ the checker finds $\lfloor10^9 L_*\rfloor=43175315$. This proves (W4) and even permits replacement of $1/25$ there by $L_*$ with a weak inequality.

## 4. Counting on the full matching family

Use the filter in [Section 3 of JOINT.md](JOINT.md) with $B_e$ in place of each seam factor. The physical Hamiltonian still contains $W_e$. For an allowed matching $M$ put $A_M=\prod_{b\in M}B_b$. The parities of the covered boxes distinguish all allowed matchings. In an insertion of the physical $W_e$, two covered sets must differ by toggling its two endpoints. Toggling just one occupied endpoint and one unoccupied endpoint would preserve size but change the balance between the two colors, which is impossible for a matching. If both endpoints are added, uniqueness forces the larger matching to be $M+e$. The reverse case is deletion. These selection rules use conjugation inside a trace, so they hold even for a number-mixed ensemble commuting with each box parity.

On a legal insertion, $e$ and $M$ have disjoint box supports. Thus
$$
 \Omega(A_M W_e A_{M+e})=f^{|M|}g .
$$
The reverse is the complex conjugate. On one seam the individual bond and spin hoppings use disjoint modes, so $W_e$ and $B_e$ commute and $g$ is real. The only terms surviving for the box Hamiltonians are diagonal in $M$. Count the excitation of one occupied seam at a time and delete that seam. This gives
$$
 \Omega(\mathcal F^2)=Z,\quad
 \Omega(\mathcal F(H_0-k^2E)\mathcal F)=z^2d\sum_e Z_e,\quad
 \Omega(\mathcal F W\mathcal F)=-2zg\sum_e Z_e.
$$
These identities need no division by $f$. The empty matching guarantees $Z\ge1$. The exact gain in total energy is
$$
 (2zg-z^2d)\sum_e Z_e/Z
$$
at activity $x$. Only the ratio estimate needs sharpening. In the full grid, the numbers of simple cycles of lengths 4, 6 and 8 through a fixed oriented first edge are 2, 6 and 28. The checker counts them by extending the edge one unused vertex at a time and testing the closing step. The open array cannot have more. For longer cycles use the non-backtracking bound of (J7). Thus
$$
 Z_e/Z\ge
 \frac{1-2x-6x^2-28x^3-9^4x^4/(1-9x)}{1+7x+9x^2}
 \ge\frac1{1+12x}.
$$
For $x>0$, after clearing the two positive denominators of the last comparison and dividing the difference by $x$ the expression is
$$
 5-9x-(1+12x)\left(2+6x+28x^2+\frac{9^4x^3}{1-9x}\right).
$$
It is decreasing on $[0,u_*]$ and positive at $u_*$. For $x=0$ the ratio is one.

## 5. Contradiction on a finite array

Take $k=512$. There are $2k(k-1)$ seams and $64k^2$ sites. The gain per site is at least
$$
 \frac{k-1}{32k}\left(32t+\frac{4 L_*}{d_0^2(1+12u_*)}\right)>t .
$$
For the stronger of the two certificates, using only $1/25$ in place of $L_*$ leaves a per-site surplus over $t$ of exactly $33061/8499200000$. This gives a trial on an open 4096 by 4096 rectangle with shifted energy per site strictly below $-A$, contradicting (J0). Shift constants add because $56=\rho\cdot64$. The certificate checks the displayed strict comparison, including the outer boundary. At $\theta=1/2$ the resulting lower bound on $E/64$ is $-A+t=-0.808900$.

## 6. A separate second-order proof above −0.81

Use the certificate at $\theta=1/2$, with its same $t=0.004165$, under the stronger contrary assumption $E/64\le -A+t_2$ with $t_2=0.003165$. This implies the original hypothesis for (W1).

Take $k=5$, retaining only the empty matching, single seams, and legal two-seam matchings with coefficients $1,-z,z^2$. As in [the unweighted two-transfer calculation](SECOND.md), there are $B=40$ seams and $P_2=\binom{40}2-8\cdot4^2+2=654$ legal pairs. A matching of size two has two possible deletions. Therefore $Z=1+Bx+P_2x^2$ and $\sum_e Z_e=B+2P_2x$. The gain exceeds $1600t_2$ because
$$
 \left[32t(1+12x)+4/(25d_0^2)\right](B+2P_2x)
 -1600t_2(1+Bx+P_2x^2)>0 .
$$
This is a concave quadratic. Its endpoint values at $0,u_*$ are $52263/180625$ and $422181/104401250$, both positive. The same contradiction on this open 40 by 40 rectangle gives $E/64>-0.809900$ already with the weighted quadratic filter. This comparison does not require any cycle counts beyond four.
