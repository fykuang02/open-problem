# H11 · Why tuning diagonal seam weights alone stalls before −0.80

The [weighted proof](WEIGHTED.md) uses a limited set of inequalities on the boundary data. Here is a rational witness for the weakness of those inequalities, followed by two exact local tests that exclude this witness for a physical grand ground state. The comparison concerns a proof method. It places no upper bound on the actual box energy.

## 1. The relaxation being tested

Use the notation in [JOINT.md](JOINT.md). Retain the contraction $0\preceq P\preceq I$, the site probability bounds, (J2) and (J3) with just the named entries and the perpendicular corner correlations prescribed, and both cuts in (W1). No common density matrix realizing all those quantities is required. In particular the relaxation omits other square-symmetry identities between the columns $V_y$, their full Gram matrix and the excitation forms of local operators.

Use the following top four rows of $1000P$, extending by simultaneous reversal of the two indices.
$$
 \begin{pmatrix}
318&234&124&-28&-92&-38&49&53\\
234&479&257&40&-83&-54&35&49\\
124&257&363&209&101&0&-54&-38\\
-28&40&209&425&292&101&-83&-92
\end{pmatrix}.
$$
Take $(h_i,v_i)=(0.50,0.234)$ at the corners and $(0.85,0.160)$ otherwise. Write $s_i=D_{ii}$ and $\delta_i=p_i^2-h_i/8$. The [checker](verify_obstruction.py) verifies $P,I-P\succ0$, $\max(0,2p_i-1)\le\delta_i\le p_i$ and both cuts even at $t=0$. Both left sides decrease as $t$ increases.

To witness (J2), take $H_i=-h_i e_i/(8\sqrt{q_i})$ and $V_{y(i)}=v_i e_i$. At each corner, the nearest perpendicular site is already the inward site. For each of the six more distant sites assign the reflected entry $P_{ij}$ in the corner row of its own column and zero elsewhere. These sites are distinct from the eight inward sites and from the sites added at the other end. Set all other columns to zero. The cost in (J2) is diagonal with entries
$$
 \frac{h_i^2}{64q_i}+v_i^2+\mathbf{1}_{i\ {\rm corner}}(q_i-s_i-v_i^2).
$$
The remaining matrix is positive definite by exact elimination. The corner inequalities and the inward equalities in (J3) also hold.

## 2. The best possible gain under this test

Use any real diagonal vector of transfer weights $r$. Define $K$ by
$$
 r^TKr=\sum_i(h_i+v_i)r_i^2+
 \sum_{i=1}^7 P_{i,i+1}(r_i-r_{i+1})^2 .
$$
The checker verifies $K\succ0$. By (W2), $g=4s^Tr$ and $d=4r^TKr$. For any nonzero $r$ and real $z$,
$$
 2zg-z^2d\le g^2/d\le 4s^TK^{-1}s .
$$
The last step is Cauchy–Schwarz in the $K$ inner product. Zero weights yield zero gain. At most $1/32$ seams occur per site and $Z_e/Z\le1$. The gain per site of the matching formula at this point is thus at most
$$
 \frac{s^TK^{-1}s}{8}\le\frac{12792010}{10^9}
 <0.0128<0.013065=A-0.80 .
$$
The maximum here bounds what can be inferred using the **exact** seam-gain formula, even if the estimate of the insertion ratio is improved to one.

The same cap applies to arbitrary real coefficients of the allowed matchings when each seam has its own fixed diagonal vector. In the notation of (J6) put $f_M=\prod_{e\in M}f_e\ge0$ and write $a_M$ for the coefficient including its sign. For every allowed insertion $M\mapsto M+e$, its contribution to the unnormalized gain is
$$
 f_M(-2a_Ma_{M+e}g_e-a_{M+e}^2d_e)
 \ \le\ f_M a_M^2 \,4s^TK^{-1}s.
$$
The excitation cost of each occupied seam occurs exactly once, by deletion. Sum first over insertions of a fixed seam and bound the weight sum by the full norm $\sum_M f_M a_M^2$. This proves the same normalized upper bound, including for a filter truncated at degree two.

In particular, the hypothetical starting value $E/64=-0.80$ is allowed by the listed cuts and edge constraints. At these data the gain cannot put the trial energy below $-A$. This rules out a uniform proof at that threshold using these constraints and this matching construction alone.

## 3. Additional local tests eliminate the witness

Here the starting state must minimize the shifted Hamiltonian $G_0$ on the **whole** Fock space. In this section use $X=n_{i\downarrow}c_{i\uparrow}$ and $Y=(1-n_{i\downarrow})c_{i\uparrow}$, different from the centered operator in (J2). Write
$$
 T_i=\sum_{j\sim i}\omega(c_{i\uparrow}^\dagger c_{j\uparrow}),\qquad
 L_i=\sum_{j\sim i}\omega(c_{i\uparrow}^\dagger n_{i\downarrow}c_{j\uparrow}).
$$
Positivity of $G_0-E$ gives
$$
\begin{aligned}
 0&\le\omega(X^\dagger(G_0-E)X)=2L_i-(8-\mu)\delta_i,\\
 0&\le\omega(Y(G_0-E)Y^\dagger)=2(T_i-L_i)-\mu(1-2p_i+\delta_i).
\end{aligned}
$$
For the first identity expand $X^\dagger[G_0,X]$. The commutator of $G_0$ with the up field gives $L_i-(8-\mu)\delta_i$. The commutator with the down occupation gives another $L_i$ by spin interchange, using $n c^\dagger=c^\dagger$ and $n c=0$ on the down mode. For the second expand $Y[G_0,Y^\dagger]$. The up field gives $T_i-L_i$ and the energy of adding a particle to an empty site, $-\mu(1-2p_i+\delta_i)$. Differentiating the down vacancy projection gives the other $T_i-L_i$ by the same spin symmetry and reality.

At the first corner the sum of these two forms would be $2T_i-8\delta_i-\mu(1-2p_i)<-0.030615$, impossible. An independent test uses the $z_i$ neighbors and the normalized sum of their spin-up fields. The two-mode occupation matrix for this sum and $c_{i\uparrow}$, weighted by $n_{i\downarrow}$, lies between $0$ and $p_i I$ by CAR. Its first diagonal entry is $\delta_i$ and its off-diagonal entry is $L_i/\sqrt{z_i}$. Squaring the matrix gives $L_i^2\le z_i\delta_i(p_i-\delta_i)$. The removal inequality at positive $\delta_i$ therefore requires
$$
 (8-\mu)^2\delta_i\le 4z_i(p_i-\delta_i).
$$
At the second site $z_i=3$ and the left side exceeds the right side by more than $0.455590$. Both violations are verified exactly. These tests indicate how to strengthen the relaxation. Excluding this one witness does not prove the $-0.80$ target.
