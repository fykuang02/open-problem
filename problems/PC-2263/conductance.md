# Unbounded imposed-gradient diffusivity for fixed end contacts

We prove a lower bound in the steady, weak-bias setting itself. Use the tracial reset baths, spin normalization, notation and order of limits in [the finite-chain principle](baths.md). Uniformly for $N\ge 2$ and all $\Gamma>0$, with an absolute $c>0$,
$$
 \boxed{\displaystyle
       j\ \ge\ c\,\frac{\log N}{N(\Gamma+\Gamma^{-1})},
       \qquad D_{\rm eff}=2(N-1)j .}                             \tag{Y1}
$$
For any fixed positive rate this excludes bounded diffusivity. The power $N^{1/2}$ in the question is still open. The argument uses auxiliary spin matrices to construct conservation laws of the exchange Hamiltonian. It uses no many-body eigenstates, thermodynamic Bethe equations, quasiparticle velocities, hypothesis on current tails or passage from a bulk Kubo formula to a reservoir problem.

Here is the idea. Multiply an odd scalar charge by the global spin **before** restricting it to a finite interval. The resulting observable satisfies the exact interior equation for a trial current. A family of auxiliary spins on geometric scales gives contributions of one sign to the flux and a square-summable overlap bound per scale. Estimating the price at the two ends requires a localization bound uniform in the auxiliary spin. Both that estimate and the finite-interval restriction are detailed below.

## 1. A uniform range estimate

Use the charges $Z_I^s$ on the ordered interval $I$ from [the transfer calculation](laxoverlap.md), with integer $s\ge1$, $u=s$, $t_s=s(s+1)$, $d=u^2+t_s+1/4$. For this proof set $t_*=t_s$, so no time variable is involved. The auxiliary matrices $T_b$ have spin $s$. Write
$$
 G=\sum_b \sigma^b T_b,\qquad
 L=\frac{u+i(1/2+G)}{\sqrt d},\qquad
 \mathcal T(X)=L^\dagger X L
       =\mathbf1\,\mathcal T_0(X)+\sum_{b=1}^3\sigma^b\mathcal T_b(X).
$$
The auxiliary input at the first occupied site is $G/\sqrt{t_*}$. Propagate to the right with $\mathcal T$ and trace the auxiliary spin at the end. All traces, including the auxiliary trace, are normalized. The sum over the first site gives $Z_I^s$. In particular these are consistent observables under partial trace to any subinterval. An identity on a traced initial site costs nothing and a nonidentity first letter there vanishes. The trace is preserved by the channel on traced final sites.

Expand in physical Pauli words and fix a leftmost occupied site. The squared norm carried by words whose span (last occupied site minus first) exceeds $m$ is bounded by
$$
                  C\exp[-c m/(s^2\log(2s))] .                    \tag{Y2}
$$
This holds for a finite interval or for the coefficient sequence with unbounded span. The total squared norm at one anchor is at most one.

For a proof, decompose the auxiliary operator space under rotations into angular momenta $l=0,\ldots,2s$, with projectors $P_l$, and put $c_l=l(l+1)$. Propagation is an isometry and the probabilities of its different output ranks depend only on input rank, by rotation covariance and irreducibility. When summing squared norms one can follow a Markov chain in rank, initially at 1 and absorbed at 0. Indeed different histories leading to the scalar trace are orthogonal by the successive total angular momenta of the physical prefixes, or one can propagate the rotation-invariant auxiliary density matrix obtained after tracing the emitted word slots. After reaching zero the only subsequent physical letter is identity.

We give the rates explicitly. For left multiplication $L_b X=T_bX$ and the Casimir $\mathcal C X=\sum_a[T_a,[T_a,X]]$, Pauli multiplication gives
$$
 \begin{aligned}
 d\mathcal T_0(X)&=dX-\mathcal C X/2,\\
 d\mathcal T_b(X)&=iu[X,T_b]+\{T_b,X\}/2-[\mathcal C,L_b]X/2 .
 \end{aligned}                                                   \tag{Y3}
$$
For example the last term is $i\sum_{a,c}\epsilon_{acb}T_a X T_c$. Across distinct ranks the commutator with $T_b$ vanishes after projection, so the vector coefficient from $l$ to $l'$ is $(1-(c_{l'}-c_l)/2)P_{l'}L_b P_l/d$. Only $l'=l\pm1$ can occur off the diagonal.

For a unit vector $X$ in rank $l$, let $A_l,B_l$ be the sums over $b$ of $\|P_{l-1}L_b X\|^2,\|P_{l+1}L_b X\|^2$, respectively. The equal-rank part of $L_b$ is half the commutator with $T_b$. Indeed a vector operator within rank $l>0$ is proportional to that generator by the multiplicity-one rule. Its scalar product with the generator is fixed by $\sum_b L_b[T_b,X]=\mathcal C X/2$. At rank zero both equal-rank parts vanish. Thus $A_l+B_l=t_*-c_l/4$. By taking traces of adjoint blocks $(2l+1)B_l=(2l+3)A_{l+1}$. With $A_0=0$ these recurrences give
$$
 A_l=\frac{l((2s+1)^2-l^2)}{4(2l+1)},\qquad
 B_l=\frac{(l+1)((2s+1)^2-(l+1)^2)}{4(2l+1)} .
$$
The down and up probabilities are consequently $p_l=(l+1)^2A_l/d^2$ and $q_l=l^2 B_l/d^2$. The remaining probability holds the rank fixed. In particular $p_1=4t_*/(3d^2)$.

On the positive ranks use weights $\pi_l=(2l+1)/(l^2(l+1)^2)$ satisfying $\pi_l q_l=\pi_{l+1}p_{l+1}$. For absorption times of mean $h_l$ the finite recurrence with $h_0=0$ gives
$$
 h_l-h_{l-1}=\frac{\sum_{k=l}^{2s}\pi_k}{\pi_l p_l}
       \le \frac{4d^2}{l((2s+1)^2-l^2)} .
$$
All means are finite since there is a positive path down from each rank. The numerator sum telescopes to $l^{-2}-(2s+1)^{-2}$. In fact the increment equals $4d^2/[l(2s+1)^2]$. Hence $\max h_l\le C s^2\log(2s)$. Markov's inequality on successive intervals of twice this maximum gives (Y2).

## 2. Restricting the spin times a scalar charge

For a finite interval $I$ let $E_I$ denote normalized partial trace to $I$, $S_I^a=\sum_{i\in I}S_i^a$ and $D_I=i[H_I,\cdot]$. Define the Hermitian trial
$$
             Y_I^s=\lim_{J\uparrow\mathbb Z}
                              E_I(S_J^a Z_J^s).                  \tag{Y4}
$$
Each $Z_J^s$ is a rotation scalar and commutes with the total spin. One can take the even part in Pauli degree throughout the trial argument. In that case it is just the odd part of $Z$ that contributes, since $S_J^a Z_J^s=\{S_J^a,Z_J^s\}/2$ and multiplication by a single spin in the anticommutator adds or removes one letter. Orthogonal projection cannot increase the endpoint norms below. There is no scalar component in (Y4), by rotation covariance.

Existence follows directly in the normalized Hilbert–Schmidt norm $\|\cdot\|_2$ on a fixed interval. The terms of the spin inside $I$ give $S_I^a Z_I^s$. A spin outside $I$ at $k$ can only contribute by removing a letter at $k$ from a word which has all its other letters inside $I$. Single-site terms of $Z$ are absent. If $k$ is on the left it is the unique first anchor and if on the right it is the unique final anchor. For either anchor the sum of squared coefficients with span at least $r$ obeys (Y2) with an adjusted constant. For the right anchor this follows by translating each word of a given span from a fixed left anchor to the specified final site, preserving coefficients and distinctness. The resulting bounds are summable in the distance of $k$, proving the limit and consistency under restriction.

In fact if $I=[1,N]$ the formula is finite,
$$
 Y_I^s=S_I^a Z_I^s
       +d E_I(S_0^a Z_{[0,N]}^s + S_{N+1}^a Z_{[1,N+1]}^s).
$$
The nearest outside spin on either side supplies the first term of a geometric series. Each extra identity in its gap contributes $1-1/d$ by (X3). On the left this acts on the initial rank-one letter, and on the right only rank one can reach rank zero via the last nonidentity letter. The resulting sum multiplies each by $d$. This version is used in the [finite check](check_auxiliary.py).

These trials satisfy
$$
 D_I Y_I^s=-E_I\big((D_{\rm left}+D_{\rm right})Y_{I^+}^s\big),
 \qquad D_I Y_I^s\in{\rm ran}\,g_I ,                            \tag{Y5}
$$
where $I^+$ adds one site on each side and the two derivations are on the bonds crossing $I$. To see this, the endpoint identity in [the transfer calculation](laxoverlap.md) gives
$$
 D_J Z_J^s=\frac{u}{d}
        (Z_{J\setminus\{\min J\}}^s-Z_{J\setminus\{\max J\}}^s).
$$
Since $D_J S_J^a=0$, the restriction of $D_J(S_J^a Z_J^s)$ tends to zero. Indeed each deleted spin contributes zero when traced against the corresponding shorter charge, and both remaining restrictions converge to (Y4). Bonds wholly outside $I$ vanish under the partial trace of a commutator. The remaining bonds give the first equality of (Y5). A crossing-bond term has zero partial trace over the inner endpoint as well, so its output touches that site. This proves the second assertion. In particular the finite trial is exactly feasible up to flux normalization, even when its auxiliary dimension grows with $N$.

## 3. Flux and the endpoint price

Use one copy of the trial for each $s\in\mathcal S_N=\{1,2,4,\ldots\}\cap[1,N^{1/10}]$, and let $K=|\mathcal S_N|$. In this section $Y_I,Z_I$ denote the sums of the corresponding trials and charges. For any bond $i,i+1$ in $I$ the three-letter calculation gives
$$
          \langle j_i,Y_I^s\rangle=-\frac{\sqrt{t_*}\,u}{3d}.    \tag{Y6}
$$
Indeed the spins on the two bond sites contribute zero together, since their sum commutes with $j_i^a$ and its product with that current vanishes for spin one-half. Each outside spin contributes a factor $2/8=1/4$ multiplying the oriented three-letter coefficient $-2\sqrt{t_*}u(1-1/d)^{r-2}/(3d^2)$, where $r$ is the span. The orientation has the same sign on both sides. There are two choices per span $r\ge2$ in the infinite extension of (Y4). Summing gives (Y6). Its magnitude has an absolute positive lower bound.

We claim on intervals of length $N$ and $N+2$ that
$$
                \langle Y_I,g_IY_I\rangle\le C NK .             \tag{Y7}
$$
For clarity, the overlap estimate of [the transfer calculation](laxoverlap.md) for two spins $s\le s'$ is $C s/s'$ at a common first anchor, uniformly in the available length. Different first anchors are orthogonal. By summing geometric ratios and using the same translation of shapes for a final anchor,
$$
       \|Z_I\|_2^2\le C NK,\qquad
       \|B_e Z_I\|_2^2\le C K
$$
for either endpoint $e$. At the final anchor the overlap sum over spans up to $|I|-1$ is exactly the first-anchor sum with this cutoff.

To bound the part of (Y4) due to outside spins take $m=\lfloor N^{1/3}\rfloor$. At distances at most $m$ the triangle inequality costs at most $C m K$ in norm, using the single-anchor bound of one per spin and auxiliary label. Beyond $m$ the sum is smaller than any inverse power of $N$ by (Y2), since $s^2\le N^{1/5}$. In particular the total is $O(\sqrt{NK})$. This argument bounds the entire outside correction, without needing to project it at the endpoint.

For the inside part use
$$
 B_e(S_I^a Z_I)=B_e(S_e^a Z_I)+S_{I\setminus\{e\}}^a B_e Z_I .
$$
The first term has norm at most $\|Z_I\|_2/2$. In the second, drop all words in $B_e Z_I$ with span exceeding $m$. Even multiplying their norm by $|I|$ is negligible by (Y2). The retained operator has normalized Hilbert–Schmidt norm at most $C\sqrt K$ and is supported in the first $m+1$ sites from the chosen end. The spin on this subinterval has operator norm at most $(m+1)/2$. The remaining spin multiplies the normalized Hilbert–Schmidt norm by at most $\sqrt{|I|}/2$ by product factorization. This proves (Y7).

Finally (Y5), contractivity of partial trace and the bounded norm of each crossing-bond derivation imply
$$
 \|D_IY_I\|_2\le C\sum_{e\text{ end of }I^+}\|B_eY_{I^+}\|_2
                  \le C\sqrt{NK}.
$$
Only terms touching the outer site can survive after taking the crossing-bond commutator and tracing out that site. Project onto even words, divide by the common flux of magnitude at least $cK$, and apply the unsplit minimum in (B4) with $g^+\le1$. This yields $2/j\le C(\Gamma+\Gamma^{-1}) N/K$, proving (Y1).

The choice $1/10$ keeps truncation errors elementary. There is no optimization of the prefactor. The same logarithmic divergence follows for the comparable parity-preserving contact forms specified after (B7), with the corresponding constants.

## 4. A pointwise consequence for the signed moment

The trials also give, in the infinite chain,
$$
                   M(t)\ge c\,t\log t
                   \quad\text{for all sufficiently large } t,    \tag{Y8}
$$
where $M$ is the **signed** normalized spin moment of [the zero-momentum calculation](signed.md). This estimate has no temporal averaging. It is weaker in exponent than (L1), which concerns a different observable along selected times.

Take the interval $I$ of length $N$ centered to within one site about the bond of $j_0$. Use $Y_I$ of Section 3 with the same $K$ scales, taking its even part. Represent $B_{\min I} Y_I$ in the zero-momentum Hilbert space by a vector $y_N$. Because every word starts at this first site, its squared norm there is exactly its squared local normalized Hilbert–Schmidt norm, bounded by $CNK$. For every centered operator $A$ supported in $I$ we have
$$
                   \langle A,y_N\rangle_0=\langle A,Y_I\rangle .
$$
Indeed all translates of any given word fitting in $I$ have the same coefficient by translation and consistency under partial trace in (Y4). Each shape occurs exactly once in the anchored representative if its coefficient is nonzero.

Consider $A=\alpha_r^I j_0$, the open-interval evolution, at $0\le r\le c_0 N$ for sufficiently small absolute $c_0$. The derivative of the right hand side equals $-\langle A,D_IY_I\rangle$. It is exponentially small in $N$ by (Y5), (Y7) and locality. In fact the evolved current differs exponentially little in operator norm from one supported in the middle half, which is orthogonal to all words touching an endpoint. The replacement of $\alpha_r^I j_0$ by its infinite evolution on the left also costs exponentially little. Telescope over successively larger concentric intervals and use the finite-range propagation estimate on each difference, multiplying by at most the square root of the interval length to convert to the zero-momentum norm as in Section 1 of the signed calculation. The additional factor $\|y_N\|_0$ is polynomial. Consequently the overlap stays negative of magnitude at least $cK$ by (Y6) throughout this time interval. For given large $t$ take $N=\lceil t/c_0\rceil$. Integrating over $0\le r\le t$ and using Cauchy–Schwarz yields
$$
      \left\|\int_0^t U(r)j_0\,dr\right\|_0^2
         \ge c\, t^2 K^2/(N K) \ge c' t\log t .
$$
Equation (S2) gives (Y8).
