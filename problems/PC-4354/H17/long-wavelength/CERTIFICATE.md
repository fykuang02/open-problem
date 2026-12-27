# Explicit window bounds and exact checks

Use hopping one, a fixed $U\ge0$, even $L\ge16$ and $V=L^2$. The proofs below give admissible constants in [WAVES.md](WAVES.md) and [FIXED.md](FIXED.md).

| Estimate | Upper bound |
| --- | --- |
| W6, regional excess $E_R(k)-N e(k/N)$ | $2p+(42+U)L$ |
| W3, window edge | $(108+2U)V\lvert q\rvert$ |
| F3, window edge | $VJ_L+(136+2U)L$ |

Window edges refer to the excess operator $K$ in the prescribed count sector. The limiting statements and their hypotheses are those of the respective theorems. These constants require no assumption about the existence of an affine interval.

## 1. Recovering an integer regional count

Let $H=4+U/2$ be the common bound on the slopes of $e$ and the adjacent differences of $E_R$ from W8. With $N=|R|$ and $p$ the number of boundary bonds, we claim
$$
 g_R(k)\le N e(k/N)+2p+8L
$$
for the lower convex envelope in W7. Open the two seams. Of the $2N$ positive-direction bonds starting in $R$, at most $p$ exit $R$ and at most another $2L$ are lost at the seams. In the translation average of a large bulk minimizing state at density tending to $k/N$, the energy missing from these terms is bounded in modulus by $2(p+2L)$ since each bond has norm at most two. Restoring the original internal seam bonds adds at most $4L$. The regional mean count tends to $k$, so taking the limit at fixed region gives the claim by continuity of $g_R$.

For $N<L$ the bounds $\|H_R^c\|\le HN$ and $|e|\le H$ already give W6 with the stated constant. For $N\ge L$, if $k$ is a contact count, the estimate on $g_R$ suffices. Otherwise use the two contact counts $k_1<k<k_2$ and supporting line $\ell_R$ of WAVES §3. Its slope has modulus at most $H$ by the bound on adjacent differences. For the two-copy operator
$$
 D=\sum_{i=1}^2 \big(H^c_{R,i}-\ell_R(Q_{R,i})\big)
$$
both summands are nonnegative and annihilate the product $\Omega$ of the contact minima.

For the row-major prefix $W_j$ of $R$, write $x_j=Q_{W_j,1}-Q_{W_j,2}-(k-k_2)$ and $f_j=(1-|x_j|/L)_+$. Each occupation path starts nonnegative and ends nonpositive, with steps of size at most two. Some $|x_j|\le2$, so at least $\lfloor L/8\rfloor+1$ indices satisfy $|x_i|\le2+L/4\le L/2$. Thus $\sum_j\|f_j\Omega\|^2\ge L/32$.

A full row-major prefix cuts at most two vertical bonds per column and two horizontal bonds in the partial row, including periodic seams. Intersecting with $R$ only removes internal edges from that cut. Each cut bond contributes at most four allowed transfers per configuration across the two copies. Each transfer changes $f_j$ by at most $1/L$. The double commutator in WAVES §3 therefore costs at most $2(2L+2)/L^2$ per index, including the factor $1/2$. Some nonzero branch has normalized $D$ expectation bounded by
$$
 \frac{32(L^2+1)2(2L+2)}{L^3}
 =128(1+1/L)(1+1/L^2)\le137.
$$

Exchange the copies on $W_j$ by the Fock unitary of the orbital permutation. Total onsite and affine terms are invariant. The two hopping terms on each cut bond together have norm at most four, so the change there costs at most eight. The resulting normalized $D$ expectation is at most
$$
 137+8(2L+2)\le26L.
$$
The second count after exchange equals $k+x_j$ before exchange. It differs from $k$ by less than $L$ on the branch. Discarding the nonnegative first summand and splitting the second by count gives some $k'$ within $L$ with $E_R(k')-\ell_R(k')\le26L$. Using the slope bound for both the energy and the line costs at most $2HL$. Thus
$$
 E_R(k)\le g_R(k)+(26+2H)L
 \le N e(k/N)+2p+(42+U)L .
$$

For a partition into two nonempty parts with deficits $k,h-k$, take the product of the two regional minima. The cut hopping has zero mean. Since $E_L(h)\ge Ve(h/V)-4L$ by the open-square tiling bound, its mean excess satisfies
$$
 \langle K\rangle\le N e(k/N)+(V-N)e((h-k)/(V-N))-Ve(h/V)
 +4p+(88+2U)L. \tag{C1}
$$

## 2. The long-wavelength window

For $\mathcal M(\delta)=0$ the upper bound W2 and nonnegativity give W3. Otherwise $\delta_L=h/V$ eventually belongs to $(a,b)$. Take $N$ nearest to $V(\delta_L-a)/(b-a)$ and the $N$ sites of highest cosine as in W10. Eventually $0<N<V$. Let $t$ be the largest absolute principal argument selected. At a crossing bond, the selected endpoint has angular distance to zero between $t-|q|$ and $t$. This follows from the Lipschitz bound for angular distance and the ordering, including ties. The band lies in two closed arcs of length at most $|q|$ each. With $m$ the character order, at most $m|q|/\pi+2$ roots occur in the band. Each occurs $V/m$ times and each site has at most four crossing bonds. Since $m|q|\ge2\pi$,
$$
 p\le4(V/m)(m|q|/\pi+2)\le 8V|q|/\pi.
$$

Put $S=V-N$. Then $|h-bN-aS|\le(b-a)/2\le1$. Select $k$ nearest to $bN$ in $[-N,N]\cap[h-S,h+S]$. The intersection is nonempty since $|h|\le V$. If $bN$ is feasible as a real number, integral endpoints give rounding error at most $1/2$. Otherwise $bN$ belongs to the first interval and is at distance at most one from $h-aS$ in the second, so its projection onto their intersection is an integer at distance at most one. Consequently
$$
 |k-bN|\le1,\qquad |h-k-aS|\le2.
$$
Subtract the common supporting line at $a,b,\delta_L$ in the first three terms of (C1). The line cancels exactly by count conservation. The remaining function $e-\ell$ is $2H$-Lipschitz, giving a total error at most $6H$. Since $L\ge16$, $L\le V|q|/(2\pi)$ and $\pi>3$,
$$
 \begin{aligned}
 \langle K\rangle
 &\le 4p+(88+2U)L+6H\\
 &\le 4p+(90+3U)L\\
 &\le \frac{77+3U/2}{\pi} V|q|
 \le (26+U/2)V|q|.
 \end{aligned}
$$
This gives $C'_U=26+U/2$ in W11. With $T=2(1+C'_U)V|q|$, Markov's bound keeps squared norm at least $1/2$ under the smooth filter of WAVES §5. The commutator estimate there, using $\|[K,A(q)]\|\le8|q|$, preserves W12 after normalization. The spectral edge is at most $2T=(108+2U)V|q|$.

## 3. The prescribed square

In F3 the bulk term of (C1) is exactly $VJ_L$. The boundary of the square has $p\le4L$ bonds, so the product has mean excess $\lambda\le VJ_L+(104+2U)L$. This vector $\psi$ is an eigenvector of the cut operator. Hence $\|(K-\lambda)\psi\|\le2p\le8L$. Set $T=16L$ and use the smooth filter $D=\chi((K-\lambda)/T)$ of FIXED §3. The spectral second moment gives $\|D\psi\|^2\ge1-(8/16)^2=3/4$. Since $(Z-x_L)\psi=0$ and $\|[K,Z]\|\le4p/n$, Fourier inversion gives
$$
 \frac{\|(Z-x_L)D\psi\|}{\|D\psi\|}
 \le\frac{2}{\sqrt3}\frac{4p}{nT}
 \int_{\mathbb R}|t|\,|\widehat\chi(t)|\,dt=O_\theta(L^{-2}).
$$
The edge $\lambda+2T$ is bounded by $VJ_L+(136+2U)L$.

## 4. Other scalar checks

For $|u|\le1$, the series for $\cosh u-1$ starts at $u^2/2$ and each later term is at most $1/12$ of its predecessor. Thus $\cosh u-1\le u^2$. In [CRITERION §4](CRITERION.md), writing $z=\|FP\|^2$, the allowed hopping count and the choice of $b_0$ give $z/2\le(2\cdot8/128)(1+z)$ after dividing by $\tau h$. In [FIXED §2](FIXED.md), division by $gV$ gives $z\le(2\cdot4/32)(1+z)$. Both imply $z\le1/3$ and $\|GP\|\le1+\sqrt z<2$.

For [EXCESS §2](EXCESS.md), a cut hop changes two deficits by $+1,-1$. Their negative parts can only decrease by zero or one and increase by zero or one, respectively. Hence $|\Delta X|\le1$. At $a=0$ the product of the first $k$ recursion factors $2b/(2\gamma j)$ is $(b/\gamma)^k/k!$. Here $b$ counts cut bonds.

## 5. Reproducing the finite checks

Run [verify_waves.py](verify_waves.py) with Python 3.10 or later. It uses only standard-library integer and rational arithmetic. The checks remain active with optimization enabled.

~~~
python -B -I -O verify_waves.py
~~~

The script checks the window coefficients separately for the constant and linear terms in $U$. After dividing by the indicated power of $L$, the worst reciprocal size in each scalar comparison is $1/16$. It also checks the amplification constants. The following finite tests exercise the arguments independently.

* All 65,536 subsets of a $4\times4$ torus are intersected with all 17 prefixes. The maximum internal cut is ten. The check also counts the missing forward bonds after opening both seams.
* A minimum-cost recurrence over the last path value checks the prefix norm bound for every allowed integer path with $N=L,L+5$ and even $16\le L\le32$ or $L=64$. A path from nonnegative to nonpositive with steps bounded by two stays in $[-2N,2N]$. The recurrence adds $(L-|x|)_+^2$ and minimizes over the five possible predecessors.
* On a bond with two copies and two spins, all 256 occupations and four endpoint choices are tested. Signed orbital permutation is compared with direct relabeling of the hopping operators. The checks include the count change, onsite invariance and the absolute column sum of the hopping change.
* For root orders three, four and six with common capacities one through four, all 21,716 integer occupancy vectors are compared with filling by increasing absolute argument, completing each root before the next. The squared moduli use Gaussian or Eisenstein integer coordinates. This test fixes a tie order. W10 allows arbitrary ties in the limit.
* All nonzero characters on even sides four through twelve are checked at all 1,778 angular thresholds. In units of $2\pi/m$ the maximum coordinate step $D$ is integral. The inner band of width $D$ contains at most $2D+2$ roots, including both ends.
* For $V=16,36,64$ the script tests contacts in eighths throughout $[-1,1]$ and all interior integer totals, keeping both rounding choices at ties and both regions nonempty. It checks 13,560 resulting count choices.
* The partition checks cover all pairs of deficits from $-8$ to $8$ and the ground-state factorial product through $k=32$ for four boundary counts and three rational gap parameters.

The analytic arguments establish the general results. The finite tests do not certify the thermodynamic limit, any positive coexistence length or phase separation in exact ground states.
