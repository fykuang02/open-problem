# PC-90602 | A static cusp test for the strictly positive period-three gap

**Partial result.** I derive a finite-ring upper bound on the exact-momentum excitation gap in [PC-90602](https://openrsi.foundation/openrsi-physics/commons/p/PC-090602/). A downward cusp of the static structure factor forces this gap to close even when the peak height stays bounded. The result requires no lower bound on gaps at any neighboring momenta. It treats zero-energy contributions separately. The required static behavior has not been proved here for every fixed coupling.

## 1. Statement

Use the spin-one periodic chain
$$
 H=\sum_{j=0}^{L-1}(X_j+\gamma X_j^2),\qquad
 X_j=\mathbf S_j\cdot\mathbf S_{j+1},\qquad L=3n,\quad 1<\gamma<\infty.
$$
Fix $q=2\pi/3$. Write $P_0$ for the entire ground-space projector, $E_0$ for the ground energy and $\Delta_L$ for the distance to the lowest **strictly higher** energy at momentum $q$, taking $+\infty$ if absent. For any normalized ground vector $\psi$ of momentum $p$, put $k=q-p$. For a fixed local operator $A$, with $T$ translation to the right, use
$$
 A_l=L^{-1/2}\sum_{j=0}^{L-1}e^{-ilj}T^j A T^{-j},\quad
 S(l)=\|A_l\psi\|^2,\qquad S_+(l)=\|(1-P_0)A_l\psi\|^2.
$$
Thus $A_k\psi$ has the **absolute** momentum $q$. For every allowed increment $s$,
$$
 D_L(s):=2S_+(k)-S(k+s)-S(k-s)
 \le C_{A,\gamma}s^2(1+\Delta_L^{-3}). \tag{1}
$$
In particular $D_L(2\pi/L)L^2\to+\infty$ is sufficient for the full sequence of gaps to tend to zero. If $D_L(2\pi/L)\ge cL^{-1/3}$, the rate from this estimate is $O(L^{-5/9})$.

The usual single-mode estimate gives $\Delta_L S_+(k)\le C_{A,\gamma}$ for finite gap. Indeed the first moment is bounded by the expectation of $[A_k^\dagger,[H,A_k]]$, a sum of only $O(L)$ overlapping local terms after factoring out $1/L$. A peak converging to a finite height does not make this estimate small. Inequality (1) instead uses a three-point difference.

## 2. One-sided spectral filter

Use a smooth nonnegative function $b$ supported inside $(0,1)$ with integral one. Set $F(x)=\int_{-\infty}^x b(y)\,dy$ and $\delta=\min(1,\Delta_L)$. Write
$$
 W(l)=\langle\psi,A_l^\dagger F((H-E_0)/\delta)A_l\psi\rangle.
$$
We have $W(l)\le S_+(l)\le S(l)$ everywhere and $W(k)=S_+(k)$, including the empty-excitation case. The point is to control the curvature of this minorant with a constant independent of the spectral behavior elsewhere.

With $\widehat b(t)=\int e^{-ity}b(y)\,dy$,
$$
 F(x)=\int_{\mathbb R}\widehat b(t)\frac{e^{itx}-1}{it}\frac{dt}{2\pi}.
$$
Since $F(x)=0$ for $x\le0$, the spectral expansion gives
$$
 W(l)=\int_{\mathbb R} \frac{\widehat b(t)}{it}
 \langle\psi,[A_l^\dagger,\tau_{t/\delta}(A_l)-A_l]\psi\rangle\frac{dt}{2\pi},
 \qquad \tau_v(A)=e^{ivH}A e^{-ivH}. \tag{2}
$$
Indeed the reversed ordering integrates to the spectral weight of $A_l^\dagger\psi$ at **negative** excitation energies in the filter argument, hence zero. This one-sided choice avoids relying on a second gap at $2p-q$ when the ground momentum is not zero.

For completeness the local bound needed in (2) is
$$
 \sum_{r\ {\rm mod}\ L} d(r,0)^2
 \|[A^\dagger,\tau_v(T^r A T^{-r})-T^r A T^{-r}]\|
 \le C(|v|+|v|^3), \tag{3}
$$
where $d$ is shortest ring distance. To see this, the finite-range commutator estimate for a second fixed local observable $B$ is
$$
 \|[A^\dagger,\tau_v(T^r B T^{-r})]\|
 \le C\min(1,e^{c|v|-d(r,0)}).
$$
This is the [Lieb–Robinson bound](https://arxiv.org/abs/math-ph/0506030). In this nearest-neighbor application one can iterate the commutator inequality. After separating off the norm-preserving homogeneous commutator by the Jacobi identity, each next term involves a bond meeting the previous support, with cost at most twice the bond norm. After the first choice there are at most three choices per step. To reach the support of $A$ requires at least $d(r,0)-C_A-C_B$ steps, and the ordered time integrals give $|v|^j/j!$. Weight the series by $e^j$ to obtain the exponential bound. Here each bond norm is bounded by $2+4\gamma$.

For $|v|\le1$, integrate the bound with $B=i[H,A]$, still a fixed local operator. This gives the first term of (3) including the cancellation at $t=0$. For larger $v$ use the trivial commutator bound up to distance $2c|v|+O(1)$ and the exponential tail beyond. This gives the cubic term uniformly even if the cone wraps around the ring.

Translation invariance of the vector state reduces the normalized double sum in (2) to a single sum with factors $e^{-ilr}$. Taking twice the middle minus the two neighbors multiplies each factor by $2-2\cos(sr)\le s^2d(r,0)^2$, since $sL$ is an integer multiple of $2\pi$. The absolute value of the resulting difference is at most
$$
 Cs^2\int |\widehat b(t)|(\delta^{-1}+t^2\delta^{-3})dt
 \le C's^2\delta^{-3}.
$$
This proves (1) by the minorant property. The same argument is valid with $S_+$ at the two neighbors as well.

## 3. Static hypotheses sufficient at a fixed coupling

Consider for example a ground vector at $p=0$ and the quadrupole $A=(S^z_0)^2-2/3$. Let $C_L(r)$ be the real connected correlation between $A$ and its translate. For $s=2\pi/L$ at large $L$ the disconnected constant drops out and
$$
 D_L(s)=2\sum_{r\ {\rm mod}\ L}(1-\cos(sr))\cos(qr)C_L(r)
       -2\|P_0 A_q\psi\|^2. \tag{4}
$$
Thus one sufficient condition is that the sum of $d(r,0)^2$ times the positive part of $\cos(qr)C_L(r)$ diverges, while its negative counterpart and $L^2\|P_0 A_q\psi\|^2$ stay bounded. This uses $c d(r,0)^2\le L^2(1-\cos(sr))\le C d(r,0)^2$. A unique ground state has no such elastic weight. More generally, for a list of local operators one may test the curvature on their linear span. If the positive-definite subspace of the unsubtracted three-point difference at a given threshold has dimension larger than the dimension of the ground space at $q$, it intersects the kernel of $A\mapsto P_0 A_k\psi$ nontrivially. For a fixed finite list the constants in (1) are bounded on its unit coefficient sphere. This provides a rank version of the subtraction.

Here is another sufficient condition avoiding any prescribed finite-size error rate. Suppose $C_L(r)\to C(r)$ at each fixed separation, the tails are uniformly summable in shortest distance, the elastic weight tends to zero, and
$$
 C(r)=a\cos(qr)|r|^{-\eta}+o(|r|^{-\eta}),\qquad
 a>0,\quad 1<\eta<3.
$$
Fix a small nonzero increment $s$ first and take the nearest allowed $s_L$. The left side of (1) tends to $2\sum_{r\in\mathbb Z}(1-\cos(sr))\cos(qr) C(r)$. It is bounded below by $c|s|^{\eta-1}$ for sufficiently small $s$. Indeed $\cos^2(qr)\ge1/4$ for all integer $r$. The tail has the correct sign and restricting to $1\le |sr|\le2$ gives the bound, while the finitely many initial terms cost $O(s^2)$. Any subsequence with $\Delta_L$ bounded below contradicts (1) as $s\to0$. The same comparison allows a fixed power of $\log |r|$ multiplying the leading term, with the error little-oh relative to the corresponding envelope. This order of limits requires no thermodynamic assumption about excited-state momenta.

The $4/3$ exponent discussed by [Läuchli, Schmid and Trebst, §II](https://arxiv.org/pdf/cond-mat/0607173#page=2) motivates a bounded cusp test. Neither uniform summability nor a positive leading amplitude is inferred from field theory. Related context includes [Itoi and Kato](https://arxiv.org/abs/cond-mat/9605105), [Binder and Barthel](https://arxiv.org/abs/2005.03643), [Lin, Starykh and Keselman](https://arxiv.org/abs/2604.12975) and the [conjecture in §6.2](https://arxiv.org/pdf/2609.38074#page=30).

## 4. A separate near-boundary bound

One can obtain a nonconditional estimate in a small, size-dependent interval adjacent to $\gamma=1$. Write $P$ for the two-spin swap and $Q$ for the two-spin singlet projector. The bond eigenvalues in spins $0,1,2$ give $X+\gamma X^2=P+\gamma\,1+3(\gamma-1)Q$. Drop the constant. At $\gamma=1$ the global ground vector of $\sum P$ on $3n$ sites is a unique SU(3) singlet of momentum zero. Here are details.

Every invariant eigenspace of $\sum P$ contains a vector with equal color counts. Indeed starting with a weight vector in that eigenspace, if two counts differ by at least two the global lowering operator for that pair is nonzero by the positive-weight SU(2) norm identity. It reduces the sum of squared counts. Iteration reaches equal counts. Within equal counts the inversion parity of a word reverses at each nontrivial adjacent swap, also across the seam. For the latter, exchanging unequal endpoint colors changes inversion parity by $1$ plus the number of interior occurrences of the two colors, which is $2(n-1)$ in addition to the first unit. Thus Perron–Frobenius gives a unique signed ground vector there, by connectivity. Translation preserves its sign pattern since moving the last letter to the front crosses $2n$ different letters. A product of completely antisymmetric trimers has nonzero overlap with this vector, since the inversion sign between trimers is constant. Projecting the product onto the global ground space therefore gives a nonzero SU(3) singlet. Its orthogonal complement in that eigenspace, if nonempty, would also contain a balanced vector by the lowering argument, a contradiction.

Denote the singlet by $\psi_1$. With $n_j$ the projector onto a chosen color, the unitary $\exp(-2\pi i\sum_j j n_j/L)$ applied to $\psi_1$ has momentum $q$ by the fixed total $L/3$. Its energy under $\sum P$ rises at most $2\pi^2/L$, since each swap acquires phase $1$ or $e^{\pm 2\pi i/L}$ and the reference state can be taken real. With $\lambda=\gamma-1>0$ this gives
$$
 0\le\min\operatorname{spec}(H|_q)-E_0
 \le 2\pi^2/L+3\lambda L .
$$
Let $g_{1,L}>0$ be the full first gap at $\gamma=1$. If $3\lambda L<g_{1,L}$, the minimum on the left is strictly excited by operator comparison, so the bound applies to $\Delta_L$ itself. In particular it proves strict closure along joint sequences satisfying that inequality and $\lambda L\to0$. This interval does not address a fixed $\gamma>1$. Applying the twist directly to the true ground state would also require care because $Q$ permits color conversion.

## Reproduction and limits

Run `python -I -B check.py` with NumPy and SciPy. The Hamiltonian commutes with SU(2) and every multiplet here contains a zero-magnetization representative of the same momentum. The code resolves translation in that subspace, checks the single-mode estimate and reports the gap and static test at two fixed couplings on small rings. Its numerical threshold handles roundoff only. [Output](output.txt) cannot establish the asymptotic cusp. The unresolved step for a fixed coupling is proving a sufficiently strong static criterion or finding a different argument for the gap.
