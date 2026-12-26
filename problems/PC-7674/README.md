# PC-7674 | Blockade radius, revival width and a continuum history operator

**Partial result for all three cell-product families.** Fix the odd-cell deformation to $\beta=0.65$ as in the [source paper, main text and supplement](https://arxiv.org/pdf/2410.18913). The problem card leaves it unspecified, as pointed out in the archived discussion of issue 7619. This choice matters at finite radius. No conclusions below concern the approximate $J^y$ ground state or entanglement towers.

Write $a=\alpha$, $K=2a+e$ with $e=0,1,2$, $M=N/K$, and $\tau=t\sqrt a$. Let
\[
 A_{a,M}(\tau)=\langle K|e^{-i\tau H_a/\sqrt a}|K\rangle,\qquad
 F=|A_{a,M}|^2,\quad R_{a,M}(\tau)=-\frac{\log F}{M K\log d_a}.
\]
The dependence on $e$ is suppressed. These are finite periodic chains. Three results address different ways of selecting a revival.

1. **All sizes.** On any scaled interval $0<l<u<\infty$, the ratio at its best return is at most $2\pi\sqrt2/[(1/l-1/u)K\log d_a]$. In particular a thermal-size first revival in a bounded scaled time range would have to collapse between its neighboring troughs to width $O(1/\log a)$. No convergence assumption is used here.
2. **Pointwise thermodynamic envelope.** There is a continuous function $g_\infty(\tau)$, common to all three families on $[0,6]$, such that
\[
 \lim_{a\to\infty}\ \sup_{0\le\tau\le6}
 \left|\liminf_{M\to\infty}\frac{-\log F}{M}-g_\infty(\tau)\right|=0 .
\]
It follows that at every fixed scaled time in this window where the ordinary thermodynamic limit exists, the normalized rate is $O(1/\log a)$ uniformly. A bounded change of the number of cells suffices to find a size with this upper bound even at a time chosen depending on the original size. The proof uses a common continuum history operator and a two-cell rational calculation that excludes a vanishing spectral radius at the zero of the one-cell return.
3. **Moving extrema.** The normalized rate at any positive stationary fidelity in this window tends to zero along $a,M\to\infty$ if the limiting transfer spectrum at the accumulating time has one simple leading eigenvalue, or two simple leading eigenvalues with different logarithmic derivatives. This is a sufficient criterion, not a verified global spectral assumption.

Thus a very narrow, cancellation-dominated first peak remains a loophole. The statements do not equate the best return in an arbitrary interval with the first local maximum.

## 1. A norm bound and the width obstruction

Use half-block lengths $L_A=\lfloor K/2\rfloor$ and $L_B=K-L_A$. Each half-block is empty or has a single particle with coordinate $x\in\{0,\ldots,L-1\}$. If successive occupied half-blocks are adjacent and their labels are $x,y$, compatibility requires
\[
 L_{\rm left}+y-x>a.
\]
Check every directed bond around the ring. Nonadjacent blocks have at least $a$ intervening sites and need no further tests. The initial $A$ blocks are empty, the $B$ blocks occupied with coefficients $c_j=1/\sqrt{L_B}$ except for $e=1$, where $c=(\beta,1,\ldots,1)/\sqrt{a+\beta^2}$.

In $h=H_a/\sqrt a$, a single half-block term at fixed neighboring labels is a star joining the vacuum to allowed coordinates with matrix element $1/\sqrt a$. Its norm is at most $\sqrt{L/a}$. Hence $E=\|h\|\le 2\sqrt2 M$. Excitation parity anticommutes with $h$ and the initial state has definite parity. The return $A$ is real and even on the real axis, and $A(iy)\ge1$ by its symmetric spectral measure.

The function $B(z)=e^{iEz} A(z)$ has modulus at most one in the upper half-plane. Apply the disk submean inequality for $\log|B|$ after mapping the center to $iy$, then Fatou to the nonnegative negative logarithm at the boundary. The boundary measure is $y\,d\tau/[\pi(\tau^2+y^2)]$, giving
\[
 \int_{\mathbb R}\frac{-\log|A(\tau)|}{\pi(\tau^2+y^2)}\,d\tau
 \le E-y^{-1}\log A(iy)\le E.
\]
Zeros on the real axis are allowed. Let $y\downarrow0$ by monotone convergence and use evenness to obtain
\[
 \boxed{\int_0^\infty\frac{-\log F(\tau)}{M\tau^2}\,d\tau
           \le 2\pi\sqrt2.}
\]
This proves the interval bound. More generally the measure of $\{\tau\in[0,U]:R_{a,M}(\tau)\ge\eta\}$ is at most $2\pi\sqrt2 U^2/(\eta K\log d_a)$. Between the neighboring local minima of an isolated peak, $F$ is at most its peak height, giving the width claim inside $[0,U]$. One flank suffices if only one trough is known.

For the normalization put $w=a\log d_a$. Then $e^w(e^{w/a}-1)=1$, so $w\le W(a)$ and $w e^w=a[1+O(W(a)/a)]$ by expansion, where $W$ denotes Lambert's function. Thus $K\log d_a\sim2W(a)\sim2\log a$. The width bound reflects the combination of blockade and the scaled bandwidth. By itself it does not diagnose a scar, since it also constrains non-revival times.

## 2. A trace-class transfer operator without a time lattice

The use of transfer eigenvalues for return amplitudes and crossings has precedent in [Andraschko and Sirker](https://arxiv.org/pdf/1312.4165). Here a continuous-time representation allows comparison of all three radii sequences in one space.

A half-block history of type $A$ or $B$ has $2m$ flips at ordered times in $[0,1]$, starts and ends in its prescribed occupation, and carries an independent uniform coordinate $u\in[0,1)$ for each occupied interval. The label in a finite block is $\lfloor Lu\rfloor$. There are $m$ labels in $A$ and $m+1$ in $B$. The history measure $\nu$ sums ordinary ordered-simplex Lebesgue measure times the uniform label measures over $m\ge0$. Its mass at $m$ is $1/(2m)!$. When there are no flips in $B$, the first and last labels are the same.

For $p$ a history of length type $L$, assign the weight
\[
 w_L(p)=(-\tau^2 L/a)^m
 \begin{cases}
 1 & A,\\
 \omega(u_{\rm first})\,\omega(u_{\rm last}) & B,
 \end{cases}
 \qquad \omega(u)=\sqrt{L_B}\,c_{\lfloor L_Bu\rfloor}.
\]
Let $G_{AB}(p,q)$ equal one exactly when every simultaneous occupation obeys the left-to-right bond rule, and zero otherwise. Define $G_{BA}$ with reversed block types but the same spatial orientation. On their history $L^2$ spaces form the kernels
\[
 X(p,q)=w_A(p)G_{AB}(p,q),\qquad
 Y(q,p)=w_B(q)G_{BA}(q,p),\qquad T_a=XY.
\]
The factorial simplex masses make both kernels Hilbert–Schmidt uniformly on compact complex $\tau$ sets. Their product is entire in trace norm. The exact identity is
\[
                   A_{a,M}(\tau)=\operatorname{Tr}(T_a(\tau)^M).
\]
Indeed in the exponential expansion every site event here is a creation or deletion on a half-block. Sorting the union of the local event times supplies the global time ordering with no extra multinomial. Each pair of flips contributes $-\tau^2/a$. Summing coordinates supplies $L^m$ in $A$, and $L^{m+1}$ times the two endpoint coefficients in $B$, exactly as in the weights. The pair constraints impose precisely the allowed intermediate states. All rearrangements are absolutely summable at fixed $M$. The trace formula for $M=1$ includes both directed bonds.

### Continuum comparison

Define $T_\infty$ by replacing $L/a$ and $\omega$ by one and the bond rule by $u_{\rm left}<u_{\rm right}$. Uniformly for $|\tau|\le R$,
\[
                    \|T_a-T_\infty\|_1\le C_R a^{-1/2}.
\]
In fact, for each pair of occupied intervals the two tests can differ only within $|u-v|\le 4/a$, by the rounding and $L\in\{a,a+1\}$. For flip counts $2m,2n$ the measure fraction of changed histories is at most $8(m+1)(n+1)/a$ by a union bound. The odd endpoint factor is bounded and differs from one by $O(1/a)$ except on a set of measure $O(1/a)$, also when its two arguments coincide. Finally $|(L/a)^m-1|\le m 2^m/a$. Squaring the kernel differences, integrating and summing with the factorial masses gives $O_R(1/a)$ for each Hilbert–Schmidt norm squared. The trace ideal product inequality proves the claim. Derivatives on smaller disks converge by Cauchy's formula.

Equivalently at fixed $M$ the limiting model has a vacuum plus $L^2(0,1)$ per block. On compatible configurations $h_\infty$ creates a constant wavefunction on permitted coordinates and annihilates by its adjoint integral. The same convergent history expansion proves equality with $\operatorname{Tr} T_\infty^M$. The local star norm is at most one. At $M\ge2$, $\langle h_\infty^2\rangle/M=1+1/6$. The deletion contribution is one, and creation in an empty block requires three independent uniform labels in a prescribed order. The outgoing occupation patterns are orthogonal.

## 3. Nonvanishing of the spectral radius on the first scaled window

For $M=1$ simultaneous continuum occupation is impossible. Starting with the constant $B$ wavefunction, the accessible space is a three-state star with two unit couplings. Thus
\[
 \operatorname{Tr}T_\infty(\tau)=\tfrac12(1+\cos(\sqrt2\,\tau)).
\]
On $[0,6]$ its only zero is $\tau_*=\pi/\sqrt2$. At this time we use
\[
                   \operatorname{Tr}T_\infty(\tau_*)^2>0.037 .
\]
Here and below the trace of the square means $\operatorname{Tr}(T_\infty^2)$. The bound has the following finite rational certificate.

For $M=2$ there are four blocks $0,1,2,3$ with 1 and 3 initially occupied. Partition each sector by the list of block indices ordered by their continuous labels $0<u_1<\cdots<u_k<1$. A list is allowed precisely when any occupied directed neighbors occur in increasing order. Start with constant one on both lists $(1,3)$ and $(3,1)$. For each monomial on a list, one application of $h_\infty$ gives the following contributions.

- Insert a missing block at each permitted rank, with exponent zero for its new coordinate.
- Remove rank $j$ of exponent $p$, multiplying the remaining monomial by $(u_{j+1}^{p+1}-u_{j-1}^{p+1})/(p+1)$ with endpoints $0,1$.

The rules are the constant creation and its adjoint integral. Closing against the initial state integrates $u_1^i u_2^j$ to $1/[(i+1)(i+j+2)]$. The even moments through order eight are $1,7/3,79/6,1481/15,74827/90$. The attached exact-fraction recursion continues to order 38. At $\tau_0=6942/3125$ the degree-38 cosine series plus or minus $(4\tau_0)^{40}/40!$ lies strictly between $0.03714$ and $0.037141$ by rational comparisons. The error uses the degree-39 Taylor polynomial and $\|h_\infty\|\le4$. Since $|\tau_*-\tau_0|<2\cdot10^{-6}$ and the derivative is bounded by four, the bound follows.

By [Lidskii's trace theorem](https://web.math.ucsb.edu/~dai/book.pdf) at least one eigenvalue of the compact operator is nonzero everywhere on this window. A nonzero isolated eigenvalue cluster persists under operator-norm perturbation by the contour projection formula. The spectral radius of compact operators is continuous here, by that lower bound locally and upper semicontinuity via powers. Compactness of the time window and uniform convergence imply
\[
 \inf_{0\le\tau\le6}\rho(T_\infty(\tau))>0,\qquad
 \sup_{0\le\tau\le6}|\rho(T_a(\tau))-\rho(T_\infty(\tau))|\longrightarrow 0.
\]
This is qualitative, without a useful numerical lower bound on the infimum.

For a fixed trace-class $T$ with $\rho>0$, $\limsup_M|\operatorname{Tr}T^M|^{1/M}=\rho$. Indeed the eigenvalue power sum divided by $\rho^M$ consists of finitely many leading phases and an exponentially small tail. The Cesàro average of its absolute square tends to the sum of squares of the multiplicities of distinct leading phases. This proves the limsup formula even when some powers cancel. Here $\rho\le1$ since all the return amplitudes have modulus at most one. Hence the claimed continuous function is
\[
                      g_\infty=-2\log\rho(T_\infty).
\]
Near zero the full rate limit exists for large $a$, since $T_\infty(0)$ is rank one with sole nonzero eigenvalue one, and that simple gap persists. At a fixed time with several dominant phases a liminf in size cannot generally be upgraded by this argument.

## 4. How size and time selection can evade cancellations

**Neighboring sizes.** There are $L<\infty$, $c>0$ and thresholds such that for all sufficiently large $a,M$ and all $0\le\tau\le6$ some $0\le j<L$ satisfies $|A_{a,M+j}(\tau)|\ge c^{M+j}$. The size change depends on time. This does not bound every size.

To prove it, locally separate the leading cluster of $d$ eigenvalues $z_i$ (with multiplicity) of modulus at least $r>0$ from the remainder of modulus at most $q<r$, uniformly under small perturbations. This is possible even at ties by including the entire leading cluster. The trace norm is uniformly bounded. Interpolate $z^{-M}$ at the $z_i$ by a degree $<d$ polynomial $P(z)=\sum b_j z^j$. Repeated nodes may use Hermite interpolation. The coefficients satisfy $\sum |b_j|\le C(1+M)^{d-1}r^{-M}$, since the order-$k$ divided difference at $z_0,\ldots,z_k$ is
\[
 (-1)^k\prod_{i=0}^k z_i^{-1}
       \sum_{\sum n_i=M-1,\ n_i\ge0}\prod_{i=0}^k z_i^{-n_i}.
\]
This formula follows by expanding the divided difference of $(z-w)^{-1}$ in powers of $w$. Thus $\sum b_j\operatorname{Tr} T_a^{M+j}=d+o(1)$, using $O(q^{M-1})$ for the discarded power sums with any positive gap choice $q<r$. The largest of those $d$ amplitudes is at least a constant times $r^M/(1+M)^{d-1}$. A finite subcover gives the uniform claim, allowing a smaller $c$. The argument supplies no small practical value for $L$.

**Moving stationary points.** Let $a,M\to\infty$, $\tau\to\tau_c\in[0,6]$, with $F(\tau)>0$ and $F'(\tau)=0$. Reality implies $A'(\tau)=0$. Suppose the dominant eigenvalues of $T_\infty(\tau_c)$ consist of one simple eigenvalue or of two distinct simple eigenvalues with
\[
                  \lambda_1'/\lambda_1\ne\lambda_2'/\lambda_2 .
\]
The separated branches for $T_a$ and their derivatives converge locally by analytic contour projection and the trace-norm convergence. The remaining power sum and its derivative divided by $M$ are $o(\rho(T_a)^M)$ by the gap, using a small complex disk and Cauchy's inequality. In the two-branch case the leading terms of $(A,A'/M)$ are the matrix with first row $(1,1)$ and second row $(\lambda_1'/\lambda_1,\lambda_2'/\lambda_2)$ applied to $(\lambda_1^M,\lambda_2^M)$, now for the finite-$a$ branches. Its inverse is uniformly bounded. Thus $|A|$ at stationarity is at least a fixed positive multiple of $\rho(T_a)^M$. The one-branch case follows directly. In either case
\[
                    -M^{-1}\log F \to g_\infty(\tau_c).
\]
This is a specific obstruction to a thermal-size first peak. If a sequence of positive first peaks with normalized rates bounded away from zero stays in this window, its trough-to-peak width must shrink and every accumulating time must violate the simple-spectrum criterion. Determining whether such exceptional times occur, excluding peaks outside the window, and treating each small radius are separate unresolved tasks. The uniform $c<1$ for the first revival at all radii is not proved.

## Reproduction and context

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The rational part certifies the two-cell continuum result. A separate site-space calculation generates constrained spin configurations directly, checks the initial variance, and tests finite-size convergence at $\tau_0$. Its coarsely sampled best values on $[3.5,5.5]$ serve only as a scale check. A grid endpoint can win. No identification of the first peak is made from that grid.

The numerical revival observations and the state definition originate in [Kerschbaumer et al.](https://arxiv.org/pdf/2410.18913). The related [Desaules et al. study of frustrated arrays](https://arxiv.org/pdf/2605.05297) concerns a different geometric construction. The scaled-width inequality, history comparison and two-cell certificate here use neither an approximate spin algebra nor a semiclassical periodic orbit.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
