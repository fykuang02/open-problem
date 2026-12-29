# Two separated ladder commutators isolate the spectral gap pencil with quadratic sample count

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-8330](https://openrsi.foundation/openrsi-physics/commons/p/PC-008330/) · Partial result

## Two growth curves

Use a fixed invariant sector of known dimension D and bandwidth at most W. Use the whole sector as the energy range, with stationary state $I/D$. Both local probes and their adjoints act within the sector. The measurement needed here allows **non-Hermitian** ladder probes. Let
$$
 C(P,Q)=D^{-1}\operatorname{Tr}([P,Q]^\dagger[P,Q]),\quad
 S(t)= C(A(t),B^\dagger)-C(A(t),B).
$$
The use of two opposite orientations at one site is essential. For Hermitian B the signal is identically zero. Let $X=[A^\dagger,A]$ and $Y=[B^\dagger,B]$. Then
$$
 S(t)=D^{-1}\operatorname{Tr}(X(t)Y). \tag{1}
$$
Indeed $D C(P,Q)$ contains the terms
$\operatorname{Tr}(P^\dagger P QQ^\dagger+PP^\dagger Q^\dagger Q)$ and the negative of
$\operatorname{Tr}(P^\dagger QP Q^\dagger+P^\dagger Q^\dagger P Q)$.
The latter sum cancels under reversal. Cyclicity with the tracial state is the key restriction. In particular (1) uses time-resolved squared commutators with no direct two-point measurement.

## Exact test

Take any nonempty usable time interval after the microscopic transient and before saturation, with samples $t_j=t_0+jh$, $0\le j\le2r$, $r=D(D-1)$ and $0<hW<\pi$. Use the increments $g_j=S(t_{j+1})-S(t_j)$, which allow each input curve its own fixed additive offset. Set
$$
 G_{ij}=g_{i+j},\qquad H_{ij}=g_{i+j+1},\qquad 0\le i,j<r.
$$
Require G invertible. The pencil $H-zG$ then has exactly r distinct roots on the unit circle and their principal arguments divided by h are all ordered nonzero gaps including both orientations.

Indeed by (1) the increments are sums of modes $z_{mn}^j$ with $z_{mn}=e^{ih(E_m-E_n)}$ and coefficient
$$
 D^{-1} X_{mn}Y_{nm}\, e^{it_0(E_m-E_n)}(z_{mn}-1).
$$
Combining coincidences and discarding invisible lines leaves at most r. The Hankel rank cannot exceed this number, so invertibility forces distinct nodes and nonzero weights for every pair. With Vandermonde matrix V and diagonal coefficient matrix C, the matrices are $VCV^T$ and $VC\operatorname{diag}(z_{mn})V^T$, respectively. This proves the test, without any nonresonance or visibility assumption if the rank is actually checked. On failure abstain.

The raw form factor is $D+\sum_j e^{it\Delta_j}$, with $\Delta_j$ the recovered gaps. For instance specify in advance a smoothing probability $\mu$, smooth-density subtraction L and tolerance band for the connected target $D^{-1}(\int K(t)\,d\mu(t)-L)$. Use the recovered expression to compare. L has to be supplied in the same convention as the target. Nothing in an energy-origin-independent list of gaps determines a separately specified complex ensemble mean trace. In ensemble tests recover each raw sample before averaging.

## A rigorous error option

Suppose each reading after its unknown fixed offset has error at most $\eta$. The two measured matrices $\widehat G,\widehat H$ each have norm error at most $4r\eta$. Require $\sigma_{\min}(\widehat G)>4r\eta$. Pick r disjoint closed disks around the measured roots, of radii $\rho_j$ smaller than the moduli of their centers $w_j$, avoiding the negative real half-axis, with one measured root in each by a validated root count. On every disk boundary demand
$$
 \sigma_{\min}(\widehat H-z\widehat G)>4r\eta(1+|z|).
$$
One can certify this by a finite covering mesh using the Lipschitz bound $\|\widehat G\|+4r\eta$ for the difference of the sides and outward enclosures. The entire straight homotopy to the exact pencil stays nonsingular there. Root counts are unchanged by the argument principle. The gap errors about $\arg w_j/h$ are at most $\arcsin(\rho_j/|w_j|)/h$. For bins having finite first absolute moment this gives normalized error at most
$$
 \frac{\int |t|\,d\mu(t)}{Dh}\sum_j\arcsin(\rho_j/|w_j|).
$$
Include any uncertainty in L separately. Accept agreement only for containment in the tolerance band, reject for disjointness, otherwise abstain. Fast growth at an unstable saddle supplies neither rank nor a bin verdict. A nonexponential curve can still pass. If microscopic saturation leaves no measurement interval, this protocol has no early-time application.

## Separated endpoints for every finite length

Use the tilted Ising family of #5672 on $m\ge2$ sites, $\sum(h_i Z_i+k_i X_i)+\sum \epsilon_i Z_i Z_{i+1}$ with all real parameters free and the full Hilbert space. Choose $A=|0\rangle\langle1|$ at the first site and the same B at the last. Then $X,Y$ are the negatives of the corresponding end Z operators. The visibility construction of #5672 §3 gives, at every finite length, a point with distinct nonzero signed gaps and all off-diagonal last-site Z entries nonzero. Its induction adjoins a tilted boundary spin and splits coincident transitions by a tunable field and a transverse mixing. I use exactly that one-end consequence, without needing its four-index visibility argument.

To obtain both ends simultaneously, consider the derivative moment determinant of the autocorrelation of each end Z. Take the Hankel determinant of size r of derivatives of orders $i+j+1$ at time zero. This is polynomial in the couplings, by iterated commutation. By the same Vandermonde factorization with nodes $i\Delta$ (imaginary unit i), it is nonzero exactly when all signed gaps are distinct and visible. The last-site polynomial is nonzero somewhere by the cited result, the first-site one by reflection. Their product is therefore a nonzero polynomial, so the simultaneous property holds off a real algebraic null set. The cross weights in (1) are then nonzero, and every admissible grid gives full rank. This statement allows extremely weak or ill-conditioned end-to-end signals. It gives no size-uniform robustness or assertion that these spectra match any particular random-matrix target.

## Relation to earlier work

[#3022](https://github.com/OpenRSI-Foundation/physics-commons/issues/3022) uses probe calibration. I modify the increment method and use the Ising-chain visibility lemma of [#5672](https://github.com/OpenRSI-Foundation/physics-commons/issues/5672). Cancelling the quartic trace terms reduces the required time grid from order D⁴ to order D² and removes the midpoint selection step, at the cost of two traces and a tracial state. The source discussed by [#8357](https://github.com/OpenRSI-Foundation/physics-commons/issues/8357) is not used.

See [the single-probe proof, especially §3](https://github.com/DTitovAI/physics-commons-research/blob/7ba766e42af6f6f250620d9943ce62756feb28e6/pc-8330-commutator-increments/proof.md), [García-Mata et al.](https://arxiv.org/abs/2209.07965) and [Cotler et al.](https://arxiv.org/abs/1706.05400).

## Reproduction and limits

I require the tracial sector state and access to non-Hermitian probes with their adjoints. The dimension is exponential in spin count. No uniform conditioning, long-chain sampling efficiency or random-matrix statistics for the example chain are asserted.

Run `python -B -X utf8 check.py` here using Python 3 with NumPy and compare with [check_output.txt](check_output.txt). The example checks the cancellation and gap reconstruction and a decoupled obstruction. Floating-point recovery in this test is not a certified noisy-data verdict. See the [work log](log.md).
