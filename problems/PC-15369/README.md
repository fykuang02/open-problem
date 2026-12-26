# PC-15369 · Dense perturbations, two quadratic leakage bounds and an expanding front window

## Scope

For a homogeneous gate I obtain an absolute error bound for replacing the exact four-copy evolution by the full maximally chaotic subspace (MCS) compression. The accumulated error bound **does not grow with the number of columns**. The price is an explicit dependence on width and on a finite-width mixing sum. This proves a Gaussian front for the exact even-parity OTOC in a joint weak-perturbation, diverging-width and late-time limit. Arbitrarily late front propagation at fixed perturbation remains open.

I use the geometry of [Rampp, Moessner and Claeys, Eqs. (3)–(9)](https://arxiv.org/pdf/2210.13490) and the full column viewpoint of [Huang et al., Eq. (7)](https://arxiv.org/pdf/2308.16179). The following argument uses the physical gate throughout. In particular, it controls feedback through all discarded modes without a diagonalizability assumption.

## Column convention and bound

Use normalized Hilbert-Schmidt inner product on physical operators, with local orthonormal basis $\sigma_0=I,\sigma_1,\ldots,\sigma_d$, $d=q^2-1$. Write $|A)$ for the normalized vectorization, $v=|I)(I|$, $D=q^2$. On **matrices of operator coefficients** use the ordinary trace and trace norm. A column $T$ is a quantum channel on these matrices. Append memory $v$ on the right. From site $n$ down to $1$, conjugate the operator on the current site and memory by the physical gate, retain the right output as site $j$ and pass the left output on as memory. Trace the final memory. In vectorization each collision uses $U\otimes\bar U$ on amplitudes and its conjugate on their conjugates. Take $U$ to denote the acting gate in the chosen direction, replacing it by its adjoint for the opposite Heisenberg convention.

Set
$$
F_j=I_D^{\otimes j}\otimes v^{\otimes(n-j)},\qquad
R_0=F_0,\qquad R_j=F_j-F_{j-1}\quad(1\le j\le n).
$$
$R_j$ resolves the rightmost nonidentity label. With $r_j=\mathrm{Tr}R_j$, the orthogonal MCS projector is the measurement and preparation channel
$$
P X=\sum_{j=0}^n (R_j/r_j)\mathrm{Tr}(R_j X).
$$
Indeed the normalized strings $F_j/q^j$ are precisely the two folded pairings with a single wall and overlap $q^{-|i-j|}$. Set $Q=1-P$. Put $A=PTP$ acting on the range of $P$, and
$$
K_n=\sum_{h\ge0}\|(QT_0Q)^h|_{\mathrm{ran}Q}\|_{1\to1},
\quad e=\|U-V\|_{\rm op}\le |\varepsilon|\,\|W\|_{\rm op}.
$$
Here $T_0$ uses the dual-unitary gate $V$. Maximal chaos in the peripheral sense, i.e. all other eigenvalues strictly inside the unit circle, implies $K_n<\infty$ at each width by the reducing property proved below. Merely counting eigenvectors at $+1$ would require excluding other peripheral phases separately.

Let $z=z_1$ be the probability of losing the last active label from the uniformly mixed traceless endpoint in one collision, given explicitly below. If $8ne K_n\le 1/2$, then with constants depending only on $q$,
$$
\boxed{\displaystyle
\|T^m-A^mP\|_{1\to1}\le C_q
\left[n^4 z K_n+
\frac{K_n(1+n^2 z K_n)}{m+1}\right].} \tag{1}
$$
This holds also if $z=0$. For the usual traceless Hermitian normalized local operators $\alpha,\beta$, take right boundary $v^{\otimes(n-1)}\otimes|\beta)(\beta|$ and left functional given by the observable $(\alpha\otimes\bar\alpha)\otimes I_D^{\otimes(n-1)}$. They implement the insertion and the normalized trace of conjugation by the probe. Their trace and operator norms are bounded by $1$ and $q$, so (1) controls the physical OTOC without any exponential boundary factor.

## Why both off-diagonal blocks cost a square

Define same-side physical channels
$$
L(X)=q^{-1}\mathrm{Tr}_2[U(X\otimes I)U^\dagger],\qquad
R(Y)=q^{-1}\mathrm{Tr}_1[U(I\otimes Y)U^\dagger].
$$
Their restrictions to traceless inputs have equal squared Frobenius norms $dz$. In fact the first norm is $\sum_{a>0}\|L(\sigma_a)\|_2^2$, where $\|\cdot\|_2$ is normalized on physical operators. Averaging this squared vacuum-output amplitude gives the loss probability. For equality, reshape $U_{a'b',ab}$ into a matrix $H$ with row $(a',a)$ and column $(b',b)$. The entries of the full channel matrices are rearrangements of $HH^\dagger/q$ and the transpose of $H^\dagger H/q$ respectively. Both contain the unit identity block. This gives exactly $z=(\mathrm{Tr}[(HH^\dagger)^2]/q^2-1)/d$, the operator-entanglement parameter in the source. Both restrictions vanish at dual unitarity, hence $z=O(e^2)$. The adjoint channels have the same norms.

Here is a propagation estimate in **one** physical replica. Start with a unit traceless operator in the incoming memory and $j$ fresh identities. Let $M_j$ be its map to the retained string after normalized trace over the outgoing memory. Then
$$
\|M_j(X)\|_2^2\le j d z.
$$
At each collision split the active memory into a stopped part with identity on the new memory, and a continuing part traceless there. The stopped amplitude is given on that wire by $R$ restricted to traceless operators, of norm at most $\sqrt{dz}$ even tensored with preceding wires. The continuing norm is at most one. A stop emits a traceless retained operator, followed only by identities. Different stopping positions are orthogonal, and the last memory trace kills any still continuing part. The same estimate applies in reverse using $L^\dagger$.

For $f_j=F_j/D^j$, the last $n-j$ collisions have vacuum inputs. In the active block use the exact expansion $v=q^{-2}\sum_{a=0}^d\sigma_a\otimes\bar\sigma_a$ on the incoming memory. The fresh coefficient matrices are maximally mixed, so each of the two physical replicas evolves from identity on those inputs. Thus in replica ordering
$$
T f_j-f_j=q^{-2j}\sum_{a>0}M_j(\sigma_a)\otimes
\overline{M_j(\sigma_a)}\otimes v^{\otimes(n-j)} .
$$
By the trace to Hilbert-Schmidt norm inequality this has trace norm at most $j d^2 z$. The normalized endpoint is $(D f_j-f_{j-1})/(D-1)$ for $j>0$. Consequently $C=QTP$ on the MCS satisfies $\|C\|_{1\to1}\le c_q n z$ and $C v^{\otimes n}=0$.

For the other direction $T^\dagger F_j$ tests vacuum on the first $k=n-j$ outputs encountered. Later collisions disappear by trace preservation. On the active $k$ wires this test is $J_k^\dagger J_k$, where the amplitude map $J_k$ inserts identity memory, evolves, and projects all retained outputs onto the identity label, keeping the final memory. $J_k$ and $J_k^\dagger$ carry identity to identity and preserve tracelessness. The adjoint on traceless inputs is exactly the reverse stopping calculation above. Thus
$$
\|T^\dagger F_j-F_j\|_\infty\le (n-j)d z .
$$
Subtract adjacent tests and sum their absolute measurement errors to get $\|B\|_{1\to1}\le 2 d (n+1)n z$ for $B=PTQ$ restricted to $\mathrm{ran}Q$. These two arguments also give $T_0P=PT_0=P$.

## Excursions and the lifetime of the compressed chain

Write $N=QTQ|_{\mathrm{ran}Q}$. Across one gate the induced trace-norm change is at most $4e$ by telescoping the two amplitude copies and their conjugates. Channels are trace-norm contractions, and $\|Q\|\le2$. Thus $\|N-N_0\|\le8ne$. Duhamel's identity for powers summed up to any finite cutoff gives
$$
K'=\sum_{h\ge0}\|N^h\|\le 2K_n
$$
under the stated condition. All following block norms are induced trace norms on their indicated domains.

On endpoint probabilities $A$ is a classical chain. Starting from $j>0$, it either stays with probability $1-z$ or drops at least one site. No later collision revisits the retained endpoint. State zero is absorbing. For $z>0$ the sum of nonabsorbed probabilities over all column numbers is therefore at most $n/z$ per starting state by geometric waiting times. For an arbitrary MCS input $x$, linearity and the disjoint projectors imply
$$
\sum_{a\ge0}\|CA^a x\|_1 \le \|C\| (n/z)\|x\|_1.
$$
This use of a common input inside the sum avoids an extra factor from the number of endpoints.

For inputs in $\mathrm{ran}Q$, decomposing at first return gives
$T^m|_Q=N^m+\sum_{h<m} T^{m-1-h}B N^h$.
Hence $\|PT^m|_Q\|\le K'\|B\|$ and $\sup_h\|N^h\|\le 1+K'\|B\|$. Summing $\|N^m\|\le\|N^h\|\|N^{m-h}\|$ yields $\|N^m\|\le K'(1+K'\|B\|)/(m+1)$.
For inputs in the MCS the last excursion gives $\|QT^m|_P\|\le K'\|C\|$. Decomposing at first departure,
$$
PT^m x-A^m x=\sum_{a<m} PT^{m-1-a}|_Q\, C A^a x .
$$
Its trace norm is at most $K'\|B\|\|C\|(n/z)\|x\|_1$. This proves (1) including the initial $Q$ part of norm at most two. At $z=0$ all couplings vanish, so no division by zero is needed.

## The full compressed front has finite-q corrections

The jump size before truncation at the absorbing endpoint has a width-independent law $J$. To see this, continue supplying independent maximally mixed coefficient sites to the left of the endpoint and count consecutive vacuum outputs. The first success has probability $z$. Conditional on every prior success the memory is a density matrix. At each subsequent collision the channel from this memory to the retained coefficient state is $R\otimes\bar R$ in replica ordering, because the fresh site is maximally mixed. Its vacuum test is
$$
(R^\dagger\otimes\bar R^\dagger)v
=q^{-2}\left[I\otimes I+
\sum_{a>0} R^\dagger(\sigma_a)\otimes\overline{R^\dagger(\sigma_a)}\right].
$$
The deviation from $p I_D$, $p=1/q^2$, has operator norm at most $d z$ by $\|X\|_{\rm op}\le\sqrt q\|X\|_2$. Thus at sufficiently small $z$
$$
z(p-dz)^{s-1}\le\Pr(J\ge s)\le z(p+dz)^{s-1},\quad s\ge1.
$$
Summing the tails gives
$$
\mu=\mathbb E J=\frac{z}{1-p}+O_q(z^2),\qquad
\sigma^2=\mathrm{Var}\,J=\frac{(1+p)z}{(1-p)^2}+O_q(z^2).
$$
The third absolute centered moment is $O_q(z)$. The compression resamples uniformly at the new endpoint after each column. Thus with $S_m$ a sum of independent copies of $J$, the compressed even OTOC equals
$$
\Pr(S_m\ge n)-d^{-1}\Pr(S_m=n-1).
$$
Indeed the probe on normalized endpoint states gives $1,-1/d,0$ at endpoint $0,1,\ge2$ respectively. Berry–Esseen, including the single lattice atom by differencing two CDF values, gives $\Phi((m\mu-n)/\sqrt{m\sigma^2})+O_q((mz)^{-1/2})$ with $\Phi$ the standard normal CDF.

Take $n=(t-x+2)/2$, $m=(t+x)/2$, $mz\to\infty$ and $|m\mu-n|=O(\sqrt{mz})$. When $neK_n\to0$ and $n^4 zK_n\to0$, (1) gives this Gaussian profile up to $o(1)$ **for the exact circuit**. Here $n\asymp mz$, so $K_n/m\to0$. In physical coordinates the center velocity and width variance per time in this window are
$$
v_*=\frac{1-\mu}{1+\mu}
=1-\frac{2z}{1-p}+O_q(z^2),\qquad
D_*=\frac{4\sigma^2}{(1+\mu)^3}
=\frac{4(1+p)z}{(1-p)^2}+O_q(z^2).
$$
This follows by substituting $m\mu-n=(1+\mu)(x-v_*t)/2-1$. Dropping every jump beyond one changes the leading finite-$q$ coefficients.

## Size of the window and limitations

For any maximally chaotic reference with a genuinely duality-breaking analytic direction, widths may diverge by taking the perturbation sufficiently small at each width, then $m$ near $n/\mu$. A quantitative sufficient window follows if a spectral gap $\Delta>0$ holds uniformly on the complement. With $b=1-\Delta/2$, its resolvent on $|\lambda|=b$ has Hilbert-Schmidt induced norm at most $[2(q+1)/\Delta]^{q^{4n}}$ by the determinant lower bound and all but the smallest singular value bounded by $q+1$. Indeed the full column has Hilbert-Schmidt norm as a map at most $q$ by the final partial trace. Changing to trace norm costs at most $q^n$. Integrating the resolvent for powers yields a geometric bound with that prefactor times $b^{h+1}$. Taking the minimum with trace contractivity of $T_0^h|_Q$ and summing gives $K_n=O_{q,\Delta}(q^{4n})$. Thus $n\le c\log(1/e)$ with $c<1/(4\log q)$ suffices under that gap assumption. The proof allows much larger widths when the actual mixing sum is smaller.

No uniform gap is proved here. The result does not justify exchanging the limits and reading off the exact asymptotic transport coefficients at fixed nonzero perturbation. Other boundary conventions require their own evaluation on the endpoint projectors. Run **python -B -I -X utf8 check.py** for the targeted gate-level checks.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
