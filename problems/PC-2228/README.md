# Shrinking quasienergy windows for nonlinear coupled cat chains

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-2228](https://openrsi.foundation/openrsi-physics/commons/p/PC-002228/) · Partial result

## Setup and estimate

Use the closed ring from [#3182](https://github.com/OpenRSI-Foundation/physics-commons/issues/3182) and [#5184](https://github.com/OpenRSI-Foundation/physics-commons/issues/5184). There are $L$ sites of odd dimension $N\ge3$ and $U$ first applies a diagonal kick
$$
 K(x)=\exp\!\left(\pi i x^TBx/N+i\sum_j f_j(x_j)\right),\qquad
 B=4I+S+S^{-1},
$$
where $S$ is the cyclic shift and $f_j$ are any real phases on the grid. Next apply drift with momentum phase $\exp(-2\pi i k^Tk/N)$. In the smooth family $f_j(x)=2\pi N V_j(x/N)$ the torus map has kick $p'=p+Bq+\nabla V(q)$ and drift $q'=q+2p'$ modulo one, with effective Planck constant $1/(2\pi N)$. This convention follows from the phase difference across a one-grid-point shift. We need no semiclassical remainder estimate because the argument is exact at each $N$.

Let $U|\nu\rangle=e^{2\pi i\theta_\nu}|\nu\rangle$ in any orthonormal eigenbasis, $D=N^L$, and $O$ be traceless on one site with $\|O\|\le1$. Put
$$
 m=\lfloor L/4\rfloor\ge4,\quad E=N^{-L/4},\quad
 b_m=(3m-2)D^{-1}\operatorname{Tr}(O^\dagger O)/m^2.
$$
For any half-open arc $J$ of length $f$ on the unit circle let $d_J$ be its fraction of eigenvalues with multiplicities. Then
$$
 |d_J-f|\le8/(m+1)+4mE.
$$
Whenever $d_J>0$, for **every** frequency center $\eta$,
$$
 \frac{1}{D d_J}\sum_{\nu:\theta_\nu\in J}
 \sum_{\mu:\|\theta_\mu-\theta_\nu-\eta\|_{\mathbb R/\mathbb Z}\le 1/(4m)}
 |O_{\mu\nu}|^2
 \le\frac{\pi^2}{4}\frac{(f+8/(m+1)) b_m+4m E}{d_J}.
$$
For diagonal terms alone take $\eta=0$ and drop $\pi^2/4$. In particular, for $f\ge20/(m+1)$ and $L$ large both bounds are $O(1/L)$ uniformly as the semiclassical dimension varies. Degenerate eigenspaces cause no exception. The diagonal estimate gives density-one convergence to the normalized trace in those arcs. These are Floquet estimates and give no analogous energy-shell statement for autonomous models.

## A twisted spatial transfer bound

For **every** product of site Weyls $W$ and integer $k\ge1$,
$$
 |\operatorname{Tr}(U^k W)|\le N^k .
$$
Indeed the one-site drift kernel $D_N(y,x)=N^{-1}\sum_p e^{2\pi i[(y-x)p-p^2]/N}$ has modulus $N^{-1/2}$. Squaring the sum and summing first over one momentum kills all differences except zero since 2 is invertible. In the trace path sum take a column $z=(x_{j,0},\ldots,x_{j,k-1})$ of positions at each site immediately before each kick. The final drift lands at the argument dictated by the Weyl translation when closing the trace. That translation and its frequency phase affect only the column at that site. All column factors are therefore $N^{-k/2}$ times phases, including the on-site kicks. Each adjacent pair of columns has factor $\exp(2\pi i z\cdot z'/N)$. Absorb the normalization into this last factor to obtain a unitary Fourier matrix of dimension $N^k$. The spatial contraction is the trace of a product of unitary diagonal phases and these Fourier matrices, proving the bound.

Consequently for any $C$ supported on $s$ sites, of norm at most one,
$$
 D^{-1}|\operatorname{Tr}(U^k C)|\le N^{k+s-L}.
$$
Indeed its normalized Weyl coefficients have squared sum at most one and there are $N^{2s}$ of them. This step allows arbitrary nonlinear spreading inside a short cone.

## From propagation to a frequency strip

Put $O_t=U^{-t}OU^t$ and $A=m^{-1}\sum_{t=0}^{m-1}e^{2\pi i\eta t}O_t$. As in [#5184](https://github.com/OpenRSI-Foundation/physics-commons/issues/5184), the normalized autocorrelation vanishes at lags $2,\dots,m-1$. To recall why, for a single-site Weyl with frequency $r$ and shift $s$, drift gives shift $s'=s+2r$. The quadratic kick adds $Bs'$ to frequency while additional Fourier terms live only where $s'$ is nonzero. If $s'\ne0$ the new outer frequencies are $s'$ with zero shift, then double on each further new site. If $s'=0$ the first step produces a nonzero pure frequency, delaying propagation by just one step. No wrapping occurs in this range. Thus each term is orthogonal to the original site algebra. The two lag-one contributions are each bounded by Cauchy–Schwarz, yielding $D^{-1}\operatorname{Tr}(A^\dagger A)\le b_m$.

Now $C=A^\dagger A$ has norm at most one and support on at most $2m-1$ sites. Hence the positive measure placing mass $C_{\nu\nu}/D$ at $\theta_\nu$ has Fourier coefficients of orders $1,\ldots,m$ bounded by $E$. The same holds for $C=I$. For a positive measure of mass $a$ with these coefficient bounds the discrepancy on any arc is at most $8a/(m+1)+4mE$, as used in [#3182](https://github.com/OpenRSI-Foundation/physics-commons/issues/3182). For completeness, convolution with the normalized degree-$m$ Fejér kernel gives discrepancy at most $2mE$ by Fourier expansion. Its tail outside distance $\delta=2/(m+1)$ has mass $\tau\le1/4$ by the bound $1/[4(m+1)x^2]$ on $0<|x|\le1/2$. The maximal absolute discrepancy $\Delta$ equals the supremal excess by complementation. Enlarge an arc approaching this excess by $\delta$ on either side. For shifts in the central interval the new excess is at least the old excess minus $2a\delta$, and elsewhere at least $-\Delta$. If enlargement fills the circle the original excess is already at most $2a\delta$. Otherwise $(1-2\tau)\Delta\le2mE+2a\delta$, as required.

Finally $C_{\nu\nu}=\sum_\mu |A_{\mu\nu}|^2$. On the stated strip the time average multiplying $O_{\mu\nu}$ has modulus at least $2/\pi$ by the finite geometric sum, and it is one at exact resonance. The two discrepancy estimates give the result.

## Relation to earlier work

[#3182](https://github.com/OpenRSI-Foundation/physics-commons/issues/3182) proves a shrinking-arc estimate in the linear chain by counting fixed labels. [#5184](https://github.com/OpenRSI-Foundation/physics-commons/issues/5184) proves one-site decorrelation and a full-circle variance bound for arbitrary additional diagonal kicks. Here a spatial transfer argument permits shrinking arcs even with those kicks and controls off-diagonal resonances.

The method uses space–time duality as in [Gutkin et al., Local correlations in dual-unitary kicked chains](https://arxiv.org/abs/2001.01298). The Fourier discrepancy argument and propagation estimate are adapted from the two Commons proofs above.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 with NumPy. The saved output is [here](check_output.txt). Small systems check the twisted spatial transfer identity and one-site decorrelation. The shrinking-arc theorem is analytic.
