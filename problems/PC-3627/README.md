# Sharp local persistence with pairwise uncorrelated perturbing terms

**PC-3627, partial result.** In the embedded-band setting of [Titov #346](https://github.com/OpenRSI-Foundation/physics-commons/issues/346) the exponent $2/3$ in one dimension is optimal under summability of the connected correlations of the *perturbing terms*. In fact those correlations can vanish identically at distinct sites. For every $0\le\alpha<1$ the analogous bound for an envelope $C(1+r)^{-\alpha}$ is also sharp, with exponent $1/(2-\alpha/2)$. These are uniform-in-volume statements about the first local deviation. Sharpness uses a volume depending on the perturbation strength.

I use the one-wall walk, defect and resolvent estimate of [the earlier proof, Sections 2–3](https://github.com/DTitovAI/physics-commons-research/blob/47a2429f2e10a718535099d2376d6531ce5d6580/pc-3627/proof.md). Its unweighted field has macroscopic variance. The change here is a coherent sign register with a local record. It permits a large conditional susceptibility despite exact pairwise decorrelation. Nothing in this result asserts clustering of **all** operators of the initial state.

## Setting

Take $L=4M$, $N=L-2$, $c=L/2$ and put the physical origin at site $c$. Use three qubits per site, called wall, sign and record. Projectors $P_j^b$ and flips $X_j$ act on the wall. Let $Z'_j$ be the diagonal sign with eigenvalues $\xi_j=\pm1$ and let $Q$ test whether the record at the origin is $+1$. Other record bits can start fixed. Define
$$
 H_0=\sum_{j=1}^N P_{j-1}^1 X_j P_{j+1}^0 + P_{c-1}^1P_c^0+K,\qquad
 v_j=P_j^1 Z'_j,\qquad O=QP_{c-1}^1P_c^1 ,
$$
with $P_0^1=P_{N+1}^0=1$. The quench adds $\lambda\sum_j v_j$. The embedding $K$ is traceless, local with uniformly bounded interaction norm and annihilates every string $|n\rangle=|1^{n-1}0^{L-1-n}\rangle$, $1\le n<L$, with arbitrary registers. One may take
$$
 K=\sum_{j=1}^{N-3}P_{j+1}^0 P_{j+2}^1\sum_{a=1}^{63}b_{ja}T^a_j T^a_{j+3}
$$
with all coefficients nonzero and uniformly bounded and $T^a$ the nonidentity Pauli products of one three-qubit site. This avoids strictly local integrals in the full chain. For a conserved operator in a short interval with rightmost site $j$, the independent coefficients at $j+3$ force commutation with every $T_j^a$ because the intervening projector outside the interval is nonzero. Peel from the left if near the right end. This argument concerns compact support only.

In the band, $H_0$ is the path adjacency $A$ on $L-1$ vertices plus the defect $|c\rangle\langle c|$. Indeed a flip moves the wall by one. The vector
$\phi_n=\sqrt{2/L}\sin(\pi n/2)$ is a zero eigenvector. Use $\phi$ times the **pure** register vector with amplitudes $\sqrt{\Pr(\xi,B)}$ in the sign and origin-record basis. Here are two choices of law.

1. Independent unbiased signs, with $B$ the sign of $S=\sum_j\xi_j$, breaking ties with a fair bit. Set $s=1/2$.
2. For the chosen $\alpha<1$, draw $B=\pm1$ fairly and take independent signs conditionally on $B$ with means $B L^{-\alpha/2}$. Set $s=1-\alpha/2$.

Both register vectors have polynomial Schmidt rank across every cut. In the first case group the configurations on the side without the record by their sign sum. In the second case condition on the bit. The wall has rank at most two. The energy is zero and $\langle O\rangle=1/4$. For either Hamiltonian the tracial mean energy is $1/4$, the tracial variance is $O(L)$ by locality, and $O$ has tracial mean $1/8$. Thus in the full window $|E|\le L^{2/3}$ the equilibrium value tends to $1/8$. This is a low-entanglement eigenstate at bulk energy density distinguished by a fixed local probe.

In both cases $\langle v_j\rangle=0$. For $i\ne j$ the connected correlation is $\langle P_i^1 P_j^1\rangle_\phi$ times zero in case 1 or $L^{-\alpha}$ in case 2. Every interval of length $R$ therefore has field variance $O(R^{2s})$. By #346 the first local deviation by any fixed tolerance requires time $\Omega(|\lambda|^{-1/(1+s)})$. Directly, integrate the expectation of the commutator with the field in the unperturbed eigenstate, using the perturbed Heisenberg observable at each elapsed time $u$. Inside a cone of radius $v u+O(1)$ Cauchy–Schwarz costs twice the field standard deviation times $\|O\|$. Outside, the usual finite-range Lieb–Robinson tail sums to a constant for large enough $v$. This yields $C|\lambda|t(1+t)^s$.

## Matching upper estimate

All quantities entering the experiment are block diagonal in the registers within the band. Hence averaging over the classical law in the calculation is exact. Write
$$
 D_{nn}=(n-c)/L,\quad W_{nn}=L^{-s}\sum_{j<n}\xi_j,\quad
 H_*=L(A+|c\rangle\langle c|),\quad F_{nn}=1_{\{n>c\}} .
$$
At scaled time $\tau=t/L$ the wall generator is $H_*+\eta W$ with $\eta=\lambda L^{1+s}$. Let $J(\eta)$ be the change in the expectation of $O$ averaged over $\tau\ge0$ with density $4e^{-4\tau}$. For a test $D$ and probe $F$, the averaged directional derivative is
$$
 \mathcal D(D)=2\operatorname{Re}\langle\phi|F(4i-H_*)^{-1}D|\phi\rangle>1/128 .
$$
This is exactly the resolvent inequality in #346. To recall the bound, put $a=\operatorname{arsinh}(2/L)$, $r=\tanh(ca)/(2\cosh a)$, $b=\sqrt{2/L}/(2L\cosh a\cosh(ca))$. The rank-one defect identity there gives $4Lb^2 S_0 S_1/(1+r^2)$, where $S_0$ sums $\cosh(na)$ over odd $n<c$, and $S_1$ sums it with weights $(c-n)/L$. Use $S_0\ge L/4$, $S_1\ge L/16$, $\cosh^2 a\le5/4$, $\cosh^2(ca)<5/2$ and $r^2\le1/4$.

The derivative annihilates constants. Exchangeability and symmetry give
$$
 J'(0)=\mathcal D(\mathbb E[1_{\{B=+1\}} W])
 =\tfrac12 L^{1-s}\mathbb E[B\xi_1]\mathcal D(D).
$$
In case 2 the prefactor is $1/2$. In case 1, $\mathbb E[B\xi_1]=\mathbb E|S|/N\ge1/\sqrt{3N}$ by interpolation of the first and fourth moments using $\mathbb ES^2=N$, $\mathbb ES^4\le3N^2$. Hence $J'(0)>1/512$ in both cases.

In case 1 the squared maximal partial sum has expectation at most $4N$ by the martingale maximal inequality. In case 2, center conditionally and use the same inequality, then add back the deterministic conditional drift of size at most $L^s$. Thus $\mathbb E\|W\|^2\le10$ throughout. Two commutators in the Duhamel remainder cost at most $4\|W\|^2$ per unit simplex volume. Since the mean of $\tau^2$ is $1/8$,
$$
 |J(\eta)-\eta J'(0)|\le (10/4)\eta^2 .
$$
Choose the largest multiple of four at most $(1/(4096|\lambda|))^{1/(1+s)}$. For all sufficiently small nonzero $|\lambda|$ we have $1/8192\le|\eta|\le1/4096$. Therefore
$$
 |J(\eta)|\ge (1/512-2.5/4096)/8192>10^{-7}+e^{-20}.
$$
The tail past scaled time five contributes at most $e^{-20}$. Thus $t_{10^{-7}}\le 5L$, as required.

## Scope and checks

This shows sharpness for a perturbation-specific variance criterion even for a pure state. The record can correlate with a distant sign, and wall observables have long-range order. An assumption about all local observables could exclude the construction. The band is embedded in a freely adjustable complement. Absence of compact conserved operators is insufficient to prove chaotic bulk dynamics. If nonintegrability requires an independent bulk thermalization theorem, the example is conditional on such a complement, as in #346. It makes no assertion about a restricted spectrum-generating algebra or the lifetime at fixed coupling in the thermodynamic limit. See [the perturbation problem](https://arxiv.org/abs/2206.11528) and [bounds with further algebraic structure](https://arxiv.org/abs/2602.21962).

Run `python -I -B check.py` with NumPy for direct register and susceptibility tests.
