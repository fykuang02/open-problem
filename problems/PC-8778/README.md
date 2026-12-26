# PC-8778 · Two different finite-size powers in a twisted interacting fermion ring

For the [near-integrable window question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008778/) I obtain two **diagnostic** asymptotics with constants. They distinguish extensive fidelity loss in perturbation theory from resonances on directly coupled edges. I do not identify either with the actual Wigner–Dyson or ETH threshold.

Use spinless fermions with periodic momenta $k_j=2\pi j/L$, one-particle dispersion $-2\cos(k_j+\phi/L)$, fixed total twist $\phi=\pi/4$ and perturbation $\epsilon V$ with $V=\sum_x n_x n_{x+2}$. The twist removes free degeneracies on the odd primes used below. The distance-two interaction is a local integrability-breaking diagnostic of the kind studied in [Santos and Rigol](https://arxiv.org/abs/0910.2985). See also the [Fock-space picture](https://arxiv.org/abs/2112.14762), the [fidelity-susceptibility diagnostic](https://arxiv.org/abs/2012.07849) and [weak integrability breaking](https://arxiv.org/abs/2302.12804). The results below use the correlated free dispersion and the antisymmetrized matrix elements without an independent-gap approximation or any assumption about eventual chaos.

## Statements

Take $L$ to infinity through odd primes, $N/L\to\nu\in(0,1)$, and any fixed total momentum sector (the residue may depend on $L$). Draw a free eigenstate $a$ uniformly there, optionally conditioning on $|E_a|<\eta L$ for any fixed $\eta>0$. Write $p_\nu=\nu^2(1-\nu)^2$. Then in probability
$$
 \frac{\chi_a}{L^3}\to \frac{p_\nu}{12},\qquad
 \chi_a=\sum_{b\ne a}\frac{|V_{ba}|^2}{(E_b-E_a)^2},\qquad
 L\epsilon_{\rm edge}\to\frac{3\sqrt3\,\pi^2}{16}.
$$
Here $\epsilon_{\rm edge}$ is the first positive $\epsilon$ at which a nonzero off-diagonal edge satisfies
$$
 \epsilon |V_{ba}|\ge
 |E_b-E_a+\epsilon(V_{bb}-V_{aa})|.
$$
Thus the scale $\chi_a^{-1/2}$ is asymptotic to $\sqrt{12/p_\nu}\,L^{-3/2}$, and the first individual resonance occurs parametrically later. $\chi_a$ is the actual Taylor coefficient of $1-|\langle a|a(\epsilon)\rangle|^2$ at order two. No uniform remainder at the inferred fidelity scale is assumed.

## Pair coordinates

For $\zeta=e^{2\pi i/L}$, an energy tie implies $e^{2i\phi/L}A+\bar A=0$ where $A$ is the difference of the two sums of occupied powers of $\zeta$. But $e^{2i\phi/L}$ is a primitive $4L$-th root and the cyclotomic degree is $2(L-1)$, so $A=0$. The prime cyclotomic polynomial and equal filling force the lists to coincide.

For each total pair residue $P=0,\ldots,L-1$, write the two momenta modulo $2\pi$ as $\pi P/L\pm x$ with $0<x<\pi$. The unordered pairs form a matching omitting one mode. Their relative angles comprise the grid $x=\pi j/L$ with $0<j<L$ and $j=P\bmod 2$. Put $c_P=\cos((\pi P+\phi)/L)$. For a move from an occupied pair $x$ to an empty pair $y$ at the same $P$,
$$
 |\Delta E|=4|c_P|\,|\cos x-\cos y|,\quad
 |V_{ba}|=\frac4L|\sin(2x)\sin(2y)|.
$$
Indeed the antisymmetric wave at sites $l,l+2$ is proportional to $2\sin(2x)/L$, and summing its product with the outgoing wave enforces $P$. These are all off-diagonal edges by momentum conservation. Also $V_{aa}=(N^2-|R|^2)/L$ with $R=\sum_{j\in a} e^{2ik_j}$.

Set $z=P-(L-1)/2$, $h=(y-x)L/(2\pi)\ne0$ and $f(x)=4\sin x\cos^2 x$. For fixed $z,h$,
$$
 \frac{|V_{ba}|}{L|\Delta E|}\ \longrightarrow\
 \frac{f(x)}{2\pi|h|\,|\pi z-\pi/4|}.
 \tag{2}
$$
The convergence is uniform on the available grid including the ends. To see this use $|\cos x-\cos y|=2\sin((x+y)/2)|\sin((x-y)/2)|$ and $\sin x\sin y\le\sin^2((x+y)/2)$. These give uniform smallness near the ends for fixed indices and the global majorant $C/[(1+|z|)|h|]$, since $L|c_P|\ge c(1+|z|)$. The bound is square summable in the two offsets.

## Typical configurations in a fixed sector

For fixed $z,h$ weight each allowed move by a bounded continuous function of $x$ or an interval indicator. Its four-mode occupation probability on the full fixed-number slice is $(N)_2(L-N)_2/(L)_4$, with falling factorials. A transposition of occupations affects only a bounded number of terms because the pairs form a matching and the shift $h$ is fixed. Exposure of the uniform sampling permutation gives bounded martingale differences by coupling completions via a single swap. Azuma therefore gives exponentially small tails for fixed deviations of the sum divided by $L$. Conditioning on a momentum residue multiplies the failure probability by at most $L$ since adding one to all mode labels permutes the sectors transitively. The same argument makes $|R|/L$ and $|E_a|/L$ tend to zero, so the extra bulk conditioning is harmless.

For each offset the limiting normalized weighted sum is therefore $p_\nu\int_0^\pi(\cdot)\,dx/(2\pi)$. Each edge from $a$ is counted once. Using the majorant to pass from finite offset boxes to the entire sum gives
$$
 \lim\frac{\chi_a}{L^3}
 =\frac{p_\nu}{(2\pi)^3}
 \underbrace{\int_0^\pi f(x)^2\,dx}_{\pi}
 \underbrace{\sum_{h\ne0} h^{-2}}_{\pi^2/3}
 \underbrace{\sum_{z\in\mathbb Z}(\pi z-\pi/4)^{-2}}_{2}.
$$
The last sum follows by differentiating the cotangent partial fraction. For the maximum in (2), the best indices have $z=0$, $|h|=1$ and $\max f=8/(3\sqrt3)$. Any fixed open neighbourhood of a maximizer contains allowed moves with probability tending to one. The uniform bounds dispose of all remote offsets. This gives the inverse of the stated edge constant.

Finally a move changes $R$ by $2e^{2\pi iP/L}(\cos(2y)-\cos(2x))$, of magnitude at most $8|\cos y-\cos x|$. Thus uniformly over the edges,
$$
 \frac{|V_{bb}-V_{aa}|}{|\Delta E|}\le C(|R|+1).
$$
The correction at $\epsilon=O(1/L)$ is $o(1)$ in probability. Alternatively take the maximum of $(|V_{ba}|-\operatorname{sgn}(\Delta E)(V_{bb}-V_{aa}))/|\Delta E|$ and invert its positive part. This includes shifts even for pairs with exceptionally small denominators.

## A more resolved diagnostic

At $\epsilon=u/L$ with fixed $u>0$ the number of directly resonant edges divided by $L$ converges in probability to
$$
 \frac{p_\nu}{2\pi}\sum_{z\in\mathbb Z,\, h\ne0}
 \operatorname{Leb}\{x\in(0,\pi):u f(x)>2\pi |h|\,|\pi z-\pi/4|\}.
$$
Only finitely many terms survive. This follows by the same concentration estimate because the level sets at the thresholds have zero measure. Higher-order paths could cause a different spectral crossover.

Run `python -B -I -X utf8 check.py` to check the identities against real-space two-fermion determinants and compare the full, occupation-independent sums with their asymptotic constants. See [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
