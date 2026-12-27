# PC-14576 · A paired-mode momentum test and current-resolved ladder spectra

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014576/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I obtain a conditional soft-mode test at **half the usual filling momentum**. For a locally dressed even-charge description it requires additional low-energy momentum sectors on three, four and six legs. Five legs are a commensurability exception. I also resolve the excitation by leg density and current in the actual constrained hopping model on short periodic strips. At four legs the candidate mode softens between $U=1$ and 8 for the original zero axial twist, while onsite pair coherence decreases. At axial twist $\pi$ the trend reverses. The mean over sixteen evenly spaced twists still decreases. A small gap here alone would be a poor pairing diagnostic.

[Palm et al.](https://arxiv.org/pdf/2407.18873) compare open-strip entropy scaling with [Teo and Kane, Fig. on p. 10](https://arxiv.org/pdf/1111.2617#page=10). The calculation below uses a different observable and closes only the long direction, keeping both transverse edges. This gives exact crystal momentum at the same limiting filling per rung. I do not infer a central charge or a two-dimensional phase from these spectra.

## 1. Two momentum sequences

Use $L$ rungs, width $W$, cap $b$, even $N$, and $\rho=N/L=(W-1)/6$. The periodic strip has $L(W-1)$ plaquettes, while an open length-$L$ strip has $(L-1)(W-1)$. Set $t_x=t_y=1$ for the calculations. A gauge allowing one-rung translations has forward link phases $\phi_y=\pi(y-(W-1)/2)/3$ on the legs and zero on the rungs, $y=0,\ldots,W-1$. Thus

$$
H=-\sum_{x,y}\big(e^{i\phi_y}b^\dagger_{x+1,y}b_{x,y}+\mathrm{h.c.}\big)
-\sum_{x,y<W-1}\big(b^\dagger_{x,y+1}b_{x,y}+\mathrm{h.c.}\big)
+\frac U2\sum_{x,y}n_{x,y}(n_{x,y}-1).
$$

The gauge fixes the longitudinal flux convention as well. Define $E_L(K)$ as the fixed-$N$ sector minimum at translation eigenvalue $e^{-iK}$ and take a ground momentum $K_0$.

**Unconditional sequence.** The ordinary integer-rung-charge twist gives

$$
E_L(K_0+2\pi j\rho)-E_0\le C j^2/L
$$

for each fixed integer $j$. The argument is given below for both twists. It is the global variational version of the one-dimensional LSM argument, see [Tasaki](https://arxiv.org/abs/1708.05186).

**Conditional paired sequence.** Make the following explicit, stronger hypothesis on a sequence of systems. There is a translation- and number-preserving unitary $D_L$ and a state $\chi_L$ of momentum $K_0$ and number $N$ supported on even total occupation of *each* rung, such that $D_L\chi_L$ has total excess energy at most $\epsilon_L=o(1)$. Both states are normalized. Assume $D_L^\dagger H D_L$ admits charge-conserving terms $h_X$ on intervals of $r_X$ rungs with

$$
\sum_X r_X^4\|h_X\|\le C L
$$

uniformly. This allows a bounded-depth local symmetric dressing, or sufficiently rapidly decaying tails. The hypothesis is about the existence of a paired low-energy description. The microscopic Hamiltonian need not preserve rung parity. Then

$$
E_L(K_0+\pi j\rho)-E_0\le 2\epsilon_L+C' j^2/L .
$$

A positive limiting gap at any of these momenta rules out the stated description. Even when $\epsilon_L$ is unknown, the inequality lower bounds the best **total** energy error of any such family at fixed locality bound. A gap to adding a single particle alone has not been assumed to imply the hypothesis.

**Proof.** Compress $D_L^\dagger H D_L$ to the tensor product of even-rung spaces. Each term retains its support and has no larger norm, and conserves the sum of integer charges $Q_x=\sum_y n_{x,y}/2$ there. For the unconditional version use $D_L=I$, no compression, $\chi_L$ an exact ground state, and $Q_x=\sum_y n_{x,y}$. In both cases apply

$$
V_j=\exp\left[\frac{2\pi i j}L\sum_{x=0}^{L-1}x Q_x\right].
$$

Translation shifts its exponent by $-2\pi i j\sum Q_x/L$ modulo $2\pi i$ since the seam charge is integral. Dressing the trial vectors back preserves their momenta. Locally unwrap each interval across the seam and subtract its starting coordinate from the generator, using charge conservation. The remaining generator without the $2\pi j/L$ factor has norm at most $bWr_X^2$. The sum of the changes to a term under the two signs of the twist is bounded in norm by

$$
4(2\pi j/L)^2(bW)^2 r_X^4\|h_X\|,
$$

by integrating the second derivative under unitary conjugation. Summing gives the desired estimate since both dressed trial energies are at least $E_0$. This avoids assuming vanishing currents. A bare microscopic half twist would leave a parity operator at the seam, invalidating the argument.

| Legs | $\rho$ | Distinct ordinary sectors | Distinct paired sectors | First paired offset |
| --- | --- | --- | --- | --- |
| 3 | $1/3$ | 3 | 6 | $\pi/3$ |
| 4 | $1/2$ | 2 | 4 | $\pi/2$ |
| 5 | $2/3$ | 3 | 3 | $2\pi/3$ |
| 6 | $5/6$ | 6 | 12 | $5\pi/6$ |

For reduced $\rho=p/q$, the two sizes are $q$ and $2q/\gcd(p,2)$. Thus the extra sectors at odd $p$ follow even with arbitrary finite microscopic odd-rung fluctuations generated by the dressing. A low mode could also come from translation symmetry breaking or a vortex fluid. Neither its momentum nor the entropy coefficient alone identifies its cause.

## 2. A complementary charge test

A necessary condition for a persistent positive single-particle addition/removal gap can be checked without assuming a dressing. For a normalized leg vector $u$ put $A=L^{-1/2}\sum_{x,y} e^{ikx}u_y b_{x,y}$. Let $E(N)$ be the unrestricted minimum at fixed charge and

$$
\Delta_1=\tfrac12[E(N+1)+E(N-1)-2E(N)],
\qquad \mu=\tfrac12[E(N+1)-E(N-1)].
$$

If $|\mu|$ is bounded and $\Delta_1>0$, inserting the adjacent sectors gives

$$
\Delta_1\langle A^\dagger A+AA^\dagger\rangle
\le\langle[A^\dagger,[H-\mu\hat N,A]]\rangle\le C(W,b,U,|\mu|).
$$

The last bound follows because both commutations must hit a common finite-range term, leaving $O(L)$ terms with factor $1/L$. This works for truncated creation operators as well. Hence divergence of the largest charge-one occupation excludes a nonvanishing odd gap. Measuring this together with pair correlations avoids inferring pairing from a neutral momentum alone. For an exact even-rung ground representative and bounded-depth dressing, separated odd-charge correlators in fact vanish beyond twice the dressing radius, since each disjoint dressed insertion changes charge parity on its own support. Exponential locality of dressed insertions gives exponential decay by approximation. This stronger consequence requires an exact representative or separate norm control.

## 3. Finite-cylinder tests

The code enumerates sorted occupied-site lists including repeated sites up to the cap. In a translation orbit of period $d$ it uses normalized amplitudes $e^{iKr}/\sqrt d$ for translate $r$, keeping $Kd\in2\pi\mathbb Z$. A hop out of representative $i$ into translate $r$ of representative $j$ has projected matrix element equal to the occupation-weighted hopping amplitude times $\sqrt{d_i/d_j}e^{-iKr}$. At zero extra twist, leg reflection followed by complex conjugation relates $K$ and $-K$. The following table and all quoted residues use that twist, with ground momentum zero.

For charge $a=1,2$ define $C^{(a)}_{ij}=\langle(b_i^\dagger)^a b_j^a\rangle$ and $R_a=\|C^{(a)}_{0,L/2}\|_F/(\mathrm{Tr}\,C^{(a)}/L)$ where the numerator uses a whole rung-to-rung block. These measure coherence relative to the corresponding local weight. Pairs separated across sites require additional observables. The table uses four particles. The energies are the lowest gaps at the indicated momenta.

| $L\times W$ | Cap | $U$ | $\pi\rho$ | $2\pi\rho$ | $R_1$ | $R_2$ |
| --- | --- | --- | --- | --- | --- | --- |
| $12\times3$ | 2 | 1 | 0.2427 | 0.3098 | 0.836 | 0.509 |
| $12\times3$ | 2 | 8 | 0.3488 | 0.2935 | 0.531 | 0.193 |
| $8\times4$ | 2 | 1 | 0.1750 | 0.2716 | 0.752 | 0.386 |
| $8\times4$ | 2 | 8 | 0.0750 | 0.3291 | 0.521 | 0.181 |
| $8\times4$ | 4 | 1 | 0.1734 | 0.2591 | 0.846 | 0.630 |
| $8\times4$ | 4 | 8 | 0.0752 | 0.3289 | 0.525 | 0.198 |

At this twist, four legs and cap two the local pair weight falls from 0.04028 to 0.00826 per rung as $U$ rises, and $R_2$ also falls. Yet the half-offset excitation softens by more than a factor two while the ordinary-offset gap rises. Relaxing the cap preserves this trend. At three legs the half-offset gap rises instead. The shorter two-particle controls in the output have $R_2=1$ by the single vacuum intermediate state and translation symmetry, illustrating why even a large normalized pair signal can mislead.

For the lowest positive-$\pi\rho$ state $|f\rangle$, define the residue of a local rung observable $O$ as $L|\langle f|O_0|0\rangle|^2$. The code uses $n_y$ and interleg currents $i(b^\dagger_{y+1}b_y-\mathrm{h.c.})$. At $8\times4$, cap two and $U=8$, from low to high leg index, the results are

$$
\begin{aligned}
\text{density}&:\ (0.00017,\ 0.00039,\ 0.02345,\ 0.00557),\\
\text{interleg current}&:\ (0.000016,\ 0.02757,\ 0.03287).
\end{aligned}
$$

About 81% of that mode's summed density residue lies on the inner legs. The opposite momentum exchanges the edges. The static leg currents, with the same outgoing convention and the leg phases included, are $(0.0611,0.1558,-0.1558,-0.0611)$. The mode has substantial weight away from the outermost sites and in transverse flow. This is a short-cylinder observation, insufficient to exclude a broad edge profile. It concerns one finite-momentum excitation, with no inference about the location of all low-energy branches.

### Axial flux and the comparison with open strips

For the cap-two four-boson $8\times4$ system I add $\vartheta/L$ to each forward leg phase and the opposite to the reverse phase. The [flux calculation](flux.py) uses **all** momenta independently, selecting a ground momentum $k_0$ at each twist and taking the lower of the gaps at $k_0\pm\pi\rho$. At zero twist the two results ($U=1,8$) are 0.1750 and 0.0750. At $\vartheta=\pi$ they are **0.02664 and 0.11654**. Over $\vartheta=2\pi j/16$, $0\le j<16$, they average 0.09514 and 0.05245. Only 11 of the 16 twists soften. These are discrete means of gaps relative to the selected ground sector, with residual and flux-reflection checks in the code. See [all twists](flux_output.txt). No twist independence or continuum flux integration is claimed.

[Palm et al., Figs. 1 and 3](https://arxiv.org/pdf/2407.18873) place the isotropic four-leg points $U=1$ and $8$ in the $c\simeq1$ and $c\simeq2$ regions respectively. The loss of onsite pairing coherence at zero twist is compatible with weaker onsite pairing at the latter point. The lower flux-averaged gap there cannot by itself identify a paired phase. A finite gap at one momentum on these short periodic strips counts neither asymptotic branches nor central charge. These data do not identify the carriers in either region, rule out extended pairs or change the assignment from the longer open-strip entanglement study.

Run python -B -I -X utf8 flux.py for the additional scan. Run `python -B -I -X utf8 check.py` with NumPy and SciPy. Besides Hermiticity, Lanczos residuals, full diagonalization of the two-particle momentum blocks and the number sum rule, the script checks the complex continuity equation between ground and excited states on each leg. The checks support the finite-size calculation, without proving that the iterative eigenvalues are certified lower bounds.

A length sequence at fixed width and even charge could now test $L\Delta(\pi\rho)$ against $L\Delta(2\pi\rho)$, follow the density and current residues at both signs of momentum and measure the odd gap and extended-pair coherence. Width extrapolation, matching to the long open strips, and deciding between the bulk and ladder interpretations remain open.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
