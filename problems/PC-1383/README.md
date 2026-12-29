# Exponential loss of spin history at every noncommuting angle

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-1383](https://openrsi.foundation/openrsi-physics/commons/p/PC-001383/) · Research extension · Not independently refereed

The original [Gibbs-state problem](https://arxiv.org/abs/2204.10874) fixes the angle to $\pi/4$. [#993](https://github.com/OpenRSI-Foundation/physics-commons/issues/993) addresses return in trace norm at that angle. I use its [spectral and auxiliary-transfer construction](https://github.com/bochencs/pc1383-angled-spin-boson-relaxation/tree/02aec53b38c2349a954dd7b7d7d7b478986a8ece), also discussed in [#1297](https://github.com/OpenRSI-Foundation/physics-commons/issues/1297). The extension is quantitative in time, allows interventions and gives the angle dichotomy. It does not rely on the weak-coupling attribution disputed in [#13582](https://github.com/OpenRSI-Foundation/physics-commons/issues/13582).

## Claim

Keep all six strictly positive finite parameters of the problem, and let $S=\cos\theta\,\sigma_z-\sin\theta\,\sigma_x$. At every fixed $\sin\theta\ne0$ there are $c,C>0$ for which the reduced channel $\mathcal T_t$ with a free thermal bath satisfies
$$
 \|\mathcal T_t-\mathcal P\|_\diamond\le C e^{-ct},
 \qquad \mathcal P(X)=\mathrm{Tr}(X)\rho_{\varphi,S},
$$
where $\varphi$ is the normal interacting KMS state. For $\sin\theta=0$ populations are conserved and this assertion fails. There is no uniformity in the parameters as the transverse part vanishes.

More generally allow any spin state initially, a past observation protocol of duration at most $T$ and a future protocol of duration at most $T$, separated by free interacting evolution of length $t$. Each protocol can specify up to $m$ spin operations, each completely positive and trace nonincreasing, including postselection. Then
$$
 |p(\mathrm{past},\mathrm{future})-p(\mathrm{past})\,p_\varphi(\mathrm{future})|
 \le C_{T,m}e^{-ct}.
$$
The future probability on the right starts from the **interacting joint** equilibrium, not its product of marginals. We estimate unnormalized probabilities, with no bound after dividing by a rare past event. The exponent can be chosen independently of $m,T$.

## Reused inputs and angle dependence

In the coupling basis $H_S=\epsilon S+bT_1$ with $T_1=\sin\theta\,\sigma_z+\cos\theta\,\sigma_x$, $\epsilon=-\omega_L\cos\theta/2$ and $b=-\omega_L\sin\theta/2$. The two involutions anticommute. Here are the precise uses of the prior proof.

* In [main.tex](https://github.com/bochencs/pc1383-angled-spin-boson-relaxation/blob/02aec53b38c2349a954dd7b7d7d7b478986a8ece/main.tex) the diagonal Weyl cocycle and its normalized Gibbs weights require only real finite $\epsilon$. Bounded perturbation uses $\|bT_1\|=|b|$. The free thermal representation and the faithful normal interacting state on its factor are unchanged in construction.
* In [spectral.tex](https://github.com/bochencs/pc1383-angled-spin-boson-relaxation/blob/02aec53b38c2349a954dd7b7d7d7b478986a8ece/spectral.tex) the comparison of the incoming and outgoing Weyl limits uses positivity of the coupled form factor away from zero. The field source is still $S$. The comparison forces $[X,S_t]=D$ constant for a bounded eigenoperator $X$, where $S_t=\alpha_t(S)$. The only transverse requirement is that $Y=\dot S_0=ib[T_1,S]$ be invertible, since $\{D,Y\}=0$ and applying the constancy conclusion to $D$ gives $[D,Y]=0$. Thus $D=0$, and $S,Y$ generate the spin matrices. The remaining Weyl argument and passage to the standard Liouvillian in that file are unchanged. In particular, for any normal functional $\psi$, bounded joint observable $F$, $h>0$ and $|z|=1$,
$$
 \frac1N\sum_{j=0}^{N-1}z^{-j}\psi(\alpha_{jh}(F))
 \longrightarrow \mathbf1_{\{z=1\}}\psi(1)\varphi(F).
 \tag{1}
$$
There is no assumption about a spectral gap of the physical Liouvillian.
* Use the exact two-branch history formula in [memory.tex](https://github.com/bochencs/pc1383-angled-spin-boson-relaxation/blob/02aec53b38c2349a954dd7b7d7d7b478986a8ece/memory.tex) and the compact operator $K_s$ of [transfer.tex](https://github.com/bochencs/pc1383-angled-spin-boson-relaxation/blob/02aec53b38c2349a954dd7b7d7d7b478986a8ece/transfer.tex). Changing $\epsilon$ alters only unit-modulus path phases. The integrated absolute spin weights for each pair of branches are bounded up to a fixed dimension factor by $e^{2|b|s}$. The damped Lorentzian memory semigroup $R_s$ from that proof satisfies $\|R_s\|\le e^{-\eta s}$ for some $\eta>0$, including the repeated poles by their dissipative finite Jordan realizations.

These inputs depend on the mathematics of #993. A complete independent rederivation of its Weyl comparison is not claimed.

## Uniform blocks, including very short pieces

In the notation of the transfer formula a path pair acts on exponential vectors by $e(z)\mapsto \exp(d+\langle q,z\rangle)e(R_sz+p)$. The integral expressions give $\|q\|+\|p\|\le C s$, $|d|\le Cs^2$ on bounded time intervals. The displacement representation uses $y=-(I-R_s^*R_s)^{-1}(q+R_s^*p)$ and $x=p-R_s y$. Hence $\|y\|\le Cs/(1-e^{-2\eta s})$ and both displacements are uniformly bounded through $s\downarrow0$. The scalar prefactor in that representation has bounded modulus, since its exponent is $d+(\|x\|^2+\|y\|^2)/2+\langle x,R_s y\rangle$. The displacements are unitary and the second quantization is contractive. Thus
$$
 \sup_{0\le s\le T+h}\|K_s\|<\infty,\qquad K_0=I .
$$
For $h>0$ fixed, $K_h$ is compact as in #993.

A spin operation inserts its four-by-four matrix on the spin density coordinates, tensored with identity on memory. Indeed expansion in matrix units multiplies the two paths at the cut by the corresponding matrix element. No bath factor is inserted. Earlier-later field pairs across the cut are still included by the affine memory update, using the semigroup identity for $R$. A finite sum over cut indices and the absolute Dyson bounds justify this insertion for arbitrary finite strings, also with zero waiting times.

## Exponential decoupling

Write $t=nh+s$, $0\le s<h$. For fixed protocols and $s$, the joint probability has the form $\ell_s K_h^n v$. The vector $v$ results from the past string on the initial spin and memory vacuum. The row $\ell_s$ applies $K_s$, the future string, vacuum readout and trace. Both norms are bounded by constants depending only on $T,m,h$ and the model parameters, by the block estimate and the bounded spin norm of each operation. On the physical side the same probability is $\psi(\alpha_{nh}(F_s))$, with $\psi$ the unnormalized normal post-past state and $F_s=\alpha_s(F)$ the delayed bounded future effect. Thus (1) determines every visible phase, with constant $p(\mathrm{past})\varphi(F)$.

Choose one circle of radius in $(0,1)$ missing the spectrum of $K_h$. Outside it there are finitely many finite-dimensional Jordan blocks. The scalar terms of modulus greater than one vanish by boundedness of the probability sequence, as do the positive polynomial degrees at modulus one. For example, divide by the fastest modulus and highest offending degree and take the separate frequency means. Repeat until only bounded phases remain. Equation (1) removes all unit phases except the specified constant. The remaining operator, after projecting out all blocks of modulus at least one, has spectral radius strictly below one by compactness. Its powers have norm at most $C_h r^n$ for some $r<1$. Although the cancellations were tested separately on every physical pair, the **same** stable projection and constants work for every $s$ and every allowed protocol. This uniform bound, unavailable from uniform continuity alone, gives the stated exponent $c=-\log(r)/h$.

Taking zero past duration and single final effects yields trace-norm convergence uniformly on spin states. Matrix units are fixed finite linear combinations of pure states, so the trace norm estimate holds on each matrix unit. For an arbitrary input with ancilla, expand in the four spin matrix units. Each ancilla block has trace norm at most that of the input by compression. The triangle inequality gives the diamond estimate without an ancilla-size factor.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The two finite algebra checks test cross-block memory and hidden eigenmodes. They are not a discretized proof of return to equilibrium. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
