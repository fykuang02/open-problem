# A sharp leakage bound for a coherence control in a matched fusion test

**PC-14154, partial result.** For the crossed and reference arms in two short dot chains, a balanced parity histogram can be produced by an incoherent mixture. I give an additional parity experiment and the exact worst-case contrast compatible with any specified logical coherence and leakage. The bound allows an unknown common recovery and a binary detector, and arbitrary coherent excitations outside the two intended states. It is sharp even imposing a balanced physical parity histogram. This is a verification theorem for a proposed control, with no new experimental data.

## 1. Six settings

Fix total even parity. The two logical states $e=|ee\rangle$ and $o=|oo\rangle$ refer to specified low states of the two separated chains. Write $P=(-1)^{N_L}$ for the physical parity of the left chain. Its eigenspaces can both have high dimension. $e,o$ have signs $+,-$. In the ideal Majorana description the uncrossed and crossed pair signs are anticommuting Pauli operators. An eigenstate of one has zero expectation of the other since conjugation flips that other sign. Hence measuring the uncrossed sign after preparing its positive eigenstate gives odd probability zero, and after preparing the crossed eigenstate gives $1/2$.

Use the same initial reset, final isolated-chain point and terminal detector for two arms. In F prepare the crossed pairing and release it to the final point. In R prepare the original definite chain parities and return to that point. Keep the two direct odd histograms. For **each** arm run two further randomized branches before measuring.

* Insert a sham of the same duration, then a fixed recovery and terminal parity readout.
* Insert the physical parity operation $P$, then exactly the same recovery and readout.

One intended recovery is the inverse of the crossed basis preparation, arranged to return the ideal F state to $e$. Its orthogonal partner then maps to $o$. The ideal F contrast is one and the R contrast is zero. Use a separate control randomization after preparation. No direct measurement precedes recovery in these shots. The two direct histograms are still required for the fusion comparison. This adds a control against incoherent alternatives.

A concrete ideal toggle in spinless dots is a common energy pulse on the left segment, of time integral $\pi$ in $\hbar=1$ units. In the absence of noncommuting terms this implements $\exp(-i\pi N_L)=P$. Pairing terms need not commute with $N_L$. They must be suppressed, accounted for or bounded. For example take a common sham Hamiltonian commuting with $N_L$, so its evolution factors into the recovery in both branches. If the extra Hamiltonians in the respective branches have integrated operator norms at most $\epsilon_0,\epsilon_1$, Duhamel's formula bounds each state-vector error by that amount, also on a purification. The binary probability errors are then at most these amounts by trace distance. This is a sufficient calibration assumption, not a claim that an actual device achieves it.

## 2. The bound

Let $\rho$ be the state just before the branch choice in F, and let $0\le M\le I$ represent the common recovery and detector pulled back to that point. The idealized toggle contrast and the logical parameters are
$$
 d=|\operatorname{Tr} M(\rho-P\rho P)|,\quad
 a=\rho_{ee}+\rho_{oo}=1-\ell,\quad C=|\rho_{eo}|.
$$
Here $\ell$ counts **all** population outside the specified pair. The following inequality is optimal over states and effects for each $0\le a\le1,\ 0\le C\le a/2$ in a space allowing one additional state of each parity:
$$
 d\ \le\ \sqrt{1-\left(\sqrt{a^2-4C^2}-\ell\right)_+^2}. \tag{1}
$$
In particular if $\ell\le L$ independently and $d\ge d_0$ after all corrections, the best-phase pure-state fidelity satisfies
$$
 \max_\phi\langle \psi_\phi|\rho|\psi_\phi\rangle
 \ \ge\ \frac{1-L}2+
 \frac12\sqrt{\left[(1-L)^2-(L+\sqrt{1-d_0^2})^2\right]_+},
 \quad \psi_\phi=(e+e^{i\phi}o)/\sqrt2. \tag{2}
$$
This is simply $a/2+C$ with (1) inverted and the worst permitted leakage used. It is an unconditional overlap without normalization on successful shots. The phase is not identified. With $L=0.01$ and corrected $d_0=0.98$, for example, the floor exceeds $0.9788$. For $L<1/2$, any corrected contrast above $2\sqrt{L(1-L)}$ rules out $C=0$ even if leakage itself carries parity coherence. Without a leakage bound the contrast still witnesses *some* physical parity coherence whenever positive.

## 3. Proof with arbitrary leakage dimension

Write the off-diagonal parity block of $\rho$ as $K$. Optimizing over effects gives $2\|K\|_1$, since $\rho-P\rho P$ has off-diagonal blocks $2K,2K^\dagger$ and eigenvalues given by the signed doubled singular values. In particular $d$ is at most the expectation of a parity-odd Hermitian unitary $W$, obtained from a unitary polar extension of $K$ between the parity sectors. One can append zero-population states to equalize dimensions. This proof works for any finite-dimensional dot space. With trace-class states the same bound follows by finite parity-preserving truncations containing $e,o$, with trace-norm convergence after renormalization.

Change a phase of $o$ so the compression of $W$ to the logical pair is $qX$, $0\le q\le1$, where $X$ swaps $e,o$. Write $r=\sqrt{1-q^2}$. For $r>0$ the two normalized components of $We,Wo$ outside the pair give orthonormal leakage vectors $f,g$ of parity $-,+$. Unitarity then makes this four-space invariant, with
$$
 W=\begin{pmatrix}qX&rI\\rI&-qX\end{pmatrix}
$$
in the order $e,o,f,g$. For $r=0$ append an unused pair with that action if necessary, treating all actual leakage as residual. Let $a_\pm$ be the populations on $(e\pm o)/\sqrt2$, and $b_\pm$ those on $(f\pm g)/\sqrt2$. Set $b=b_++b_-\le\ell$. Positivity bounds the connecting matrix elements by geometric means of the corresponding populations. Thus
$$
 d\le q(a_+-a_- -b_++b_-)
 +2r(\sqrt{a_+b_+}+\sqrt{a_-b_-})+\ell-b.
$$
Choose angles $u,v\in[0,\pi]$ by $a_\pm=a(1\pm\cos u)/2$ and $b_\pm=b(1\pm\cos v)/2$, with arbitrary angles for zero mass. By Cauchy–Schwarz in $(q,r)$ the first two terms are bounded by
$$
 \sqrt{(a\cos u-b\cos v)^2+4ab\cos^2((u-v)/2)}
 =\sqrt{(a+b)^2-(a\sin u-b\sin v)^2}.
$$
Now $|a\cos u|\le2C$. Put $T=\sqrt{a^2-4C^2}$. Since $a\sin u\ge T$ and $b\sin v\le b$,
$$
 d\le\sqrt{(a+b)^2-(T-b)_+^2}+\ell-b .
$$
This increases weakly with $b$. Below $T$ its derivative is $(a+T)/\sqrt{a^2-T^2+2b(a+T)}-1\ge0$ wherever defined. Above $T$ the expression is constant. Substituting $b=\ell$ proves (1).

## 4. Sharpness, including a balanced histogram

Take $b=\ell$ and $a\cos u=2C$ with $u\in[0,\pi/2]$. Choose $v\in[\pi/2,\pi]$ so $b\sin v=\min(T,b)$. Denote the two logical sign combinations above by $e_\pm$ and the corresponding leakage combinations by $f_\pm$. Use the positive trace-one state
$$
 \rho=\sum_{\sigma=\pm}|w_\sigma\rangle\langle w_\sigma|,\qquad
 w_\sigma=\sqrt{a_\sigma}e_\sigma+\sqrt{b_\sigma}f_\sigma .
$$
Its logical off-diagonal magnitude is $C$ and each physical parity has probability $1/2$. Choose $(q,r)$ parallel to the nonnegative vector $(a\cos u-b\cos v,2\sqrt{ab}\cos((u-v)/2))$ and of norm one, arbitrarily if the vector vanishes. Set $M=(I+W)/2$. Since $PWP=-W$, the contrast equals $|\operatorname{Tr}W\rho|$ and saturates (1). Zero-mass angle choices are harmless. Hence a balanced direct F histogram cannot strengthen this worst-case curve by itself. This construction establishes optimality under the stated unknown-effect model, without asserting experimental control of every such $W$.

## 5. Error accounting and relation to other tests

For $N$ independent shots per setting, all six binary probabilities lie within $h=\sqrt{\log(12/\alpha)/(2N)}$ of their empirical means with probability at least $1-\alpha$. If the two recovery branches' systematic deviations from a common $(\rho,M)$ and the specified toggle are bounded in probability by $s_0,s_1$, take
$$
 d_0=(|\hat p_{F,0}-\hat p_{F,1}|-2h-s_0-s_1)_+.
$$
An independent leakage confidence bound must be included in the failure budget. A possible input to such a bound is a measurement resolving the joint low-energy projector. A parity histogram alone does not give it. If direct parity readout has independent calibration error $\epsilon_P$, report direct F and R intervals of radius $h+\epsilon_P$ and compare with $1/2$ and zero. A nonzero R contrast beyond errors flags a possible control failure. A null R result cannot by itself bound F-dependent errors. In particular correlated detector memory, branch-dependent recovery and unaccounted parity poisoning invalidate an inference on the reduced dot state.

[Liu et al.](https://arxiv.org/abs/2212.01653) provide the basic dot fusion protocol. [#3789](https://github.com/OpenRSI-Foundation/physics-commons/issues/3789) gives [matched pulse predictions](https://github.com/hmyuuu/OP/tree/1e464c01a90fd61f06d74ccd30e8e8d5e2bb01c1/problems/PC-014154-majorana-fusion-four-dots) including fidelity under a Hamiltonian error model. [Zatelli et al.](https://arxiv.org/abs/2607.09511) report parity oscillations. The principle of comparing a state with its dephased counterpart and limitations in an open system are discussed in [Subtleties of witnessing quantum coherence in non-isolated systems](https://arxiv.org/abs/1807.10184). Here the equal mixture of toggle and sham is precisely parity dephasing. The new quantitative step is the optimal logical-pair bound with arbitrary leakage, from one common binary recovery. Neither these data nor ideal fusion probabilities alone establish topological protection or exclude an ordinary coherent two-level mechanism.

Run `python -I -B -X utf8 check.py` with NumPy. It checks the saturating construction on 625 parameter pairs including boundaries and compares the best unrestricted contrast on 750 additional synthetic states with (1) and its inverse.
