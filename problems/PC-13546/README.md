# Thermal coupling learning with an unknown fraction of spoiled registers

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-13546](https://openrsi.foundation/openrsi-physics/commons/p/PC-013546/) · Research extension · Not independently refereed

## Claim and dependencies

In the setting of [Chen, Anshu and Nguyen](https://arxiv.org/abs/2504.02706), take the clean filtered-test result of Denis Titov [#3412](https://github.com/OpenRSI-Foundation/physics-commons/issues/3412), specifically its [resolution and grid lemmas](https://github.com/DTitovAI/physics-commons-research/blob/9f193f39e43d5191cf8f4f8f00d55798d4caf164/pc-13546-thermal-couplings/proof.md) and [bounded shell measurements](https://github.com/DTitovAI/physics-commons-research/blob/9f193f39e43d5191cf8f4f8f00d55798d4caf164/pc-13546-thermal-couplings/measurement.md), as inputs. Here is a robust extension, conditional on those lemmas.

A known list of distinct nonidentity Paulis has weight at most $k$ and overlap degree at most $d$. All coefficients $h_i$ lie in $[-1,1]$ and $\beta>0$ is known. Write $\rho_h$ for the Gibbs state. On $N$ registers allow **any mixture** of states
$$
(\rho_h^{\otimes S^c})\otimes\tau_S,\qquad |S|\le\alpha N.
$$
The set of bad locations is arbitrary, the bad state may be entangled across them, and the mixture is fixed before the learner's private randomization. For $0<\epsilon,\delta<1$, there is a learner **not given $\alpha$** with
$$
\Pr\{\|\widehat h-h\|_\infty>C(\epsilon+\alpha)\}\le\delta,\qquad
N=O(\epsilon^{-2}\log(2n/\delta)).
$$
It uses $O(nN\,\mathrm{polylog}(2n/\epsilon))$ processing in the clean word and circuit model with random access to the supplied registers. Constants depend only on $\beta,k,d$. The linear contamination floor is necessary even with collective measurements. We do not assume independence between measurements of different terms on one register. We do assume separation of the good product and the joint bad state in each mixture component. A source steering future good copies or corrupting outputs selectively after learning the measurement schedule is outside this result.

## Upper bound

We spell out the clean inputs used. At scale $\eta=2^{-j}$, given a vector within $\eta$, the bounded local candidate grid around that vector has a root candidate with maximum test residual at most $\gamma\eta/8$, while any root error at least $\eta/2$ implies residual at least $\gamma\eta$. Choosing by residuals estimated to $\gamma\eta/8$ gives the next accuracy. Each possible root update is clipped within $\eta$ of its old value, regardless of success. There are $O(n)$ test slots including candidates. Each complex test sums shell expectations with clipped individual sample moduli bounded by
$$
b_0=O(1),\qquad b_m=K C_0^m m^{-m/2}\quad(m>0).
$$
Enlarge the constants for rounding. This relies on sampling the ordered-commutator weights, not differencing two full noisy evolutions. The implementation bias can be made arbitrarily small at the indicated polylogarithmic cost. At shell $m$, an exponential in $m+1$ number of colors suffices for disjoint simultaneous measurements. Slots and a coloring can be reserved from the fixed graph balls alone, padding grids by repeated candidates. Hence all register blocks and sizes can be fixed **before** any data are read.

Use $a_m=\gamma\eta 2^{-m}/64$. Omit shells with $b_m\le a_m$, otherwise reserve for each color a block of
$$
s_m=\left\lceil H(b_m/a_m)^2\log(H n 2^{m+1}/p_j)\right\rceil
$$
copies at this stage. Set $J=\lceil\log_2(1/\epsilon)\rceil$, $p_j=\delta 2^{j-J}$, $j=0,\ldots,J-1$. Take $H$ large. Privately permute all $N$ register indices uniformly into all blocks, once. This precludes concentrating all corruptions on one rare distant correction. Random permutation takes linear expected word work by sequential uniform swaps.

Fix a mixture component. Sampling without replacement and the [hypergeometric Hoeffding inequality](https://doi.org/10.1080/01621459.1963.10500830) give, simultaneously for every active block, bad fraction at most
$$
\alpha+a_m/(8 b_m)
$$
except with probability at most $\sum_j p_j/2$, by enlarging $H$ (there are at most the number of slots in nonempty colors at any shell). Then condition on the permutation. Replace the bad outcomes conceptually by fresh clean measurements for each slot. Given earlier stages these augmented samples within a slot are independent clean samples, since no measured good register is ever reused in another block and the current circuit choices are fixed from earlier stages with fresh coins. Disjoint circuits for other slots have no effect on this marginal. Even if past measurements steer the bad registers, clipping bounds the change of each slot average deterministically by
$$
2b_m\alpha+a_m/4.
$$
Hoeffding for the augmented real and imaginary parts with the same union bound gives complex sampling error at most $a_m/2$ outside another event of probability $\sum_j p_j/2$. Require implementation bias at most $a_m/4$. No conditioning on a successful choice of candidates in the current stage is used. Omitted shells cost at most $a_m$ each. Thus every test error is at most
$$
\gamma\eta/32 + 2B\alpha,\qquad B=\sum_{m\ge0} b_m<\infty .
$$

For every stage with $\eta\ge 32 B\alpha/\gamma$ this is below the clean tolerance. Such stages form a prefix. If the first excluded scale is $\eta_*$, the estimate before it is within $\eta_*$, and **all** subsequent movement is bounded by $2\eta_*$. Thus no contamination estimate or data-driven stopping test is needed. If no scale is excluded the final error is at most $\epsilon$. The success bound is uniform over mixture components.

The ceilings are harmless on retained shells. Color counts and per-measurement overhead exponential in $m$ are summable against $4^m b_m^2(1+m)$, even after any fixed additional exponential factor. Summing stages uses $\sum_{\ell\ge1}4^{-\ell}(1+\ell)<\infty$. This proves the advertised costs.

## Lower bound for a deterministic budget

Take $H_\pm=\pm h Z$ on one qubit, $r=\alpha/8$, $\tanh(\beta h)=r/(1-r)$, for positive $\alpha$ small enough that $h\le1$. Independently replace each copy with probability $r$ by the $Z$ eigenstate with eigenvalue $\pm1$ respectively. The two resulting ensembles average to the very same product of maximally mixed states. Now condition each ensemble on at most $\lfloor\alpha N\rfloor$ replacements. Markov's inequality bounds discarded mass by $1/8$ for each sign, uniformly in $N$. Conditioning changes each average by at most that mass in half trace norm, so their distance is at most $1/4$. No measurement can distinguish equal priors with success above $5/8$. Error strictly less than $h\ge\alpha/(8\beta)$ with probability $3/4$ for both signs would distinguish them, proving the floor.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The script verifies the exact single-copy mixing equations and several binomial tails. It does not implement the clean quantum subroutine. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
