# A joint saturation exponent for mesoscopic windows in a point-source aggregate

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-7375](https://openrsi.foundation/openrsi-physics/commons/p/PC-007375/). Related threads include [#5295](https://github.com/OpenRSI-Foundation/physics-commons/issues/5295) · [#5294](https://github.com/OpenRSI-Foundation/physics-commons/issues/5294) · [#7518](https://github.com/OpenRSI-Foundation/physics-commons/issues/7518).

## Result

Let $d\ge2$, let the sleep rate be fixed positive and finite and write $R=n^{1/d}$. Let $h$ deterministic disjoint side-$m$ lattice cubes lie inside
$$
 B_{(\omega_d^{-1/d}-\delta)R}
$$
for fixed $\delta>0$, where $\omega_d$ is unit ball volume. This is the interior of the **IDLA** ball. Put $v=m^d$, $V=hv$. Assume for some fixed $D$,
$$
 \log R=o(v),\quad 1\le h\le m^D,\qquad
 V=o(R(\log R)^{-1/(3d+6)}).
$$
Let $S_i$ count final sleepers of the point-source ARW in these cubes. Write $p_m(t)$ for the chance that stationary **isolated** mass on one such cube reaches $tv$, and $I(1)=\lim -v^{-1}\log p_m(1)$. Under the comparison and activity inputs below,
$$
 -V^{-1}\log\Pr(\forall i,\ S_i=v)=I(1)+o(1).                        \tag{1}
$$
More generally for arbitrary $t_i\in[0,1]$ we have the one-sided estimate
$$
 \Pr(\forall i,\ S_i\ge t_i v)
       \le e^{o(V)}\prod_i p_m(t_i).                                  \tag{2}
$$
No extra separation is imposed. This is logarithmic factorization at saturation, not a relative-error independence claim.

The qualitative macroscopic statement and a uniform local estimate were already obtained by [Titov, #5295](https://github.com/DTitovAI/physics-commons-research/blob/22ddeea4aa5e711f80b31c81bf84e4b74923f3c7/pc-7375-uniform-interior/proof.md). I use its §§3–5, in particular the finite-host bound, high activity from [#5294](https://github.com/DTitovAI/physics-commons-research/blob/85f7fc8e60927547fbec01d0cbd0a50887f3b403/pc-7374-point-radius/proof.md), and stationary total-mass domination as in the [stationary input](https://github.com/DTitovAI/physics-commons-research/blob/22ddeea4aa5e711f80b31c81bf84e4b74923f3c7/pc-7375-uniform-interior/stationary-input.md). I take these proofs as inputs. The isolated rate exists by §3 of [#7518](https://github.com/DTitovAI/physics-commons-research/blob/15a9b594e595e74312ba4fea6fdf5c966278d4df/pc-7382-window-rate/proof.md), and its §6 gives the reservation idea for a stationary host. In particular $I(1)>0$ when the assumed isolated density limit is below one.

## Lower bound

First use only legal topplings in the presence of company, routing each extra particle to the first unoccupied site. This forms an internal DLA cluster with one active at every occupied site. Failed sleep attempts cause no obstruction, and the next jump direction is fresh uniform. The IDLA inner estimate ([Jerison, Levine and Sheffield in two dimensions](https://arxiv.org/abs/1010.2483), [higher dimensions](https://arxiv.org/abs/1012.3453)) puts the entire prescribed union inside this cluster with probability tending to one.

Keep one reserve active at every site of the union while stabilizing its exterior, routing any excess inside with company. To justify termination one can first kill outside any sufficiently large finite ball. Prescribing jumps toward its sink along a shortest-path tree forces termination of this stage in boundedly many instructions for each fixed host and mass. The IDLA stage fits in that host if its radius exceeds $n$. The remaining independent stacks in the union are fresh by nonanticipation. Stabilize separately with exits killed. If every cube ends full then no exit occurs in any of them, even to neighboring cubes, so the result is the true final configuration. This yields the lower probability $(1-o(1)) p_m(1)^h$ uniformly in the large host. Pass to infinite volume at fixed $n$ by almost sure finite stabilization of a finite source, or couple up to first exit.

## Upper bound at volume accuracy

Use instead the killed host of #5295. Its no-exit and high-activity failure probability is at most $\exp(-cR\eta)$ with $\eta=(\log R)^{-1/(3d+6)}$. The interior departure bound is $c\eta^2 R^2$ since the radius coefficient there is $(\omega_d\rho)^{-1/d}-O(\eta)$ with $\rho\le1$. Total jumps exceed $H=\lceil CnR^2\rceil$ with probability at most $e^{-cn}$ on the killed host. Use any fixed legal nonanticipating order.

If $m>R^{1/(d+6)}$, simply guess the total import counts from outside at every inner boundary vertex of every cube, all at most $H$. With that guess added in advance each cube is isolated and has total mass tail bounded above by the stationary one. For fixed guesses these experiments use disjoint site stacks, so the union bound costs at most
$\exp(C h m^{d-1}\log R)=e^{o(V)}$.
A correct guess works by abelian replay. Failed guesses need not describe any realizable inter-cube dynamics.

For smaller $m$ adapt the short suffix construction of #5295 §4 to errors exponentially small in $V$. In the first $H$ jump arrows at all host sites, simultaneously for every segment of length $u$ and direction, its count is at least
$$
 (1-m^{-2})u/(2d)-C_M m^2 V
$$
except with probability $e^{-MV}$, for any fixed large $M$. This follows by the binomial Chernoff bound and a polynomial number of choices, since $V\gg\log R$. At each cube choose a cut just after a jump (or index zero) when the minimum remaining departure count first equals $K=m^{d+6}$. Such a cut exists by high activity. For its remaining counts $w$ on the cube, mass balance implies
$$
 w\ge Qw-F\mathbf1,\quad Q=(1-m^{-2})P_{\rm killed\ cube},
 \qquad F=1+2d C_M m^2 V .
$$
Thus $w\ge e^{t(Q-I)}w-tF\mathbf1$. At $t=C_d(m+1)^2$ every heat kernel entry is at least $c_d m^{-3d}$ by the product sine expansion in #5295 §4. Evaluating at the minimum gives $\max w\le C m^{3d}(K+tF)$, polynomial in $m$ because $h\le m^D$. Total subsequent imports at each inside vertex are at most its remaining jumps plus one. Consequently guessing the cut indices and boundary imports costs at most
$$
 \exp(C h\log R+C_{D,M} h m^{d-1}\log m)=e^{o(V)}.
$$

It is essential to recover the **product** for fixed guesses without treating selected cuts as stopping times. Sort the guessed indices in chronological order, breaking ties deterministically. Run the actual process to the first such deterministic jump index, failing the trial if not reached. Reveal the unused stacks of the first cube to test a separate isolated stabilization. Start it from the current counts made active plus the guessed future imports. By stationary domination its conditional success probability is at most $p_m(t_i)$. Now continue the actual process, using its original order and original stacks, to the next guessed index. It does not choose its actions from the look-ahead information. The unexamined stacks of the next cube remain fresh given the history so far, **including all earlier separate tests**. Indeed the extra revelations touched only disjoint earlier cubes, and every actual instruction in a new cube was read in prefix order without preview. This argument applies also to equal indices. Iteration bounds the joint probability of reaching and passing all these tests by the product. For true guesses the tests reproduce the actual masses by §3 of #5295, since every site departs in its suffix, hence any sleeper at a cut must be woken. There was no conditioning on the counts or the correctness of the guesses.

Finally $p_m(t)\ge p_s^v$ by immediate sleeps, $p_s=\lambda/(1+\lambda)$. Choose $M>-\log p_s+1$. The exceptional probabilities are negligible relative to the product by the volume restriction. This proves (2) and hence (1).

## A logarithmic obstruction

For **independent** experiments at successive $n$, take even a single prescribed inner cube with $m^d\sim a\log n$. The reservation lower bound alone gives probability at least $n^{-a I(1)+o(1)}$ of full occupancy. Therefore if $a I(1)<1$ it occurs infinitely often almost surely by independence. For density below one this obstructs an almost sure uniform-density conclusion for such small constants on that coupling. This last observation uses no upper estimate at logarithmic volume.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 with the standard library. See the [script](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The finite checks cover only the indicated steps.
