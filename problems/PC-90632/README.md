# A loss-conditioned phase-noise increment bound for bosonic quantum capacity

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90632](https://openrsi.foundation/openrsi-physics/commons/p/PC-090632/). Related threads include [#5031](https://github.com/OpenRSI-Foundation/physics-commons/issues/5031) · [#5333](https://github.com/OpenRSI-Foundation/physics-commons/issues/5333) · [#5851](https://github.com/OpenRSI-Foundation/physics-commons/issues/5851) · [#12521](https://github.com/OpenRSI-Foundation/physics-commons/issues/12521).

Use the channel of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/5031), with transmissivity $\eta$ fixed. Write $Q_E(u)$ for its unassisted quantum capacity when the phase variance is $u$ and the input mean photon budget per use is $E$. All entropies are in bits. Let $f_u$ be the Gaussian of variance $u$ wrapped onto the circle, and $h$ its differential entropy relative to Lebesgue measure. For $0<u<v$ I obtain
$$
 0\le Q_E(u)-Q_E(v)\le \sup_{p:\,\mathbb E_p N\le E} B_{u,v}(p)
 \le h(f_v)-h(f_u). \tag{1}
$$
Here $p$ is a single probability distribution on the nonnegative integers. Sample the photon count $N$ with this law and the lost count $K$ as $\mathrm{Bin}(N,1-\eta)$. For an integer law $w$ let
$$
 H_s(w)=S\left(\left[\sqrt{w_iw_j}\exp(-s(i-j)^2/2)\right]_{ij}\right),
\quad
 B_{u,v}(p)=\sum_k \Pr(K=k)(H_v-H_u)(\mathcal L(N-k\mid K=k)).
$$
Zero-mass terms are omitted. This is a concave functional of $p$. The upper bounds apply to arbitrary block codes under the average energy constraint, without requiring the input to be diagonal or the channel to be degradable.

The loss comparison of [#12521](https://github.com/OpenRSI-Foundation/physics-commons/issues/12521) varies transmissivity. Here the comparison is in the other noise parameter. I use [Damböck, #5851, Theorem 1](https://github.com/JD-AI-Research-Labs/physics-commons-pc90632/blob/51021ee74ae84fbca1ccd140632a631af98ceecd/paper.md) for an application at fixed energy. I have not reverified the computer-assisted Gram certificate. The photon-starved bounds in [#5333](https://github.com/OpenRSI-Foundation/physics-commons/issues/5333) and #5851 have a different purpose. For channel background and pure dephasing see [Leviant et al.](https://arxiv.org/abs/2205.00341), [Mele et al.](https://arxiv.org/abs/2401.15634), [Lami and Wilde](https://arxiv.org/abs/2205.05736) and the [energy-constrained result](https://arxiv.org/abs/2610.13854).

## 1. A conditional entropy that bounds the loss of coherent information

Take a purification with reference $R$ of any admissible $r$-mode input. Pure loss commutes with phase diffusion by covariance. Apply all losses first. Replace the diffusion $u$ by $v$ on one output mode at a time. Each replacement applies an additional independent phase $Z$ of variance $v-u$ to that mode. For the receiver $B$ containing **all** output modes the decrease of coherent information is
$$
 \Delta S(RB)-\Delta S(B)\le\Delta S(RB).
$$
It is nonnegative by postprocessing. The right side is the Holevo information about $Z$ in the randomly rotated joint state. All displayed quantum entropies are finite since a mode of mean $m$ has entropy at most $g(m)=(1+m)\log_2(1+m)-m\log_2 m$, and this bound also controls $S(R)$ by summing over input modes.

At the mode being changed, retain the classical lost number $K$ from the beam splitter. Tracing out the loss port after counting it gives the original joint state, so keeping this independent-of-$Z$ flag can only increase the Holevo information. In each branch also keep a purification of the joint state **before** applying that mode's phase noise. This too only increases the information. Concretely the unrotated pure state in this branch can be written
$$
 \sum_{j\ge0}\sqrt{w_j}|j\rangle|\varphi_j\rangle,
 \qquad w_j=\Pr(N-k=j\mid K=k).
$$
Here the normalized vectors in the second factor need not be orthogonal. The full summands without weights are orthonormal by the first factor. Indeed the pure-loss number distribution given input count $N$ is binomial, regardless of coherences, and operations on all other modes leave this marginal unchanged. The entropy after variance $s$ is precisely $H_s(w)$ by the Gaussian characteristic function. Thus the branch Holevo information is $H_v(w)-H_u(w)$, and averaging bounds this step by $B_{u,v}(p)$ for its input number marginal. The flag entropy is finite by its finite mean, as are the averaged branch entropies by $H_s(w)\le H(w)$.

For concavity let $|d_j(s)\rangle$ be unit vectors of Gram matrix $\exp(-s(i-j)^2/2)$, realized by phase characters in Gaussian $L^2$. $H_s(w)$ is also the entropy of the mixture of these pure states with weights $w$. One can realize $d_j(v)$ as $d_j(u)\otimes d_j(v-u)$. Hence the difference of entropies is conditional entropy in a state affine in $w$, concave by strong subadditivity. Averaging its perspectives over the lost counts preserves concavity since the unnormalized conditional weights are linear in $p$. Jensen over the $r$ marginals yields the first upper bound of (1) after division by $r$ and taking the suprema. The same bound compares each input to itself, so no common optimizer is assumed.

## 2. Energy-independent comparison and controlled finite cutoffs

In a pure branch let $Y$ be an independent wrapped Gaussian of variance $u$. Its random rotation followed by that of $Z$ depends only on $Y+Z$ modulo $2\pi$. Data processing through this classical variable gives
$$
 H_v(w)-H_u(w)\le I(Z;Y+Z)=h(f_v)-h(f_u)=:D .
$$
This proves (1), including for singular input spectra. In particular, at each fixed $E$, the gap $\log_2(2\pi)-h(f_s)-Q_E(s)$ cannot increase with $s$. The first two terms give the unconstrained pure-dephasing capacity of Lami and Wilde.

The first upper bound can also be approached with a finite Fock cutoff. Let $B^{(m)}$ be the supremum with $N\le m$, and $a=E/(m+1)\le1/2$. Then
$$
 B^{(m)}\le\sup B_{u,v}\le B^{(m)}+aD+h_2(a).
$$
Indeed split on $T=1_{N>m}$. In the conditional entropy representation, adjoining $T$ to the conditioning register lowers the entropy by at most $H(T)$, by the classical-register mutual information bound. The tail has mass $\le a$ and contribution per unit mass $\le D$. If the tail is nonempty, the normalized lower part still meets the energy budget, as the removed counts are above $E$. Nonnegativity completes the bound. This controls a converse functional, not the unknown exact capacity.

## 3. Numerical separation with a rational certificate

Set $\eta=21/25$, $e^{-u}=1/4$ and $e^{-v}=4/21$. This last value is below the certified threshold constant in #5851 and $\eta=1/(1+e^{-v})$, so $Q_E(v)=0$. Writing $q=e^{-s}$, the [Jacobi triple product](https://dlmf.nist.gov/20.5) for the Fourier series $2\pi f_s$ gives
$$
 (\log_2(2\pi)-h(f_s))\ln 2
 =\sum_{j\ge1}\ln(1-q^j)
  +2\sum_{m\ge1}\frac{(-1)^{m+1}q^{m(m+1)/2}}{m(1-q^m)}.
$$
Indeed the other product factors occur in conjugate pairs $1+q^{j-1/2}e^{\pm i\theta}$. Expand their logarithms and integrate using the Fourier moment $q^{m^2/2}$. Absolute summability permits interchange. The attached rational bounds give
$$
 0.1015029 < D < 0.101503.
$$
Thus the upper endpoint at $E=1$ in [the example of #12521](https://github.com/yuema137/physics-commons-tasks/blob/305d0083beb741c481228a1dc59b39b0b34d800b/results/pc-090632-capacity-increments/proof.md) falls from $0.154640$ to $0.101503$, retaining its positive lower bound. The entropy-increment estimate can be loose for small energy. It does not locate the weak-dephasing zero-capacity boundary or give a matching achievable rate.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
