# PC-15429 · First passage of the signed connected spin signal

[Physics Commons PC-15429](https://openrsi.foundation/openrsi-physics/commons/p/PC-015429/) · Partial result

There is a short-time branch of the crossing problem. For an initial product state, the connected signal in the question starts at zero and initially becomes negative. If its time mean is small and negative, the **first** crossing is forced by exchange on one bond. Its time can shrink even while the late relaxation time grows. I give a size-uniform expansion, spectral conditions for that scenario, and a separate test for a delay in the autocorrelation.

Use the periodic Hamiltonian $H=\sum_i\mathbf S_i\cdot\mathbf S_{i+1}+\sum_i h_i S_i^z$ with spin one half, even $L\ge6$, $|h_i|\le W$ and $Z_i=2S_i^z$. For a zero-magnetization product word $s$, let $s_i=\pm1$ denote its $Z_i$ eigenvalue and $m_i=\langle Z_i(t)\rangle_s$. Use $\mathbb E$ for averages over fields and words, possibly with energy selection at fixed fields. The observables of [Lezama et al., Eqs. (6) and (7)](https://link.aps.org/accepted/10.1103/PhysRevB.104.085117) in these units are

$$
I(t)=\frac1L\sum_i\mathbb E\,s_i m_i,\qquad
C(t)=B(t)-\frac1L\sum_i\mathbb E\,m_i m_{i+1},\qquad
B(t)=\frac1L\sum_i\mathbb E\langle Z_i(t)Z_{i+1}(t)\rangle_s .
$$

Bars denote infinite Cesàro means. At finite size bounded convergence permits taking the mean for each sample before averaging. In particular $\overline{m_i m_j}$ includes oscillatory pairings. All passages here are through the **signed** mean starting at $t=0$.

## 1. A uniform early crossing theorem

Let $a=L^{-1}\sum_i\mathbb P(s_i\ne s_{i+1})$. For all these preparations,

$$
C(t)=-a t^2+O_W(t^4),\qquad I(t)=1-a t^2+O_W(t^4). \tag{1}
$$

The errors have derivatives $O_W(|t|^3)$ uniformly in size. Indeed, the second-order change of an expectation of a diagonal observable $F$ has coefficient $\sum_{r\ne s}|H_{rs}|^2(F(r)-F(s))$. For the connected pair the product subtraction leaves the product of the **two** spin changes. Only a swap across the observed bond changes both, with squared matrix element $1/4$ and product of changes $-4$ on opposite spins. For $I$ the two endpoint changes each contribute $-2$ upon multiplying by the initial spin. Reality of $H$ and the observables implies evenness. Four nested commutators of each one- or two-site observable have bounded norm uniformly in $L$ because at each step only terms touching its current support enter. Unitary evolution preserves each derivative norm and the product rule gives the stated bounds for $C$.

Suppose $a\ge a_0>0$ and $d_L=-\bar C>0$ tends to zero. For all sufficiently large sizes the first crossing exists and

$$
t_C^*=\sqrt{d_L/a}\,[1+O_{W,a_0}(d_L)]. \tag{2}
$$

In fact $C$ strictly decreases on a common interval $(0,t_0)$ by the derivative estimate. At $2\sqrt{d_L/a}$ it is below $-d_L$ for large $L$. Substitution of the resulting $O(\sqrt{d_L})$ root into (1) proves (2). If energy diffuses, $t_C^*/\tau_E$ then tends to zero. This branch reverses neither by changing the overall sign of $C$ nor by multiplying it by a constant. Discarding the transient and searching for a return crossing changes the question.

**Any energy window.** Let $R=L^{-1}\sum_i\mathbb E\,\overline{m_i^2}$. Cauchy-Schwarz gives $|\bar C-\bar B|\le R$. Thus $\bar B=-b_L$ with $b_L\downarrow0$ and $R\le(1-\epsilon)b_L$ for a fixed $\epsilon>0$ suffices for (2) if $a\ge a_0$. This test uses single-spin memory and a linear observable. A sharper version for a broad window follows.

## 2. A criterion using only static eigenvector data

First use all zero-magnetization words uniformly and iid fields uniform on $[-W,W]$. Let $D=\binom{L}{L/2}$, $K=H-\operatorname{Tr}(H)/D$ in this sector, $V=D^{-1}\operatorname{Tr}K^2$, $V_d=D^{-1}\sum_s K_{ss}^2$, $v=L/(L-1)$, $h_i'=h_i-\sum_j h_j/L$. Projection of $Z_i$ onto $K$ in normalized Hilbert-Schmidt inner product gives $\lambda_i K$ with

$$
\lambda_i=\frac{v h_i'}{2V},\qquad
V_d=\frac L{16}\left(1-\frac{1}{(L-1)^2}\right)+\frac v4\sum_i(h_i')^2,\qquad
V=V_d+\frac{L^2}{8(L-1)} .
$$

Indeed distinct spins have pair mean $-1/(L-1)$ and four-spin mean $3/((L-1)(L-3))$ by sampling without replacement. In the square of $\sum_i s_i s_{i+1}$ there are $L$ identical, $2L$ touching and $L(L-3)$ disjoint ordered pairs of bonds. Odd field-exchange cross moments vanish by global reversal. The remaining off-diagonal variance is $L a/4$ with $a=L/(2(L-1))$.

For this paragraph let $\mathbb E_h$ average fields only. Define

$$
M=\mathbb E_h\frac{V}{L}\sum_i\lambda_i^2,\qquad
B_0=\mathbb E_h\frac{V_d}{L}\sum_i\lambda_i^2,\qquad
J=\mathbb E_h\frac1D\sum_{\alpha,s}|\langle s|\alpha\rangle|^4 .
$$

Here $|\alpha\rangle$ is an energy eigenvector. Assume simple energies and nonrepeating positive gaps almost surely. Then with $\Delta=\bar I-M+J$,

$$
\left|\bar C+\frac{1-B_0}{L-1}\right|
\le 2\sqrt{B_0\Delta}+\Delta . \tag{3}
$$

**Proof.** Uniform averaging gives the sector trace, hence $B(t)=-1/(L-1)$ identically. Also $\bar I$ is the site- and field-averaged squared normalized Hilbert-Schmidt norm of each energy-diagonal part of $Z_i$. Removing $\lambda_i K$ lowers that squared norm on average by $M$. Write $m_i=\lambda_i K_{ss}+r_i(t)$. The mean square of $\bar r_i$ over words, sites and fields is at most $\bar I-M$ by contraction under projection onto the word diagonal.

For the fluctuating part, put $f_{s\alpha}=|\langle s|\alpha\rangle|^2$. Its time-averaged variance at fixed site after averaging words is

$$
\frac1D\sum_{\alpha\ne\beta}
|(Z_i)_{\alpha\beta}|^2\sum_s f_{s\alpha}f_{s\beta}.
$$

The gap hypothesis gives precisely these pairings. Bound each product by half the sum of squares. Row and column squared norms of $Z_i$ are one, so the result after field averaging is at most $J$. Consequently the averaged mean square of $r_i$ is bounded by $\Delta$. The energy term has mean square $B_0$ and neighboring product $-B_0/(L-1)$ by exchangeability of the field vector, permutation invariance of both variances, and $\sum_i\lambda_i=0$. Cauchy-Schwarz on the two cross terms and the residual pair proves (3).

The variance formulas imply $M,B_0=O(1/L)$. For example at $W=0.5$ the law of large numbers and bounded convergence give $LM\to0.1$ and $L B_0\to0.04$. If $\bar I-M=o(1/L)$ and $J=o(1/L)$, (3) yields $\bar C\sim-1/L$, so

$$
t_C^*\sim\sqrt{2/L}.
$$

These are sufficient spectral hypotheses. The energy overlap is retained explicitly even when it is comparable to the plateau scale.

**Broad central preparation.** The same asymptote under the same full-sector hypotheses holds when restricting words to $|H_{ss}-\operatorname{Tr}(H)/D|\le L^{1/2+\eta}$, $0<\eta<1/2$. This window shrinks in energy density. At fixed fields a transposition changes $H_{ss}$ by at most $2+2W$ by counting four edges and two field terms. Reveal a uniform balanced word sequentially. Coupling completions for the two possible next signs by swapping with a uniformly chosen opposite later spin bounds the martingale increments by this constant. The bounded-increment inequality gives excluded probability at most $2e^{-c_W L^{2\eta}}$, uniformly in fields. All averaged signals and their plateaux change by at most a constant times this probability. A fixed narrow fraction needs its own test as in Section 1.

## 3. Why the autocorrelation needs a separate late-time test

There is no comparable zero start for $I$. Use unitary Fourier normalization $\hat m_q=L^{-1/2}\sum_j e^{-iqj}m_j$ and similarly for $s$. Set $A_q(t)=\mathbb E\,\operatorname{Re}(\hat s_q^*\hat m_q)$, so $I=L^{-1}\sum_q A_q$ and $A_0=0$. Define $y=A_{2\pi/L}-\bar A_{2\pi/L}$ and $h=-L^{-1}\sum_{q\ne0,\pm 2\pi/L}(A_q-\bar A_q)$. Exactly,

$$
I-\bar I=2y/L-h.
$$

Here is one quantitative test, applicable to any window. Suppose no earlier crossing through $t_0$, with $I(t_0)>\bar I$, and constants $a_\pm,b_\pm>0$ independent of size. Let

$$
t_-=\tau_s\log\frac{2a_-}{L b_+\epsilon_L},\qquad
t_+=\tau_s\log\frac{2a_+}{L b_-\epsilon_L}.
$$

Assume $t_0<t_-\le t_+$ and on $[t_0,t_+]$ assume $a_-e^{-t/\tau_s}\le y(t)\le a_+ e^{-t/\tau_s}$ and $h(t)\le b_+\epsilon_L$, with $h(t_+)>b_-\epsilon_L$. The identity forces positivity before $t_-$ and negativity at $t_+$. Thus $t_I^*$ lies in this bracket. In particular,

$$
\frac{t_I^*}{\tau_E}=\frac{\tau_s}{\tau_E}
\left[\log\frac1{L\epsilon_L}+O(1)\right].
$$

For diffusive spin and energy with fixed coefficients, an exponentially small $\epsilon_L=e^{-cL}$ would give order $L^3$ passage time. An order $1/L$ remainder would give at most order $L^2$ under the bracket hypotheses. Here $\epsilon_L$ controls a **mode-resolved** negative remainder near passage. A later measured minimum of the full signal alone cannot supply the required bounds. The current diffusivities in [Herbrych and Prelovšek](https://arxiv.org/abs/2504.15705) do not settle these estimates.

## 4. Numerical audit

Run `python -B -I -X utf8 check.py` with Python 3.10+, NumPy and SciPy. The [output](check_output.txt) reports eight field samples per length at $W=0.5$. Each average uses all words or the $\lfloor D/10\rfloor$ closest to the sector trace energy for each field realization. The code tests gap separation in floating point and computes the plateaux including the oscillating product term. It brackets a sign change of $C-\bar C$ between zero and $1.6\sqrt{-\bar C/a}$, and searches $I-\bar I$ on a grid of step 0.05 before refining a root. The reported roots give numerical upper estimates for first passage. This procedure cannot exclude a missed earlier root.

| $L$ | central selection $\bar C$ | connected root | autocorrelation root |
|---|---|---|---|
| 6 | −0.20397 | 0.67524 | 1.65543 |
| 8 | −0.12900 | 0.55552 | 4.10443 |
| 10 | −0.11092 | 0.48482 | 7.13114 |

The check demonstrates the early branch on finite samples. It does not identify the crossing-selection procedure behind the published late-time fits in [Lezama et al., Sec. IV](https://link.aps.org/accepted/10.1103/PhysRevB.104.085117). A thermodynamic conclusion for the specified disorder still requires control of the plateau or eigenvector tests and, separately, the autocorrelation modes. The role of near integrability in those estimates remains open.

[Research log](log.md)
