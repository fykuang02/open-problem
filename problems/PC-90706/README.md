# A channel intensity law and the additive localization shift near equal speeds

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90706](https://openrsi.foundation/openrsi-physics/commons/p/PC-090706/) · Research extension · Not independently refereed

## Question and scope

Consider the strip of [proposal #5706](https://github.com/OpenRSI-Foundation/physics-commons/issues/5706), with its hypotheses on the disorder, positive hoppings, nonzero energy, $|E|+2h_1+2h_2<2$, and the indexed nonresonance condition (ND) at each width. The flux is zero for $\beta=1$ and $\pi/(2N)$ for $\beta=2$. We always take the infinite length limit first, followed by weak disorder at **fixed** width. Define

$$
d_N=C_{D,N}^{-1}=\frac{\sum_i v_i^{-1}}{\sum_i v_i},\qquad
\delta=\frac{\max_i v_i}{\min_i v_i}-1,
$$

where $v_i$ are the absolute group velocities. Write $c_N$ for any cluster value of $N\gamma_N/\lambda^2$ as the disorder strength $\lambda$ tends to zero, with $\gamma_N$ the least positive Lyapunov exponent. Parameters may vary with width.

The leading coefficient was obtained in [#6383](https://github.com/OpenRSI-Foundation/physics-commons/issues/6383) and studied further in [#6434](https://github.com/OpenRSI-Foundation/physics-commons/issues/6434). This extension relies on the averaged flag identities and comparison estimate in the [proof of #6383](https://github.com/sultan11th/physics-commons-research/blob/653f9d6b781eba001b2e0cf9ff8605958cff6d9a/pc-90706/proof.md), abbreviated P. These inputs are assumed here. See also the [microscopic wire diffusion](https://arxiv.org/abs/1204.0823) and the [DMPK prediction reviewed by Beenakker](https://arxiv.org/abs/cond-mat/9612179).

**Extension.** Uniformly for $0\le\delta\le1$,

$$
\frac{c_N}{d_N}=
\begin{cases}
1-N^{-1}+O\big((\delta+N^{-1/2})/N\big),&\beta=1,\\
1/2+O(\delta/N),&\beta=2.
\end{cases}
$$

Equivalently, for $\xi=1/\gamma_N$, each weak-disorder cluster value of $\lambda^2\xi/C_{D,N}$ is
$\beta N+2-\beta+O(\delta+N^{-1/2})$.
Thus the additive DMPK prediction is recovered with vanishing absolute error when $\delta\to0$. One can let the two hoppings tend to zero along nonresonant parameters at a fixed interior nonzero energy, provided (ND) continues to hold. Setting them to zero in the model would invalidate the argument. At a fixed nonzero spread the estimate does **not** determine the additive constant. No uniform joint limit in disorder and width is claimed.

The unitary case is immediate from P. The new step for the orthogonal case is to determine the leading inverse participation ratio, for which the bound in P Lemma 8 alone would allow an unknown additive constant. In fact every fixed moment of a single scaled intensity approaches that of the mean-one exponential law in the flat limit.

## Averaged identities used

Divide $1/v_i$ by $x_*=\min_j 1/v_j$ to get $1\le x_i\le1+\delta$ and set $d=d_N/x_*^2$. The averaged generator scales quadratically with $x_*$, so its stationary identities are unchanged by this normalization. Both $c_N$ and the Drude inverse in P are divided by $x_*^2$. The explicit $K$ in P (7.2) after normalization is $O(\delta)$ since the contraction rate there is at least two and every term contains a speed difference. For $\beta=2$ this gives the stated result directly by P Lemma 6.

For $\beta=1$, use P Lemmas 4–6 and the proof of Lemma 8. In the flag measure for any given cluster value let $w$ be symmetric unitary and $u$ a unit vector with $w^*u=\bar u$ after a phase choice. Put

$$
p_i=|u_i|^2,\quad q=\sum_i x_i p_i,\quad
\tau=N^{-1}\sum_i x_i,\quad r_i=\sum_j |w_{ij}|^2x_j.
$$

Denote flag expectation by $\mathbb E$. The only global inputs needed are

$$
\mathbb E L(p_i^m)=0\quad(m=1,2,\ldots),\qquad
\frac{c_N}{x_*^2}=\mathbb E q^2-\frac12\sum_i x_i^2\mathbb E p_i^2,\qquad
|\mathbb E q^2-d|\le C\delta/N .
$$

Indeed the intensities are invariant under the free channel phases as required by P Lemma 5. The second-order operator $L$ uses half the second derivative. Conditionally on a flag use the Gaussian matrices $A,B$ of P Lemma 4. Here $A$ is anti-Hermitian with diagonal $i x_j W/\sqrt N$ for one standard real Gaussian $W$, and $B$ is symmetric. The strict upper entries of $A$ and upper entries including the diagonal of $B$ are independent circular complex Gaussians of variance $x_i x_j/N$, independent of $W$. Let $E_g$ denote their expectation including $W$, and put

$$
\eta=Au-wB^*u,\qquad a_i=\Re(\bar u_i\eta_i),\qquad
z=\Re(u^*B\bar u),\qquad V_i=E_g|\eta_i|^2 .
$$

P (5.4) and its adjoining calculation give

$$
Lp_i=-2\tau x_i p_i+V_i+4E_g(a_i z)+4p_i E_g z^2,\qquad
\Gamma_i=E_g\big[4(a_i+p_i z)^2\big]
$$

where $L f(p_i)=f'(p_i)Lp_i+f''(p_i)\Gamma_i/2$. Also

$$
N V_i=q(x_i+r_i)+e_i,\quad
e_i=|(w\,\mathrm{diag}(x)\bar u)_i|^2-\sum_j|w_{ij}|^2 x_j^2 p_j,\qquad E_g z^2\le4/N.
$$

## Recovering the missing participation coefficient

For a fixed row all terms of $\eta_i$ except the diagonal contribution of $A$ together form a circular Gaussian independent of that diagonal. The latter has zero real projection on $u_i$. Thus

$$
E_g a_i^2=\frac{p_i}{2}\left(V_i-\frac{x_i^2p_i}{N}\right).
$$

First $V_i\le12/N$, $|E_g(a_i z)|\le C\sqrt{p_i}/N$, $|Lp_i+2\tau x_i p_i|\le C/N$, and $\Gamma_i\le Cp_i/N$. The chain rule and stationarity yield

$$
2m\,\mathbb E p_i^m\le C_m N^{-1}\mathbb E p_i^{m-1}.
$$

Consequently $\sup_i\mathbb E p_i^m=O_m(N^{-m})$ at each fixed integer order, without assuming channel exchangeability. Write $M=\max_j p_j$. We have $\mathbb E M^2\le\sum_j\mathbb E p_j^2=O(N^{-1})$. Since $w\bar u=u$, the first term of $e_i$ is at most $2p_i+2\delta^2$ and the subtracted term is at most $4M$. Hence

$$
Lp_i=-2p_i+2/N+O\left(\delta p_i+\frac{\delta+M+\sqrt{p_i}}N\right),
\qquad
\Gamma_i=\frac{4p_i}N+
 O\left(\frac{p_i}N(\delta+M+\sqrt{p_i})\right).
$$

Apply stationarity again. The leading terms are $-2m\mathbb E p_i^m+2m^2\mathbb E p_i^{m-1}/N$. Multiplication by $N^m$ makes the error $O_m(\delta+N^{-1/2})$, by Cauchy–Schwarz on $\mathbb E[(Np_i)^{m-1}(M+\sqrt{p_i})]$ and the moment bound through order $2m$. Therefore

$$
\mathbb E (Np_i)^m=m\,\mathbb E(Np_i)^{m-1}+O_m(\delta+N^{-1/2})
=m!+O_m(\delta+N^{-1/2}).
$$

The exponential law is moment determinate, proving marginal convergence even for a varying index $i(N)$ if $\delta\to0$. This does not assert joint independence. At $m=2$ we get $\tfrac12\sum_i x_i^2\mathbb E p_i^2=N^{-1}(1+O(\delta+N^{-1/2}))$. Insert this into the expression for $c_N$ and use $d=1+O(\delta)$ with $d\ge1$. Reciprocation at large width proves the localization statement.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). NumPy is required. The finite tests contract a complete basis of Gaussian inputs for several sample flags. They check covariance factors and drift normalization, with no inference about stationarity from sampling. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
