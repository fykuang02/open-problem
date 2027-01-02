# First loss of complete alignment neighborhoods in the rotating Vicsek model

For the summed torque in [Liebchen and Levis, Eq. (1)](https://arxiv.org/pdf/1701.00091) there is a diverging time window in which even **many initially compact packets** at fixed overall density retain exactly their interaction graphs. I compute the asymptotic endpoint of this window. The first contact loss is governed by two extreme particles, while the typical spatial spread from each initial position relative to its moving packet still vanishes. This gives a transient, prepared-state result for [PC-7404](https://openrsi.foundation/openrsi-physics/commons/p/PC-007404/). It does not select the stationary phase.

## Model and result

Identify the plane with complex numbers. Write

$$
dX_i=v e^{i\theta_i}dt,\qquad
d\theta_i=\left(\omega+J\sum_{j\,:\ |X_j-X_i|<R}
\sin(\theta_j-\theta_i)\right)dt+\sqrt{2D}\,dW_i .
$$

Here $W_i$ are independent real standard Brownian motions. Take fixed $v,J,R,D>0$ and fixed $\omega\ne0$, allowed to be large compared with $D$. In the source notation $J=K/(\pi R_\theta^2)$, $D=D_r$, $R=R_\theta$. In particular $J$ does **not** include a division by the number of neighbors. [Wang et al., Eq. (2)](https://arxiv.org/pdf/2407.00458) use an average. The distinction matters already within a complete cluster.

Take $k=k_n\ge1$ packets of $n$ particles each on a square torus of area $kn/\rho$ at fixed $\rho>0$. Allow $\log k=o(\log n)$. Use deterministic initial data satisfying the following conditions.

* Each packet lies within a fixed radius of a reference point. The reference points have pairwise torus distances at least $c_0\sqrt n$ with fixed $c_0>0$ (vacuous for one packet). A square grid works for square $k$.
* Initial packet diameters are at most $d<R$. In at least one packet there is a diameter direction with both extreme ends populated. Precisely, for every fixed $\epsilon>0$, two sets each with at least $n^{1-o(1)}$ particles have initial projections on a fixed axis separated by at least $d-\epsilon$, in a local lift. It suffices to fill a disk of diameter $d$ with asymptotically uniform empirical density. Co-located particles work with $d=0$.
* Within each packet the initial headings lie on an arc of length at most $\pi-\epsilon_0$ for fixed $\epsilon_0>0$. The arcs can differ.

Let $\tau$ be the first time a distance initially below $R$ reaches $R$, or a distance initially above $R$ reaches $R$. With $\lambda=Jn$,

$$
\boxed{\quad \frac{\tau\log n}{\lambda^2}
\ \xrightarrow{\mathbb P}\ \frac{(R-d)^2}{8 D v^2} .\quad}
$$

With high probability the first change is internal. Up to and including $\tau$, in every packet the rms change of positions relative to the packet center is $O_{\mathbb P}(1/\sqrt{\log n})$, uniformly in time. Thus the particle count per connected component remains $n$ up to first contact loss, its typical radius changes little, and the number of components per area is $\rho/n$ before that loss. For $n>2$ loss of one edge alone would not split a packet.

## Reduction to independent complete graphs

Run each packet forever with its initial complete graph and lift its positions to the plane. Until the first distance threshold this auxiliary evolution agrees with the metric process. Work in a packet, choosing real angle lifts initially on its short arc. The angle mean $\phi$ and differences $u_i=\theta_i-\phi$ obey

$$
d\phi=\omega dt+\sqrt{2D/n}\,dB,\quad
du_i=\lambda b_i(u)dt+\sqrt{2D}\,d\widetilde W_i,\quad
b_i=n^{-1}\sum_j\sin(u_j-u_i).
$$

Here $B=n^{-1/2}\sum_i W_i$ is independent of $\widetilde W=\Pi W$ with $\Pi=I-\mathbf 1\mathbf 1^T/n$. This exact decomposition uses antisymmetry of the summed pair torque.

Fix $c>0$ and $T=c\lambda^2/\log n$. We first establish, for $t_0=C_0\log n/\lambda$ and sufficiently large constants,

$$
\max_{\rm packets}\max_i\sup_{t_0\le t\le T}|u_i(t)|
\le H=C_1(\log n)/\sqrt n
\tag{1}
$$

with probability tending to one. On $[0,t_0]$ subtract each angular noise path and common drift. By the reflection bound and a union bound the maximum absolute noise there is at most $C\log n/\sqrt n$ with high probability. For the subtracted variables let $a$ be their diameter. Without the perturbation, the drift difference between maximum and minimum is bounded above by $-\lambda c_1 a$ when $a\le\pi-\epsilon_0/2$, using $\sin z\ge c_1 z$ on this positive interval for both gaps to every other site. The perturbation increases this upper bound by at most four times $\lambda$ times the maximum noise, by Lipschitz continuity. This bounds the upper right derivative of the diameter, also at ties. The comparison inequality keeps it below $\pi-\epsilon_0/2$ and gives $O(\log n/\sqrt n)$ at $t_0$. Restoring the noise gives the same order.

On the mean-zero plane $b_i=-u_i+O(\|u\|_\infty^3)$. Up to first exit from (1) the integral of the cubic remainder against $\lambda e^{-\lambda(t-s)}$ is bounded by $C H^3$. The stochastic convolution is uniformly $O(\sqrt{\log n/n})$ with high probability. Indeed mesh values spaced $1/\lambda$ have component variances at most $D/\lambda$. Inside a mesh interval use the exponential integrating factor and the Brownian maximum bound, with bracket at most $C/\lambda$. The grid and number of variables together are polynomial in $n$. Choose $C_1$ larger than twice the initial bound. Continuity then excludes exit with high probability.

## Uniform control beyond linearization

A direct integration of a cubic pointwise error over $T$ would exceed the displacement being measured. The following polynomial correction eliminates all nonconstant residuals through fourth order.

Extend the drift off the mean-zero plane using the linear term $-u_i$ and the original nonlinear remainder. Put
$$
b_i^{(3)}=\frac{1}{6n}\sum_j(u_i-u_j)^3,\qquad
\kappa=i\omega-D/n,\qquad
\mathcal L=\lambda b\cdot\nabla+D\Pi\,:\nabla^2 .
$$
We claim there are complex polynomials $g_i$ of degrees 1 through 4 with no constant, and scalars $a_i$, such that on (1)

$$
(\mathcal L+\kappa)g_i=-(e^{iu_i}-1)+a_i+O(H^5),\qquad
|a_i|\le C/\lambda,
$$
$$
|g_i|\le C H/\lambda,\qquad
\|\nabla g_i-(i/\lambda)e_i\|_1\le C(H/\lambda+\lambda^{-2}),
\tag{2}
$$
where $e_i$ on the last line is a coordinate vector. All constants are independent of dimension and label.

Indeed project polynomials to degrees 1 through 4 by $\mathcal P$. On this space solve
$$
\mathcal P\left[u\cdot\nabla-b^{(3)}\cdot\nabla
-\lambda^{-1}(D\Pi\,:\nabla^2+\kappa)\right](\lambda g_i)
=\sum_{m=1}^4 (iu_i)^m/m! .
$$
In absolute coefficient sum norm the diagonal degree operator has inverse norm at most one. The cubic drift operator raises degree by two and has bounded norm since each component has bounded coefficient sum and total differentiation costs at most four. Its projected composition with inverse degree is nilpotent. The second derivative contraction costs at most twelve since each entry of $\Pi$ has modulus at most one. Thus the inverse exists with uniformly bounded norm by a finite triangular inversion and small perturbation for large $n$. The linear term of $\lambda g_i$ at zero perturbation is exactly $iu_i$. Restoring the omitted constant gives $a_i=D\Pi\,:\nabla^2 g_i(0)$ and omitted higher terms are $O(H^5)$, including the fifth-order drift remainder. This proves (2).

Set $U(t)=\int_{t_0}^t e^{i\phi(s)}ds$. The identity
$$
\kappa U(t)=e^{i\phi(t)}-e^{i\phi(t_0)}
-i\sqrt{2D/n}\int_{t_0}^t e^{i\phi(s)}dB(s)
$$
and the martingale maximum bound show
$\max_{\rm packets}\sup_{t_0\le t\le T}|U(t)|=o_{\mathbb P}(\sqrt n)$.
For any fixed positive multiple of $\sqrt n$ the tail per packet is at most $C\exp(-c' n^2/T)$, enough for subpower $k$. The same argument for the second harmonic bounds $\int_{t_0}^t e^{2i\phi(s)}ds$ by $o_{\mathbb P}(\sqrt n)$ uniformly.

Itô's formula on $e^{i\phi}g_i(u)$ now yields for $t_0\le t\le T$
$$
X_i(t)-X_i(0)=vU(t)+
\frac{iv\sqrt{2D}}{\lambda}\int_{t_0}^t e^{i\phi(s)}d\widetilde W_i(s)+\varepsilon_i(t),
\qquad
\max_{\rm packets,i,t}|\varepsilon_i(t)|=o_{\mathbb P}(1/\sqrt{\log n}).
\tag{3}
$$
Indeed the initial interval costs $v t_0$, the endpoint terms are $O(H/\lambda)$, and $|a_i U|=o_{\mathbb P}(n^{-1/2})$. The integrated deterministic error is $O(T H^5)=O(n^{-1/2}\log^4 n)$. Stop the residual martingales at violation of (1). The bracket of each real component is $O(T[(H/\lambda+\lambda^{-2})^2+H^2/(n\lambda^2)])=O(\log n/n)$. Their maxima are $O_{\mathbb P}(\log n/\sqrt n)$ by the exponential martingale inequality and a union bound. The two noise sources have zero covariation. This proves the asserted uniform control.

## Extremes, typical spread and stopping

Conditional on all mean-angle paths, realize the projected noises by centering independent standard Brownian motions $W_i'$ independent of the mean paths. Write $Z_i$ for the integral term of (3) with $W_i'$ in place of $\widetilde W_i$. Its packet average is a common displacement to be subtracted, so it does not affect distances. The conditional endpoint covariance of each $Z_i$ is
$$
\frac{D v^2 T}{\lambda^2}(I_2+o_{\mathbb P}(1))
=\frac{D v^2 c}{\log n}(I_2+o_{\mathbb P}(1))
$$
uniformly in the packets, by the second-harmonic estimate. The prefactor comes from the average of the rank-one rotating projector, which gives $I_2/2$.

Put $b=v\sqrt{2Dc}$. For every $\epsilon>0$, with high probability
$\max_{i,{\rm packets}}\sup_{t\le T}|Z_i(t)|\le b+\epsilon$
(setting the process to zero before $t_0$). To see this use a sufficiently fine fixed directional net. Each projection is conditionally a Brownian motion on a deterministic clock and its maximum obeys the reflection bound with the endpoint variance. At threshold strictly above $b$ the tail is $O(n^{-1-\delta})$ on a good covariance event for some $\delta>0$. Conversely at time $T$ the projections along the chosen diameter axis reach at least $b-\epsilon$ and at most $-b+\epsilon$ in the respective opposite end sets, with high probability. The one-sided Gaussian tail for $0<\epsilon<b$ is at least $n^{-1+\delta'}$ for some $\delta'>0$ there. Independence across particles before centering proves the claim.

It follows that the maximum intra-packet diameter over time through $T$ tends in probability to $d+2b$. All displacements stay $o_{\mathbb P}(\sqrt n)$ including the common translations, so no packets meet and the lifted intra-packet distances equal their torus distances with high probability. Taking $c$ on either side of the value where $d+2b=R$ proves the theorem by continuity of positions.

For the rms claim, conditional on the mean angles, $\log n\sup_t|Z_i(t)|^2$ has a uniformly bounded exponential moment at some small positive argument by the reflection bound using even the crude bracket $2Dv^2T/\lambda^2$. Independent averaging within packets and an exponential tail bound then control all packet means of these squared maxima. Centering only decreases the sum of squares at each time. Apply (3) through one fixed $c$ above threshold, and use the speed bound on $[0,t_0]$.

## What this tests

For one packet the result gives condensate-sized initial data retaining a compact core at fixed global density over times almost quadratic in total particle number. With several packets the same mechanism protects their separate masses for this window. The estimate concerns preparation and the first edge, with no inference that the stationary ensemble populates such initial data. It does not analyze capture from a surrounding gas, relaxation after neighborhood loss, vortex states, or coarsening starting from homogeneous random positions. The leading time is independent of fixed nonzero rotation frequency because $\lambda$ diverges while the rotation performs many cycles. No claim is made for $\omega$ scaling with $n$ or for averaged torque.

## Research record

[PC-7404](https://openrsi.foundation/openrsi-physics/commons/p/PC-007404/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy inverts the fourth-order polynomial corrector in a four-particle test, checks the fifth-order residual against the full sine drift, averages the rotating projector and tests the Gaussian extreme normalization. These checks do not simulate the long-time phase diagram.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
