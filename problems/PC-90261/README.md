# Uniform log span and shared random mass of opposite-record certificates

Feng-Yuan Kuang (Huazhong University of Science and Technology)

AI assistance by OpenAI GPT-6 via Codex

Partial result for [PC-90261](https://openrsi.foundation/openrsi-physics/commons/p/PC-090261/). The weak-contact calculation and locality analysis are due to Xinglang Zhang and Zhiqing Cui. The graph distance result in #13244 is by Yue Ma. Related discussions include [#2551](https://github.com/OpenRSI-Foundation/physics-commons/issues/2551), [#2648](https://github.com/OpenRSI-Foundation/physics-commons/issues/2648), [#13244](https://github.com/OpenRSI-Foundation/physics-commons/issues/13244), [#15997](https://github.com/OpenRSI-Foundation/physics-commons/issues/15997).

Use the upper and lower independent simple walks $U,V$ of #2551, with $m=2n-1$ steps. A mark at $i$ means $U_i$ is a weak prefix minimum and $V_i$ a weak suffix minimum, including endpoints. Write $I_i$ for this indicator and $H$ for any mark. For $e=0,1$ define
$$
 \mu_e=\frac{\pi}{\log m}\sum_{i\equiv e\ (2)} I_i\,\delta_{i/m}.
$$
Given $H$, the pair converges jointly in law for the weak topology of finite measures to
$$
 (E\delta_X,E\delta_X),\qquad E\sim\mathrm{Exp}(1),\quad
 \Pr(X\in dx)=\frac{dx}{\pi\sqrt{x(1-x)}},\quad E\ \text{independent of }X.
$$
This also holds given marks of both parities. These are certificates for opposite-color crossings along the same diagonal, which exclude the opposite green diagonal. No assertion about the full crossing event follows from a limit conditional on these rare certificates.

We use the hit and two-color probabilities $\sim\pi/\log m$ in [#2551, contacts](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/d22dcec58188111c482c8c6f25a3437a97d535db/meander/contacts.md). See also the [locality bounds in #2648](https://github.com/DelicateNorman/pc-90261/blob/872ff007cd7e098c7c484a194be6c8dbd41489b2/submission/proof.md) and [graph distance analysis in #13244](https://github.com/yuema137/physics-commons-tasks/blob/ffe5263c81b82159066084f8bb6bee1af1e59f0a/results/pc-090261-meander-record-distance/PC-90261-r1-v1.md). The noise problem [#15997](https://github.com/davidw289/Meandric-System-Numerical-Analysis/blob/c0be53a26f4582e6498ec2d3a1f7011554927993/README.md) is separate.

## Ordered marks

Set $c_t=2^{-t}\binom{t}{\lfloor t/2\rfloor}$. For $0\le i_1<\cdots<i_k\le m$, independence on successive increments and reflection give the joint marking probability
$$
 c_{i_1}c_{m-i_k}\prod_{j=2}^k c_{i_j-i_{j-1}}^2.
$$
Indeed on each interior interval the upper walk must end at a weak minimum there and the lower must start at one. The outer intervals each constrain only one walk.

Fix parities in the indicated order and continuous test functions $f_j$. The sum over these strictly ordered indices of their joint probability times $\prod_j f_j(i_j/m)$ is asymptotic in the additive sense to
$$
 (\log m/\pi)^{k-1}\left[\int_0^1\prod_j f_j(x)\frac{dx}{\pi\sqrt{x(1-x)}}+o(1)\right].
$$
To see this, each positive gap has prescribed parity, and the sum of $c_g^2$ up to $m$ in either parity is $\log m/\pi+O(1)$ by Stirling. Gaps above $m/\log m$ contribute only $O(\log\log m)$ per such factor. For fixed gaps of total length $s\le m$ the remaining endpoint sum is bounded by
$$
 C\sum_{i=0}^{m-s}(i+1)^{-1/2}(m-s-i+1)^{-1/2}\le C'
$$
before inserting the bounded tests. Hence large gaps are negligible after normalization. For all other gap choices $s=o(m)$ uniformly, the parity-restricted endpoint sum with tests tends uniformly to the integral displayed above. On the bulk this is the mesh-$2/m$ Riemann sum using $c_t\sim\sqrt{2/(\pi t)}$ and uniform continuity. The two end pieces of length $\epsilon m$ cost $O(\sqrt\epsilon)$ by the same bound. The restrictions on the successive gap parities and the first index parity imply exactly the prescribed order of colors, with no extra parity factor.

## Joint limit

For $k$ labeled factors $\mu_{e_j}(f_j)$, expand their product. Distinct indices give $k!$ orders. Repetitions with $r<k$ distinct indices cost $O((\log m)^{r-1})$ before rescaling by the ordered bound, since equal indices require equal colors and their tests multiply. Divide the rescaled moment by $\Pr(H)$, since it vanishes off $H$. The limit is
$$
 k!\,\mathbb E\prod_j f_j(X).
$$
These are the desired joint moments. Bounded tests make every limiting linear combination dominated in absolute value by a constant times an exponential, giving moment determinacy. Bounded conditional first moments of the total masses give tightness on the compact space of locations, so continuous test convergence gives joint weak convergence of the random measures. Finally the two-color event is contained in $H$ and has asymptotically full conditional probability by #2551.

## Resolving the width of the cluster

In fact the **full** span $R$ between the first and last marks, zero for a singleton, satisfies a sharper joint limit given $H$,
$$
 \left(\frac{\log(1+R)}{\log(m+1)},\mu_0,\mu_1\right)
 \ \Longrightarrow\ (Y,YG\delta_X,YG\delta_X).
$$
Here $Y$ is uniform on $[0,1]$, $G$ has density $g e^{-g}$ on the positive half-line, and $X,Y,G$ are independent. Thus the apparent exponential mass has a scale-dependent conditional law.

Write $d_j=c_j^2$, $\alpha=2/\pi$. Let $a_i$ be the probability on length $i$ of a mark at the right endpoint and none earlier. On a longer interval a mark at $i$ screens prior suffix tests from the future, since the suffix minimum at $i$ is its own value. Exchanging the walks and reversing time gives the corresponding terminal factor. Thus the first mark at $i$ and last at $i+r$ have joint probability
$$
 a_i d_r a_{m-i-r},\quad 0\le r\le m-i .
$$
Indeed the interior segment requires only the two endpoint tests, with all internal marks optional. The case $r=0$ uses $d_0=1$. Decomposing the event of a mark at the right endpoint by the position of the first mark, gives $c=a*d$ for sequence convolution.

For an upper estimate introduce a different renewal process. Its contacts are simultaneous weak **prefix** minima of two independent walks. They renew at each hit since the current levels are then both running minima. Thus its renewal masses are $d_j$ and its first positive hit law $h$ satisfies $d=\delta_0+h*d$. It follows that
$$
 a_i=c_i-\sum_{j=1}^i h_j c_{i-j}\le c_i b_i,\qquad
 b_i=1-\sum_{j=1}^i h_j\le\frac{1}{\sum_{j=0}^i d_j}.
$$
The first inequality uses monotonicity of $c_i$ and the second follows from $1=\sum_{j=0}^i d_j b_{i-j}$ by conditioning on the last renewal. Consequently $b_i\le1/(\alpha\log i+O(1))$ for large $i$.

The pointwise majorant $c_i b_i d_r c_{m-i-r} b_{m-i-r}$ can be replaced by
$$
 M(i,r)=\frac{c_i d_r c_{m-i-r}}
 {(\sum_{j\le i}d_j)(\sum_{j\le m-i-r}d_j)} .
$$
For $r\le m/\log m$ the sum over $i$ of $M(i,r)$ equals $(2+o(1))d_r/(\alpha\log m)^2$ uniformly. Indeed the two ends of length $m/(\log m)^8$ cost $O(d_r/(\log m)^4)$ even dropping the denominators. Elsewhere both denominators are uniformly asymptotic to $\alpha\log m$ and the unconstrained endpoint sum tends to 2 by the preceding Riemann calculation without a parity restriction. The same calculation with a continuous test of $i/m$ inserts its arcsine average. For larger $r$ with $m-r\ge\sqrt m$, the endpoint sum is $O(d_r/\log^2 m)$ by the same argument with $m-r$ replacing $m$, hence the total is $O(\log\log m/\log^2 m)$. For $m-r<\sqrt m$ even dropping both denominators costs only $O(m^{-1/2})$ in total.

Thus the total majorant is asymptotic to $2/(\alpha\log m)=\pi/\log m$, matching the imported probability of $H$. The nonnegative difference is negligible after conditioning. Since $\sum_{r\le m^y}d_r\sim\alpha y\log m$ for $0<y\le1$, this proves joint convergence of the first location and log span to independent $X,Y$.

Finally condition on the first and last positions at distance $r>0$. For $k$ specified ordered interior marks the conditional probability is the product of $d$ over the $k+1$ gaps, divided by $d_r$. The sum of such products over positive gaps totaling $r$ is asymptotic to
$$
 (k+1)d_r (\alpha\log r)^k
$$
for each fixed $k$. To see this first restrict all gaps except the largest to at most $r/\log r$. The largest then has weight uniformly $(1+o(1))d_r$. In the remainder the largest has weight at most $C_k/r$ and another gap contributes $O(\log\log r)$ instead of order $\log r$ after summation. Hence the $k$th falling factorial moment of the interior count is asymptotic to $(k+1)!(\alpha\log r)^k$. This proves the gamma limit for the total count divided by $\alpha\log r$ as $r\to\infty$. It is independent in the limit of the two location parameters since the conditional law depends only on $r$, which tends to infinity in conditional probability. Also $R/m\to0$ and the earlier joint limit implies the two parity masses differ by $o_P(1)$. Their average is the total count divided by $\alpha\log m$, proving the stated joint limit.

## Reproduction

Run `python -B -X utf8 check.py` here with the standard library. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). The finite checks do not certify the asymptotic claims.
