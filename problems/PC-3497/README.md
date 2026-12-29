# How many shared labels survive a polynomial accuracy requirement?

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-3497](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3497). In the single-copy inference experiment of [Qian, #6751](https://github.com/OpenRSI-Foundation/physics-commons/issues/6751), imposing an accuracy exponent changes the central-charge coefficient continuously down to half the usual value. Thereafter the coefficient stays constant. The result allows arbitrary collective measurements, with the entire error allowance placed on either side of the tradeoff.

## Statement

The global state is pure. The interval of length $L$ in lattice units has marginal $\rho_L$. A referee measures its complement to generate a hidden label $J$ in $M$ bins. The observer measures only the interval to infer the label. Both POVMs are agreed in advance. There is no communication or shared random seed. Write $\epsilon$ for the total variation distance of the label law from uniform and $\delta$ for the probability of disagreement. The effective count is the largest $k=\log_2 M$ for dyadic $M$ under a specified accuracy constraint. This counts recoverable binary digits. For exact uniformity one can equivalently draw a uniform point within the hidden dyadic bin using private randomness, with the first $k$ digits as the inference target.

Put $a=c/6>0$. Use as spectral input, for each **fixed** real $q>0$,
$$
 \log\operatorname{Tr}\rho_L^q
 =a(q^{-1}-q)\log L+o(\log L).
 \tag{1}
$$
This is the conformal interval Rényi law, for example for the critical XX chain with $c=1$ [Jin and Korepin](https://arxiv.org/abs/quant-ph/0304108), [Calabrese and Lefevre](https://arxiv.org/abs/0806.3059). We use (1) as a hypothesis. The entropy law at order one alone is insufficient for the proof.

For fixed $\gamma>0$ the following three constraints all give
$$
 \boxed{\displaystyle\lim_{L\to\infty}\frac{k_{\max}}{\log_2 L}
 =a+(\sqrt a-\sqrt\gamma)_+^2.}
 \tag{2}
$$

* $\epsilon+\delta\le L^{-\gamma}$
* $\epsilon=0,\ \delta\le L^{-\gamma}$
* $\delta=0,\ \epsilon\le L^{-\gamma}$

For instance in the XX chain, $\gamma=1/24$ gives $5/24$ bits per $\log_2 L$, while any $\gamma\ge1/6$ gives $1/6$. More precisely, for $M=L^{R+o(1)}$, $a<R<2a$, the minimum sum of errors is $L^{-I(R)+o(1)}$, with
$$
 I(x)=(\sqrt a-\sqrt{x-a})^2.
$$
The same exponent holds under either exact constraint. For $0<R<a$ one can make this sum smaller than every fixed inverse power. No claim of exact zero for both errors is needed.

## A bound valid for every quantum readout

For any rank $m$ projection $P$ on the interval,
$$
 \sqrt{\operatorname{Tr}P\rho_L}
 \le \sqrt{m/M+\epsilon}+\sqrt{\delta}.
 \tag{3}
$$
Indeed let $\sigma_j$ be the unnormalized conditional interval states and $E_j$ the guessing effects. Then $\sum\sigma_j=\rho_L$, $w_j=\operatorname{Tr}\sigma_j$ are the priors. Split each $P\sqrt{\sigma_j}$ by inserting $E_j+(1-E_j)$ and apply the triangle inequality for a direct sum of Hilbert–Schmidt spaces. The second squared norm is bounded by $\sum_j\operatorname{Tr}\sigma_j(1-E_j)=\delta$. The first is bounded by
$$
 \sum_j w_j\min(1,\operatorname{Tr}P E_j)
 \le m/M+\epsilon .
$$
Use contractivity for the first bound in the minimum, and $\sigma_j\le w_j I$, $E_j^2\le E_j$ for the other. This estimate keeps rare-event probabilities at their original scale.

## Spectral tails from fixed orders

Sample a nonzero eigenvalue $p$ with probability $p$, including multiplicities. Let $Y=-\log p/\log L$. The scaled log moment generating function converges, for $s<1$, to
$$
 \lambda(s)=a[(1-s)^{-1}-(1-s)].
$$
For $a<x<2a$, $\Pr(Y\le x)=L^{-I(x)+o(1)}$. For $x>2a$ the same formula holds for $\Pr(Y\ge x)$. To verify it, choose $s=1-\sqrt{a/(x-a)}$ so $\lambda'(s)=x$ and $sx-\lambda(s)=I(x)$. Markov's inequality gives the upper bounds. Under the tilt by $L^{sY}$ divided by its expectation, both tails outside any fixed neighborhood of $x$ vanish by applying Markov at $s\pm h$ for small fixed $h>0$ and using differentiability of $\lambda$. Removing the tilt on a neighborhood of radius $b$ gives mass at least $L^{-I(x)-|s|b+o(1)}$ there. Center just inside the desired tail, then take the center to $x$ and $b$ to zero. In particular $Y\to2a$ in probability. Also $p_{\max}\le L^{-a+o(1)}$ by bounding $p_{\max}^q$ by the trace and taking arbitrarily large fixed $q$.

For the converse take $P$ selecting $Y\le x$ with $a<x<\min(R,2a)$. Its mass $p_*$ satisfies $m/M\le p_* L^x/M=o(p_*)$. Equation (3) gives $\epsilon+\delta\ge (1-o(1))p_*/2$. Let $x$ increase to $R$ for the stated exponent. This also excludes every $R$ above (2) by choosing $x$ below $2a$ with $I(x)<\gamma$. The argument works on subsequences with $\log_L M$ bounded below by such an $R$.

## A matching construction without communication

Measure the Schmidt indices on both sides and use the same deterministic map. Sort the atom weights in descending order and assign the next to a currently least-loaded bin. Write $T(p)$ for the unassigned mass just **before** assigning that atom, including it. The receiving bin's load after assignment is at most
$$
 (1-T(p))/M+p.
 \tag{4}
$$
Thus $T(p)\ge Mp$ prevents a new overload. Irrespective of $T$, assignments of atoms below $L^{-Q}$ leave their receiving bins at most $L^{-Q}$ above uniform. Total variation is the sum of positive excesses.

When $a<R<2a$, choose $R+I(R)<Q<2a$. This is possible since $R+I(R)=2a-2\sqrt{R-a}(\sqrt a-\sqrt{R-a})$. The total mass of atoms at least $L^{-Q}$ is $o(1)$. Among them atoms above $1/(2M)$ have total mass $L^{-I(R)+o(1)}$ by the tail estimate and continuity. All other atoms at least $L^{-Q}$ satisfy $T(p)\ge1/2\ge Mp$ for large $L$. Therefore the final excess is at most
$$
 L^{-I(R)+o(1)}+M L^{-Q}.
$$
This establishes the exponent with no disagreement.

For $R<a$ fix any $Q>2a$. We show $T(p)\ge Mp$ down to $L^{-Q}$. For $p\ge L^{-(2a-b)}$ with $0<b<a-R$, the remaining mass tends uniformly to one and $Mp\le L^{R-a+o(1)}$. For the remaining exponents $y=-\log_L p$ in $[2a-b,Q]$, put $J(y)=0$ up to $2a$ and $J(y)=I(y)$ above that point. Throughout the compact interval $y-R-J(y)>0$, since above $2a$ we have $y-I(y)=2\sqrt{a(y-a)}$. Cover it by finitely many subintervals $[u,v]$ so short that $J(v+h)<u-R$ for some small fixed $h>0$. At any assignment in such a subinterval, all atoms with $Y\ge v+h$ remain. Their mass is $L^{-J(v+h)+o(1)}$ (the same logarithmic statement follows by continuity at $2a$), exceeding $Mp\le L^{R-u+o(1)}$. Hence total excess is at most $M L^{-Q}$. Taking $Q$ arbitrarily large proves the assertion for every polynomial budget. The same greedy rule works for all $Q$.

Finally, to obtain **exactly uniform** labels, the referee alone randomly moves excess mass to deficient bins, changing the hidden label with probability equal to its original total variation. This costs only that probability in disagreement. Approaching (2) from strictly smaller powers and rounding down to dyadic alphabets completes the proof.

## Scope and reproducibility

The [fixed-budget result and proof](https://github.com/QingyunQian/OpenProblemHunter/blob/80ad2d5b61a3a0acf8721c5935a0c586dfd43688/problems/PC-003497-result/proof.md) give the $2a$ coefficient. The shrinking-budget calculation uses a rare-subspace converse and a tail estimate for sorted binning. Related settings include [intrinsic randomness](https://arxiv.org/abs/cs/0503089) and [error exponents for entanglement concentration](https://arxiv.org/abs/quant-ph/0206097). Here the size parameter is interval length in one state and the readouts are separate. This leaves the fixed-dimensional continuous latent-field explanation of [Ngampruetikorn et al.](https://arxiv.org/abs/2309.13898) open.

Run `python -B -I -X utf8 check.py` with NumPy. [Checks](check.py) test (3) on noncommuting POVMs, binning on a finite XX interval spectrum and the rate identities. [Output](check_output.txt) · [Research record](log.md).
