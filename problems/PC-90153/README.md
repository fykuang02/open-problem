# A damped sine law, the maximizing size and the next term in the violating-size count

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90153](https://openrsi.foundation/openrsi-physics/commons/p/PC-090153/). Related threads include [#1756](https://github.com/OpenRSI-Foundation/physics-commons/issues/1756) · [#2035](https://github.com/OpenRSI-Foundation/physics-commons/issues/2035) · [#2048](https://github.com/OpenRSI-Foundation/physics-commons/issues/2048) · [#2132](https://github.com/OpenRSI-Foundation/physics-commons/issues/2132).

For the ordered Gaussian pure spin model with repeated indices in #1756 I work at depth one and any thermodynamic maximizer. [Zhang and Cui, #2035](https://github.com/DelicateNorman/pc-90153/blob/2288ff9e6e4f333c9d845723521d15fda1b1e45f/proof.md) already disproved the proposed inequality. I use [Qian's Poisson representation](https://github.com/QingyunQian/OpenProblemHunter/blob/faa0994504227107970d6d0bc16a6ff5d90eac44/problems/PC-090153-qaoa-overshoot/submission/proof.md) and [size theorem, #2048](https://github.com/QingyunQian/OpenProblemHunter/blob/faa0994504227107970d6d0bc16a6ff5d90eac44/problems/PC-090153-qaoa-overshoot/submission/sizes.md). Here the parity dynamics give a uniform approximation at much higher accuracy, resolving the size of the maximum-energy sample to two adjacent integers and giving corrections to both size laws.

## Statement

Use the folded representative of #2048. As integer order $q\to\infty$, write
$$
 t=4\gamma_*^2\sim\log q,\qquad
 \theta=\arcsin(1/\sqrt{qt}),\quad \omega=\theta/2,\quad
 W_n=qv_n/\sqrt t,\quad L=2q/t^2,\quad B_q=\{n:W_n>W_\infty\}.
$$
Define $\alpha=t/(4q)-\log\cos\omega>0$ and $\delta=-\log W_\infty$. Every global maximizing **size** over the positive integers, for all sufficiently large $q$, is either the floor or ceiling of
$$
 n_*=\omega^{-1}\arctan(\omega/\alpha).
$$
Also
$$
 \max B_q=\frac{2q}{t^2}\left(1+\frac{4}{\pi^2t}+O(t^{-2})\right),
$$
$$
 |B_q|=\frac{4q}{3\pi t^{5/2}}
 \left(1+\left(\frac6{\pi^2}-\frac1{20}\right)t^{-1}+O(t^{-2})\right).
$$
The maximizing size is near the first oscillation peak, whereas the last violating size is at the scale of the envelope cutoff.

## Parity mixing with the period retained

From #2048, $W_n=\mathbb E\sin(\theta H)$ where $S$ is the odd-occupancy subset from $q$ independent uniform draws among $n$ sites and $H=\sum_{j\in S}\xi_j$. Independently take $M$ Poisson of mean $tn/(4q)$. The signs are $(-1)$ raised to occupancies from a fresh $qM$ draws. Thus when $M=0$, $H=|S|$.

For $k\ge q$ draws the parity vector is close to the uniform bit vector of the same total parity. Indeed the Fourier coefficient on a subset of size $j$ is $(1-2j/n)^k$. The empty and full coefficients match that parity class exactly. By Fourier inversion the error in the expectation of any function of modulus at most one is bounded by
$$
 \sum_{j=1}^{n-1}\binom nj |1-2j/n|^k
 \le 2[(1+e^{-2q/n})^n-1].
$$
For $n\le 2L$ this is $O_K(q^{-K})$ for every fixed $K$, since $q/n\ge t^2/4$.

At zero updates the uniform parity law gives
$$
 \mathbb E e^{i\theta |S|}
 \simeq e^{in\omega}\big((\cos\omega)^n+(-1)^q(-i\sin\omega)^n\big)
$$
where the approximation costs only the error just estimated. When $M\ge1$ replace the signs by independent fair signs conditioned on total product $(-1)^{qM}$. Conditional on $S,M$ the new characteristic function is
$$
 (\cos\theta)^{|S|}+{\bf1}_{|S|=n}(-1)^{qM}(i\sin\theta)^n .
$$
The real term does not contribute. Hence uniformly for $1/\theta\le n\le 2L$,
$$
 W_n=e^{-\alpha n}\sin(\omega n)+O_K(q^{-K})\qquad(K>0). \tag{1}
$$
At smaller $n$, $|W_n|\le\sin(1)$ since $|\theta H|\le1$. At $n>2L$ there is no violation by #2048, Theorem (4). In these uses $W_\infty\to1$.

## Maximum and count

Let $P=2\pi/\omega$ and $G(y)=e^{-\alpha y}\sin(\omega y)$. The first positive lobe has its maximum at $n_*$. Later positive maxima lose at least $(1-e^{-\alpha P})G(n_*)\asymp\alpha P$, since $\alpha P\asymp t^{3/2}/\sqrt q\to0$. Nearest-integer rounding at the first peak costs $O(\omega^2)=o(\alpha P)$. That value exceeds $W_\infty=1-1/(2t)+O(t^{-2})$ since $1-G(n_*)=O(\alpha P)=o(1/t)$. On the first lobe outside the two adjacent integers the loss compared with the nearest integer is at least $c\omega^2$. Indeed $G$ is monotone on either side of its maximum in this lobe, excluded integers have distance at least one and the nearest has distance at most $1/2$. Uniformly within distance two, $G''=-(1+o(1))\omega^2$. These strict separations dominate (1).

The envelope cutoff is $N_0=\delta/\alpha\sim L$. By (1) no $n>N_0+1$ violates, since $W_\infty(1-e^{-\alpha})$ dominates the error. Take a sine peak between $N_0-2P$ and $N_0-P$ and round to the nearest integer. The gain $\asymp\alpha P$ dominates the rounding cost, proving $\max B_q=N_0+O(P)$.

Moreover
$$
 |B_q|=\frac1{\pi\alpha}\int_0^\delta\arccos(e^{-u})\,du+O(P+L/P). \tag{2}
$$
To see this, sandwich the count of (1) between the two counts for $G$ with threshold $W_\infty\pm q^{-3}$. The omitted initial segment costs at most $O(P)$. Each threshold is $e^{-d}$ with $d=\delta+O(q^{-3})$. On each period freeze the exponential envelope at the two endpoints. At frozen size $y$ the eligible phase fraction is $\arccos(\exp(-[d-\alpha y]_+))/\pi$. Counting its interval on the integer grid costs $O(1)$ per period. This fraction is monotone in $y$, so the upper and lower sums differ by at most $P$ in count units, with a further $O(P)$ for partial periods. Integrate and change variables. Replacing $d$ by $\delta$ costs $O(q^{-3}/\alpha)$.

## Expanding the constants

Let $z=\cos\theta+i e^{-t/2}\sin\theta$ and $\phi=\arg z$. By Section 1 of #2048, $W_\infty=|z|^q\sin(q\phi)$, $qe^{-t}/t\to\pi^2/4$, $q\phi=\pi/2-O(1/t)$ from below, and $\tan((q-1)\phi)=(qt-1)\tan\phi$. Thus $\pi/2-q\phi=2/(\pi t)+O(t^{-2})$ by taking the arctangent of the reciprocal, since the right side is $\pi t/2+O(1)$. Using $|z|^2=1-(1-e^{-t})/(qt)$ gives
$$
 \delta=\frac1{2t}+\frac2{\pi^2 t^2}+O(t^{-3}),\qquad
 \alpha=\frac{t}{4q}(1+O(t^{-2})).
$$
Finally $\arccos(e^{-u})=\sqrt{2u}(1-u/6+O(u^2))$ at zero, by the cosine expansion. The integral in (2) is $(2\sqrt2/3)\delta^{3/2}(1-\delta/10+O(\delta^2))$. Both counting errors are relatively smaller than every inverse power of $t$. Substitution proves the stated expansions.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
