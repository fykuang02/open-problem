# A lattice local limit for hierarchical mirror conductance

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI Codex assisted with research, derivation, writing and checks.

[PC-91585](https://openrsi.foundation/openrsi-physics/commons/p/PC-091585/) · [Work summary](log.md) · [Python check](check.py) · [Recorded output](check_output.txt)

**Extension of the mean law.** Let $\mu_n=\mathbb E C_n$ and $g$ be the centered Gaussian density with variance $2/3$. For every fixed positive even start in the proposed two-dimensional model,
$$
 \sup_{k\in2\mathbb Z}\left|
 \frac{\sqrt{\mu_n}}2\Pr(C_n=k)-g\left(\frac{k-\mu_n}{\sqrt{\mu_n}}\right)\right|
 =O_A(n^{-1/2}).
$$
For every fixed dimension $d\ge3$ of the same hierarchy the left hand side tends to zero. In particular the centered variables on the square-root mean scale converge to that Gaussian. No assertion about the ordinary lattice mirror model is intended.

The prediction and model are due to [Lefevere and Tasaki](https://arxiv.org/abs/2602.07988v5). The mean and variance in dimension two are already treated by [Soga #15851](https://github.com/OpenRSI-Foundation/physics-commons/issues/15851), [Qian #15853](https://github.com/OpenRSI-Foundation/physics-commons/issues/15853) and [Polikarpova #15892](https://github.com/OpenRSI-Foundation/physics-commons/issues/15892), all under review at comparison time. For $d=2$ I take $\mu_n\sim n/12$ as input from those manuscripts, for example [Theorem 1 of the last](https://github.com/polioyster-ux/PC-91585/blob/8e1913f21f2c0f37a2e6bbfb44fcb92b5b7beef8/Article.tex). No finite escape certificate is rechecked here. For $d\ge3$ use the positive exponential mean asymptotic of [Lefevere and Madrid, §§2–3](https://arxiv.org/abs/2612.17868v1). Their central limit question motivates this extension.

## Conditional smoothing

Write $q=2^{d-2}$, and take $2q$ copies on each side. Conditional on pool sizes $L=2l,R=2r$, assume $l\le r$ by symmetry, and put $G=C_{n+1}$. The probability generating polynomial of $G/2$ is proportional to
$$
 \sum_{j=0}^l\frac{(-l)_j(-r)_j}{(1/2)_j j!}x^j
 =(1-x)^l\frac{l!}{(1/2)_l}
 P_l^{(-1/2,r-l)}\left(\frac{1+x}{1-x}\right).
$$
Counting the crossing endpoints and their bijections gives the left side. The right follows by expanding the Jacobi polynomial or by Pfaff's transformation. Its $l$ zeros are negative by Jacobi orthogonality on $(-1,1)$ before changing variables. Thus conditionally $G$ is twice a sum of independent Bernoulli variables, including the constant zero case.

Suppress $n$, prime next-generation quantities, and write $S=L+R$, $B=((L-R)^2-1)/(S-1)$. The elementary matching identities from the cited papers are
$$
 f=\mathbb E_*G=(S+1-B)/4,\qquad w=\operatorname{Var}_*G=2f(f-1)/(S-3).
$$
Here the star conditions on both pools. The size-bias coupling of Lefevere and Madrid, Theorem 4.5, also given for dimension two in #15892, bounds the size-biased increment by two in absolute value. Hence $\mathbb E(C_n-\mu)^2\le2\mu$ and $\mathbb E(C_n-\mu)^4=O(\mu^2)$ as $\mu\to\infty$ by applying size bias to the centered first and third powers and subtracting the corresponding mean terms.

Let $E$ be the event that both pools lie between $q\mu$ and $3q\mu$. Then $\Pr(E^c)=O(\mu^{-2})$. On $E$, $B^2\le C(1+(L-R)^4)/\mu^2$. On the complement use $|B|\le S+2$ and Cauchy–Schwarz on $(S-4q\mu)^2$. Thus $\mathbb E B^2=O(1)$, $\mu'=q\mu+O(1)$, and
$$
 w\asymp\mu\ \text{on } E,\qquad
 \mathbb E|w-\mu'/2|=O(\sqrt\mu).
$$
Indeed on $E$ substitution gives $w=S/8+O(1+|B|)$, and globally $w\le C(1+S)$.

## A Fourier contraction

Let $\phi_n$ be the characteristic function of $(C_n-\mu)/\sqrt\mu$, $a=\sqrt{\mu/\mu'}/4$ and $\gamma(t)=e^{-t^2/3}$. Uniformly on $|t|\le\pi\sqrt{\mu'}/2$,
$$
 |\phi_{n+1}(t)-e^{-t^2/4}\phi_n(at)^{4q}|
 \le C\mu^{-1/2}(t^2+|t|^3)e^{-ct^2}
       + C\mu^{-2}\min(1,t^2). \tag{1}
$$
Here are details of the estimates.

* Conditional on $E$ and the pools, the characteristic function of $(G-f)/\sqrt{\mu'}$ differs from $e^{-wt^2/(2\mu')}$ by at most $C\mu^{-1/2}|t|^3 e^{-ct^2}$. Indeed put $u=t/\sqrt{\mu'}$. A single centered doubled Bernoulli factor with variance $v$ has modulus $\sqrt{1-v\sin^2u}$. By Taylor's formula its difference from $e^{-vu^2/2}$ is at most $Cv|u|^3$. Telescope the products, bounding the other factors by $\exp(-c(w-1)u^2)$ since $|u|\le\pi/2$.
* Replacing the conditional Gaussian by $e^{-t^2/4}$ costs $O(\mu^{-1/2}t^2e^{-ct^2})$ in expectation on $E$. On $E^c$ compare directly with this last Gaussian. Centering bounds the pointwise error by $C\min(1,(1+w/\mu')t^2)$ and $\mathbb E[(1+w/\mu')1_{E^c}]=O(\mu^{-2})$ by the fourth moment and Hölder.
* The remaining phase is that of $U+V$ with $U=(S-4q\mu)/(4\sqrt{\mu'})$ and $V=-(B-\mathbb E B)/(4\sqrt{\mu'})$. Replacing it by the phase of $U$ costs at most $t^2(\mathbb E V^2/2+\mathbb E|UV|)=O(t^2/\sqrt\mu)$ in the modulus of the expectation over both pools, using $\mathbb E V=0$. This is multiplied by $e^{-t^2/4}$. Independence gives (1).

Put $D_n=\sup_{t\ne0}|\phi_n(t)-\gamma(t)|/t^2$, finite by centering. Replacing $\phi_n$ by $\gamma$ on the right side of the approximation costs at most $4q a^2 t^2 D_n e^{-t^2/4}$. Also $4qa^2=1/4+O(\mu^{-1})$, so the resulting Gaussian differs from $\gamma(t)$ by $O(\mu^{-1}t^2e^{-ct^2})$. Outside the indicated interval the quotient defining $D_{n+1}$ is $O(1/\mu)$. Thus eventually
$$
 D_{n+1}\le D_n/2+C/\sqrt{\mu_n}.
$$
It tends to zero, with rate $O(n^{-1/2})$ for $d=2$ by geometric summation. In (1) all comparison errors integrate on the indicated interval to $O(D_n+\mu_n^{-1/2})$, and the Gaussian tail beyond it is exponentially small. Fourier inversion on the span-two lattice gives the claimed uniform local limit. The weak limit also follows immediately from $D_n\to0$.

The exact check compares counts with the hypergeometric and Jacobi expressions and tests the conditional moments. It does not simulate rare tails or certify the prior growth argument.
