# A smaller logarithmic loss in the return tail and a cut moment criterion

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91588](https://openrsi.foundation/openrsi-physics/commons/p/PC-091588/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

For the rooted induced component in [Li's proposal #15773](https://github.com/OpenRSI-Foundation/physics-commons/issues/15773) I obtain
$$
 \Pr(n p^H_{2n}>Ct)\le \frac{C[1+\log\log(e+t)]}{t},\qquad t\ge1.
 \tag{1}
$$
In particular, for every $\epsilon>0$,
$$
 \sup_{n\ge1}\mathbb E\frac{np^H_{2n}}{[\log(e+np^H_{2n})]^{1+\epsilon}}<\infty .
$$
I also reduce the first-moment upper bound to a logarithmic integrability condition on **one scale at a time** below. I have not proved this condition. The uniform first moment itself remains open.

I use [Li, Liu and Peres, §4.2](https://arxiv.org/pdf/2611.34095), abbreviated LLP. Their (4.29) has $(\log(2+t))^{3/2}$ in place of the numerator in (1). The change here is to separate the radius used for volume averaging from the diameter at which the energy bound replaces the Laplacian bound.

## Cut quantities

Work in dimension six with all induced edges. Write $Q_R(y)$ for the lattice box in sup norm and $V_R(y)=|H\cap Q_R(y)|$. Use $\pi(y)=\deg_H(y)$, $P$ for the walk transition, $L=I-P$, and $\mathcal E(h)=\langle h,Lh\rangle_\pi$. For finite connected $A$ use the cut weight $w_A$ of LLP Lemma 4.2, the conditional probability given the induced graph that the forest inside $A$ is connected with exactly one exiting forest edge, divided by the number of exiting induced edges. For finitely supported $h$ put $\nu(A)=\sum_{z\in A}\pi(z)Lh(z)$. LLP (4.10)–(4.11) give
$$
 h(y)-h(x)=\sum_A w_A(1_A(y)-1_A(x))\nu(A),\qquad
 \sum_A w_A\nu(A)^2=\mathcal E(h).
$$
For $s=1,2,4,\ldots$ let $\mathcal A_s(y)$ consist of cuts containing $y$ with $s\le\operatorname{diam}_\infty A<2s$, including singletons at $s=1$. Define
$$
 C_s(y)=\sum_{\mathcal A_s(y)}w_A,\quad
 U_s(y)=\sum_{\mathcal A_s(y)}w_A\pi(A),\quad
 B_s(y)=\sum_{\mathcal A_s(y)}w_A\sqrt{\pi(A)}.
$$
Let $W_R(y)$ sum weights of cuts containing $y$ of diameter greater than $R$ missing at least one point of $H\cap Q_R(y)$. The proof of LLP Lemma 4.4 gives
$$
 \mathbb E C_s(o)\le C,\quad \mathbb E U_s(o)\le Cs^4,\quad
 \mathbb E B_s(o)\le Cs^2,\quad \mathbb E W_R(o)\le C.
 \tag{2}
$$
Indeed their shells use maximum distance from $y$, between half the diameter and the diameter. Our shell is covered by at most two of theirs. The volume estimate there applies since $\pi(A)\le12|A|$ and $B_s^2\le C_s U_s$.

## A two-radius inequality

At each vertex $y$, split the dyadic shells $s\le R$ into two classes, using any translation-covariant rule. Sum $B_s$ for the first class to obtain $B(y)$. Sum $C_s$ for the second and add $W_R(y)$ to obtain $D(y)$. For $x\in H\cap Q_R(o)$,
$$
 |h(o)-h(x)| \le [B(o)+B(x)]\|Lh\|_\pi+
 \sqrt{D(o)+D(x)}\sqrt{\mathcal E(h)} .
$$
Indeed each separating cut is charged to its unique contained endpoint. Use $|\nu(A)|\le\sqrt{\pi(A)}\|Lh\|_\pi$ in the first class and Cauchy–Schwarz over all remaining cuts. Any cut in a shell $s>R$ is covered by $W_R$.

Write $\overline f$ for the uniform average over $H\cap Q_R(o)$. Squaring and averaging yields
$$
 n p^H_{2n}\le C\left[\frac n{V_R(o)}+\frac{B(o)^2+\overline{B^2}}n+
 D(o)+\overline D\right]. \tag{3}
$$
To verify this, put $h=((I+P)/2)^nf$ with $\|f\|_\pi=1$ and finite support. Spectral calculus gives $\|h\|_\pi\le1$, $\|Lh\|_\pi\le C/n$, $\mathcal E(h)\le C/n$. The averaged $h(x)^2$ is at most $1/V_R(o)$. Optimize over $f$ to get the lazy $2n$-step return divided by $\pi(o)$ on the left before multiplying by $n$. The lazy return dominates half the original even-time return by binomial expansion, since even-time returns decrease. The same proof works if averaging over any subset of at least half the vertices, increasing the first term by at most two. As in LLP Lemma 4.5, $\mathbb E\overline f\le C\mathbb Ef(o)$ for nonnegative covariant $f$: exchange sender and recipient by mass transport and partition senders in the radius-$R$ box into boundedly many cells of diameter at most $R$. Within each cell the sum of reciprocal-volume weights from same-component senders is at most one.

## Tail improvement

It suffices to consider $1\le t\le n$. Take
$$
 S=(n/t)^{1/4},\qquad R=\lceil K S[\log(e+t)]^{3/4}\rceil .
$$
The LLP volume lower tail (Lemma 2.13 and wired comparison) gives $\Pr(V_R(o)< n/t)\le Ct^{-2}$ for fixed sufficiently large $K$. Use first class $s\le S$ and second class $S<s\le R$. By (2),
$$
 \mathbb E B(o)\le CS^2,\qquad
 \mathbb E D(o)\le C(1+\log(R/S)).
$$
Mark vertices where $B>\sqrt{nt}$ or $D>t$. Markov's inequality bounds the probability of a marked origin by $C(1+\log(R/S))/t$. Mass transport gives the same bound up to constants for more than half the box being marked. On the remaining event with sufficient volume use the subset version of (3) on unmarked vertices. This proves (1). The logarithmically weighted expectation follows by summing over dyadic values of $np^H_{2n}$, using $\sum_{j\ge1}(1+\log j)j^{-1-\epsilon}<\infty$.

## A sufficient condition for the endpoint

Set $R=\lceil n^{1/4}\rceil$ and place $s$ in the first class at $y$ exactly when $C_s(y)\le(R/s)^2$. By the triangle inequality in $L^2$ and (2),
$$
 \|B(o)\|_2\le\sum_{s\le R}(R/s)\sqrt{\mathbb E U_s(o)}
 \le CR^2.
$$
Taking expectations in (3), using mass transport and the same volume lower tail integrated for the reciprocal volume, proves
$$
 n\mathbb E p^H_{2n}\le C\left(1+\sum_{s\le R}
 \mathbb E[C_s(o)\,1_{\{C_s(o)>(R/s)^2\}}]\right).
$$
In particular it would suffice that $\sup_s\mathbb E[C_s(o)\log^{1+\epsilon}(e+C_s(o))]<\infty$ for some $\epsilon>0$, by summing the resulting inverse powers of $1+\log(R/s)$. Even uniform integrability of these shell weights would yield $o(\log n)$ for the normalized mean by splitting the last sum at $R/s$ fixed and then sending that cutoff to infinity. The first-moment bounds (2) alone supply neither integrability hypothesis.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
