# A lower bound and a one-sided saturation test for kicked Ising entanglement

[Physics Commons PC-14682](https://openrsi.foundation/openrsi-physics/commons/p/PC-014682/) · Partial result

Use the specified independent Haar spins, static independent Gaussian fields and natural logarithms. For a single cut in the infinite chain, I obtain

$$
0.41175 < v_* \le \liminf_{t\to\infty}\frac{\mathbb E S(t)}{t}
\le \limsup_{t\to\infty}\frac{\mathbb E S(t)}{t} \le \log 2 .
$$

The lower bound is uniform even at **fixed arbitrary fields**. For the Gaussian ensemble the question of saturation reduces to an explicit binary distinguishability test on a single half. All the averages below are at finite time first. The test has not been shown to vanish, and the existence or value of the limiting velocity remains open.

## 1. Cutting the dynamics into two instruments

Let $U_0=U_A\otimes U_B$ be one period without the cut bond. Number sites on either side $1,2,\ldots$ going away from the cut. In the interaction picture with respect to $U_0$, the $n$th cut gate is

$$
(I-i E_{A,n}\otimes E_{B,n})/\sqrt2,\qquad
E_n=U_{\rm half}^{-(n-1)} Z_1 U_{\rm half}^{n-1}.
$$

The bond can be placed first in each period since all diagonal terms commute. For $n\ge2$,

$$
E_n=C_n\otimes Z_n,\qquad C_n^2=I,\quad C_n=C_n^\dagger,\quad
\{C_n,Z_{n-1}\}=0 ,
$$

where $C_n$ acts on the inner $n-1$ spins. Indeed $E_1=Z_1$. Backward conjugation by the kick rotates the terminal $Z$ to a transverse Pauli. Conjugation by all internal diagonal terms preserves its anticommutation with the terminal $Z$. The exterior bond rotates such an anticommuting operator by multiplication by $\pm i Z_n Z_{n+1}$, appending exactly one $Z$. This proves the recursion. Thus $t$ sites on each side suffice, without any large-system approximation.

Put $D=2^t$. For the input spinors $a$ on one side define a matrix with $D$ columns

$$
V_a(:,\eta)=E_t^{\eta_t}\cdots E_1^{\eta_1}|a\rangle,\qquad
\eta\in\{0,1\}^t.
$$

Always $\operatorname{tr} V_a^\dagger V_a=D$. Furthermore $\mathbb E_a V_a^\dagger V_a=I$. Indeed the mean input density is $I/D$, and the overlap of different histories contains a single traceless $Z$ at the site of the latest differing bit once common later gates cancel. This identity holds at fixed disorder. Thus averaging the maps $X\mapsto V_a X V_a^\dagger$ is trace preserving.

The two-sided wave function, up to local unitaries, is $(V_a\otimes V_b)|\Phi\rangle$ for the maximally entangled vector $\Phi=D^{-1/2}\sum_\eta(-i)^{|\eta|}|\eta,\eta\rangle$. Here $V_b$ uses the other half's fields. Every branch is normalized by the original unitary construction.

Let $s_A(t)=\mathbb E_a S(V_aV_a^\dagger/D)$, and similarly for $B$. For each field realization the two-sided mean $s(t)$ satisfies

$$
s_A(t)+s_B(t)-\log D \ \le\ s(t)\ \le\ \min(s_A(t),s_B(t)). \tag{1}
$$

For the upper bound, fixing $a$ and averaging $b$ gives the first side's reduced state $V_aV_a^\dagger/D$. Use entropy concavity. For the lower bound, after just the $A$ instrument the other side's ensemble indexed by $a$ has average $I/D$ and Holevo information $\log D-s_A(t)$. Now apply its instrument, keeping the classical label $b$. The conditional label density is one for every $a,b$ relative to the input product law, by branch normalization. Hence the output Holevo information is $s_B(t)-s(t)$ by the chain rule, since the conditional mean over $a$ is $V_b V_b^\dagger/D$. Information cannot increase under this channel. Equivalently the argument uses monotonicity of relative entropy integrated over $a$ and a channel with a classical output register, so no differential entropy of outcomes is needed.

## 2. Reading the last two spins

Write $\rho_n=V_a V_a^\dagger/2^n$ at depth $n$, with the first $n$ inputs, and $\pi_n=|a_n\rangle\langle a_n|$. Earlier histories do not touch the newly added spin. The last column split gives

$$
\rho_n=\tfrac12\big(\rho_{n-1}\otimes \pi_n+
 C_n\rho_{n-1}C_n\otimes Z_n\pi_n Z_n\big).
$$

Thus $S(\rho_n)-S(\rho_{n-1})$ is the Holevo information of an equiprobable bit. Put $r_j=\langle a_j|Z|a_j\rangle$ and let $h(x)$ denote binary entropy of $(1+x)/2$. The first increment is $h(r_1)$. For $n\ge2$ measure $Z_{n-1}$, discard everything earlier, and keep the newly added spin quantum. The previous frontier has bias $r_{n-1}$ since its last bit only applied a $Z$ to that spin. The two new branches have opposite biases by anticommutation. The measured outcome carries $\log 2-h(r_{n-1})$ about the bit. The two posterior distributions have opposite biases of magnitude $|r_{n-1}|$. In each outcome the two possible new-spin states are pure and have absolute overlap $|r_n|$. Their mixture has eigenvalue difference $\sqrt{1-(1-r_{n-1}^2)(1-r_n^2)}$ by its determinant. Consequently data processing gives

$$
S(\rho_n)-S(\rho_{n-1})\ge
\log2-h(r_{n-1})+h\left(\sqrt{1-(1-r_{n-1}^2)(1-r_n^2)}\right).
$$

The $r_j$ are independent uniform variables on $[-1,1]$, with $\mathbb E h(r_j)=1/2$. Define

$$
I_*=\int_0^1\int_0^1 h(\sqrt{x^2+y^2-x^2y^2})\,dx\,dy,\qquad
v_*=\log 2-1+2I_* .
$$

Summing both halves and using (1) gives the finite-time bound

$$
1-\log2+(t-1)v_* \le s(t)\le 1/2+(t-1)\log2 .
$$

For certification, $h(z)=\log2-\sum_{i\ge1}z^{2i}/[2i(2i-1)]$ by integration. With $M_i=\mathbb E(x^2+(1-x^2)y^2)^i$ for independent unit uniforms, expand in the binomial index $k$. The $k=0$ term is $1/(2i+1)$ and the ratio of successive terms, from $k-1$ to $k$, is

$$
\frac{2(i-k+1)}{2(i-k+1)-1}\frac{2k-1}{2k+1}
$$

by the elementary beta integral. After $N$ terms the omitted sum is at most $M_{N+1}/(2N)$ by monotonicity and $1/[2i(2i-1)]\le 1/[2i(2i-2)]$ for $i>1$. Using $\sum_{i=1}^N 2^{-i}/i$ as a lower bound on $\log 2$, the rational check at $N=256$ yields $v_*>0.41175$.

## 3. When does the rate saturate?

Define a single-half root fidelity before appending site $n$ by

$$
f_n=\|\sqrt{\rho_{n-1}} C_n\sqrt{\rho_{n-1}}\|_1,\qquad n\ge2.
$$

For the field ensemble in the problem, the desired limit exists and equals $\log2$ **if and only if**

$$
\lim_{t\to\infty}\frac1t\sum_{n=2}^t \mathbb E f_n^2=0 . \tag{2}
$$

To prove this, the two states of the binary ensemble in Section 2 have root fidelity $u=|r_n|f_n$. Their deficit $\ell_n$ from one bit in nats satisfies

$$
u^2/2\le\log2-h(u)\le\ell_n\le h(1-u).
$$

For the lower bound, purify with mutual overlap $u$ by the polar decomposition (Uhlmann's theorem). The Holevo information of the purifications is $h(u)$ and tracing out cannot increase it. The series above gives the quadratic bound. For the upper bound, the Helstrom decision error is at most $u/2$ by the trace-distance and fidelity inequalities. The conditional entropy of a bit given this decision is at most the entropy of its error indicator. Measuring cannot reduce the bit's conditional entropy below its quantum value.

Now $\mathbb E u^2=\mathbb E f_n^2/3$ because $C_n$ uses the fields but no new input spin. Thus a vanishing mean deficit requires (2). Conversely (2) forces the averaged upper bound to vanish by Cauchy–Schwarz and continuity and concavity of $h(1-u)$. Finally (1) sandwiches the two-sided averaged deficit between the one-sided deficit and twice that deficit by identical distribution of the halves. This proves the criterion. It does not assume independence of gates across time.

## Context and checks

[Separating states in kicked Ising dynamics](https://arxiv.org/pdf/1812.05090) provide the maximal benchmark. [Generic states in dual-unitary circuits](https://arxiv.org/pdf/2208.00030) and the [space-time duality review](https://arxiv.org/pdf/2505.11489) motivate separating the randomness of inputs from that of the dynamics. The two instruments here use only the input ensemble as randomness at fixed fields. The entropy inequalities used are the standard Holevo data-processing inequality, Uhlmann's fidelity theorem and the Helstrom and Fuchs–van de Graaf bounds.

Run `python -B -I check.py` with Python 3.10+ and NumPy. [The check](check.py) certifies the constant by fractions, verifies the frontier algebra and compares with direct evolution through five kicks. It separately averages over a product of local two-element orthogonal ensembles for (1), which needs only the mean maximally mixed input and independent halves. This last check is not a Haar estimate of the rate. [Output](check_output.txt) · [Log](log.md)
