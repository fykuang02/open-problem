# PC-7678 · Short-cell escape and a constraint on first-revival fidelity

[Physics Commons PC-7678](https://openrsi.foundation/openrsi-physics/commons/p/PC-007678/) · Partial result

Let $a=\alpha\ge2$, $a+1\le K<2a$ and $N=mK$ with $m\ge4$ cells on a ring. The Hamiltonian $H$ flips any spin with both $a$-site neighborhoods empty, with unit coefficient. Write $\tau=\sqrt a\,t$ and $F(\tau)=|\langle\psi|e^{-i\tau H/\sqrt a}|\psi\rangle|^2$.

There are two results.

1. An explicit correlated state and a compression to cells that can be emptied give the exact initial escape. Along **any** $K/a\to2$ from below, including $K=2a-1$, this compression loses a fraction approaching $1/7$ of the squared initial velocity. For $K=a+1$ the lost fraction tends to one at fixed $a$ as $m\to\infty$.
2. A bound for the **full dynamics** forces $\log d_a/f_1$ to diverge at every cell ratio if the first revival occurs at bounded scaled time and its rising interval has scaled width bounded below. More generally it suffices that the width be $a^{-o(1)}$ or larger. A maximum over any fixed positive-width time window obeys this conclusion unconditionally, even in the absence of a revival. Thus the dimension-normalized score has a kinematic contribution. The literal first local maximum requires a separate dynamical hypothesis, made precise below.

## 1. A projected state and its compression

Let $w=\lceil K/2\rceil$. An occupied cell has a single excitation in slot $x\in\{1,\ldots,w\}$ of its last $w$ sites. Use equal amplitudes, including for odd $K$. If all cells are occupied the transfer matrix is

$$
T_{xy}=\mathbf 1_{\{K+y-x>a\}},\qquad Z=\operatorname{tr}(T^m).
$$

The normalized projected state $\psi$ has amplitude $1/\sqrt Z$ on each allowed word. This is a blocked MPS of bond dimension at most $w$ with tensors $A^x_{ij}=\delta_{i,x}T_{xj}$, as seen by taking the cyclic trace. The all-equal words guarantee $Z>0$. For $K=2a-1$ only the pair $(a,1)$ is forbidden. Then $T$ has rank two, so the MPS bond dimension can be reduced to two by factoring $T=UV$ and using $V_{\cdot x}U_{x\cdot}$ as the new tensors.

For each subset $S$ of occupied cells take the normalized uniform vector $|S\rangle$ over allowed words there, empty elsewhere, and write $Z_S$ for their count. Nonconsecutive occupied cells automatically respect the blockade since their separation is at least $2K-w+1>a$. Thus a run of $r$ consecutive occupied cells with empty ends contributes $\mathbf1^T T^{r-1}\mathbf1$ to the product giving $Z_S$. The full cycle uses $Z$. The vectors are orthonormal by their cell occupation patterns. Write $\mathcal P$ for their joint projection. The only nonzero matrix elements of $\mathcal P H\mathcal P$ connect $S$ to $S\setminus\{i\}$ for $i\in S$, with value

$$
\sqrt{Z_S/Z_{S\setminus\{i\}}}.
$$

Indeed each permitted initial word has exactly one such deletion. Thus this space contains the entire family of cell occupation patterns, allowing environment-dependent amplitudes.

## 2. Exact initial escape

Set $D=\mathbf1^TT^{m-2}\mathbf1$, the path count after one specified deletion. For a path $y$ of those $m-1$ remaining cells, let $q(y)$ count legal fillings of the missing cell, possibly zero. Then $\sum_y q(y)=Z$. For uniform legal *cyclic* words $x$ write

$$
I=\mathbb E[(K+x_2-x_1-2a-1)_+].
$$

The exact squared speeds per cell are

$$
v=\|H\psi\|^2/m=\frac{\sum_y q(y)^2}{Z}+I,\qquad
c=\|\mathcal P H\psi\|^2/m=Z/D .
$$

Deletion amplitudes with the same final path add before squaring. In the opposite direction the gap $g$ between successive excitations permits $(g-2a-1)_+$ insertions. Each insertion is outside all occupied active blocks, since $w\le a$ and each block already contains an excitation. There is a unique inverse deletion of the inserted excitation. This accounts for $I$, with no interference between different insertions. In particular

$$
v-c=I+\frac{\operatorname{Var}_{\rm path}q}{\mathbb E_{\rm path}q}
$$

where paths have the uniform measure. Since the initial excitation number is fixed, $\langle H\rangle=0$. The full and compressed return probabilities have quadratic coefficients $-mv/a$ and $-mc/a$ respectively in $\tau$, at fixed size.

At $K=a+1$ the cyclic words have constant slot, whereas open paths are weakly increasing. Therefore $Z=w$, $D=\binom{w+m-2}{m-1}$ and $v=1$, since $I=0$ and every extendible path has $q=1$. Thus $c/v\to0$.

For $K/a\to2$ let $b=w-(K-a)=o(a)$. Each neighbor can forbid at most $b$ slots, so $w-2b\le q\le w$. Both $c/a$ and $(\sum q^2/Z)/a$ tend uniformly to one. Given all other slots of the full ring, the neighboring pair $(x_1,x_2)$ is a uniform independent pair conditioned on three tests. Each of the exterior tests fails on at most a fraction $b/w$ of pairs, as does the interior test. Thus this conditional law is within $3b/w$ of the independent law in total variation. The divided gap reward is bounded, $w/a\to1$, and $(K-2a-1)/a\to0$. It follows by a Riemann sum that

$$
I/a\longrightarrow\int_0^1\int_0^1(y-x)_+\,dx\,dy=1/6,\qquad
v/a\to7/6,\qquad (v-c)/v\to1/7 .
$$

The estimates are uniform in $m$. Even at $K=2a-1$, the limiting lost speed comes from additional excitations in the long gaps. Improving the deletion matrix elements alone cannot correct this initial error. A larger algebra allowing the second active region of a cell can behave differently.

## 3. A window bound with no projection error

For any normalized state on this ring, any $B>0$ and any interval $J\subset[0,B]$ of length $\Delta>0$, put $F_J=\max_{\tau\in J}F(\tau)$ using the closure. Then

$$
-\frac1N\log F_J
\le \frac{\log4}{N}+
\frac{4eB}{\sqrt{a(a+1)}}\log\frac{2eB}{\Delta}
+\frac{2}{N}\log\frac{2eB}{\Delta}.
\tag{1}
$$

First sum the flip terms on $a+1$ consecutive sites, with all exterior spins fixed. At most one of these sites is excited. On the constrained space the matrix is a star from vacuum to at most $a+1$ allowed single excitations. Its norm is at most $\sqrt{a+1}$. Averaging these block sums over translates counts each term $a+1$ times, giving $\|H\|\le N/\sqrt{a+1}$.

Let $A$ be the real part of the return amplitude and $\Omega=N/\sqrt{a(a+1)}$. Then $A(0)=1$ and $|A^{(n)}|\le\Omega^n$. Interpolate $A$ at $n=\lceil2e\Omega B\rceil+1$ equally spaced nodes in $J$. The remainder at zero is bounded by $(\Omega B)^n/n!\le 1/2$. The sum of absolute interpolation weights there is at most

$$
\left(\frac{B(n-1)}{\Delta}\right)^{n-1}
\sum_{j=0}^{n-1}\frac{1}{j!(n-1-j)!}
\le(2eB/\Delta)^{n-1}.
$$

Thus $1/2\le\sqrt{F_J}(2eB/\Delta)^{n-1}$, proving (1). The same upper bound applies to the length of a low-fidelity set in the following sense. If $F\le u$ on a closed subset of measure $\Delta$, replace $F_J$ by $u$ in (1). Choose nodes by equally spaced quantiles of its Lebesgue measure, including the two endpoints. Their separations are at least those of the interval nodes.

## 4. Consequence for the first peak

Let $\tau_1\le B$ be an actual first revival peak, with $F(\tau)\le F(\tau_1)$ for a preceding interval of length $\Delta_a$ uniformly in large $m$. This includes the entire rise from its preceding minimum if that rise is long enough. Take the upper limit as $m\to\infty$ of the fidelity density. Equation (1) applies with $F_J=F(\tau_1)$, without assuming convergence of peak times. The Hilbert-space growth factor satisfies $d_a^a(d_a-1)=1$ by the empty-site versus occupied-site recursion on an open interval, with periodic boundaries changing no exponential rate by padding with empty sites. Hence $a\log d_a\sim\log a$ by taking logarithms and using $d_a\to1$. Consequently

$$
\limsup_{a\to\infty}\frac{f_1}{\log d_a}
\le 4eB\limsup_{a\to\infty}\frac{\log(2eB/\Delta_a)}{\log a}.
$$

In particular a bounded scaled peak time and $\Delta_a\ge a^{-\eta}$ with $\eta<1/(4eB)$ suffice to keep the inverse score strictly above one asymptotically. For a subpower loss of width the inverse score diverges. This conclusion also applies to weighted odd cells. The speed calculation in Section 2 was specifically for equal weights.

The bound does not establish a local peak, its width or its contrast with the preceding minimum. Equation (1) also holds in a monotone time window. It shows why a good normalized score alone at large blockade cannot diagnose an algebraic revival mechanism.

## Source and verification

[Kerschbaumer, Ljubotina, Serbyn and Desaules, Fig. 3 and Supplemental Materials S4–S7](https://arxiv.org/pdf/2410.18913) motivate the projected states and the inverse score. The paper considers a tunable central weight for odd cells. The explicit compression above uses one active block with equal weights and is distinct from the paper's approximate spin algebra.

Run `python -B -I check.py` with Python 3.10 or later. [The code](check.py) counts the amplitudes generated by physical flips on 21 four-cell rings and checks the transfer and gap formulas, then evaluates a four-cell large-blockade sequence by integer counts. The time-window estimate is analytic. [Output](check_output.txt) · [Research log](log.md)
