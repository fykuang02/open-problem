# PC-11799 · A finite-block criterion and converse for Haar operator-norm cones

## Statement

Let $N_t(x)$ be the operator norm in the question, for fixed nonzero traceless norm-one $W,V$. Define

$$
c_*=\inf\{v\in[0,1]:\sup_{|x|>vt}\mathbb E N_t(x)\le C e^{-\gamma t}
\ \text{for some } C,\gamma>0\}.
$$

Changing to any positive fixed moment gives the same $c_*$ by boundedness and Jensen. The speed is for **uniform exponential** suppression. Let $H_t(d)$ denote the supremum of half the commutator norm when the input and output can be arbitrary norm-one operators supported respectively in $(-\infty,0]$ and $[d,\infty)$, for a draw of the circuit. Local operators of arbitrarily large finite support suffice. Write $h_t(d)$ for its expectation maximized over the two start matchings and the two directions (coordinates always increase toward the output).

The following implications hold for any $0\le v<u<1$, with $\theta=(u-v)/(1-v)$ and $b=\tfrac12\theta(1-\theta)^{(1-\theta)/\theta}$.

* **One successful finite block certifies exponential decay.** If for even a single $n\ge1$ one has $h_n(\lfloor vn\rfloor+1)<b$, then $c_*\le u$. A finite-dimensional upper test in terms of the prescribed single-site commutator appears below.
* **Every-scale converse.** If $u<c_*$ then for every $n$ some alignment has $H_n(\lfloor vn\rfloor+1)\ge b/2$ with probability at least $b/2$. In particular at some $|x|\ge\lfloor vn\rfloor$ one has $\mathbb E N_n(x)\ge C(q,W,V)b/(n+1)^2$. Thus even $o(t^{-2})$ uniform decay in the exterior of each larger cone implies exponential decay there after any further widening.
* **Exact variational characterization.** The optimal speed is the infimum of finite-block pressure bounds. A tilted pressure also gives sharp annealed decay exponents in shrinking **macroscopic windows** at its exposed velocities.

These results address the gap between the inner and outer bounds in [#3723](https://github.com/OpenRSI-Foundation/physics-commons/issues/3723). In particular the threshold for order-one influence **between halves with nonvanishing probability** is exactly $c_*$. This does not locate $c_*$ relative to $v_B$ beyond prior bounds. The individual-site converse is polynomial and cannot imply order-one propagation on a single ray. Compare the operator-norm question in [Nahum, Vijay and Haah](https://arxiv.org/abs/1705.08975) and the typicality question in [von Keyserlingk et al.](https://arxiv.org/abs/1705.08910).

## 1. Independent blocks

Take forward Heisenberg layers in the order in which they act on the observable. Reversing a finite brick just selects a start matching. For a cut $j$ let $P_j$ trace out the sites strictly to its right with normalized trace, tensoring the identity back. On a finite support it is averaging over right unitaries. With $A$ any left input contraction and $A'$ its image after $n$ layers,

$$
\|A'-P_{d-1}A'\|\le 2 H_n(d).
$$

Both terms are supported through $n$ when $d\le n+1$. The core $P_{d-1} A'$ has norm at most one and stops at $d-1$. Applying the remaining $m$ layers to this decomposition gives

$$
h_{n+m}(x)\le h_m(x-d+1)+2h_n(d)\,h_m(x-n).
\tag{1}
$$

Indeed the supremum of a product is bounded by the product of the two suprema and the latter refer to independent blocks. No independence between choices of inputs is required. The bound is valid with arbitrary unused sites on either side.

Set $D=\lfloor vn\rfloor$, $d=D+1$ and $z=2h_n(d)$. For $t=kn+r$, $0\le r<n$, iteration of (1) and the strict causal cutoff give

$$
h_t(x)\le\sum_{j=0}^k {k\choose j} z^j\,
{\bf1}_{x\le kD+j(n-D)+r}.
$$

For $x>ut$ only $j\ge k\theta-O(1)$ can contribute, since $(un-D)/(n-D)\ge\theta$. Bounding the sum by the exponential tilt $(1+ze^s)^k e^{-s k\theta+O(s)}$ with $e^s=\theta/((1-\theta)z)>1$ gives exponential base

$$
\frac{z^\theta}{\theta^\theta(1-\theta)^{1-\theta}}<1
$$

precisely for $z<2b$ (zero is immediate). The same bound for single sites follows from $N_t(x)\le2H_t(|x|)$. In the converse direction $0\le H\le1$ and $\mathbb E H\ge b$ imply the stated probability lower bound. Above $c_*$ the half commutator itself decays exponentially by the next section. Hence this half-to-half threshold has no polynomially decaying intermediate interval.

## 2. From halves to the specified probes

For fixed sites $i,j$ write $C_{ij}$ for the single-site supremum of half the commutator over unit inputs and outputs. For $d\ge1$,

$$
H_t(d)\le4\sum_{i\le0,\ j\ge d,\ j-i\le t} C_{ij}.
\tag{2}
$$

To see this, propagate an arbitrary right operator backwards. Its distance to its trace over all input sites $i\le0$ is at most the sum of its distances to the individual site traces, by telescoping commuting contractions. Each is bounded by the supremum of commutators with a single-site unitary. Bring that unitary forward and repeat the trace estimate over sites $j\ge d$. Each remaining single-site commutator is at most $2C_{ij}$. The inequality $\|[A,B]\|/2\le\|A\|\|B\|$ accounts for the other factors. Locality makes the sum finite.

For $t\ge1$ the expected $C_{ij}$ is bounded by a constant times the expected prescribed $N_t(j-i)$ in the translated matching. Here is one explicit constant. With normalized Hilbert–Schmidt inner product, put $w=\tau(W^\dagger W)$, $z_0=\tau(V^\dagger V)$, $D_q=q^2-1$. The unitary conjugates $W_U$ satisfy

$$
X-\tau(X)I=(D_q/w)\int W_U\,\tau(W_U^\dagger X)\,dU.
$$

Indeed the adjoint representation on traceless matrices is irreducible (diagonal phases isolate off-diagonal matrix units, permutations and two-level rotations generate the rest). Schur averaging and the trace give the identity. For contractions the coefficient is at most $\sqrt w$ before multiplication by $D_q/w$. Apply this representation at both ends, take norms inside the integrals, and use local Haar invariance of the first and last gates. This gives

$$
\mathbb E C_{ij}\le D_q^2\,\mathbb E N_t(j-i)/(2\sqrt{w z_0}).
$$

For one layer the two invariances are left and right invariance of the same gate if the sites are paired. Start-matching differences can be removed by translating the circuit to put the initial site at 0 or its partner, then swapping the input within its first Haar gate. This changes the output displacement by at most one. Reflection may change its sign. Therefore for the fixed circuit convention

$$
h_t(d)\le\frac{2D_q^2}{\sqrt{w z_0}}\sum_{\ell=d}^t(\ell-d+1)
\max_{||x|-\ell|\le1}\mathbb E N_t(x).
\tag{3}
$$

This proves the converse and provides a test using only finitely many Haar integrals on finite cones. The factor $(t+1)^2$ is immaterial to exponential speeds. By Markov and summing over the at most $2t+1$ accessible sites, the exponential upper results apply also almost surely beyond any slightly widened cone.

## 3. Pressure and exposed decay rates

For $\lambda>0$ define $S_t(\lambda)=2\sum_{d\in\mathbb Z} e^{\lambda d} h_t(d)$. Use instead all shells $(P_j-P_{j-1})A'$. Their norms are at most $2H_n(j)$ since $P_j$ is contractive. The far-left scalar drops from a commutator. Propagating each shell through the remaining block gives $h_{n+m}(x)\le2\sum_j h_n(j)h_m(x-j)$. Thus $S_{n+m}\le S_n S_m$ and

$$
p(\lambda)=\lim_t t^{-1}\log S_t(\lambda)=\inf_{t\ge1} t^{-1}\log S_t(\lambda).
$$

This is finite and convex. For $d\le -t$ a single-site input can be tested inside the right half with its entire evolved support, so $H_t(d)=1$ by transporting an anticommuting two-level pair. For $d>t$ it vanishes. Also $p(\lambda)\ge0$: the total unweighted expected probe signal on both sides is bounded below by a positive constant, by telescoping the trace over all outputs of the traceless norm-one input and using the one-end frame estimate above. Equivalently one can take a single fixed input and test all single-site unitaries.

The pressure is unchanged if $S_t$ is replaced by $Z_t=\sum_x e^{\lambda |x|}\mathbb E N_t(x)$. One direction follows from the single-site bound. For the other, sum (3) with weights $e^{\lambda d}$, using $\sum_{r\ge0}(r+1)e^{-\lambda r}<\infty$ and bounding the negative tail by a constant absorbed using the preceding lower bound. Consequently

$$
c_*=\inf_{\lambda>0}\frac{p(\lambda)}{\lambda}.
$$

The exponential upper bound from a tilt gives one inequality. Conversely an exterior exponential bound at $v$ gives $Z_t\le O(t)(e^{\lambda vt}+e^{(\lambda-\gamma)t})$ and one can send $\lambda$ to zero. For a formula entirely in terms of finite local integrals, substitute the right side of (3) in $S_n$ on $d\ge1$ and one on $d\le0$, calling the result $\widehat S_n$. The same comparison implies $\lim n^{-1}\log\widehat S_n=p$. Since $\widehat S_n\ge S_n$, one has the exact equality $c_*=\inf_{\lambda>0,n\ge1}\log\widehat S_n/(\lambda n)$.

Finally at any positive differentiability point $\lambda$ of $p$, set $v=p'(\lambda)$. For the measure proportional to $e^{\lambda|x|}\mathbb E N_t(x)$, tilting again by $\pm s$ for sufficiently small positive $s$ shows exponentially small weight outside $||x|/t-v|<\epsilon$. Removing the tilt inside this window yields

$$
\lim_{\epsilon\downarrow0}\limsup_{t\to\infty}
\frac1t\log\sum_{||x|/t-v|<\epsilon}\mathbb E N_t(x)
=p(\lambda)-\lambda v
$$

and the same for the liminf. This is an annealed statement. It supplies no lower bound on the median at a specified site.

## Reproduction

Run `python -I -B check.py` with NumPy. It checks support, core and shell inequalities on finite random networks and the scalar tail test at four sample velocities. The asymptotic results use the analytic argument above.
