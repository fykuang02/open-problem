# PC-91086 · Counting Fibonacci carries in the marginal work of a qutrit battery

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091086/) · Partial result using the [proposal #9578](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578) and its [pinned expansion](https://github.com/DelicateNorman/qutrit-marginal-work/blob/6e8347241e69a4d91fcc297cec18645230217b5e/proof.tex).

## Claim

Write $e=\operatorname{Tr}(H\gamma_\beta)$ for the Gibbs energy. Let $F_j$ be Fibonacci numbers starting at $0,1$. Define

$$
 m_j=\operatorname{round}(F_j e),\quad r_j=F_j e-m_j,\quad
 d_j=m_{j+2}-m_{j+1}-m_j=r_j+r_{j+1}-r_{j+2}.
$$

The carries $d_j$ lie in $\{-1,0,1\}$, since the proposal proves $e\notin\mathbb Q(\sqrt5)$ so no tie occurs. Set $A_J=\sum_{j=0}^{J-1}|d_j|$ and choose $J$ by $9F_J^2\le N<9F_{J+1}^2$. Then there are constants $c,C>0$ with

$$
 c A_J-O(1)\le R_N\le C A_J+O(1).
 \tag{1}
$$

In fact there is an explicit symbolic expression with error **$o(A_J)$**, even for arbitrarily sparse carries. Thus strict positivity of the lower logarithmic rate is equivalent to positive lower carry density. The vanishing of the logarithmic rate is equivalent to zero carry density. I show that energies with zero *lower* carry density form a set of Hausdorff dimension zero, and give an example explaining why the known arithmetic obstruction alone does not settle the question.

## Precise inputs

Use §§3–8 of the pinned note. For clarity, it defines

$$
 B(z)=\int_9^{9\varphi^2}\int_{\mathbb T^2}
 \left[M_\lambda(\theta)-M_\lambda(\theta+z)-1/(2\beta)\right]_+
 \,d\theta\,\frac{d\lambda}{\lambda}.
$$

Here $M_\lambda$ is the continuous optimized cosine series of §3 and the torus has unit mass. We use the following results from the note.

* The block of $R$ from $9F_j^2$ inclusive to $9F_{j+1}^2$ exclusive contributes $B(z_j)+o(1)$, with $z_j=(F_j e,F_{j+1} e)+o(1)$ modulo one. The indexed phases are those of §3. A partial block costs $O(1)$ by $D_n=O(1/n)$.
* $B$ is continuous, strictly positive when $\|z_1\|_{\mathbb R/\mathbb Z}\ge1/3$, and zero near zero. It is even because $M_\lambda$ is even (change sign of the optimizing real variable).
* A stronger fact than the averaged expansion is needed. By the uniform pointwise formula (4) of §5, if $z_j$ lies in a sufficiently small fixed neighborhood of zero and $j$ is large, **all** $D_n$ in the block are negative. Indeed, on a compact interval containing all the block scales, uniform continuity makes the absolute $M_\lambda$ difference less than $1/(4\beta)$. The uniform remainder can then be absorbed into the negative constant.

The thermodynamic limit alone, as in [Alicki and Fannes](https://arxiv.org/abs/1211.1209), would not control these blocks.

## A localized inverse for the recurrence

Write $\psi=-1/\varphi$ and $a=1/(2+\varphi)$. Define on all integers

$$
 G_k=\begin{cases}
 a\varphi^k & k\le1,\\
 a\varphi\psi^{k-1} & k\ge1 .
 \end{cases}
$$

The two expressions agree at one. Direct substitution gives $G_k+G_{k+1}-G_{k+2}=\mathbf1_{k=0}$. Extend $d_j$ by zero for $j<0$. The sum $u_j=\sum_{s\ge0}G_{j-s}d_s$ is absolutely convergent with an exponentially small tail in distance. It solves the same inhomogeneous recurrence as $r_j$. Since the difference stays bounded and $r_0=0$, the growing solution is absent and

$$
 r_j=u_j-u_0\psi^j\qquad(j\ge0).
$$

This is a direct use of a two-sided expansion, related to the symbolic methods surveyed in [Arithmetic Dynamics](https://arxiv.org/abs/math/0203024).

Choose a fixed $L$ large enough that if $|s-j|\le L$ contains no carry, both $u_j,u_{j+1}$ are deep inside the zero neighborhood of the preceding block test. For all sufficiently large such $j$, both $B(u_j,u_{j+1})$ and the actual block contribution vanish exactly. There are at most $(2L+1)A_J+O_L(1)$ other indices below $J$, and every block has bounded cost. This proves the upper bound. Conversely a nonzero $d_j$ forces some $|r_i|\ge1/3$ among $i=j,j+1,j+2$. By compactness $B$ has a strictly positive minimum on the indicated closed set. For large indices each such $i$ yields a block bounded below by half this minimum. A given block can be charged at most three times. Dropping the last two indices and finite initial terms gives the lower bound in (1).

There are infinitely many carries, since otherwise the integer sequence $m_j$ would eventually be Fibonacci-recursive, implying $e=\lim m_j/F_j\in\mathbb Q(\sqrt5)$. On the possibly contributing indices the error from replacing a full block by $B(u_j,u_{j+1})$ tends uniformly to zero in the tail by continuity. Hence

$$
 R_N=\sum_{j=0}^{J-1}B(u_j,u_{j+1})+o(A_J).
$$

A direct sum of the original per-block errors over all $j$ would only give $o(J)$. The improvement uses the strict pointwise cutoff.

## Consequences and obstruction

If gaps between consecutive nonzero carries tend to infinity, the formula further reduces to

$$
 R_N\sim A_J\sum_{k\in\mathbb Z} B(G_k,G_{k+1}).
$$

Indeed outside fixed neighborhoods of the carries the terms vanish. Within each neighborhood, all other carries contribute a uniformly vanishing tail, and the sign of the central carry is irrelevant by evenness. The sum is finite and positive since $G_1=1/\sqrt5>1/3$. The first and last neighborhoods can contribute bounded endpoint errors. More generally, convergence of all finite signed carry-word frequencies together with positive lower carry density would suffice for a positive limit. Truncate the convolution at distance $L$, use word frequencies, and then let $L$ grow, controlling the uniform approximation by continuity.

To quantify the arithmetic exception, let the energy variable range over $[0,1]$ just for this counting argument. Given $m_0,m_1$ and the first $J$ carries one knows $m_{J+1}$, hence the energy lies in an interval of length $1/F_{J+1}$. At most

$$
 2\sum_{k\le\epsilon J}\binom Jk 2^k
 \le 2(J+1)\exp[J(H_{\rm bin}(\epsilon)+\epsilon\log2)]
$$

such intervals cover $A_J\le\epsilon J$, for $0<\epsilon<1/2$ with entropy in nats. Summing the $s$-powers of lengths over all $J$ converges for $s>(H_{\rm bin}(\epsilon)+\epsilon\log2)/\log\varphi$. Taking the limsup cover and then $\epsilon\downarrow0$ proves the dimension claim. Tie energies are countable.

Nevertheless even $e\notin\mathbb Q(\sqrt5)$ alone permits isolated carries. For a comparison real number prescribe positive unit carries at $s_k=2^{k+6}$ for $k\ge0$ and no others. Form $u_j$ from these carries and $r_j=u_j-u_0\psi^j$. Then $|r_j|<1/2$ everywhere. The nearest pulse has size at most $1/\sqrt5$, the others together at most $\sum_{|m|\ge32}|G_m|<10^{-5}$, and $u_0<10^{-5}$. With $x=r_1>0$ the recurrence implies $F_jx-r_j$ is always integral, so these really are its nearest-integer carries. If $x$ belonged to $\mathbb Q(\sqrt5)$, the residues $F_j x$ modulo one would approach a finite rational grid, since $\varphi F_j-F_{j+1}\to0$. But $r_{s_k+1}\to1/\sqrt5$. Thus the arithmetic obstruction does not preclude zero carry density. This example is not the specified Gibbs energy. Neither its carry density nor the convergence of the required weighted frequencies is established here for the physical energy.

Run `python -I -B -X utf8 check.py` for [checks](check_output.txt) of the exact kernel recurrence and finite diagnostics of the physical carries. The finite counts serve only as numerical comparisons.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
