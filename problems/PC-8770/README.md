# PC-8770 · A lower tail bound from disjoint open arms

**Partial answer to [the cubic lattice question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008770/).** Write $T_n=T(0,\partial B(n))$ for 0/1 bond first passage percolation at $p_c$ on $\mathbb Z^3$. Let $\pi(r)$ be the critical open one-arm probability to sup-norm radius $r$. For any $0<\alpha<1$ with $\pi(r)\le C r^{-\alpha}$, put $q=(2-\alpha)/\alpha$. I obtain
$$
 \mathbb P(T_n<k)\le C_1\exp\!\left(-c_1\,\frac{\log n}{q^k}\right),\qquad n\ge2,\quad k=1,2,\ldots . \tag{1}
$$
Moreover there is a single nonnegative random variable $Z$ with $\mathbb P(Z>x)\le C_2\exp(-c_2 q^x)$ for $x\ge0$ such that simultaneously
$$
 T_n\ge \frac{\log\log n}{\log q}-Z,\qquad n\ge2. \tag{2}
$$
Thus $\mathbb E T_n\ge(\log\log n)/\log q-O(1)$, and the corresponding almost-sure lower bound holds as well.

The required positive exponent is supplied by [Yu Feng, Theorem 1](https://arxiv.org/pdf/2612.24674#page=2), a recent preprint whose polynomial upper estimate I take as input. A larger exponent may always be decreased. [Auffinger, Damron and Hanson, Question 19](https://arxiv.org/pdf/1511.03262#page=71) asks for order $\log n$. The result above gives a rate of divergence and a lower-tail estimate. It does not reach the proposed order.

## The cost of crossing a shell

For integers $S\ge4R\ge4$, the probability of any open path from $\partial B(R)$ to $\partial B(S)$ is at most
$$
 C R^2\pi(R)\pi(S-2R)\le C'R^{2-\alpha}S^{-\alpha}. \tag{3}
$$
Indeed, erase loops and select a vertex $z$ on $\partial B(2R)$ of the resulting simple path. The two portions meeting there witness disjoint occurrence of the increasing events of open connections from $z$ to distances $R$ and $S-2R$. Truncating the arms at their first hits gives finite edge witnesses. They can meet at $z$ since disjointness concerns edges. The van den Berg–Kesten inequality and a sum over $96R^2+2$ vertices with radius $2R$ prove (3). Using just the outward connection would give the larger power $2/\alpha$ in place of $q$.

Fix a deterministic integer $b\ge1$, set $R_0=2$, and recursively take
$$
 R_{j+1}=\left\lceil 4 e^{b(j+1)} R_j^q\right\rceil,\qquad j\ge0 .
$$
Since $\alpha q=2-\alpha$, (3) bounds the probability of even one open crossing among all these shells by
$$
 \sum_{j\ge0} C' e^{-\alpha b(j+1)}\le C''e^{-\alpha b}.
$$
No independence between scales is needed. On the complementary event, every path to $\partial B(n)$ with $n\ge R_k$ spends at least $k$ closed edges, counted in its successive segments between first hits of the radii $R_0,\ldots,R_k$. Also
$$
 q^{-k}\log R_k
 \le \log 2+\sum_{j\ge0} q^{-j-1}(\log 5 + b(j+1))
 \le C_0 b.
$$
Take $C_0\ge1$. If $\log n\ge C_0 q^k$ choose $b=\lfloor(\log n)/(C_0 q^k)\rfloor$ to prove (1). Increase the prefactor for smaller $n$.

Now let $B_*$ be the least positive integer $b$ for which none of its shells has an open crossing. The bound at the single deterministic value $b$ gives $\mathbb P(B_*>b)\le C''e^{-\alpha b}$ even though the shell families at different $b$ need not be nested. Almost surely $B_*$ is finite. Apply the preceding deterministic implication for this value for every $k$ and $n$. Taking $Z=1+\log(C_0 B_*)/\log q$ proves (2) and its tail assertion.

## Boundary of the method

If one could take $\pi(r)\le C/r$, (3) on a sufficiently large fixed ratio $S/R$ would give a positive lower bound for the probability a shell needs a closed edge. Taking expectations on successive geometric scales would give the logarithmic **lower** estimate. Feng's theorem gives $c/r$ in the opposite direction and a polynomial upper bound with unspecified positive power. No reciprocal upper estimate is assumed in (1) or (2).

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The test is an exhaustive nearest-neighbor tube calculation at fair bond probability. It checks disjoint witnesses and lower bounds at finite size, independently of the critical input.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
