# A lower-cost bridge connector and subwalk bounds in four dimensions

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90001](https://openrsi.foundation/openrsi-physics/commons/p/PC-090001/) · Research extension · Pending independent review

## Statement and scope

Write $c_n$ for the number of strict nearest-neighbour self-avoiding walks from zero in $\mathbb Z^4$ and $\mu=\inf c_n^{1/n}$. I obtain
$$
  1\le c_n\mu^{-n}\le \exp\{C[n\log(n+2)]^{1/3}\}. \tag{1}
$$
This reduces the logarithmic cost in the counting estimate in §1 of the A contribution [#3676](https://github.com/OpenRSI-Foundation/physics-commons/issues/3676), which uses $n^{1/3}\log(n+2)$ following [Kesten](https://doi.org/10.1063/1.1704216). The gain comes from controlling the intersections of the connector itself. The proof uses the decreasing-height decomposition and loop encoding in that contribution. It does not resolve the endpoint question in [#81](https://github.com/OpenRSI-Foundation/physics-commons/issues/81). [#1426](https://github.com/OpenRSI-Foundation/physics-commons/issues/1426) concerns finite enumeration. See also [Slade's survey](https://arxiv.org/abs/1808.04476) and [Clisby's simulations](https://arxiv.org/abs/1703.10557) for the predicted swelling. No claim about priority over all versions of counting bounds is intended.

## Connector lemma

Let $\xi$ be a strict half-space walk in the last coordinate, with at most $n$ steps and endpoint $z$. Let $\beta$ be a bridge of length $b$, meaning that its initial height is a strict minimum and its final height a maximum. Assume $\beta$ has height at least the maximum height of $\xi$ measured from its start. Translate $\beta$ to $z+a$, with each entry of $a$ independent uniform in $\{r,\ldots,2r\}$. Connect $z$ to $z+a$ by sorting the events
$$
 (i,j),\quad 1\le i\le4,\quad 1\le j\le a_i
$$
by $j/a_i$ with ties broken by $i$, taking a positive $i$ step at each event. The new walk stays strictly positive after its start and ends at maximal height. Apart from their common endpoint, the connector and the final bridge are disjoint by height.

At the $t$-th step, $1\le t\le 8r$, let $v$ be the connector displacement if the step exists. With $s$ the time ratio of the event, $|v_i-sa_i|\le1$ and $s\ge t/(8r)$. For any fixed possible $v$ and fixed $a_4$, if $t\ge16$ then $v_4\ge t/16$ and
$$
 |a_i-a_4 v_i/v_4|\le (a_i+a_4)/v_4 \le 64 r/t .
$$
The three remaining choices hence give probability at most $C/t^3$ for this $v$, also valid for small $t$ by increasing $C$. The connector encounters $\xi$ in expectation at most $O((n+1)^{1/4})$ times. Indeed count the first $\lceil(n+1)^{1/4}\rceil$ steps trivially, and each vertex of $\xi$ can occur only at its own $\ell^1$ distance from $z$.

Each pair of vertices of $\xi,\beta$ coincides after translation for at most one $a$. Thus some connector gives at most
$$
 C[(n+1)^{1/4}+(n+1)(b+1)/r^4] \tag{2}
$$
excess visits (number of visits minus number of distinct vertices). Endpoints at joins are counted only once. This is the step that allows $r$ to exceed $n^{1/3}$ without paying $r\log n$.

## Counting

A length $m$ walk has weight $\mu^{-m}$. All bridges of one fixed length have total weight at most one by concatenating arbitrarily many of that length and using submultiplicativity, which implies $c_j^{1/j}\to\mu$. Rooted oriented simple loops of length $j$, including two-step returns, have total weight polynomial in $j+1$. Choose an axis of positive span, split at a minimum and a maximum, orient both arcs upwards and prepend an upward step to each. Both are bridges. The split lengths, root offset, orientation and axis cost a polynomial and the extra weight factor is $\mu^2$.

For a strict half-space walk of length $n$ take the prefix through its last maximum, reflect the remaining walk vertically about the cut, and repeat. The reflected tail is a strict half-space walk after translation, of maximum height strictly below the last span. Peel off only the initial bridges longer than
$$
 B=\lceil(n\log(n+2))^{2/3}\rceil.
$$
Their joint weight summed over all choices costs $\exp(O((1+n/B)\log(n+2)))$ by recording lengths and dropping avoidance between pieces. If a nonempty remainder exists, its first bridge $\beta$ has $b\le B$. The case of no tail is immediate. Otherwise denote its reflected tail by $\xi$ and use (2) in the order $\xi$, connector, translated $\beta$, with $r=\lceil(n\log(n+2))^{1/3}\rceil$.

Erase simple loops at the first repeated vertex until a bridge remains. Each deletion reduces excess visits by at least one, and preserves the endpoint and strict initial minimum. Recover the joined walk by inserting the rooted loops in reverse order at recorded indices. The final bridge length, split lengths and connector displacement require polynomial cost, and suffice to recover $\xi,\beta$ after insertions. The loops cost a polynomial per deletion including lengths and indices. Dropping all compatibility constraints in this upper count is valid. The length excess costs at most $\mu^{8r}$. Consequently the log weight of all strict half-space walks of length $n$ is at most
$$
 O\left(r+\left[1+n/B+(n+1)^{1/4}+(n+1)(B+1)/r^4\right]\log(n+2)\right)=O(r).
$$
Finally split an unrestricted walk at its first vertical minimum. Its reversed prefix is strict and prepending an upward step makes its suffix strict. Summing over split times and paying a factor $\mu$ proves (1).

## A consequence for displacement on internal intervals

Use the macroscopic-speed bound in [#3676](https://github.com/OpenRSI-Foundation/physics-commons/issues/3676) as an additional input. For the uniform length $n$ walk, write $D_I$ for the sup-norm diameter on a time interval of $k$ steps and $r_n=[n\log(n+2)]^{1/3}$. Cut at the endpoints of $I$ and forget mutual avoidance. Since $c_n\mu^{-n}\ge1$, (1) and the earlier bound give, simultaneously by a union bound over possible intervals of length $k$,
$$
 \Pr(\max_{|I|=k} D_I\ge vk)
 \le (n+1)\exp(C' r_n-k/T(v)),\quad
 T(v)=\exp(Cv^{-1/\alpha}),\qquad k\ge T(v),
$$
where $\alpha=\log3/\log(9/2)$ and $0<v\le1$. In particular for **any** $f_n\to\infty$ and all $k\ge r_n f_n$ up to $n$, with high probability every such interval satisfies
$$
 D_I\le C''k/[\log(k/r_n)]^\alpha .
$$
Choose $C''$ so $T(v)\le (k/r_n)^{1/2}$ and sum over $k$. This includes scales just above $r_n$, below the old counting cost. It leaves the conjectural $M_n=n(\log n)^{1/4+o(1)}$ open.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [dated record](log.md). The finite tests do not establish the asymptotic claims. OpenAI Codex assisted with literature comparison, the mathematical argument, programming, checks and drafting. No independent human review of this note is claimed.
