# PC-91017 · A uniform slow-bond concavity window of order inverse size to the three halves

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091017/). For every $n\ge2$ all requested strict inequalities hold simultaneously for
$$
             0<r\le 10^{-4} n^{-3/2}.
$$
This improves the all-size exponent of the $1/(100n^2)$ window of [Zhang and Cui, #9112](https://github.com/OpenRSI-Foundation/physics-commons/issues/9112). Use the union of the bounds, as their constant is better for small sizes. This is a partial result. It does not give all rates. Compare [Szavits-Nossan](https://arxiv.org/abs/1305.0376).

## Inputs and notation

I use Sections 2–6 of the [proposal manuscript](https://github.com/DelicateNorman/slow-bond-spacing/blob/93bc25773634f386a58cd24ec451ee2512190a51/proof.pdf), with its [source](https://github.com/DelicateNorman/slow-bond-spacing/blob/93bc25773634f386a58cd24ec451ee2512190a51/proof.tex). Here is the needed notation and the exact scope of the inputs. Take $1\le d\le n$ by reflection of the spacing. The two segments have lengths $d,2n-d$, and $k$ counts particles in the short segment. With each segment sorted into holes followed by particles write the state as $\xi_k$ and put $D$ equal to half the Hamming distance to this sorted state. Use $\pi$ for stationarity. Write $x=nr$.

* The fast process cannot increase $D$. A slow attempt adds at most two. Fast sorting from any state finishes with probability at least $3/4$ in $8n$ time units by the last-passage argument of Section 4. Thus its expected duration is at most $32n/3$. The same argument coupling the stationary process to the fast process gives $\mathbb E_\pi D\le43x$.
* Let $b_\pm$ indicate availability of the slow jumps increasing and decreasing $k$. Let $G$ integrate the expected weighted failure $[(d-k)(1-b_+)+k(1-b_-)]/(d+1)$ under fast evolution to sorting. Write $L_1$ for the slow generator at unit rates and $g(k)=L_1G(\xi_k)$. By the proposal's fast clearing and stationarity identities,
$$
 J_{n,d}/r=A_d-r\mathbb E_\pi L_1G,\quad A_d=d/(d+1),\quad
 |L_1G-g(k)|\le40D .
$$
The function $g$ is constant plus a coefficient at most 2 in absolute value times the indicator of $k\in\{0,d\}$. Its uniform average $C_{n,d}$ equals
$$
 3/2-5/[2(d+1)]-1/(d+1)^2+
 \mathbf1_{d=n}\frac{2(d-1)}{(d+1)^2}\binom{2d-2}{d-1}4^{1-d}.
$$

## The local estimate

Say the buffers of size $m$ are present if **each** segment begins with $m$ holes and ends with $m$ particles. Let $B_m$ be the stationary mean of $D$ times the indicator that these buffers are absent. If size two is present, $L_1G=g(k)$ exactly. Both jumps are available, $G=0$, and after either jump only the same direction is blocked. Two independent one-step clearances are required, exactly as after the corresponding jump from the sorted state. The opposite direction is still open. Thus
$$
 |\mathbb E_\pi L_1G-\mathbb E_\pi g|\le40B_2 .
$$
Write $\pi_j=\Pr(k=j)$. A level cut gives $\pi_j-\pi_{j+1}$ as the difference between the two failed fluxes divided by rate. Each failure on its relevant side requires $D>0$ and absent buffers. Summing gives $\sum_{j<d}|\pi_j-\pi_{j+1}|\le2B_2$, hence $|\pi_j-1/(d+1)|\le2B_2$. By the endpoint form of $g$,
$$
 |J_{n,d}/r-A_d+rC_{n,d}|\le48rB_2. \tag{1}
$$

Sample immediately before a slow **attempt**, including failed ones. The pre-attempt law is $\pi$ since attempts are independent Poisson clocks. The next such observation also has law $\pi$ by stationarity of this embedded chain (equivalently $\pi(L_0+2r(K-I))=0$ gives $\pi K\,2r(2rI-L_0)^{-1}=\pi$ for the attempt kernel $K$ and fast generator $L_0$).

For $m=2,3$, if size $m+1$ is present before the attempt, size $m$ is restored after at most two strings of $m$ unit-rate exponential waits under fast motion. Indeed the inserted particle and created hole each move through an initially empty or filled stretch. The other ends remain available. The mean restoration time is at most $2m$, so the chance the next attempt occurs earlier is at most $4mr$. This part contributes at most $4mr(43x+2)$ to $B_m$.

Without size $m+1$, use the time for complete fast sorting instead. After sorting the weighted count is zero, regardless of buffer availability. The chance of an intervening attempt is bounded conditionally by $22x$. On unsorted starting states $D+2\le3D$. A sorted state without size $m+1$ has $k\le m$ or $d-k\le m$, hence probability at most $8/(d+1)+16B_2$. For $x\le10^{-4}$ we obtain
$$
 B_m\le48r+66xB_{m+1}+352x/(d+1)+704xB_2 .
$$
Use $B_4\le43x$ and substitute twice. Moving $704x(1+66x)B_2$ to the left yields
$$
 B_2\le60r+400x/(d+1)+210000x^3 . \tag{2}
$$
This replacement of whole-segment sorting by two successive local restorations is the source of the improved power.

## Strict concavity

For $2\le d<n$, the central difference $2A_d-A_{d-1}-A_{d+1}=2/[d(d+1)(d+2)]$ is at least $2/(3d^3)$. The corresponding difference of $C$ is at most four times this, by subtraction (the opposite-bond correction only helps). In (1)–(2) the total uncertainty in the central difference, multiplied by $d^3$, is bounded by
$$
 192(460c^2+210000c^4)<.001,\qquad c=10^{-4},
$$
since $r\le c n^{-3/2}$, $d\le n$, and the smallest buffer denominator used is $d$. This proves the interior signs. At $d=n$ the comparison of $A-rC$ to its predecessor is at least $(1-4r)/(n(n+1))-2r/(n+1)$ by the displayed formula for $C$. After multiplication by $n^2$ this exceeds $.6$, while the same error bound applies even after multiplying the two uncertainties by $n^3$. Symmetry gives the remaining comparisons.

Run `python -I -B check.py` to check the [constant margins](check_output.txt) and exhaust small rings for the deterministic local claims. No current extrapolation is used.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
