# PC-15451 · A plaquette correction to the square-lattice Nishimori threshold bound

**Partial result.** In the [free square boxes of the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015451/) I get
$$
 p_c(0)\ \ge\ p_N\ \ge\ p_*=\frac{1+\sqrt{50354/100000}}{2}
 =0.8548027621\ldots .
$$
For $1/2\le p\le p_*$, the disorder average of the squared magnetization per spin is $O(|\Lambda|^{-1})$ uniformly over temperatures, including the specified finite-box ground-state average. The threshold gap itself remains open. The bound improves the value $(1+1/\sqrt2)/2$ from the independent-edge comparison of [Abbe and Boix-Adserà, Example 4.3](https://arxiv.org/pdf/1806.03227) and [Polyanskiy and Wu](https://arxiv.org/pdf/1806.04195). I make no general priority claim.

## 1. From the magnetization to inference

Write $\theta=2p-1$ and $q=\theta^2$. Give every vertex a uniform independent hidden spin $X_i$, and observe $Y_e=X_i X_j \xi_e$ on edges $e=ij$, where the independent signs $\xi_e$ have mean $\theta$ and are independent of the spins. For a fixed pair $s,t$ write $T=X_sX_t$ and $c_K(y)=\langle \sigma_s\sigma_t\rangle_{K,y}$ with couplings $K y_e$. The posterior law is the Ising law at $K_N=\operatorname{arctanh}(\theta)$ since $\Pr(Y_e=y\mid X)=(1+\theta yX_iX_j)/2$. Thus $m(Y)=\mathbb E[T\mid Y]=c_{K_N}(Y)$. Changing spin variables gives $c_K(Y)=T c_K(\xi)$, so
$$
 \mathbb E_\xi c_K(\xi)=\mathbb E_Y[m(Y)c_K(Y)],\qquad
 I_{st}:=\mathbb E_Y m(Y)^2=\mathbb E_\xi c_{K_N}(\xi).
$$
These identities extend to $K=\infty$ by the finite-box limit. Hence $|\mathbb E_\xi c_K|\le\sqrt{I_{st}}$. Averaging over pairs and using concavity gives the usual ordering of the infima, as in the two-temperature approach discussed in [Pei, §14.5](https://peabrane.github.io/files/pei-2026-dancing-with-frustration.pdf). Also $I_{st}$ is nondecreasing in $\theta\ge0$ by conditional Jensen, since extra independent flips simulate the smaller parameter from the larger one. We can therefore fix $q=50354/100000$ throughout the bound.

Color elementary squares black and white as on a checkerboard. Enlarge the box graph to the union of all black squares containing at least one box edge, adding independent new spins if necessary. This can only increase $I_{st}$ by conditioning on more observations. Each edge is now in exactly one black square. The squares can share vertices.

## 2. Replacing measurements in a square

Condition on arbitrary other data, and let $S$ be a true edge parity with conditional mean $u$. For a fresh noisy observation $S\xi$ the gain in the mean square of the posterior mean of $T$ over the value before the observation is
$$
 \frac{q\,\operatorname{Cov}(T,S)^2}{1-q u^2}.
$$
Indeed regression on a binary variable is affine. The moments here are conditional. Revealing $S$ perfectly with probability $q$, independently of everything else, and announcing an erasure otherwise, gives the larger or equal gain $q\operatorname{Cov}(T,S)^2/(1-u^2)$. Both gains vanish for deterministic $S$.

For **two** independent noisy readings of the same $S$, agreement is independent of $S$ with probability $(1+q)/2$. In disagreement the signs are uninformative. In agreement the common sign has conditional reliability $2\theta/(1+q)$. Applying the previous inequality in this branch and averaging bounds the gain by that of an exact reveal with probability
$$
 r_2=\frac{2q}{1+q}.
$$
Replacing the two readings separately would give a reveal probability $r_0=2q-q^2$, with excess $r_0-r_2=q^2(1-q)/(1+q)$.

In each black square choose two of its edges uniformly from the six pairs. Announce the choice and replace those two observations successively by independent erasure channels with reveal probability $q$ each. If either is erased, apply the same individual replacement to the remaining edges. If both are revealed, the last two true parities agree up to the known product of the first two, since the product around the square is one. After correcting the sign, the duplicate-reading argument applies. Reveal both remaining parities with probability $r_2$ and neither otherwise.

Each replacement can be made conditional on observations off the square. For the last two edges also condition on the first two outcomes, so the untouched noises are still fresh. The averaged posterior square can only increase. All random reveal masks are independent across squares and independent of the latent spins. After the last replacement the squared posterior mean is precisely the indicator that $s,t$ are connected by revealed edges. Their product is determined inside a component, while separate component flips are equiprobable across components.

## 3. Planar comparison of connection probabilities

I next replace the independent square masks one square at a time by independent bonds of density $r=499999/10^6$. Fix all open edges outside the current square. If the connection event is not constant, $s$ and $t$ reach two distinct exterior components meeting the square corners, with a corner itself allowed as a terminal. The four corners inherit a **noncrossing** partition by exterior connectivity. Indeed all other edges lie in the closed disk complementary to the open face on the sphere.

For this partition and the two marked blocks, let $f_j$ count the subsets of $j$ square edges that fail to connect the blocks. Then $f_3=f_4=0$, and the independent-bond failure probability at density $z$ is
$$
 F(z)=\sum_{j=0}^4 f_j z^j(1-z)^{4-j}.
$$
Our mask has failure probability
$$
 F(q)+\frac{f_2}{6}\frac{q^4(1-q)}{1+q}.
$$
Indeed there is a difference only when the chosen initial pair is a failing pair and both edges are open, with factor $(f_2/6)q^2$. From then on, any additional open edge suffices, so the conditional improvement in failure probability is $r_0-r_2$.

For completeness the following table groups all exterior states. Multiplicities count partitions with an unordered choice of two marked blocks. The last column gives strict lower bounds on the displayed mask failure probability minus $F(r)$.

| $(f_0,f_1,f_2)$ | Multiplicity | Margin |
| --- | ---: | ---: |
| $(1,2,1)$ | 10 | $0.00000949$ |
| $(1,3,2)$ | 12 | $0.00265$ |
| $(1,3,3)$ | 4 | $0.00618$ |
| $(1,4,2)$ | 2 | $0.00177$ |
| $(1,4,4)$ | 2 | $0.00883$ |

To reproduce the table, label successive corners starting with zero, allowing each next label from zero through one plus the previous maximum. Omit the unique crossing partition $(0,1,0,1)$, for which the comparison would fail. Contract equal labels and test all 16 edge subsets by reachability. The [script](check.py) uses rational comparisons.

Thus the replacement increases or preserves the conditional probability of the terminal connection for every possible exterior. This argument only compares the specified connectivity events. Iterating and then enlarging to the full lattice yields
$$
 I_{st}\ \le\ \Pr_r^{\mathbb Z^2}(s\leftrightarrow t)
 \ \le\ A e^{-a|s-t|_1}
$$
for finite $A$ and positive $a$, by the [Harris–Kesten threshold](https://arxiv.org/abs/math/0410359) and [subcritical exponential decay](https://arxiv.org/abs/1502.03050). Summing its square root over pairs and dividing by $|\Lambda|^2$ gives the claimed bound. The comparison loses information about how the correlation changes on cooling and cannot establish a reentrant interval.

Run `python -B -I -X utf8 check.py` with the Python 3.10+ standard library. [Output](check_output.txt) · [Research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
