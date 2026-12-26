# PC-3552 · A uniform transfer between bond resampling and Gaussian chaos

**Partial theorem.** The [two versions of the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003552/) have exactly the same ordered-limit value. This holds without an infinite-volume uniqueness assumption. There is also a comparison uniform in the size and dimension of the torus. It allows noise scales to be transferred in either direction, with a change of constants depending only on the target error. I do not determine whether the common limiting loss is positive.

Let $G_L(t)$ and $R_L(t)$ be the expected product of the old and new ground-state bond variables under Gaussian correlation $e^{-t}$ and independent retention probability $e^{-t}$, respectively. Thus $p=1-e^{-t}$. For every integer $K\ge1$,
$$
 0\le G_L(t)\le R_L(t)\le1,\qquad
 G_L(t)\ge R_L(Kt)-\frac{\sqrt{2}}{(1-e^{-1})\sqrt K}.                  \tag{1}
$$
The same comparison holds averaged over edges on an arbitrary finite graph with independent standard normal bonds. It implies
$$
 1-R_L(t)\le 1-G_L(t)\le C(1-R_L(t))^{1/3}.
$$
Indeed $1-R_L(Kt)\le K(1-R_L(t))$ by spectral expansion and one chooses $K$ of order $(1-R_L(t))^{-2/3}$. For the ordered limit itself use (1) directly, first taking the upper limit in $L$, then letting $t$ decrease to zero at fixed $K$, then sending $K$ to infinity. The limits in $t$ exist by monotonicity. The same works with lower limits or any common subsequence.

The ingredients are the two noise operators in [Chatterjee, Sections 1–2](https://arxiv.org/abs/2301.04112), the common energy-gradient expansion also used in [Pei, Theorem 3](https://peabrane.github.io/files/papers/25131342.pdf), and the single-bond threshold structure studied by [Newman and Stein](https://arxiv.org/abs/2510.27507). Here the point of marking by the derivative is to compare total Hermite order to support size **after** differentiation. A bound on one-coordinate sections applied separately to every coordinate would lose a factor of the volume.

## 1. A size-biased marked distribution

Write $N$ for the number of edges and $F(J)=\max_\sigma\sum_e J_e \sigma_{e^-}\sigma_{e^+}$. Almost everywhere $\partial_e F=B_e$ is the bond variable, since distinct product patterns give distinct scores off finitely many hyperplanes. Expand in probabilists' orthonormal Hermite polynomials. For $\alpha_e>0$, Gaussian integration by parts for the Lipschitz maximum gives
$$
 \widehat B_e(\alpha-\delta_e)=\sqrt{\alpha_e}\,\widehat F(\alpha).
$$
Put probability $\alpha_e\widehat F(\alpha)^2/N$ on $(\alpha,e)$. This sums to one by Parseval and $B_e^2=1$. For a sample write
$$
 n=|\alpha|,\quad D=n-1,\quad S=|\operatorname{supp}(\alpha-\delta_e)|.
$$
The two averages over edges are $\mathbb E e^{-tD}$ and $\mathbb E e^{-tS}$ respectively. The first uses Gaussian diagonalization. For the second, resampling an active coordinate kills that tensor factor, regardless of its positive degree. Since $S\le D$, only the lower estimate for $G_L$ needs proof. On the periodic cube the edge averages equal the fixed-edge expectations by symmetry.

## 2. Repetitions at the marked edge have a uniform tail

At fixed other bonds $B_e$ is a sign threshold in $J_e$, possibly constant. Under correlation $e^{-1/K}$ in that coordinate alone the probability to cross any fixed threshold is at most $\arccos(e^{-1/K})/\pi$. For instance the derivative of the disagreement probability with respect to the threshold $x$ is
$$
 2\varphi(x)\left[1-2\Phi\!\left(x\sqrt{(1-e^{-1/K})/(1+e^{-1/K})}\right)\right],
$$
where $\varphi,\Phi$ are the standard normal density and distribution. At zero the disagreement is the angular fraction of the two disagreeing sectors. Thus in the marked law
$$
 (1-e^{-1})\mathbb P(\alpha_e-1\ge K)
 \le\mathbb E[1-e^{-(\alpha_e-1)/K}]
 \le \frac2\pi\arccos(e^{-1/K})\le\sqrt{2/K}.
$$
The last step uses $\sin u\ge2u/\pi$ for $0\le u\le\pi/2$ and $1-e^{-1/K}\le1/K$.

## 3. From a marked tail to a whole-support estimate

For fixed $\alpha$ define $H=\sum_{i:\alpha_i>K}\alpha_i$. For **every** mark with $D>0$,
$$
 \frac{(D-KS)_+}{D}\le \frac Hn .                                  \tag{2}
$$
If there are no large coordinates the assertion is immediate. Otherwise, the number of unmarked-degree units coming from small coordinates is at least $n-H-1$ after differentiation. Each small coordinate remaining costs at most $K$ per support element. If a large coordinate remains, it reserves another support slot of capacity $K$, giving $KS\ge n-H$. Every large coordinate remains because its multiplicity was at least two. Hence $KS\ge(n-1)(1-H/n)$, as required.

For $0\le u\le v$ and $v>0$, convexity gives $e^{-tu}-e^{-tv}\le(1-u/v)(1-e^{-tv})$. With $u=KS,v=D$ when $KS<D$, (2) bounds $e^{-tKS}-e^{-tD}$ by $H/n$. Given $\alpha$, the mark falls on coordinate $i$ with probability $\alpha_i/n$. Thus $\mathbb E(H/n)=\mathbb P(\alpha_e-1\ge K)$, exactly the single-coordinate tail from Section 2. This proves (1). When $D=0$ both exponentials equal one.

## 4. A consequence at vanishing noise

For example, (1) transfers the **mean** vanishing-noise limit in [Pei, Theorem 1, working paper](https://peabrane.github.io/files/papers/25131342.pdf) from Gaussian mixing to bond resampling in the free cubes of that paper at zero temperature. Assume its Gaussian theorem. In its range $t_L\downarrow0$ and $t_L(\log L)^{\log_d 2}\to\infty$, apply $G_L(t_L)\le R_L(t_L)\le G_L(t_L/K)+C/\sqrt K$. The two Gaussian means have the same limit at each fixed $K$. The link sum normalized there by volume differs from our edge mean by the known factor $d(1-1/L)$. This deduction does not assert a resampling second-moment theorem. The free-cube result is separate from the periodic comparison, which requires no working-paper input.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [calculation](check.py) uses an exactly solvable frustrated ring to check the coefficient shift by independent one-dimensional integrals for the score and its bond derivative. It also exhausts small multiplicity patterns for (2). [Results](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
