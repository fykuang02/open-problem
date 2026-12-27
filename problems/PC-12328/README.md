# PC-12328 · A quantitative obstruction from weakly coupled block eigenmodes

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012328/). **Partial result.** Fix $d,\kappa,W$ as in the question. Write $b=W^d$, $m=2db$, $N=bL^d$ and $X$ for the maximum squared component over bulk eigenvectors (zero for an empty bulk). Then
$$
 \Pr(X>N^{-1+\tau})\longrightarrow 1\quad(0<\tau<1/m).
$$
At $\tau=1/m$ the probability still has positive liminf, even with an arbitrary fixed positive multiplier on the threshold. Thus any proposed sufficient bandwidth must satisfy
$$
 W_0(d,\kappa,\tau)>(2d\tau)^{-1/d}.
$$
I have no matching sufficient bound.

[Yue Ma's challenge #6210](https://github.com/OpenRSI-Foundation/physics-commons/issues/6210) proves the obstruction for $\tau<1/[4((2d+1)b-1)]$ with one site and suggests counting boundary channels of a whole block. Here I implement the block argument. The larger gain comes from confining spectral weight on the **squared** coupling scale and keeping constants at the endpoint. Compare the growing-bandwidth regime of [arXiv:2507.20274](https://arxiv.org/pdf/2507.20274) and the distinction between uniform resolvent and eigenvector bounds in [arXiv:2609.24426](https://arxiv.org/pdf/2609.24426).

## Activation

Choose at least $L^d/(2d+1)$ pairwise nonadjacent boxes by greedy deletion. In each, diagonalize its internal matrix and select the lowest mode $u$. Work in coordinates with this mode first, so
$$
 H=\begin{pmatrix} e & s v^*\\s v & K\end{pmatrix},\qquad \|v\|=1.
$$
Conditional on the internal matrix, the couplings from all its modes to the exterior are still independent circular Gaussians on the $m$ neighboring coordinates, by invariance under changing the internal basis. Thus $s^2$ is Gamma with shape $m$ and scale $1/((2d+1)b)$, independent of the direction, other transformed couplings, internal eigenvalues and exterior. The entries of $v$ on the other internal modes are zero.

Choose closed disjoint intervals of positive length for the ordered internal eigenvalues, in increasing order, with the first interval $J$ strictly inside the target bulk. Let $D$ denote this restriction. It has fixed positive probability. Given $D$, the other internal eigenvalues, the internal eigenspaces and the transformed external data, the density of $e$ is bounded above by a constant $M$ depending only on the fixed parameters and intervals. Indeed the internal matrix density is proportional to $\exp(-c\operatorname{Tr}H_{\rm box}^2)$, and diagonalization multiplies the eigenvalue density by the squared Vandermonde. Each complex off-diagonal infinitesimal rotation contributes the square of its eigenvalue difference to the Jacobian. On the chosen product of intervals the resulting density is bounded above and below by positive constants. Equivalently one can forget the internal eigenvectors after the invariant rotation.

Activate the box when $D$ holds and $s^2\le t$ for $t$ tending to zero. Activation indicators are mutually independent, since they use disjoint internal and incident entries. The mean number $\mu$ of activations is comparable to $Nt^m$. We next analyze one activated box without conditioning on the other activations.

## A uniform estimate at random center

For any Hermitian $K$ and unit $v$ put $g(z)=v^*(K-z)^{-1}v$. Uniformly for $t>0$ and $T>0$,
$$
 |\{x\in\mathbb R: |g(x+it)|>T\}|\le 4\pi/T .
$$
Indeed $h=g/(1-ig/T)$ is analytic in the upper half-plane with asymptotic $-1/z+O(z^{-2})$. Contour integration on a semicircle above height $t$ gives $\int\operatorname{Im} h(x+it)\,dx=\pi$. The integrand
$$
 \frac{\operatorname{Im}g+|g|^2/T}{|1-ig/T|^2}
$$
is nonnegative and at least $T/4$ on the indicated set. Using the density bound gives a conditional exception probability at most $4\pi M/T$.

On $|g(e+it)|\le T$ the Schur complement gives
$$
 t\,\operatorname{Im}\langle u,(H-e-it)^{-1}u\rangle
 =\operatorname{Im}\frac{1}{-i-(s^2/t)g(e+it)}
 \ge (1+T)^{-2}=:a .
$$
Take $R=2(1+T)$ and $I=[e-Rt,e+Rt]$. The Poisson weight $t^2/((x-e)^2+t^2)$ is at most $a/4$ outside $I$ and at most one everywhere. Hence $I$ contains at least $a/2$ of the spectral mass of $u$. It is inside the bulk for small $t$.

Integrating over $e$ with $K$ fixed, the expected eigenvalue count of $K$ in $I$ is at most $2MRNt$. Except with conditional probability at most $2MR/B$ this count is at most $BNt$, with $B>0$ fixed. Interlacing adds at most one eigenvalue for $H$. Provided $Nt\ge1$, one eigenvector has squared overlap with $u$ at least $a/[2(B+1)Nt]$. Since $u$ occupies $b$ sites,
$$
 X\ge c_*/(Nt),\qquad c_*=\frac{a}{2b(B+1)} .
$$
For any $\epsilon>0$, choosing $T$ and then $B$ large makes the total conditional failure probability at most $\epsilon$, uniformly for a single activated box.

## Many trials and the endpoint

For $\tau<1/m$ take $t=N^{-\alpha}$ with $\tau<\alpha<1/m$. The number of activations exceeds $\mu/2$ with probability tending to one. Their expected number of failures is at most $\epsilon\mu$. Thus with limiting lower probability at least $1-2\epsilon$ some box succeeds, giving the strict claim by letting $\epsilon$ decrease after the volume limit.

For the endpoint fix $\epsilon=1/2$ and $t=\delta N^{-1/m}$ with $\delta>0$ fixed. The number of successes $Y$ has mean at least $\mu/2$ and second moment at most $\mu+\mu^2$ by domination by the activation count. So $\Pr(Y>0)\ge \mu/[4(1+\mu)]$, bounded away from zero for each such $\delta$. On success $X\ge(c_*/\delta)N^{-1+1/m}$. Choose $\delta$ after specifying the multiplier. This argument never assumes that the success events themselves are independent.

[Finite check](check.py) · [Output](check_output.txt) · [Log](log.md). The computation tests the deterministic Schur and interlacing steps, including centers at minor eigenvalues.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
