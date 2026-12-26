# PC-90703 · Ground-state control on growing boxes and the fourth-order magnetization

**Partial results for the zero-temperature milestone.** Use the fixed $e_1$ boundary and standard isotropic Gaussian fields of the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090703/). For $d\ge5$ and any fixed number $n\ge2$ of spin components, with $R=L+1$,
$$
 1-\mathbb E[\sigma^*_0\cdot e_1]\le C_{d,n}(\lambda^2+\lambda^4R^4).                 \tag{1}
$$
In particular there is a positive uniform lower bound up to $R=c_{d,n}/\lambda$. The proof works with the exact unit-sphere constraint and compares a stationary solution with **every** configuration. The relation to periodic random surfaces is explained in [Dembin, Elboim, Hadas and Peled, §6.4.3](https://arxiv.org/pdf/2401.06768). The harmonic model's localization theorem does not supply the comparison used here.

For XY spins I also obtain a thermodynamic limit of the fourth-order coefficient at zero disorder. Neither estimate permits fixed positive $\lambda$ followed by $L\to\infty$ in (1). No conclusion about positive temperature is drawn.

## 1. Deterministic norm estimates

Use the unnormalized Dirichlet Laplacian $H=D^\top D$ on interior sites, where $D$ takes edge differences with zero exterior values. For a spin field with constant boundary write $H\sigma=H(\sigma-e_1)$ and use the actual boundary spins in differences. Write $G=H^{-1}$, take $p> \max(d,4)$, and normalize all site and edge sums in norms by the number $N$ of interior sites. The estimates needed are
$$
 \|DG f\|_p\le CR\|f\|_{p/2},\qquad
 \|Gf\|_\infty\le CR^2\|f\|_{p/2},\qquad
 \|v\|_{2p/(p-2)}\le CR\|Dv\|_2.                                      \tag{2}
$$
Here $v$ has zero boundary. To see these bounds, extend $f$ by odd reflection across each pair of boundary planes to the torus of period $4R$. Its mean is zero and norms change by bounded factors. The one-dimensional heat kernel for the unnormalized Laplacian, relative to uniform measure, has supremum $O(R/\sqrt{1+t})$ up to $t=R^2$ by summing the Fourier series using $1-\cos u\ge 2u^2/\pi^2$ for $|u|\le\pi$. Its difference has supremum $O(R/(1+t))$ by inserting the frequency multiplier. Its difference has normalized one-norm $O((1+t)^{-1/2})$ by unimodality. Indeed the successive outward differences from the origin solve the heat equation on the half cycle with reflected antisymmetric ghost differences at both ends, preserving nonnegativity. For $t>R^2$ the centered kernel and its difference have suprema $O(e^{-ct/R^2})$ and $O(R^{-1}e^{-ct/R^2})$ by the same series.

Taking products and interpolating between one and infinity, the centered heat kernel in norm $q$ is bounded for $t\le R^2$ by $C(R/\sqrt{1+t})^{d(1-1/q)}$, and a first difference costs another $(1+t)^{-1/2}$. Young's inequality and time integration give the first two bounds with $1-1/q=1/p,2/p$ respectively. They also give $\|Gf\|_{2p/(p-2)}\le CR^2\|f\|_{2p/(p+2)}$. Apply duality to $\langle f,v\rangle=\langle DGf,Dv\rangle$ and use $\|DGf\|_2^2=\langle f,Gf\rangle$ for the last bound.

## 2. Removing the leading random forcing

Put $z=\lambda\eta$, $h=Gz$, $a=\|z\|_p+\|h\|_p+\|h\|_\infty/R$, $Y=\|D\sigma\|_p$. At any stationary spin field,
$$
 H\sigma_i=P_i z_i+q_i\sigma_i,\quad
 P_i=I-\sigma_i\sigma_i^\top,\qquad
 q_i=\tfrac12\sum_{j\sim i}|\sigma_i-\sigma_j|^2 .
$$
Here and below $H\sigma_i$ denotes $(H\sigma)_i$. A direct inversion would cost $R$ on the random force. Instead set $u=\sigma-e_1-Ph$. The product rule gives
$$
 (Hu)_i=q_i\sigma_i-(HP)_i h_i+
    \sum_{j\sim i}(P_i-P_j)(h_i-h_j).
$$
Use $P=I-e_1 e_1^\top$ on the boundary and apply $H$ to its deviation. The product rule for $\sigma\sigma^\top$ gives $|(HP)_i|\le C(|z_i|+q_i)$. Also $\|Dh\|_p\le C\|h\|_p$ by bounded degree. Thus
$$
 \|Hu\|_{p/2}\le C[Y^2+a^2+RaY^2+aY].
$$
Since $\|D(Ph)\|_p\le C\|h\|_p$ directly, (2) implies, for $Ra\le1$,
$$
 Y\le C_0[a+R(Y^2+a^2)].
$$
Along the branch from the uniform spin field, this implies $Y\le2C_0a$ for sufficiently small $Ra$, by the gap in the quadratic inequality (or continuation at its small root). In particular $\|u\|_\infty\le CR^2a^2$.

## 3. Continuation and global comparison

For any competitor $\tau$ write $v=\tau-\sigma$. Expanding the Hamiltonian and using $\sigma_i\cdot v_i=-|v_i|^2/2$ gives exactly
$$
 2[\mathcal H(\tau)-\mathcal H(\sigma)]
 =\sum_e|Dv_e|^2+\sum_i(z_i\cdot\sigma_i-q_i)|v_i|^2 .
$$
After dividing by $N$, the $q$ contribution in absolute value is at most $CR^2Y^2\|Dv\|_2^2$ by (2). Summation by parts replaces $z$ by $Dh$ paired with $D(\sigma |v|^2)$. By Hölder and (2) the absolute value of that normalized term is bounded by
$$
 C\|Dh\|_p\left(Y\|v\|_{2p/(p-2)}^2+
       \|v\|_{2p/(p-2)}\|Dv\|_2\right)
 \le Ca(R^2Y+R)\|Dv\|_2^2 .
$$
On the small branch the total error is less than half the Dirichlet form if $Ra$ is sufficiently small. This proves global uniqueness and invertibility of the tangent Hessian there, the latter by taking second variations. More explicitly, turn on the field as $t z$ for $0\le t\le1$, using the fixed upper bound $a$ throughout. For $a>0$ a first crossing of $Y=2C_0a$ is impossible. At any putative endpoint compactness gives a stationary limit obeying the strict bounds, and uniqueness plus the implicit function theorem extends the branch. The initial Hessian is the Dirichlet Laplacian on tangent components. For $a=0$ the uniform solution suffices.

The full-lattice Green function $G_\infty$ dominates the killed one entrywise by the walk expansion, and
$$
 A=\sum_x G_\infty(0,x)^2
   =\int_{[-\pi,\pi]^d}\frac{d^dk}{(2\pi)^d[2\sum_j(1-\cos k_j)]^2}<\infty
$$
for $d>4$. Each component of $h_i$ therefore has variance at most $A\lambda^2$. Gaussian moments, Jensen on normalized sums and a union bound for the maximum give $\mathbb E a^4\le C\lambda^4$ (the supremum costs $O(\sqrt{\log(2N)})$ before division by $R$). The exceptional event $Ra>c$ costs at most $C R^4\lambda^4$ in probability. Otherwise $|\sigma_0-e_1|\le |h_0|+CR^2a^2$. Squaring proves (1).

## 4. An infrared cancellation for the XY coefficient

Put $g=G\delta_0$, $k=G^2\delta_0$, $K=G^2$, $A_i=K_{ii}$ and $V_e=(DKD^\top)_{ee}$. At **fixed** $L$,
$$
 \mathbb E[\sigma^*_0\cdot e_1]=1-\tfrac12 A_0\lambda^2+B_L\lambda^4+O_L(\lambda^6),
 \qquad
 B_L=\frac{A_0^2}{8}-\frac12\sum_e V_e(Dg)_e(Dk)_e.                   \tag{3}
$$
Indeed write the two components of the unscaled noise as $X,Y'$ and the spin angles as $\lambda b+\lambda^2 c+\lambda^3 f+\cdots$. Expanding the stationary sine equation gives
$$
 b=GY',\qquad c=-G(Xb),\qquad
 f=G\left[D^\top(Db)^3/6-Xc-Y'b^2/2\right].
$$
Products and powers inside the brackets are pointwise. At fixed size the analytic branch is the ground state in a ball of field values around zero by Section 3. Integrate its Taylor polynomial through degree five in this ball. Odd terms vanish by symmetry, the sixth-order remainder is integrable against Gaussian moments, and the complement costs exponentially little in $1/\lambda^2$ at fixed size.

In $\mathbb E[b_0 f_0]$ the term from $-Xc$ is $\sum_i g_i G_{ii} k_i$. The term from $-Y'b^2/2$ cancels that whole sum and leaves $-\sum_i g_i^2 A_i/2=-\mathbb E[c_0^2]/2$. Wick contraction of the edge cubes then gives (3) by expanding the cosine. This cancellation avoids estimating the two separate sums containing $g_i k_i$.

On centered cubes $(Dg)_e(Dk)_e\ge0$. The killed heat kernel from the center factors into even coordinate kernels decreasing outwards (the difference argument in Section 1 now uses a zero exterior site, giving a nonnegative outer difference). Both $g$ and $k$ are positive time integrals of that kernel with weights 1 and $t$. The edge masses sum to $\langle g,Hk\rangle=A_0$ with counting measure. They converge pointwise to their full-lattice versions by increasing the boxes. Those versions have total mass $A$ too. For example, truncate both heat integrals at time $T$ and use Parseval. The edge products increase by the same monotonicity and the Fourier integrand increases to the integrand defining $A$. Thus the edge masses have no escaping tail. Since $0\le V_e\le4A$ and the pointwise limit of $V_e$ is $G_\infty(0,0)/d$ by lattice symmetry and $H G_\infty^2=G_\infty$,
$$
 \lim_{L\to\infty}B_L=A^2/8-A G_\infty(0,0)/(2d).
$$
This order of limits supplies no uniform sixth-order bound.

Run `python -B -I -X utf8 check.py` with NumPy. [Code](check.py) · [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
