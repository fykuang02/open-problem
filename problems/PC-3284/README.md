# PC-3284 · A partial-slab criterion for paired peaks in a stealthy stack

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003284/). I give an exact test on the prefix transfer matrix and construct disordered finite cells satisfying discrete stealth constraints with neighboring intra-slab peaks. Their locations depend on **prefix** phase sums that can be varied independently of the prescribed full-cell cancellations. Neither peak pairing at prescribed cuts nor localization at every higher passband frequency follows from the structure-factor zeros alone.

## Exact finite-sample geometry

Take unit low index, high index $n>1$, low-medium wavenumber $k$, slab thickness $d$, starts $x_j$. Use the traveling-wave basis of the low medium at both ends, also when the last slab is cut short and terminated in that low medium. The transfer through a gap $s$ is $\mathrm{diag}(e^{iks},e^{-iks})$. At cutoff depth $s$ the high layer has first row
$$
 u=\cos\theta+i a\sin\theta,\quad v=i b\sin\theta,\qquad
 \theta=nks,\quad a=(n+1/n)/2,\quad b=(n-1/n)/2 .
$$
The second row is $(\bar v,\bar u)$. These formulas follow by writing the electric field and its derivative divided by $ik$ as $(A+B,n(A-B))$ inside the slab, propagating $A,B$ by opposite phases and transforming back at the interface. All products have determinant one and this same conjugation symmetry. If the previous product has first row $(\alpha,\beta)$, the new off-diagonal entry is
$$
 z=\beta\cos\theta+i(a\beta+b\bar\alpha)\sin\theta .
$$
The squared modulus is the quadratic form in $(\cos\theta,\sin\theta)$ with diagonal $|A|^2,|B|^2$ and off-diagonal $\mathrm{Re}(\bar A B)$ for $A=\beta,B=i(a\beta+b\bar\alpha)$. A zero requires collinear complex coefficients and a null vector on the allowed arc. The singular values are $\sqrt{1+|z|^2}\pm |z|$ by direct multiplication. The external transmission is $1/(1+|z|^2)$. Thus for sample length $L=L_0+s$ the inverse finite-length scale is $\operatorname{arsinh}|z|/L$. On a smooth segment, writing $f=|z|^2$, an interior extremum satisfies
$$
 Lf'=2\sqrt{f(1+f)}\operatorname{arsinh}\sqrt f .
$$
Compare the roots, zeroes and endpoints. This distinguishes the spectral norm criterion from simply maximizing transmission. It is a single-realization statement in this boundary convention. Averaging the exponents over cuts or disorder can remove peaks.

## What stealth cancels

Stealth of a finite periodic box of length $P$ means zero center sums at the allowed nonzero $2\pi h/P$ below $K$. A literally finite line sum cannot vanish on a real open interval by analyticity and its value at zero. Shifting all starts by $d/2$ does not change which sums vanish.

At fixed sample size, expand the product at $b=0$ and rotate its off-diagonal entry by $e^{-ikL}/(ib)$, taking the first face as origin. To first nonzero order the result is
$$
 F=\sin(kd)e^{-ikd}\sum_{\rm full}e^{-2ikx_j}
 +\sin(ks)e^{-iks}e^{-2ikx_{\rm last}} + O(b).
$$
An arbitrary common origin just rotates the expression. At zero contrast all factors are propagation diagonals, so each first derivative contributing to the off-diagonal entry has one insertion $i\sin(ks)$ and the phases on opposite sides enter with opposite signs. This also proves uniformity with two depth derivatives on a bounded interval for the fixed stack. There is no uniform expansion in the number of slabs here. A matched full cell at a stealth harmonic has reflected amplitude $O(b^2)$. In the periodic reference with spacing one the full-prefix sum has modulus $|\sin(jk)/\sin k|$ after $j$ slabs, giving the ripples at this order. If $|x_\ell-\ell|\le h$, the error in that sum is at most $2k j h$ by the chord inequality. Exact stealth at the selected harmonic and approximate prefix ripples are therefore compatible, but only the former is fixed by the full sum.

## Two strict local maxima of the inverse exponent

Use $P=12$, $k=\pi/6$, $d=0.18$ and twelve starts close to $x_j=j$, indexed from zero. Impose zero first and second complex Fourier sums of the cell, choosing $2\pi(2)/12<K<2\pi(3)/12$. The leading sum through slab 5 is
$$
 R=\sin(kd)e^{-ikd}\sum_{j=0}^{5}e^{-2ikx_j}.
$$
The two complex constraints and $R$ have joint real rank six at the lattice. On the last six coordinates the first two harmonics supply four independent real rows: multiplication by the square of the phase turns any vanishing linear combination into a polynomial of degree at most four with six distinct roots. After eliminating those rows the first six coordinates give rank two for $R$. All three complex outputs vanish at the lattice. By the submersion theorem we may therefore prescribe any small $R$ while keeping both total sums zero, with displacements $O(|R|)$. Six real coordinates remain free. Small random choices of them give irregular nonoverlapping stacks.

Set $v=e^{-2ik(5+d)},w=e^{-2ik6}$ and prescribe $R=\tau(v-w)$ for small positive $\tau$. Consider offsets $u$ from the end of slab 5 or the beginning of slab 6. The intervening gap does not change the rotated amplitude. The two expansions on their respective sides are
$$
 R+kvu+O(\tau |u|+u^2+b),\qquad
 R+kwu+O(\tau |u|+u^2+b).
$$
Take $0<b=o(\tau)$, for example $b=\tau^2$. In the scaled variable $u=\tau y$, divide the inverse length scale by $b\tau$. On compact $y$ intervals the two limits are $|v-w+kvy|/(5+d)$ and $|v-w+kwy|/6$. The convergence is twice differentiable there because $v,w$ are noncollinear and the products are analytic. The strict minima occur at
$$
 y_-=-[1-\mathrm{Re}(\bar v w)]/k,\qquad
 y_+=[1-\mathrm{Re}(\bar v w)]/k .
$$
Both are inside the corresponding slab for small enough $\tau$, with positive curvature. Thus two distinct peaks occur, even though the overall Fourier cancellation is unchanged. The leading height enhancement relative to the respective adjacent faces is $|v-w|/|\mathrm{Im}(\bar v w)|$. Changing $R$ to $-\tau(v-w)$ reverses the two derivative signs and removes these near-face minima. This result is local in phase space and does not predict their typical abundance in optimized samples.

## Higher passbands

When $nkd$ is an integer multiple of $\pi$, a complete slab is $\pm I$, so every arrangement is transparent. For $k=\pi/(nd)$ the corresponding unit-spacing periodic cell has trace $-2\cos(k(1-d))$, strictly inside a passband for the above $d$ and all $n$ sufficiently close to one. This is a high frequency above multiple Bragg orders. At other frequencies outside the stealth interval the first-order sum can survive. A positive limiting Lyapunov exponent would need further statistical control. I give no such limit or formula for the observed threshold.

[Klatt, Steinhardt and Torquato](https://arxiv.org/abs/2507.22377), Eq. (1) and the discussion of Fig. 5, motivate the finite-length question. [Yuan, Vanoni and Torquato](https://arxiv.org/abs/2610.02501) treat a related point-scatterer model. The construction here uses finite optical layers. Run python -I -B check.py with NumPy and SciPy for the [finite-cell test](output.txt). Its numerical roots illustrate the mechanism. Exact existence follows from the rank and local minimum arguments.
