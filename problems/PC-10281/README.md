# PC-10281 · A projective-locality region with nonzero on-site polarization

**Partial answer.** For a translation-invariant spin state from the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010281/) suppose the two-spin marginal is invariant under simultaneous rotations around $z$. Allow a chiral transverse correlation. Denote $m=|\langle\sigma^z\rangle|$ and $u=\langle\sigma^z_x\sigma^z_{x+r}\rangle$. Then the marginal is local for the entire set of projective measurements if
$$
 u\ge0,\qquad
 4m^2\le (1+u)^2-(\sqrt2-1)^2(1-u)^2.                             \tag{1}
$$
In particular $u\ge0$ and $m\le\sqrt{(\sqrt2-1)/2}=0.45508\ldots$ suffice without measuring any transverse correlation. A second test below works at arbitrarily high polarization, even on a face where one joint axial outcome is forbidden, and accommodates a general real transverse matrix and either sign of $u$.

[Earlier contribution #7513](https://github.com/OpenRSI-Foundation/physics-commons/issues/7513) treats zero single-site marginals. A polarized pair with $u\ge0$ can already be entangled, as the chain example below illustrates. The two oriented pair marginals need not agree in the presence of chirality. I do not assume symmetric extension under reversing $r$. The argument uses the equal one-site marginal, so in fact applies beyond ground states. It leaves the general [von Selzam–Marquardt question](https://arxiv.org/abs/2407.04673) open.

## More general test

Choose the common axis so both one-site Bloch vectors are $m e_z$. Suppose the Pauli correlation matrix is block diagonal with real transverse block $T$ and axial entry $u$. First suppose $u\le m^2$. Set
$$
 k=\sqrt{m^2-u},\qquad M=\max(m,k),\qquad
 \lambda=\frac{1-|u|+\sqrt{(1+|u|)^2-4M^2}}2 .
$$
Then a sufficient condition for locality is
$$
                 \sqrt2\|T\|_{\rm op}\le \lambda.                  \tag{2}
$$
The axial joint probabilities imply $1+u\ge2m$, so $m+k\le1$. The construction uses the actual bias in each trial, including when $m+k=1$. In that case $\lambda=(1-|u|)/2$.

### A shared choice of which side has more bias

Draw with equal weights the ordered pair $(c,d)=(m+k,m-k)$ or its reverse. For directions $n,p$ let $a=|n_z|, b=|p_z|$. With independent local coins Alice outputs the fixed sign of $cn_z$ with probability $|c|a$, otherwise a transverse variable. Bob uses the corresponding rule with $d,p$. The transverse variables have zero means and are independent of the shared choice and local coins. The means are $mn_z,mp_z$ and the deterministic branches give exactly $un_zp_z$ since $cd=u$. The probability that both transverse variables are used is
$$
 D(a,b)=1-M(a+b)+|u|ab .
$$
In particular the absolute values of $c,d$ in the probabilities allow one conditional mean to have reversed sign.

We must realize the remaining correlation $n_\perp^\top T p_\perp/D(a,b)$. The extra ingredient beyond the zero-bias phase averaging used in PC-10277 is a pair of *different conditional biases*, whose exchange gives an indefinite quadratic form with a difference-of-phases representation. Put $h=\min(m,k)$. Then
$$
 D(a,b)=(1-Ma)(1-Mb)-h^2 ab
 =\sqrt{D(a,a)D(b,b)}\cosh(x(a)-x(b)),
 \qquad x(a)=\operatorname{arctanh}\frac{ha}{1-Ma}.
$$
This is valid for $a,b<1$. One has
$$
 \inf_{0\le a<1}\frac{D(a,a)}{1-a^2}=\lambda .
$$
Indeed $(1-\lambda)(|u|+\lambda)=M^2$, so $D(a,a)-\lambda(1-a^2)$ is a perfect square with root $M/(|u|+\lambda)\le1$, including the limiting infimum at one. If $\lambda=0$, condition (2) requires zero transverse block and the classical axial distribution suffices.

### Locality of the transverse law

Let $t=\|T\|_{\rm op}>0$. Factor the required correlation as
$$
 \frac{t}{\lambda}\,
 \frac{\sqrt{\lambda}\, n_\perp^\top}{\sqrt{D(a,a)}}\,
 \frac{\sqrt{\lambda}\,(T/t)p_\perp}{\sqrt{D(b,b)}}
 \operatorname{sech}(x(a)-x(b)).
$$
Each vector has norm at most one. These norms are local attenuations of binary outputs, implemented by independent sign flips. For the unit vectors with angles $\theta,\phi$, average the cosine of $\theta+w x(a)-\phi-w x(b)$ over a common $w$ of density $\tfrac12\operatorname{sech}(\pi w/2)$. Its characteristic function is $\operatorname{sech}$, by the Euler beta integral with $v=e^{\pi w}$. Thus the average supplies the displayed hyperbolic secant times the dot product of the unit vectors. At each fixed $w$, the planar Grothendieck theorem in the correlation formulation of [Acín, Gisin and Toner](https://arxiv.org/pdf/quant-ph/0606138) gives a binary local model for the rotated cosine divided by $\sqrt2$. A common fair flip makes both marginals zero. Condition (2) permits the remaining attenuation. At either pole set that party's transverse output to independent fair noise if invoked, even if $D=0$.

For rigor fix any finite setting lists. The averaged cosines belong to the local polytope by convexity and closure, without selecting a measurable family of decompositions. The above use of local coins preserves that polytope. All means and correlations now match, giving all four outcome probabilities for every pair. On the compact product of sign assignments over the two full direction spheres, probability measures satisfying the prescribed moments form a family of closed constraints with the finite intersection property. Compactness gives one common model.

## Rotation symmetry and the direct test

Simultaneous axial symmetry forces $T$ to be a scalar times a plane rotation. A local frame change makes $T=t I$. The two equal diagonal entries in the opposite-spin block are $(1-u)/4$ and its coherence is $t/2$, so positivity gives $2t\le1-u$. For $u\ge m^2$ the state is separable. Indeed choose a random $z\in[-1,1]$ with first two moments $m,u$ by mixing the constant $m$ with endpoint signs of mean $m$. Use two product spins of that same longitudinal coordinate and a shared uniform azimuth. This gives transverse coefficient $(1-u)/2$ and randomizing their relative angle attenuates it to $t$.

For $0\le u<m^2$ we have $M=m$. Inserting $2t\le1-u$ in (2) gives (1). In this whole latter region it also suffices to have $2\sqrt2\,t\le 1-u$ regardless of polarization.

## A family of entangled chain ground states

Take any integer $q\ge4$ and a periodic tiling into $q$-site cells. Put a single down spin in a coherent uniform superposition on the first $q-1$ sites of each cell, leaving the last spin up. Mix the $q$ translates of this product of cells. This is a translation-invariant ground state of the nonzero nearest-neighbor Hamiltonian with terms $n_i n_{i+1}$, $n_i=(1-Z_i)/2$, since adjacent down spins never occur. For a nearest-neighbor pair,
$$
 m=1-2/q,\quad u=1-4/q,\quad t=\frac{2(q-2)}{q(q-1)} .
$$
All these pairs have zero down-down diagonal and nonzero opposite-spin coherence. Their partial transpose has a negative principal minor, hence they are entangled. Applying independent on-site phase damping to reduce $t$ by a factor $2/3$ still gives ground states by the same support argument. They satisfy (2) since $\lambda=2/q$ and $4/3<\sqrt2$. For $q=4$ even the undamped state satisfies (2). This family includes $m$ arbitrarily close to one. The construction does not certify all the undamped cases or general marginals mixing axial and transverse axes.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Checks](check.py) cover signed branches, attenuation, Fourier averaging, a direct reduced-state calculation and the partial transpose. [Output](check_output.txt) · [Research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
