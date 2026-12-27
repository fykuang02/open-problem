# PC-11034 · An analytic threshold kernel and sharp nuclear regularity for one Coulomb center

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011034/) · Partial result for a single nucleus and electron in three dimensions

Let $H_a=-\Delta-2Z/|x-a|$, $Z>0$, with the ordinary Coulomb realization. Write $S_a^d(E)$ for its continuum density **per unit energy**, and $\Pi_{n,a}$ for the orthogonal projection onto the full level $E_n=-Z^2/n^2$, without spin. For any $\sigma>0$ put $W(x)=e^{-\sigma\langle x\rangle}$, $\langle x\rangle=(1+|x|^2)^{1/2}$.

There is a kernel $A_a(E)$ such that $W A_a(E)W$ is holomorphic in trace norm in a disk about zero and

$$
\begin{aligned}
(1-e^{-2\pi Z/\sqrt E})S_a^d(E)&=A_a(E) && (E>0),\\
\frac{n^3}{2Z^2}\Pi_{n,a}&=A_a(E_n) && (E_n\text{ in the disk}).
\end{aligned}
\tag{1}
$$

The first formula is local to the disk as well. The weighted holomorphy holds with values in $C^{2,1/2}$ in $a$ on each compact ball. The Hölder exponent of the second nuclear derivatives is sharp even in weighted operator norm at $E=0$.

**Classical inputs.** After the change of variables $r\mapsto Zr$, $E=Z^2\epsilon$, the channelwise content of (1) is classical. The energy-analytic regular solution, the factor $(1-\exp(-2\pi Z/\sqrt E))^{-1}$ and normalized bound states are part of Coulomb-function theory. Full weighted low-energy expansions for attractive Coulomb-type potentials are also known. See [DLMF 33.14.4–14, after Seaton and Humblet](https://dlmf.nist.gov/33.14) and [Fournais and Skibsted, (1.2) and Theorems 1.1–1.2](https://arxiv.org/pdf/math-ph/0306051), respectively. Section 1 records conventions and normalization. The claims advanced here are trace-norm holomorphy after summing channels with exponential weights, and sharp regularity under translation of the nucleus in Sections 2 and 3.

Thus the continuum density has a finite nonzero right limit and a full Taylor asymptotic expansion with a flat correction. The density on the negative side after deleting the levels is zero. The second line of (1) concerns the *deleted masses*, giving independent access to the same analytic function. These statements address the model threshold only. They do not supply multicluster threshold limits or justify threshold estimates on a general molecule.

## 1. The analytic candidate

Use a real orthonormal basis $Y_{\ell m}$ of spherical harmonics, $m=-\ell,\ldots,\ell$. Let $u_{\ell m}(x,E)=r^\ell Y_{\ell m}(\hat x)f_\ell(r,E)$, $r=|x|$, where the regular radial solution has series coefficients

$$
f_\ell=\sum_{j\ge0}c_j r^j,\quad c_0=1,\quad c_{-1}=0,\qquad
j(j+2\ell+1)c_j=-2Zc_{j-1}-Ec_{j-2}\quad(j\ge1).
$$

This follows by substitution in $(H_0-E)u=0$, with subscript zero denoting the nuclear position. The candidate kernel is

$$
A_a(E;x,y)=\sum_{\ell,m}b_\ell(E)
 u_{\ell m}(x-a,E)u_{\ell m}(y-a,E),\qquad
b_\ell(E)=\frac{2Z\,4^\ell}{((2\ell+1)!)^2}
\prod_{j=1}^\ell(Z^2+j^2E).
\tag{2}
$$

Use a bilinear product, without conjugating the second analytic factor.

For positive $E=k^2$, apply [Dereziński and Richard, (2.26) and Proposition 3.13, (3.28)](https://arxiv.org/pdf/1712.04068) to the radial half-line with parameters $\beta=2Z$ and $m_{\rm rad}=\ell+1/2$. Their regular solution divided by $r$ is $(2k)^{\ell+1}r^\ell f_\ell/(2\ell+1)!$ by normalization at zero. The remaining half-line coefficient is

$$
\frac{e^{\pi Z/k}}{4\pi k}|\Gamma(\ell+1+iZ/k)|^2.
$$

The gamma recurrence and $|\Gamma(1+it)|^2=\pi t/\sinh(\pi t)$ give exactly the first line of (1) on finite angular sums. The convergence below gives the extension to the weighted spaces by density.

At $E_n$ all terms with $\ell\ge n$ vanish. For $\ell<n$ the normalized hydrogen radial function, with respect to $r^2dr$, is

$$
(2Z/n)^{3/2}\sqrt{\frac{(n-\ell-1)!}{2n(n+\ell)!}}
\,e^{-t/2} t^\ell L_{n-\ell-1}^{2\ell+1}(t),
\qquad t=2Zr/n.
$$

This is verified by the Laguerre equation. The norm follows from Laguerre orthogonality with weight $e^{-t}t^{2\ell+1}$ and the diagonal coefficient $2n$ of multiplication by $t$ at degree $n-\ell-1$. These are the full levels by separation of variables, since the regular confluent hypergeometric solution must terminate to decay at infinity. Using $L_{n-\ell-1}^{2\ell+1}(0)=\binom{n+\ell}{2\ell+1}$, the square of the leading coefficient of $r^\ell$ is

$$
(2Z/n)^{3+2\ell}\frac{(n+\ell)!}{2n(n-\ell-1)!((2\ell+1)!)^2}
=\frac{2Z^2}{n^3}b_\ell(E_n).
$$

Uniqueness of the regular solution proves the second line.

## 2. Uniform summation and translated second derivatives

Take $|E|\le\delta^2$, with $0<\delta<\sigma/4$. Write $D_j=j!|c_j|$. Then $D_j\le 2Z D_{j-1}/(j+1)+\delta^2 D_{j-2}$, with the last term omitted at $j=1$. Induction starting after a fixed finite number of indices yields $D_j\le C_\delta(2\delta)^j$, uniformly in $\ell$. Hence $|f_\ell|\le C_\delta e^{2\delta r}$. Set $\eta=\sigma-2\delta$ and

$$
B_\ell^2=\frac{(2\ell+2)!}{(2\eta)^{2\ell+3}}+\frac{(2\ell)!}{(2\eta)^{2\ell+1}}.
$$

For each such $u=u_{\ell m}$, radial integration bounds $\|Wu\|_2+\|Wu/r\|_2$ by $C B_\ell$. In the distributional equation there is no delta mass at zero, by the regular series and vanishing boundary flux. Interior Laplacian estimates on unit cubes with enlarged neighborhoods give

$$
\sum_{|\alpha|\le2}\|W\partial^\alpha u\|_2
\le C(\|Wu\|_2+\|W\Delta u\|_2)\le C' B_\ell .
\tag{3}
$$

Indeed the weight varies by bounded factors there and the neighborhoods have bounded overlap. These bounds also hold for translates over any fixed compact ball, with a changed constant. Translations are strongly continuous in these weighted spaces by approximation. Consequently $a\mapsto Wu(\cdot-a)$ is twice continuously differentiable into $L^2$.

For $|h|\le1$, denote translation differences by $\Delta_h$. One has $\|W\Delta_h u\|_{H^1}\le C |h|B_\ell$ by (3). For the difference of $u/r$, the term $(\Delta_h u)/r$ has weighted norm at most $C|h|B_\ell$ by Hardy's inequality on $W\Delta_h u$. For the other term, use the local $L^\infty$ bound on the translated $u$ from (3) and

$$
\||\cdot-h|^{-1}-|\cdot|^{-1}\|_2=C |h|^{1/2}.
$$

This follows by scaling since the difference for a unit shift decays as $r^{-2}$ and both singularities are locally square integrable. Outside radius three the pointwise difference is at most $C|h|$. Applying the first inequality in (3) to $\Delta_h u$ and using the equation proves the $C^{2,1/2}$ bound $C B_\ell$ for the translated factor.

The trace norm of each weighted rank-one kernel is the product of its $L^2$ norms, and the same product estimate up to a fixed constant holds for the nuclear Hölder norm by Leibniz. Finally

$$
|b_\ell(E)|\le C_{Z,\delta}
\frac{4^\ell \delta^{2\ell}(\ell!)^2}{((2\ell+1)!)^2}
$$

because $\prod_{j\ge1}(1+Z^2/(j^2\delta^2))<\infty$. The sum of $(2\ell+1)\sup |b_\ell|B_\ell^2$ converges by the ratio test, with limiting ratio $\delta^2/(4\eta^2)$. Holomorphy in the claimed norm follows directly by Cauchy expansion on the energy circle. Pointwise scalar Cauchy formulas for the factors give coefficient bounds $C B_\ell\delta^{-2j}$ in the same translated Hölder norm by the preceding estimates and integration, yielding norm convergence on smaller disks. This also justifies termwise differentiation and the power series at zero.

## 3. The sharp obstruction and continuum integration

Choose a smooth radial test $g$ supported in a small annulus such that $A_0(0)g$ is a nonzero multiple of $f_0(r,0)$. Such a choice is possible by (2), since $b_0=2Z$ and $f_0(0,0)=1$. Use $W^{-1}g$ as the fixed weighted input. Before output weighting the result is

$$
[A_a(0)g](x)=[A_0(0)g(\cdot+a)](x-a).
$$

Taking the nuclear Laplacian produces the translated spatial Laplacian of the right-hand profile, terms with one spatial derivative and a derivative of $g$, and a term with $\Delta g$. Those last terms vary by $O(|a|)$ in weighted $L^2$ by (3) and the summable estimates. In the first term replacing $g(\cdot+a)$ by $g$ also costs $O(|a|)$ in that norm. The singular part of the resulting spatial Laplacian is a nonzero multiple of $1/r$, since $\Delta f_0(r,0)=-2Z f_0(r,0)/r$ and $f_0(r,0)=1-Zr+O(r^2)$. On $|x|\le2|a|$ the translated inverse-distance difference has norm $c|a|^{1/2}$ with $c>0$ by scaling. The bounded remainders cost $O(|a|^{3/2})$ there and $W$ is bounded below. This proves sharpness.

For instance, a continuum integral over $0<E<\epsilon$ acting on data $G(a,E)$ can now be differentiated twice under the integral locally in $a$ if $W^{-1}G$ is $C^2$ in $a$ with those norms bounded by an integrable function of $E$. The result is in $W^{-1}L^2$. The scalar prefactor in (1) is bounded near zero, and its difference from one is flat from the right. Without a corresponding input estimate this is not a statement about every molecular wavefunction.

For the original difficulty see [Jecko, §4](https://arxiv.org/pdf/1303.5833). [Skibsted and Wang](https://arxiv.org/abs/2304.11904) address general two-cluster limits. Here the explicit radial density is the input, and the extra estimates concern the joint trace-norm expansion and its exact nuclear modulus.

[Check](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` for normalization, recurrence, summation and cusp checks.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, mpmath 1.3.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
