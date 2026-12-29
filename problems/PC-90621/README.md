# A square-integrable shear mode at the continuum threshold and its contact slope

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90621](https://openrsi.foundation/openrsi-physics/commons/p/PC-090621/) · Research extension · Pending independent review

## Result and dependencies

Use [#4227](https://github.com/OpenRSI-Foundation/physics-commons/issues/4227) with collision kernel $|(\xi-\eta)\cdot\omega|$ integrated over the full sphere. On the azimuthal sector $S$ of order one let $z=\xi_z$, $r=|\xi|$ and
$$
 B_k=-\nu(r)+K-ikz,\qquad \nu_0=4\sqrt{2\pi}.
$$
The earlier enclosure developments include [#5331](https://github.com/OpenRSI-Foundation/physics-commons/issues/5331), [#5392](https://github.com/OpenRSI-Foundation/physics-commons/issues/5392) and [#5846](https://github.com/OpenRSI-Foundation/physics-commons/issues/5846). For comparison with collision gap estimates see [Baranger and Mouhot](https://arxiv.org/abs/math/0607532). [Xinyi Bai, #6080](https://github.com/OpenRSI-Foundation/physics-commons/issues/6080) obtains a real branch ending at $-\nu_0$ for $11.975<k_c\le11.99$. Denote its [pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/9d0ac2342049ceaf01bb9546664a5ddd7ec3e1e3/pc-90621/proof.md) by P.

Here are two additional conclusions with separate inputs.

1. **Threshold state.** For *any* sequence of real shear eigenpairs with $k\to k_*>0$ and $\lambda\downarrow-\nu_0$, normalized eigenvectors are precompact in $L^2((1+r)^2d\xi)$. Every limit is an actual threshold eigenfunction at $k_*$. This implication uses just the collision kernel. Applying P Theorem 1 gives a nonzero mode at $k_c$.
2. **Linear contact.** Taking in addition the uniform eigenvector and sign estimates in the last strip of P §§8–10 as inputs, there is a finite $v>0$ with
$$
 \lambda(k)+\nu_0=v(k_c-k)+O((k_c-k)^{5/4}),\qquad
 \lambda'(k)=-v+O((k_c-k)^{1/4}).
$$
A formula for $v$ is given below. No numerical value or analytic continuation through the continuous spectrum is claimed. The computer-assisted bounds in P have not been independently certified here.

## 1. A compact operator at the threshold

Put $a(r)=\nu(r)-\nu_0$ and
$$
 T(k,s)f=(s+a(r)+ikz)^{-1}Kf,\qquad s\ge0 .
$$
Work with $k$ in a compact subinterval of $(0,\infty)$. Near zero $a(r)=\nu_0 r^2/6+O(r^4)$ and for large $r$ it is comparable to $r$. The kernel of $K$ from P Lemma 1, with $h=\xi-\eta$, is
$$
(2\pi)^{-1/2}\left[
 \frac4{|h|}\exp\left(-\frac{|h|^2}{8}
 -\frac{((\xi+\eta)\cdot h/|h|)^2}{8}\right)
 -|h| e^{-(|\xi|^2+|\eta|^2)/4}\right].
$$
The absolute kernel is integrable in either variable uniformly in the other by the Gaussian in $h$, so $K$ is bounded on $L^2$. For $|\xi|\le 1$ the row is uniformly in $L^2(d\eta)$, and changing $\xi$ from 0 to a vector of length $r\le1/4$ changes the row by $O(\sqrt r)$ in that norm. Indeed on $|\eta|\le 2r$ both squared norms integrate to $O(r)$ from the inverse distance. On the complement the derivative of the kernel along the segment has modulus at most $C|\eta|^{-2}e^{-c|\eta|^2}$, by differentiating the displayed expression, and the squared difference integrates to $O(r^2/r)$. The row at zero is radial. The shear character therefore gives
$$
 |K f(\xi)|\le C \sqrt r\,\|f\|_2\quad(r\le1/4,\ f\in S).
$$
This cancellation matters at the equator $z=0$. In polar coordinates with $\mu=z/r$,
$$
 \int_{-1}^1 \frac{r^3\,d\mu}{a(r)^2+k^2r^2\mu^2}
 =\frac{2r^2}{k a(r)}\arctan\frac{kr}{a(r)}\le C.
$$
Consequently the norm of $T(k,s)$ restricted at the output to $r<\rho$ is $O(\sqrt\rho)$ uniformly in $s\ge0$. On a compact annulus the operator is Hilbert–Schmidt by the kernel formula. On $r>R$ its norm is $O(R^{-1})$ for large $R$. This proves compactness into unweighted $L^2$, including $s=0$ where the bare multiplier is unbounded.

In fact in unweighted operator norm for $0<s<1$,
$$
 \|T(k,s)-T(k_*,0)\|\le C(s^{1/4}+|k-k_*|).
$$
The $k$ change follows by a relative multiplier bound since $|z/(s+a+ikz)|\le1/k$. At fixed $k$ the $s$ change costs an extra factor bounded by $\min(1,s/a)$. For the squared norm integrate $C\min(1,s^2/r^4)$ in $dr$ near zero, obtaining $O(\sqrt s)$, and use $O(s^2)$ outside this region. The same continuity estimate holds into the weighted space since $(1+r)/a$ is bounded away from the origin (on each $r\ge\rho>0$).

Take normalized eigenvectors $f=T(k,s)f$. Compactness of $T_*:=T(k_*,0)$ gives precompactness in $L^2$, and continuity into the weighted space gives strong convergence there along the same subsequences. Each limit lies in the nonzero finite-dimensional eigenspace
$E=\ker(I-T_*)=\ker(B_{k_*}+\nu_0)$. This is an eigenvalue at the edge of the essential spectrum. Indeed normalized shear functions supported in shrinking balls converge weakly to zero, multiplication by $a+ik_*z$ there tends to zero, and the restriction of $K$ to inputs in the unit ball is Hilbert–Schmidt by symmetry. Thus a singular sequence exists even after removing any finite-dimensional space.

Write $\|\cdot\|_w$ for the weighted norm. For later use,
$$
 \mathrm{dist}_w(f,E)\le C(s^{1/4}+|k-k_*|).
 \tag{1}
$$
The unweighted bound follows from the closed range of $I-T_*$ and the residual estimate. If $g$ is the unweighted projection onto $E$, use $f-g=(T(k,s)-T_*)f+T_*(f-g)$ and boundedness into the weighted space.

## 2. What is needed from the last strip

Let $Jf(\xi_\perp,z)=f(\xi_\perp,-z)$, and use inner products linear in the second argument. The forms
$$
 A(g,f)=\langle Jg,f\rangle,\qquad D(g,f)=\langle Jg,iz f\rangle
$$
are Hermitian because $Jz=-zJ$. We need a uniform positive lower bound on both $A(f,f)$ and $D(f,f)$ for unit branch vectors near the endpoint. Pointwise strict positivity alone would be insufficient.

Here is the precise link to P. Use the even and odd real representatives $f_e+i f_o$ after removal of the azimuthal phase. Then
$$
 A(f,f)=\|f_e\|^2-\|f_o\|^2,\qquad
 D(f,f)=\frac2k\big(\langle f_e,K_e f_e\rangle-\|(s+a)^{1/2}f_e\|^2\big).
$$
The second equality follows by taking the even part of the eigenvalue equation. These are the two sign tests of P Proposition 8 and Lemma 11(6),(2). Specifically we take as inputs the strictly positive **uniform lower bounds for these numerator tests** on the finitely many endpoint derivative leaves in P Part C/D, in the normalization $\alpha=1$ of P Lemma 10. They concern $s>0$ only. We also use the uniform upper bounds there for the finite coefficient vectors $c_e,c_o$ and the remainder $h^\perp$ of P Lemma 10. These follow in its notation from the fixed leaf trials, the bounds on $u,w_o,h^\perp$ and the fixed matrices.

To see that this normalization suffices, those latter bounds give $\|K^{1/2}f\|\le C$ by $\|K^{1/2}f\|^2=\sum_\sigma c_\sigma^*G_\sigma c_\sigma+\|h^\perp\|^2$ with $\sigma=e,o$, using positivity on $S$ from P. If $\|f\|_2$ were unbounded along $k\uparrow k_c$, the unit vectors would then have $Kf_{\rm unit}\to0$. A subsequential limit from §1 would have $Kf_*=0$ and $f_*=T_*f_*=0$, impossible. So the two positive bounds persist after unit normalization. This explains the additional certificate hypothesis in conclusion 2 without treating a sign at $s=0$ as computer-verified.

## 3. A finite-dimensional argument for the slope

Now $k_*=k_c$, $d=k_c-k>0$ and $s=\lambda(k)+\nu_0$. Since $JB_{k_c}J=B_{k_c}^*$, for **every** $g\in E$ the eigenvalue equation gives
$$
 (s/d)A(g,f)=D(g,f). \tag{2}
$$
Let $\mathcal C$ be the compact set of all unit-vector accumulation points along the branch. For any $f_j\to g_0\in\mathcal C$, test (2) against $g_0$. It follows that $s_j/d_j\to v_0=D(g_0,g_0)/A(g_0,g_0)>0$, and $D(g,g_0)=v_0 A(g,g_0)$ for all $g\in E$. Different values $v_0$ give mutually $A$-orthogonal vectors by Hermitian symmetry. Each has positive $A$-norm, so there are at most $\dim E$ such values even if the pencil on all of $E$ is singular. The continuous function $s/d$ has a connected cluster set and is bounded by the subsequence argument. Its limit is therefore a single $v$, the above quotient for **any** $g_0\in\mathcal C$.

By (1), write $f=g+O_w(d^{1/4})$ with $g\in E$. Take $g_0\in\mathcal C$ sufficiently near $f$ to have $|A(g_0,f)|\ge c>0$ uniformly. This is possible by precompactness and the sign bound. In (2),
$$
 (s/d-v) A(g_0,f)=(D-v A)(g_0,f-g)=O(d^{1/4}).
$$
Finally P Proposition 8 gives $-\lambda'=D(f,f)/A(f,f)$ in the interior, also obtained by differentiating against the left eigenvector $Jf$. Since $(D-(s/d)A)(g,f)=0$ and $f-g=O_w(d^{1/4})$, this quotient differs from $s/d$ by $O(d^{1/4})$. This proves both assertions without a simplicity hypothesis on the threshold itself.

The test computes an angular norm for the local quadratic model and verifies the finite-dimensional Hermitian orthogonality argument on a singular pencil. It does not re-run or replace the enclosures in P.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, checks and writing. Earlier grades do not apply to these results.
