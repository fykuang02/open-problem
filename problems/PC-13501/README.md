# When the Coulomb interface instability recurs at the melting of a bubble lattice

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-13501](https://openrsi.foundation/openrsi-physics/commons/p/PC-013501/) · partial result · prepared with OpenAI GPT-6 in Codex.

## A second interface has a different contrast

Suppose there are two competing zero-temperature branches, a liquid of bubbles and a crystal of bubbles. Their internal spacings are short compared with a trial domain period. Let $\chi$ be the indicator of the crystal branch on a two-dimensional periodic region of area $A$, with perimeter $P$, and $\tau>0$ the bare energy per interface length. These phases are distinct from the Fermi liquid and Wigner crystal **inside** the original microemulsion.

Use Fourier coefficients normalized by area. Consider this explicitly restricted energy density for nonzero wavevectors $q=|\mathbf q|$:
$$
\frac{\tau P}{A}
+\frac12\sum_{\mathbf q\ne0}
\left[K(q)|\rho_q|^2+\kappa |z_q|^2+
2c\,{\rm Re}(\rho_q^* z_q)
-2{\rm Re}\{\chi_q^*[g(q)\rho_q+b z_q]\}\right].
$$
Here $\rho$ is the electron density deviation, $z$ a neutral change of internal bubble structure, and $g$ real and even. Take $\kappa>0$, $D(q)=K(q)-c^2/\kappa>0$. Bulk terms and zero modes are to be minimized consistently at the same mean density. In comparing arrangements at fixed fraction these terms cancel. At conventional coexistence compare with the macroscopic two-phase state at that fraction, or use the common tangent in the gated case. Coefficients are phenomenological ground-state ones, including zero-point corrections.

Eliminating $z$ first replaces $g$ by $G(q)=g(q)-bc/\kappa$ and adds an arrangement-independent term by Parseval. Minimizing in $\rho$ then gives $\rho_q=G(q)\chi_q/D(q)$. Since $\sum_{q\ne0}|\chi_q|^2=f(1-f)$ for fraction $f$, the excess over the macroscopic reference is
$$
\Delta e=\frac{\tau P}{A}-\frac12\sum_{\mathbf q\ne0}[\Lambda(q)-\Lambda(0)]|\chi_q|^2,\qquad
\Lambda(q)=G(q)^2/D(q).
$$
Here 0 denotes the long-wavelength limit. Assume bounded $\Lambda$ with a regular ultraviolet completion. The reference follows by scaling a fixed domain pattern to infinite size and dominated convergence. In the gated case the bulk density shift between branches in this linear response model is $G(0)/D(0)$. For unscreened Coulomb both macroscopic densities coincide, yet $G(0)$ can survive as a mismatch in the relaxed density derivatives of the two branch energies (up to sign).

## When the instability recurs

Take $g(q)=g(0)+O(q^2)$. In the two cases one obtains $\Lambda(q)-\Lambda(0)=Bq+O(q^2)$, with
$$
B=\begin{cases}
G(0)^2/C & D(q)=C/q+O(1),\\
\alpha G(0)^2/D_0^2 & D(q)=D_0-\alpha q+O(q^2).
\end{cases}
$$
$C,D_0,\alpha$ are positive. For equal stripes of period $L$ the nonzero coefficients have squared magnitude $1/(\pi^2 j^2)$ for odd integers $j$, and vanish otherwise. Summing the linear term up to order $L$ harmonics and bounding the rest by the convergent square tail gives
$$
L\Delta e=2\tau-\frac{B}{\pi}\log(L/a)+O(1).
$$
The low-frequency quadratic remainder contributes only $O(1)$ here and $a$ is a fixed reference length. Thus the conventional two-phase crossing is preempted for any nonzero **relaxed** contrast under these assumptions. No inference about stripe optimality follows. In particular a large direct $g(0)$ and comparably large internal relaxation can give a very small log coefficient.

## Compensation, with a bound for arbitrary geometries

If $g(0)=bc/\kappa$, charge coupling at finite wavevector need not vanish. Then $\Lambda(0)=0$. Suppose
$$
\Lambda(q)\le M(1-e^{-a^2 q^2})
$$
for some $M,a>0$, possible for the compensated analytic coupling above. Let $X$ be an isotropic Gaussian displacement of coordinate variance $2a^2$, interpreted periodically. Parseval and the translation inequality for finite-perimeter sets give
$$
\sum_q(1-e^{-a^2q^2})|\chi_q|^2
=\frac1{2A}\mathbb E\int|\chi(r+X)-\chi(r)|\,d^2r
\le \frac{a\sqrt{\pi}}2\,P/A.
$$
Indeed the square of an indicator difference equals its absolute value, and translating by a vector changes area by at most perimeter times its length. Thus **all patterns** obey
$$
\Delta e\ge(\tau-Ma\sqrt{\pi}/4)P/A.
$$
For instance take $G(q)=u(1-e^{-a^2q^2})$ and $D(q)\ge d_*>0$, giving $M=u^2/d_*$. This is compatible with either interaction and nonzero $g(0)=bc/\kappa$. Above the stated tension threshold a direct first-order switch of branch under an independent uniform splitting is possible within this binary model. At compensation the relaxed bulk density slopes coincide. A crossing driven by density alone would consequently need a higher-order degeneracy and is not generically predicted. Allowing another order parameter or additional nonanalytic terms could invalidate this example.

The useful microscopic test is therefore to relax the two bubble phases **separately** and compare slopes or density contrast before reapplying the original interface argument.

## Context and scope

No earlier same-problem submission was found for PC-13501.

[Spivak and Kivelson](https://arxiv.org/abs/cond-mat/0510422) pose the second melting question. The stripe logarithm is based on the [Coulomb-frustrated separation mechanism](https://arxiv.org/abs/cond-mat/0408066). See also [the dipolar boson comparison](https://arxiv.org/abs/1412.3471) and [the density-window bound](https://arxiv.org/abs/2309.03961). The additions here are the relaxed cancellation criterion and a sufficient inequality covering all shapes at compensation.

The criterion requires the relaxed contrast of the two bubble phases, not just the charge of one bubble. Its value and the line energy in the microscopic system are unknown. The functional excludes competing hexatic order and does not determine the actual melting sequence.

## Reproduction

Run `python -B -X utf8 check.py` from this folder. Python 3 (standard library only). See [output](check_output.txt) and [research notes](log.md). The Fourier sums check the logarithmic coefficient and a compensated test kernel. They illustrate the analytic bounds and do not estimate the parameters of a real sample.
