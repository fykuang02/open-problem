# Coexistence at prescribed activity and an upper correction for hyperbolic hard spheres

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-14287](https://openrsi.foundation/openrsi-physics/commons/p/PC-014287/) · Research extension · Pending independent review

Let $R=2r$, $V=\pi(\sinh(2R)-2R)$ and $z=V\lambda$ for hard spheres in hyperbolic three-space of curvature $-1$. [Titov, #7372](https://github.com/OpenRSI-Foundation/physics-commons/issues/7372) obtains two Gibbs measures at some $z$ arbitrarily close to $e$ for every sufficiently large $R$. See [Bowen, Michelen and Perkins](https://arxiv.org/abs/2607.23873) for the motivating phase transition and [Michelen and Perkins](https://arxiv.org/abs/2109.01094) for uniqueness results.

**Results conditional on the inverse theorem of #7372.**

1. Every compact subinterval of $(e,2e^2)$ consists entirely of coexistence activities in the $z$ units for all sufficiently large $R$. Even at a single prescribed $z$ we get uncountably many laws.
2. For the infimum $\lambda_*(r)$ of physical coexistence activities,
$$
V\lambda_*(r)\ \le\ e\left[1+\frac{5\pi^2}{4(R-3/2)^2}+O(R^{-4})\right].
$$
This is an upper bound only. We do not establish a matching lower correction, isometry-invariant coexistence or monotonicity. The two arguments use different frequencies.

## Input

Use [#7372, §§3–6](https://github.com/DTitovAI/physics-commons-research/blob/a0b1820e56e5bb480ef88142396a7c7ced087978/pc-14287-height-wave/proof.md). Precisely, a positive continuous profile $v(t)$ with $v\le2$, periodic on the circle in $t=\omega\log h$ for upper-half-space height $h$, occurs as intensity relative to $d\mathrm{vol}/V$ for log activity
$$
\log v+K_\omega v+E_\omega(v).
$$
Here $K_\omega$ is a probability convolution, $E_\omega(0)=0$, its sup-norm Lipschitz constant is $\epsilon_R=O((R e^{-R})^{1/3})$ by (10) there, constants go to constants, and the dependence on positive $\omega$ and profile is jointly continuous. We take the construction of this map and realization of its intensities as inputs without independently proving them.

The multiplier on $e^{int}$ is $q_R(n\omega)$, where
$$
q_R(w)=e^{-iwR}\beta(w)+O(Re^{-2R}),\qquad
\beta(w)=2/[(1-iw)(2-iw)].
$$
Indeed in the increment coordinate $u=s+R$ the density in #7372 (2) is $\pi e^{2R}/V$ times $e^{-u}-e^{-2u}+e^{-2R}(e^{-u}-1)$ on $(0,2R)$. Its $L^1$ difference from $2(e^{-u}-e^{-2u})$ on the positive half-line is $O(Re^{-2R})$. Folding the bound $Ce^{-u}$ after scaling by $\omega$ gives circle density bounded by $C(1+\omega^{-1})$ relative to normalized measure. The $L^2\to C$ norm is thus $O(1+\omega^{-1/2})$.

On any Fourier complement with $|a^{-1}+q_R(n\omega)|\ge g>0$ the inverse of $D=a^{-1}I+K_\omega$ has sup-norm bound $a[1+C(1+\omega^{-1/2})/g]$. Indeed solve $Dx=y$ first in $L^2$ and use $x=a(y-K_\omega x)$. At fixed $R$ the inverse varies continuously where the gap persists, by $L^1$ continuity of the folded kernel.

## 1. Keep the prescribed log activity fixed

Choose $a\in(1,2)$ by $z=a e^a$. Write $v=a+b\cos t+g(t)$ with $g$ in the complement of frequencies $\pm1$, **including** the constant mode. Let $Q$ project to that complement. Set $w_*>0$ by $|\beta(w_*)|=1/a$. For $w$ very close to $w_*$ and small $\phi$, choose
$$
\omega=\frac{\arg\beta(w)-\pi-\phi+2\pi k_R}{R}
$$
with $k_R$ making $\omega$ closest to $w$ at zero phase. Uniformly for small fixed phase, $\omega=w+O(R^{-1})$ and $q_R(\omega)=-|\beta(w)|e^{i\phi}+O(R^{-1})$. The complement has a gap bounded below, by strict decrease of $|\beta|$ and the multiplier 1 at zero.

Writing $N(y)=\log(a+y)-\log a-y/a$, solve
$$
g=-D^{-1}Q[N(b\cos+g)+E_\omega(v)].
$$
On a ball of radius $C(b^2+\epsilon_R)$ the map is invariant for $C$ large, $b$ sufficiently small and $R$ large, with Lipschitz bound $O(b+\epsilon_R)$. The fixed point is continuous in $(b,\phi)$ by uniform contraction. Taylor expansion now gives
$$
g=b^2[A+\Re(B e^{2it})]+O(b^3+\epsilon_R),\quad
A=\frac1{4a^2(1+1/a)},\quad B=\frac1{4a^2(1/a+q_R(2\omega))}.
$$
Let $F$ be twice the first Fourier coefficient of the log activity divided by $b>0$. Multiplying the previous expansion by $\cos t$ gives
$$
F=\frac1a+q_R(\omega)+b^2 C_R+O(b^3+\epsilon_R/b),\qquad
C_R=\frac1{4a^3}-\frac{A+B/2}{a^2}.
$$
The cubic term uses the first cosine coefficient $3/4$ of $\cos^3$. No smoothness in $v$ of the small error operator beyond the input is needed.

At $w=w_*$, $\phi=0$ and $R\to\infty$ write $C_*$ for the limiting coefficient. The limiting second multiplier is $\beta(2w_*)\overline{\beta(w_*)}^2/|\beta(w_*)|^2$ and has positive real part. Indeed $x=w_*^2<2$ from $(1+x)(1+x/4)=a^2<4$ and the sign is that of $8+30x+18x^2-4x^3>0$ by clearing denominators. Hence $\Re B\le1/(4a)$ in this limit and
$$
c:=\Re C_*\ \ge\ \frac{a-1}{8a^3(a+1)}>0.
$$

Take a small fixed $\tau>0$. Set $|\beta(w)|=1/a+(5/2)c\tau^2$, possible for $w$ near $w_*$. Consider $b\in[\tau,2\tau]$ and $|\phi|\le M\tau^2$. Choose $M$ large enough that the linear phase dominates $4|\Im C_*|\tau^2$ on the phase faces, then $\tau$ small and finally $R$ large. More precisely the real part on this rectangle is $c(b^2-5\tau^2/2)+o(\tau^2)$ and the imaginary part is $-\phi/a+b^2\Im C_*+o(\tau^2)$, with $R$ allowed to grow after each choice of $\tau$. Each has opposite strict signs on its respective faces. The rectangle zero theorem (or Brouwer applied to the clipped update $(-\Re F,\Im F)$ added to the coordinates) gives a zero. The complement equation makes the constant log activity exactly $\log z$. The choices can be uniform on compact $a$ intervals in $(1,2)$ by the positive minima of the gaps, of $c$, and of the distance to the profile endpoints. Each dilation by $e^{\psi/\omega}$ preserves the activity and shifts the profile. The nonzero first harmonic distinguishes all circle phases by their intensities.

## 2. A vanishing first frequency

Now free the mean activity and project out the constant as well as $\pm1$. Take $w_R$ the small solution of
$$
R w_R-\arg\beta(w_R)=\pi,\qquad a_R=|\beta(w_R)|^{-1}.
$$
The derivative of the left side exceeds $R-3/2$ for positive argument. In particular $w_R=\pi/(R-3/2)+O(R^{-4})$. Use $|a-a_R|\le R^{-5}$ and $\omega=w_R-\phi/R$ for $|\phi|\le R^{-5}$. The higher modes have gap at least $c_1/R^2$ for fixed $c_1>0$, since $|\beta(w)|=1-5w^2/8+O(w^4)$ and $|\beta|$ decreases. The sup-norm inverse on the new complement is $O(R^{5/2})$.

Take $b=R^{-10}$. The same fixed-point equation, with this new projection and $E_\omega(v)-E_\omega(a)$ replacing the error, contracts on $\|g\|_\infty\le b$ since $R^{5/2}(b+\epsilon_R)=o(1)$. The normalized first harmonic is
$$
F=1/a-e^{i\phi}/a_R+O(R^{-6}+b+\epsilon_R).
$$
Here the frequency displacement changes the smooth factor $\beta$ by $O(R^{-6})$. The error is smaller than the face margins of order $R^{-5}$, so a zero again exists. Its mean log activity is $\log a_R+a_R+O(R^{-5})$ by the uniform profile bound. Expanding $a_R=1+5w_R^2/8+O(w_R^4)$ proves the asserted upper estimate.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. The standard-library script checks the complex cubic coefficient by direct harmonic quadrature and the shifted frequency expansion at finite radii. It does not construct a finite-volume Gibbs sample or certify the inverse theorem. See [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with derivation, checks and writing. This note has no assigned grade.
