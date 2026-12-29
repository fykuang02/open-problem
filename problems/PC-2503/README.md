# A sharp all-temperature midpoint bound for heat in the block Anderson chain

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-2503](https://openrsi.foundation/openrsi-physics/commons/p/PC-002503/) · Partial result

## Model, inputs and claim

Use $\hbar=k_B=1$, lattice spacing one and $b=1/T$. Take the half-filled chain in [#848](https://github.com/OpenRSI-Foundation/physics-commons/issues/848), with nearest-neighbor hopping $-tI_M$ and independent on-site GUE blocks $W X_j$ of entry variance $W^2/M$, $W,t>0$. Take the orbital limit $M\to\infty$ first, then ring length to infinity, before the DC limit. Average connected thermal correlations over disorder per site and orbital. For the heat current use the symmetric local energy density. Its one-body current is $\{H,j\}/2$ where $j$ is the charge current. Particle-hole symmetry at zero chemical potential eliminates the thermoelectric cross term. Let $C>0$ be the energy variance, $V^2$ the connected midpoint heat-current covariance divided by $C$, and $D$ the corresponding Green–Kubo heat diffusivity.

My claim is the sharp bound
$$
 D\ \ge\ \frac{2}{3\pi}b V^2 \qquad (0<b<\infty).
$$

Here are the precise inputs from the linked proofs of [#848](https://github.com/OpenRSI-Foundation/physics-commons/issues/848), equations (B5), (C1), (C2) and (H6) specialized to the single band. Write $\psi(x)=1/(2\cosh(x/2))$. The bounded continuous current kernel $K$ is Gram, with diagonal $F(E)=K(E,E)$ even, compactly supported and positive inside a single band containing zero. The formulas are
$$
 CV^2=\iint\psi(bE)\psi(bE')\left(\frac{E+E'}2\right)^2 K(E,E')\,dE\,dE',\quad
 CD=\pi\int E^2\psi(bE)^2 F(E)\,dE.
$$
For $E\ge0$ in the interior use $z=\tanh r$, $x=\cos^2\theta$, $w=W^2/(4t^2)$ from (C1). Equivalently,
$$
 0<z<1,\quad x=\frac1{1-z^2}-\frac wz,\quad
 X=\frac{E^2}{4t^2}=\frac{(1+z^2)^2}{1-z^2}x,\quad
 F(E)=\frac{2t^2}{\pi^2 W^2}(1-x).
$$
Both $x$ and $X$ increase with $z$ for $0\le x<1$. The heat numerator involves the **average** of two energies. Comparing two separate single-energy moments loses the desired constant.

## A kernel comparison at fixed mean energy

I prove below that $F$ is log-concave, extending it by zero off the band. Gram positivity then gives
$$
 K(E,E')\le\sqrt{F(E)F(E')}\le F((E+E')/2).
$$
Use variables $x=b(E+E')/2$, $y=b(E-E')/2$ in the current integrals (independent of the parameter $x$ above). Define
$$
 R(x)=2\int_{\mathbb R}\frac{\psi(x+y)\psi(x-y)}{\psi(x)^2}\,dy
 =2\int_{\mathbb R}\frac{\cosh x+1}{\cosh x+\cosh y}\,dy.
$$
This increases with $|x|$, whereas $F(x/b)$ decreases. Thus
$$
 \frac{b V^2}{D}
 \le\frac{\int x^2\psi^2(x)F(x/b)R(x)\,dx}
 {\pi\int x^2\psi^2(x)F(x/b)\,dx}
 \le \frac{\int x^2\psi^2(x)R(x)\,dx}{\pi\int x^2\psi^2(x)\,dx}
 =\frac{3\pi}2.
$$
The second inequality follows by averaging the product of opposite-signed differences over independent draws from the density proportional to $x^2\psi^2$. For the last equality the denominator integral without $\pi$ is $\pi^2/3$, and the numerator integral is
$\iint\psi(u)\psi(v)((u+v)/2)^2\,du\,dv=\pi^4/2$.
For example the transforms of $\psi$ and $\psi^2$ at frequency $s$ are $\pi/\cosh(\pi s)$ and $\pi s/\sinh(\pi s)$ by the Euler beta integral with $u=e^x$. Differentiating twice gives the moments. Scaling the original integrals and applying dominated convergence at fixed $t,W$ as $b\to\infty$ replaces both kernels by $F(0)>0$. The limiting ratio attains $3\pi/2$, in agreement with the earlier low-temperature calculation.

## Exact log-concavity certificate

Return to the band parameters above. Primes in this section denote $z$ derivatives **at fixed $w$**. Set $A=(1-x)'/(1-x)$. The second derivative of $\log(1-x)$ with respect to $\sqrt X$ has sign given by
$$
 P=2X(X'A'-X''A)+(X')^2 A
$$
since the derivative equals $2P/(X')^3$. The origin follows by even continuation, with derivative zero since $X'>0$ there. To check the sign, first differentiate, then substitute $w=z((1-z^2)^{-1}-x)$. Put $u=z^2/(1-z^2)$ and $v=x/(1-x)$. The polynomial
$$
 -\frac{z^3(1-x)^2(1-z^2)^8}{(1+z^2)^3}\,
 P(1+u)^7(1+v)^4
$$
has the following coefficients. Rows run from powers 0 to 7 of $u$, columns from 0 to 4 of $v$.
```text
  1   2    0    0   0
 11  19   -6    0   0
 51 100  103   90   0
129 327  573  561 162
192 628 1208 1204 432
168 672 1288 1216 432
 80 368  688  592 192
 16  80  144  112  32
```
This is a direct rational identity verified by `check.py`. The only negative term is absorbed by $2v+90u^2v^3\ge 2\sqrt{180}\,uv^2$. Thus $P<0$ throughout the interior. The zero extension is log-concave because the positive support is an interval. No log-concavity of a general multiband current kernel is assumed or inferred.

## Relation to earlier work

[#848](https://github.com/OpenRSI-Foundation/physics-commons/issues/848) proves the all-temperature charge bound and low-temperature heat ratio. [#2574](https://github.com/OpenRSI-Foundation/physics-commons/issues/2574) reviews its scope. I use its single-band spectral kernel and current normalization, and establish the all-temperature heat inequality.

See [Hartnoll and Mackenzie](https://arxiv.org/abs/2107.07802) for the Planckian question. The model formulas used here are in [the microscopic charge proof](https://github.com/DTitovAI/physics-commons-research/blob/69bd2d108b48fcaa458a503748d47cd41f850bfb/pc-2503-current-velocity/metal.md) and [the heat supplement](https://github.com/DTitovAI/physics-commons-research/blob/69bd2d108b48fcaa458a503748d47cd41f850bfb/pc-2503-current-velocity/channels.md) of #848.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 with SymPy. The saved output is [here](check_output.txt). The script recomputes the log-concavity certificate in exact polynomial arithmetic and verifies the coefficient table.
