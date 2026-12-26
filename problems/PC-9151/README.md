# PC-9151 · The sharp-cube thermodynamic limit below Coulomb

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009151/) · [Cotar and Petrache](https://arxiv.org/abs/1707.07664) · [Lewin's survey](https://arxiv.org/abs/2202.09240)

**Partial result.** I obtain existence of the sharp-cube limit, including the range $0<s<1$, and identify it with the classical uniform electron gas (UEG) constant. The particles in the infimum can range over all of $\mathbb R^3$. More precisely, for $0<s<3$, $L=N^{1/3}$ and $\theta=(3-s)/(14-s)$,
$$
 u_s-C_s L^{-\theta}\le \frac1N\inf_X E_{\rm Jel}(K_N,X)
 \le \frac{U_s(N)}N\longrightarrow u_s .
 \tag{1}
$$
The power is a **one-sided** finite-size bound. I also give the lattice upper bound in this formulation. I do not prove that the unrestricted minimum equals either lattice value.

The distinction from the known Coulomb and super-Coulomb comparison is the long-range exponent. The argument uses random translations, a compensating shell and then arbitrarily many independent copies at each fixed $N$. The last step handles remote particles without assuming confinement or a bound on their distance.

## 1. Conventions and elementary comparison

Use a cube $K_N$ of volume $N$, centred at zero, and write $D(\rho,\nu)=\iint |x-y|^{-s}\,d\rho(x)d\nu(y)$, $D(\rho)=D(\rho,\rho)$. Identify functions with their densities, and a point configuration with its counting measure. Count pairs once. For a law of a fixed number of points with mean counting density $\rho$, its indirect energy is
$$
 I=\mathbb E\sum_{i<j}|x_i-x_j|^{-s}-\tfrac12D(\rho).
$$
Let $U_s(N)$ be the infimum of $I$ at $\rho=1_{K_N}$, and $u_s=\inf_{N\ge1}U_s(N)/N$. Labels can always be uniformly permuted. Expected jellium energy in this ensemble is $I$, giving the upper comparison in (1).

The indirect energy is additive on independent unions, even with overlapping densities, since cross terms cancel. Sampling $m$ independent points with common probability density $\rho/m$ gives $I=-D(\rho)/(2m)$ for $\int\rho=m\ge1$. In a large cube tile as many complete copies of a fixed smaller cube as fit on an aligned grid, and sample the leftover integer volume independently. This proves $\limsup U_s(N)/N\le U_s(n)/n$ for every fixed smaller particle number $n$, since the tiled volume fraction tends to one. Thus $U_s(N)/N\to u_s$. The lower bound below ensures finiteness and one point gives $u_s<0$. By dilation, **every** law with mean density $\lambda$ on a cube of volume $V$ and zero outside satisfies
$$
 I\ge u_s\lambda^{1+s/3} V
 \tag{2}
$$
when $\lambda V$ is an integer. Indeed dilation by $\lambda^{1/3}$ gives density one and multiplies the energy by $\lambda^{-s/3}$.

## 2. Low frequencies from the sharp energy

Fix any distinct $N$ points $X$ with $E=E_{\rm Jel}(K_N,X)\le0$. Nonpositive energies suffice by the independent test above. Set $\mu=X-1_{K_N}$. For $G_t(x)=e^{-t|x|^2}$ let $D_t$ denote the bilinear form with that kernel. The Gaussian representation gives
$$
 2\Gamma(s/2) E=\int_0^\infty t^{s/2-1}\big(D_t(\mu,\mu)-N\big)\,dt.
$$
For $t\ge1$ the integrand in parentheses is bounded below by $-2N(\pi/t)^{3/2}$ by dropping the distinct pair sum and the background self-interaction. For $t<1$ the Gaussian form is nonnegative. Thus $E\ge-C_sN$ for arbitrary configurations and
$$
 \int_{|\xi|\le1}|\widehat\mu(\xi)|^2 |\xi|^{s-3}\,d\xi
 \le C_s\int_0^1 t^{s/2-1}D_t(\mu,\mu)\,dt\le C_s N
 \tag{3}
$$
for $E\le0$. Indeed the Fourier multiplier inside the time integral is a constant times $t^{-3/2}\exp(-|\xi|^2/(4t))$ with angular frequency convention. Substitute $|\xi|^2/(4t)$ to get the lower bound by $c_s|\xi|^{s-3}$ for $0<|\xi|\le1$.

Take a nonnegative smooth probability bump $\chi$ supported in the unit ball and write $\chi_\ell(x)=\ell^{-3}\chi(x/\ell)$ for $\ell=L^{1-\theta}$. Then
$$
 \|\chi_\ell*\mu\|_\infty
 \le C_s\sqrt N\,\ell^{-3+s/2}+C_m N\ell^{-m}
 \le C_s L^{-4\theta}=:\epsilon
 \tag{4}
$$
for sufficiently large fixed $m$. Apply Cauchy–Schwarz with (3) for the low frequencies, using $\int|\widehat\chi(\ell\xi)|^2|\xi|^{3-s}d\xi=O(\ell^{-6+s})$. On the rest use $|\widehat\mu|\le2N$ and rapid decay.

## 3. A translated sample with a compensating background

Let $C$ be the concentric cube of side $H=(\lceil (L+2\ell)^3\rceil)^{1/3}$. Translate all points by a common $t$ of density $\chi_\ell$. Given $t$, fill the shell $C\setminus(K_N+t)$ by $m=H^3-N$ independent uniform points. The combined sample has $H^3$ points, with mean density
$$
 \rho=1_C+\nu,\qquad \nu=\chi_\ell*\mu.
$$
Outside $C$ one has $\nu\ge0$, and $\int\nu=0$. Hence $\int_{C^c}\rho\le H^3\epsilon$ by (4). The support can nevertheless extend very far.

Writing $s_t=1_C-1_{K_N+t}$, the indirect energy of this law is
$$
 I_{\rm cell}= E-\tfrac12D(\nu)-\mathbb E_t\frac{D(s_t)}{2m}\ \le E .
 \tag{5}
$$
To check the identity, the conditional expected pair energy is the original point sum plus $D(X+t,s_t)+D(s_t)/2-D(s_t)/(2m)$, where $X+t$ means the translated counting measure. Subtracting $E$ from this expectation leaves $D(1_C)/2+D(1_C,\nu)-\mathbb E_t D(s_t)/(2m)$ after averaging. Now subtract $D(\rho)/2$. Positivity of $D(\nu)$ follows by the same Gaussian representation, with no point diagonal for this bounded compactly supported signed density.

## 4. Replication with unrestricted outliers

Class a point as far if its distance from $C$ exceeds $\ell$. Its whole bump in $\rho$ lies outside $C$. Thus at most $H^3\epsilon$ points are far. All other bumps and the shell are supported within distance $2\ell$ of $C$. Replicate the law independently at translates by a finite set of distinct vectors of $H\mathbb Z^3$. Its total mean density everywhere is at most
$$
 1+C_s\epsilon+C_s H^3\epsilon\,\ell^{-3}
 \le 1+C'_s L^{-\theta}=:\lambda.
 \tag{6}
$$
Indeed, for the near contributions at a given location there is at most one containing cube almost everywhere and a bounded number of enlarged cubes, each additional one contributing at most $\epsilon$ there by (4). For each far point in the original configuration the bumps of its translates are disjoint, since $H>2\ell$. Their total at that location is bounded by $\|\chi\|_\infty\ell^{-3}$, independently of the number of copies. This is why a bound on the **number** of far points suffices.

Use $k^3$ translates arranged as a cube. For fixed $X$ the entire support lies in a cube of side $kH+O_X(1)$. Enlarge slightly to volume $V_k$ so $\lambda V_k$ is an integer. Fill the deficit between $\lambda$ on this cube and the replicated mean density by an independent sample with that mean density, possible by (6) and integrality. Its indirect energy is nonpositive. Applying (2), additivity and (5),
$$
 u_s\lambda^{1+s/3}V_k\le I_{\rm filled}\le k^3 E .
$$
Take $k\to\infty$ **before** varying $X,N$. This gives $E\ge u_s\lambda^{1+s/3}H^3$. Since $H^3/N=1+O(L^{-\theta})$, (1) follows.

## 5. Comparison with the crystalline values

For any unit-covolume lattice choose a bounded centred fundamental parallelepiped and keep all its translated cells wholly inside $K_N$. Put a point at each cell centre. Fill the remainder by independent uniform points as above. The expected cross energy of the two neutral systems vanishes, and the remainder has nonpositive expected energy. The retained cells constitute a Følner sequence with volume fraction tending to one.

Here is the cell calculation relating this upper bound to the question's convention. The signed charge $\delta_0-1_{\rm cell}$ has zero mass and dipole. The interaction of cells separated by a large vector $p$ is $O(|p|^{-s-4})$ by Taylor expansion to second order in each variable with integral remainders. Hence the neutral energy per retained cell converges to the half-sum of cell interactions including the central term with the point self-energy omitted. One can interchange this sum with the Riesz Gaussian integral: for distant cells the fourth derivative bound $C t^2 e^{-ct|p|^2}$ integrates to the same summable majorant, and the finitely many near-cell integrals are finite after deleting the diagonal. Tiling the background then gives the value
$$
 \frac1{2\Gamma(s/2)}\int_0^\infty
 t^{s/2-1}\left(\sum_{p\in\Lambda}e^{-t|p|^2}-1-(\pi/t)^{3/2}\right)\,dt .
$$
By Poisson summation and splitting at one this is the continued half Epstein sum: continuing the subtracted small-$t$ volume term contributes $2\pi^{3/2}/(s-3)$, precisely its negative integral over $[1,\infty)$. This proves the proposed BCC or FCC values are upper bounds throughout. For related zero-dipole constructions see [Lee and Rose, Section 5](https://arxiv.org/pdf/2612.24325#page=9). The [Bravais minimization theorem](https://arxiv.org/abs/2612.01679) leaves the unrestricted lower comparison open.

[Checks](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` with the Python standard library.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
