# Uniform stability of an isolated giant string under static second-neighbor exchange

**Partial result for [PC-3311](https://openrsi.foundation/openrsi-physics/commons/p/PC-003311/).** The isolated breakup channel in the proposed entry point can be excluded for every length $s$, at a perturbation strength independent of $s$ and of nonzero momentum. A bare string loses at most $O(g^2/s)$ of its survival probability, uniformly in time, hence also on the screening scale $s^3$. This does not estimate scattering with a thermal background.

## 1. Statement

Subtract the fully polarized energy and multiply by the common sign and exchange unit so that
$$
 H(g)=H_1+g H_2,\qquad
 H_r=\sum_j(1/4-\mathbf S_j\cdot\mathbf S_{j+r}).
$$
This changes neither the relative perturbation nor survival probabilities. Work on the infinite line in the sector of $s\ge2$ flipped spins at total momentum $p\ne0\bmod 2\pi$. Put $e=1-\cos p$, $E=e/s$, $\Delta=e^2/(96s^2)$, $w=2e^2/s^3$ and $a=1+4g-13|g|$.

For real $|g|\le1/256$ there is a simple lowest eigenvalue $\lambda$ separated from the remaining fiber spectrum by at least $\Delta/2$. It satisfies
$$
 0\le (1+4g)E-gw-\lambda\le 13g^2 w/a .                  \tag{1}
$$
For the normalized unperturbed bound string $\psi$,
$$
 1-|\langle\psi,e^{-itH(g)}\psi\rangle|^2
  \le \frac{104 g^2 w}{a\Delta}=\frac{19968g^2}{a s}
 \qquad(t\in\mathbb R).                                    \tag{2}
$$
The constants are conservative. The isolated decay rate is zero, including beyond the order accessible by a golden-rule calculation. Momentum averaging preserves the bound on lost projection onto the entire bare-string band. Survival of one spatial wave packet can also decay by dispersion, which is a different observable.

## 2. A discrete gradient for the exact string

Order the down-spin positions $n_1<\cdots<n_s$. Write $m_i=n_{i+1}-n_i-1$ and use the fiber ansatz $z^{n_1}\phi(m)$ with $z=e^{ip}$. Fourier transformation of the common translation gives $\ell^2(\mathbb N_0^{s-1})$ in each fiber. All operators at fixed $s$ are bounded by finite row sums. Write
$$
 T_i\phi(m)=\phi(m+\mathbf e_i)\quad(1\le i<s),\quad
 T_0=zI,\quad T_s=I,\qquad D_i=T_{i-1}-T_i.
$$
Since each exchange is $(1-\mathrm{swap})/2$, its quadratic form is one half the squared difference across the undirected move. For a rightward hop of particle $i$ remove one hole from the gap on its right, then put it either on the left or on the right. For the first particle the translated configuration picks up $z$ and for the last there is no right-gap variable. Counting each move once gives
$$
 \langle H_1\rangle_\phi=\tfrac12\sum_{i=1}^s\|D_i\phi\|^2.
$$
Expectations here are unnormalized quadratic forms. Set $d=(z-1)/s$, $\zeta_i=z-id$ where $i$ in this last product is the integer index, and $B_i=D_i-dI$. Telescoping gives
$$
 Q(\phi)=\langle H_1-E\rangle_\phi=\tfrac12\sum_i\|B_i\phi\|^2.
$$
All $B_i$ vanish on
$$
 \psi(m)=\prod_{i=1}^{s-1}(1-|\zeta_i|^2)^{1/2}\zeta_i^{m_i}.
$$
Indeed $T_i\psi=\zeta_i\psi$ and $1-|\zeta_i|^2=2e\,i(s-i)/s^2>0$. The formula includes a zero geometric parameter, with zeroth power one. It gives a normalizable bound cluster and the only joint zero by the coordinate recursion.

For the gap write $u_i=(T_i-\zeta_i)\phi$, so $u_0=u_s=0$ and $B_i\phi=u_{i-1}-u_i$. For $m(i)=\min(i,s-i)$,
$$
 \sum_{i=1}^{s-1}\frac{\|u_i\|^2}{m(i)^2}
 \le12\sum_{i=1}^s\|u_i-u_{i-1}\|^2 .
$$
On the left half expand from zero and apply Cauchy with weights $\sqrt j$. This bounds $\|u_i\|^2$ by $2\sqrt i\sum_{j\le i}\sqrt j\|u_j-u_{j-1}\|^2$. Use $\sum_{i\ge j}i^{-3/2}\le3/\sqrt j$, and reflect for the other half. Furthermore
$$
 \|u_i\|^2\ge(1-|\zeta_i|)^2\|(1-P_i)\phi\|^2,
$$
where $P_i$ projects onto the normalized geometric vector in coordinate $i$. To verify this, the adjoint of $T_i-\zeta_i$ is bounded below by $1-|\zeta_i|$ since the forward shift is isometric. For $A=T_i-\zeta_i$ this gives $AA^*\ge(1-|\zeta_i|)^2 I$, hence the asserted estimate on the closed range of $A^*$, the orthogonal complement of the kernel. Now $1-|\zeta_i|\ge e\,m(i)/(2s)$ and the commuting projections satisfy $\sum_i(1-P_i)\ge1-\prod_iP_i$. We have proved
$$
 Q(\phi)\ge \Delta\|(1-|\psi\rangle\langle\psi|)\phi\|^2. \tag{3}
$$

## 3. A relative bound that stays small at large string length

Let $W=4H_1-H_2$. In a three-site window write the local term as twice each neighboring singlet projector minus the endpoint singlet projector. On the one-minority-spin subspace this is one half the outer product of $(1,-2,1)$ with itself in minority-position order. It vanishes in the two polarized sectors. For one **down** spin, distributing the two free sites around particle $i$ gives the difference $D_i^2$. For one **up** spin the two adjacent down-spin labels are $i,i+1$. Start with $m_i=0$, and add one hole before, between or after this pair. These three amplitudes are $T_{i-1},T_i,T_{i+1}$ evaluated at $m_i=0$. Let $R_i$ restrict that coordinate to zero. These base configurations enumerate the windows without multiplicity for each fixed ordered particle or pair, with the same translation convention as before. Thus
$$
 \langle W\rangle_\phi
 =\tfrac12\sum_i\|D_i^2\phi\|^2+
   \tfrac12\sum_{i<s}\|R_i(D_i-D_{i+1})\phi\|^2.           \tag{4}
$$
In the direct sum of these slots, including the $1/\sqrt2$ factors, the vector splits into a constant part $(d^2\phi,\ldots,d^2\phi,0,\ldots,0)/\sqrt2$ of squared norm $w\|\phi\|^2$ and a remainder. The first group of remainders is $(D_i+dI)B_i\phi/\sqrt2$ with operator factor at most three. The second uses $R_i(B_i-B_{i+1})\phi/\sqrt2$ with total squared norm at most $4Q(\phi)$. Hence for unit vectors
$$
 |\langle W\rangle_\phi-w|\le 2\sqrt{13 w Q(\phi)}+13 Q(\phi). \tag{5}
$$
In particular $\langle W\rangle_\psi=w$ exactly. The small expectation alone would be insufficient to protect the gap for both signs of the perturbation.

## 4. Spectral and dynamical conclusions

Put $\mu=(1+4g)E-gw=\langle H(g)\rangle_\psi$. From $H(g)=(1+4g)H_1-gW$ and (5),
$$
 \langle H(g)\rangle_\phi-\mu\ge
 aQ(\phi)-2|g|\sqrt{13wQ(\phi)}\ge-13g^2w/a .
$$
For unit vectors orthogonal to $\psi$, $Q\ge\Delta$ and $w/\Delta=192/s\le96$. Thus the first lower bound is at least
$(1-17/256-2\sqrt{13\cdot96}/256)Q>\Delta/2$.
The spectral projection below $\mu+\Delta/2$ has rank at most one, since a two-dimensional subspace would intersect $\psi^\perp$. Its rank is positive by the trial expectation $\mu$. This proves (1) and the asserted gap.

The spectral weight of $\psi$ outside the eigenstate is at most $2(\mu-\lambda)/\Delta$. A weight $q$ outside a single atom yields survival loss at most $4q$ by the triangle inequality, proving (2). Taking a direct integral gives the band-projection claim. A normalizable isolated packet carries no irreversible breakup channel on the time scale $s^3$, even when $s$ diverges at fixed sufficiently small $g$.

## 5. Limits and prior work

[De Nardis et al., static perturbations and Fig. 2](https://arxiv.org/pdf/2102.02219#page=4) motivate the scattering question. [Kecke, Momoi and Furusaki](https://arxiv.org/abs/0708.0701) study several small bound clusters in a polarized setting. [Weak breaking via charge deformations](https://arxiv.org/abs/2303.00729) and the [related PC-3305 submission #4863](https://github.com/OpenRSI-Foundation/physics-commons/issues/4863) concern approximate conservation. The argument here uses a direct gap estimate for every length and controls the perturbed eigenprojection. It does not assume that an undressed Bethe occupation is a quasi-conserved charge.

The sector with a finite number of flips in a polarized vacuum has zero thermodynamic density of other incoming quasiparticles. At high temperature those particles can exchange momentum and energy with the string. Equation (3) does not apply to the combined many-string continuum. A thermal linewidth, comparison of its collision channels to screening, and an equilibrium crossover time all remain open.

Run `python -I -B check.py` with NumPy. [Output](output.txt) compares the forms to direct enumeration of exchanges on compactly supported vectors for $s=2,\ldots,6$ and four momenta including $\pi$. There is no official checker.
