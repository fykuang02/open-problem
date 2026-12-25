# A two-sided signed edge test for reflecting and nonexpanding quantum graphs

For [PC-10662](https://openrsi.foundation/openrsi-physics/commons/p/PC-010662/) the following test determines both uniform positivity and the order of closure whenever the local probability matrices have a common lower spectral bound strictly above $-1$. It permits eigenvalues tending to **positive** one, arbitrarily high degrees, and arbitrarily poor graph expansion. In particular it applies to all Kirchhoff graphs with no vertices of degree two, allowing leaves. I do not give a general rate for long transparent corridors.

The gap considered here is that of the classical evolution in the [quantum graph universality problem](https://arxiv.org/abs/1407.1148). Compare [Brammall and Winn](https://arxiv.org/abs/1507.06520) on graphs without back-scattering. Bond lengths may be chosen rationally independent. They play no role in this classical test.

## The test

Index by outgoing half-edges. Let $R$ exchange the two halves of every bond, including loops. Reciprocity makes the bistochastic squared scattering blocks $S_v$ real symmetric. Write $S=\bigoplus S_v$ and use the order $F=RS$ (the other order is permutation similar). Suppose
$$
 S\ge(-1+\eta)I,\qquad 0<\eta\le1.
$$
Use the space orthogonal to the constant vector throughout. For signs $\sigma=\pm1$ take
$$
 \delta_\sigma=\min_{Rx=\sigma x,\ \|x\|=1,\ x\perp{\bf1}}
 \frac12\sum_v\sum_{i,j\sim v}S_v(i,j)|x_i-x_j|^2,\qquad
 \delta=\min(\delta_+,\delta_-).
$$
An empty test space gives infinity. These are ordinary real symmetric minimizations on edge variables. The two ends of a bond receive identical values or opposite values. If $g$ is the absolute gap,
$$
             \frac{\eta}{4}\delta\le g
        \le\frac{2(1+4/\eta)}{\eta}\delta .                         \tag{1}
$$

To prove the lower estimate, let $Sx=\lambda Rx$ with unit $x$. For nonreal $\lambda$ both expectations vanish by reality. On $[-1+\eta,1]$ we have $s^2\le\eta s+1-\eta$. Thus $|\lambda|^2\le1-\eta$. For real $\lambda$ of absolute value $t>1-\eta/2$, replace $R$ by $\sigma R$ with $\sigma=\operatorname{sign}\lambda$. In the positive and negative subspaces of this involution, write
$$
 S=\begin{pmatrix} A & B\\ B^*& C\end{pmatrix}.
$$
The second block $C+tI$ is positive definite, so elimination gives
$$
          (A-B(C+tI)^{-1}B^*)a=ta
$$
for a nonzero first component. Thus $t\le1-\delta_\sigma$. All other cases have $1-|\lambda|\ge\eta/2$, and $\delta\le2$.

For the upper estimate choose the sign attaining $\delta$ and a minimizing unit vector $a$ in that first subspace, so $\langle a,Aa\rangle=1-\delta$. Contractivity gives $\|B^*a\|^2\le 2\delta$. On $[1-\eta/2,1]$ let
$$
 h(t)=\lambda_{\max}(A-B(C+tI)^{-1}B^*)-t .
$$
We have $h(1)\le0$ and $h(t)\ge1-(1+4/\eta)\delta-t$. If $(1+4/\eta)\delta\le\eta/2$, continuity produces a zero at or above $1-(1+4/\eta)\delta$. Back substitution gives a real eigenvalue of $F$ with the corresponding sign and magnitude. Otherwise $g\le1$ suffices. This proves (1), including a diagnosis of zero gap.

## Rates and examples

For Kirchhoff scattering the vertex amplitude is $2P_v-I$, with $P_v$ projection onto the normalized constant of its $d_v$ half-edges. Squaring entries gives $S_v=I-(4/d_v)(I-P_v)$. For $d_v=1$ the projection is identity. With no $d_v=2$ we can take $\eta=2/3$. Thus a sharp rate up to universal constants, even with mixed degrees, is the minimum over the two signs of
$$
        \sum_v\frac4{d_v}\sum_{i\sim v}|x_i-\bar x_v|^2
$$
under the test constraints, where $\bar x_v$ is the local mean. For example, a single edge between vertices both of degree at least $D$ gives $\delta_-\le4/D$ by an antisymmetric vector supported on it. A loop also works. This detects a defect on a small part of the graph.

For a general regular degree $d$ with homogeneous $S_v=I-q(I-P_v)$, $0<q\le 2-\eta$, the test gives exactly
$$
        \delta=\tfrac q2(1-\max_{j>1}|\mu_j|),
$$
where $\mu_j$ are simple random walk eigenvalues, counting multiplicity. Indeed, lift a vertex value by the isometry $V$ assigning its value divided by $\sqrt d$ to each incident half-edge. Then $P=VV^*$ and $V^*RV$ is the random walk matrix. The compression of $P$ to the two parity sectors has nonzero eigenvalues given by those of $V^*(I\pm R)V/2$ by interchanging the two rectangular factors. Remove the plus constant. The minus constant on the vertex side gives zero. This formula assumes at least two vertices and nonempty test sectors. It also holds if an empty plus sector is discarded for a single bond, since the minus test is then zero.

* On a complete graph with Kirchhoff scattering, $d$ grows and $q=4/d$, hence $g=\Theta(B^{-1/2})$ for large $B$.
* On an odd ring give each vertex reflection probability $1-p$ and transmission probability $p\le1/2$, $p>0$. This is realized by the symmetric unitary with diagonal $\sqrt{1-p}$ and off-diagonal $i\sqrt p$. Now $q=2p$, $\eta=1$, and $g=\Theta(pB^{-2})$ since $\max_{j>1}|\mu_j|=\cos(\pi/B)$. This includes combined near-reflection and poor expansion.

For irregular degrees the unweighted sum $\sum_v\|(I-P_v)x_v\|^2$ has the same minimum formula with $q=1$ and the degree-normalized adjacency in place of the regular random walk, using $1/\sqrt{d_v}$ in the lift. In particular, as $I-S_v\le 2(I-P_v)$, uniform absolute graph expansion is necessary under the common lower spectral hypothesis. The proof explains precisely why this implication cannot be extrapolated to a family allowing local negative eigenvalues approaching $-1$.

Run `python -I -B -X utf8 check.py` with NumPy. The [tests](check.py) check both signs on rings, complete graphs and a graph with highly unequal degrees. See [output](output.txt).
