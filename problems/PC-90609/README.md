# PC-90609 · Size, marking polynomial and low-energy spectrum of colored Fredkin classes

The label and zero-mode count were given in [#5222](https://github.com/OpenRSI-Foundation/physics-commons/issues/5222) and [#5309](https://github.com/OpenRSI-Foundation/physics-commons/issues/5309). I use that classification below. The additions are the number of basis vectors with **each possible number of marks in every class**, the **complete Hamiltonian spectrum** of every class with one removable pair, and slow-mode bounds. In particular, for $s\ge2$, the smallest strictly positive energy of the full periodic Hamiltonian obeys
$$
 \operatorname{gap} H_N\ \le\
 1-\cos\frac{2\pi\gcd(2,N)}{N(N-2)}
 =O(N^{-4}).
$$
One can exhibit many exact modes of this order. I give no matching lower bound over all sectors.

## 1. Setup and classification

Use the numbered ring and matched peaks $P_a=u_a d_a$ of the question. Each translated, unordered replacement on a fixed block contributes the rank-one projector on the normalized difference. Each adjacent mismatched $u_a d_b$ contributes one unit of diagonal energy. See [Movassagh, Eq. (8)](https://arxiv.org/pdf/1609.09160v2#page=16), [Pronko on the uncolored ring](https://arxiv.org/abs/2507.18291v2), and the related necklace problem in [Srinivasan, Kundu and Balram](https://arxiv.org/abs/2612.18751).

Delete matched peaks cyclically to exhaustion, keeping original site indices on surviving letters. Write $m$ for the number left, $t=(N-m)/2$, $g=\gcd(2,N)$. Use exactly these labels:

* For $t=0$ take the full numbered configuration.
* For $m,t>0$ take the cyclic survivor list, attaching its site parity to each letter if $g=2$.
* For $m=0$ take the site parity of the up letter in the final deletion.

Here are details of the classification for use in the counting proof. Different available peaks are disjoint and can be deleted in either order. Induction gives unique indexed survivors. On an even ring the site parities alternate after every deletion. A last-deletion ambiguity can occur when two disjoint peaks exhaust four remaining sites, in which case their up sites have the same parity. This proves independence also for the empty label. On both sides of a replacement first delete the designated peak. The bypassed letter moved by two sites and the other survivors have unchanged order, so the labels agree.

For sufficiency, in a linear segment reducible to empty, every deletion can be implemented by moving that peak to a stack at the end, then recoloring. In a nonempty reduction every gap between survivors is such a segment, because no deletion can cross an undeleted site. Slide the stacks past surviving letters to collect all peaks into one stack immediately before a chosen first survivor. The packed core can be shifted by two sites keeping the label fixed by taking one peak through the whole core. Thus the first survivor can be placed anywhere allowed by its index modulo $g$. If the reduction is empty, keep the final pair in place initially and pack the two intervening reducible intervals separately. This gives an alternating product of peaks, with their starting parities that of the last up letter. Recoloring completes this case. Frozen words have no edges.

Mismatched neighbors cannot be deleted, since neither can participate in a different adjacent peak while they are neighbors. Conversely any mixed cyclic core has a mismatched up-down pair, and one can pack all peaks elsewhere to expose it. Thus empty and single-direction cores survive. With
$A_q(l)=l^{-1}\sum_{e\mid l}\varphi(e)q^{l/e}$, counting rotations by their fixed words gives
$$
 D_s(N)=2s^N+
 \begin{cases}
 2\sum_{j=0}^{(N-3)/2} A_s(2j+1),&N\text{ odd},\\
 2+2\sum_{j=1}^{N/2-1} A_{s^2}(j),&N\text{ even}.
 \end{cases}
$$
The alphabet of size $s^2$ records successive even-odd pairs.

## 2. A polynomial for every component

For a label $C$ let $R_C(y)=\sum_{w\in C}y^{\#\text{mismatched bonds in }w}$. For $t=0$ it is just the indicated monomial. For $m=0$ both classes have constant polynomial $\tfrac12\binom{N}{N/2}s^{N/2}$. Indeed every balanced uncolored circle reduces to empty with a unique matched pairing by disjoint-deletion commutation. Each pair gets its own independent color. Translation exchanges the classes.

Suppose $mt>0$. Let $d$ be the least positive period of the decorated core, so $g\mid d\mid m$. Put $h=m/d$ and count the $r$ mismatched bonds on the compressed core. With $D(z)=1+szD(z)^2$ the power series with constant term one,
$$
 \boxed{ R_C(y)=\frac{N}{gh}[z^t]\,
 D(z)^{m-r}\big(D(z)-1+y\big)^r . }\tag{1}
$$
In particular
$$
 |C|=\frac{d}{g}\binom Nt s^t .
$$

Indeed, fix a linear representative of the core. The first survivor has $N/g$ possible positions. Each gap after a survivor is a matched colored Dyck word, of generating series $D$ by first return. Conversely inserting these words always produces exactly the selected indexed survivors. Every numbered configuration arises $h$ times from the choices of matching first survivor. A mismatched bond requires both letters to survive and their gap to be empty. The factor $D-1+y$ weights exactly this choice. The size follows by $[z^t]D(z)^m=\frac m{m+2t}\binom{m+2t}{t}s^t$, from Lagrange inversion of $D-1=sz(1+D-1)^2$.

The formula determines normalizations of all surviving zero modes. For a killed class the normalized uniform state has energy $R_C'(1)/R_C(1)$, since it is in the kernel of every move projector.

## 3. Exact one-pair spectra

For $t=1$, $m=N-2$ and the only deletable peak in any configuration occupies a gap after one survivor. Fix a representative and let $e_j$ indicate a mismatched bond after survivor $j$ modulo $m$. An elementary clockwise hop advances the peak start site by one and its gap index by one. The state at fixed peak color is specified by the start site modulo $N$ and gap index modulo $d$, with the parity compatibility when $g=2$. Its orbit length is
$$
 c=\operatorname{lcm}(N,d)=Nd/g
$$
because $d\mid N-2$ and $g\mid d$. This exhausts the class at that color by (1). In particular $c\ge3$. Recoloring acts independently at each position, and the diagonal count there is $V_j=r-e_j$. The sole peak supplies one hop to each neighbor of the cycle, each with off-diagonal entry $-1/2$. There is no parallel-edge ambiguity.

Consequently the full spectrum is that of the scalar length-$c$ Jacobi matrix
$$
 (Jf)_j=(1+V_j)f_j-(f_{j+1}+f_{j-1})/2,\quad j\bmod c,
$$
together with $s-1$ further copies shifted by $s/2$, the nonzero eigenvalue of half the complete-graph Laplacian on the peak colors. Equivalently take the $c/d$ matrices on $d$ sites using the same difference equation with $f_{j+d}=\exp(2\pi i k d/c)f_j$, $0\le k<c/d$. This finite Bloch formula includes multiplicities and applies also for $d=1,2$, where the two terms of the difference equation must both be kept.

* If $r=0$ the scalar energies are $1-\cos(2\pi j/c)$, $0\le j<c$. Thus the first positive energy is $\min(s/2,1-\cos(2\pi/c))$. Take all surviving letters up, precisely one in color 2 and the rest in color 1, making $d=m$ (also when $m=1$). This gives the stated global bound. Every such primitive surviving core supplies an independent mode. For example for $m\ge2$ at least $(s^m-\sum_{j=1}^{\lfloor m/2\rfloor}s^j)/m$ different all-up cores have ordinary minimal period $m$.
* If $r\ge2$, then $J\ge I$. When $r=1$, zeros of $V_j$ cannot be adjacent, because mismatched bonds cannot overlap. Sum over edges the forms $\tfrac12|f_j-f_{j+1}|^2+\tfrac12(V_j|f_j|^2+V_{j+1}|f_{j+1}|^2)$. Each dominates $(3-\sqrt5)/4$ times the squared norm on the pair by diagonalizing the two-by-two matrix with potentials 0 and 1. Thus all killed one-pair classes have bottom at least $(3-\sqrt5)/2$.

## 4. More than one pair

Take any surviving mobile core with $d=m>0$. The unique match to the chosen decorated representative gives a definite first survivor. Lift their ordered positions to integers $x_1<\cdots<x_m<x_1+N$. On the class define
$$
 F(w)=\exp\left(\frac{2\pi i}{Nm}\sum_j x_j\right).
$$
The common lift ambiguity changes the phase by a multiple of $2\pi$. Translation by $g$ preserves the class and multiplies $F$ by $e^{2\pi i g/N}$, so $F$ is orthogonal to the uniform ground vector. In a hop, delete the moving peak first on each side. If the bypassed letter survives, its lifted position changes by two with either sign and all other lifted positions can be held fixed, since it crosses no survivor. Otherwise the surviving list stays fixed. Recolorings leave it unchanged. There are at most $2t$ possible directed hops per configuration since all visible peaks are disjoint and can be removed. With the factor $1/2$ in each edge projector and counting both directions this gives
$$
 \frac{\langle F,H_N F\rangle}{\langle F,F\rangle}
 \le t\,[1-\cos(4\pi/(Nm))] .
$$
Thus finite-density primitive cores also supply low modes of order at most $N^{-3}$ if $m$ is proportional to $N$. This uses indexed survivors and would be lost by quotienting the physical chain by translations.

## Reproduction

Run `python -I -B check.py` with NumPy. It constructs the full small move graphs for $s=2,\ 3\le N\le7$ and $s=3,\ 3\le N\le5$. It compares every class polynomial and all one-pair spectra to the direct Hamiltonian, including the small case $N=3,s=2$ where the first color excitation precedes the scalar one. See [output](output.txt).
