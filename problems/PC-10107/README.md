# A finite basal-force threshold for disordered compressed rows in the stiff-grain limit

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-10107](https://openrsi.foundation/openrsi-physics/commons/p/PC-010107/).

## A static model of a directional path

Can weak plate forces hold an imperfect compressed path even if the individual contacts are much stronger? Consider a row of identical disks of diameter $d=2r$, contact law $f=k(\delta/r)^2$ for positive overlap $\delta$, no rolling resistance or cohesion, arbitrary positive interparticle Coulomb coefficient, and zero applied couples. The end centers are pinned with free rotation, and no support at either end exerts a torque. The interior grains have only the two contacts and independent static plate reactions through the centers of magnitude at most $B=\mu_b W$. Here $W$ is each grain's weight. The plate is stationary during the test. End torque balance, then torque balance successively down the row, forces every tangential contact force to vanish. Assume histories admitting zero tangential forces. One can also prepare a contact law with these static choices. With a prescribed nonzero stored tangential history an additional compatibility check is necessary.

The initial horizontal pitch is $d(1-h)$ where $0<h<1/2$. No next-neighbor contact is possible. Define

$$
 c=1-h,\qquad F=4kh^2,\qquad u_*=\sqrt{1-c^2}.
$$

Here $F$ is straight-chain preload and $du_*$ the transverse offset that opens one contact at fixed pitch. Prescribe transverse offsets $dY_i$, keep horizontal coordinates fixed, and ask whether the configuration can remain in equilibrium **after removing the interior position constraints**. Take $|Y_i|\le a u_*/2$ with $0<a<1$. Thus all edges transmit positive axial force. A tensile load path through the same contacts is impossible because all contacts are compressive. This static model says nothing about how a drive selects the signs or the offsets.

## Exact minimum capacity for arbitrarily long rows

For a positive offset difference $u$ put
$$
 z=\sqrt{c^2+u^2},\qquad
 (X(u),V(u))=F\left(\frac{1-z}{h}\right)^2 (c/z,u/z).
$$
The horizontal reaction required at a site is the difference of the two axial components in magnitude. The vertical reaction is at most the sum of their vertical magnitudes. Hence the exact worst holding capacity over all offsets is
$$
 B_*=\max_{0\le u,v\le a u_*}
 \sqrt{(X(u)-X(v))^2+(V(u)+V(v))^2}.
$$
Indeed the bound is attained locally by putting a central offset at its positive upper endpoint and its two neighbors lower by $u,v$, respectively. All three offsets stay in the allowed support. At each grain the unique residual force must be canceled by its own plate reaction, so the maximum also suffices for every finite row.

Suppose now the interior offsets are iid with full support on this interval of signed $Y_i$. At fixed $h$, for $B<B_*$ some relatively open set of triples fails the test by continuity. If its probability is $p>0$, a row with $n$ interior disks survives with probability at most $(1-p)^{\lfloor n/3\rfloor}$ by using disjoint triples. Thus $B_*$ is the almost sure long-row threshold. This reasoning also applies to a stationary ergodic support law that assigns positive probability to neighborhoods of every maximizing triple. The explicit exponential estimate needs independence. For iid continuous offsets with a density, zero basal reaction almost surely cannot balance even one generic interior triple.

## Two limits with the same normal law

Take long rows first, then $k\to\infty$ at **fixed** straight preload $F$, i.e. $h=\frac12\sqrt{F/k}$. For $u=t u_*$,
$$
 \frac{1-z}{h}=\frac{(2-h)(1-t^2)}{1+z},\qquad
 X/F=(1-t^2)^2+O(h),\qquad
 V/F=\sqrt{2h}\,t(1-t^2)^2+O(h^{3/2})
$$
uniformly for $0\le t\le a$. Maximizing the squared expression therefore gives, for fixed $a>0$,
$$
 B_*/F=1-(1-a^2)^2+O_a(h)=2a^2-a^4+O_a(h).
$$
The leading term already follows from a triple with one straight and one maximally tilted contact. For $a=1/2$ the limit is $7/16$. Equivalently, if $0<B/F<1$, the limiting admissible disorder amplitude is $\sqrt{1-\sqrt{1-B/F}}$. These limits concern a nonzero fraction of an opening displacement which itself tends to zero.

With alternating $Y_i=\pm a u_*/2$, each interior site has *equal* axial forces. Its threshold is
$$
 B_{\rm alt}/F=2V(a u_*)/F
 =2a(1-a^2)^2(F/k)^{1/4}+O((F/k)^{3/4}).
$$
For any fixed positive basal capacity this family can be held for all sufficiently high stiffnesses. Exactly zero capacity fails at every finite stiffness. With independent offsets of **fixed absolute** width instead, opening some contacts becomes unavoidable in a long row once that width exceeds $du_*$. Basal force alone cannot restore direct transmission through a missing contact.

An experimental discriminator is to measure the two neighboring contact overlaps at unbranched, externally torque-free segments, together with their normalized transverse offsets. Longitudinal imbalance can dominate the plate budget even at vanishing angles. Branches, side forces, substrate moments or extra confining guides invalidate the two-contact reduction. This prediction concerns the survival of one prescribed chain under static holding, not the rigidity of an unconstrained granular bed.

## Scope and prior work

These are local load-path predictions under specified displacement preparation, torque and contact laws. They do not determine where such rows occur in the Couette apparatus, whether other load paths rescue a failed row, or whether the experimental phase persists in either limit.

[Zhao et al.](https://arxiv.org/abs/1904.10051) motivate the low-density regime and possible roles of compliance and basal traction. [Zheng et al.](https://arxiv.org/abs/1404.7355) test shear jamming without basal friction. [Otsuki and Hayakawa](https://arxiv.org/abs/1810.03846) treat oscillatory shear. [Pan et al.](https://arxiv.org/abs/2306.13416) review these distinctions. [The cyclic frictionless study](https://arxiv.org/abs/2403.01834) cautions against interpreting incomplete force equilibration as stability. None of those settings is assumed equivalent to this row.

No previous solution for PC-10107 was found in the Physics Commons catalogue or in an open and closed issue search.

## Check

Run `python -B -X utf8 check.py` with the Python 3 standard library. Compare [saved output](check_output.txt). The program enumerates offset triples on a finite grid, checks the sharp two-variable reduction on the same grid, and follows the stiffness scaling and exact contact loss scale.
