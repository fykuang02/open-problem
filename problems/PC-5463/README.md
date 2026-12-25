# Rotating sector gaps, induction and the surviving point invariant

[PC-5463](https://openrsi.foundation/openrsi-physics/commons/p/PC-005463/). The line-gap issue for rotations is identified by [Shiozaki](https://arxiv.org/pdf/2509.06879). [Westström, Duan and Li](https://arxiv.org/pdf/2403.18268), Sec. III, give the chain winding vectors including the zero-total-winding case. Here I define a ray gap, derive its relative classification for a finite cyclic action and compute the image. For the internal chain every zero-sum vector lifts to a gapped flat representative. Just the total winding survives. For a freely shifted momentum circle the survivor is instead a winding computed on the quotient circle.

## Scope and flattening

Let $G=\langle g\rangle$ be finite cyclic acting on the torus $X$ and let $E$ carry a fixed continuous unitary action, with the ordinary group law. Put $\chi(g)=\zeta$, of order $p>2$, and $D=\ker\chi$. Require
$$
u_g(k)H(k)u_g(k)^\dagger=\zeta H(gk).
$$
I work without further symmetries. I specify a stabilization below. Projective sewing laws need separate treatment.

Remove the $p$ rays of arguments $(2j+1)\pi/p$, including their common endpoint. Use $\zeta^j$ to label the sector **centered** there, which may permute angular order. Sector-gap means the spectrum avoids all rays. Use the Riesz idempotents $P_j$ in the sectors, which vary continuously by compactness and the resolvent formula. Deform $H$ linearly to $\sum_j\zeta^jP_j$. On each summand the eigenvalues move along straight segments inside a convex sector, even for Jordan blocks. The symmetry sends summand $j$ over $k$ to summand $j-1$ over $gk$. Thus the deformation has the required covariance. Set $M=\sum P_j^\dagger P_j>0$. Its metric makes the summands orthogonal, and $M$ is equivariant. Conjugate by $M^{s/2}$ for $0\le s\le1$. The result is unitary $R$ with $R^p=1$. Both steps fix such flats.

## Finite-rank data

For a $D$-bundle $F$ over $X$ define $I F$ by summing translates over $G/D$. At $k$ the $hD$ summand is represented by $[h,f]$, $f\in F_{h^{-1}k}$, with $[hd,f]=[h,d f]$. Left multiplication defines the action. On this sum use
$$
J_F[h,f]=\chi(h)^{-1}[h,f].
$$
It has the required rotation. Every flat is
$$
R=\phi J_F\phi^{-1},\qquad \phi:IF\longrightarrow E
$$
with $\phi$ an equivariant unitary isomorphism. Indeed take $F=\ker(R-1)$, then use the group action to identify its translates with the other eigenspaces. Conversely these data recover the flat. Changes of $D$-bundle coordinates act by induced changes of $\phi$. Thus take the disjoint union over isomorphism types of eligible $F$, and in each take components of the space of identifications modulo induced automorphisms. This is exact for the fixed representation. In a continuous family close orthogonal projectors are identified by the polar part of the sum of new projectors times old ones, an equivariant map. Subdivision of any path proves the asserted component rule.

A point gap alone need not admit a sector reference. For $G=C_p$ acting on a circle by $k\mapsto k+2\pi/p$ with trivial fiber action and $\zeta=e^{2\pi i/p}$, the scalar $e^{-ik}$ has a point gap. The sector ranks would have to be equal by connectedness and cyclic permutation, impossible in rank one even after adding multiples of $p$. The following relative description applies when a flat reference exists.

## Stable computation

Use the product bundle with regular action for each group as its stabilizing unit. For $G$ this unit carries $J_{\mathrm{reg}_D}$ because $I\mathrm{reg}_D=\mathrm{reg}_G$. Write $A_K$ for components of equivariant unitary automorphisms of arbitrarily many regular units for $K=G,D$, stabilized by identity, and $B_K$ for the Grothendieck group of equivariant complex bundles. These are the automorphism and vector-bundle models of odd and even complex equivariant K-theory. We only need their following elementary properties.

* Every bundle embeds equivariantly in finitely many regular units. Start with a nonequivariant embedding using local frames and a partition of unity, then take all its translates. Orthogonal complements give stable inverses. Equality of bundle classes thus means isomorphism after adding equal regular stacks.
* Automorphisms on any bundle give elements of $A_K$ by identity extension on a complement. The class is independent of embedding, since two embeddings into disjoint stacks are joined by their cosine-sine combination. Block sum and multiplication coincide stably by a scalar block rotation interchanging the two factors. This gives commutativity, inverse by adjoint and invariance under conjugation.
* Induction acts by $I$ on both groups. Define $\tau$ on $A_G$ by conjugating a regular-stack automorphism by its canonical $J$. This preserves equivariance, and $\tau^p=1$. On an arbitrary stack with a chosen flat, conjugation by that flat has the same effect on stable classes: embed its eigenvalue-one bundle in regular $D$-units, then induce the embedding.

Fix a reference $R_0$ on $E$ with eigenvalue-one bundle $F_0$. Point classes relative to it form $A_G$ by $H\mapsto[H R_0^{-1}]$, using polar deformation of the equivariant product. Indeed $H$ can be recovered by right multiplication by $R_0$ and all stable automorphisms can act on added units. When extending automorphisms of $E$ by complements here, one may embed $E$ in a regular stack and use an additional copy of that stack to rotate its embedded $E$ into the original one.

For flats the stable classes are indexed first by
$$
b=[F]-[F_0]\ \in\ \ker(I:B_D\longrightarrow B_G).
$$
Every $b$ occurs. Write $b=[V]-[\mathrm{reg}_D^m]$ by taking a complement. After increasing both sides by regular stacks choose an equivariant identification $\psi:IV\to\mathrm{reg}_G^m$. Add this model to the given reference. For each $b$ the fiber of classes is a torsor for
$$
A_G/I A_D .
$$
Indeed representatives with equal $b$ acquire isomorphic eigenvalue-one bundles under stabilization. The remaining choice of identification changes by a $G$-automorphism, unique modulo the stabilizer, which consists precisely of the induced $D$-automorphisms. The finite-rank path argument and stabilization now give the claimed quotient. All classes of these automorphism groups are available on added summands.

Here is an explicit image formula that also handles nonzero $b$. For each such bundle difference use the above $\psi$ to form
$$
\delta(b)=
[\psi J_V\psi^{-1}J_{\mathrm{reg}_D^m}^{-1}]
\quad\text{in}\quad A_G/(1-\tau)A_G .
$$
Changing $\psi$ by $S$ adds $(1-\tau)[S]$ before passing to this quotient. Isomorphic $D$-bundle models give the same result, and regular additions give zero change. Stable equality of differences therefore proves well-definedness, and direct sum proves additivity. For an arbitrary flat the point class is this chosen lift plus $(1-\tau)[S]$ as the identification varies. Indeed conjugating $R$ by $S$ introduces the factor $S R S^{-1}R^{-1}$ of this class. Induced stabilizers contribute zero. The full survivor group for the stated stabilization is consequently
$$
\boxed{\big(A_G/(1-\tau)A_G\big)\big/\delta(\ker(I:B_D\to B_G)).}
$$
The inputs involve bundles and ordinary equivariant automorphisms, with no search over gapped spectra. The bundle term should be checked before using a winding-only argument.

## Two one-dimensional evaluations

Take faithful $C_p$ with trivial base action. The fixed representation splits into character bundles, all isomorphic if the point gap exists, since $H$ maps character $j$ to $j+1$. On the circle these bundles are trivial: unwind an endpoint frame mismatch along a unitary path. For rank $r$ the block loops have classes given by determinant winding. One way to see this is to peel off the determinant and contract the special-unitary loop using the first-column fibration over $S^{2r-1}$ with fiber $SU(r-1)$ and induction from $SU(1)$. Thus $A_G=\mathbb Z^p$, $A_D=\mathbb Z$ maps diagonally, and the rank induction in even degree is injective. Use constant cyclic shift as reference. Conjugating by loops of windings $x_j$ yields block windings $w_j=x_{j+1}-x_j$. Conversely any zero-sum vector has this form by partial sums. The sector map is injective from the quotient by diagonal shifts and the remaining point invariant is $\sum_j w_j$. This explicitly constructs a representative in the ray gap for every vector in the kernel.

Now let $C_p$ translate the circle by $2\pi/p$ with the regular fiber and a flat reference. Equivariant bundles and automorphisms descend to the quotient circle by taking orbits and lift back by pullback, as is clear on evenly covered arcs. Thus $A_G=\mathbb Z$ by quotient determinant winding, $B_G=\mathbb Z$ by rank, and $I$ in even degree multiplies rank by $p$. The determinant of an induced automorphism is a product over the $p$ translates, with upstairs winding $p$ times the original and quotient winding equal to the original. So $I:A_D\to A_G$ is onto. There is one stable flat class and the full quotient winding survives. In a diagonal character basis multiply the cyclic shift on the left by $\operatorname{diag}(e^{ipk},1,\ldots,1)$ for a point representative of quotient winding one.

Run `python -I -B -X utf8 check.py` with NumPy for [loop checks](output.txt) at orders 3, 4 and 7. The computation illustrates the two chain maps. The bundle argument supplies the stable statement.
