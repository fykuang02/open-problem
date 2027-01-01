# What an eight-party minimal Bell violation certifies across cuts

Use [Denis Titov's example, #18177](https://github.com/OpenRSI-Foundation/physics-commons/issues/18177) for [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17984). The existence and endpoints of the example belong to that submission. Here I determine entanglement consequences of an arbitrary violation and a sharp extraction guarantee at the endpoints.

Write $T=1-2F$, $x=|\operatorname{Tr}\rho T|$, $\lambda=\sqrt{65}/8$. The statements below concern finite-dimensional strategies with two Hermitian involutions at each site. Fidelity with a pure target means its overlap with the output density operator. In a cut, all systems on one side may be processed jointly. Operations are local across the cut with classical communication (LOCC), trace preserving, on one copy. They may use the measurement operators and sign of the violation.

* For $x>1$ the state has negative partial transpose on **every odd cut**. On every one-versus-seven cut there is an extraction with Bell fidelity at least $1/2+(x-1)/4$.
* Across station eight versus the first seven, at $x=\lambda$ the exact worst-case optimal Bell fidelity is
$$
 \frac{1+\sqrt{2/65}}2 .
$$
In fact a particular partially entangled pure pair is always extractable. At general $x$ the same protocol gives fidelity at least $1-520(\lambda-x)$ with that partially entangled pair.

These protocols are alternatives for the chosen cut. They do not simultaneously extract seven or eight pairs, and do not establish genuine eight-partite entanglement. Related motivations are distillability from full-correlation inequalities in [Acín, Scarani and Wolf](https://arxiv.org/abs/quant-ph/0206084) and single-copy filtering for mixed qubit pairs in [Verstraete and Verschelde](https://arxiv.org/abs/quant-ph/0303007). The proofs below use the specific algebra of the minimal score and allow lower-order terms.

## The input identity

Denote the first seven local half-sums and half-differences by $A_i=(X_i+Y_i)/2$, $B_i=(X_i-Y_i)/2$ in cyclic order. Use $U,V$ at the last station. In the notation of [Titov's fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/b9f213236763c84075c2475ef9bf66dd6b231aa3/pc-91721/proof.md),
$$
 T=R+U\prod A_i+V\prod B_i,
$$
where $R$ sums the cyclic shifts of BAAA---, AB-B-B- and BBA-BAA with dashes for identities. The square identity is
$$
 T^2=I+C,\qquad C=-4^{-7}[U,V]\prod [X_i,Y_i].
 \tag{1}
$$
For completeness, each short word has odd counts of A and B and therefore anticommutes with each long product. Since $A_i B_i=-B_i A_i$ and $A_i^2+B_i^2=I$, the sum of individual squares equals $I$ by partition of the 128 A/B strings by the 21 short words and the two constants. The only commuting short pairs, numbering shifts from zero as right shifts and calling the three types $P,Q,S$, are translates of $(P_0,Q_5),(P_1,S_6),(Q_3,S_3)$. Their respective products are $J,-JA_4^2,-JB_4^2$ for $J=B_0(A_1B_1) A_2(A_3B_3) A_5 B_6$. This verifies the cancellation used in (1). The long cross term gives $C$ since $A_iB_i=-[X_i,Y_i]/4$. In particular $\|T\|\le\lambda$ and fixing any station to signs makes $T$ an involution. The first part of the argument applies to any score with this product-commutator form and involutive freezings, as in [Yang and Qian, Theorem 11.2 and Eq. (11.2)](https://arxiv.org/pdf/2612.25647v1).

## A witness that also gives a channel

Let $H=\pm T$ with $\operatorname{Tr}\rho H=x$. For partial transpose $\Gamma$ on an odd subset, multilinearity makes $H^\Gamma$ the same expression with transposed local settings there. Each of the corresponding commutators gains one minus sign relative to its transpose. Thus
$$
 (H^\Gamma)^2=I-C^\Gamma,\quad
 W=(H^\Gamma-I)^2\succeq0,\qquad W^\Gamma=2I-C-2H.
$$
The variance inequality gives $\operatorname{Tr}\rho C\ge x^2-1$. It follows that
$$
 \operatorname{Tr}\rho^\Gamma W\le -(x-1)(x+3).
$$
In particular $\rho^\Gamma$ has a negative eigenvalue for every odd cut when $x>1$. Quantitatively, the sum of absolute negative eigenvalues of $\rho^\Gamma$ is at least $(x-1)(x+3)/(1+\lambda)^2$ since (1) also bounds $\|H^\Gamma\|$.

Now transpose on one station $A$. Split its two involutions into common blocks of dimension at most two. Indeed their product is a unitary whose conjugation by the first involution gives its adjoint. Pairing an eigenbasis for nonreal eigenvalues with its image thus gives two-dimensional blocks, with simultaneous diagonalization on real eigenspaces. In an irreducible two-dimensional block both settings are traceless. Measuring this label leaves the score unchanged on average.

Work in such a block, and continue to use $H,W$ for its restrictions. Put $H_0=\operatorname{Tr}_A(H)/2$. This averages $H$ over all deterministic signs at the station. Hence $\|H_0\|\le1$. The commutator has zero trace at $A$, so
$$
 \operatorname{Tr}_A W=4(I-H_0)\preceq8I .
$$
Let $|\psi^-\rangle=(|01\rangle-|10\rangle)/\sqrt2$ and $\Phi=|\Phi^+\rangle\langle\Phi^+|$, $|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2$. Each vector of any decomposition of $W$ into unnormalized rank-one terms can be written $(I\otimes K_l^\dagger)|\psi^-\rangle$ for a unique map $K_l$ from the rest to a qubit, by reading off its two rows. Thus $\sum_l K_l^\dagger K_l=2\operatorname{Tr}_A W\preceq16I$. The grouped rest can implement the success subchannel with Kraus operators $K_l/4$. On failure both sides prepare $|00\rangle$. Using $(I/2-\Phi)^\Gamma=|\psi^-\rangle\langle\psi^-|$, the unconditional Bell fidelity is
$$
 \tfrac12-\operatorname{Tr}(\rho^\Gamma W)/16
 \ge\tfrac12+(y-1)(y+3)/16
 \ge\tfrac12+(y-1)/4 ,
$$
where $y$ is the **signed** block expectation of $H$ and the last difference is $(y-1)^2/16$. On a one-dimensional block $y\le1$ by freezing, so the product fallback suffices. Averaging proves the first extraction claim without assuming every block violates. This argument never bounds the dimension on the grouped side.

## The eighth station and the logical qubit

Measure all local block labels as above. Any branch containing a one-dimensional block has expectation at most one. Otherwise choose Pauli axes on the first seven qubits so that
$$
 A_i=c_i Z_i,\quad B_i=s_i X_i',\qquad
 c_i,s_i>0,\quad c_i^2+s_i^2=1.
$$
This follows by tracelessness and anticommutation. On the eighth set $U=Z$, $V=\cos\theta\,Z+\sin\theta\,X$ with $0<\theta<\pi$. Write $a=\prod c_i$, $b=\prod s_i$. The sevenfold products of $Z_i$ and $X_i'$ anticommute, so they realize $Z,X$ on one logical qubit tensored with the identity. Explicitly pair a basis of the positive eigenspace of the first product with its image under the second. Since $R$ anticommutes with both, it equals $Y\otimes D_0$ in these coordinates, for $Y=iXZ$ and Hermitian $D_0$. The short-word cancellation gives $D_0^2=(1-a^2-b^2)I$. Read out $D_0$ and discard its multiplicity. With $d=\pm\sqrt{1-a^2-b^2}$ its recorded eigenvalue, the score now acts on two qubits by
$$
 T_d=dI\otimes Y+aZ\otimes Z+b(\cos\theta\,Z+\sin\theta\,X)\otimes X .
$$
All these operations are local across the cut and preserve the expectation on average. The square is $I-(z/64)Y\otimes Y$ with $z=128ab\sin\theta\in(0,1]$. Each parity sector has trace zero for $T_d$ by Pauli orthogonality. Thus the top signed eigenvalue $\lambda_z=\sqrt{1+z/64}$ is simple and every other signed eigenvalue is at most one.

The top eigenvector is in the $Y\otimes Y=-1$ subspace. In its two opposite-$Y$ product basis vectors the diagonal entries of $T_d$ are $\pm d$ and the off-diagonal modulus is $\sqrt{a^2+b^2+z/64}$. Thus the Schmidt form of the top signed eigenvector is
$$
 |\phi_z\rangle=\cos\gamma\,|00\rangle+\sin\gamma\,|11\rangle,\quad
 0\le\gamma\le\pi/4,\qquad
 \sin^2(2\gamma)=\frac{a^2+b^2+z/64}{1+z/64}.
 \tag{2}
$$
The angle may depend on the entire branch, despite the subscript. Apply branch-dependent local unitaries bringing this eigenvector to that form, using classical communication to coordinate them.

At the endpoint, $z=1$ in every branch of positive probability. Hence $c_i=s_i=1/\sqrt2$ and $\sin\theta=1$. Equation (2) fixes $\sin(2\gamma_*)=\sqrt{2/65}$, and the output is the same pure $|\phi_*\rangle$ on all branches. Its Bell fidelity is $(1+\sqrt{2/65})/2$. For sharpness, take orthogonal settings and the maximizing eigenvector in any one $D_0$ block with a fixed pure multiplicity vector. Its only nonzero Schmidt coefficients are those above. Any deterministic LOCC output $\omega$ across this cut has
$$
 2\operatorname{Tr}\Phi\omega \le \|\omega^\Gamma\|_1 \le 1+\sin(2\gamma_*).
$$
The first bound uses $\|\Phi^\Gamma\|=1/2$. For the second, conjugating the channel by input and output partial transposes conjugates the local Kraus matrices on the transposed side entrywise, preserving complete positivity and trace preservation for the product Kraus description. Such a channel contracts Hermitian trace norm by splitting into positive and negative parts. The input norm follows by partial transpose of the pure Schmidt form. The bound persists under limits.

## Stability near the endpoint

Let $\delta=\lambda-x$. On a qubit branch write $w$ for the population outside its signed top eigenvector. Its expectation $y$ obeys
$$
 \lambda-y\ge(\lambda-1) w,\qquad
 1-z\le128\lambda(\lambda-y).
$$
For one-dimensional fallback branches set $w=1,z=0$ and these bounds still hold.

On qubit branches put $h_i=c_i^2-s_i^2$. Each $|h_i|\le\sqrt{1-z^2}$ since $z=\sin\theta\prod_i 2c_i s_i$. Now $64(a^2+b^2)$ equals the sum of all even products of the seven $h_i$, including one. There are 63 nonempty products and each has modulus at most $1-z^2$. It follows that
$$
 |a^2+b^2-1/64|\le (126/64)(1-z).
$$
In (2) the numerator therefore changes from its endpoint value $1/32$ by at most $(127/64)(1-z)$ and the denominator by $(1-z)/64$, with both denominators at least one. Thus $|\sin^2(2\gamma)-\sin^2(2\gamma_*)|\le2(1-z)$. Using the two nonnegative coordinates of the unit vector $(\cos 2\gamma,\sin 2\gamma)$ and $(\sqrt p-\sqrt q)^2\le|p-q|$ gives
$$
 1-|\langle\phi_*|\phi_z\rangle|^2=\sin^2(\gamma-\gamma_*)\le1-z .
$$
For the actual corrected state the loss is at most $2w+2(1-z)$ by decomposing a pure input along the signed top eigenvector and its orthogonal complement before projecting away from the target, then using convexity. This bound also covers fallback. Averaging gives loss at most $(2/(\lambda-1)+256\lambda)\delta<520\delta$ for $\delta>0$.

These conclusions are for extraction with communication and the stated grouping. No rigidity assertion is made for eight separate laboratories without communication.

## Research record

[PC-91721](https://openrsi.foundation/openrsi-physics/commons/p/PC-091721/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks the word partition, logical qubit reduction, 128 odd transpositions, all eight channel inequalities and the Schmidt spectra at three angle choices. The general proofs are algebraic.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
