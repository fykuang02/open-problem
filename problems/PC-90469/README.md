# Eleven exchange pulses are necessary for the linear six-spin subsystem CNOT

**[PC-90469](https://openrsi.foundation/openrsi-physics/#commons/p/PC-090469), partial result.** I obtain $N_{\min}\ge11$ with arbitrary real angles. This improves the lower bound ten of [Qian and Yu, #5435](https://github.com/OpenRSI-Foundation/physics-commons/issues/5435). I do not determine the minimum pulse count or the optimum depth. No restriction to a particular gauge preparation is made in imposing the gate condition.

## 1. Preliminaries

Label the six sites in physical order $A_3,A_2,A_1,B_1,B_2,B_3$ by 1 through 6 and the bonds by their left endpoint. Logical 0 and 1 use singlet and triplet on **23 and 45**, with phases as in [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3689) and [Fong and Wandzura](https://arxiv.org/abs/1102.2909). Require exact CNOT on logical bits tensored with one common gauge unitary on the entire 16-dimensional code. The gauge action is a partial swap up to phase by rotational symmetry. A pulse is $cI-is\,\mathrm{SWAP}$ up to phase with $c^2+s^2=1$ real. Delete identities. Inverting a working word gives another working word.

Assume a ten-pulse implementation. No word equivalent by commuting disjoint pulses and combining consecutive pulses can have fewer than ten nonidentity pulses by #5435. Write $n_i$ for the counts in order. The following two restrictions were proved previously.

* [#4323](https://github.com/OpenRSI-Foundation/physics-commons/issues/4323) gives $n_2,n_4\ge2$, $n_3\ge3$, $n_5\ge1$. When $n_5=1$, the pulse and the gauge gate are full swaps up to phase, and $n_1\ge2$.
* [#5435](https://github.com/QingyunQian/OpenProblemHunter/blob/52db0af3eef022673ea3a5d7fed53a3929540c9e/problems/PC-090469-advance/proof.md) gives $n_4\ge3$ if $n_1=0,n_3\le3$.

This leaves precisely
$$
 (1,2,3,2,2),\quad (2,2,3,2,1),\quad (0,2,3,3,2),\quad (0,2,4,2,2).
$$
On the target code the Pauli vector of spin 6 compresses to $\operatorname{diag}(1,-1/3)\otimes\boldsymbol\sigma_g$ by the displayed code vectors. The projector $P$ on the 56 singlet is a logical line with computational probabilities $1/4,3/4$, tensored with gauge identity. Its unit logical vector $u$ can be taken real, so $|\langle u,Xu\rangle|=\sqrt3/2$. Here $X$ is the logical flip. These elementary recouplings also appear in [#4323's proof](https://github.com/QingyunQian/OpenProblemHunter/blob/1c98ea513a436d82511f8513e05a91719e7c621d/problems/PC-090469-exchange-cut-obstructions/proof.md).

## 2. Single end pulses

**One pulse on 1.** Prepare control logical 0, so site 1 is a freely chosen gauge state independent of everything else. With target gauge maximally mixed the rest is rotation invariant, and the response of the final spin 1 to its input is $c^2$ on Bloch vectors, where $c$ is for this sole pulse. Thus the gauge partial swap has the same squared cosine. Instead take the control gauge maximally mixed and arbitrary target gauge. The output Bloch vector at 1 must now equal $s^2$ times the target gauge vector for either target logical input. Physically it equals $s^2$ times the vector at site 2 just before the pulse, because spin 1 was untouched and mixed. Thus 2 must carry the exact input target gauge for either logical bit.

In particular with target logical 0 this requires transfer from 6 to 2 through bonds $5,4,3,2$ in this chronological order before the sole pulse on 1. The inverse word requires the reverse path after it. In the first count vector at least one path has no extra pulses on its side. Invert if necessary so this is the incoming path. All four pulses on that path must be full swaps. Indeed for each pure gauge input the final receiving spin is pure and carries that input. The remaining system must have an input-independent state by linearity on superpositions of the two orthogonal inputs (take the initial two pairs in their pure singlets). The first departing spin 6 never interacts again in this path and retains fraction $c_5^2$ of its Bloch vector since 5 is mixed. Hence $c_5=0$. After this full swap the gauge is again independent of the rest and the next neighbor is mixed. Repeat on the other edges. But full swaps carry the original spin 6 to 2 even for target logical 1, giving response $-1/3$ instead of 1. This excludes the first vector.

**One pulse on 5.** By #4323 with both logical bits zero, the input at 1 must propagate to 6 and the inverse word has the same property. Thus the second vector contains the ladder
$$
 1,2,3,4,5,4,3,2,1
$$
in chronological order and one extra pulse on 3. Unless two 3 pulses combine, disjoint commutations put the extra pulse either outside the ladder or between the two 4 pulses, since 3 commutes with 1 and 5. Invert so any outside pulse comes last.

With both starting pairs 23 and 45 singlets, the first ascending path to the sole full swap on 5 must carry the gauge from 1 perfectly. A middle extra pulse can be placed just after the 5. The same departing-spin argument gives full swaps on the ascending path. At this point the spins in order carry the old labels $2,3,4,5,6,1$. A middle extra 3 thus acts on a singlet by a phase. The return path from site 5 to 1 must transmit the second gauge perfectly. Any last extra 3 does not touch 1, so the same reasoning forces full return swaps.

The ladder alone swaps 1 and 6. A last extra 3 would disturb the two defining singlets since the overlap of their product with its swapped image on 34 has modulus $1/2$, so any nonidentity such pulse leaves their common line. A middle extra 3 becomes an exchange on 45 after the ladder, since its two labels there were 4 and 5. On target logical 0 it is scalar and leaves pair 45 singlet even with control logical 1. This fails CNOT.

## 3. Untouched spin 1 and three bridges

For both remaining vectors use the [untouched-spin reduction and transfer lemma of #5435](https://github.com/QingyunQian/OpenProblemHunter/blob/52db0af3eef022673ea3a5d7fed53a3929540c9e/problems/PC-090469-advance/proof.md). On 23456 the word is, up to a common scalar, identity on 23 singlet times target code and identity on 23 triplet times logical $X$ on the target code (including identity on the target gauge). This follows by projecting the encoded control against both site-1 bras. In the one-down sector use position basis $e_2,\ldots,e_6$. The space $B_0=\operatorname{span}(e_4,e_5,e_6)\ominus\mathbb C(e_4+e_5+e_6)$ has zero transfer to 23.

To apply the transfer lemma with $m$ pulses on 3, let the columns of $L$ be $e_3$ acted on by the inverse cumulative internal rotations of 23 before each bridge. The columns of $R$ are the projections to $B_0$ of $e_4$ acted on by the inverse cumulative internal rotations of 456. Use pulse normalization equal to identity on triplets. Pulling internal rotations to the end gives
$$
 L C R^*=0,\qquad \operatorname{rank}L=2
$$
with $C$ invertible lower triangular. The rank assertion and triangular expansion are proved in #5435 independently of the count on 4.

For $m=3$, $R$ has rank one. Each target rotation in a gap between bridges therefore preserves the line of $2e_4-e_5-e_6$, so commutes with $P$ by rotation covariance, as in #5435. A gap cannot have precisely one pulse on 4, since it moves that line while 5 preserves it. If no 4 lies in any internal gap, the argument of #5435 for external rotations applies for any number of external pulses. Stripping them leaves a word on 234 preserving the target code, whose blocks on 4 must be scalar. It cannot entangle the logical bits. Otherwise at least two of the three pulses on 4 are internal. At least one of the two external target rotations then commutes with $P$. The word between the external rotations commutes with $P$. Its logical action after restoration on control 0 is identity, so the other external target rotation must also preserve the line of $P$ on the code. To see this, restrict to the input and output 23 singlet space times target code, an invariant subspace even after stripping the target rotations. On control 1 the final conditional $X$ would thus preserve that line, a contradiction.

## 4. Untouched spin 1, four bridges and two pulses on 4

Write the word in time order as
$$
 (V_1 D_1),\ U,\ (V_2 D_2),\ U_b,\ (V_3 D_3).
$$
Here $V_i$ act on 234, $D_i$ on 56, and $U,U_b$ are the two 45 pulses. Normalize each $D_i$ to act on the 56 triplet by 1 and on its singlet by $p_i$. Write
$$
 U=A I+B\sum_a\sigma_4^a\sigma_5^a,\qquad
 U_b^*=A'I+B'\sum_a\sigma_4^a\sigma_5^a .
$$
All four coefficients are nonzero since $A=c-is/2$, $B=-is/2$ up to common phase, and likewise for the inverse pulse.

Let $W_0$ embed a spinor as 23 singlet times spin 4. Put $W=V_1 W_0$, $W'=V_2W$ and $W_{\rm out}=V_3^*W_0$, absorbing the required common output phase in $W_{\rm out}$. Match the state just before $U_b$ to its required value propagated backwards. On 23 singlet times target 56 singlet and arbitrary spin 4 this gives
$$
 A p_1p_2 W'=A'\bar p_3 W_{\rm out},\qquad
 B p_1 V_2\sigma_4^a W=B'\bar p_3\sigma_4^a W_{\rm out}
 \quad (a=x,y,z).
$$
Indeed the three Pauli images on 5 of the 56 singlet form an orthonormal triplet basis. In particular $W_{\rm out}=h W'$ for a phase $h$ and
$$
 V_2\sigma_4^a W=z\sigma_4^a W',\qquad |z|=1,\qquad
 z=(B'/A')(A/B)p_2 .                                      \tag{2}
$$

**Vanishing compression.** The Pauli multiplication table applied to inner products of the three images in (2) gives
$W^*\sigma_4^a W=W'^*\sigma_4^a W'$ for every $a$. Suppose these matrices vanish. Use now the target spin-half subspace formed with 56 **triplet**, still with 23 singlet. Project the matching equation onto output 56 triplet. The identity terms and Pauli terms on 234 are orthogonal by the vanishing compression. Thus $A=A'h$ and $Bz=B'h$. For the latter equality the triplet-to-triplet Pauli term is nonzero because the three maps $\sigma_4^a W'$ have mutually orthogonal ranges by the same Pauli table and the projections of $\sigma_5^a$ to the triplet are the spin-one generators, whose squared sum is $2I$. Equation (2) forces $p_2=1$. The first matching equation gives $p_1 p_3=1$.

After removing $D_1,D_3$ the operation is therefore identity on spin 6 physically, while on control 1 its logical action is $D_1 X D_1^*$ on the target, with the gauge untouched. It must commute with the compressed Pauli vector of 6, hence be diagonal in the 45 computational basis. A traceless Hermitian involution diagonal there is $\pm Z$. Its absolute expectation in the 56 singlet line is $1/2$, whereas $D_1 X D_1^*$ gives $\sqrt3/2$. This is impossible.

**Nonzero compression.** Taking inner products with $W'$ in (2) gives $z=1$. Hence $V_2$ intertwines all site-4 matrices on the range of $W$ with their action on $W'$. It commutes with them on the entire space spanned by $(I_{23}\otimes M)Wv$ as $M,v$ vary, by applying the relation also to products of matrices.

That space is the site-4 space tensored with the site-23 support of the range of $W$, as is seen using matrix units. The support is rotation invariant and thus consists of the singlet, triplet, or both on 23. If it includes the triplet, $V_2$ acts there as an intertwiner on 23 tensored with identity on 4. Rotation symmetry and multiplicity one force scalar action there. On the orthogonal singlet times spin 4, if left over, it is also scalar. Thus $V_2$ acts on 23 alone. But then between $V_1,V_3$ the target-only word $U_b D_2 U$ must preserve the 56 singlet for all spin-4 inputs. Indeed the control-zero test with this singlet gives zero probability to leave it, and on averaging the input spinor the spin-4 marginal of $W$ is maximally mixed by rotation symmetry. This forces the whole target-only word to commute with $P$. The entire operation would commute with $P$, which fails on control 1.

The remaining case has $W$ supported on the 23 singlet alone. Then $W'$ must have the same support because the compression $W^*\sigma_4^a W=\sigma^a$ is maximal, whereas a spin-half intertwiner through the triplet has coefficient $-1/3$, and the coefficient for a mixture of the two paths is their probability-weighted mean. Consequently **each** $V_i$ preserves the 23 singlet times spin 4, using also $W_{\rm out}=hW'$.

Each $V_i$ therefore has either no bridge or at least two because a lone exchange on 34 cannot preserve the 23 singlet, even with arbitrary external 23 phases. The middle $V_2$ needs a bridge by the target-only argument above. At least one of $V_1,V_3$ also needs a bridge by the external-rotations argument of §3. Since there are exactly four bridges, they split as two consecutive groups of two, in $V_2$ and in just one adjacent $V_i$. Within each group a nonidentity 23 rotation separates the two bridges, else they could combine. Thus the last two $L$ columns in the transfer lemma are independent. The $R$ columns are equal within each group because there are no internal target rotations there. The two group values are nonparallel because their relative target rotation contains exactly one nonidentity 45 pulse flanked by 56 phases. Choose a vector in $B_0$ perpendicular to the first group value but not the second. Then $R^*$ sends it to a nonzero vector supported on the last two indices. Lower triangular invertibility of $C$ preserves that property. Applying $L$ cannot give zero. This contradicts the transfer lemma and finishes the count.

## Checks and limitations

Run `python -I -B check.py` with NumPy. It checks the count split, recouplings, Pauli spans and ladder permutations. No finite angle grid enters the argument. For implementation context see [DiVincenzo et al.](https://arxiv.org/abs/quant-ph/0005116) and [Ivanova-Rohling et al.](https://arxiv.org/abs/2402.10559). The argument assumes the exact positive CNOT convention and the five permitted bonds, and does not establish optimality of any known construction.
