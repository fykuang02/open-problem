# PC-15368 · How many Jordan blocks can survive in a homogeneous light-like transfer?

**Partial result.** If the isolated width-one mode $z$ is simple and its algebraic multiplicity is minimal ($w$ at width $w$), then *one width-two calculation* determines whether it is a single Jordan block at every width. More generally a first nonzero coefficient at width $d+1$ forces **all** subsequent block lengths. The transfer on this sector has an exact path expansion with width-independent coefficients, even for a fixed gate far from dual unitarity.

## Which hypothesis remains?

Use the full column transfer $T_w$. Remove its stationary projector as in Huang et al. for $F_w$, or work directly at $z\ne0,1$ with $T_w$. Let $E$ prepend the folded identity and $D$ contract the last leg with the dual trace. Normalize the single-leg pairing to one. Widths are implicit. Unitarity cancels the first gate on an empty wire and the last gate on a traced wire. In the conventions of Eq. (7) this gives
$$T E=E T,\qquad D T=T D,\qquad D E=E D$$
with the last equality for input width at least one. $E$ is injective and $D$ surjective on the full spaces. Width zero has no $z$ mode.

Write $G_w$ for the generalized eigenspace at $z$. The algebraic recursion in Eq. (9) of Huang et al. gives $\dim G_w=w$ through $W$ precisely when the mode is simple at one and absent from all new diagonal blocks at widths $2,\ldots,W$. This is the nonresonance assumption used below. It is the part of their first conjecture specific to $z$. We need neither a gap uniform in $w$ nor any assumption about the other eigenvalues. To apply this to a subleading mode one must also know that no mode overtakes it.

## Proof and an intrinsic coefficient

Polynomial spectral projections (or resolvents) intertwine with $D,E$ too. Thus $D:G_w\to G_{w-1}$ stays onto, by lifting in the ambient space and then projecting. The map $E$ stays injective. The endomorphism $S_w=E D$ on $G_w$ has $S_w^j=E^jD^j$ up to $j=w$, so its ranks are $w-j$. It is one nilpotent Jordan block, independently of the Jordan form of $T_w$.

Every operator commuting with a single shift is a polynomial in that shift. Indeed its value on a cyclic vector determines the values on the entire shift basis. Since $S_w E=E S_{w-1}$, restriction to the embedded smaller width forces equality of the coefficients modulo $x^{w-1}$. Therefore
$$
 T_w|_{G_w}=p(S_w),\qquad p(x)=z+\sum_{j=1}^{W-1}c_j x^j
 \quad\bmod x^w .
$$
In particular for $r\in G_1$ nonzero, choose **any** $x\in G_2$ with $Dx=r$. Then
$$ (T_2-z)x=c_1 E r . $$
This includes excursions through the other microscopic sectors via the spectral projection. A bare off-diagonal matrix element before decoupling the other modes can give a different test.

If $d$ is the first nonzero index (infinite if absent), then $p(S)-z=S^d$ times an invertible commuting operator when $d<w$. Thus for $k\ge1$
$$
 \dim\ker (T_w-z)^k=\min(kd,w).
$$
For $d\ge w$ the restriction is scalar. Otherwise there are $d$ blocks of lengths $\lfloor(w-1-i)/d\rfloor+1$ for $0\le i<d$. In particular checking geometric multiplicity one at width two suffices for the entire second conjecture for this mode, conditional on minimal algebraic multiplicities. Conversely, splitting at two cannot heal at larger widths under the same hypothesis.

## Boundary amplitude and paths

With $\Pi_w$ the spectral projector and $L,R$ the physical boundaries, this sector contributes exactly
$$
 L T_w^\tau \Pi_w R
 =\sum_{j=0}^{w-1} [x^j]p(x)^\tau \, L E^j D^j \Pi_w R .
$$
Each coefficient sums products of $\tau$ weights $c_{k_i}$ over nonnegative jumps summing to $j$, with $c_0=z$. Truncation is exact. For $d=1$ the highest power of $\tau$ after factoring out $z^\tau$ comes from
$$
 \binom{\tau}{w-1}z^{\tau-w+1} c_1^{w-1}
 (L E^{w-1} r)(\ell D^{w-1} R),
$$
where $\Pi_1=r\ell$ and $\ell r=1$. This also tests when boundaries erase the top power. The formula is valid for fixed integer $\tau\ge w-1$. Subleading spectral ordering alone gives no uniform control of other modes when $w$ grows with $\tau$. Neither positivity of the jump weights nor a diffusive physical front follows from the Jordan result.

## Reproduction and scope

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. In the Hilbert space of operators use orthonormal Pauli labels, normalized by the infinite-temperature inner product. The two-site matrix $W$ takes Pauli coefficients of $O$ to those of $U^\dagger O U$. In each collision the fresh site is the left input, memory the right input. Return the right output as the site and carry the left output as memory to the next collision. Initialize memory in the identity label and trace it out after the column. Acting on ket-bra pairs gives the four-copy transfer, with $E$ inserting the identity-label projector and $D$ taking a trace. The code verifies both intertwining equations before testing the ranks.

For the deterministic gate
$$
 U=e^{-i(0.38XX+0.26YY+0.12ZZ)}
 (e^{-i(0.17X+0.41Z)}\otimes e^{-i(0.52Y-0.31X)})
$$
the numerical width-one example gives $z\simeq0.48910057$. At two the first three nullities are $1,2,2$, and $c_1\simeq1.27729492$ in the indicated normalization. Solving $(T_2-z)x=Er$ implies $x\in G_2$, so $Dx=k r$ gives $c_1=1/k$. These finite checks are illustrative. They do not certify chaos, the absence of conserved quantities, or nonresonance at arbitrary width. The algebraic statements above hold exactly for any gate satisfying the stated conditions.

## Sources

[Huang, Li, Huse and Chan, Eqs. (7)–(12)](https://arxiv.org/pdf/2308.16179) · [Rampp, Moessner and Claeys, projected transfer and path expansion](https://arxiv.org/pdf/2210.13490)

The first reference supplies the full transfer recursion and conjectures. The second develops a projected path sum. The shift and its polynomial representation here act on the full transfer's exact generalized eigenspace.
