# PC-3594 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T17:26:38+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003594/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T17:40:20+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the card and compared the correlator and hierarchy literature. Derived the pinned contact modes by imposing jets and matching degrees. Checked spatial decay in the projected mode algebra, the fixed-number filter argument and how to keep the moving projector controlled at collisions. Used alternate orders of fusing the two columns to isolate the individual deficits. Used the spherical Cauchy averages to keep the curvature term.

I found no earlier same-card solution. The 332 zero mode and vertex construction are established. The proposed step uses conditional electron measurements for fused columns, a locality estimate for projected fermions and conservation of each component to infer the separate pin deficits and the connection without a plasma screening assumption.

### Dated calculation notes

- 2027-01-02T17:30:23+08:00 PC-3594. Work at flux 5n+2 with n+n retained electrons, five unit pins of each species. Fusing a column (3,2) of K into a measured electron maps the remaining wavefunction to a conditional (n+1,n+1) 332 state after the opposite column is fused elsewhere. Use locality for a path of jet projectors to establish exterior density and additive deficits for each separate pin. Derivative of log norm then determines braiding. Uniform gaps must be hypotheses.
- 2027-01-02T17:38:11+08:00 PC-3594. Checked the 332 parent reference, chiral constructions and spectral flow. Use normalized LLL jet CAR for the propagation estimate, then compare a fused (3,2) column with a conditional up-electron measurement. Conservation gives both independent column sums of the deficit matrix. Chordal averaging leaves the self-curvature term, so the spherical coefficient becomes n+2/5.

## Verification

- 2027-01-02T17:41:02+08:00 · Study file modification time.
- 2027-01-02T17:41:03+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The finite checks cover 70 exact fusion evaluations, charges, degrees, spherical circular averages, self terms and the sign of the pair holonomy. These do not test the gap.

**Scope.** The required uniform spectral gaps, including for merged traps, are unproved. This covers a special Abelian two-component hierarchy model on the sphere, and does not address generic Coulomb systems or non-Abelian holonomies.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003594/) · [Abanin et al., 332 zero mode](https://arxiv.org/abs/1303.5372) · [Hansson et al., hierarchy review](https://arxiv.org/abs/1601.01697) · [Henderson et al., chiral trial states](https://arxiv.org/abs/2309.11910) · [Bachmann et al., spectral flow](https://arxiv.org/abs/1102.0842) · [Nachtergaele, Sims and Young, locality](https://arxiv.org/abs/1810.02428) · [Eum, Laughlin holonomies](https://arxiv.org/abs/2608.19619)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
