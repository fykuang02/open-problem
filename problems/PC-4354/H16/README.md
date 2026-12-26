# H16 · Charge gap at $U/t\ge11.996$ and adjacent-sector bounds

A partial result for [Physics Commons PC-4354, H16](https://openrsi.foundation/openrsi-physics/hubbard-2d/H16/). The proof is written for expert review and uses computer-assisted inequalities.

On a periodic square with even $L\ge10000$ and $V=L^2$, take real uniform nearest-neighbor hopping $t>0$, no other hopping, zero magnetic field and chemical potential $U/2$. Write $E_q$ for the minimum **centered** energy at $V+q$ electrons, minimized over spin. For every $U/t\ge11.996$ and $1\le q\le V$ we obtain

$$
E_{\pm q}-E_{\pm(q-1)}
\ \ge\ 0.23t+0.474\max(U-12t,0),
$$

with the same sign on both subscripts. In particular at $U/t=11.996$ the two-sided charge gap is at least $0.46t$. Telescoping gives $E_q-E_0\ge0.23t|q|$. Consequently all grand-canonical ground states have $V$ electrons for $|\mu-U/2|<0.23t$ on these tori. Using unshifted energies requires subtracting the linear chemical potential term before comparing adjacent sectors.

## What the proof adds

- [One marked path](PROOF.md) extends the double-matching argument to arbitrary charge. Removing one marked component leaves a mobile background of charge $q-1$. An isometry and zero extension transfer the resulting lower form directly to the empty-background case of the earlier box argument.
- [A sharper vacancy bound](INSERTION.md) pays the onsite energy difference between $U/t=12$ and $11.996$ at each removed site. A maximum matching is reinserted first. Unmatched sites then have all four neighbors present, which permits a five-orbital test of a quadratic hopping trial. The pairs use a joint second-moment bound.

The input is [Xinyi Bai, #6406](https://github.com/OpenRSI-Foundation/physics-commons/issues/6406), including its **intermediate** inequalities, for a single added or removed electron at $U/t\ge12$. [Jacob Damböck, #5875](https://github.com/OpenRSI-Foundation/physics-commons/issues/5875) bounds all charges relative to half filling for $U/t\ge14.7$ on a broader class of tori and hoppings. [Jiewen Wang, #5804](https://github.com/OpenRSI-Foundation/physics-commons/issues/5804) uses a marked line in a history expansion. Exact source links and the comparison of methods are in [the proof](PROOF.md).

The result makes no claim about smaller tori, general fluxes, a fixed spin imbalance, neutral excitation gaps, Néel order or the milestones at $U/t=10,8$. It does not settle the parent doped pairing problem.

## Reproducing the checks

Run the following in this directory using Python 3.10 or later. The first six commands use the standard library.

~~~text
python -I -B -S check_site.py
python -I -B -S check_dimer.py
python -I -B -S check_marked.py
python -I -B -S check_ims.py
python -I -B -S check_dimer_operator.py
python -I -B -S check_boxes.py
~~~

An independent version of the site test uses python-flint 0.9.0 installed in the selected Python environment.

~~~text
python -I -B check_site_charpoly.py
~~~

The [recorded output](check_output.txt) labels the individual runs.

| Check | Scope |
|---|---|
| [Site](check_site.py) | Exact integer sign test, all 2048 leading principal minors across the two endpoints |
| [Dimer](check_dimer.py) | Rational sign tests on 19 triples at both endpoints, with convexity in [INSERTION.md](INSERTION.md) |
| [Marked components](check_marked.py) | Seven-site diagnostic for the three identities |
| [Localization](check_ims.py) | Six-site integer test of the kinetic matrix and the fermionic reordering in the isometry |
| [Pair contractions](check_dimer_operator.py) | Independent monotonicity bound and 613 exact operator-column comparisons |
| [Box records](check_boxes.py) | Row coverage and signs in the archived output, without recalculating the matrices by default |
| [Characteristic polynomials](check_site_charpoly.py) | Independent CAR ordering and exact sign test, also at a slightly higher one-site cost |

The size-independent path and interpolation arguments are analytic. The small Fock-space diagnostics illustrate their normalization and sign conventions.

## External certificate

The upstream reference is [Bai's PC-90655 directory at a3376d31fcf539d5010167232508d6ebc1b2d8d1](https://github.com/wwwbxy123/physics-commons-solutions/tree/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655). Use the stated upstream prerequisites and run this in that directory to reproduce the analytic stage and all box tests using the original driver.

~~~text
python verify.py --prec 192 --jobs 2
~~~

[Verification details](RESEARCH.md) give the input hashes, alternative worker invocation and interpretation of the [per-box records](box_records.txt). The present proof relies on the mathematical reductions in that version. The numerical replay checks their certificate, and the new argument remains a written proof without end-to-end Lean formalization.

See the [work log](log.md) and the [redacted, timestamped research excerpts](trace/manifest.json).
