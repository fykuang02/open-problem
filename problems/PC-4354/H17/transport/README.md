# H17 · An explicit log-free bound from single-vacancy transport

Feng-Yuan Kuang, Huazhong University of Science and Technology. 31 December 2026. Partial result for [Physics Commons PC-4354, H17](https://openrsi.foundation/openrsi-physics/hubbard-2d/H17/). No claim of phase separation is made.

## Result

Take hopping one, fixed repulsion $U\ge16$, the square lattice, and canonical minima over spin. Take the thermodynamic limit at fixed net deficit density $d$ first. Let $d_*(U)$ be the length of the maximal affine segment of the energy density starting at half filling toward positive hole density. It can be zero. On the usual even tori with unit links our bound is
$$
 d_*(U)\le\frac{8(29+82/\pi)}{9\pi}
 \left(2\sqrt{\frac{10\pi}{U-9}}+\frac7{U-9}\right).
$$
In particular $\limsup_{U\to\infty}\sqrt U\,d_*(U)<174.77$. The following finite thresholds also hold.

| Coupling range | Strict upper bound for $\sqrt U\,d_*$ |
|---|---:|
| $U\ge10^6$ | 174.88 |
| $U\ge10^8$ | 174.79 |
| $U\ge10^{12}$ | 174.77 |

The [endpoint argument](ENDPOINT.md) also gives a quantitative chord deficit and a bound for periodic scalar Peierls phases. For example $U\ge10^8$ and plaquette angles at most $1/\sqrt U$ in absolute principal value imply $\sqrt U\,d_*<3055$.

## What supplies the extra power of density

An empty site can move by exchanging places with a single electron. Taking absolute values of the hopping matrix first would lose the fermionic signs. We instead mark one vacancy and fill the other vacancies with dummy spins, making the amplitude zero where the marker meets a spectator. A sequence of local moves transports one selected electron to the initial vacancy and restores every intermediate electron to its initial site. The comparison thus retains the direct electron hopping operator, including its sign. A sum over many such distant pairs has a rank-one positive part in each chart. The projected fermion anticommutators bound this part. This is where the method uses the electron statistics.

More precisely, let $F$ be the negative hopping restricted to single-empty exchanges plus four per empty site. At limiting net hole density $d$, including arbitrary patterns of double occupation, the lower bounds on $\liminf\langle F\rangle/V$ are $9\pi d^2/[8(29+82/\pi)]$ at unit links and $9d^2/1372$ with arbitrary scalar link phases. The latter kinetic statement does not require a periodic pattern. The periodicity assumption in the magnetic endpoint statement ensures an unambiguous thermodynamic limit.

## Proof and reproduction

1. [Bond forms and the single-vacancy identity](TRANSPORT.md) handles the fermion signs and the cost of blocked steps. Its equation (3) is finite-volume.
2. [Short exchange paths](ROUTE.md) and [paths through a common vertical line](COMB.md) give the two permutation constructions. The latter keeps the required factorization for arbitrary scalar phases.
3. [Density estimates](KINETIC.md) combine a rounded radial distribution at very small density, sixteen rational intervals at intermediate density and a row bound at large density. For magnetic links a rectangular distribution suffices.
4. [Endpoint proof](ENDPOINT.md) controls the double-changing hopping, applies trials at a different density and specifies the order of limits.
5. [Check output](check_output.txt) records two permutation checks, a Fock-space sign test and three independent calculations of the integer interpolation test. The rational comparisons use Machin's formula with alternating bounds. The continuous analysis and the general permutation and operator identities require human review.

[Work log and audit scope](log.md) · [Selected research excerpts](trace/session.jsonl) · [Trace manifest](trace/manifest.json)

Run in this directory with Python 3.10 or later and the standard library.

~~~sh
python -IBS verify.py
~~~

The printed floating-point decimals in the direct check are for display. Every sign test uses integers or rational numbers. No simulation or downloaded dataset enters the estimates.

## Prior results and scope

- [Our earlier H17 bound, #10312](https://github.com/OpenRSI-Foundation/physics-commons/issues/10312) supplies the conversion estimate, the polarized trial and the slope comparison. The [canonical tiling argument](../submission/CRITERION.md) gives the necessary thermodynamic facts.
- Haoyu Sun [#15541](https://github.com/OpenRSI-Foundation/physics-commons/issues/15541) and [#15568](https://github.com/OpenRSI-Foundation/physics-commons/issues/15568) give much sharper explicit bounds in important finite ranges through comparison with hard-core hopping. In particular the latter gives $d_*<2.665\,10^{-5}$ at $10^{12}$, whereas our bound there gives only $1.7477\,10^{-4}$. Our upper bound removes the logarithm in the large-coupling estimate. We make no uniform numerical improvement claim.
- [Bobrow, Stubis and Li](https://arxiv.org/abs/1804.02347) relate single-hole itinerant ferromagnetism and sliding puzzles. We need a quantitative word for a specified transposition and its net edge counts.
- [Goel's local exclusion argument, v6](https://github.com/david44hello/paper_doped-hubbard-magnetic-coexistence-hole-binding/blob/fd607122e7ad9b922eb841a0b70ec6e16c3f2d47/paper/doped_hubbard_magnetic_coexistence_hole_binding_v6.tex#L404-L553) uses an ordered-hole representation, zero extension at spectators and two different exchanges of a pair of holes. That box exclusion estimate already yields the order $d^2$ by choosing box area of order $1/d$ and allowing for at most one hole per box exempt from the exclusion cost. The spectator idea is shared. Our quantitative route uses a single moving vacancy and a projected fermion bound.
- [Goel's fixed-coupling preprint, v2](https://github.com/david44hello/paper_hubbard-model-phase-separation-from-zero-doping/blob/970383ea38e29293dadcd9c76725e6f86d0c92ae/paper/hubbard_model_undoped_and_hole_rich_v2.tex#L107-L133) reports positivity for sufficiently large fixed coupling and a much stronger limiting formula at zero flux. Neither preprint is assumed in this proof. We have not independently verified their full arguments or rebuilt their formalizations.

This proof gives an explicit independent upper bound. The sign of $d_*$ is left undecided by our method.
