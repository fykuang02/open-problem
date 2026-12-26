# PC-90752 research record

On 26 December 2026 I compared the box definition in proposal 5785 with the height convention in arXiv:1810.10124 and the internal boundary in Bo Chen's submission 2797 for PC-1545. I read the pinned localization proof, including the conditional absolute-height comparison, spectral mass argument and removal of the cap. Its localization theorem is an external input with AI-checked status. The present implication does not depend on its large explicit constant.

The key difficulty was the possible uniform distribution of height residues even for a narrow height law. A boundary-reaching two-colour component measures the one-site deficit exactly. If this deficit vanishes, finite-window distributions acquire cyclic colour symmetry. A deterministic empirical mean square excludes such symmetry without assuming signed-height ergodicity. Conditioning on an upper bound at one distant site avoids a uniformity issue that would arise in removing a global height cap after taking a decorrelation limit. The finite tests compare height reconstruction and boundary contact directly on colourings.

For the separate extremal-state consequence I checked [Chandgotia et al., Theorem 1.3](https://arxiv.org/pdf/1810.10124#page=4) for full-rank sublattice ergodicity in dimension three. Extremality is used on individual height components. The six projected states are distinguished by staggered probability vectors. The argument does not classify all extremal measures.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
