# PC-8107 · Boundary and circle cross-check

I compared the shift-sector assignment in [Huang et al.](https://arxiv.org/pdf/2110.03008), the identification by [periodic wavefunction overlaps](https://arxiv.org/pdf/2203.14992), and the trimer weights of [Numasawa et al.](https://arxiv.org/pdf/2611.26257). A spin-one endpoint in the translation sector is a stronger requirement than a nearly integral strip weight. The calculations separate two issues. First, gauging the cyclic symmetry forces a whole low-weight oscillator spectrum unless an ordinary current is already present. Second, the candidate in the negative neutral fusion representation has compulsory partners if the Haagerup tube action is unchanged by the seam.

I used the [cyclic spin selection rule](https://arxiv.org/pdf/2101.08343) and the [tube decomposition](https://doi.org/10.1007/JHEP03(2023)094) as inputs. The simplicity of the trimer boundary and the interpretation of a temporal symmetry label as an extra defect on an otherwise bare strip are separate hypotheses. A way to falsify the latter is to measure the line-inserted annulus in the transverse channel. If the identity column does not exhaust the ordinary strip, then a low grade could be distributed over other labels. The thresholds in the note assume no missing low levels in the indicated column.

The numerical test uses rounded low weights in the original stress-tensor normalization. The sparse oscillator count and the root-of-unity trace agree through grade twelve. Opposite dual charges must be counted at fixed chirality, so the first charged level has multiplicity one per oriented twist. I checked that the determinant sign test uses the reduced vacuum basis, with translations of the vacuum set to zero. The measured ranks and finite bond-dimension flags supply no rigorous error envelope. The comparison is therefore conditional.

The additional periodic diagnostic uses [cyclic gauging and its dual](https://arxiv.org/pdf/1704.02330). The charge projection in the dual twist recovers a charged state on an ordinary ring. In the two-chirality case I computed the zero-mode orbit trace and exchanged cycles. I checked the factor of three by comparing the oscillator trace in one channel to the product in the other at four imaginary moduli, and the ground weight independently by fractional point splitting. No assumption of a torus compactification lattice is needed. I have not extrapolated the charged periodic levels of the Haagerup model.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
