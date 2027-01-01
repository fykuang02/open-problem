# Research log · PC-90767

Read #6900's free-square reduction, cosine comparison, dilation inequality and Gaussian-mixture proof of strict decrease. Checked the original endpoint normalization and Lammers' dichotomy. A single plaquette comparison leaves a sizeable error. Retaining every face constraint in the angle integral instead yields an exact projection identity. The projection estimate alone gives a high-temperature constant of one. Testing a vertex divergence with two separate face shifts excludes equality.

For response, the issue with replacing a sine by its linear term is possible volume growth of the error variance. In the angle representation off-diagonal insertions give a negative square plus a diagonal correction. This permits integration on a nonvanishing frequency interval.

Ran `python -I -B check.py` for two couplings, comparing the angle integral to finite sums over three unrestricted coordinates cut at 14. Outputs are diagnostic, with no numerical input to the proof.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:13 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
