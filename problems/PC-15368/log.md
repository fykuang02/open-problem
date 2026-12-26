# Work log · PC-15368

- Read the problem and checked the accepted list and all-state issue results. Compared the projected expansion with the two conjectures for the full transfer.
- The algebraic multiplicity recursion by itself left the geometric multiplicity undetermined. Composing the insertion and contraction on the generalized eigenspace gave a cyclic shift. Restriction then fixed the polynomial consistently across widths.
- Built both unprojected Pauli channels and checked the intertwining relations. A trial isotropic partial swap gave four null vectors at width two in floating point, so it did not supply the simple numerical illustration. The anisotropic rotated example gave one.
- Ran `python -B -I -X utf8 check.py`. At width two the first three nullities were 1, 2, 2, with the smallest retained singular value above 0.00015 in each test. Checked the proposed rank sequence for all strides through width 14. The [output](check_output.txt) is for local consistency tests, with no official checker.
