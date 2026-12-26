# Work log · PC-15131

- Checked the project record, accepted list and all-state issue search. Read the construction of Lapa and Levin and the marginal-case discussion by Granet and Levin. The uniform summability condition fails for the original profile.
- A single flipped transverse label only gave a size-independent bound of order coupling. Selecting modes of deficient structure factor made the row estimate uniform and gave a quadratic wall bound. A magnetization block then gained two more powers. Direct absolute summation over its transverse components lost a logarithm, which I removed by estimating each row in the ground vector first.
- In the perturbative calculation, bounding denominators one at a time was too crude for the upper bound. Integrating over the relative times on the contracted graph gave matching-order estimates. I used the permanent lower bound after restricting to one balanced cut.
- Ran `python -B -I -X utf8 check.py`. At eight sites the leading coefficient before the factor of two is 13796527/7962624, with signed splitting divided by the leading term 0.987747 at coupling 0.005. The [output](check_output.txt) includes checks through 14 sites. These are local tests of the formulas, independent of any proposed gap scaling.
- Compared with the two related PC-3774 submissions on conditional splitting bounds and distinguished the metrics and gap assumptions.
