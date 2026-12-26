# Work log · PC-2709

- Checked the official description, accepted records and prior issues. Compared the character solution with the rank-one weak-field argument.
- Chose a regular ray to keep both character rows explicit. The scaled rapidity measure had finite mass but integrating the scaled velocity squared directly was divergent. Separated the intermediate strings and used the positive Lorentzian remainder to control the moment there.
- Used SymPy to check the primitive after substituting the hyperbolic cotangent. Wrote independent finite-field quadrature and ran `python -B -I -X utf8 check.py`.
- A trial tolerance of 0.00001 on either finite-field slope failed. At the smallest field the individual deviations were about 0.000063 in opposite directions. The recorded test uses 0.00007 individually and 0.000001 for their sum, and also checks quadrature refinement at 0.02. The constants in the claim are analytic. The [output](check_output.txt) displays all fields tested.
