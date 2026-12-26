# Work log · PC-12291

- Reviewed the critical orbit and numerical checks in Appendix B of Royle and Sokal. The limit of that orbit alone did not rule out a finite hit of the chromatic value. The unit constant term excludes equality on the circle.
- Used the large iterate immediately after a hit and the inverse of the next iterate for higher branching. Checked the modular normalization against the theta products to get a height-dependent bound.
- Sampling the parameter circle showed that the real part alone can become negative. Replaced sampling by a test against the nonpositive ray using dyadic arcs with integer disk enclosures. Shorter tests through heights 16, 14 and 12 succeeded on 986, 592 and 347 arcs. Extended through 48, 40 and 32, then 64, 48 and 40.
- The final run of `python -B -I -X utf8 check.py` needed maximum dyadic depths 15, 14 and 13. See [output](check_output.txt). The run certifies only those finite ranges.
