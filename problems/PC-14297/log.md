# PC-14297 research record

I compared Question 68 with the selected-time argument in [Section 5](https://arxiv.org/pdf/2607.23873). The order of limits is essential. First keep a finite time horizon while passing the integrated dissipation bound to the plane. The resulting constant no longer depends on the horizon. I checked that the local coupling and lift multiplicity estimates are uniform over tests of fixed support, and that restoring the actual exterior marginal requires a second variation error. The check uses discrete insertion and deletion to test that normalization independently. A continuum of Gibbs laws obtained by mixing two phases would evade a purely topological argument. The free subgroup estimate rules out that mechanism for empty-start limits. I have no bound on the number of ergodic weak Poisson factor Gibbs states at large activity.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
