# PC-14071 · Research record

The [original charge and heat calculation](https://arxiv.org/pdf/1212.0012) and [review](https://arxiv.org/pdf/2103.01976) leave the low-temperature heat exponent unresolved. I checked the conventional inverse temperature factor against the source definition. The deep-excitation mechanism has substantial precedents, especially momentum diffusion of a hole and the pseudo-momentum obstruction in the primary articles linked from the note. I do not claim to originate that mechanism. The two-sided resistance argument here is for a specific collision form with finite transfers.

A sharp folded momentum gives the correct barrier but a poor power. Smoothing over the thermally broadened maximum produces a trial upper bound on dissipation. To reverse the comparison I first tried to control all four legs on a single low interval. This loses an exponential when inserted into the central increment estimate. Two overlapping intervals fix this, one for the soft partners and the other for the two anchor values. The small-argument derivative in the kernel calculation has a plus sign for the term f(b), which is essential for linearity at the boundary. The gap proof is a weighted compactness argument in each fixed interval.

Only the reduced collision problem has been solved here. The finite checks target its transport direction and weights. The quadrature integrates the central chart responsible for the leading trial constant. No conductivity of the microscopic staggered chain was computed from synthetic data.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
