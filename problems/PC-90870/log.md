# PC-90870 research record

Read the precise orders of limits and the prior virial and Vlasov work in #8003. Compared the physical interpretation with the trapped-rod simulations and the literature on conservation laws and harmonic gravitational relaxation. Earlier work on three rods (PC-15157) concerned invariant functions, a different question.

The rank-shift virial combines with the concavity gap of mean interparticle distance to isolate the squared spatial CDF discrepancy. The initial reduction appeared to require a joint thermal hypothesis on the second moment and the velocity distribution. Substitution of the total energy eliminates the velocity from the scalar. Convergence of the spatial distribution at random times fixes the force for every subsequential shifted path. The quarter-period formula supplies all velocity moments of that limit without unjustified passage of high moments through weak convergence. The moment hierarchy then rules out a persistent hidden velocity perturbation.

The numerical checks use continuous thermal integrals and direct harmonic flight to contacts. No equilibration rate is inferred from these short trajectories. The remaining challenge is a one-sided lower bound for the spatial scalar at the required limiting times.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
