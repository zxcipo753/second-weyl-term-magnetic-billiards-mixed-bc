# The second Weyl term for magnetic billiards with mixed boundary conditions

Peiwei Wu and Qian Peng

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

For smooth planar magnetic potentials with positive primitive actions almost everywhere on the periodic set, Theorem 4 characterizes the sharp two-term Weyl law at energy one by Fourier decay of the action distribution. It also covers actions of both signs when their magnitudes are separated under rational dilations. Theorem 5 constructs two small smooth radial fields with the same positive-measure periodic collision set in kinetic coordinates up to null sets. Both action distributions are atomless. Only one gives the two-term law.

Theorem 1 gives a return-phase criterion for a fixed connection, including a cancellation test on the hemisphere. Theorem 2 determines which concave moduli guarantee strict twist and the sharp two-term law for small smooth radial fields on the unit disk. In the divergent case one field can realize every member of a prescribed list of least periods exactly when the number of its members up to X grows more slowly than every positive power of X. Extra periods are permitted. The same lists can also be realized on sets of positive measure while the full periodic set is dense with empty interior. For each fixed partition both constructions have at least c/h eigenvalues within Ch² of one along a sequence.

Theorem 3 gives the criterion for a constant planar field with the ambient potential. Corollary 5.2 treats additional circulations outside a countable union of affine hyperplanes. The annulus at the end illustrates the exceptional case.

Sections 2.1 and 5.1 specify the external billiard theorems used for ordinary return lengths, nullity and constant-field actions. The radial constructions, mixed quasimodes and the variable-field action criterion in Sections 3–6 are independent of these geometric restrictions.

## Reproduction

Run the following from this directory with Tectonic and Python 3.8 or newer.

~~~sh
tectonic -X compile main.tex
python3 verify.py
~~~

The bibliography is part of the source. The verifier uses only standard-library integer and rational arithmetic.

| Check | Scope |
| --- | --- |
| Hemisphere | Pure harmonic blocks, mixed multiplicities and jumps, antipodal signs and rational couplings |
| Radial dynamics | Kinematic derivatives, two-cycle seeds, the negative-field case at x = 33/32 and sampled signed kernels |
| Local inversion | Two Abel integration orders, triangular inversion through degree nine and a dyadic critical-modulus model |
| Periods and boundary modes | Reduced fractions for denominators 5 through 10,000, cyclic matching for all binary words of lengths two through nine, grazing-mode counts on 72 grids and sample comparisons of nearby parameters |
| Constant field | Free Landau counts away from jumps, annular phase samples, shear determinants and repetition factors |
| Variable fields | Powers of sample linearized returns, real parts of Abel sums, gap lengths and divisibility for finite digit prefixes |

The analytic proofs cover the continuum estimates, inversion, infinite and nowhere dense constructions, spectral rank, phase limits, Fourier decay and the probabilistic example. The finite checks do not certify those arguments or the external geometric theorems.
