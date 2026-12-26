# The second Weyl term for magnetic billiards with mixed boundary conditions

Peiwei Wu and Qian Peng · Version 1.1.0 · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25667436) · [Citation](CITATION.cff)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Lean 4 companion](magnetic-billiards-mixed-bc-lean4-l104.tar.xz) · [Finite checks](verify.py) · [Checksums](SHA256SUMS.txt)

This update adds a Lean 4 companion to the [original manuscript](https://doi.org/10.5281/zenodo.25667437). The statements and proofs are unchanged.

## Results

For smooth planar magnetic potentials with positive primitive actions almost everywhere on the periodic set, Theorem 4 characterizes the sharp two-term Weyl law at energy one by Fourier decay of the action distribution. It also covers actions of both signs when their magnitudes are separated under rational dilations. Theorem 5 constructs two small smooth radial fields with the same positive-measure periodic collision set in kinetic coordinates up to null sets. Both action distributions are atomless. Only one gives the two-term law.

Theorem 1 gives a return-phase criterion for a fixed connection, including a cancellation test on the hemisphere. Theorem 2 determines which concave moduli guarantee strict twist and the sharp two-term law for small smooth radial fields on the unit disk. In the divergent case one field can realize every member of a prescribed list of least periods exactly when the number of its members up to X grows more slowly than every positive power of X. Extra periods are permitted. The same lists can also be realized on sets of positive measure while the full periodic set is dense with empty interior. For each fixed partition both constructions have at least c/h eigenvalues within Ch² of one along a sequence.

Theorem 3 gives the criterion for a constant planar field with the ambient potential. Corollary 5.2 treats additional circulations outside a countable union of affine hyperplanes. The annulus at the end illustrates the exceptional case.

Sections 2.1 and 5.1 specify the external billiard theorems used for ordinary return lengths, nullity and constant-field actions. The radial constructions, mixed quasimodes and the variable-field action criterion in Sections 3–6 are independent of these geometric restrictions.

## What Lean proves

The companion covers selected arguments. **None of Theorems 1–5 is formalized in full.** In particular, the trace formula and the passage between spectral counts and phase tests in Theorem 4 remain analytic. The geometric constructions and recovery for actions of both signs also remain outside Lean.

| Part of the paper | Result and hypotheses | Lean entry point |
| --- | --- | --- |
| Spherical phases (§2.6) | For prescribed phase measures of finite total mass, the return coefficients vanish exactly when the root average is a multiple of Haar measure. | `Sphere.cancellation_iff` |
| Periods (§3.4) | Uniform Taylor estimates on the reduced rotations give a counting bound smaller than every positive power. | `Periods.packing` |
| Clusters (§4.5) | Given the cluster mass, form bounds and min–max inequalities, the two threshold comparisons exclude a constant second coefficient. | `Cluster.no_second_coefficient` |
| Linearized returns (§5.2) | The symplectic and tangent conditions determine the shear matrix and the formulas for its powers. | `Return.classify`, `Return.iterates` |
| Primitive actions (§5.4) | For finite measures, Fourier decay is equivalent to weighted equidistribution against continuous angular tests. For positive actions with integrable reciprocal and eighth-root phases, it is also equivalent to the damped repetition criterion. | `Equidistribution.criterion`, `Recovery.aggregate_criterion` |

### Finite measures and `Rajchman` (audit finding P1)

The paper requires a **finite measure**. In `MagneticBilliards/Decay.lean`, `Rajchman ν` alone says only that `charFun ν` tends to zero at positive infinity. For an infinite point mass at zero, the exponential is nonintegrable and Mathlib assigns its integral the value zero. This measure therefore satisfies the raw predicate. When using it in the sense of the paper, require `IsFiniteMeasure ν` separately and use finite scalars in `Transfer.scale`. The main equivalences assume finite measures, and `Recovery.Controlled` requires every control measure to be finite.

### Inspecting the companion

The archive preserves the audited bundle, including its references to the original manuscript. See `LEAN_BUNDLE/SCOPE.md` for hypotheses and `LEAN_BUNDLE/verification.json` for the recorded checks. The remote runs covered 11 modules and 86 named project theorems. The recorded `nanoda_bin` count of 42,025 declarations includes dependencies.

To verify the package and inspect the archived files offline, run the following before rebuilding the PDF. The Python bundle check verifies hashes and metadata only.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tar -xJf magnetic-billiards-mixed-bc-lean4-l104.tar.xz
python3 -B LEAN_BUNDLE/check_bundle.py --manifest-sha256 8ecec9f0956ead3deabbae6eeb363de7afdffd8366e850491ca3b1e2b0e5b5f7
~~~

## Manuscript and finite checks

Run the following from this directory with Tectonic and Python 3.8 or newer.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 verify.py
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
