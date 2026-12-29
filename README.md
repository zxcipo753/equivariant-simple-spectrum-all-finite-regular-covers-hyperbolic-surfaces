# Equivariant simplicity of the Laplacian on all finite regular covers of generic closed hyperbolic surfaces

Qian Peng and Peiwei Wu · December 29, 2026

**v1.0.1 archive** · [Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

Zenodo · [Concept 25738084 (all versions)](https://doi.org/10.5281/zenodo.25738084) · [v1.0.0 record, 10.5281/zenodo.25738085](https://doi.org/10.5281/zenodo.25738085)

## Results

For every genus at least three, one residual set of full measure in marked Teichmüller space works simultaneously for every connected finite regular unbranched cover. With the pullback hyperbolic metric, each real eigenspace of the scalar Laplacian is an irreducible representation of the deck group. A single quaternionic irreducible of real dimension four, for instance, contributes one root to the reduced characteristic polynomial.

On these same surfaces, two finite connected covers are isospectral with multiplicities exactly when their permutation characters agree in a common regular refinement. In genus two, Proposition 3 gives a fixed regular cover of degree 19,683 on which every pulled-back hyperbolic metric has a reducible eigenspace.

## Reading the proof

Sections 2–7 reduce a persistent multiplicity to a contradiction for the closed resolvent at negative energy.

- Appendices A and B isolate closed geodesics and oriented returns with prescribed finite image. The two endpoints distinguish the Fourier phases.
- Appendices C and D follow an analytic eigenvalue as a separating geodesic shrinks, including limits at the threshold of one quarter.
- Appendix E proves that the frequency variations span the symmetric equivariant operators on a fixed trace space.
- Appendices F and G give examples of small eigenvalue clusters and two inequivalent representations that agree on every simple closed curve.

## Reproduction

Run from the repository root with Python 3.8 or newer and assertions enabled. The script uses only the standard library.

~~~sh
OMP_NUM_THREADS=1 python3 -B verify.py
~~~

The script checks finite character tables, graph polynomials, exterior-square and finite-field calculations, and sample identities for holonomy products, boundary jumps and interpolation. Floating-point diagnostics cover radial solutions, trigonometric identities, lifted circle offsets and stationary points. These checks do not certify the analytic proof or the result over all covers.

Build the paper with Tectonic.

~~~sh
tectonic main.tex
~~~

The manifest covers the paper, source, verification script, README and citation file. Run the checksum check before rebuilding the PDF, since a new build can change its metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).
