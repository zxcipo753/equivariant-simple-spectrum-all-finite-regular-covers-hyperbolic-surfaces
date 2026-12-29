# Equivariant simplicity of the Laplacian on all finite regular covers of generic closed hyperbolic surfaces

Qian Peng and Peiwei Wu · December 29, 2026

**v1.0.2** · [Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

[Zenodo collection](https://doi.org/10.5281/zenodo.25738084) · [Archived reference manuscript for the Lean checks, v1.0.1](https://doi.org/10.5281/zenodo.25747149)

## Results

For every genus at least three, one residual set of full measure in marked Teichmüller space works simultaneously for every connected finite regular unbranched cover. With the pullback hyperbolic metric, each real eigenspace of the scalar Laplacian is an irreducible representation of the deck group. A single quaternionic irreducible of real dimension four, for instance, contributes one root to the reduced characteristic polynomial.

On these same surfaces, two finite connected covers are isospectral with multiplicities exactly when their permutation characters agree in a common regular refinement. In genus two, Proposition 3 gives a fixed regular cover of degree 19,683 on which every pulled-back hyperbolic metric has a reducible eigenspace.

## Reading the proof

Sections 2–7 reduce a persistent multiplicity to a contradiction for the closed resolvent at negative energy.

- Appendices A and B isolate closed geodesics and oriented returns with prescribed finite image. The two endpoints distinguish the Fourier phases.
- Appendices C and D follow an analytic eigenvalue as a separating geodesic shrinks, including limits at the threshold of one quarter.
- Appendix E proves that the frequency variations span the symmetric equivariant operators on a fixed trace space.
- Appendices F and G give examples of small eigenvalue clusters and two inequivalent representations that agree on every simple closed curve.

## What the Lean archive proves

The Stage-1 companion, `EquivariantSimpleSpectrum-lean4-stage1-v102.tar.gz`, provides partial proofs for all nine numbered results. None of the nine has a complete Lean proof. The archive includes the sources of `Covers`, 104 named theorem statements, a compressed export and records of two checks. See `SCOPE.md` in the archive for the hypotheses and missing steps for each result.

The real multiplicity criterion uses given irreducible invariant subspaces. It does not construct the Laplace eigenspaces or classify their Schur types. Other proofs concern characters and fixed dimensions, the characteristic genus-two quotient, a genus-three marking by a primitive ninth root, and parts of the analytic avoidance, tracking and sampling arguments. The geometric construction, transfer through the pinch and resolvent rank theorem remain analytic arguments in the paper. The graph polynomials and the tabulated genus-three marking are separate Python checks.

## Checking the files

Run the following from the manuscript directory with Python 3.8 or newer. Leave assertions enabled. Verify the checksums before rebuilding the PDF, since its metadata can change.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B verify.py
tectonic main.tex
~~~

The script checks the character tables and both graph models for the three groups in Appendix F. It tests the first graph in genera 3, 4 and 9. It also checks the finite-field table, exterior-square calculations and sample identities for holonomy, jump conditions and interpolation. Radial solutions, lateral ratios, sheet offsets and stationary points use floating-point diagnostics.

### Inspecting the Stage-1 export with Python

Place the archive beside `main.tex` and extract it into a fresh directory. The export checks use the standard library with LZMA support.

~~~sh
mkdir stage1
tar -xzf EquivariantSimpleSpectrum-lean4-stage1-v102.tar.gz -C stage1
(
  cd stage1
  shasum -a 256 -c SHA256SUMS
  python3 -B audit.py logs Covers.ndjson.xz
  python3 -B audit.py recheck Covers.ndjson.xz
  python3 -B proof_links.py Covers.ndjson.xz | cmp - proof_links.log
)
~~~

The scope checker pins the **entire** [v1.0.1 source](https://github.com/zxcipo753/equivariant-simple-spectrum-all-finite-regular-covers-hyperbolic-surfaces/tree/47d50af2e448e739a92396d07fcf2dfe3d6570a9), the companion script and each numbered statement by SHA-256. Lines 1–2677, including all nine statements, and `verify.py` are unchanged in v1.0.2. The added formalization section and revised contributions paragraph change the full source digest. Use the two reference files from the linked revision or obtain them in a checkout containing that commit.

~~~sh
ref=47d50af2e448e739a92396d07fcf2dfe3d6570a9
mkdir upstream_ref
git show "$ref:main.tex" > upstream_ref/main.tex
git show "$ref:verify.py" > upstream_ref/verify.py
(cd stage1 && python3 -B check_scope.py ../upstream_ref/main.tex)
python3 -I -B -c 'from pathlib import Path as P
def prefix(path):
    return P(path).read_bytes().splitlines(keepends=True)[:2677]
if prefix("main.tex") != prefix("upstream_ref/main.tex"):
    raise SystemExit("Manuscript prefixes differ")'
cmp verify.py upstream_ref/verify.py
~~~

### Replaying the formal checks

Python checks the supplied evidence. A new proof replay requires the pinned Linux toolchain and dependencies listed in the archive’s `README.md`. On a suitably equipped remote host, follow its two-directory recipe. Run `bash replay.sh` in each fresh source-only copy, then `bash compare.sh first second` from the extracted archive. The replay requires an empty build directory and creates its own export and logs. Keep the distributed export out of both fresh copies.

Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).
