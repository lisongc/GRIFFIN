# Upstream v1.2 amplitude reference

`points.inc` was generated on 2026-11-30 by `generate.cc`, compiled and linked
against the **unmodified upstream** repository at commit
[`56fc36fb6933f0002540a17f6be15c5b35fc3f00`](https://github.com/lisongc/GRIFFIN/commit/56fc36fb6933f0002540a17f6be15c5b35fc3f00).
It was not produced by the merged library or by a second implementation that
calls the merged library.

The generation environment was Apple Clang 16.0.0 on arm64 macOS. The upstream
library was built in Release mode (`-O3 -DNDEBUG -std=c++11`), and the generator
used `-O2 -std=c++11`. Floating-point values are emitted in scientific notation
with `std::numeric_limits<double>::max_digits10` digits after the decimal point.

There are 60 amplitude points: muon, up-quark and down-quark final states;
`(sqrt(s), cos(theta))` equal to `(50, -0.45)`, `(90, 0.3)`, `(160, 0.6)`,
and two points at `s=MZc^2 +/- 0.04 GeV^2`, `cos(theta)=0.3`; and the four
VV, AV, VA, AA current combinations. The last two energies lie inside the
new fermion–boson interpolation window. All charged-fermion masses are positive.

`generate.cc` records the complete input point. It first obtains the pole
masses and widths from upstream `SMval`, then supplies them as direct values
to upstream `inval`. This is necessary because that version's plain `inval`
mirrors its unsuffixed mass slots into the pole slots whenever any parameter
changes, including inside copied inputs used by the calculation. Matching
both sets of upstream slots keeps the physical pole inputs identical to the
merged implementation, whose typed snapshots preserve the pole values.

Each row contains the integer final-state/current labels, energy, cosine,
and five real/imaginary pairs in this order:

1. `mat_SMNNLO2::result()`;
2. a separately constructed `mat_SMaas::result()`;
3. `mat_SMNNLO2::resoffZ2f()`;
4. `mat_SMNNLO2::resoffZfb()`;
5. `mat_SMNNLO2::resvpol()`.

These fixtures verify the updated upstream calculation, including
`compoffZfb()`, `resaaa` and the complex-pole box terms in `aafbboxs0.in`.
The upstream `compboxfb(sval)` use of member `s` is deliberately unchanged.
The generator captures upstream's interpolation debug output so it cannot
contaminate the reference rows; the merged library omits that debug print.

Agreement does not establish complete off-resonance NNLO accuracy. The test
does not cover identical initial/final flavors, bottom/neutrino final states,
zero charged-fermion masses, exact `s=MZc^2`, angular endpoints, or
extrapolation beyond the supplied grids. No failure or NaN in those domains
is asserted as a required regression result.

To reproduce using a clean checkout of the exact commit, run from the merged
repository root (substitute the two absolute paths):

```sh
upstream_source=/absolute/path/to/unmodified/GRIFFIN
reference_build=/absolute/path/to/temporary/reference-build
git -C "$upstream_source" rev-parse HEAD
git -C "$upstream_source" status --short
cmake -S "$upstream_source" -B "$reference_build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cmake --build "$reference_build" -j 4
c++ -std=c++11 -O2 -I "$upstream_source" tests/upstream_v12_reference/generate.cc "$reference_build/libgriffin.a" -o "$reference_build/generate-v12-reference"
"$reference_build/generate-v12-reference" > "$reference_build/points.inc"
diff -u tests/upstream_v12_reference/points.inc "$reference_build/points.inc"
"$reference_build/generate-v12-reference" --ownership
```

The `--ownership` output supplies only the two `mat_SMNNLO2` numeric-input
values in `test_matel_ownership.cc`; its other matrix reference rows remain
frozen at their earlier values. The native Jackson and upstream v1.1.1
regression fixtures are unchanged.

The policy-minimum option permits the upstream CMake file's old minimum
version on CMake 4.x. It does not modify the source calculation. Different
compiler/platform combinations can yield small floating-point differences;
`test_sm_nnlo2` uses a relative tolerance of `2e-10` and absolute tolerance
of `2e-17` for the frozen values, plus tighter same-build decomposition checks.
Regenerate reference values only against an explicitly reviewed upstream
commit, not merely to make a failing port test pass.

SHA-256 checksums of the original generation inputs/output:

```text
d548794a1d14fbd7a676f729da44ff812898cfe7aa90b79ce790f586c265fb6b  generate.cc
c2efde0ff2ffd051f2af0aff252d1b73e6eaa34c3218eff61c54b1c86cedef79  points.inc
83bf836d62c7972e2929173f1f4ee10f48817b90d5f4199e56a83c200ad05c8b  upstream libgriffin.a
```

The archive checksum identifies the local build used for generation, not a
portable build requirement. The archive itself is not stored in this repository.
