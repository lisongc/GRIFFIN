<!--
File: README.md
Purpose: Describe archived regression inputs, comparison assemblies and rerun commands.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-11-30
-->

# Finite-result regression: historical baseline and extended amplitude

The explicitly selected `mat_SMaas` calculation includes fermionic mixed
electroweak–QCD terms in both the pole residue and off-resonance background,
for both full and zero-coefficient predictions. The fixtures preserve the
earlier `mat_SMNNLO` results and their existing canonical-strength mapping;
they are bundled in this local directory. The runner's
default mode constructs independent requested/zero-coefficient `SMEFTInput`
objects at the archived W masses. It separately resolves each current Gmu
point with `InputPoint<>` and checks its mass equation before fixing the
historical scattering inputs. It then constructs `FA_smeft<>`, `SW_smeft<>`, `matsmeft<mat_SMaas>` and
`DifferentialCrossSection` objects directly. The removed `SMEFTCalculator`
is not involved. The
[16 November regression audit](../../docs/history/REGRESSION_REPORT_2026-11-16.md)
records the upstream import checks; current summaries are written into the
build directory.

The public `matsmeft<>` default is now `mat_SMNNLO`. This regression explicitly
keeps `mat_SMaas` so the established extended-amplitude comparison retains
the same SM content. No fixture or tolerance is rebased for the default change;
`test_smeft_matrix_elements` separately exercises the default and precision choices.

These fixtures preserve **Jackson's full, finite predictions**, not their
linearization, a fitted derivative, or an independently reconstructed amplitude.
The golden sources and manifest are never modified to accommodate the added
SM terms. They describe the earlier `mat_SMNNLO` scattering setup, so the
runner's explicit `mat_SMaas` cross sections must not be compared to them
as though the SM content had stayed fixed.

The extended regression separates four checks:

1. Current and archived Gmu points each satisfy an independently evaluated
   mass equation with residual at most `1e-4 + 5e-11 GeV²`; the small allowance
   covers expression rounding. Their squared pole-mass difference has a
   separate `1e-4 GeV²` regression budget. This difference budget is not the
   fixed-point residual criterion.

2. A test-only assembly using `mat_SMNNLO` is checked against all original
   archived assertions, retaining the historical Jackson comparison.
3. Public full/SM amplitudes, cross sections and finite shifts are
   checked against a separately assembled `mat_SMaas` calculation.
4. Quantities unaffected by the scattering-class change—masses, widths,
   FA/SW/FV and contact amplitudes—are checked for consistency between the
   public calculation and comparison assemblies. The historical standalone Jackson FV
   remains excluded; FV comparisons here use the merged FA/SW construction.

The runner's default path uses the small, non-installed composition functions
in `tests/template_observables.h`. Each function constructs public template
objects around the input owned by the caller; the runner separately constructs
the zero-coefficient input and subtracts the results. The helper introduces
no mass equation, matching formula or production facade. FV now uses the
public `FV_smeft<>` class, which owns matching SMEFT FA/SW helpers and retains
the existing SM FV formula for charged fermions.

The reference assemblies construct pole inputs and scattering amplitudes
separately from the runner's public template path, but use the same archived mass
inputs and underlying SM kernels. Thus these tests validate assembly,
matching and the intended extension. They are not a new independent Jackson
benchmark or an independent derivation of the SM corrections. The comparison
modes are available only in this test executable.

The v1.2 import also adds a separate
[independent upstream v1.1.1 regression](../upstream_regression/README.md)
for zero-Wilson recovery and a
[frozen upstream v1.2 reference](../upstream_v12_reference/README.md) for the
new direct SM class. Those references supplement this historical archive;
they do not replace or regenerate its fixtures.

## Historical archive coverage

| Fixture group | Cases | Content |
| --- | ---: | --- |
| `individual` | 520 | 13 coefficients, 2 schemes, 4 energies, 5 strengths |
| `contact_mapping` | 80 | 40 original/relabelled contact-strength control pairs |
| `native_tables67` | 120 | Vertex/contact/combined benchmarks, full finite evaluation |
| `earlier_tables67` | 168 | Earlier finite benchmark values, including smaller strengths |
| `native_table4` | 40 | Paired finite electron FA/SW and W mass |
| `earlier_table4` | 15 | Original finite electron FA/SW at dimensionless C=0,+0.001,-0.001 |
| Total | 943 | |

The standalone historical FV formula is intentionally **not** a golden target:
the merged implementation reconstructs FV from FA/SW. No archived derivative,
odd projection, or alternative fixed-mass result is included. Outputs absent
from an old record are not invented or inferred. The original FA/SW complex
records are real; their real values are retained.

## Common inputs

All tests use massless unpolarized `e+ e- -> mu+ mu-`, with cross sections
`d sigma / d cos(theta)` in pb, `cos(theta)=0.5`. Cross-section cases use
`sqrt(s)=50,90,95,120 GeV`; EWPO-only cases use a dummy 90 GeV evaluation point.

| Input | Value |
| --- | --- |
| alpha inverse; Gmu | 137.03599976; 1.166379e-5 GeV^-2 |
| MZ; GammaZ | 91.1876; 2.4952 GeV |
| MW; GammaW (alpha inputs) | 80.377; 2.085 GeV |
| MH; mt; mb; mc; mtau | 125.1; 172.5; 2.87; 0.652; 1.777 GeV |
| Other fermion masses | 0 |
| DeltaAlpha; alpha_s | 0.059; 0.1179 |
| Lambda | 246 GeV |
| GeV^-2 to pb | 0.38937966e9 |

Mass/width numbers above are the original input numbers; archived outputs
separately label pole and running quantities. The Gmu finite solver predicts
the W mass and width. All unlisted Wilson coefficients are zero. Usual
individual strengths obey dimensionless `C=0.060516*t`, where `t` is the
coefficient in TeV^-2: `0,+0.001,-0.001,+0.01,-0.01`. Earlier cross-section
fixtures also contain `t=+/-0.0001,+/-0.00001`.

## Explicit contact convention mapping

The merged evaluator uses typed coefficient selectors with `set()`/`get()`. Cll current-exchange aliases
and Cee current-exchange/Fierz aliases share one total unique-operator
strength. The fixtures already translate Jackson's independently populated
raw slots to these canonical strengths:

```
L.Cll1122 = J.Cll1122 + J.Cll2211
L.Cll1221 = J.Cll1221 + J.Cll2112
L.Cee1122 = J.Cee1122 + J.Cee1221 + J.Cee2211 + J.Cee2112
L.Cle1122 = J.Cle1122
L.Cle2211 = J.Cle2211
```

This preserves both LL/RR contact strengths and the muon-decay contribution:

$$
\Delta_\mu=C_{\phi l,11}^{(3)}+C_{\phi l,22}^{(3)}
-\frac12C_{ll,L}^{1221},\qquad
-\frac12C_{ll,L}^{1221}
=-\frac12(C_{ll,J}^{1221}+C_{ll,J}^{2112}).
$$

Vertex coefficients are unchanged. Each fixture keeps
`original_raw_coefficients` alongside the translated `inputs.coefficients`.
It is an explicit test-input translation, **not** automatic addition by input
setters. The runner assigns each canonical value once. Alias setters use
latest-write-wins semantics, so applying raw pieces sequentially through
aliases, or zeroing an alias after setting the total, would corrupt the
import. Do not set all 81 raw tuples including zeros; initialize with a new
`SMEFTInput` or `clearWilsonCoefficients()` and assign one aggregated value per
unique operator. There is no new public importer API.

For example, old independent `Cll1221=a`, `Cll2112=b` must be imported with
one `set(Wilson4::Cll,first,second,second,first,a+b)` call, not two alias assignments.
Cll `1122`/`2211` and `1221`/`2112` form separate groups; Cee
`1122`/`2211`/`1221`/`2112` form one group. More generally the supported
orbits are `{prst,stpr}` for Cll and `{prst,stpr,ptsr,srpt}` for Cee, for all
generation labels. No extra Hermiticity or other-coefficient relations are
introduced. The pre-existing reordered Ceq/Cqe alias is unaffected.

The historical multi-coefficient contact benchmark has four `Cll=c` slots,
four `Cee=c/3` slots, `Cle1122=c/2` and `Cle2211=c/4`. Its translated input is
`Cll1122=Cll1221=2*c`, `Cee1122=4*c/3`, with Cle unchanged. All 40 archived
original-vs-canonical native controls agree exactly in both translated input
and expected output; regeneration checks this before writing fixtures.

## Runner protocol

The executable reads CSV from stdin and emits one JSON object per line on
stdout. Diagnostics belong on stderr. Input header:

```
id,scheme,energy_GeV,cos_theta,Lambda_GeV,CphiD,CphiWB,Cphil1_11,Cphil1_22,Cphil3_11,Cphil3_22,Cphie_11,Cphie_22,Cll1122,Cll1221,Cee1122,Cle1122,Cle2211,archived_MW_pole_GeV
```

`scheme` is `alpha` or `gmu`. Coefficients are dimensionless. The final column
supplies the archived pole MW for strict scattering comparisons; it is not a
seed for the current solver. Output must echo
the string `id` and provide the relevant numeric fields:

```
sigma_pb, sm_baseline_pb, delta_sigma_pb, solved_MW_pole_GeV,
MW_pole_GeV, MW_running_GeV, GW_pole_GeV, GW_running_GeV, MZ_pole_GeV,
FA_e, FA_mu, SW_e, SW_mu, amplitudes, contact_amplitudes
```

Each amplitude array contains four `[real,imaginary]` pairs ordered
**VV, AV, VA, AA** (initial current changes first). Extra output fields such as
FV are not compared to the deliberately excluded old Jackson FV; they can
be checked between the extended public calculation and comparison assembly. Only fields
actually archived for each case are required by the historical comparison.
Missing cases, missing observables, duplicates, unexpected ids, nonfinite
numbers and malformed arrays fail the test.

From the project root, run the current extended regression:

```sh
python3 tests/native_regression/compare_aas.py --runner build/release/tests/native_fixture_runner --summary build/release/native_regression_summary.json
ctest --test-dir build/release --output-on-failure -R regression
```

`compare_aas.py` runs the runner's public `mat_SMaas` evaluator and the test-only
`--reference-smnnlo` and `--reference-aas` runner modes. Optional
`--save-actual path.jsonl`, `--save-reference-smnnlo path.jsonl` and
`--save-reference-aas path.jsonl` retain those three outputs separately.
Here "reference" means the test-only comparison assembly, which evaluates
both nonzero and zero Wilson coefficients; it is not the independently
constructed zero-coefficient input used for the public mode's SM result. The latter
is evaluated through its own form factors, matrix and cross section. Existing
CSV/JSON historical observable fields retain their meaning. The appended CSV
mass and `solved_MW_pole_GeV` output separate the historical scattering point
from the current Gmu solution. Fixture bytes and all historical observable
tolerances remain unchanged.
The summary separates the original archived assertions, the extended
public-versus-low-level assembly comparison, and unchanged-output checks.
The mass/width/FA/SW/contact subset is also checked directly against the
historical archive. FV is checked between merged evaluations only.

The older archive verifier remains available for historical SMNNLO output:

```sh
python3 tests/native_regression/compare.py --emit-input
python3 tests/native_regression/compare.py --actual saved_reference_smnnlo.jsonl --summary historical_summary.json
python3 tests/native_regression/test_compare.py
python3 tests/native_regression/test_compare_aas.py
```

Do not run `compare.py --runner` on the runner's public `mat_SMaas` evaluator expecting
old scattering numbers: the extra SM terms intentionally change them.
The old verifier's `--group individual` option (repeatable) restricts its
archive checks; its default is all 943 cases. Reports give counts, failure
details and maximum absolute/relative differences per observable, including
the worst tolerance fraction. The fixture SHA-256 is checked before use.
The drivers have only Python standard-library dependencies.

Numerical comparison is `abs(actual-expected) <= atol + rtol*abs(expected)`.
Cross sections and shifts have a 1e-9 pb absolute floor; amplitudes 2e-15;
contacts 2e-20; FA/SW 1e-12; MW 5e-10 GeV. Relative tolerances are 2e-11,
except masses and contacts where they are 2e-12. Full exact settings appear
in `compare.py`, the extended-field settings in `compare_aas.py`, and the
machine-readable reports. The **shift is checked
separately**, so agreement in a large full cross section cannot mask an
incorrect small coefficient-induced change.

## Mass metadata for the seed change

The analytic tree-level seed can change the last accepted Gmu iterate while
both old and new points satisfy the fixed-point tolerance. To keep this effect
separate from scattering regressions, the runner uses the stored pole MW for
each historical point and derives its W widths with the unchanged prescription.
The zero-Wilson scattering baseline uses the existing `SMvalGmu` calculation,
which retains the historical 80 GeV seed. All 943 archived observable cases
remain strict; none is downgraded to a diagnostic.

Ten `earlier_table4` records contain FA/SW but no W mass. Their supplemental
masses are in `archived_solver_masses.json`, captured once from the verified
pre-change library using the 80 GeV seed. Before writing that sidecar, all
20 original FA/SW values were reproduced exactly. The sidecar records the
library, solver-source, runner-source and original fixture SHA-256 hashes.
It supplies missing input metadata only: it does not replace or regenerate
any golden observable. Normal tests read this metadata and never run an
alternate mass solver.

## Rebuilding fixtures intentionally

```sh
python3 tests/native_regression/build_fixtures.py --archive-root /path/to/griffin_jakcson
```

This mechanically copies native stored values, with only nb-to-pb conversion,
pairing of FA/SW records, the explicit contact-input mapping, and addition of
the earlier stored native shift to its stored native zero. The manifest
contains every original relative source path and SHA-256; fixture creation
does not invoke either physics implementation. Normal regression runs do not
need those external archive directories.
