<!--
File: KNOWN_ISSUES.md
Purpose: Record supported-domain limits and unresolved issues.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-12-05
-->

# Known issues and current scope

The public SMEFT templates select SM form-factor, matrix-element and Gmu
Delta-r implementations. They use the finite prescription; the retained
nonlinear terms are deliberate. See [migration](MIGRATION.md) for retired interfaces and input changes.

## 1. Corrected mixed background and remaining pole restriction

**The previously observed v1.1 mixed-background residual is resolved in the
imported implementation.** The updated `aasoffz.grid` is present, together
with the associated analytic changes. It should not be listed as an open
`mat_SMaas` defect. The changes are:

- v1.1.1 updates `aasoffz.grid`, removes the linear imaginary parts of the
  massless `zah0`/`zvh0` functions, and prescribes
  `zzhataas(s) = zzhataas(MZ²+10.01) * ((s-MZ²)/10.01)²`
  for `|s-MZ²| < 10 GeV²`.
- v1.2 linearly interpolates the complete one-loop pole-subtracted s-channel
  remainders between `s=MZ²(1±10⁻⁵)` for `|1-s/MZ²| < 10⁻⁵`, including
  the bosonic box terms in that subtraction.

The recorded residual diagnostic gives Im Q(0.01) about $-5.45\times10^{-14}$,
and the corrected `mat_SMaas` cross section is stable at the sampled
near-pole points. See the [dated audit](history/REGRESSION_REPORT_2026-11-16.md).

Exactly $s=M_Z^2$ still requires an explicit analytic limit for `mat_SMaas`
and `mat_SMNNLO2`: their inherited `resoffZaas()` contains real-pole divisions.
Their `result()` methods still evaluate that background, with no automatic
pole-expansion fallback.
The SMEFT wrapper passes this point through to the selected SM calculation;
choosing a suitable evaluation point or providing an analytic limit is the
caller's responsibility. Removing the wrapper check does not supply that limit:
mixed-background evaluation can return unreliable finite values, nonfinite
values, or fail in the underlying kernels. The finite-width propagator and, for `mat_SMNNLO`,
interpolated background are defined there.
Precision accuracy and smooth derivatives at interpolation boundaries have
not been established by the regression scans. These are remaining numerical
limitations, not evidence that the old grid defect persists.
Pole pseudo-observables remain available.

To inspect the corrected background and the separate new-class diagnostic:

```bash
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build/release --target near_pole_background near_pole_nnlo2 -j 4
./build/release/tests/near_pole_background
./build/release/tests/near_pole_nnlo2
```

## 2. Finite SMEFT scope and conventions

Vertices and contacts are real tree-level dimension-six corrections. The
explicit FA/SW shifts are linear at fixed resolved mass; the finite mass
solution, pole construction and full square retain their generated higher
powers. This is not a complete higher-order SMEFT expansion or a dimension-eight
calculation. See the [exact prescription](USER_GUIDE.md#exact-prescription).

Not implemented: complex/CP-odd coefficients, coefficient running or scale
matching, WCxf import/export, further tensor/Hermiticity constraints, a full
set of Higgs/dipole/charged-current observables, or uncertainty/covariance output.

Coefficient aliases identify unique operators; setters overwrite rather than
accumulate. Importers must aggregate independent raw contributions before
assigning a canonical strength. Follow the authoritative
[alias and normalization rules](SMEFT_IMPLEMENTATION.md#contact-aliases-and-canonical-strengths).

## 3. Process and observable coverage

The SMEFT matrix workflow supports reduced neutral-current amplitudes
$f_i\bar f_i\to f_j\bar f_j$ with massless external kinematics and V/A
currents. The species may be charged leptons, neutrinos or $u,d,s,c,b$, with
at least one lepton and distinct initial/final species. A charged lepton
paired with its same-generation neutrino is excluded in either direction:
the calculation lacks its t-channel W contribution. These rules allow 84
ordered species pairs with `matel` (`mat_SMNLO`), `mat_SMNNLO` or `mat_SMaas`.
`mat_SMNNLO2` additionally rejects neutrinos and bottom on either side.

In the SMEFT matrix workflow, identical-species scattering (including Bhabha),
four-quark channels, top,
external flavor-changing channels and scalar/pseudoscalar currents remain
unsupported. Tree-level `matsmeft<matel>` permits both angular endpoints for
its supported distinct-species processes. The loop-box expressions used by
`mat_SMNNLO`, `mat_SMaas` and `mat_SMNNLO2` still require an analytic endpoint
treatment. Choosing suitable angles is the caller's responsibility; SMEFT
wrappers do not add an angular-endpoint check to the SM kernels.
SM Bhabha support and local contacts do not
supply the missing crossed diagrams. Standalone SW for neutral fermions and
a finite SMEFT DeltaR observable are also unavailable. A neutrino matrix leg
uses equal vector/axial couplings without evaluating its supplied SW object.

The merged contact helper now matches distinct charged/neutral lepton pairs
and lepton-quark pairs in both directions for every available generation.
[Jackson's original `r4fSMEFT()`](https://github.com/lisongc/GRIFFIN/blob/a25076d9cdcbe5171cd73e32d4f1656ee82174e8/ffSMEFT0.in#L117)
provides this broader nonidentical-species matching; it has been restored
using canonical coefficients and configurable Lambda. Neither version supplies
four-quark or scalar/tensor contacts. Jackson's identical-species cases are
explicitly incomplete and remain rejected here. Local same-generation
charged-lepton–neutrino contacts remain available, although complete amplitudes
for that pair are rejected.

`DifferentialCrossSection` and `differentialCrossSectionFromAmplitudes` support
charged-lepton beams into different charged leptons, neutrinos or $u,d,s,c,b$,
and quark–antiquark beams into charged leptons or neutrinos with initial-color
factor 1/3. They reject neutrino beams and four-quark channels. Final-state
neutrinos need no additional spin factor. The matrix wrapper also excludes a
charged lepton paired with its same-generation neutrino because its SM kernels
lack t-channel W exchange; the low-level converter can square complete supplied
amplitudes for that process. SM identical charged-lepton
scattering, including Bhabha, is supported through the six-amplitude conversion
and the matrix wrapper. The converter always takes `VV, AV, VA, AA, SS, PP`;
set the last two entries to zero only when those amplitudes are absent.
The wrapper rejects the forward Bhabha
point $\cos\theta=1$ before evaluating the singular t-channel kernels. The
low-level angular conversion permits endpoints when supplied finite amplitudes.
Use `matel` or `mat_SMNNLO` for Bhabha. The selected matrix’s restrictions still
apply: `mat_SMaas`, `mat_SMNNLO2` and SMEFT matrices reject identical species;
NNLO2 also excludes bottom.
PDF convolution is still required to form hadronic Drell–Yan predictions.
These are unpolarized partonic two-body cross sections without beam polarization,
real-radiation integration, ISR convolution, fragmentation or detector cuts.
Color multiplicity three is not an inclusive QCD correction. The caller
supplies the desired unit conversion.

## 4. Selectable SM ingredients

`FA_smeft<SMFA>`, `SW_smeft<SMSW>`, `FV_smeft<SMFV>`, `matsmeft<SMMatrix>`
and `InputPoint<SMDeltaR>` select their SM ingredients independently.
FV owns SMEFT FA/SW helpers at the precision of its selected SM FV base.
Inherited form-factor error estimates cover the SM contribution only.
Changing a template argument does not supply additional SMEFT loop corrections
or establish the validity of every possible combination. The precision example
names each selected class; `mat_SMNLO` is an alias of `matel` and does not add
the one-loop off-resonance background supplied by `mat_SMNNLO`.

The defaults are NNLO+ form factors, `dr_SMNNLO` and `mat_SMNNLO`.
`mat_SMaas` remains explicitly selectable for its added mixed scattering terms.
A `matsmeft<mat_SMNNLO2>` selection remains subject to the
limitations below; its wrapper rejects neutrinos and bottom on either side.
The caller must supply positive charged-fermion masses for the SM logarithms; the wrapper
does not prevalidate them. The updated SM terms retain the upstream box
interpolation behavior described below.

The default `FA_SMNNLO` and `SW_SMNNLO` contain NNLO plus selected three-/four-loop
terms (**NNLO+**) and their own mixed electroweak–QCD corrections.
`mat_SMaas` adds selected fermionic mixed terms in both residue and background,
at the input's resolved mass. Full and zero-Wilson comparisons require
independently resolved inputs.
This is not complete off-resonance NNLO, nor a set of additional SMEFT loops.

Historical fixtures and current assembly tests are supplemented by the
[independent Jackson full-amplitude comparison](SMEFT_IMPLEMENTATION.md#independent-jackson-amplitude-comparison)
and [upstream v1.1.1 regression](../tests/upstream_regression/README.md).
Both use separately compiled references at matched inputs; neither independently
validates the Gmu mass solver. Jackson's near-pole background differs from the
merged interpolation, so the main-scan agreement must not be extrapolated to
the narrow interpolation window. Direct SM classes remain available under `sm/`.

### Upstream v1.2 SM class

`mat_SMNNLO2` is available from `<griffin/sm/xscnnlo2.h>`. Its `result()`
adds `resoffZ2f()`, `resoffZfb()` and `resvpol()` to the inherited construction.
The calculation now follows upstream `56fc36f`: `resoffZfb()` includes both
`compoffZfb()` and `compboxfb()`, and `resvpol()` includes `resaaa` and `resaaz`.
The updated boxes use complex-pole logarithms and the new `aafbboxs0.in` term.
**These complex-pole box terms are intentional additions to the calculation,
not a limitation.** The earlier `ca2d523` growth measurements in the historical
report describe the previous calculation, not this updated implementation.

The upstream interpolation prescription is also retained: `resoffZfb()`
interpolates inside `|1-s/MZc^2| < 1e-5`, using endpoints
`MZc^2*(1 +/- 1.1e-5)`. Within this prescription, `compboxfb(double sval)`
uses the matrix's stored `s` rather than `sval`, so the box contribution is not
evaluated at the shifted endpoints. This is intentionally preserved upstream
behavior. The separate validation limits concern precision accuracy and smooth
derivatives at the interpolation boundaries.

Remaining domain and validation limits:

- The fermion–boson sector rejects identical initial/final flavors, bottom
  quarks and neutrinos on either side with `std::domain_error`. The SMEFT
  wrapper applies these restrictions to both initial and final species.
- `resvpol()` takes logarithms of every charged-fermion mass from electron
  through top, requiring strictly positive masses. Grid extrapolation has
  no accuracy guarantee.
- Precision accuracy and smooth derivatives across the interpolation
  boundaries are not established by agreement with the upstream implementation.
- Exactly `s=MZc^2` is passed through by the SMEFT matrix wrapper; callers
  remain responsible for the mixed-background limit. The new complex-pole
  box terms do not remove real-pole divisions elsewhere.

The [independent reference](../tests/upstream_v12_reference/README.md) checks
60 points against unmodified upstream at matching pole inputs, including
points within the interpolation window. This establishes agreement with that
implementation, not a separate theory validation or complete off-resonance
NNLO coverage. The combination with finite SMEFT inputs retains the same
process and domain restrictions.

## 5. Fixed memory leaks and remaining low-level input errors

**The FV and `matel` memory leaks were fixed in `smeft_v1.1.2`.**
The [memory and ownership report](reports/MEMORY_OWNERSHIP_REPORT.md) describes
the ownership rules, repairs and verification scope.

The unified inputs own their parameter values. Form factors and matrix
elements borrow their `SMEFTInput`, and matrices also borrow supplied form
factors; those objects must outlive their borrowers. These are lifetime
requirements, not unresolved allocation leaks. SMEFT templates do not
prevalidate numerical SM inputs during construction or rebinding and add no
general result-finiteness guard. SM parameter reads use `inval::get()`, so
an accessed missing or nonfinite SM value throws `std::invalid_argument`.

Raw FA and FV composed from it can return nonpositive formula values.
`matsmeft::result()` still rejects nonpositive FA for its pole construction.
As with SM matrices, valid scattering kinematics are the caller's responsibility;
generic finiteness, positive-$s$ and angular-range checks belong to the
cross-section interfaces. `matsmeft` adds no exact-real-pole check; the selected
SM kernels' numerical limits remain the caller's responsibility.
The complete amplitude and contact-bearing component accessors retain the
checks needed by their selected expressions. Tree-level `coeffS()` is independent
of scattering kinematics and does not check them. The inherited `coeffS()` for
`matsmeft<mat_SMNNLO2>` includes no extra two-loop off-resonance sectors and
therefore does not inherit their bottom/neutrino exclusions. All these component
accessors still exclude the same-generation charged-lepton–neutrino process. Matching the borrowed form-factor
inputs and flavors is the caller's responsibility, as with SM matrices;
these bindings are not checked at evaluation. Inherited `coeffR()` and
`coeffSp()` have no additional SMEFT validation. Coefficient-selector,
generation-index, Lambda and mass-solver checks retain their exception behavior.
All Wilson ranks store values as supplied without a finiteness check;
numerical validity is the caller's responsibility.
`DifferentialCrossSection` separately rejects a nonfinite final cross section,
including nonfinite arithmetic propagated from its amplitudes. The low-level
amplitude converter and direct form-factor/matrix evaluations add no such
result check.

`inval` now has a virtual destructor, so derived inputs can be destroyed
safely through an `inval*`. Rebuild external programs after this class-layout
change. `SMEFTInput` uses the common input hierarchy, and `SMEFTvalGmu` checks
its storage and invalidates derived W values after incomplete or failed solves.

The shared input behavior also applies to SMEFT observables:

| Location | Current behavior | Policy / remaining limitation |
|---|---|---|
| `inval::get()` / `set()` | `set()` throws `std::out_of_range` for an invalid index; `get()` throws `std::invalid_argument` for an invalid index or an unset or nonfinite value. | `set()` can store nonfinite values for staged initialization. Supply complete inputs before evaluation and catch errors at the application boundary. |
| Custom-capacity `SMval` / `SMvalGmu` / `invalGmu` inputs | Their `compute()` routines access storage directly; undersized containers can access memory out of bounds before observable evaluation. | Require sufficient storage in these constructors, including construction from another `inval`, or remove custom-capacity construction for these fixed-layout inputs. |

Use the default-size input constructors. The SMEFT solver checks storage
for its own mass calculation; the observable templates do not provide a
separate input-validation layer. Neither can repair an input object that was
already constructed or used incorrectly.

The diagnosed unsupported cases in numerical routines such as `C0` and `D0`
now throw standard exceptions instead of printing and returning zero or
`HUGE_VAL`. SM diagnostic error paths follow the same policy. The library
does not print these errors; executables catch `std::exception` and report
`what()` once. This change does not add blanket finiteness checks to silent
mathematical functions or alter internal NaN staging, `realreg()` or
theoretical `errest()` estimates.

`SMval.h` no longer redefines mass macros. SM kernels use explicit `InputPar`
keys, so the former pole/running-width header-order issue is fixed. Integer
input access preserves the same slot meanings. Form-factor and matrix
constructors require typed labels. The ordinary enums and remaining integer
overloads for SM input access, setters and free functions permit category mixups
that `enum class` previously rejected; use the appropriate input, particle or
current names. Wilson coefficients use scoped `SMEFTPar`, `Wilson2` and
`Wilson4` identifiers with rank-specific `set`/`get` overloads; they do not
implicitly convert to SM input slots.
The distinct slots and external-user changes are listed in
[the migration guide](MIGRATION.md#typed-labels).
