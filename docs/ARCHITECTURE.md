<!--
File: ARCHITECTURE.md
Purpose: Explain calculation flow, ownership and source/build boundaries.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-12-05
-->

# Architecture and source map

Public SMEFT form-factor and matrix-element templates use the same `result()`
workflow as the SM classes. Their default SM ingredients are NNLO+ form
factors, `dr_SMNNLO` and `mat_SMNNLO`, preserving the finite prescription.
`mat_SMaas` remains an explicit choice for the additional mixed scattering terms.
The SM kernels incorporate upstream `v1.2`, with the newer `xscnnlo2.cc`
calculation from `56fc36f` and its `aafbboxs0.in` expression.

## The public calculation

Start with `<griffin/SMEFT.h>` and [the example](../examples/smeft_example.cc).

| Object | Responsibility |
|---|---|
| `SMval` / `SMvalGmu` | Ordinary SM inputs, including pole-mass conversion |
| `SMEFTInput : inval` | Own SM parameter slots, Wilson coefficients and Lambda |
| `SMEFTval : SMEFTInput` | Convert supplied running-width W/Z masses and widths to pole values whenever inputs change |
| `SMEFTvalGmu : SMEFTInput` | Derive the Gmu W mass and widths whenever inputs change |
| `InputPoint<SMDeltaR> : SMEFTvalGmu` | Select the SM Delta-r implementation for a unified input |
| `FA_smeft<SMFA>` / `SW_smeft<SMSW>` | Public form-factor objects extending the selected SM classes |
| `FV_smeft<SMFV>` | Selected SM FV formula with owned SMEFT FA/SW at matching precision |
| `matsmeft<SMMatrix>` | Reduced neutral-current amplitude with shifted pole inputs and one contact insertion |
| `DifferentialCrossSection<Matrix>` | Full angular square for charged-lepton annihilation, SM Bhabha and partonic Drell–Yan |

The SMEFT inputs, generation labels, matching helpers and observable templates
live in `griffin`, alongside their SM counterparts. There is no nested `smeft`
namespace. The `smeft/` directories still organize headers and sources.
Template arguments select individual SM ingredients. `ElectroweakSetup`,
`SMEFTCalculator` and its `prediction` request/result types are removed;
input objects pass directly to the SM-style calculation classes.

## Public object workflow

```text
                 inval
                    |
       SMEFTInput (SM inputs + coefficients + Lambda)
             /                 \
 SMEFTval (supplied MW)     SMEFTvalGmu (finite Gmu mass solution)
             |                 |
             |         optional InputPoint<SMDeltaR> selection
             \                 /
                    |
       FA_smeft<SMFA>, SW_smeft<SMSW>
                    |
         matsmeft<SMMatrix>::result()   -> one complex V/A amplitude
                    |
     DifferentialCrossSection<Matrix>::result() -> d sigma / d cos(theta)
```

FA/SW inherit only their chosen SM classes and add the existing
direct dimension-six shifts at the resolved mass. `EWPO_smeft.h` selects the
SM class; `EWPO_smeft.cc` implements the shared `deltaFA_smeft()` and
`deltaSW_smeft()` corrections. This follows the SM `EWPOZ.h`/`EWPOZ.cc`
header/source structure, with underlying vertex matching in `ff0_smeft.cc`.
`FV_smeft<SMFV>` also inherits its selected SM class. Its constructor uses
the SM class's `AxialFormFactor` and `WeakAngleFormFactor` type aliases to
install matching SMEFT helpers. It reuses the charged-fermion FV formula;
for neutrinos it returns FA directly. The existing partial/total Z-width
utilities can therefore use SMEFT FA/FV objects. Shared FV formulas evaluate
the helpers before indexing fermion tables, so SMEFT matching also handles
unsupported species before those lookups.
The form factors expose their borrowed input and fermion through the ordinary
`psobs::getinput()` and FA/SW `getftype()` accessors, with no separate metadata
base class. The matrix element borrows the
four supplied form factors and calls its selected SM implementation, adding
the local contact once. Its component accessors include the contact in `S`
and the off-resonance remainder; `coeffR()` and `coeffSp()` are inherited
unchanged, without additional SMEFT validation. Since the SM
component methods are nonvirtual, `result()` explicitly calls the selected
SM result before adding the contact; it does not add both representations.
For a neutrino leg, the vector/axial ratio is one and residue construction
skips that leg's SW evaluation. Standalone neutrino SW remains undefined.

The amplitude process guard accepts distinct species with at least one lepton,
excluding same-generation charged-lepton–neutrino pairs that need missing
t-channel W exchange. This covers 84 ordered pairs, including partonic
Drell–Yan and allowed neutrino channels. `mat_SMNNLO2` additionally excludes
neutrinos and bottom on either side. Process coverage and normalization are
separate: cross sections include charged-lepton annihilation, SM Bhabha and
partonic Drell–Yan, while neutrino processes remain amplitude-only.

The cross-section template lives in `core/tools.h`, with no SMEFT dependency.
It owns a matrix copy and evaluates VV, AV, VA and AA on a temporary copy,
plus SS and PP for identical charged leptons,
leaving the original current and kinematics unchanged. Only explicitly
constructing another zero-Wilson point requests an SM reference in this workflow.

## SM ingredients and finite prescription

`SMEFTvalGmu` solves the finite Gmu mass equation with SM Delta r reevaluated
at each iterate; a plain `SMEFTInput` keeps the directly supplied pole masses.
FA/SW feed the scattering pole construction. Formula definitions are maintained
in the [user guide](USER_GUIDE.md#exact-prescription) and
[SMEFT implementation](SMEFT_IMPLEMENTATION.md).

The SM matrix classes are cumulative:

| Class | Scattering content |
|---|---|
| `mat_SMNNLO` (default) | NNLO pole construction with the NLO off-resonance remainder |
| `mat_SMaas : mat_SMNNLO` | Adds selected fermionic mixed electroweak–QCD residue and background terms |
| `mat_SMNNLO2 : mat_SMaas` | Adds the active v1.2 fermionic two-loop off-resonance and vacuum-polarization terms |

Selecting `mat_SMaas` adds its mixed extension to the default `mat_SMNNLO`
construction. `mat_SMNNLO2` is also available explicitly; its added terms require
validation with the finite SMEFT pole inputs and supported flavors. Its
process restrictions and retained box interpolation behavior are listed in [known issues](KNOWN_ISSUES.md#upstream-v12-sm-class).
Local SMEFT contacts are absent from all three SM classes and are added once.

`differentialCrossSectionFromAmplitudes()` in `core/tools.h` converts complete
VV, AV, VA, AA, SS, PP amplitudes into an unpolarized cross section, including color,
angular factors, normalization and supported-process checks. It adds no
radiative corrections. It accepts charged-lepton beams into different charged
leptons, neutrinos or $u,d,s,c,b$, and quark–antiquark beams into charged leptons
or neutrinos. The
color factors are respectively 1, 3 and 1/3; the last includes the initial-color
average for neutral-current Drell–Yan. The same six-element array includes
identical charged-lepton scattering with color factor one; callers set SS and PP
to zero when those amplitudes are absent. Four-quark channels and neutrino
beams remain excluded. `DifferentialCrossSection<Matrix>::result()` checks the
species before evaluating four or six matrix channels. The wrapper and converter
share the point/color check and angular square without repeating validation.
The wrapper rejects same-generation charged-lepton/neutrino pairs because its
matrix kernels lack t-channel W exchange. It also rejects the forward Bhabha point before entering the
t-channel kernels; the low-level converter can square finite supplied
amplitudes at either angular endpoint.
Bhabha uses `matel` or `mat_SMNNLO`; `mat_SMaas`, `mat_SMNNLO2` and SMEFT
matrices still reject identical species. The selected matrix retains its other
restrictions, including NNLO2’s bottom exclusion. PDF convolution remains
outside these partonic helpers.

## Input ownership

`SMEFTInput` directly inherits `inval`, so its inherited `set(InputPar, value)`
and `get(InputPar)` access the same SM storage consumed by the existing kernels.
Wilson `set`/`get` overloads use scoped `SMEFTPar`, `Wilson2` and `Wilson4`
identifiers for zero-, two- and four-index coefficients. Their arguments
keep the coefficient's flavor rank explicit without exposing flat storage.
These setters and `setLambdaGeV()` update the additional storage.
Every setter calls the virtual `compute()` hook. The base container performs
no mass calculation. `SMEFTval` overrides that hook to convert running-width
W/Z masses and widths to pole values, keeping the supplied MW independent of
coefficients. Incomplete running pairs invalidate the corresponding pole pair;
use the base `SMEFTInput` for direct pole inputs. `SMEFTvalGmu` overrides the
hook to derive the finite Gmu mass and widths. It accepts staged initialization,
deferring the solve until
all required values and Lambda are present. Incomplete or failed calculations
invalidate the derived W values. Its solver uses a plain local input during
iteration, avoiding recursive setter calls or an SM-only mass replacement.

Construction from a unified input copies its values. `SMEFTvalGmu()` and
`SMEFTvalGmu(input)` are Gmu-only. `InputPoint<SMDeltaR>(input)` is a thin
Gmu-only derivative selecting the evaluator, with no parallel coefficient
or resolved-mass container. All use running-width Z inputs when present,
converting them to pole values; otherwise they use supplied pole Z inputs.
`smInput()` and `coefficients()` remain const views of the same input object.

The template creates a callback returning `SMDeltaR(input).result()` through
a protected base constructor; the shared solver calls it at each W-mass
iterate. This internal mechanism selects only SM Delta r, not FA/SW or the
matrix implementation. It is not a public callback option. The input stores
no scheme, solver-options or convergence-diagnostic state. Internal numerical
defaults remain $10^{-4}$ GeV$^2$ and 1000 iterations. Alpha calculations use
`SMEFTval` for running-width input conversion or plain `SMEFTInput` for
already-converted pole values. Neither performs a Gmu solve.
The template and Gmu input class share `SMEFTvalG.h`.

`FA_smeft`, `SW_smeft`, `FV_smeft` and `matsmeft` accept and borrow a `const SMEFTInput&`;
the matrix also borrows its form factors. Mutating that input updates subsequent
results, and a Gmu input recomputes its mass first. Copies of inputs own
independent values; copies of observables retain their external references.
Keep inputs and form factors alive and do not move them away while borrowed.
Form-factor cloning preserves the SMEFT dynamic type. To use another object,
call `setinput(point)` on all dependent objects; species changes require
matching form factors. As with SM matrices, the caller is responsible for
consistent form-factor inputs and flavors; the matrix does not check them.
This applies to ordinary SM, SMEFT, fixed and custom `psobs` objects.
Form factors and matrices also accept rebinding through
`psobs::setinput(const inval&)` when the object is a `SMEFTInput` or derived
input; plain `inval` is rejected. Constructors and typed setters reject both
const and non-const temporary inputs.

`InputPar`, `Fermion` and `Current` are ordinary `enum : int` types declared
directly in `griffin` in `core/classes.h`. Their enumerators supply the short
names: `MZ` has type `InputPar`, `ELE` has type `Fermion`, and `VEC` has type
`Current`. `Current::VEC` and `griffin::VEC` name the same enumerator; the other
currents are `AXV`, `SCA` and `PSC`. Qualified spellings select the same typed
constructors. Form-factor and matrix constructors have no integer
label overloads. Input access, setters and free functions retain integer
forwarding overloads; the enums implicitly convert to `int`, so those entry
points have less compile-time category separation than with `enum class`.
`Generation` remains a scoped enum. No label macros or
forwarding headers are introduced. Moving the types from `griffin::labels`
into `griffin` changes symbol names and requires rebuilding the library and
callers.

Standard-library names use `using namespace std;` inside `griffin` in library
headers and implementations, and within the example and test compilation
units. Public headers do not place this directive in the global namespace.
`std::move` stays qualified to avoid argument-dependent lookup and the
compiler's unqualified-cast warning. Other standard names, including `sqrt`,
`isfinite`, `array` and `unique_ptr`, use their short spellings.

A caller's `using namespace griffin;` also makes the imported standard names
available. If a caller has its own `vector`, for example, qualify that type or
use individual declarations such as `using griffin::inval;` instead of importing
the whole namespace. Local members and parameters named `data`, `left` or
`right` remain valid; qualify a standard function or manipulator if needed in
one of those scopes.

`inval` retains the shared storage, setter/compute protocol, copy assignment
and virtual destructor. It has no electroweak-scheme query or metadata.
Scheme selection follows the input class, matching the SM interface. The
public `EWInputScheme` enum and `ewInputSchemeName()` function are removed.

SM and SMEFT use the same exception-based input handling. Invalid indices in
`inval::set()` throw `std::out_of_range`; `get()` throws `std::invalid_argument`
for an invalid index or an unset or nonfinite value. The setter can still store
nonfinite values for staged initialization. Construction and rebinding do not
prevalidate numerical SM inputs. The templates add no general
result-finiteness check. Raw FA, and FV composed
from it, can return nonpositive formula values. `matsmeft` still requires
positive FA in its complete `result()` and checks the supported process.
Its `coeffS()` and `resoffZ()` retain the applicable process checks without
inspecting the supplied FA/SW. Angular endpoints and the exact real Z pole
are passed through to the selected SM kernels; their numerical limits remain
the caller's responsibility. Generic finiteness,
positive-$s$ and angular-range checks belong to the cross-section interfaces;
direct matrix callers provide valid kinematics as in the SM. `contactAmplitude()` delegates to
the standalone matching helper without requiring scattering kinematics.
Coefficient-selector, generation-index, Lambda and mass-solver checks remain.
Wilson values of every rank are stored as supplied without a finiteness check;
the caller is responsible for their numerical validity.
`DifferentialCrossSection` rejects a nonfinite final result, including nonfinite
arithmetic propagated from its amplitudes.

Diagnosed unsupported cases in SM and numerical routines throw standard
exceptions rather than printing and returning fallback values. Library code
does not report the same error to a stream; executables catch
`std::exception` and print `what()` once. Internal NaN staging, silent
mathematical functions, `realreg()` and theoretical `errest()` estimates are
not a general exception or finiteness layer.

The direct SM `FV_SMLO`, `FV_SMNLO` and `FV_SMNNLO` classes own their FA/SW
pair with `std::unique_ptr`. Copies duplicate the owned form factors while
continuing to borrow the same SM input; moves transfer the pair. Inputs must
outlive these FV objects. `FV_smeft` uses the same ownership and copying
mechanism for its SMEFT helpers; it does not store another input pointer.

`matel` and its derived SM classes own the four `psobsfix` objects created
from numeric values; the other constructor borrows supplied form factors.
Copies duplicate owned objects or retain borrowed references; moves transfer
ownership. Reassign moved-from objects before evaluation. SM inputs and
borrowed form factors must outlive the matrix element.

## Full and zero-coefficient calculations

Each input/form-factor/matrix combination evaluates one coefficient point.
For a finite SMEFT difference, copy the unified input, clear the copied Wilson
coefficients and resolve its Gmu mass independently. Construct matching
form factors and a matrix for each input, then subtract their `result()`
values. The zero-coefficient calculation must use its own W mass; clearing
only vertex/contact terms at the shifted mass does not recover the SM result.
There is no calculator facade or automatic paired-result container.

## Folder responsibilities

| Location | Contents |
|---|---|
| `include/griffin/SMEFT.h` | Primary SMEFT input, form-factor, matrix and cross-section interface |
| `include/griffin/smeft/` | Unified inputs, mass solver, form-factor/matrix templates and matching interfaces |
| `include/griffin/smeft/SMEFTInput.h` | Unified input storage directly inheriting `inval` |
| `include/griffin/smeft/SMEFTval.h` | Supplied-MW input with running-width to pole mass/width conversion |
| `include/griffin/smeft/SMEFTvalG.h` | Gmu-only `SMEFTvalGmu` and `InputPoint<SMDeltaR>` precision selection |
| `include/griffin/smeft/EWPO_smeft.h` | Public FA/SW/FV precision templates and direct-shift declarations |
| `include/griffin/smeft/xsc_smeft.h` | Public matrix template and contact declaration |
| `include/griffin/sm/` | SM inputs, form factors and amplitudes |
| `include/griffin/core/`, `numerics/` | Shared types, base classes, width/cross-section utilities and numerical interfaces |
| `src/smeft/EWPO_smeft.cc` | Direct dimension-six FA/SW corrections at the resolved input |
| `src/smeft/ff0_smeft.cc` | Underlying direct Z-vertex matching |
| `src/smeft/xsc_smeft.cc` | Local four-fermion contacts; other SMEFT sources handle inputs, masses and shifts |
| `src/sm/`, `src/core/`, `src/numerics/` | SM physics, shared implementation and numerical algorithms |
| `src/sm/expressions/`, `src/sm/grids/` | Formula fragments and tables included during compilation |
| `examples/` | Main SMEFT and v1.2 SM examples; older SM demonstrations in `legacy/` |
| `tests/` | API, assembly, scattering-equivalence, independent-reference and diagnostic checks |
| `docs/history/` | Historical evidence, separate from current API instructions |

Particle-to-generation lookup is private bookkeeping within `SMEFTInput`.
The public templates use shared matching functions in `griffin` and the mass
solver. SMEFT helpers have no extra `detail` namespace, and there is no parallel
calculator assembly.

## Build boundary

`GRIFFIN::griffin` exposes only `include/` to external users. SM sources include
their expressions and grids locally. Installation supplies the archive, public headers
and CMake package metadata. Expressions and grids are compiled into the
archive, so external users need no runtime copies. Generated files stay under `build/`.

`GRIFFIN_BUILD_EXAMPLES` enables the public-object and precision examples,
form-factor and matrix-element comparisons, contact/partonic-amplitude example,
and direct SM example.
`GRIFFIN_BUILD_LEGACY_EXAMPLES` independently enables `examples/legacy/`;
both default to OFF. `BUILD_TESTING` controls the test suite, including
scattering equivalence. Test reference headers are neither library inputs
nor installed interfaces.

Input access and particle/current implementations use `InputPar`, `Fermion`
and `Current`. Constructors require the label types; input access, setters and
free functions retain integer forwarding overloads. SM kernels read pole
mass/width keys; `SMval` and `SMEFTval` convert the separate running-width inputs.
Header order cannot redefine these keys.

Tests distinguish historical Jackson fixtures, assembly checks sharing the
production kernels, and independent upstream references at matched inputs.
Native and upstream v1.1.1 regression runners explicitly retain `mat_SMaas`;
they do not follow the `matsmeft<>` default or rebaseline their fixtures.
See [testing](../README.md#testing) for commands and reference provenance.
