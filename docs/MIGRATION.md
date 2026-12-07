<!--
Purpose: list practical changes for external users of earlier merged GRIFFIN versions.
Merged-version authors: Jackson Wallace and Lisong Chen.
Last updated: 2026-12-05.
-->

# Updating an existing program

## Older SM callers

`InputPar`, `Fermion` and `Current` are ordinary `enum : int` types declared
directly in `griffin` in `griffin/core/classes.h`. Qualified names and short
names denote the same enumerators:

```cpp
InputPar parameter = InputPar::MZ;
Fermion particle = Fermion::ELE;
Current current = Current::VEC;
// MZ, ELE and VEC denote those same enum values.
```

Current enumerators are `VEC = 0`, `AXV = 1`, `SCA = 2` and `PSC = 3`.
Replace the previous `Current::vector`, `Current::axial`, `Current::scalar`
and `Current::pseudoscalar` spellings with `Current::VEC`, `Current::AXV`,
`Current::SCA` and `Current::PSC`, respectively. `Current::VEC` and
`griffin::VEC` name the same enumerator. No `griffin::vector` is introduced,
so importing `griffin` does not conflict with `std::vector`.

Form-factor and matrix constructors accept typed labels, including the familiar
short names. Integer constructor overloads have been removed. Change particle
and current variables or arrays passed to constructors from `int` to `Fermion`
and `Current`:

```cpp
using namespace griffin;
int parameter = MZ;
Fermion ini = ELE, fin = DQU;
Current iff = VEC, off = VEC;
Fermion typenum[5] = {ELE,NUE,UQU,DQU,BQU};
// input is a fully initialized SMval.
input.set(parameter,91.1876);
FA_SMNNLO fa(ini,input);
```

Both `FA_SMNNLO(ELE,input)` and `FA_SMNNLO(Fermion::ELE,input)` select the same
constructor. Labels still implicitly convert to `int`; input access, setters
and free functions retain their integer overloads. Those entry points do not
enforce strict separation of input, fermion and current categories at compile
time. Use the appropriate category and valid codes. This does not restore
preprocessor macros: `#ifdef` tests for old label macros still need updating.
`Generation` remains a scoped `enum class` type.

Use the canonical public includes and the existing target for new code:

```cmake
find_package(GRIFFIN CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE GRIFFIN::griffin)
```

Old flat includes such as `"classes.h"`, `"SMval.h"`, `"EWPOZ2.h"` and
`"tools.h"` can be retained by adding the core, SM and numerical header
directories to the search path, together with the normal include root. From
the repository root, after building the library:

```sh
c++ -std=c++11 -I include -I include/griffin/core \
  -I include/griffin/sm -I include/griffin/numerics \
  old_main.cc build/release/libgriffin.a -o build/release/old_main
```

Replace `old_main.cc` with the program's source path. For an installed library,
use the corresponding directories under its install prefix. No forwarding
header directory or separate compatibility target is required. The
[header mapping](#header-path-mapping) lists canonical paths for callers that
prefer updating their includes.

The copies in `examples/legacy/` already use typed label variables. Earlier
verification of unmodified upstream examples used the now-removed integer
constructors; see the [verification record](../README.md#testing) for its scope.

**Perform a clean rebuild of the library and its callers.** Moving the enum
types from `griffin::labels` into `griffin` changes their C++ type identities
and exported symbol names, even though their integer values are preserved.

Standard-library imports in public headers now stay inside `griffin`. If a
caller previously relied on those headers making names such as `cout` or
`string` available globally, add `using namespace std;` in that caller's `.cc`
file after its includes, or qualify the individual names. Library code uses
short standard names except for `std::move`, which remains explicit.

Mass slots retain their explicit meanings: plain `inval` stores the selected
slot without copying between running-width and pole values. Supply pole
inputs through `MWc`, `MZc`, `GWc` and `GZc` for direct calculations.
`SMval` converts running-width inputs, and `SMvalGmu` solves and converts as
before. `invalGmu` writes its solved pole mass to `MWc`. Pole widths use the
upstream v1.2 names `GWc` and `GZc` as enum members. Replace the earlier merged
spellings `GamWc` and `GamZc` with `GWc` and `GZc`, including qualified forms
such as `InputPar::GWc`. Their numeric slots remain 17 and 18; running widths
remain `GamW` and `GamZ`. Header order changes none of these names.

## Unified SMEFT inputs

`griffin::SMEFTInput` now directly inherits `griffin::inval`. It holds ordinary
SM parameters, Wilson coefficients and Lambda together. Replace
`griffin::smeft::Input` with `griffin::SMEFTInput`, and remove `smeft::` from
`Generation`, `InputPoint` and the matching functions. `WMassSolverOptions`
is removed as described below.
The `smeft/` header/source directories remain. Retired SMEFT namespace and
calculator APIs have no compatibility aliases. Older SM callers use the
enum labels and typed constructor arguments described [above](#older-sm-callers).

### Wilson coefficient set/get API

Replace the per-coefficient methods with `set` and `get` overloads. For example,
the former calls were:

```cpp
input.setCphiWB(0.01);
input.setCphil3(one, one, 0.02);
input.setCll(one, two, two, one, 0.03);
double cphiWB = input.CphiWB();
double cphil3 = input.Cphil3(one, one);
double cll = input.Cll(one, two, two, one);
```

Use the scoped coefficient identifiers instead:

```cpp
input.set(SMEFTPar::CphiWB, 0.01);
input.set(Wilson2::Cphil3, 1, 1, 0.02);
input.set(Wilson4::Cll, 1, 2, 2, 1, 0.03);
double cphiWB = input.get(SMEFTPar::CphiWB);
double cphil3 = input.get(Wilson2::Cphil3, 1, 1);
double cll = input.get(Wilson4::Cll, 1, 2, 2, 1);
```

`SMEFTPar` identifies the bosonic coefficients `CphiWB` and `CphiD`.
`Wilson2` identifies the two-index current coefficients, and `Wilson4` the
four-index contact coefficients. All three are scoped enums in `griffin`;
they do not implicitly convert to the integer SM input slots. The overload
requires the matching number of generation indices. Integer indices `1`,
`2`, `3` and the existing `Generation` overloads access the same coefficients;
indices outside `1–3` throw `std::out_of_range`. The
[coefficient table](SMEFT_IMPLEMENTATION.md#input-object-and-operator-coverage)
lists the supported identifiers, including the `Wilson4::Ceq` alias.

The old methods are removed without compatibility wrappers. SM `InputPar`
access and the Lambda methods (`setLambdaGeV()`, `lambdaGeV()` and
`inverseLambdaSquaredGeV()`) are unchanged. Wilson values, flavor ordering,
Cll/Cee canonicalization and the Ceq/Cqe alias are unchanged: `set` overwrites
the canonical value and invokes `compute()` just as before. Rebuild the library
and update its callers together.

Wilson setters no longer check numerical finiteness. Scalar, two-index and
four-index values are stored as supplied, including NaN or infinity; valid
numerical inputs are the caller's responsibility. Positive, negative and zero
coefficients remain allowed. Selector, generation-index, Lambda and dependent
solver checks are unchanged, and automatic `compute()` may still fail.

### Dependent masses

`SMEFTvalGmu`, declared in `<griffin/smeft/SMEFTvalG.h>`, replaces
`WMassSolution` and supplies the SMEFT analogue of `SMvalGmu`. It derives from
`SMEFTInput` and overrides `compute()`. SM, Wilson and Lambda setters all
trigger recomputation. Staged initialization waits for complete inputs;
incomplete or failed calculations invalidate the derived W values.
Assignment through `inval&` or `SMEFTInput&` also recomputes dependent values.
Assigning a complete `SMEFTvalGmu` copies its selected evaluator and parameter
values. There is no stored scheme, solver configuration or diagnostic state.

The primary workflow now uses one input:

```cpp
#include <griffin/SMEFT.h>
using namespace griffin;

// sm is a filled SMval containing the ordinary SM inputs, including Gmu.
SMEFTInput parameters(sm);
parameters.setLambdaGeV(1000.0);
parameters.set(SMEFTPar::CphiWB, 0.01);
SMEFTvalGmu input(parameters);
FA_smeft<> fa(Fermion::ELE, input);
SW_smeft<> sw(Fermion::ELE, input);
input.set(SMEFTPar::CphiWB, 0.02); // subsequent results use the recomputed W mass
Cplx value = fa.result();
```

Use `SMEFTval` from `<griffin/smeft/SMEFTval.h>` for supplied running-width
W/Z masses and widths. It behaves like `SMval`, converting to pole values
after each setter, and carries the Wilson coefficients on the same object.
Use plain `SMEFTInput` for directly supplied pole masses. `SMEFTvalGmu` accepts
pole Z inputs when running-width Z inputs are absent; when present, the
running-width inputs are converted as in `SMvalGmu`. For a different SM
Delta-r evaluator, use `InputPoint<dr_SMLO>` or `InputPoint<dr_SMNLO>` with
the same unified input. `InputPoint<>` defaults to `dr_SMNNLO`. The template
is now declared in `<griffin/smeft/SMEFTvalG.h>` alongside `SMEFTvalGmu`.
The standalone `InputPoint.h` is removed without a forwarding header.

`SMEFTvalGmu()` and `SMEFTvalGmu(input)` now always perform the Gmu calculation.
`InputPoint<SMDeltaR>(input)` does the same with the selected Delta-r class.
Explicit-scheme constructors and the separate SM/coefficient constructor
bridges are removed from these Gmu types. To retain directly supplied MW,
pass `SMEFTval` (running-width inputs) or plain `SMEFTInput` (pole inputs)
to the form factors and matrix instead. All Gmu
construction paths now convert running-width Z inputs when present, otherwise
using supplied pole Z inputs. For an authoritative pole-Z input, construct
an input containing the pole slots without running-width Z slots.

`WMassSolverOptions`, public evaluator-callback constructors, `inputScheme()`,
`massSolution()`, `additiveMassSquaredShiftOverMZ2()`, `iterations()` and
`finalResidualGeV2()` are removed. Read physical values directly, for example
`input.get(InputPar::MWc)` and `input.get(InputPar::GWc)`. There is no public
replacement for convergence diagnostics or tolerance/iteration controls.
The internal convergence controls remain $10^{-4}$ GeV$^2$ and 1000 iterations.
The starting value is now the analytic SM tree-level mass, computed internally
from Z mass, alpha and Gmu; no starting MW is required. A seed change can alter
the accepted iterate within solver accuracy. Compare with the earlier
fixed-80-GeV/Jackson iteration using that accuracy instead of requiring bitwise
equality.
`InputPoint` retains a protected callback mechanism for precision selection.
Rebuild callers because the reduced input state changes the class layout.

`InputPoint` remains a thin derivative of `SMEFTvalGmu`; the former
`ResolvedInput` container is removed. Inherited `smInput()` and `coefficients()`
are const views of the same unified object. Copies own independent values.

## Removing the setup wrapper

`ElectroweakSetup.h` and its wrapper class are removed. `EWInputScheme` and
`ewInputSchemeName()` are also removed from the public API, with no replacement
enum. Select the input class, as in the SM interface:

```cpp
SMEFTval input;       // supplied running-width MW, GamW, MZ and GamZ
// Alternatively:
SMEFTvalGmu gmuInput; // Gmu-derived W mass/width, including SMEFT corrections
```

`SMEFTval` converts the supplied running-width pairs to fixed-width pole
values through `compute()`. Use plain `SMEFTInput` if the supplied values
are already pole masses and widths. A `SMEFTInput(smval)` copy remains a
snapshot; it does not retain `SMval` conversion behavior after setters.
Applications can print scheme names as ordinary strings. Test scans should
instantiate the chosen input class instead of passing a scheme enum.
The `derivesMWFromGmu()` query is removed from `inval` and its derived classes.
The existing copy-assignment and virtual-destructor behavior is unchanged.

Replace `InputPoint(setup, coefficients)` by constructing one unified input:

```cpp
SMEFTInput input(smInput, coefficients);
InputPoint<> point(input); // finite Gmu solution
// For supplied MW, use input directly instead of constructing point.
```

`InputPoint<>(input)` uses running-width Z conversion when those inputs are
present, otherwise supplied pole Z values. For alpha calculations,
`SMEFTval` converts supplied running-width pairs while plain `SMEFTInput`
retains supplied pole values. Neither performs a Gmu solve.
There is no explicit-scheme or split-input bridge on `SMEFTvalGmu` or
`InputPoint`.

## Replacing SMEFTCalculator

`SMEFTCalculator.h`, `SMEFTCalculator.cc` and the calculator class have been
removed after the direct workflow passed its regression checks. Its
`prediction::PseudoObservable`, `pseudoObservableName()`, `ScatteringPoint`,
`CurrentChannel` and `FinitePrediction` types are also removed. Include
`<griffin/SMEFT.h>` and construct the inputs, form factors and matrix elements
directly. No calculator facade replaces it.

| Former calculator call | Direct replacement |
|---|---|
| `pseudoObservable(WMass, ...)` | `input.get(InputPar::MWc)` |
| `pseudoObservable(FA, fermion)` | `FA_smeft<SMFA>(fermion, input).result()` |
| `pseudoObservable(SW, fermion)` | `SW_smeft<SMSW>(fermion, input).result()` |
| `amplitude(point, channel)` | A `matsmeft<SMMatrix>` with the requested `Current` pair, then `result()` |
| `amplitudes(point)` | Evaluate a matrix copy for VV, AV, VA and AA using `setform()` |
| `contactAmplitudes(point)` | `fourFermionContactAmplitude(...)` for each V/A pair |
| `differentialCrossSection(point)` | `DifferentialCrossSection<Matrix>(matrix, unitConversion).result()` |
| `massSolution()` | Removed; read mass/width slots through `get(InputPar::...)`; convergence diagnostics have no public replacement |
| `total()` | The requested-coefficient object's `result()` |
| `smResult()` / `modelCorrection()` | Independently evaluate zero coefficients / subtract the two results |

To preserve the former default, select `dr_SMNNLO`, `FA_SMNNLO`, `SW_SMNNLO`
and explicitly use `matsmeft<mat_SMaas>`. The matrix default is now
`matsmeft<mat_SMNNLO>`; the form-factor and Delta-r defaults are unchanged.
Supply kinematics and current labels directly to the matrix; `ScatteringPoint` and
`CurrentChannel` wrappers are unnecessary.

For example, given initialized unified `SMEFTInput parameters`:

```cpp
using namespace griffin;
SMEFTInput zeroParameters(parameters);
zeroParameters.clearWilsonCoefficients();
InputPoint<> fullInput(parameters), zeroInput(zeroParameters);
FA_smeft<> fullFA(Fermion::ELE, fullInput);
FA_smeft<> zeroFA(Fermion::ELE, zeroInput);
Cplx total = fullFA.result();
Cplx smValue = zeroFA.result();
Cplx correction = total - smValue;
```

The two Gmu inputs solve their W masses independently. For the alpha scheme,
use plain `SMEFTInput` objects with supplied pole masses. For scattering, construct
matching form factors and a matrix for each point and subtract the resulting
cross sections. Keep every borrowed input/form-factor object alive.

Replace a former FV request with `FV_smeft<>(fermion, input).result()`.
The optional template argument selects `FV_SMLO`, `FV_SMNLO` or `FV_SMNNLO`
(default), together with matching SMEFT FA/SW helpers. Neutrinos use FV = FA;
the existing partial/total Z-width utilities accept the new class.
Using an ordinary SM FV object alone omits the direct SMEFT shifts. The
[formula](USER_GUIDE.md#exact-prescription) documents the composition.
A finite SMEFT DeltaR observable remains undefined.

## Public template workflow

`FA_smeft<SMFA>`, `SW_smeft<SMSW>`, `FV_smeft<SMFV>` and `matsmeft<SMMatrix>` accept a
`const SMEFTInput&` and call `result()` as before. Form factors and matrix
elements borrow the complete input; matrices also borrow their supplied
form factors. Keep these objects alive. Mutations of the borrowed input
are visible to subsequent evaluations; changing an object from which it
was copied does not modify the copy.

The `detail` namespace and `PoleObservable` metadata base are removed.
FA/SW templates now inherit only their selected SM class. Replace form-factor
or matrix `resolvedPoint()` with inherited `getinput()` (a `const inval&`);
replace form-factor `fermionType()` with inherited `getftype()`. Keep the
unified input object for coefficient access. The matrix still accepts four
`const psobs&` values, as the
SM matrix classes do. It no longer checks their input identity or flavor.
For ordinary SM, SMEFT, fixed and custom `psobs` objects alike, the caller
must supply values for the requested input point and species.

The SMEFT-only `validateSMEFTInputs()` and `requireFiniteSMEFTResult()` helpers
are removed. `EWPO_smeft.cc` implements the direct `deltaFA_smeft()` and
`deltaSW_smeft()` corrections; `EWPO_smeft.h` retains the SM precision templates.
Construction and rebinding no longer prevalidate numerical SM inputs. SM parameter reads follow
`inval::get()`, which throws `std::invalid_argument` for missing or nonfinite accessed values;
SMEFT template results have no additional general finiteness guard.

FA/SW also drop their explicit template `static_assert`s and `validatePoint()`
pointer checks; the selected SM class supplies the inherited interface.
Input synchronization, `setinput()` type checks, cloning and rejection of
temporary input objects remain. Raw FA and FV composed from it may return
nonpositive formula values. `matsmeft` also drops its explicit template
`static_assert` and base-input pointer check. Its `coeffR()` and `coeffSp()`
are inherited without additional validation; `coeffS()` and `resoffZ()` keep
the contact and applicable process checks without inspecting FA/SW.
Tree-level `coeffS()` does not check unused kinematics. The inherited NNLO2
`coeffS()` does not apply the flavor exclusions of its off-resonance sectors.
The complete `result()` still requires positive FA and retains its process
restrictions. Generic kinematic validation is left
to the cross-section interfaces; direct matrix callers supply valid kinematics,
as for SM matrices. `contactAmplitude()` now delegates directly to
the standalone matching helper, independent of scattering kinematics.
The amplitude interface now accepts distinct neutral-current species pairs
with at least one lepton, including light-quark annihilation into charged
leptons and supported neutrino channels. Same-generation charged-lepton–neutrino
pairs remain contact-only because t-channel W exchange is absent; identical
species and four-quark pairs also remain excluded. `mat_SMNNLO2` additionally
rejects neutrinos and bottom in its complete/off-resonance result. For a neutrino matrix leg, supply
ordinary FA/SW objects: residue evaluation skips that leg's undefined SW.
Standalone neutrino SW calls still throw. Both cross-section helpers now also
accept $q\bar q\to\ell^+\ell^-$ for $q=u,d,s,c,b$, with initial-color factor
1/3. Final-state neutrinos are also accepted, with the same spin sum and color
factor one (lepton beams) or 1/3 (quark beams). Neutrino beams and four-quark
channels remain rejected; the matrix wrapper also excludes same-generation
charged-lepton/neutrino pairs with missing W exchange. NNLO2 still excludes
bottom and neutrinos in its complete result. See the
[partonic amplitude workflow](USER_GUIDE.md#partonic-neutral-current-amplitudes).
Coefficient-selector, generation-index, Lambda and solver checks remain.
Wilson-value finiteness is the caller's responsibility. `DifferentialCrossSection` rejects
nonfinite results, including those from nonfinite amplitudes or square overflow.

`matsmeft` no longer adds an exact-real-Z-pole veto to any SM selection.
`matel` and `mat_SMNNLO` have finite expressions there; mixed
`mat_SMaas`/`mat_SMNNLO2` backgrounds still require an analytic limit. This
change delegates point selection to the caller and does not implement that
limit. Tree-level distinct-species amplitudes permit angular endpoints;
loop-box endpoints are the caller's responsibility, without a separate SMEFT
guard. The cross-section wrapper retains the forward Bhabha singularity guard.
`InputPoint<dr_SMLO>`
uses the analytic mass equation with zero Delta r and no longer requires
`MH`, `MT`, `MB` or `Delal`; higher-order mass solving is unchanged.

To switch input objects, call `setinput(point)` on every form factor and
the matrix. Matrix `setftype()` likewise requires matching form-factor
flavors; keeping them consistent is the caller's responsibility.
FA/SW/FV and matrices can also rebind through `psobs::setinput(const inval&)`
when the supplied object is a `SMEFTInput` or a derived class. The former restriction
to the already-bound input is removed for these objects; plain `inval`
objects are rejected. Their constructors and typed setters reject both const
and non-const temporary SMEFT inputs to prevent dangling references.
The separate `DifferentialCrossSection<Matrix>` copies a matrix element and
returns its full angular square through `result()`. Its kinematics are
independent: use its `setkinvar()` to change energy/angle. It still borrows
the input and external form factors through its matrix copy. Recreate it
when rebinding the original matrix. It also accepts ordinary SM matrices.

SM identical charged-lepton scattering now uses this same cross-section object:
it evaluates SS and PP in addition to VV, AV, VA and AA. The supplied-amplitude
function takes one six-element array in the order `VV, AV, VA, AA, SS, PP`.
Change existing `array<Cplx,4>` callers to `array<Cplx,6>` and append two zeros
when scalar/pseudoscalar amplitudes are absent:
`{{mVV,mAV,mVA,mAA,0.0,0.0}}`. Bhabha requires the actual SS and PP amplitudes.
The wrapper rejects $\cos\theta=1$ for Bhabha before evaluating the singular
t-channel kernels; the converter itself still accepts finite supplied amplitudes
at endpoints. Use `matel` or `mat_SMNNLO` for Bhabha; `mat_SMaas`, `mat_SMNNLO2`
and SMEFT matrices continue to reject identical species. See
[SM Bhabha scattering](USER_GUIDE.md#sm-bhabha-scattering).

See the [public example](../examples/smeft_example.cc) and
[precision selection example](../examples/smeft_precision_example.cc). The default
choices are NNLO+ pole inputs, `dr_SMNNLO` and `mat_SMNNLO`. Other
choices are explicit and affect only the selected SM ingredient.
Native and upstream v1.1.1 regressions explicitly retain `mat_SMaas` and
their existing fixtures; they do not redefine the new default.

## Exception reporting

Library errors now propagate as standard C++ exceptions without printing.
`inval::set()` throws `std::out_of_range` for invalid parameter indices.
`inval::get()` throws `std::invalid_argument` for an invalid index or a missing or nonfinite SM value;
the setter can still store such values during staged initialization.
Diagnosed unsupported SM and numerical cases throw `std::domain_error` or
`std::invalid_argument` instead of printing an error and returning zero or
`HUGE_VAL`. Existing SMEFT and cross-section exceptions remain.

This changes error handling for callers that previously relied on process
termination or numerical fallback values. Catch `std::exception` at the
application boundary and print `what()` once. The missing-input test now
checks the exception; it is no longer an expected process-failure test.

The change does not make every nonfinite calculation throw. Internal NaN
staging, silent mathematical functions, `realreg()` and the theoretical
uncertainties returned by `errest()` keep their existing meanings.

## Earlier input and header migration

External users should rebuild the library and their programs in a fresh
CMake build directory and install prefix. Installing over an older prefix
leaves obsolete headers behind. Use the canonical public header paths for
new code, or the extra include directories above for old flat SM includes.
Both use `GRIFFIN::griffin`, without forwarding headers or an additional
target. Include `<griffin/SMEFT.h>` for ordinary SMEFT use. The current label
type namespace change also requires rebuilding existing object files.

The input hierarchy and earlier FV/`matel` ownership repairs change class
layouts. Both `inval` and `psobs` now have virtual destruction. Rebuild
external programs with the updated library.
FV constructors take `Fermion`; copies have independent FA/SW objects.
After moving an FV object, reassign its source before evaluation or setters.
Custom FV subclasses must treat protected `fa`/`sw` as owning pointers;
custom FA/SW child types must override `clone()` to preserve their type on copy.

Both typed `matel` constructors remain available. Numeric-value construction
owns its four fixed form factors; object-based construction borrows them.
Copies duplicate owned objects or retain borrowed references; moves transfer
ownership. Reassign moved-from matrix elements before evaluation. Keep SM
inputs and borrowed form factors alive for as long as they are used.

## Header path mapping

Use `<griffin/SMEFT.h>` for the direct workflow. The former calculator header
is removed rather than forwarded. For individual headers:

| Previous include | Current include |
|---|---|
| Any former `SMEFTCalculator.h` path | `griffin/SMEFT.h` and the direct classes described above |
| `griffin/sm/ElectroweakSetup.h` and earlier `ElectroweakSetup.h` / `EWInputScheme.h` paths | Select `griffin/smeft/SMEFTval.h` or `griffin/smeft/SMEFTvalG.h`; wrapper and scheme enum are removed |
| Earlier `Observables.h` or calculator request-type includes | `griffin/smeft/EWPO_smeft.h` / `xsc_smeft.h` for direct templates; calculator request types are removed |
| `smeft/NativeInputPoint.h`, `griffin/smeft/NativeInputPoint.h`, `griffin/smeft/WMassSolution.h`, `griffin/smeft/InputPoint.h` | `griffin/smeft/SMEFTvalG.h` |
| Root SM headers such as `SMval.h`, `EWPOZ2.h`, `xscaas.h` | Same filename under `griffin/sm/` |
| `classes.h`, `Cplx.h` | Same filename under `griffin/core/` |
| `oneloop.h`, `li.h`, `linex.h` | Same filename under `griffin/numerics/` |
| `tools.h`, `griffin/sm/tools.h`, `xscmassless.h`, `griffin/core/FermionPairCrossSection.h` | `griffin/core/tools.h` |

## Typed labels

The canonical input, particle and current labels are `InputPar`, `Fermion`
and `Current`, ordinary int-backed enum types declared directly in `griffin`.
For example, use `FA_SMNNLO(Fermion::ELE, input)` and
`input.get(InputPar::MWc)`. Short names such as `ELE`, `MW` and `VEC` are
enumerators of those same enum types in `core/classes.h`; no extra header is
needed. Constructors require the enum types; integer overloads remain for
input access, setters and free functions. The enums still convert to `int`.
Label macros remain absent. `Generation` retains scoped-enum behavior. The `inval(int)` constructor still takes an allocation size.

`Fermion` uses `ELE`, `MUO`, `TAU` for charged leptons; `NUE`, `NUM`, `NUT`
for neutrinos; and `DQU`, `UQU`, `SQU`, `CQU`, `BQU` for quarks.
Qualified forms such as `Fermion::ELE` retain the original v1.2 particle codes.

`InputPar` uses the short v1.2 symbols, with every numeric index preserved.
Fermion masses use `ME`, `MM`, `ML` (tau), `MD`, `MS`, `MB`, `MU`, `MC` and `MT`;
the Higgs mass is `MH`. Couplings use `al`, `als`, `Delal`, `Delalhad` and `Gmu`.

Choose mass keys by convention, not by header order:

| Value | Pole key | Running-width key |
|---|---|---|
| W mass | `MWc` (0) | `MW` (20) |
| Z mass | `MZc` (1) | `MZ` (21) |
| W width | `GWc` (17) | `GamW` (22) |
| Z width | `GZc` (18) | `GamZ` (23) |

These are `InputPar::` members. Fill the running-width keys in `SMval` or
`SMEFTval`; they derive the pole values. Both mass and width are divided by
`sqrt(1 + (Gamma_run/M_run)^2)` for each boson. Missing or partial running
pairs leave the corresponding pole pair undefined in `SMEFTval`; it does not
fall back to copied pole slots. Use plain `SMEFTInput` for pole-only values,
and do not put pole values in running-width slots. SM formulas read the pole
keys explicitly.
`SMvalGmu` derives the SM W mass and width from its Gmu inputs;
`SMEFTvalGmu` derives them with the finite SMEFT matching term.
The former mass-macro header-order restriction is removed.

## API name changes

| Previous API | Replacement |
|---|---|
| `griffin::smeft::Input` | `griffin::SMEFTInput` |
| `griffin::smeft::WMassSolution` | `griffin::SMEFTvalGmu` |
| `griffin::smeft::ResolvedInput` | `griffin::SMEFTInput` |
| Other `griffin::smeft::` names | Same name directly in `griffin::` |
| `result.reference()` / `result.smResult()` | Independently evaluate a zero-coefficient input |
| `calculation.referenceInput()` / `calculation.smInputValues()` | Keep the independently resolved zero-coefficient input |
| `calculation.referenceAmplitudes(point)` / `calculation.smAmplitudes(point)` | Evaluate the matrix built from zero-coefficient inputs |
| `smeft::coeffS4fD6Tree(...)` | `fourFermionContactAmplitude(...)` |
| Cross-section builder classes and `squaredPrediction()` | `griffin::differentialCrossSectionFromAmplitudes(...)` |

For the standalone amplitude conversion's arguments and units, see [the user guide](USER_GUIDE.md#converting-supplied-amplitudes).

## Coefficient inputs

Cll/Cee aliases identify canonical operator strengths. Setters overwrite;
sum independently populated raw aliases first, then assign each unique
coefficient once. See the [normalization and import rules](SMEFT_IMPLEMENTATION.md#contact-aliases-and-canonical-strengths).

## Examples

`GRIFFIN_BUILD_EXAMPLES=ON` builds `smeft_example`, `smeft_precision_example`,
`smeft_form_factors`, `smeft_matrix_elements`, `smeft_contact_channels`, and
`testmatel2`. The contact-channel example also prints full reduced amplitudes
for quark/neutrino beams, and partonic Drell–Yan cross sections for the
quark-to-charged-lepton channels.
The matrix-element comparison prints all four complex V/A channels at LO,
NLO, NNLO (default), `SMaas` and `NNLO2`; with testing enabled it is registered
as `test_smeft_matrix_elements`.
The five older SM examples moved to `examples/legacy/` and require
`GRIFFIN_BUILD_LEGACY_EXAMPLES=ON`. Scattering equivalence is now a test,
independent of example options. Follow the [current build/test instructions](../README.md#testing).
