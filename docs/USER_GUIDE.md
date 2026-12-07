<!--
File: USER_GUIDE.md
Purpose: Explain inputs, supported observables and usage of the merged GRIFFIN calculation.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-12-05
-->

# User guide: finite SMEFT calculation

SMEFT predictions use the same object workflow as SM predictions: construct
inputs and form factors, pass them to a matrix element, then call `result()`.
`FA_smeft<SMFA>`, `SW_smeft<SMSW>`, `FV_smeft<SMFV>` and `matsmeft<SMMatrix>` select their SM
implementations explicitly. `DifferentialCrossSection<Matrix>` supplies the
full angular square for either an SM or SMEFT matrix.

The default selection uses NNLO+ SM form factors, `mat_SMNNLO`, direct
dimension-six shifts and Jackson's finite mass prescription. **Finite** means
evaluation at the requested coefficients; generated nonlinear terms are
retained without claiming every higher-power SMEFT contribution. The public
inputs and calculation classes mirror the existing SM workflow. See
[known issues](KNOWN_ISSUES.md) for scattering scope and the
[migration guide](MIGRATION.md#replacing-smeftcalculator) for older calculator code.
Select `matsmeft<mat_SMaas>` explicitly for the additional mixed EW–QCD
scattering terms.

## Inputs and mass treatment

Choose the input class just as for `SMval` and `SMvalGmu`. `SMEFTval` and
`SMEFTvalGmu` share the `SMEFTInput` base, which directly inherits GRIFFIN's
`inval`.
Set ordinary parameters through `set(InputPar, value)` and Wilson coefficients
through `set`/`get` overloads on that same object. The scoped identifier
selects the coefficient rank: `SMEFTPar` takes no flavor indices, `Wilson2`
takes two, and `Wilson4` takes four. Each index is a `Generation` value.
Real dimensionless coefficients default to zero; Lambda in GeV must be
supplied explicitly.

```cpp
using namespace griffin;
SMEFTInput input;
input.setLambdaGeV(1000.0);
const auto one = Generation::first, two = Generation::second;
input.set(SMEFTPar::CphiWB, 0.01);
input.set(Wilson2::Cphil3, one, one, 0.02);
input.set(Wilson4::Cll, one, two, two, one, 0.03);
double cphiWB = input.get(SMEFTPar::CphiWB);
double cphil3 = input.get(Wilson2::Cphil3, one, one);
double cll = input.get(Wilson4::Cll, one, two, two, one);
```

The same overloads are inherited by `SMEFTval` and `SMEFTvalGmu`. Each `set`
still invokes `compute()`; flavor canonicalization and overwrite semantics
are unchanged. All Wilson ranks store values as supplied without checking
finiteness. Signed coefficients are allowed; numerical validity is the
caller's responsibility. Automatic recomputation can still fail its solver
checks. See the [API migration](MIGRATION.md#wilson-coefficient-setget-api)
for replacements of the removed per-coefficient methods.

For a supplied W mass, use `SMEFTval` from `<griffin/smeft/SMEFTval.h>`. Fill
running-width `MW`, `GamW`, `MZ` and `GamZ`, exactly as with `SMval`. Each
setter recomputes the corresponding fixed-width complex-pole masses and widths
in `MWc`, `GamWc`, `MZc` and `GamZc`. Wilson coefficients do not change the
supplied W mass. Missing or partial running pairs leave their pole pair
undefined. For already-converted pole inputs, use plain `SMEFTInput` and set
the `...c` keys directly; the base performs no conversion.

For Gmu inputs, use `SMEFTvalGmu`, the SMEFT counterpart of `SMvalGmu`, from
`<griffin/smeft/SMEFTvalG.h>`. Its `compute()` hook **solves the W mass
iteratively at the current finite coefficients**, with SM Delta r reevaluated
at each iterate, and updates the W widths and running-width mass. It converts
supplied running-width Z parameters to pole values; pole Z inputs are also
accepted when running-width inputs are absent. Fill inputs in any order:
solving waits until all required parameters and Lambda are present. Every SM,
Wilson or Lambda setter triggers recomputation. Incomplete inputs or a failed
solve invalidate the derived W values.

`SMEFTvalGmu` uses `dr_SMNNLO`. To select another evaluator, construct
`InputPoint<dr_SMLO>` or `InputPoint<dr_SMNLO>` from a unified input. The
`InputPoint` template is declared in the same `SMEFTvalG.h` header.
`InputPoint<>` uses `dr_SMNNLO`. Both `SMEFTvalGmu` and `InputPoint` always
perform the Gmu calculation; their constructors accept no scheme or solver
options. The input class selects the scheme; `EWInputScheme` and
`ewInputSchemeName()` are removed. There is no setup wrapper or scheme
query on `inval`. All these input classes and
`Generation` labels are directly in `griffin`; `smeft/` remains only the
header/source directory.

No zero-coefficient reference is required for a total-only calculation. To
compute a difference, resolve another point with zero coefficients and the
same precision selections. [The class comparison](ARCHITECTURE.md#sm-ingredients-and-finite-prescription)
explains `mat_SMaas` and its relation to `mat_SMNNLO` and `mat_SMNNLO2`.

Replacing Lambda by `k*Lambda` and coefficients by `k*k*C` leaves predictions
unchanged. Contact labels share canonical strengths as explained
[below](#contact-inputs).

## Selecting SM form factors

Construct the input and use it directly, just as with the SM form-factor
classes. Given a filled `SMEFTInput parameters`:

```cpp
using namespace griffin;
SMEFTvalGmu inputs(parameters);
FA_smeft<> fa(Fermion::ELE, inputs);
SW_smeft<> sw(Fermion::ELE, inputs);
FV_smeft<> fv(Fermion::ELE, inputs);
Cplx faValue = fa.result();
Cplx swValue = sw.result();
Cplx fvValue = fv.result();
```

These objects evaluate the requested coefficients. For an SM comparison,
copy `parameters`, clear its Wilson coefficients and construct another
Gmu input and form factors with the same SM selections. Keep each input
alive while its form factors are used. Updating `inputs` changes subsequent
evaluations; updating the independent `parameters` copy does not.

The supported form-factor selections are:

| SM contribution | FA template argument | SW template argument | FV template argument |
|---|---|---|---|
| LO | `FA_SMLO` | `SW_SMLO` | `FV_SMLO` |
| NLO | `FA_SMNLO` | `SW_SMNLO` | `FV_SMNLO` |
| NNLO (default; includes selected higher-loop terms) | `FA_SMNNLO` | `SW_SMNNLO` | `FV_SMNNLO` |

`FV_smeft<SMFV>` inherits the selected SM FV class and owns matching SMEFT
FA/SW helpers. For example, `FV_smeft<FV_SMNLO>` uses `FA_smeft<FA_SMNLO>`
and `SW_smeft<SW_SMNLO>` internally. Its copies have independent helpers
that borrow the same input. The inherited `errest()` remains an SM estimate;
it does not estimate omitted SMEFT corrections.

The existing width utilities in `griffin/core/tools.h` accept these objects:

```cpp
double neutrinoWidth = partzwidth(fa, fv, Fermion::NUE, inputs);
double totalWidth = zwidth(fa, fv, inputs);
```

These utilities change the objects' fermion type and input. For neutrinos,
FV returns the shifted FA directly, without evaluating the undefined SW.

**There is no separate strict NNLO versus NNLO+ selector.** The classes named
`SMNNLO` already include selected higher-loop SM terms. Changing these template
arguments changes the SM contribution; the direct SMEFT vertex shifts remain
tree-level dimension-six terms. In Gmu, the Delta-r class selected for
`InputPoint` independently controls MW; changing only FA/SW/FV does not change
that already-resolved mass.

[`examples/smeft_form_factors.cc`](../examples/smeft_form_factors.cc) demonstrates
FA, SW and FV at LO, NLO and NNLO, using `SMEFTval` to convert the supplied
running-width masses and keep them fixed while comparing form-factor classes. With examples enabled,
build target `smeft_form_factors` and run
`./build/release/examples/smeft_form_factors`.

[`examples/smeft_matrix_elements.cc`](../examples/smeft_matrix_elements.cc)
compares the real and imaginary parts of VV, AV, VA and AA amplitudes with
matched LO, NLO, NNLO (default), `SMaas` and `NNLO2` selections. It uses
$\sqrt{s}=120$ GeV, $\cos\theta=0.2$ and positive charged-fermion loop masses.
With examples enabled, build target `smeft_matrix_elements` and run
`./build/release/examples/smeft_matrix_elements`. With testing enabled,
CTest registers the comparison as `test_smeft_matrix_elements`.

## Exact prescription

The equations below specify the default template choices. Other template
choices replace the indicated SM form factors, matrix class or Delta-r
evaluator; the direct matching, finite mass equation and full-square rule
stay the same.

Let $M$ be the pole W mass and $M_Z$ the supplied pole Z mass. Define

$$
k=\frac{\pi\alpha}{\sqrt{2}G_\mu M_Z^2},\qquad
c_0^2=\frac12+\sqrt{\frac14-k},\qquad s_0^2=1-c_0^2,
$$

$$
\Delta_\mu=C_{\phi l,11}^{(3)}+C_{\phi l,22}^{(3)}
-\frac12C_{ll}^{1221},
$$

$C_{ll}^{1221}$ is the canonical total strength; $2112$ is its alias,
not another contribution to sum.

$$
\delta x_6=-\frac{k}{2\sqrt{1/4-k}}
\frac{1}{\sqrt{2}G_\mu\Lambda^2}
\left[2\frac{c_0}{s_0}C_{\phi WB}
+\frac{c_0^2}{2s_0^2}C_{\phi D}+\Delta_\mu\right].
$$

Here $\delta x_6$ is the dimension-six input-matching term in the mass
equation, not a linearized prediction for $M_W(C)-M_W(0)$. The finite Gmu
equation is iterated as

$$
M_{n+1}^2=M_Z^2\left[\frac12+
\sqrt{\frac14-k\bigl(1+\operatorname{Re}\Delta r_{\rm SM}(M_n)\bigr)}
+\delta x_6\right].
$$

The additive shift is **outside** the square root. The internal seed is the
analytic SM tree-level squared mass,

$$
M_0^2=M_Z^2\left[\frac12+\sqrt{\frac14-k}\right]=M_Z^2c_0^2.
$$

It is computed from $M_Z$, $\alpha$ and $G_\mu$; no starting MW value is
required from the caller. For `InputPoint<dr_SMLO>`, Delta-r is zero and the
finite equation is evaluated directly as $M_W^2=M_Z^2(c_0^2+\delta x_6)$.
This path needs no `MH`, `MT`, `MB` or `Delal`; `als` is still required by
the W-width formula. At NLO and NNLO the selected SM Delta-r class is evaluated
at each iterate. The internal stopping criterion remains
$|M_{n+1}^2-M_n^2|\leq10^{-4}\,{\rm GeV}^2$, with a limit of 1000 iterations.
For those iterative selections the returned mass is the last evaluated
iterate $M_n$, not the next candidate.
A different seed can change that accepted iterate within the solver's numerical
accuracy. Comparisons with the earlier fixed-80-GeV/Jackson iteration should
therefore use solver accuracy rather than require bitwise-identical Gmu results.
The seed and convergence controls are internal, with no iteration/residual
accessors. Invalid domains and failed solves are rejected. Read the resulting
masses and widths through `get(InputPar::...)`.
The Gmu solve also updates the W width and running mass/width with Jackson's
formula. `SMEFTval` keeps supplied alpha-scheme running-width masses and
widths and converts them to pole values. Plain `SMEFTInput` keeps supplied
pole masses and widths without conversion.

At resolved $M$, denote the direct vertex shifts by
$\delta a_f(C,M)$ and $\delta v_f(C,M)$:

$$
F_A^f=F_{A,\rm SM}^{f,\mathrm{NNLO+}}(M)+2a_{f,0}(M)\delta a_f(C,M),
$$

$$
s_{\rm eff}^{2,f}=s_{{\rm eff},\rm SM}^{2,f,\mathrm{NNLO+}}(M)
-\frac{\delta v_f/a_{f,0}-v_{f,0}\delta a_f/a_{f,0}^2}{4|Q_f|}.
$$

The displayed FA/SW matching terms are linear **at fixed $M$**: FA has no explicit
$(\delta a_f)^2$, and SW uses the displayed first-order ratio shift rather
than an exact ratio of shifted couplings. In Gmu, $M=M(C)$ is solved at the
requested coefficients; neither SM functions nor direct shifts are expanded
in $M(C)-M(0)$. No separate linear mass derivative is added.

`directZAxialShift` and `directZVectorShift` evaluate direct
shifts at the mass resolved by `InputPoint` or `SMEFTvalGmu`.

`FV_smeft<>` constructs FV from the shifted FA/SW and retains GRIFFIN's
SM imaginary-ratio term at the same resolved input, following the existing
`FV_SMNNLO` construction for charged fermions:

$$
F_V^f=F_A^f\left[(1-4|Q_f|\operatorname{Re}s_{\rm eff}^{2,f})^2+I_f^2\right],
\qquad
I_f=\frac{a_{f,0}\operatorname{Im}v_{f,1}
-v_{f,0}\operatorname{Im}a_{f,1}}{a_{f,0}^2}.
$$

$I_f$ is evaluated at the resolved mass. Retaining it preserves the
`FV_SMNNLO` construction when all Wilson coefficients vanish. Constructing
an ordinary `FV_SMNNLO` from a `SMEFTInput` alone does not insert the SMEFT
FA/SW shifts; use `FV_smeft<>` for that composition. The LO and NLO choices
omit the imaginary-ratio-squared term, as their SM bases do. For neutrinos,
the implemented left-handed interactions give $F_V^\nu=F_A^\nu$, so
$\Gamma_\nu=M_Z\operatorname{Re}F_A^\nu/(6\pi)$ in the pole-width scheme.

For each vector/axial channel,

$$
\mathcal A(C)=\mathcal A_{\tt mat\_SMNNLO}
\bigl(F_A(C),s_{\rm eff}^2(C);M(C)\bigr)+\mathcal A_{4f}(C).
$$

With $s_Z=M_Z^2-iM_Z\Gamma_Z$ and channel/angle labels suppressed,

$$
\mathcal A(C;s)=
\frac{R_{\tt NNLO}\bigl(F_A(C),s_{\rm eff}^2(C);M(C)\bigr)}{s-s_Z}
+B_{\tt base}\bigl(s;M(C)\bigr)
+\mathcal A_{4f}(C).
$$

$R_{\tt NNLO}$ is `mat_SMNNLO::coeffR()` and $B_{\tt base}$ is
`mat_SMNNLO::resoffZ()`. For an explicit `matsmeft<mat_SMaas>` selection,
replace $R_{\tt NNLO}$ with the **complete** `mat_SMaas::coeffR()` residue
and add `mat_SMaas::resoffZaas()` to the background. Do not add the two
residues together. That extension supplies selected
$\alpha\alpha_s$ imaginary-residue and energy-dependent photon/Z
self-energy/mixing contributions. FA/SW already contain mixed EW–QCD terms.

Both full and zero-coefficient results use this assembly at their own
resolved inputs. **The SM calculation repeats the Gmu solve with all
coefficients zero**; it does not reuse the shifted W mass. In the alpha
scheme both use the supplied MW. At zero input $\alpha_s$, the additional
mixed EW–QCD scattering terms vanish.

The massless angular square includes SM–SMEFT interference, contact squares
and vertex/contact products. The finite mass solve and pole/FV construction
also generate nonlinear dependence. These terms are not a complete
higher-power SMEFT expansion.

### Reading the result

For public form-factor and matrix objects, `result()` returns the requested
finite prediction directly. `DifferentialCrossSection::result()` returns
$d\sigma/d\cos\theta$ in the chosen units. These objects do not evaluate an
SM baseline implicitly.

For a finite correction, evaluate an independent zero-coefficient input
with the same SM choices, then subtract:

$$
\Delta O = O(C)-O(0).
$$

$O(C)$ means evaluation at the requested coefficients, not first order in
$C$. The difference includes retained nonlinear dependence; it is neither
a derivative nor an interference-only quantity. The
[SM comparison example](#comparing-with-zero-coefficients) shows how to keep
both input objects and their borrowed form factors alive.

## Contact inputs

For $e^+e^-\to\mu^+\mu^-$, the canonical-strength convention gives

$$
g_{LL}=C_{ll}^{1122}+C_{ll}^{1221},\quad
g_{RR}=C_{ee}^{1122},\quad
g_{LR}=C_{le}^{1122},\quad g_{RL}=C_{le}^{2211}.
$$

Cll identifies $1122/2211$ as one value and $1221/2112$ as another.
Cee identifies $1122,2211,1221,2112$ as a single value. Each value is the
canonical total strength of a unique operator. **Setters overwrite; they
do not sum.** Write each canonical value once. `Ceq` is an alias of reordered
`Cqe`. The complete [alias rules and raw-input conversion](SMEFT_IMPLEMENTATION.md#contact-aliases-and-canonical-strengths)
include the procedure for importing older Jackson benchmarks.

Contact matching also accepts muon/tau initial pairs, distinct neutrino pairs,
charged-lepton–neutrino pairs, and lepton–quark pairs in either direction.
For example, the standalone $\nu_\mu\bar\nu_\mu\to c\bar c$ contact needs
only Wilson coefficients and Lambda:

```cpp
SMEFTInput coefficients;
coefficients.setLambdaGeV(1000.0);
const auto two = Generation::second;
coefficients.set(Wilson4::Clq3, two, two, two, two, 0.2);
const Cplx vv = fourFermionContactAmplitude(
    Fermion::NUM, Fermion::CQU, Current::VEC, Current::VEC, coefficients);
// vv = +0.2 / (4 * 1000^2) GeV^-2; MUO -> CQU has the opposite sign.
```

The [matching table](SMEFT_IMPLEMENTATION.md#local-four-fermion-matching)
gives all chiral coefficients and reverse-current conventions. The
[contact-channel example](../examples/smeft_contact_channels.cc) prints
muon/tau, neutrino and reversed quark-beam contacts, followed by complete
neutral-current amplitudes with quark/neutrino beams. It also distinguishes
the same-generation charged-lepton–neutrino contact, whose complete amplitude
is excluded because t-channel W exchange is absent.

## Partonic neutral-current amplitudes

`matsmeft` accepts $f_i\bar f_i\to f_j\bar f_j$ for distinct species with
at least one lepton: charged leptons, neutrinos and $u,d,s,c,b$. Exclude a
charged lepton paired with its same-generation neutrino in either direction.
With these restrictions, `matel` (`mat_SMNLO`), `mat_SMNNLO` and `mat_SMaas`
cover 84 ordered species pairs. `mat_SMNNLO2` additionally excludes neutrinos
and bottom on either side, but accepts $u,d,s,c$ annihilation into charged
leptons. All selections retain their existing accuracy and kinematic limits.

For example, construct a partonic $u\bar u\to\mu^+\mu^-$ amplitude from a
fully initialized `SMEFTInput point`:

```cpp
const Fermion initial = UQU, final = MUO;
const FA_smeft<> fai(initial,point), faf(final,point);
const SW_smeft<> swi(initial,point), swf(final,point);
matsmeft<> matrix(initial,final,VEC,VEC,fai,faf,swi,swf,
                  120.0*120.0,0.2,point);
Cplx vv = matrix.result(); // reduced amplitude in GeV^-2
matrix.setform(AXV,VEC);
Cplx av = matrix.result();
```

Keep the input and four form-factor objects alive while using the matrix.
To evaluate $\nu_\mu\bar\nu_\mu\to u\bar u$, use `initial = NUM` and
`final = UQU` in the same construction. A neutrino leg has equal vector/axial
couplings, so the matrix does not evaluate that leg's SW object. Calling
standalone neutrino `SW_smeft::result()` remains undefined and throws.
The [complete example](../examples/smeft_contact_channels.cc) supplies inputs
and prints all four V/A channels for these processes.

These are reduced amplitudes, before spin/color averaging or PDF convolution.
For the $u\bar u\to\mu^+\mu^-$ matrix above, obtain the unpolarized
partonic Drell–Yan cross section directly:

```cpp
const double toPicobarns = 0.38937966e9;
DifferentialCrossSection<decltype(matrix)> dy(matrix,toPicobarns);
double dsigmaDcosThetaPb = dy.result();
```

The wrapper evaluates all four V/A channels regardless of the matrix’s current
selection, averages over initial spins and colors, and sums over final spins.
For quark beams it applies the color factor 1/3. The angle is measured from the
incoming quark to the outgoing negative charged lepton. The same workflow
accepts $d,s,c,b$ beams; selecting `mat_SMNNLO2` still excludes bottom.

Both cross-section helpers also retain charged-lepton annihilation into
different charged leptons or $u,d,s,c,b$, with color factors 1 and 3. Final-state
neutrino pairs are also supported, with color factor 1 for charged-lepton beams
and 1/3 for quark beams; no extra final-spin factor is needed. The matrix
wrapper excludes same-generation charged-lepton–neutrino pairs because its SM
kernels lack t-channel W exchange. They also support
[SM Bhabha scattering](#sm-bhabha-scattering) through the six-amplitude
conversion. Neutrino beams and four-quark processes remain rejected; SMEFT
identical-species matrices remain unsupported.
The neutrino example above therefore remains amplitude-only. These are
partonic rates; PDF convolution is still needed for a hadronic prediction.

## Using the merged API

See [`examples/smeft_example.cc`](../examples/smeft_example.cc) for a complete
program using public objects, and
[`examples/smeft_precision_example.cc`](../examples/smeft_precision_example.cc)
for explicit precision choices in both electroweak schemes. A unified Gmu
input can be built from already filled ordinary SM inputs, including `Gmu`,
as follows:

```cpp
#include <griffin/SMEFT.h>

using namespace griffin;
// sm is a filled SMval, including Gmu; see the precision example.
SMEFTInput parameters(sm);
parameters.setLambdaGeV(1000.0);
parameters.set(SMEFTPar::CphiWB, 0.01); // dimensionless; C/Lambda^2 = .01 TeV^-2

SMEFTvalGmu inputs(parameters); // includes finite SMEFT Gmu mass solution
FA_smeft<FA_SMNNLO> fai(Fermion::ELE, inputs), faf(Fermion::MUO, inputs);
SW_smeft<SW_SMNNLO> swi(Fermion::ELE, inputs), swf(Fermion::MUO, inputs);
matsmeft<> matrix(Fermion::ELE, Fermion::MUO,
    Current::VEC, Current::VEC, fai, faf, swi, swf,
    90.0*90.0, 0.5, inputs);
const double toPicobarns = 0.38937966e9;
DifferentialCrossSection<decltype(matrix)> crossSection(matrix, toPicobarns);
Cplx vv = matrix.result();
double sigmaPb = crossSection.result();
crossSection.setkinvar(95.0*95.0, 0.5);
double sigma95Pb = crossSection.result();
```

The matrix takes $s$ in GeV$^2$ and $\cos\theta$. The cross-section object's
unit factor defaults to one, giving GeV$^{-2}$; `0.38937966e9` converts to pb.
Use `matrix.setform()` for a different V/A channel or `setkinvar()` for an
energy/angle scan. The cross section copies the matrix and evaluates its four
currents without changing the original. Its kinematics are independent:
changing `matrix.setkinvar()` later does not update an existing cross section;
use `crossSection.setkinvar()` as above.

FA/SW borrow the unified `inputs`; the matrix and its cross-section copy
borrow that input and the form factors. Keep them alive in that order.
For a scan of input parameters, update the same object directly:

```cpp
inputs.set(SMEFTPar::CphiWB, 0.02); // recomputes the Gmu mass and widths
inputs.set(InputPar::MT, 173.0); // uses the same inval setter as SM inputs
double updatedSigmaPb = crossSection.result();
```

The original `parameters` object is independent of `inputs`. To switch to a
different input object, use `setinput(newPoint)` on every form factor and the
matrix, then recreate its cross-section object. Changing a fermion also
requires matching FA/SW flavors. Keeping form-factor inputs and flavors
consistent is the caller's responsibility, as with SM matrices; no runtime
binding check is performed. The inherited `getinput()` and `getftype()`
accessors let you inspect ordinary SM and SMEFT form factors. Fixed or custom
`psobs` values are also accepted; supply the correct shifted values for the
requested point and species. Use `setinput(const SMEFTInput&)` to rebind.
FA/SW/FV and matrices also support rebinding through
`psobs::setinput(const inval&)`: the supplied object must be a `SMEFTInput`
or a derived input, so its SM parameters and Wilson coefficients change
together. A plain `inval` is rejected. Their constructors and typed
setters reject temporary SMEFT inputs, including const temporaries, because
the borrowed input must outlive the observable.

For the alpha scheme, use `SMEFTval`, and pass it directly to the same form
factors and matrix element. No setup object or enum is required. A plain
`SMEFTInput` initialized from a filled `SMval` still works as a snapshot, but
subsequent changes to its running-width keys do not recompute the pole slots.

`MZ`/`GamZ` are running-width inputs that `SMval`, `SMEFTval`, `SMvalGmu` and
`SMEFTvalGmu` convert to `MZc`/`GamZc`. For either boson the conversion is
`M_pole = M_run / sqrt(1 + (Gamma_run/M_run)^2)`, with the same divisor for
the width. `SMEFTvalGmu` instead derives the W pole mass and width, then
multiplies both by `sqrt(1 + (Gamma_pole/M_pole)^2)` to obtain the W
running-width pair. Do not feed pole values into running-width keys: that
would convert them a second time.
The equations and exact-$s=M_Z^2$ numerical limit use the **pole mass**,
not the unconverted 91.1876 GeV input. Read the W pole mass with
`get(InputPar::MWc)`; the Gmu solver also supplies its running-width counterpart
at `get(InputPar::MW)`.

Build and run from the repository root:

```bash
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DGRIFFIN_BUILD_EXAMPLES=ON
cmake --build build/release -j 4
ctest --test-dir build/release --output-on-failure
./build/release/examples/smeft_example
./build/release/examples/smeft_precision_example
./build/release/examples/smeft_matrix_elements
```

Tests use bundled fixtures and Python 3's standard library, without network
access. Add `-DGRIFFIN_BUILD_LEGACY_EXAMPLES=ON` for the older SM demos under
`build/release/examples/legacy/`.

### Comparing with zero coefficients

The input and observable classes evaluate one parameter point. To compare
with the SM, use an independent zero-coefficient input and the same selected
SM classes. Given filled unified `SMEFTInput parameters`:

```cpp
using namespace griffin;
SMEFTInput zeroParameters(parameters);
zeroParameters.clearWilsonCoefficients();
InputPoint<dr_SMNNLO> fullInput(parameters), zeroInput(zeroParameters);
FA_smeft<FA_SMNNLO> fullFA(Fermion::ELE, fullInput);
FA_smeft<FA_SMNNLO> zeroFA(Fermion::ELE, zeroInput);
Cplx total = fullFA.result();
Cplx smValue = zeroFA.result();
Cplx correction = total - smValue;
```

Each `InputPoint` solves its own Gmu mass. For directly supplied pole masses,
use plain `SMEFTInput` for both points. For cross sections, build the
four FA/SW objects, matrix and `DifferentialCrossSection` separately for each
input, with matching species, kinematics, units and SM template arguments.
Subtract the resulting cross sections.

The former `SMEFTCalculator`, `FinitePrediction` and request-enum interfaces
are removed. Their replacement is this direct object composition; there is
no new calculator wrapper. See the
[migration mapping](MIGRATION.md#replacing-smeftcalculator).

### Converting supplied amplitudes

For lower-level work, `<griffin/core/tools.h>` converts six amplitudes at the
same point into $d\sigma/d\cos\theta$. The order is `VV, AV, VA, AA, SS, PP`;
set the last two entries to zero when scalar/pseudoscalar amplitudes are absent:

```cpp
#include <griffin/core/tools.h>

// V/A amplitudes at the same energy/angle; SS and PP vanish for this channel.
const std::array<griffin::Cplx,6> amplitudes = {{mVV, mAV, mVA, mAA, 0.0, 0.0}};
double sigmaPb = griffin::differentialCrossSectionFromAmplitudes(
    amplitudes, griffin::Fermion::ELE, griffin::Fermion::MUO,
    90.0*90.0, 0.5, 0.38937966e9);
```

It applies the full angular square, color factor and unit conversion; it
does not compute amplitudes or add corrections. It accepts charged-lepton
beams into different charged leptons, neutrinos or $u,d,s,c,b$, and
quark–antiquark beams into charged leptons or neutrinos, with massless external
kinematics. Color factors are 1 for lepton-to-lepton, 3 for lepton-to-quark
and 1/3 for quark-to-lepton. It also accepts identical charged leptons,
including Bhabha as described below. Neutrino beams and four-quark channels
are rejected. Unlike the matrix wrapper, the converter accepts complete
supplied amplitudes for a same-generation charged-lepton–neutrino process.
Require finite inputs, $s>0$, $-1\leq\cos\theta\leq1$ and a positive unit factor.
Tree-level SMEFT matrices permit endpoints for supported distinct species;
SMEFT selections with loop boxes require an analytic endpoint treatment, so
callers must choose suitable angles. The SMEFT matrix adds no endpoint check.
Ordinary code can use the separate `DifferentialCrossSection` object with either an SM or SMEFT matrix.

### SM Bhabha scattering

For $e^-e^+\to e^-e^+$, use `matel` or `mat_SMNNLO` and the same cross-section
object. It evaluates `SCA,SCA` and `PSC,PSC` in addition to the four V/A
channels:

```cpp
#include <griffin/core/tools.h>
#include <griffin/sm/EWPOZ2.h>
#include <griffin/sm/xscnnlo.h>

using namespace griffin;

// input is a filled SMval; keep it and the form factors alive.
FA_SMNNLO fa(ELE,input);
SW_SMNNLO sw(ELE,input);
mat_SMNNLO matrix(ELE,ELE,VEC,VEC,fa,fa,sw,sw,120.0*120.0,0.5,input);
DifferentialCrossSection<mat_SMNNLO> bhabha(matrix,0.38937966e9);
double dsigmaDcosThetaPb = bhabha.result();
```

For massless external electrons and unpolarized beams, let $c=\cos\theta$,
where $\theta$ runs from the incoming to the outgoing electron. The full square is

$$
\frac{d\sigma}{dc}=\frac{s}{32\pi}\left[
(1+c^2)(|M_{VV}|^2+|M_{AV}|^2+|M_{VA}|^2+|M_{AA}|^2)
+4c\,\operatorname{Re}(M_{VV}M_{AA}^*+M_{VA}M_{AV}^*)
+|M_{SS}|^2+|M_{PP}|^2\right].
$$

The scalar/pseudoscalar terms have no mutual or V/A interference in this
massless, unpolarized spin sum. The coefficients already contain the
rearranged t-channel contributions, including those in the V/A channels;
do not add a separate t-channel square. The color factor is one, with no
extra $1/2$ because the outgoing electron and positron are distinguishable.

When supplying coefficients directly, fill all six entries:

```cpp
using namespace std;

const array<Cplx,6> amplitudes = {{mVV,mAV,mVA,mAA,mSS,mPP}};
double sigmaPb = differentialCrossSectionFromAmplitudes(
    amplitudes,ELE,ELE,120.0*120.0,0.5,0.38937966e9);
```

The wrapper evaluates four currents for distinct species and fills SS and PP
with zero; for identical charged leptons it evaluates all six. It rejects the
forward Bhabha point $c=1$
before calling the singular t-channel kernels. The low-level converter can
still square finite supplied coefficients at endpoints; this does not remove
the physical forward divergence. `mat_SMaas`, `mat_SMNNLO2` and SMEFT matrices
retain their identical-species restrictions.

The runnable [Bhabha test](../tests/test_bhabha_cross_section.cc) compares with
the analytic QED result and direct photon/Z spin sums, and prints a
differential-cross-section table in pb:

```sh
cmake --build build --target test_bhabha_cross_section
./build/tests/test_bhabha_cross_section
```

The [legacy Bhabha example](../examples/legacy/testbhabha.cc) also uses this
cross-section wrapper with `mat_SMNNLO`.

## SM accuracy and public class names

The public template parameters select independent SM ingredients:

| Object | SM choices |
|---|---|
| `InputPoint<SMDeltaR>` | `dr_SMLO`, `dr_SMNLO`, `dr_SMNNLO` (default) |
| `FA_smeft<SMFA>` | `FA_SMLO`, `FA_SMNLO`, `FA_SMNNLO` (default) |
| `SW_smeft<SMSW>` | `SW_SMLO`, `SW_SMNLO`, `SW_SMNNLO` (default) |
| `FV_smeft<SMFV>` | `FV_SMLO`, `FV_SMNLO`, `FV_SMNNLO` (default), with matching FA/SW |
| `matsmeft<SMMatrix>` | `matel`, `mat_SMNNLO` (default), `mat_SMaas`, `mat_SMNNLO2` with restrictions below |

`mat_SMNLO` is an alias of `matel`. With NLO FA/SW it supplies NLO pole inputs
and a tree-level regular background. `mat_SMNNLO` adds the NNLO pole
construction and NLO background; `mat_SMaas` adds selected mixed EW–QCD terms.
The `SMNNLO` FA/SW and Delta-r names contain selected higher-loop terms, hence
NNLO+. These names do not describe a uniform complete order for every
amplitude component. The precision example prints the selected combinations
using the direct input/form-factor/matrix interfaces. Regression tests use
these same public classes and compare with frozen numerical references;
the native and upstream v1.1.1 runners explicitly select `mat_SMaas` to keep
their established reference content unchanged.
Ordinary SM calculations can use their existing SM classes and the same
`DifferentialCrossSection` class without constructing any SMEFT object.

The default `mat_SMNNLO` prescription has been compared with a separately
built Jackson snapshot in the
[independent amplitude scan](SMEFT_IMPLEMENTATION.md#independent-jackson-amplitude-comparison).
The explicit `mat_SMaas` and `mat_SMNNLO2` choices add terms beyond that shared
baseline. Numerical agreement is not an independent theory validation, and
near-pole background differences remain. See the
[testing overview](../README.md#testing) for all reference scopes and results.

### Upstream v1.2 SM amplitude

Direct SM callers can use `mat_SMNNLO2` from `<griffin/sm/xscnnlo2.h>`
(updated to upstream `56fc36f`). It inherits typed `Fermion`/`Current` constructors;
see [testmatel2.cc](../examples/testmatel2.cc) for borrowed FA/SW inputs.
The conversion function above accepts its V/A amplitudes with zero SS and PP
entries. Numeric-value
construction owns its fixed form factors; object-based construction borrows
them. Keep the SM input and any borrowed form factors alive while using the
matrix element.

That example compares `mat_SMaas` with `mat_SMNNLO2` for
$e^+e^-\to d\bar d$ at $\cos\theta=0.5$ and $\sqrt{s}=30,50,\ldots,190$ GeV.
It prints the VV amplitude, off-resonance remainder, added vacuum-polarization
term and unpolarized $d\sigma/d\cos\theta$ in nb, using all four V/A channels
and the quark color factor. It demonstrates the active fermionic two-loop
off-resonance additions; it does not assert agreement with reference values.
The automated comparison is [`test_sm_nnlo2.cc`](../tests/test_sm_nnlo2.cc).

`result()` includes the inherited residue/background plus `resoffZ2f()`,
`resoffZfb()` and `resvpol()`. The first two enter through `resoffZ()`, and
`resvpol()` is added separately in `result()`. `coeffS()` is inherited from
`mat_SMNNLO` and does not contain these additional off-resonance sectors.
The NNLO pole information is supplied through FA/SW and `coeffR()`.
Do not add `mat_SMaas::result()` again.
`resoffZfb()` includes the fermion–boson vertex/self-energy and updated
complex-pole box terms, including `aafbboxs0.in`. `resvpol()` includes both
`resaaa` and `resaaz`. The fermion–boson sector throws `std::domain_error`
for identical flavors, bottom quarks and neutrinos.

Supply strictly positive charged-fermion masses from electron through top:
`resvpol()` takes their logarithms. Grid extrapolation and precision near-pole
behavior need separate validation; upstream's `s`/`sval` box behavior is retained. See
[known issues](KNOWN_ISSUES.md#upstream-v12-sm-class).
`matsmeft<mat_SMNNLO2>` permits explicit selection and rejects neutrinos and
bottom on either side. The caller must supply the positive charged masses required
by its SM logarithms; the wrapper does not prevalidate them. This does not
validate its near-pole behavior or create SMEFT loop corrections. The precision
example marks `mat_SMNNLO` as the default and selects `mat_SMaas` explicitly;
the matrix-element comparison also shows `mat_SMNNLO2` away from the pole.

### Public headers and implementation

Use `<griffin/SMEFT.h>` for ordinary SMEFT work. Individual SM, observable,
scattering and matching headers are listed in the
[header mapping](MIGRATION.md#header-path-mapping). The removed calculator
header is no longer installed.

`InputPar`, `Fermion` and `Current` are ordinary int-backed enums declared
directly in `griffin`. Qualified names such as `Current::VEC` and familiar
short names such as `VEC` denote the same enumerators and work with the typed
constructors. Change integer particle/current constructor arguments
to `Fermion`/`Current`. Input access, setters and free functions retain integer
overloads, with less compile-time category separation. `Generation` remains
`enum class`. Label macros
are not restored. Pole and running-width keys remain explicit and independent
of header order. See [migration](MIGRATION.md#older-sm-callers) for the required
clean rebuild and old flat-include setup, and the
[mass/width mapping](MIGRATION.md#typed-labels).

## Error handling

The library throws standard C++ exceptions without printing diagnostics:

- Invalid parameter indices in `inval::set()` throw `std::out_of_range`.
- `inval::get()` throws `std::invalid_argument` for an invalid index or an unset or nonfinite input.
- Diagnosed unsupported SM or numerical cases throw `std::domain_error` or
  `std::invalid_argument`; they do not return a zero or `HUGE_VAL` fallback.

Catch `std::exception` at your executable's boundary and report `what()` once.
This replaces the earlier process-exit and print-plus-fallback paths; see
the [migration note](MIGRATION.md#exception-reporting).
The setter can still store nonfinite values for staged initialization.
Silent mathematical functions, `realreg()` and theoretical `errest()`
estimates are unchanged, so this is not a guarantee that every nonfinite
result will throw.

## Scope and limitations

The public objects provide FA, SW, FV and scattering amplitudes/cross sections;
the resolved point exposes MW. FA/FV can be passed to the existing partial
and total Z-width utilities, including neutrino widths. Neutral-fermion SW
is rejected, and no finite SMEFT DeltaR observable is defined. Reduced
neutral-current amplitudes support the [partonic channels above](#partonic-neutral-current-amplitudes).
The SMEFT matrix rejects identical-species processes (including Bhabha),
same-generation charged-lepton–neutrino pairs, four-quark channels,
scalar/pseudoscalar currents. Angular endpoints are accepted by the tree-level
selection; loop-box selections still require analytic endpoint limits, which
are the caller's responsibility rather than checked by the SMEFT wrapper.
`mat_SMNNLO2` additionally excludes neutrinos and bottom on either side in
its full result and off-resonance background. The cross-section helpers include
charged-lepton annihilation and partonic Drell–Yan into charged leptons or
neutrinos; they also support SM Bhabha with `matel` or `mat_SMNNLO` and six
amplitudes. Neutrino beams remain excluded. `mat_SMaas` and `mat_SMNNLO2`
retain their identical-species restrictions.

SMEFT form factors and matrices use the shared input exceptions described
above. Their construction and rebinding do not prevalidate numerical SM inputs,
and their `result()` methods add no general finiteness guard. Supply complete
inputs before evaluating them.

As with SM matrices, callers provide valid scattering kinematics to `matsmeft`.
It does not repeat generic finiteness, positive-$s$ or angular-range checks;
the cross-section interfaces retain those checks. Angular endpoints are also
the caller's responsibility. Exact $s=M_Z^2$ is passed through to the selected
SM calculation without a wrapper check; its numerical limits remain the
caller's responsibility as well.

`FA_smeft::result()` returns its formula value even when nonpositive;
FV composed from it can likewise be nonpositive. `matsmeft` still requires
positive FA in its complete `result()`. The complete amplitude, `coeffS()`
and `resoffZ()` retain the checks needed by their expressions; the latter
two do not inspect FA/SW. Tree-level `coeffS()` checks no scattering kinematics.
NNLO2 inherits the lower-order `coeffS()`, so that accessor does not impose
the extra sectors’ bottom/neutrino exclusions. The same-generation
charged-lepton–neutrino process remains excluded. Inherited `coeffR()` and `coeffSp()` have no extra
SMEFT checks. `contactAmplitude()` calls the standalone matching helper
without using scattering kinematics. It also exposes same-generation
charged-lepton–neutrino contacts, although complete amplitudes for those pairs
are rejected because t-channel W exchange is absent.
Coefficient-selector, generation-index, Lambda and mass-solver checks retain
their exception behavior; Wilson values themselves are not checked for
finiteness. `DifferentialCrossSection` checks the final cross section and rejects
a nonfinite value, including propagation of a nonfinite amplitude. The
low-level amplitude converter leaves nonfinite arithmetic results to its caller.
These checks do not establish EFT or interpolation validity. Exact $s=M_Z^2$
is finite for `matsmeft<matel>` and the default `matsmeft<mat_SMNNLO>`. The
mixed backgrounds in `mat_SMaas` and `mat_SMNNLO2` still need an analytic
real-pole limit; removing the wrapper veto does not supply the correct limit.
Callers must choose suitable evaluation points or provide that limit.
Pole EWPOs remain available. See
[KNOWN_ISSUES.md](KNOWN_ISSUES.md) for accuracy, process, near-pole and shared
input API limitations.
