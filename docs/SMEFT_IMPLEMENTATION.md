<!--
File: SMEFT_IMPLEMENTATION.md
Purpose: Document Wilson-coefficient conventions, matching and the finite SMEFT calculation.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-12-05
-->

# SMEFT implementation and input conventions

Public `FA_smeft<SMFA>`, `SW_smeft<SMSW>`, `FV_smeft<SMFV>` and `matsmeft<SMMatrix>` classes
combine Lisong's typed coefficients with Jackson's finite prescription, using
the same `result()` workflow as their SM base classes. A separate
`DifferentialCrossSection<Matrix>` evaluates the full square for either SM or
SMEFT matrix elements. `InputPoint<SMDeltaR>` selects the SM Delta-r
evaluator used in finite Gmu matching.

The defaults are NNLO+ FA/SW, `dr_SMNNLO` and `mat_SMNNLO`.
`mat_SMaas` is explicitly selectable for additional mixed scattering terms. The primary
interface uses the input/form-factor/matrix hierarchy. `SMEFTCalculator` and
its request/result types are removed; callers evaluate independent coefficient
points with the same public classes. There is no alternate linearized
prescription. The SM kernels include v1.1.1/v1.2 stabilization and the newer
`56fc36f` two-loop scattering terms; explicitly selecting `mat_SMNNLO2` has
the restrictions below.

The public objects leave Wilson normalization, finite Gmu matching and the
default FA/SW/FV/full-square prescription unchanged. The
[user guide](USER_GUIDE.md#exact-prescription) contains the complete
prediction equations and usage; this document specifies inputs and matching.

## Operator normalization and scope

$$
\mathcal L_{\rm SMEFT}=\mathcal L_{\rm SM}
+\sum_i\frac{C_i}{\Lambda^2}Q_i.
$$

Every coefficient is real and dimensionless; Lambda is in GeV. Cll/Cee
aliases denote the total strength of one unique operator, not separate
Lagrangian summands. Direct vertices and contacts are tree-level
dimension-six insertions; explicit vertex/pole-input shifts are linear at
fixed resolved MW. Nonlinear dependence from the mass solution, pole
construction and full square is retained. This prescription does not supply
every higher-power SMEFT term or a complete dimension-eight calculation.

## Input object and operator coverage

`SMEFTInput` directly inherits `inval`. One object owns the ordinary SM
parameters accessed through `set(InputPar, value)`/`get(InputPar)`, Wilson
coefficients accessed through rank-specific `set`/`get` overloads, and Lambda.
The base input does not calculate MW or convert masses.
`SMEFTval : SMEFTInput` converts supplied running-width masses and widths
to pole values; `SMEFTvalGmu : SMEFTInput` implements the Gmu calculation.
Both use the usual `compute()` hook after each setter.
Coefficients start at zero, while `setLambdaGeV()` must be called explicitly
before evaluation. The classes, `Generation` labels and scoped Wilson
identifiers live in `griffin`.

| Category | Scoped identifier type | Stored coefficients |
|---|---|---|
| Bosonic | `SMEFTPar` | `CphiWB`, `CphiD` |
| Lepton currents | `Wilson2` | `Cphil1`, `Cphil3`, `Cphie` |
| Quark currents | `Wilson2` | `Cphiq1`, `Cphiq3`, `Cphiu`, `Cphid` |
| Four-fermion | `Wilson4` | `Cll`, `Clq1`, `Clq3`, `Clu`, `Cld`, `Cqe`, `Ceu`, `Ced`, `Cle`, `Cee` |

Use `set(SMEFTPar::CphiWB, value)` or `get(SMEFTPar::CphiWB)` for a bosonic
coefficient, `set(Wilson2::Cphil3, i, j, value)` or
`get(Wilson2::Cphil3, i, j)` for a two-index coefficient, and
`set(Wilson4::Cll, p, r, s, t, value)` or `get(Wilson4::Cll, p, r, s, t)`
for a four-index coefficient. The identifier types are scoped enums, so the
required number of flavor indices is explicit in the overload. The old
per-coefficient setters/getters are removed; the Lambda API is unchanged.

Both `set` and `get` accept one-based integer flavor labels `1`, `2`, `3`;
the existing overloads taking `Generation::first`, `second` and `third`
remain available. For example, `set(Wilson4::Cll, 1, 1, 2, 2, 0.01)` sets
the same coefficient as the corresponding `Generation` call. Invalid
generation indices throw `std::out_of_range` before a setter changes storage.
The API accepts all $3^2$ two-index and $3^4$ four-index label tuples, with
equivalent Cll/Cee labels sharing canonical storage as described below.
Storage does not imply that every coefficient contributes to the supported
flavor-diagonal observables. The container does not impose Hermiticity or a
flavor ansatz. Scalar, two-index and four-index Wilson values are stored as
supplied, without a finiteness check; positive, negative and zero coefficients
are valid. Numerical validity is the caller's responsibility, including any
NaN or infinity supplied as a value. Invalid coefficient selectors, invalid
generation indices and nonpositive/nonfinite Lambda remain rejected. Derived
input classes still invoke `compute()`, so their solver checks may reject a
calculation after the coefficient is stored.

`Cqe` is the canonical spelling. `Ceq[p,r,s,t]` is an alias for
`Cqe[s,t,p,r]`, not another coefficient. Both `Wilson4::Cqe` and
`Wilson4::Ceq` are available; this pre-existing alias is unchanged.

Complex coefficients, CP-odd directions, running, matching between scales
and RGE evolution are not implemented.

## Contact aliases and canonical strengths

For all generation labels, the supported operator identities are

$$
Q_{ll}^{prst}=Q_{ll}^{stpr},
\qquad
Q_{ee}^{prst}=Q_{ee}^{stpr}=Q_{ee}^{ptsr}=Q_{ee}^{srpt}.
$$

The first identity exchanges the two currents. Cee additionally uses the
four-dimensional same-chirality Fierz identity. The corresponding labels
share one coefficient value in the input API:

| Coefficient | Equivalent labels in the electron–muon example |
|---|---|
| Cll, first independent operator | `1122`, `2211` |
| Cll, second independent operator | `1221`, `2112` |
| Cee, one independent operator | `1122`, `2211`, `1221`, `2112` |

The two Cll rows are independent. Do not extend the Cee Fierz identity
to Cll, which has weak-doublet contractions; see the [Warsaw-basis paper,
Eqs. (4.1)–(4.2) and Section 7](https://arxiv.org/html/1008.4884).
No extra Hermiticity, arbitrary permutations or other coefficient relations
are imposed.

Setters are assignments, not accumulators: the last write through any alias
wins, and every alias getter returns that value. Existing canonical inputs
retain their normalization. To import independently specified old raw
contributions, sum them first and set the canonical value once. For example,
old independent `Cll1221=a` and `Cll2112=b` become

```cpp
coefficients.set(Wilson4::Cll, 1, 2, 2, 1, a + b);
```

Two alias assignments retain only the last value. Do not import all 81 raw
tuples including zeros: a later zero can erase a nonzero canonical strength.
Start with zero-initialized `SMEFTInput` or `clearWilsonCoefficients()` (preserves
Lambda), aggregate raw contributions, then assign each unique operator once.
No public importer performs this aggregation.

### Importing raw Jackson benchmarks

Aggregate Jackson's independently populated raw entries before assigning:

$$
C_{ll,L}^{1122}=C_{ll,J}^{1122}+C_{ll,J}^{2211},\qquad
C_{ll,L}^{1221}=C_{ll,J}^{1221}+C_{ll,J}^{2112},
$$

$$
C_{ee,L}^{1122}=C_{ee,J}^{1122}+C_{ee,J}^{1221}
+C_{ee,J}^{2211}+C_{ee,J}^{2112}.
$$

Cle entries are unchanged and unrelated coefficients are zero. Assign each
canonical sum once; setting an alias later to zero or to one raw piece
overwrites the total. Start with a new zero-initialized `SMEFTInput`, or call
`clearWilsonCoefficients()` to clear coefficients while preserving Lambda.
Do not import by looping over all 81 raw tuples and assigning unused aliases
zero. No public importer performs this aggregation.

The Gmu contribution remains
$-\tfrac12 C_{ll,L}^{1221}
=-\tfrac12(C_{ll,J}^{1221}+C_{ll,J}^{2112})$;
no benchmark rescaling is needed. Already-canonical inputs are unchanged.

## Input scheme and mass treatment

`SMEFTvalGmu` in `<griffin/smeft/SMEFTvalG.h>` is the SMEFT counterpart
of `SMvalGmu`. It derives from `SMEFTInput`, solves Jackson's finite mass
equation at the current coefficients and updates the W pole/running-width
masses and widths. Its default constructor supports filling parameters one
at a time. SM, Wilson and Lambda setters dispatch `compute()`; solving begins
once the required inputs exist. Missing inputs or a failed solve invalidate
the derived W parameters instead of retaining an old solution.
Each setter invokes `compute()`, so solving waits while the initial inputs are
being filled. Unset values propagate through the Z conversion without a
separate partial-input branch. A copied input with fewer slots is expanded to
hold the derived parameters.
The caller supplies physically valid SM parameters; this class does not
separately check their signs or the tree-level weak mixing angle.

The unified-input constructor copies an existing `SMEFTInput`. If running-width
Z inputs are present, it converts them to pole values as `SMvalGmu` does;
otherwise supplied pole Z inputs can be used. The SM Delta-r evaluator is
`dr_SMNNLO` by default. `InputPoint<dr_SMNLO>` and `InputPoint<dr_SMLO>`,
declared in the same `SMEFTvalG.h` header, are thin derived adapters selecting
the one-loop and tree-level evaluators.
`InputPoint<>` selects `dr_SMNNLO`. For `InputPoint<dr_SMLO>`, Delta-r is
identically zero, so the mass equation is evaluated analytically rather than
iterated. This path does not require `MH`, `MT`, `MB` or `Delal`; `als` remains
required for the W width. Higher-order selections keep their loop-input
requirements and fixed-point iteration. The precision choice does not change
the dimension-six matching term or width conventions and is independent of
the form-factor and matrix template choices.

For a directly supplied MW, use `SMEFTval` from
`<griffin/smeft/SMEFTval.h>`, the counterpart of `SMval`. Supply running-width
`MW`, `GamW`, `MZ` and `GamZ`; its `compute()` hook converts each mass/width
pair to the fixed-width complex-pole values after every setter. The supplied
W mass and width are independent of Wilson coefficients. A constructor from
`SMEFTInput` or `inval` copies the inputs and recomputes the pole values from
the running-width slots. Missing or partial running pairs leave the
corresponding pole pair undefined, including when a source has old pole values.

For already-converted pole parameters, use plain `SMEFTInput` and fill
`MWc`, `GWc`, `MZc` and `GZc` directly. It performs no conversion. A copy
from a populated `SMval` or `SMEFTval` preserves its pole values as a snapshot;
subsequent running-width setters on that base snapshot do not update them.
Do not put already-converted pole values in the running-width slots.

`SMEFTvalGmu()` supports staged initialization, and `SMEFTvalGmu(input)`
copies a unified `SMEFTInput` and computes its Gmu solution. Likewise,
`InputPoint<SMDeltaR>(input)` is Gmu-only. Every path follows one Z-input rule:
convert running-width Z inputs when present; otherwise use the supplied pole Z
inputs. There is no explicit-scheme or split-input constructor on these types.

The SM Delta-r callback is a protected implementation mechanism used by
`InputPoint`, not a public constructor option. The internal seed is the
analytic SM tree-level squared mass $M_Z^2(1/2+\sqrt{1/4-k})$, with
$k=\pi\alpha/(\sqrt{2}G_\mu M_Z^2)$; callers do not supply a starting MW.
For NLO and NNLO, the convergence controls remain a squared-mass residual tolerance of
$10^{-4}$ GeV$^2$ and 1000 iterations. Solver options and convergence diagnostics are not stored
as public input configuration or exposed through accessors.

The input class determines the calculation: `SMEFTval` converts supplied
running-width W/Z pairs, `SMEFTvalGmu`/`InputPoint` solve Gmu, and plain
`SMEFTInput` retains supplied pole values. `EWInputScheme` and
`ewInputSchemeName()` are removed; applications can print their own labels.
There is no setup wrapper or scheme marker on `inval`.

A point evaluates only its requested coefficients. For a comparison, construct
a separate zero-coefficient point with the same SM selections. In Gmu, simply
turning off direct vertex/contact terms at the shifted MW would not recover
the SM baseline. Construct and retain both inputs explicitly when a finite
difference is needed.

The Gmu input-matching combination is

$$
\Delta_\mu=C_{\phi l,11}^{(3)}+C_{\phi l,22}^{(3)}
-\frac12C_{ll}^{1221}.
$$

The canonical Cll strength is included once. Since `1221` and `2112`
access the same value, summing both getters would double-count it. With an
imported value $C_{ll}^{1221}=a+b$, this gives the unchanged old raw
contribution $-(a+b)/2$.

The dimension-six input-matching term and finite solver conventions are
given in [USER_GUIDE.md](USER_GUIDE.md#exact-prescription). This is the only
SMEFT W-mass treatment. No linear displacement, SM-response derivative or
additional induced mass correction is added to the vertices.

`SMEFTInput` and its derived classes own their values. Copies retain no
pointers into the source input; `InputPoint` introduces no second storage
container. Its inherited `smInput()` and `coefficients()` accessors are views
of the same unified object. Masses and widths are read directly from the input
slots; there is no separate solution/diagnostic object.

Form factors and matrix elements borrow a `const SMEFTInput&`, so it must
outlive them. Updating the borrowed input changes subsequent evaluations;
Gmu-derived inputs recompute their mass automatically. Updating the separate
object from which an input was copied has no effect. To switch objects,
call `setinput(newPoint)` on all form factors and the matrix together, then
recreate any cross-section object that copied the old matrix.

For SM-only solving, use `SMvalGmu`/`invalGmu`.

Use `<griffin/SMEFT.h>` for the public interface; the
[header map](MIGRATION.md#header-path-mapping) describes individual headers.
The former calculator header is removed. Its call replacements are listed
in the [migration guide](MIGRATION.md#replacing-smeftcalculator).

## Direct Z-fermion shifts

`<griffin/smeft/ff0_smeft.h>` exposes

```cpp
double da = directZAxialShift(fermion, resolvedSM, coefficients);
double dv = directZVectorShift(fermion, resolvedSM, coefficients);
```

The particle argument is a `Fermion`. These functions return
only the direct tree-level dimension-six current shifts at the supplied
alpha, MW and MZ. They have no scheme selector and never change MW.
The public form factors pass their already-resolved mass point to them.

Matching privately selects the generation/category for charged leptons,
their neutrinos, up/charm and down/strange/bottom; unsupported species are
rejected. This lookup is not a public API.

`FA_smeft<SMFA>` and `SW_smeft<SMSW>` inherit only the selected SM form-factor
class and add these direct shifts. Input and flavor inspection uses the
inherited `getinput()` and `getftype()` accessors. At their default NNLO+ selection:

$$
F_A^f=F_{A,\mathrm{SM}}^{f,\mathrm{NNLO+}}(M_W)+2a_{f,0}\delta a_f,
$$

$$
s_{\mathrm{eff}}^{2,f}
=s_{\mathrm{eff,SM}}^{2,f,\mathrm{NNLO+}}(M_W)
-\frac{1}{4|Q_f|}
\left(\frac{\delta v_f}{a_{f,0}}
-\frac{v_{f,0}\delta a_f}{a_{f,0}^2}\right).
$$

All terms use the same resolved mass. NNLO+ means `FA_SMNNLO`/`SW_SMNNLO`
also include selected three- and four-loop SM terms. At fixed MW, FA has no
explicit $(\delta a_f)^2$, and SW is not the exact ratio of shifted couplings.
Evaluation at finite $M_W(C)$ does not linearize its mass dependence.
Selecting LO or NLO changes only the SM term in the respective formula.
The resolved input exposes MW through `get(InputPar::MWc)`. FA/SW
are evaluated by their respective template objects. Neutral-fermion SW is
rejected; a finite SMEFT DeltaR observable is not defined.

`FV_smeft<SMFV>` inherits `FV_SMLO`, `FV_SMNLO` or `FV_SMNNLO` (default),
and replaces its owned helpers with SMEFT FA/SW at that SM precision. The
SM classes name these types through `AxialFormFactor` and `WeakAngleFormFactor`
aliases. Charged fermions use the inherited FV formula, including the SM
imaginary-ratio term at NNLO, as in the
[exact equation](USER_GUIDE.md#exact-prescription). Neutrinos return the
shifted FA directly: the implemented couplings obey $F_V^\nu=F_A^\nu$.
This permits the existing `partzwidth()` and `zwidth()` utilities to calculate
SMEFT widths without evaluating neutrino SW. Constructing an ordinary SM FV
object alone does not add the direct SMEFT FA/SW shifts.

`EWPO_smeft.h` contains the FA/SW/FV precision templates and declares
`double deltaFA_smeft(Fermion, const SMEFTInput&)` and
`double deltaSW_smeft(Fermion, const SMEFTInput&)`. `EWPO_smeft.cc` evaluates
these additive terms from the direct Z-vertex shifts and SM tree couplings;
the templates add them to their selected SM result. Underlying vertex matching
remains in `ff0_smeft.cc`. This header/source separation follows `EWPOZ.h` and
`EWPOZ.cc` without adding SMEFT loop corrections or changing precision choices.
`xsc_smeft.h` contains the matrix template, and `xsc_smeft.cc` the contacts below.

The templates follow ordinary SM input reads through `inval::get()`: invalid
indices or missing or nonfinite accessed values throw `std::invalid_argument`.
Invalid input indices in `set()` throw `std::out_of_range`. Construction
and rebinding do not prevalidate numerical SM inputs, and the SMEFT templates
add no general check for finite results. Raw FA and the FV composition
return their formula values, including nonpositive values. `matsmeft` retains
the positive-FA requirement in its complete `result()`, along with its process
and kinematic checks. Form-factor input and flavor consistency is the caller's
responsibility. Coefficient-selector, generation-index, Lambda and mass-solver
checks remain; numerical Wilson values are the caller's responsibility.
Downstream `DifferentialCrossSection` rejects a nonfinite final cross section,
including arithmetic propagated from nonfinite amplitudes. The low-level
amplitude converter leaves nonfinite arithmetic results to its caller. Diagnosed library errors propagate without printing; executables
catch `std::exception` and report `what()` once. This leaves internal NaN
staging and silent mathematical operations unchanged.

## Local four-fermion matching

`<griffin/smeft/xsc_smeft.h>` exposes the standalone function
`fourFermionContactAmplitude(initial, final, initialCurrent, finalCurrent,
coefficients)`, with `Fermion` particle and `Current` current labels. It returns the local reduced
contact amplitude, not a cross section or another SMEFT prediction
prescription. It matches $f_i\bar f_i\to f_j\bar f_j$ for distinct leptons
(charged or neutral) and for lepton-quark pairs in either direction. The
quarks are $u,d,s,c,b$; top is not an available external-fermion label.

This restores the nonidentical-species contact coverage of
[Jackson's `r4fSMEFT()` at `a25076d9`](https://github.com/lisongc/GRIFFIN/blob/a25076d9cdcbe5171cd73e32d4f1656ee82174e8/ffSMEFT0.in#L90-L243)
using the local configurable scale and canonical coefficient strengths.
That revision's vector/axial signs agree with the projection below. Its
identical-species branches explicitly warn that they are incomplete;
this implementation rejects those processes instead. Neither implementation
supplies four-quark, scalar/tensor or external flavor-changing contact amplitudes.

With $\ell_i$ a charged lepton, the chiral coefficients are:

Every Cll/Cee entry below denotes its canonical total strength; aliases must
not be added again to these formulas.

| Initial $\to$ final pair | $g_{LL}$ | $g_{LR}$ | $g_{RL}$ | $g_{RR}$ |
|---|---|---|---|---|
| $\ell_i\to\ell_j$, $i\ne j$ | $C_{ll}^{iijj}+C_{ll}^{ijji}$ | $C_{le}^{iijj}$ | $C_{le}^{jjii}$ | $C_{ee}^{iijj}$ |
| $\nu_i\to\nu_j$, $i\ne j$ | $C_{ll}^{iijj}+C_{ll}^{ijji}$ | $0$ | $0$ | $0$ |
| $\ell_i\to\nu_j$ | $(1+\delta_{ij})C_{ll}^{iijj}$ | $0$ | $C_{le}^{jjii}$ | $0$ |
| $\ell_i\to u_j$ | $C_{lq}^{(1)iijj}-C_{lq}^{(3)iijj}$ | $C_{lu}^{iijj}$ | $C_{qe}^{jjii}$ | $C_{eu}^{iijj}$ |
| $\ell_i\to d_j$ | $C_{lq}^{(1)iijj}+C_{lq}^{(3)iijj}$ | $C_{ld}^{iijj}$ | $C_{qe}^{jjii}$ | $C_{ed}^{iijj}$ |
| $\nu_i\to u_j$ | $C_{lq}^{(1)iijj}+C_{lq}^{(3)iijj}$ | $C_{lu}^{iijj}$ | $0$ | $0$ |
| $\nu_i\to d_j$ | $C_{lq}^{(1)iijj}-C_{lq}^{(3)iijj}$ | $C_{ld}^{iijj}$ | $0$ | $0$ |

Reversing the initial/final pairs swaps $g_{LR}$ and $g_{RL}$ while keeping
$g_{LL}$ and $g_{RR}$. In semileptonic tensors the lepton/quark index order
stays fixed by the operator definition. In particular, a neutrino reverses
the charged-lepton sign of $C_{lq}^{(3)}$, and has no right-handed current.
The factor two for $\ell_i\to\nu_i$ counts the two components of
$Q_{ll}^{iiii}$; it is not a sum over canonical aliases.

The projection onto GRIFFIN's vector/axial convention is

$$
\begin{aligned}
4\Lambda^2\mathcal M^{4f}_{VV}&=g_{LL}+g_{LR}+g_{RL}+g_{RR},\\
4\Lambda^2\mathcal M^{4f}_{VA}&=g_{LL}-g_{LR}+g_{RL}-g_{RR},\\
4\Lambda^2\mathcal M^{4f}_{AV}&=g_{LL}+g_{LR}-g_{RL}-g_{RR},\\
4\Lambda^2\mathcal M^{4f}_{AA}&=g_{LL}-g_{LR}-g_{RL}+g_{RR}.
\end{aligned}
$$

The first current labels the initial state. The reduced contact is
independent of $s$, so no separate derivative function is needed. The
matrix template adds it once to the selected SM amplitude before squaring.
`matsmeft::result()` calls the selected SM class's complete `result()` and adds
the contact. Its `coeffS()` and `resoffZ()` accessors also expose the same
constant contribution in those decompositions without inspecting FA/SW.
`coeffS()` checks the supported process; its tree-level form is independent of
scattering kinematics. Loop-box endpoint behavior is inherited from the SM
kernels without an additional SMEFT check. The
inherited `coeffS()` in the NNLO2 selection contains no additional two-loop
off-resonance terms and therefore permits bottom and neutrino legs.
`resoffZ()` delegates background evaluation to the selected SM class; its
numerical limits are inherited without an additional SMEFT exact-pole check.
`coeffR()` and `coeffSp()` are inherited
unchanged, without additional SMEFT validation. `contactAmplitude()` delegates
to the standalone helper, independent of scattering kinematics. Its scope
also includes same-generation charged-lepton–neutrino contacts, although the
complete amplitude for those pairs is rejected because t-channel W exchange
is absent.
Those accessors are not extra terms to add to `result()`. The inherited SM
coefficient methods are nonvirtual, so the qualified parent `result()` does
not pick up the contact a second time. Energy dependence remains through
normalization and the other amplitudes. Selecting another SM class changes
neither contact matching nor the direct FA/SW and Gmu matching formulas.

The matrix borrows four `const psobs&` objects and the unified input directly,
just as the SM matrix classes do. Ordinary SM, SMEFT, fixed and custom
`psobs` objects are accepted. The caller must provide consistent shifted
values for the same input point and species; the matrix does not inspect
their input identity or flavor, or shift supplied form factors itself.
Its typed setter and `psobs::setinput(const inval&)` both accept a new
`SMEFTInput` or derived input; the latter rejects plain `inval` objects.
Constructors and typed setters reject const and non-const temporary inputs.

## Partonic amplitude scope

`matsmeft::result()` provides reduced neutral-current V/A amplitudes for
$f_i\bar f_i\to f_j\bar f_j$ with massless external kinematics. Among the
11 external species, accept distinct pairs with at least one lepton, excluding
a charged lepton paired with its same-generation neutrino in either direction.
This gives 84 ordered species pairs with `matel` (`mat_SMNLO`), `mat_SMNNLO`
and `mat_SMaas`. It includes $q\bar q\to\ell^+\ell^-$ for $q=u,d,s,c,b$,
lepton–quark channels in both directions and the remaining neutrino channels.
Massless external kinematics do not remove masses from the SM loop functions.

The excluded same-generation lepton–neutrino processes require t-channel W
exchange. Identical-species, four-quark, top, external flavor-changing and
scalar/pseudoscalar channels remain unsupported. `mat_SMNNLO2` further excludes
neutrinos and bottom on either side; it accepts $u,d,s,c$ paired with charged
leptons. These extensions reuse the existing SM kernels and finite SMEFT
prescription, without adding SMEFT loop corrections or claiming a new
perturbative accuracy.

For a neutrino leg, the vector/axial coupling ratio is one. The pole residue
uses that value without evaluating the leg's SW object; ordinary FA/SW objects
can therefore be supplied to the matrix constructor for both legs. Standalone
neutrino `SW_smeft::result()` remains undefined and throws. The input and
borrowed form factors must stay alive and match the requested species.

These reduced amplitudes contain no spin/color average or PDF convolution.
See the [partonic usage example](USER_GUIDE.md#partonic-neutral-current-amplitudes)
for the ordinary object workflow and the separate normalization boundary.

## Cross-section scope

`DifferentialCrossSection<Matrix>` in `<griffin/core/tools.h>` stores a matrix
copy, evaluates its VV, AV, VA, AA channels and returns the full differential
cross section through `result()`. For identical charged leptons it also evaluates
SS and PP, as required for SM Bhabha scattering. It introduces no SMEFT
dependency for SM-only users. Matrix kinematics are copied: a later change to the original matrix
does not affect the cross section. Use the cross section's `setkinvar()` for
its own energy/angle scan. Borrowed form factors and input points are still
shared and must remain alive. Current selection during evaluation is local
and does not mutate either stored or original matrix state.

The function `differentialCrossSectionFromAmplitudes()`, declared in
`<griffin/core/tools.h>` and implemented in `src/core/tools.cc`, accepts six
amplitudes in the order `VV, AV, VA, AA, SS, PP` and applies the angular factors,
color multiplicity and normalization. Set SS and PP to zero when absent;
Bhabha uses their actual values. It introduces no new amplitude
contributions; the selected SM matrix supplies its SM content and `matsmeft`
adds the contact once. `mat_SMNLO` is an alias of `matel` with tree-level
regular background; `mat_SMNNLO` provides NNLO pole construction with an NLO
background and is the default `matsmeft` selection. Explicitly selecting
`mat_SMaas` adds selected mixed terms. The cross-section conversion uses the full square,
including SM–SMEFT interference,
contact-squared and vertex/contact products. Nonlinear terms also arise
through the pole construction and finite mass dependence, so the result is
not simply an SM cross section plus a squared dimension-six amplitude.

Public objects' `result()` returns one requested-coefficient prediction.
To obtain the finite SMEFT correction, independently evaluate a zero-coefficient
input with the same SM choices and subtract its result. In Gmu the two inputs
must have separately solved W masses; in alpha both use the supplied mass.
The finite difference is not a derivative or an interference-only quantity.
See [the prediction equations](USER_GUIDE.md#exact-prescription) for the
complete residue/background decomposition and the
[comparison example](USER_GUIDE.md#comparing-with-zero-coefficients).

The two cross-section helpers support unpolarized charged-lepton annihilation
with $e$, $\mu$ or $\tau$ beams into a different charged-lepton pair, a
neutrino pair or $u,d,s,c,b$, and neutral-current quark–antiquark annihilation
into charged-lepton or neutrino pairs for those quark flavors. `DifferentialCrossSection` validates the species before evaluating the
amplitudes. The conversion function checks the channel and applies
$N_c(f)/N_c(i)$ directly: 1 for lepton-to-lepton, 3 for lepton-to-quark and
1/3 for quark-to-lepton channels. The Drell–Yan factor sums three matching
color pairs and averages over nine incoming color combinations. Quark charges
and weak couplings are already present in the amplitudes and receive no extra
factor here. The unpolarized initial spin average and angular square are
unchanged. For quark beams, $\theta$ is measured from the incoming quark to
the outgoing fermion (the negative charged lepton).

SM Bhabha scattering uses `matel` or `mat_SMNNLO`, with color factor one and no
additional symmetry factor. Its t-channel contribution is already included in
the six supplied coefficients. See the [formula and example](USER_GUIDE.md#sm-bhabha-scattering).
Four-quark channels and neutrino beams remain rejected: neutrino beams require
a different initial-spin average. Final-state neutrinos use the ordinary final
spin sum without an extra factor. The matrix wrapper excludes same-generation
charged-lepton–neutrino pairs because its SM kernels lack t-channel W exchange;
the low-level converter accepts complete supplied amplitudes for those pairs.
The matrix class retains its own
limits: `mat_SMaas`, `mat_SMNNLO2` and SMEFT matrices reject identical species,
and NNLO2 also excludes bottom. These helpers
produce partonic cross sections; hadronic Drell–Yan predictions additionally
require PDF convolution. No real-radiation integration or new QCD correction
is introduced.

The conversion function requires finite kinematics, $s>0$, a positive unit factor
and $-1\leq\cos\theta\leq1$. Its default unit factor returns GeV$^{-2}$.
The matrix wrapper rejects $\cos\theta=1$ for identical charged leptons before
evaluating the singular t-channel kernels. The low-level conversion can still
square finite supplied amplitudes at either endpoint.
`matsmeft` follows the SM matrix contract: callers provide valid kinematics,
without extra generic finiteness, positive-$s$ or angular-range checks in the
SMEFT layer. The cross-section interfaces retain those checks.
`matsmeft<matel>` accepts both angular endpoints for its supported distinct
species. For selections with SM loop boxes, callers must choose suitable
angles: the current logarithmic/collinear expressions need an analytic endpoint
treatment, and the SMEFT wrapper adds no endpoint check. Exact $s=M_Z^2$ is
also passed through without a wrapper check. `matel` and `mat_SMNNLO` have
finite expressions there; the mixed backgrounds in `mat_SMaas` and
`mat_SMNNLO2` still need an analytic limit. Selecting suitable points is the
caller's responsibility; no finite-limit implementation is added here.
The tree-level `coeffS()` depends on neither $s$ nor angle and
checks neither. Upstream stabilization does not establish precision lineshape
accuracy; the regular background is already included.

The additional SM terms are evaluated at resolved inputs, not new SMEFT
loop amplitudes. `matsmeft<mat_SMNNLO2>` is explicitly selectable, but the SM
class retains process restrictions, positive-mass requirements and upstream's
box interpolation behavior. The wrapper rejects neutrinos and bottom on either
side. The caller
must supply the positive charged-fermion masses required by the SM logarithms;
these domain requirements do not establish validity of the remaining domains. See
[KNOWN_ISSUES.md](KNOWN_ISSUES.md) and its
[SM usage section](USER_GUIDE.md#upstream-v12-sm-amplitude).

## Verification

Tests cover input/alias conventions, direct currents, contacts, finite Gmu
solutions, zero-coefficient SM limits, full squares, scale rescaling, lifetime behavior
and domain errors. Installed-package checks cover the interface used by external users.

`test_contact_amplitudes` checks all supported species, coefficient directions,
canonical aliases, weak-isospin signs and reversed currents.
`test_upstream_contacts` compares the frozen Jackson `a25076d9` contact
function against the merged helper after canonicalizing raw tensor entries:
812 inputs (810 individual entries, one dense input and zero), 90 ordered
species pairs, four V/A channels and three scales give 876,960 comparisons.
See the [reference provenance](../tests/upstream_contact_reference/README.md).
`test_lepton_beams` checks charged-lepton universality across the four SM
matrix choices, independent generation-specific contact shifts, the full
angular square and process restrictions.
[`test_partonic_amplitudes`](../tests/test_partonic_amplitudes.cc) checks all
84 allowed ordered pairs (30 for `mat_SMNNLO2`) at zero Wilson coefficients,
contact assembly, neutrino chirality and the separate cross-section
restrictions. These are contact-equivalence and amplitude-assembly tests,
not an independent validation of the SM loop kernels.

Runnable examples and precision-selection commands are collected in
[Build and run](../README.md#build-and-run). With examples and testing enabled,
CTest also runs the form-factor and matrix-element comparisons.

The unchanged Jackson archive retains the earlier `mat_SMNNLO` baseline.
Tests reconstruct that baseline and separately check the current
explicit `mat_SMaas` assembly. Native and upstream v1.1.1 regression runners
retain that explicit selection and their frozen fixtures despite the new
`mat_SMNNLO` default. Shared kernels and resolved inputs make these assembly
checks, not independent SM derivations. See
[testing overview](../README.md#testing) for the independent
upstream references and recorded results.

```bash
./scripts/run_checks.sh
```

Run this command from the project root. The script enables both regression
suites, builds the library and all main/legacy examples, runs CTest, then
executes every example. Historical comparison documents remain available as
records of earlier prescriptions, not as current API examples.

### Independent Jackson amplitude comparison

On 1 December 2026, a separately built, unmodified Jackson snapshot at exact
commit `a25076d9cdcbe5171cd73e32d4f1656ee82174e8` was compared with the merged
`FA_smeft<FA_SMNNLO>`, `SW_smeft<SW_SMNNLO>` and `matsmeft<mat_SMNNLO>`.
Matched pole masses, widths and alpha were supplied without solving for MW;
raw Wilson inputs were mapped to canonical coefficients and the same effective
scale. The scan covered 84 ordered species pairs, four V/A channels, four
energies (50, 95, 120 and 190 GeV), three angles, three scales and seven
zero/contact/vertex/mixed coefficient scenarios. All **84,672 full complex
amplitudes** passed the fixed tolerance, with a maximum absolute difference
of $1.40\times10^{-20}$ GeV$^{-2}$ and relative difference of
$1.72\times10^{-15}$. Neutrino SW was excluded as an undefined observable;
neutrino contacts and complete amplitudes were required to remain finite.

A separate 192-amplitude near-pole diagnostic found relative full-amplitude
differences up to $2.49\times10^{-4}$ inside the narrow interpolation window.
They also occur in the SM background: Jackson zeros selected self-energy
pieces there, whereas the merged calculation uses its existing interpolation.
The finite SMEFT difference `full - SM` agreed to $2.12\times10^{-22}$ GeV$^{-2}$
maximum absolute difference. These near-pole results are diagnostic, without
an equality assertion or changed acceptance tolerance.

This establishes sampled numerical equivalence of the shared prescription,
not independent physics validation of common formulas, `SMaas`/`NNLO2`, the
Gmu solver or hadronic cross sections. It is a local check, not an additional
CTest. Drivers, raw outputs and `summary.json`/`near_pole_summary.json` remain
in the ignored `build/jackson-partonic-check/` directory; its `README.md`
records the exact source verification and reproduction commands. Those local
artifacts are not included in the repository upload.
