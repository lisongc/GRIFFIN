<!--
File: USER_GUIDE.md
Purpose: Explain inputs, observables and usage of the SM and SMEFT calculations.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-12-22
-->

# GRIFFIN user guide

GRIFFIN calculates electroweak observables and neutral-current scattering
in the Standard Model (SM) and with dimension-six SMEFT corrections. Choose
the inputs, construct the form factors and call `result()`. For scattering,
pass the axial form factors and effective weak mixing angles to a matrix
element, then use `DifferentialCrossSection` for an unpolarized rate.

A **matrix element** $M_{XY}$ is the complex coefficient of the initial and
final fermion currents $X$ and $Y$, with the external spinors factored out.
For example, after `matrix.setform(VEC,VEC)`, `matrix.result()` returns
$M_{VV}$ in $\mathrm{GeV}^{-2}$.

SMEFT predictions use the **finite prescription**. The calculation evaluates
the chosen coefficients directly and retains the nonlinear terms generated
by the mass solution, form factors, amplitudes and full angular square.
The explicit SMEFT corrections are tree-level dimension-six terms. See the
[exact prescription](#exact-prescription) for the equations and the
[implementation notes](SMEFT_IMPLEMENTATION.md) for operator matching.

## Build the library

With CMake 3.20 or later and a C++11 compiler, build `libgriffin.a`
in the repository root.

```sh
cmake .
cmake --build .
```

## Build the examples

From the repository root, build the examples and run `smeft_input`.

```sh
cd examples
cmake .
cmake --build .
./smeft_input
```

The examples build the library automatically if the root `libgriffin.a`
is missing. If it exists, the examples reuse it. After changing library
sources or headers, run `cmake --build .` in the root first.

| Example | What to look for |
|---|---|
| [sm_ewpo.cc](../examples/sm_ewpo.cc) | SM $\Delta r$, electron form factors, 11 partial Z widths and their total |
| [smeft_ewpo.cc](../examples/smeft_ewpo.cc) | [SM and SMEFT form factors](#selecting-sm-form-factors) with supplied and predicted W masses |
| [smeft_input.cc](../examples/smeft_input.cc) | [Contact inputs](#contact-inputs) using independent `Cll` and `Cee` totals or ordered tensor entries |
| [sm_xsc.cc](../examples/sm_xsc.cc) | Muon pairs, [Bhabha scattering](#sm-bhabha-scattering) and partonic Drell–Yan |
| [smeft_xsc.cc](../examples/smeft_xsc.cc) | Bottom pairs, [SMEFT Bhabha scattering](#smeft-bhabha-scattering) and [quark beams](#partonic-neutral-current-amplitudes) at several SM orders |

For use in another project, see the [README](../README.md). The C++ snippets
below assume `#include <SMEFT.h>` and `using namespace griffin;` unless they
specify other headers.

## Inputs and mass treatment

The input class determines how the W and Z masses are obtained. The SM and
SMEFT calculations use the same `InputPar` names. Use GeV for masses and
widths, $\mathrm{GeV}^{-2}$ for `Gmu` and dimensionless couplings.

| Available inputs | SM class | SMEFT class | What the class computes |
|---|---|---|---|
| Running-width `MW`, `GamW`, `MZ`, `GamZ` | `SMval` | `SMEFTval` | Converts both pairs to pole values |
| `Gmu` and running-width `MZ`, `GamZ` | `SMvalGmu` | `SMEFTvalGmu` or `dr_smeft<>` | Converts the Z pair and predicts the W mass and width |
| Already resolved pole values | `inval` | `SMEFTInput` | Stores the supplied parameters directly |

Use the default storage size. An undersized `inval` passed to `SMval`,
`SMvalGmu` or `invalGmu` can cause out-of-bounds access when the class
computes derived quantities.

### Running-width and pole parameters

The pole keys are `MWc`, `GWc`, `MZc` and `GZc`. The conversion divides the
running-width mass and width of each boson by the same factor,

$$
D=\sqrt{1+(\Gamma_{\rm run}/M_{\rm run})^2},\qquad
M_{\rm pole}=M_{\rm run}/D,\qquad
\Gamma_{\rm pole}=\Gamma_{\rm run}/D.
$$

`SMEFTval` recomputes these quantities after each setter. Always supply
both members of a running-width pair. Assigning pole values to the
running-width keys would convert them twice. Wilson coefficients leave the
supplied W mass unchanged. A plain `SMEFTInput` constructed from a filled
`SMval` copies the values once. Subsequent changes to its running-width
keys leave its pole values unchanged.

For the $G_\mu$ scheme, `SMEFTvalGmu` takes a running-width Z pair or,
when both running-width keys are absent, pole Z inputs. Read the derived
W values with `get(MWc)`, `get(GWc)`, `get(MW)` and `get(GamW)`.
The running-width W mass and width follow by multiplying their pole
values by $\sqrt{1+(\Gamma_{W,\rm pole}/M_{W,\rm pole})^2}$.

### Wilson coefficients

`SMEFTInput` extends `inval`. Its `set` and `get` overloads apply to
`SMEFTval` and `SMEFTvalGmu` as well. Coefficients are real, dimensionless
and zero by default. **Set a finite, positive $\Lambda$ in GeV even for a
zero-coefficient SMEFT calculation.** The library applies $1/\Lambda^2$.
Scaling $\Lambda$ by $k>0$ and all coefficients by $k^2$ preserves the
prediction.

```cpp
SMEFTInput input;
input.setLambdaGeV(1000.0);
input.set(SMEFTPar::CphiWB, 0.01);
input.set(Wilson2::Cphil3, 1, 1, 0.02);
input.set(Wilson4::Cll, 1, 2, 2, 1, 0.03);

double cphiWB = input.get(CphiWB);
double cphil3 = input.get(Cphil3, 1, 1);
double cll = input.get(Cll, 1, 2, 2, 1);
```

The short names in [SMEFTInput.h](../include/smeft/SMEFTInput.h)
are typed constants. Both forms work with either setter or getter.
`SMEFTPar` takes no flavor indices, `Wilson2` takes two and `Wilson4`
takes four. The coefficient value comes last. Use generation indices
`1`, `2`, `3` or the corresponding labels `Generation::first`,
`Generation::second`, `Generation::third`. Supply finite values.
For `Wilson4`, use `set` and `get` for a tensor entry or `setIndependent`
and `getIndependent` for a total per operator. See [contact inputs](#contact-inputs).

### Predicting the W mass

For incremental input, default-construct `SMEFTvalGmu` and set parameters
in any order. The solver waits for the required inputs. Each ordinary
parameter, Wilson or scale setter triggers recomputation. Incomplete
inputs or solver failures invalidate the derived W values.

**Construction from a supplied point requires a complete point.**
`SMEFTvalGmu(parameters)` and `dr_smeft<...>(parameters)` copy the input
and try to resolve the mass immediately. The following requirements
apply to the W calculation alone. Other observables can need additional
parameters, including `GZc` for the scattering propagator.

| W-mass calculation | Required inputs |
|---|---|
| `dr_smeft<dr_SMLO>` | `al`, `Gmu`, `als`, `MZc` (or `MZ` and `GamZ`) and $\Lambda$ |
| `dr_smeft<dr_SMNLO>` | All LO inputs plus `MH`, `MT`, `MB` and `Delal` |
| `dr_smeft<dr_SMNNLO>`, `dr_smeft<>` or `SMEFTvalGmu` | Same inputs as NLO |

`als` enters the width even at LO. The solver uses the selected SM
$\Delta r$ at the current mass, independently of the order selected for
the form factors. See the [mass equation](#exact-prescription).

## Selecting SM form factors

`FA` denotes the axial form factor, `SW` the effective weak mixing angle
$\sin^2\theta_{\rm eff}$ and `FV` the vector form factor. For example, with
a filled `SMEFTInput parameters`, the following code derives the W mass and
evaluates all three electron observables.

```cpp
SMEFTvalGmu inputs(parameters);
FA_smeft<> fa(ELE, inputs);
SW_smeft<> sw(ELE, inputs);
FV_smeft<> fv(ELE, inputs);
Cplx faValue = fa.result();
Cplx swValue = sw.result();
Cplx fvValue = fv.result();
```

Each form factor borrows `inputs`. Keep it alive for all evaluations.
Changes to `inputs` affect subsequent evaluations. The original
`parameters` is an independent object.

| SM order | FA template argument | SW template argument | FV template argument |
|---|---|---|---|
| LO | `FA_SMLO` | `SW_SMLO` | `FV_SMLO` |
| NLO | `FA_SMNLO` | `SW_SMNLO` | `FV_SMNLO` |
| NNLO+ (default) | `FA_SMNNLO` | `SW_SMNNLO` | `FV_SMNNLO` |

The `SMNNLO` classes include selected higher-loop SM terms. There is no
separate strict NNLO selector. Changing the SM order leaves the explicit
dimension-six shifts at tree level. The inherited `errest()` covers the
SM contribution only.

`FV_smeft<SMFV>` owns matching SMEFT FA and SW helpers. For example,
`FV_smeft<FV_SMNLO>` uses `FA_smeft<FA_SMNLO>` and `SW_smeft<SW_SMNLO>`
internally. Copies have independent helpers that borrow the same input.
For neutrinos, `FV_smeft` returns the shifted FA directly. Evaluating
`SW_smeft` for a neutrino throws because the angle is undefined.

### Z widths

`partzwidth` and `zwidth` in [core/tools.h](../include/core/tools.h)
accept the same FA and FV objects. The default `COMPPOLESCHEME` gives
pole widths. Pass `RUNWIDTHSCHEME` for running widths. Both return GeV
and include the library's final-state QED and QCD radiators.

```cpp
double neutrinoWidth = partzwidth(fa, fv, NUE, inputs);
double totalWidth = zwidth(fa, fv, inputs);
double runningWidth = zwidth(fa, fv, inputs, RUNWIDTHSCHEME);
```

Both utilities **change the fermion type and input** of the supplied FA
and FV. Use separate objects for widths if a scattering matrix borrows
your electron form factors. For the total width, set the light charged
fermion masses too, including any you approximate as zero. See the
[SM electroweak example](../examples/sm_ewpo.cc) for a complete point.

### Checking the electroweak example

The [SMEFT electroweak example](../examples/smeft_ewpo.cc) uses seven
nonzero dimensionless coefficients at $\Lambda=1000$ GeV.

| Contribution | Inputs |
|---|---|
| Bosonic terms in both the electron vertex and W-mass equation | `CphiWB = 0.010`, `CphiD = -0.005` |
| Electron currents | `Cphil1[11] = 0.002`, `Cphil3[11] = 0.003`, `Cphie[11] = -0.004` |
| Additional muon-decay terms | `Cphil3[22] = 0.006`, `Cll[1221] = 0.008` |

The example leaves `Cll[2112]` at zero, so the muon-decay combination is
$\Delta_\mu=0.003+0.006-(0.008+0)/2=0.005$.
The program first varies the SM order of $\Delta r$ to show its effect
on the W mass. It then compares form factors at a supplied W mass and at
a $G_\mu$-derived mass. In the latter comparison each theory uses its own
`dr_SMNNLO` mass throughout the LO, NLO and NNLO+ form-factor rows.

For the supplied inputs, the NNLO+ SMEFT electron form factors should be
close to the following values.

| W input | FA | SW | FV |
|---|---:|---:|---:|
| Supplied mass | 0.034600998 | 0.231032155 | 0.000204354 |
| $G_\mu$ | 0.034497238 | 0.232017752 | 0.000183589 |

The NNLO+ SMEFT $G_\mu$ solution gives a running-width W mass of
80.324244492 GeV and a pole mass of 80.297055653 GeV.

## Exact prescription

These equations use the default templates. Other selections change the
SM form factors, matrix class or $\Delta r$ evaluator. The direct matching
and full-square rule stay the same.

Let $M$ be the pole W mass and $M_Z$ the supplied pole Z mass. Define

$$
k=\frac{\pi\alpha}{\sqrt{2}G_\mu M_Z^2},\qquad
c_0^2=\frac12+\sqrt{\frac14-k},\qquad s_0^2=1-c_0^2,
$$

$$
\Delta_\mu=C_{\phi l,11}^{(3)}+C_{\phi l,22}^{(3)}
-\frac12\left(C_{ll}^{1221}+C_{ll}^{2112}\right).
$$

The solver adds the two independently stored entries $1221$ and $2112$.

$$
\delta x_6=-\frac{k}{2\sqrt{1/4-k}}
\frac{1}{\sqrt{2}G_\mu\Lambda^2}
\left[2\frac{c_0}{s_0}C_{\phi WB}
+\frac{c_0^2}{2s_0^2}C_{\phi D}+\Delta_\mu\right].
$$

The matching shift $\delta x_6$ acts on the squared mass ratio. The
finite $G_\mu$ equation reads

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

For `dr_smeft<dr_SMLO>` the solver uses $\Delta r=0$ and evaluates
$M_W^2=M_Z^2(c_0^2+\delta x_6)$ directly. At NLO and NNLO+ it evaluates
$\Delta r$ at each iterate and returns $M_n$ once
$|M_{n+1}^2-M_n^2|\leq10^{-4}\,\mathrm{GeV}^2$, with a limit of 1000
iterations. Compare independent implementations at this precision.
The [input scheme](SMEFT_IMPLEMENTATION.md#input-scheme-and-mass-treatment)
also specifies the W width.

At the resolved mass $M$, let $\delta a_f(C,M)$ and $\delta v_f(C,M)$
denote the [direct vertex shifts](SMEFT_IMPLEMENTATION.md#direct-z-fermion-shifts).
The matched form factors are

$$
F_A^f=F_{A,\rm SM}^{f,\mathrm{NNLO+}}(M)+2a_{f,0}(M)\delta a_f(C,M),
$$

$$
s_{\rm eff}^{2,f}=s_{{\rm eff},\rm SM}^{2,f,\mathrm{NNLO+}}(M)
-\frac{\delta v_f/a_{f,0}-v_{f,0}\delta a_f/a_{f,0}^2}{4|Q_f|}.
$$

At fixed $M$, the direct FA and SW shifts are linear. The calculation
omits $(\delta a_f)^2$ from FA and keeps only the first-order ratio shift
in SW. In the $G_\mu$ scheme, the SM functions and the direct shifts use
the full $M(C)$ without a separate mass derivative.

For charged fermions `FV_smeft<>` uses the shifted FA and SW together
with the SM imaginary-ratio term from `FV_SMNNLO`,

$$
F_V^f=F_A^f\left[(1-4|Q_f|\operatorname{Re}s_{\rm eff}^{2,f})^2+I_f^2\right],
\qquad
I_f=\frac{a_{f,0}\operatorname{Im}v_{f,1}
-v_{f,0}\operatorname{Im}a_{f,1}}{a_{f,0}^2}.
$$

$I_f$ is evaluated at the resolved mass. The LO and NLO choices omit
$I_f^2$. Use `FV_smeft<>` to include the direct shifts. Constructing
`FV_SMNNLO` on a SMEFT point alone uses SM helpers. For neutrinos
$F_V^\nu=F_A^\nu$, giving
$\Gamma_\nu=M_Z\operatorname{Re}F_A^\nu/(6\pi)$ in the pole-width scheme.

With $s_Z=M_Z^2-iM_Z\Gamma_Z$, the default matrix element for each
current pair is

$$
M_{XY}(C,s,\cos\theta)=
\frac{R_{\rm NNLO}(F_A(C),s_{\rm eff}^2(C),M(C))}{s-s_Z}
+B_{\rm base}(s,\cos\theta,M(C))+B_6(C,s,\cos\theta).
$$

$R_{\rm NNLO}$ and $B_{\rm base}$ are `mat_SMNNLO::coeffR()` and
`mat_SMNNLO::resoffZ()`. $B_6$ is `resoffZ6()`. For distinct species it
equals the constant contact `coeff4f()`. For
[elastic charged-lepton scattering](#smeft-bhabha-scattering) it also includes
the direct t-channel Z shift.

For `matsmeft<mat_SMaas>`, use the complete `mat_SMaas::coeffR()` as
the residue and include `mat_SMaas::resoffZaas()` in the background.
This adds selected $\alpha\alpha_s$ imaginary-residue and energy-dependent
photon/Z self-energy and mixing contributions. FA and SW also contain
their own mixed EW–QCD terms.

### Reading the result

`result()` evaluates one point. For a finite correction, evaluate an
[independent zero-coefficient point](#comparing-with-zero-coefficients)
with matching SM choices and compute $\Delta O=O(C)-O(0)$.
In the $G_\mu$ scheme, solve the W mass separately for each point.
For supplied W masses, keep the same mass for both. The cross-section
difference includes interference, contact squares and vertex/contact
products. It retains generated higher powers without providing a complete
higher-order SMEFT expansion.

## Contact inputs

Use `setIndependent(coefficient, p, r, s, t, total)` when fitting one
real coefficient per four-fermion operator. It accepts a `Wilson4` and
four `int` or four `Generation` indices. To supply a full tensor, use
`set` for each ordered entry. These two inputs give identical tensors.

```cpp
SMEFTInput fit, tensor;
fit.setLambdaGeV(1000.0);
tensor.setLambdaGeV(1000.0);
fit.setIndependent(Cll, 1, 2, 2, 1, 0.008);
tensor.set(Cll, 1, 2, 2, 1, 0.004);
tensor.set(Cll, 2, 1, 1, 2, 0.004);
double entry = fit.get(Cll, 1, 2, 2, 1);               // 0.004
double total = fit.getIndependent(Cll, 1, 2, 2, 1);    // 0.008
double sum = tensor.getIndependent(Cll, 1, 2, 2, 1);   // 0.008
```

`setIndependent` splits the total equally among distinct equivalent
entries and enforces Hermiticity. Fit only one representative, since
repeating the call through any equivalent or conjugate label replaces
the previous values. `set` changes only the specified entry, and `get`
reads that entry. `Ceq[p,r,s,t]` and `Cqe[s,t,p,r]` name the same entry.
See the [normalization rules](SMEFT_IMPLEMENTATION.md#independent-four-fermion-coefficients).

The [`smeft_input.cc` example](../examples/smeft_input.cc) compares three
independent `Cll` and `Cee` totals with eight ordered entries. It prints
the stored entries, totals and VV contacts for muon and neutrino final
states side by side for both input methods.

For $e^+e^-\to\mu^+\mu^-$ the stored entries give

$$
\begin{aligned}
g_{LL}&=C_{ll}^{1122}+C_{ll}^{2211}+C_{ll}^{1221}+C_{ll}^{2112},\\
g_{RR}&=C_{ee}^{1122}+C_{ee}^{2211}+C_{ee}^{1221}+C_{ee}^{2112},\\
g_{LR}&=C_{le}^{1122},\qquad g_{RL}=C_{le}^{2211}.
\end{aligned}
$$

The `Cll` totals represented by `1122` and `1221` are independent even
though this contact probes their sum. The $e^+e^-\to\nu_\mu\bar\nu_\mu$
contact probes the `1122` + `2211` sum. Muon decay probes `1221` + `2112`.
See the [flavor conventions](SMEFT_IMPLEMENTATION.md#four-lepton-flavor-indices).

The free function `coeff4f` evaluates a local contact using only the
coefficients and scale. For example, the following point gives
$+0.2/(4\cdot1000^2)\,\mathrm{GeV}^{-2}$ for the VV contact in
$\nu_\mu\bar\nu_\mu\to c\bar c$. Replacing `NUM` with `MUO` reverses
the sign.

```cpp
SMEFTInput coefficients;
coefficients.setLambdaGeV(1000.0);
coefficients.set(Clq3, 2, 2, 2, 2, 0.2);
Cplx vv = griffin::coeff4f(NUM, CQU, VEC, VEC, coefficients);
```

The [matching table](SMEFT_IMPLEMENTATION.md#local-four-fermion-matching)
gives all chiral coefficients and reverse-current conventions. A charged
lepton and its same-generation neutrino have a local contact, but the
complete amplitude requires t-channel W exchange, which is absent.

## Partonic neutral-current amplitudes

`matsmeft` accepts $f_i\bar f_i\to f_j\bar f_j$ for distinct species with
at least one lepton. Choose from charged leptons, neutrinos and $u,d,s,c,b$.
Exclude a charged lepton paired with its same-generation neutrino in either
direction.
With these restrictions, `matel` (`mat_SMNLO`), `mat_SMNNLO` and `mat_SMaas`
cover 84 ordered pairs of distinct species. `matel` and `mat_SMNNLO` also
support the three [elastic charged-lepton channels](#smeft-bhabha-scattering).
`mat_SMNNLO2` additionally excludes neutrinos and bottom on either side,
but accepts $u,d,s,c$ annihilation into charged leptons. All selections
retain their existing accuracy and kinematic limits.

For example, construct a partonic $u\bar u\to\mu^+\mu^-$ amplitude from a
fully initialized `SMEFTInput point`.

```cpp
const Fermion initial = UQU, final = MUO;
const FA_smeft<> fai(initial,point), faf(final,point);
const SW_smeft<> swi(initial,point), swf(final,point);
matsmeft<> matrix(initial,final,VEC,VEC,fai,faf,swi,swf,
                  120.0*120.0,0.2,point);
Cplx vv = matrix.result(); // VV matrix element in GeV^-2
matrix.setform(AXV,VEC);
Cplx av = matrix.result();
```

Keep the input and four form-factor objects alive while using the matrix.
To evaluate $\nu_\mu\bar\nu_\mu\to u\bar u$, use `initial = NUM` and
`final = UQU` in the same construction. A neutrino leg has equal vector/axial
couplings, so the matrix does not evaluate that leg's SW object. Calling
standalone neutrino `SW_smeft::result()` remains undefined and throws.
The [SMEFT scattering example](../examples/smeft_xsc.cc) supplies inputs
and prints all four V/A channels for $u\bar u\to\mu^+\mu^-$.

These matrix elements precede spin and color averaging and PDF convolution.
For the $u\bar u\to\mu^+\mu^-$ matrix above, obtain the unpolarized
partonic Drell–Yan cross section directly.

```cpp
const double toPicobarns = 0.38937966e9;
DifferentialCrossSection<decltype(matrix)> dy(matrix,toPicobarns);
double dsigmaDcosThetaPb = dy.result();
```

The wrapper evaluates all four V/A channels regardless of the matrix’s current
selection, averages over initial spins and colors, and sums over final spins.
For quark beams it applies the color factor 1/3. The angle is measured from the
incoming quark to the outgoing negative charged lepton. The same workflow
accepts $d,s,c,b$ beams. Selecting `mat_SMNNLO2` still excludes bottom.

Both cross-section helpers also retain charged-lepton annihilation into
different charged leptons or $u,d,s,c,b$, with color factors 1 and 3. Final-state
neutrino pairs are also supported, with color factor 1 for charged-lepton beams
and 1/3 for quark beams. No extra final-spin factor is needed. The matrix
wrapper excludes same-generation charged-lepton–neutrino pairs because its SM
kernels lack t-channel W exchange. The same six-amplitude conversion supports
[SM Bhabha](#sm-bhabha-scattering) and [SMEFT Bhabha](#smeft-bhabha-scattering).
Neutrino beams and four-quark processes remain excluded.
The neutrino example above therefore remains amplitude-only. These are
partonic rates. PDF convolution is still needed for a hadronic prediction.

## Computing cross sections

See [`smeft_ewpo.cc`](../examples/smeft_ewpo.cc) for the two electroweak
input choices and [`smeft_xsc.cc`](../examples/smeft_xsc.cc) for scattering
with a supplied W mass. To compute a rate with a Gmu-derived W mass, start
from ordinary SM inputs including `Gmu`.

```cpp
#include <SMEFT.h>

using namespace griffin;
// sm is a filled SMval including Gmu.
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

The matrix takes $s$ in $\mathrm{GeV}^2$ and $\cos\theta$. The unit
factor defaults to one, giving $d\sigma/d\cos\theta$ in $\mathrm{GeV}^{-2}$.
Use `0.38937966e9` to convert to pb. The cross section copies the matrix,
so use `crossSection.setkinvar()` to scan the rate independently of the
original matrix. For an amplitude scan, use `matrix.setkinvar()` and
`matrix.setform()`.

The form factors, matrix and cross-section copy all borrow `inputs`.
Both matrices also borrow the form factors. Keep these objects alive.
For a parameter scan, update the input in place.

```cpp
inputs.set(SMEFTPar::CphiWB, 0.02); // recomputes the Gmu mass and widths
inputs.set(InputPar::MT, 173.0); // uses the same inval setter as SM inputs
double updatedSigmaPb = crossSection.result();
```

To switch to a different object, call `setinput(newPoint)` on every form
factor and the matrix, then recreate the cross section. Changing a fermion
also requires matching FA/SW flavors. Use `getinput()` and `getftype()`
to inspect ordinary form factors. Fixed or custom `psobs` values must
include the appropriate shifts for the requested species and point.

The SMEFT classes expect a `SMEFTInput` or derived object, including
through `psobs::setinput(const inval&)`. They reject rebinding to a
plain `inval`. Use named inputs and form factors. Matrix constructors
can accept temporaries that expire before the next evaluation.

### Comparing with zero coefficients

The input and observable classes evaluate one parameter point. To compare
with the SM, use an independent zero-coefficient input and the same selected
SM classes. Start from a filled `SMEFTInput parameters`.

```cpp
using namespace griffin;
SMEFTInput zeroParameters(parameters);
zeroParameters.clearWilsonCoefficients();
dr_smeft<dr_SMNNLO> fullInput(parameters), zeroInput(zeroParameters);
FA_smeft<FA_SMNNLO> fullFA(Fermion::ELE, fullInput);
FA_smeft<FA_SMNNLO> zeroFA(Fermion::ELE, zeroInput);
Cplx total = fullFA.result();
Cplx smValue = zeroFA.result();
Cplx correction = total - smValue;
```

Each input solves for its own W mass from Gmu. For directly supplied pole masses,
use plain `SMEFTInput` for both points. For cross sections, build the
four FA/SW objects, matrix and `DifferentialCrossSection` separately for each
input, with matching species, kinematics, units and SM template arguments.
Subtract the resulting cross sections.

### Converting supplied amplitudes

For lower-level work, `<core/tools.h>` converts six amplitudes at the
same point into $d\sigma/d\cos\theta$. The order is `VV, AV, VA, AA, SS, PP`.
Set the last two entries to zero when scalar/pseudoscalar amplitudes are absent.

```cpp
#include <core/tools.h>

// V/A amplitudes at the same energy/angle; SS and PP vanish for this channel.
const std::array<griffin::Cplx,6> amplitudes = {{mVV, mAV, mVA, mAA, 0.0, 0.0}};
double sigmaPb = griffin::differentialCrossSectionFromAmplitudes(
    amplitudes, griffin::Fermion::ELE, griffin::Fermion::MUO,
    90.0*90.0, 0.5, 0.38937966e9);
```

The converter applies the angular square, color factor and unit conversion
to the supplied amplitudes. It accepts charged-lepton
beams into different charged leptons, neutrinos or $u,d,s,c,b$, and
quark–antiquark beams into charged leptons or neutrinos, with massless external
kinematics. Color factors are 1 for lepton-to-lepton, 3 for lepton-to-quark
and 1/3 for quark-to-lepton. It also accepts identical charged leptons,
including Bhabha as described below. Neutrino beams and four-quark channels
are rejected. Unlike the matrix wrapper, the converter accepts complete
supplied amplitudes for a same-generation charged-lepton–neutrino process.
Require finite inputs, $s>0$, $-1\leq\cos\theta\leq1$ and a positive unit factor.
See [scope and limitations](#scope-and-limitations) for angular and pole restrictions.

The [SMEFT scattering example](../examples/smeft_xsc.cc) prints the complex
SMEFT amplitudes and uses this converter for each process at $\sqrt{s}=120$ GeV,
$\cos\theta=0.2$ and $\Lambda=1000$ GeV. All three processes share one
SMEFT input with four nonzero Wilson coefficients. `Cphie[11]` shifts the
right-handed $Zee$ coupling in both electron-positron processes.
For each process, the program first computes the SM rate with all coefficients
zero, then the SMEFT rate at the same supplied W mass.
The common choices are LO, NLO pole inputs with tree background, and
`mat_SMNNLO` with NNLO+ pole inputs and NLO background.

| Process | Coefficients contributing to this process | Additional SM choices |
|---|---|---|
| $e^+e^-\to b\bar b$ | `Clq1[1133] = 0.01`, `Cphie[11] = 0.01` | `mat_SMaas` |
| $e^+e^-\to e^+e^-$ | `Cle[1111] = 0.02`, `Cphie[11] = 0.01` | None |
| $u\bar u\to\mu^+\mu^-$ | `Clq3[2211] = 0.01` | `mat_SMaas`, `mat_SMNNLO2` |

In `eft.set(Clq3, 2,2, 1,1, 0.01)`, the last argument is the dimensionless
coefficient. The preceding four integers are generation indices in operator
order. For both `Clq1` and `Clq3`, the lepton current comes first. The pair
`2,2` selects muons and `1,1` selects first-generation quarks, even when the
quarks are the incoming particles. The matrix calculation applies $1/\Lambda^2$.

### SM Bhabha scattering

For $\ell^-\ell^+\to\ell^-\ell^+$ with $\ell=e,\mu,\tau$, use the same
flavor for both matrix arguments and both form factors. Use `matel` for a
tree-level background or `mat_SMNNLO` for an NLO background, including the
t-channel corrections. `DifferentialCrossSection` evaluates `SCA,SCA` and
`PSC,PSC` in addition to the four V/A channels. In this electron example,
replace every `ELE` with `MUO` or `TAU` to change the lepton.

```cpp
#include <core/tools.h>
#include <sm/EWPOZ2.h>
#include <sm/SMval.h>
#include <sm/xscnnlo.h>

using namespace griffin;

// input is a filled SMval; keep it and the form factors alive.
FA_SMNNLO fa(ELE,input);
SW_SMNNLO sw(ELE,input);
mat_SMNNLO matrix(ELE,ELE,VEC,VEC,fa,fa,sw,sw,120.0*120.0,0.5,input);
DifferentialCrossSection<mat_SMNNLO> bhabha(matrix,0.38937966e9);
double dsigmaDcosThetaPb = bhabha.result();
```

For massless external leptons and unpolarized beams, let $c=\cos\theta$,
where $\theta$ is the angle between the incoming and outgoing $\ell^-$.
The full square is

$$
\begin{aligned}
\frac{d\sigma}{dc}
&=\frac{s}{32\pi}\Big[
(1+c^2)(|M_{VV}|^2+|M_{AV}|^2+|M_{VA}|^2+|M_{AA}|^2)\\
&\qquad+4c\,\operatorname{Re}(M_{VV}M_{AA}^*+M_{VA}M_{AV}^*)\\
&\qquad+|M_{SS}|^2+|M_{PP}|^2\Big].
\end{aligned}
$$

The scalar/pseudoscalar terms have no mutual or V/A interference in this
massless, unpolarized spin sum. The coefficients already contain the
rearranged t-channel contributions, including those in the V/A channels.
Do not add a separate t-channel square. The color factor is one, with no
extra $1/2$ because the outgoing $\ell^-$ and $\ell^+$ are distinguishable.

When supplying coefficients directly, fill all six entries.

```cpp
using namespace std;

const array<Cplx,6> amplitudes = {{mVV,mAV,mVA,mAA,mSS,mPP}};
double sigmaPb = differentialCrossSectionFromAmplitudes(
    amplitudes,ELE,ELE,120.0*120.0,0.5,0.38937966e9);
```

The wrapper evaluates four currents for distinct species and fills SS and PP
with zero. For identical charged leptons it evaluates all six. It rejects the
forward Bhabha point $c=1$ before calling the singular t-channel kernels.
The low-level converter can square finite supplied coefficients at either
endpoint. The physical forward divergence remains.
`mat_SMaas` and `mat_SMNNLO2` reject
identical species, including when selected in `matsmeft`.

The [SM scattering example](../examples/sm_xsc.cc) prints all six
`mat_SMNNLO` amplitudes for Bhabha scattering and passes them to
`differentialCrossSectionFromAmplitudes`.

### SMEFT Bhabha scattering

Both `matsmeft<matel>` and `matsmeft<mat_SMNNLO>` include s- and t-channel
exchange for all three elastic charged-lepton channels. The first uses a
tree-level SM background and the second uses an NLO SM background. Both
use tree-level dimension-six corrections.

Use the same flavor for the matrix and form factors. For generation $i$,
the contacts use `Cll[iiii]`, `Cee[iiii]` and `Cle[iiii]`. The flavor-dependent
Z vertex shifts use `Cphil1[ii]`, `Cphil3[ii]` and `Cphie[ii]`.

| Matrix flavors | Generation $i$ | Contact indices | Vertex indices |
|---|---:|---|---|
| `ELE,ELE` | 1 | `1111` | `11` |
| `MUO,MUO` | 2 | `2222` | `22` |
| `TAU,TAU` | 3 | `3333` | `33` |

This tree-level example uses electrons. To switch to muons or taus, change
both `lepton` and `i` according to the table.

```cpp
SMEFTval point;
point.set(al, 1.0/137.03599976);
point.set(MW, 80.377);
point.set(GamW, 2.085);
point.set(MZ, 91.1876);
point.set(GamZ, 2.4952);
point.setLambdaGeV(1000.0);
const Fermion lepton = ELE;
const int i = 1;
point.set(Cle,i,i,i,i,0.020);
point.set(Cphie,i,i,0.010);
FA_smeft<FA_SMLO> fa(lepton,point);
SW_smeft<SW_SMLO> sw(lepton,point);
matsmeft<matel> matrix(lepton,lepton,VEC,VEC,fa,fa,sw,sw,120.0*120.0,0.2,point);
DifferentialCrossSection<decltype(matrix)> sigma(matrix,0.38937966e9);
double dsigmaDcosThetaPb = sigma.result();
```

`matrix.result()` gives the selected VV amplitude. `sigma.result()` evaluates
all six currents and applies the same angular square as in the SM. The
[scattering example](../examples/smeft_xsc.cc) also sets `Clq1[1133]` and
`Clq3[2211]`, which do not contribute to Bhabha scattering. With these inputs the
LO rate changes from 22.3281 pb at zero coefficients to 22.2803 pb at $\sqrt{s}=120$ GeV and
$\cos\theta=0.2$. Avoid
$\cos\theta=1$, where the massless photon exchange diverges.

For the selected current, `matrix.coeff4f()` gives the constant contact.
`matrix.resoffZ6() - matrix.coeff4f()` isolates the direct t-channel Z
shift. The supplied FA and SW already include the s-channel shift.
`matrix.result()` includes all three effects. See the
[Bhabha matching equations](SMEFT_IMPLEMENTATION.md#charged-lepton-bhabha-matching)
for the current projections.

## SM accuracy and public class names

The public template parameters select independent SM ingredients.

| Object | SM choices |
|---|---|
| `dr_smeft<SMDeltaR>` | `dr_SMLO`, `dr_SMNLO`, `dr_SMNNLO` (default) |
| `FA_smeft<SMFA>` | `FA_SMLO`, `FA_SMNLO`, `FA_SMNNLO` (default) |
| `SW_smeft<SMSW>` | `SW_SMLO`, `SW_SMNLO`, `SW_SMNNLO` (default) |
| `FV_smeft<SMFV>` | `FV_SMLO`, `FV_SMNLO`, `FV_SMNNLO` (default), with matching FA/SW |
| `matsmeft<SMMatrix>` | `matel`, `mat_SMNNLO` (default), `mat_SMaas`, `mat_SMNNLO2` with restrictions below |

`mat_SMNLO` is an alias of `matel`. With NLO FA/SW it supplies NLO pole inputs
and a tree-level regular background. `mat_SMNNLO` adds the NNLO pole
construction and NLO background. `mat_SMaas` adds selected mixed EW–QCD terms.
The `SMNNLO` FA/SW and Delta-r names contain selected higher-loop terms, hence
NNLO+. These names do not describe a uniform complete order for every
amplitude component.
Ordinary SM calculations can use their existing SM classes and the same
`DifferentialCrossSection` class without constructing any SMEFT object.

### Upstream v1.2 SM amplitude

Direct SM callers can use `mat_SMNNLO2` from `<sm/xscnnlo2.h>`.
It inherits typed `Fermion` and `Current` constructors. See
[sm_xsc.cc](../examples/sm_xsc.cc) for borrowed FA/SW inputs.
The conversion function above accepts its V/A amplitudes with zero SS and PP
entries. Numeric-value construction owns its fixed form factors.
Object-based construction borrows
them. Keep the SM input and any borrowed form factors alive while using the
matrix element.

The SM scattering example uses `mat_SMNNLO2` for $e^+e^-\to\mu^+\mu^-$
and $u\bar u\to\mu^+\mu^-$, and `mat_SMNNLO` for $e^+e^-\to e^+e^-$.
It prints the complex amplitudes and the unpolarized
$d\sigma/d\cos\theta$ in pb at $\sqrt{s}=120$ GeV and $\cos\theta=0.2$.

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

Supply strictly positive masses for every charged fermion, including
`ME`, `MM`, `ML`, `MU`, `MD`, `MS`, `MC`, `MB` and `MT`. `resvpol()`
takes their logarithms even for massless external kinematics.
Use the masses in [sm_xsc.cc](../examples/sm_xsc.cc) as an example.
The same restrictions apply to `matsmeft<mat_SMNNLO2>`.

### Public headers and implementation

Use `<SMEFT.h>` for ordinary SMEFT work. Include `<smeft/ff0_smeft.h>`
separately for the direct Z vertex helpers.

`InputPar`, `Fermion` and `Current` are ordinary int-backed enums declared
directly in `griffin`. Qualified names such as `Current::VEC` and familiar
short names such as `VEC` denote the same enumerators and work with the typed
constructors. Use the appropriate enum for each argument. Some input
accessors, setters and free functions also accept integers. `Generation`
is a scoped enum. Pole and running-width keys have distinct meanings
independent of header order.

## Error handling

Catch `std::exception` at the application boundary and report `what()`.
The examples omit exception handlers for brevity.

| Operation | Exception |
|---|---|
| Invalid SM setter index or generation outside 1–3 | `std::out_of_range` |
| Reading an invalid, unset or nonfinite SM input | `std::invalid_argument` |
| Setting a nonpositive or nonfinite scale | `std::invalid_argument` |
| Reading an unset scale | `std::logic_error` |
| Nonphysical W mass or width solution | `std::domain_error` |
| Exceeding the W-mass iteration limit | `std::runtime_error` |

Supply complete, finite inputs before evaluation. Construction and
rebinding of observables do not check every numerical parameter.
`FA_smeft` and the FV built from it can return nonpositive values.
`matsmeft::result()` rejects nonpositive FA for the pole construction.
`DifferentialCrossSection::result()` rejects a nonfinite final rate.
Check the results of direct form-factor and matrix calls and the low-level
amplitude converter for finiteness yourself.

## Scope and limitations

- **SMEFT order.** The library uses real coefficients and tree-level
  dimension-six vertex and contact corrections. It omits SMEFT loop
  corrections, coefficient running and dimension-eight matching.
  It calculates the W mass in the $G_\mu$ scheme without exposing a
  separate finite SMEFT $\Delta r$ observable.
- **Channels.** Follow the [partonic restrictions](#partonic-neutral-current-amplitudes).
  SMEFT supports identical species and SS/PP only for
  [elastic charged-lepton scattering](#smeft-bhabha-scattering)
  with `matel` or `mat_SMNNLO`. `mat_SMaas` and `mat_SMNNLO2`
  exclude identical species. `mat_SMNNLO2` additionally excludes bottom
  quarks and neutrinos in the full amplitude and off-resonance background.
  Its inherited `coeffS()` omits those additional sectors.
- **Rates.** Cross sections describe unpolarized two-body scattering
  with massless external fermions. They exclude neutrino beams, beam
  polarization, PDF and ISR convolution, real-radiation integration,
  fragmentation and detector cuts. Color multiplicity alone gives no
  inclusive QCD correction.
- **Angles.** Supply finite $s>0$ and $-1\leq\cos\theta\leq1$.
  The cross-section interfaces check these bounds. Direct matrix calls
  rely on the caller. Tree-level distinct-species processes permit both
  endpoints. For loop boxes choose $-1<\cos\theta<1$ unless you supply
  analytic endpoint limits. Avoid the Bhabha forward pole.
- **Exact Z pole.** Use the pole key `MZc` in $s=M_Z^2$. At valid angles
  the tree and default `mat_SMNNLO` calculations are finite there.
  **Avoid this point for `mat_SMaas` and `mat_SMNNLO2`**, including
  their SMEFT wrappers. The mixed background contains real-pole divisions
  that require an analytic limit. A finite numerical result there can be
  unreliable. Pole electroweak observables remain available.
- **Interpolation.** Near the pole, `mat_SMNNLO2::resoffZfb()`
  interpolates inside $|1-s/M_Z^2|<10^{-5}$ using endpoints
  $M_Z^2(1\pm1.1\times10^{-5})$. The box function uses the matrix's
  stored $s$ at both endpoints. Precision and smooth derivatives across
  interpolation boundaries and accuracy outside the grids are unverified.
