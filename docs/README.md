<!--
File: README.md
Purpose: Route readers to the current guides and historical evidence.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-12-05
-->

# Documentation

Start with the [build instructions](../README.md), `<griffin/SMEFT.h>` and
the [SMEFT example](../examples/smeft_example.cc).

`SMEFTInput` inherits `inval` and holds SM and Wilson inputs together;
`SMEFTval` converts supplied running-width W/Z masses and widths to pole values;
`SMEFTvalGmu` derives Gmu masses through the usual input `compute()` hook.
Plain `SMEFTInput` keeps supplied pole values. `InputPoint<SMDeltaR>` selects
the Gmu Delta-r precision, without scheme or solver-options arguments.
Public `FA_smeft`, `SW_smeft` and `matsmeft` templates borrow that unified
input and expose the SM-style `result()` workflow. A separate `DifferentialCrossSection` works with SM and
SMEFT matrix elements. See the [precision example](../examples/smeft_precision_example.cc)
for selecting FA/SW, matrix-element and Gmu Delta-r implementations.
For a short introduction, see the
[form-factor choices](USER_GUIDE.md#selecting-sm-form-factors) and the
[form-factor precision test](../examples/smeft_form_factors.cc).
The [matrix-element comparison](../examples/smeft_matrix_elements.cc) shows
all four complex V/A amplitudes from LO through the explicit `NNLO2` option.
The [partonic amplitude guide](USER_GUIDE.md#partonic-neutral-current-amplitudes)
and [contact-channel example](../examples/smeft_contact_channels.cc) cover
light-quark annihilation into charged leptons and supported neutrino amplitudes.
Cross-section helpers also provide partonic Drell–Yan rates with initial-color
averaging and [SM Bhabha scattering](USER_GUIDE.md#sm-bhabha-scattering) with
six amplitudes. Final-state neutrinos use the same angular square; neutrino
beams and SMEFT Bhabha remain unsupported;
same-generation
charged-lepton–neutrino pairs remain contact-only in the supplied matrix
kernels because t-channel W is absent. Complete externally supplied amplitudes
for those pairs can be squared with the low-level converter.
`matsmeft<>` defaults to `mat_SMNNLO`; `mat_SMaas` is an explicit selection.
The former `SMEFTCalculator` interface has been removed. See the
[migration notes](MIGRATION.md#replacing-smeftcalculator) for direct replacements
and independent zero-coefficient comparisons.
Wilson coefficients now use the same `set`/`get` names as SM inputs, with
scoped identifiers selecting zero-, two- or four-index coefficients. See the
[Wilson API migration](MIGRATION.md#wilson-coefficient-setget-api).
The imported `mat_SMNNLO2` class is available separately for direct SM use.
For older SM programs, [label and include compatibility](MIGRATION.md#older-sm-callers)
explains the ordinary enums, typed constructor arguments and flat-header
search paths. Rebuild callers after the label type namespace change; no label
macros or separate compatibility target are introduced.
Read the [current numerical pole limits](KNOWN_ISSUES.md#1-corrected-mixed-background-and-remaining-pole-restriction)
before using either calculation for a lineshape study.

| Your question | Document |
|---|---|
| How do I supply inputs, run a scan and read results? | [User guide](USER_GUIDE.md) |
| What are the coefficient conventions and exact formulas? | [SMEFT implementation](SMEFT_IMPLEMENTATION.md) |
| How do the classes, lifetimes and directories fit together? | [Architecture](ARCHITECTURE.md) |
| What owns memory, which leaks were fixed, and how was that checked? | [Memory and ownership report](reports/MEMORY_OWNERSHIP_REPORT.md) |
| How are SMEFT form factors constructed and SM precision classes selected? | [Form-factor report](reports/SMEFT_FORM_FACTORS_REPORT.md) |
| Which processes and kinematics are unsupported? | [Known limitations](KNOWN_ISSUES.md) |
| How do external users update an existing program? | [Migration guide](MIGRATION.md) |
| What is tested, and how can I run it? | [Testing](../README.md#testing) |

[Historical records](history/README.md) preserve earlier comparisons and
development checks. Their old APIs, linear prescriptions and benchmark
numbers describe earlier implementations; use the guides above for the
current interfaces. The historical Jackson `mat_SMNNLO` baseline and the
explicit `mat_SMaas`/upstream-reference checks remain distinct; their frozen
fixtures do not change with the public matrix default.
