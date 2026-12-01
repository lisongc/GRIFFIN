<!--
File: README.md
Purpose: Route readers to the current guides and historical evidence.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-12-01
-->

# Documentation

Start with the [build instructions](../README.md), `<griffin/SMEFT.h>` and
the [SMEFT example](../examples/smeft_example.cc).

`SMEFTInput` inherits `inval` and holds SM and Wilson inputs together;
`SMEFTvalGmu` derives Gmu masses through the usual input `compute()` hook;
plain `SMEFTInput` keeps directly supplied MW. `InputPoint<SMDeltaR>` selects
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
Cross-section helpers retain their charged-lepton-beam scope; same-generation
charged-lepton–neutrino pairs remain contact-only because t-channel W is absent.
`matsmeft<>` defaults to `mat_SMNNLO`; `mat_SMaas` is an explicit selection.
The former `SMEFTCalculator` interface has been removed. See the
[migration notes](MIGRATION.md#replacing-smeftcalculator) for direct replacements
and independent zero-coefficient comparisons.
The imported `mat_SMNNLO2` class is available separately for direct SM use.
For older SM programs, [label and include compatibility](MIGRATION.md#older-sm-callers)
explains the ordinary enum aliases, typed constructor arguments and flat-header
search paths. Rebuild callers after the label type namespace change; no label
macros or separate compatibility target are introduced.
Read the [current pole restrictions](KNOWN_ISSUES.md#1-corrected-mixed-background-and-remaining-pole-restriction)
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
