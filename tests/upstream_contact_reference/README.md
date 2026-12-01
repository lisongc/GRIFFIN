# Frozen Jackson contact reference

`r4fSMEFT.in` preserves Jackson Wallace's `r4fSMEFT()` function from
[`ffSMEFT0.in`, lines 90–243](https://github.com/lisongc/GRIFFIN/blob/a25076d9cdcbe5171cd73e32d4f1656ee82174e8/ffSMEFT0.in#L90-L243),
commit [`a25076d9cdcbe5171cd73e32d4f1656ee82174e8`](https://github.com/lisongc/GRIFFIN/commit/a25076d9cdcbe5171cd73e32d4f1656ee82174e8)
on `lisongc/GRIFFIN`'s `jackson_smeft` branch. It was retrieved on
2026-12-01. The function is unmodified except for CRLF-to-LF normalization.
Its original warnings and unsupported branches are retained, but not used
as reference predictions.

[`test_upstream_contacts.cc`](../test_upstream_contacts.cc) compiles this
frozen function in a separate namespace with a minimal raw input adapter.
It does not download anything at build or test time and does not use the
merged matching implementation to generate expected amplitudes.

The test compares 812 coefficient inputs: all 810 individual entries of
the ten four-index tensors, a dense tensor with different signed entries,
and the zero input. Each input is checked for all 90 supported ordered
species pairs, four V/A projections, and Lambda = 246, 1000, 2000 GeV:
**876,960 amplitude comparisons**. The upstream function hardcodes
Lambda = 246 GeV, so its result is rescaled by 246²/Lambda².

The raw-to-canonical conversion sums each *distinct* tuple in an operator
orbit before one local setter call:

- Cll: `(p,r,s,t)` and `(s,t,p,r)`.
- Cee: `(p,r,s,t)`, `(s,t,p,r)`, `(p,t,s,r)`, `(s,r,p,t)`.
- Other tensors: independent raw entries.

A set removes duplicate tuples when indices coincide. This preserves the
physical factor two for same-generation charged-lepton–neutrino Cll
components without double-counting alias assignments. The local setters
overwrite equivalent labels, so only one orbit representative is assigned.

The tolerance is `1e-20 + 3e-13 * abs(expected)` in GeV⁻².
Nonfinite reference or merged amplitudes fail explicitly.

Coverage includes distinct charged leptons, charged leptons and neutrinos,
distinct neutrinos, and lepton–quark pairs in both directions. Identical
species, four-quark processes, top, scalar/pseudoscalar/tensor structures,
and external flavor-changing pairs are excluded. Their local rejection
cases and invalid external labels are checked separately in
`test_contact_amplitudes`; tensor currents and external flavor-changing
pairs are not representable in the current API.
This regression establishes equivalence of contact matching after
normalization conversion, not the validity of complete scattering
predictions, electroweak loops or neutrino/quark-beam cross sections.

Run from the repository root with a configured `build` directory:

```sh
cmake --build build --target test_upstream_contacts
ctest --test-dir build -R '^test_upstream_contacts$' --output-on-failure
```

Update this frozen source only against an explicitly reviewed upstream
commit, not merely to make a failing comparison pass.
