<!--
File: SMEFT_IMPLEMENTATION.md
Purpose: Document Wilson-coefficient conventions, matching and the finite SMEFT calculation.
Authors: Jackson Wallace and Lisong Chen
Last updated: 2026-12-22
-->

# SMEFT implementation and input conventions

GRIFFIN evaluates one set of Wilson coefficients at a time. The input
object determines the W mass. The form factors use that mass to shift the
Z pole residue. The matrix element adds local four-fermion terms and, for
[same-flavor charged-lepton scattering](#charged-lepton-bhabha-matching),
a crossed Z vertex correction. The cross section uses the full squared amplitude.

Use `<SMEFT.h>` and the `griffin` namespace for the public workflow.
The [user guide](USER_GUIDE.md) contains worked examples. The defaults
for each independent choice are

| Quantity | SMEFT class | Default SM calculation |
|---|---|---|
| W mass from $G_\mu$ | `SMEFTvalGmu` or `dr_smeft<>` | `dr_SMNNLO` |
| Axial form factor | `FA_smeft<>` | `FA_SMNNLO` |
| Effective weak mixing angle | `SW_smeft<>` | `SW_SMNNLO` |
| Vector form factor | `FV_smeft<>` | `FV_SMNNLO` |
| Matrix element | `matsmeft<>` | `mat_SMNNLO` |

## Operator normalization and scope

$$
\mathcal L_{\mathrm{SMEFT}}=\mathcal L_{\mathrm{SM}}
+\sum_i\frac{C_i}{\Lambda^2}Q_i.
$$

All Wilson coefficients are real and dimensionless. Supply $\Lambda$ in
GeV. The direct vertex and contact terms are tree-level dimension-six
insertions. They are linear in the coefficients at fixed resolved masses.
The finite mass solution, reconstruction of form factors and pole residues,
and full square retain nonlinear terms. This prescription omits SMEFT loop
corrections and does not constitute a complete dimension-eight calculation.
There is no running of the coefficients, matching between scales or
CP-odd sector.

To measure a finite shift, compute $O(C)-O(0)$ with the same SM selections
at both points. In the $G_\mu$ scheme, solve the W mass separately for
each point. Turning off direct terms while keeping $M_W(C)$ would retain
a mass shift in the reference calculation. See
[comparing with zero coefficients](USER_GUIDE.md#comparing-with-zero-coefficients).

## Input object and operator coverage

[`SMEFTInput`](../include/smeft/SMEFTInput.h) extends `inval`. It owns
the ordinary SM parameters, Wilson coefficients and scale. The overloads
of `set` and `get` distinguish the parameter types by their selectors.

| Category | Selector type | Coefficients |
|---|---|---|
| Bosonic | `SMEFTPar` | `CphiWB`, `CphiD` |
| Lepton currents | `Wilson2` | `Cphil1`, `Cphil3`, `Cphie` |
| Quark currents | `Wilson2` | `Cphiq1`, `Cphiq3`, `Cphiu`, `Cphid` |
| Four-fermion | `Wilson4` | `Cll`, `Clq1`, `Clq3`, `Clu`, `Cld`, `Cqe`, `Ceu`, `Ced`, `Cle`, `Cee` |

The following example sets only coefficient data. Use a complete SM input
for form factors or full matrix elements.

```cpp
using namespace griffin;
SMEFTInput point;
point.setLambdaGeV(1000.0);
point.set(SMEFTPar::CphiWB, 0.010);
point.set(Wilson2::Cphil3, 1, 1, 0.003);
point.set(Wilson4::Cll, 1, 2, 2, 1, 0.008);
double c = point.get(Cll, 1, 2, 2, 1);  // 0.008
double reverse = point.get(Cll, 2, 1, 1, 2);  // 0.0 until set
```

Short names such as `Cphil3` have the same selector type as
`Wilson2::Cphil3`. For flavor indices use integers `1`, `2`, `3` or the
corresponding `Generation::first`, `Generation::second`, `Generation::third`.
For a tensor $C^{prst}$, $p,r$ label the first bilinear and $s,t$ the second.
The API accepts all $3^2$ and $3^4$ tuples. Only the combinations below
contribute to the implemented flavor-diagonal processes. The raw `set`
overloads impose no Hermiticity or flavor ansatz. For independent real
four-fermion coefficients use [`setIndependent` and `getIndependent`](#independent-four-fermion-coefficients).

Coefficients default to zero. `clearWilsonCoefficients()` resets them
and preserves $\Lambda$. The scale has no default, even at the SM point.
`setLambdaGeV()` requires a finite positive value. Invalid flavor labels or
selectors throw `std::out_of_range`. Supply finite coefficient values.

## Four-lepton flavor indices

[Coefficient storage](../src/smeft/SMEFTInput.cc) keeps a separate value
for every ordered flavor tuple of `Cll` and `Cee`. Each `set` replaces only
the specified entry. The [contact calculation](#local-four-fermion-matching)
adds the contributions of equivalent operators using the identities

$$
Q_{ll}^{prst}=Q_{ll}^{stpr},
\qquad
Q_{ee}^{prst}=Q_{ee}^{stpr}=Q_{ee}^{ptsr}=Q_{ee}^{srpt}.
$$

The first identity exchanges two currents. For `Cee` a same-chirality Fierz
identity gives two additional permutations. The weak-doublet contractions
of `Cll` remain independent. See the [Warsaw-basis operator definitions](https://arxiv.org/abs/1008.4884).

| Electron–muon operator | Entries added in matching |
|---|---|
| `Cll`, direct contraction | `1122`, `2211` |
| `Cll`, exchanged contraction | `1221`, `2112` |
| `Cee` | `1122`, `2211`, `1221`, `2112` |

For a full tensor, use `set` for each entry as given. If
$C_{ll}^{1122}=C_{ll}^{2211}=x$, the direct contraction contributes $2x$.
If all four listed $C_{ee}$ entries equal $y$, they contribute $4y$.
The two `Cll` rows enter the $e^+e^-\to\mu^+\mu^-$ contact through their
sum. Only the direct row enters $e^+e^-\to\nu_\mu\bar\nu_\mu$, and only
the exchanged row enters [muon decay](#finite-w-mass-from-muon-decay).
For $i=j$ there is only one tuple $iiii$. The
[Bhabha formulas](#four-lepton-contact-and-crossed-z-exchange) already
include its contraction factors.

For distinct charged leptons, `Cle[iijj]` and `Cle[jjii]` select different
chiralities. The calculation omits the crossed `Cle[ijji]` and `Cle[jiij]`
terms for $i\ne j$.

### Independent four-fermion coefficients

Use `setIndependent(coefficient, p, r, s, t, total)` for one real `Wilson4`
coefficient. The four indices can be all `int` or all `Generation`.
The setter divides `total` equally among the **distinct** index tuples
representing the same operator. For the three rows above the divisors are
2, 2 and 4. The divisor is 1 for `iiii`, for `Cle` and for all
semileptonic operators. `Ceq[p,r,s,t]` always denotes `Cqe[s,t,p,r]`.

For real coefficients, Hermiticity requires $C^{rpts}=C^{prst}$. If the
conjugate operator belongs to a different equivalence class, it receives
the same full total, split among its own equivalent tuples. For example,
`setIndependent(Cll, 1, 1, 1, 2, x)` writes $x/2$ to each of `1112` and
`1211` and $x/2$ to each of `1121` and `2111`. If the conjugate is already
in the original class, as for `Cll[1221]`, the class receives the total
only once.

Fit a single representative for each operator–conjugate pair. A later
`setIndependent` through any representative replaces all those entries.
`get` always reads one stored value. A subsequent raw `set` changes only
the specified entry and can break the symmetry.

The `const` method `getIndependent(coefficient, p, r, s, t)` accepts a
`Wilson4` and four `int` or four `Generation` indices. It returns a `double`
by summing each distinct ordering of that operator once. It uses the
current entries as stored, without inferring or repairing missing values.
A distinct Hermitian conjugate is excluded from the sum and no averaging
is applied. For `Cll`, querying `1221` sums `1221` and `2112`. Querying
`1122` sums `1122` and `2211` separately. See
[`smeft_input.cc`](../examples/smeft_input.cc) for a comparison of both
input methods.

**Migrating from shared entries.** If your previous code treated the labels
in each row as aliases, retain only the last value written per row to
reproduce the old prediction. For example, writing `Cll[1221] = 0.003`
and then `Cll[2112] = 0.008` used to leave a total of 0.008. The two
raw `set` calls now give 0.011. To keep the total at 0.008, use
`setIndependent(Cll, 1, 2, 2, 1, 0.008)`.

## Input scheme and mass treatment

Throughout the equations $M_W,M_Z,\Gamma_W,\Gamma_Z$ denote the pole
parameters `MWc`, `MZc`, `GWc`, `GZc`. The slots `MW`, `MZ`, `GamW`,
`GamZ` hold running-width values. Use the input type that matches the
data you have.

| Input | Treatment of W and Z parameters |
|---|---|
| `SMEFTInput` | Supply pole parameters directly. Copying a populated `SMval` takes a snapshot. Later changes to running-width slots leave the pole values unchanged. |
| [`SMEFTval`](../include/smeft/SMEFTval.h) | Supply both running-width pairs. Each setter recomputes the pole values. An incomplete pair leaves the corresponding pole slots undefined. |
| [`SMEFTvalGmu` or `dr_smeft<SMDeltaR>`](../include/smeft/SMEFTvalG.h) | Supply $G_\mu$ and Z inputs. A running-width Z pair takes precedence. If either member is supplied, supply both. Otherwise provide pole Z inputs. The solver determines the W mass and width. |

For a running-width pair $(m,\gamma)$ the conversion is

$$
(M,\Gamma)=\frac{(m,\gamma)}{\sqrt{1+(\gamma/m)^2}}.
$$

### Finite W mass from muon decay

The [mass solver](../src/smeft/SMEFTvalG.cc) uses the tree-level SM
mixing angle to evaluate the matching term. Define

$$
k=\frac{\pi\alpha}{\sqrt{2}G_\mu M_Z^2},\qquad
c_0^2=\frac12+\sqrt{\frac14-k},\qquad s_0^2=1-c_0^2,
$$

$$
\Delta_\mu=C_{\phi l,11}^{(3)}+C_{\phi l,22}^{(3)}
-\frac12\left(C_{ll}^{1221}+C_{ll}^{2112}\right).
$$

The two entries contribute $-x$ if both equal $x$ and $-x/2$ if only
one equals $x$ and the other is zero. The dimension-six shift is

$$
\delta x_6=-\frac{k}{2\sqrt{1/4-k}}
\frac{1}{\sqrt{2}G_\mu\Lambda^2}
\left(2\frac{c_0}{s_0}C_{\phi WB}
+\frac{c_0^2}{2s_0^2}C_{\phi D}+\Delta_\mu\right).
$$

For `dr_smeft<dr_SMLO>` the solution is
$M_W^2=M_Z^2(c_0^2+\delta x_6)$. At higher orders the iteration starts at
$M_0^2=M_Z^2c_0^2$ and keeps the additive term **outside** the square root.

$$
M_{n+1}^2=M_Z^2\left[\frac12+
\sqrt{\frac14-k\bigl(1+\operatorname{Re}\Delta r_{\mathrm{SM}}(M_n)\bigr)}
+\delta x_6\right].
$$

`dr_smeft<dr_SMNLO>` selects one loop. `dr_smeft<>` and `SMEFTvalGmu`
select `dr_SMNNLO`. These choices are independent of the form factors
and matrix class. The solver keeps the last evaluated $M_n$ once
$\lvert M_{n+1}^2-M_n^2\rvert\leq 10^{-4}\,\mathrm{GeV}^2$. It rejects
a candidate outside $0<M_{n+1}^2<M_Z^2$ or failure to converge within
1000 iterations. All orders use the pole width

$$
\Gamma_W=0.3376186\,G_\mu M_W^3(1+0.2122066\,\alpha_s)
$$

and multiply both pole values by $\sqrt{1+(\Gamma_W/M_W)^2}$ for the
running-width slots.

The solver needs `al`, `MZc`, `Gmu`, `als` and $\Lambda$. Loop orders
also require `MH`, `MT`, `MB` and `Delal`. The Z propagator needs `GZc`
even when the mass equation alone does not. A default-constructed
`SMEFTvalGmu` accepts staged input. Construction from a `SMEFTInput`
requires an immediately solvable point. Subsequent SM, coefficient or
scale changes trigger recomputation. Missing inputs or a failed solve
leave the W slots undefined. The setter has already stored the new value
when the solve runs.

## Direct Z-fermion shifts

[`directZShift`](../src/smeft/ff0_smeft.cc) returns the vector and
axial shifts at the supplied $\alpha,M_W,M_Z$. Include
`<smeft/ff0_smeft.h>` when calling it directly. For a resolved
`SMEFTInput point` the call `directZShift(ELE, point, point)` reads both
the ordinary parameters and the Wilson coefficients from that point.
`directZVectorShift` and `directZAxialShift` return individual components.

Define the electric charge, mixing angle and electroweak scale at the
resolved masses by

$$
e=\sqrt{4\pi\alpha},\qquad c_W=\frac{M_W}{M_Z},\qquad
s_W^2=1-c_W^2,\qquad v^2=\frac{4M_W^2s_W^2}{e^2}.
$$

The vertex requires $\alpha>0$ and $0<M_W<M_Z$. For charge $Q$ and
weak isospin $T=I_3$, [`az0` and `vz0`](../src/core/classes.cc) give

$$
a_0=\frac{eT}{2s_Wc_W},\qquad
v_0=a_0(1-4\lvert Q\rvert s_W^2).
$$

For generation $i$, denote the diagonal current coefficients by
$C_1,C_3,C_R$. Each table entry uses indices `i,i`.

| External fermion | $C_1$ | $C_3$ | $C_R$ |
|---|---|---|---|
| $\nu_e,\nu_\mu,\nu_\tau$ | `Cphil1` | `Cphil3` | $0$ |
| $e,\mu,\tau$ | `Cphil1` | `Cphil3` | `Cphie` |
| $u,c$ | `Cphiq1` | `Cphiq3` | `Cphiu` |
| $d,s,b$ | `Cphiq1` | `Cphiq3` | `Cphid` |

With the common normalization factored out, the left- and right-handed
combinations are

$$
\begin{aligned}
H_L&=C_1-2T C_3-2T\frac{c_W}{s_W}C_{\phi WB}
+\frac{(T-Q)-(2T-Q)c_W^2}{2s_W^2}C_{\phi D},\\
H_R&=C_R-\frac{Q}{2}C_{\phi D}.
\end{aligned}
$$

The direct vertex shifts are

$$
\delta v=-\frac{ev^2}{4s_Wc_W\Lambda^2}(H_L+H_R),\qquad
\delta a=-\frac{ev^2}{4s_Wc_W\Lambda^2}(H_L-H_R).
$$

### Form factors

[`deltaFA_smeft` and `deltaSW_smeft`](../src/smeft/EWPO_smeft.cc)
implement the additive terms in

$$
\begin{aligned}
F_A^f&=F_{A,\mathrm{SM}}^f+2a_0\delta a,\\
s_{\mathrm{eff}}^{2,f}
&=s_{\mathrm{eff,SM}}^{2,f}
-\frac{1}{4\lvert Q\rvert}
\left(\frac{\delta v}{a_0}-\frac{v_0\delta a}{a_0^2}\right).
\end{aligned}
$$

Only charged fermions have a defined `SW_smeft::result()`. The axial
shift omits $(\delta a)^2$, and the weak angle uses the first-order
variation of the coupling ratio. In both terms the chosen SM contribution
and the shift use the same resolved $M_W$. The $G_\mu$ calculation keeps
the full dependence on $M_W(C)$ without adding a separate mass derivative.

[`FV_smeft`](../include/smeft/EWPO_smeft.h) owns matching SMEFT FA and SW
objects at the selected SM order. For a charged fermion it evaluates

$$
F_V^f=F_A^f\left[
(1-4\lvert Q\rvert\operatorname{Re}s_{\mathrm{eff}}^{2,f})^2+I_f^2
\right].
$$

At LO and NLO, $I_f=0$. The default [`FV_SMNNLO`](../src/sm/EWPOZ2.cc)
retains $I_f=(a_0\operatorname{Im}v_1-v_0\operatorname{Im}a_1)/a_0^2$
from the one-loop SM vertices. For neutrinos `FV_smeft` returns
$F_V^\nu=F_A^\nu$ directly, and the pole residue uses a vector-to-axial
ratio of one. Both avoid evaluating the neutrino weak angle. The width
utilities `partzwidth()` and `zwidth()` accept SMEFT FA and FV objects
and change their input and flavor during the calculation.

The [electroweak example](../examples/smeft_ewpo.cc) compares LO, NLO
and NNLO+ form factors for supplied and $G_\mu$-derived masses. In the
latter comparison each theory holds its own `dr_SMNNLO` solution fixed
as the form-factor order varies. NNLO+ includes selected higher-loop SM
terms. Changing the SM order leaves the direct matching formulas unchanged.

## Local four-fermion matching

[`griffin::coeff4f`](../src/smeft/xsc_smeft.cc) and the matrix accessor
`coeff4f()` return the local amplitude in $\mathrm{GeV}^{-2}$. They read
only the Wilson coefficients and $\Lambda$. For example, the following
calculation requires no form factors or kinematic inputs.

```cpp
using namespace griffin;
SMEFTInput coefficients;
coefficients.setLambdaGeV(1000.0);
coefficients.set(Clq3, 2, 2, 2, 2, 0.2);
Cplx vv = coeff4f(NUM, CQU, VEC, VEC, coefficients);  // +5e-8 GeV^-2
```

For distinct species, the table abbreviates $f_i\bar f_i\to f_j\bar f_j$
as $f_i\to f_j$. Here $\ell$ denotes a charged lepton, $u_j$ an up-type
quark and $d_j$ a down-type quark. The first chirality refers to the
initial state. For any $i,j$ define $D_{ij}=C_{ll}^{iijj}+C_{ll}^{jjii}$.
For $i\ne j$ define the left- and right-handed sums

$$
\begin{aligned}
L_{ij}&=D_{ij}+C_{ll}^{ijji}+C_{ll}^{jiij},\\
R_{ij}&=C_{ee}^{iijj}+C_{ee}^{jjii}+C_{ee}^{ijji}+C_{ee}^{jiij}.
\end{aligned}
$$

| Initial $\to$ final pair | $g_{LL}$ | $g_{LR}$ | $g_{RL}$ | $g_{RR}$ |
|---|---|---|---|---|
| $\ell_i\to\ell_j$, $i\ne j$ | $L_{ij}$ | $C_{le}^{iijj}$ | $C_{le}^{jjii}$ | $R_{ij}$ |
| $\nu_i\to\nu_j$, $i\ne j$ | $L_{ij}$ | $0$ | $0$ | $0$ |
| $\ell_i\to\nu_j$ | $D_{ij}$ | $0$ | $C_{le}^{jjii}$ | $0$ |
| $\ell_i\to u_j$ | $C_{lq}^{(1)iijj}-C_{lq}^{(3)iijj}$ | $C_{lu}^{iijj}$ | $C_{qe}^{jjii}$ | $C_{eu}^{iijj}$ |
| $\ell_i\to d_j$ | $C_{lq}^{(1)iijj}+C_{lq}^{(3)iijj}$ | $C_{ld}^{iijj}$ | $C_{qe}^{jjii}$ | $C_{ed}^{iijj}$ |
| $\nu_i\to u_j$ | $C_{lq}^{(1)iijj}+C_{lq}^{(3)iijj}$ | $C_{lu}^{iijj}$ | $0$ | $0$ |
| $\nu_i\to d_j$ | $C_{lq}^{(1)iijj}-C_{lq}^{(3)iijj}$ | $C_{ld}^{iijj}$ | $0$ | $0$ |

Reversing the initial/final pairs swaps $g_{LR}$ and $g_{RL}$ while keeping
$g_{LL}$ and $g_{RR}$. In semileptonic tensors the lepton/quark index order
stays fixed by the operator definition. In particular, a neutrino reverses
the charged-lepton sign of $C_{lq}^{(3)}$, and has no right-handed current.
For $\ell_i\to\nu_i$, $D_{ii}=2C_{ll}^{iiii}$ counts the two mixed
charged-lepton and neutrino terms in $Q_{ll}^{iiii}$.

The projection onto GRIFFIN's vector/axial convention is

$$
\begin{aligned}
4\Lambda^2\mathcal M^{4f}_{VV}&=g_{LL}+g_{LR}+g_{RL}+g_{RR},\\
4\Lambda^2\mathcal M^{4f}_{VA}&=g_{LL}-g_{LR}+g_{RL}-g_{RR},\\
4\Lambda^2\mathcal M^{4f}_{AV}&=g_{LL}+g_{LR}-g_{RL}-g_{RR},\\
4\Lambda^2\mathcal M^{4f}_{AA}&=g_{LL}-g_{LR}-g_{RL}+g_{RR}.
\end{aligned}
$$

The first current labels the initial state. For distinct species the full
`resoffZ6()` correction equals the local `coeff4f()`.

## Charged-lepton Bhabha matching

`matsmeft<matel>` and `matsmeft<mat_SMNNLO>` implement all six currents
for massless $\ell_i^-(p_1)\ell_i^+(p_2)\to\ell_i^-(p_3)\ell_i^+(p_4)$.
Choose the same charged lepton for both pairs and their form factors.
The generation $i$ fixes the direct vertex and contact indices.

| Lepton | Initial, final | $i$ | Contact indices | Vertex indices |
|---|---|---:|---|---|
| $e$ | `ELE,ELE` | 1 | `1111` | `11` |
| $\mu$ | `MUO,MUO` | 2 | `2222` | `22` |
| $\tau$ | `TAU,TAU` | 3 | `3333` | `33` |

The [muon-decay input](#finite-w-mass-from-muon-decay) always uses the
electron and muon generations.

Measure $\theta$ from the incoming to the outgoing negative lepton.
The invariants are

$$
s=(p_1+p_2)^2,\qquad t=(p_1-p_3)^2=-\frac{s}{2}(1-\cos\theta).
$$

The timelike Z propagator includes the pole width $\Gamma_Z$. The spacelike
Z propagator is real. The forward photon pole at $\cos\theta=1$ requires
an angular cut.

### Tree amplitudes and current convention

All three charged leptons have $T=-1/2$ and $Q=-1$. The
[tree couplings](#direct-z-fermion-shifts) therefore reduce to

$$
v_0=\frac{e(4s_W^2-1)}{4s_Wc_W},\qquad
a_0=-\frac{e}{4s_Wc_W}.
$$

With zero Wilson coefficients and the tree-level form factors
`FA_SMLO` and `SW_SMLO`, [`matel::result()`](../src/core/classes.cc)
combines photon and Z exchange in both channels.

$$
\begin{aligned}
\mathcal M^{\mathrm{SM}}_{VV}
&=\frac{e^2}{s}+\frac{v_0^2}{s-M_Z^2+iM_Z\Gamma_Z}
+\frac{e^2}{2t}+\frac{v_0^2+a_0^2}{2(t-M_Z^2)},\\[4pt]
\mathcal M^{\mathrm{SM}}_{AV}=\mathcal M^{\mathrm{SM}}_{VA}
&=v_0 a_0\left(\frac{1}{s-M_Z^2+iM_Z\Gamma_Z}+\frac{1}{t-M_Z^2}\right),\\[4pt]
\mathcal M^{\mathrm{SM}}_{AA}
&=\frac{a_0^2}{s-M_Z^2+iM_Z\Gamma_Z}
+\frac{e^2}{2t}+\frac{v_0^2+a_0^2}{2(t-M_Z^2)},\\[4pt]
\mathcal M^{\mathrm{SM}}_{SS}=\mathcal M^{\mathrm{SM}}_{PP}
&=\frac{e^2}{t}+\frac{v_0^2-a_0^2}{t-M_Z^2}.
\end{aligned}
$$

The first label selects the initial current, the second the final
current. Use the following array order for
`differentialCrossSectionFromAmplitudes()`.

| Index | Current pair | Matrix selection |
|---:|---|---|
| 0 | VV | `setform(VEC, VEC)` |
| 1 | AV | `setform(AXV, VEC)` |
| 2 | VA | `setform(VEC, AXV)` |
| 3 | AA | `setform(AXV, AXV)` |
| 4 | SS | `setform(SCA, SCA)` |
| 5 | PP | `setform(PSC, PSC)` |

### Four-lepton contact and crossed Z exchange

The [SMEFT matrix](../include/smeft/xsc_smeft.h) evaluates its parent
`SMMatrix::result()` at the same resolved masses and with the supplied
SMEFT form factors. This already includes the s-channel Z shift and the
SM crossed diagrams. [`resoffZ6()`](../src/smeft/xsc_smeft.cc) adds
exactly two terms to that result for each current pair $XY$.

$$
\begin{aligned}
\mathcal M_{XY}&=\mathcal M^{\mathrm{parent}}_{XY}+B_{6,XY},\\
B_{6,XY}&=\mathcal M^{4\ell}_{XY}+\delta\mathcal M^{t,Z}_{XY}.
\end{aligned}
$$

For $\ell_i$, the [vertex formulas](#direct-z-fermion-shifts) give

$$
\begin{aligned}
H_L^{\ell_i} &= C_{\phi l,ii}^{(1)}+C_{\phi l,ii}^{(3)}
+\frac{C_{\phi D}}{4s_W^2}+\frac{c_W}{s_W}C_{\phi WB},\\
H_R^{\ell_i} &= C_{\phi e,ii}+\frac12 C_{\phi D},\\
\delta v &= -\frac{ev^2}{4s_Wc_W\Lambda^2}(H_L^{\ell_i}+H_R^{\ell_i}),\\
\delta a &= -\frac{ev^2}{4s_Wc_W\Lambda^2}(H_L^{\ell_i}-H_R^{\ell_i}).
\end{aligned}
$$

The contact terms use `Cll`, `Cee` and `Cle` at the single index tuple
$(i,i,i,i)$. The t-channel correction comes from varying one Z vertex
at a time using $\delta v$ and $\delta a$ from
`directZShift(lepton, point, point)`, where `lepton` is `ELE`, `MUO` or
`TAU`. The photon term is unchanged.

Add the two entries in each row to obtain `resoffZ6()` for that current
pair. Both columns include their full normalization.

| Currents | Contact $\mathcal M^{4\ell}$ from `coeff4f()` | t-channel Z shift $\delta\mathcal M^{t,Z}$ |
|---|---|---|
| VV | $\dfrac{C_{ll}^{iiii}+C_{ee}^{iiii}+\tfrac12 C_{le}^{iiii}}{\Lambda^2}$ | $\dfrac{v_0\,\delta v+a_0\,\delta a}{t-M_Z^2}$ |
| AV, VA | $\dfrac{C_{ll}^{iiii}-C_{ee}^{iiii}}{\Lambda^2}$ | $\dfrac{a_0\,\delta v+v_0\,\delta a}{t-M_Z^2}$ |
| AA | $\dfrac{C_{ll}^{iiii}+C_{ee}^{iiii}-\tfrac12 C_{le}^{iiii}}{\Lambda^2}$ | $\dfrac{v_0\,\delta v+a_0\,\delta a}{t-M_Z^2}$ |
| SS, PP | $\dfrac{C_{le}^{iiii}}{\Lambda^2}$ | $\dfrac{2(v_0\,\delta v-a_0\,\delta a)}{t-M_Z^2}$ |

The contact terms include both direct and exchanged contractions.
For `Cee[iiii]`, the two assignments of identical bilinears and the sum of
direct and exchanged contractions give $4C_{ee}^{iiii}/\Lambda^2$
multiplying the right-handed current product. The two chiral projectors
supply a factor of $1/4$. This leaves $+C_{ee}^{iiii}/\Lambda^2$ in
VV and AA and $-C_{ee}^{iiii}/\Lambda^2$ in AV and VA.

The direct `Cle[iiii]` terms have opposite signs in VV and AA. The
crossed terms give the same stored coefficient $+C_{le}^{iiii}/\Lambda^2$
in SS and PP. To reconstruct the spinor amplitude, use
$V=\gamma^\mu$, $A=\gamma^\mu\gamma^5$, $S=1$, $P=\gamma^5$ in the
initial and final bilinears. With Lorentz contractions implicit, the
sign convention is

$$
\begin{aligned}
\mathcal A={}&\mathcal M_{VV} V_i V_f-\mathcal M_{AV} A_i V_f
-\mathcal M_{VA} V_i A_f+\mathcal M_{AA} A_i A_f\\
&-\mathcal M_{SS} S_i S_f+\mathcal M_{PP} P_i P_f.
\end{aligned}
$$

## Matrix assembly

[`matsmeft<SMMatrix>`](../include/smeft/xsc_smeft.h) adds `resoffZ6()`
once to the complete `SMMatrix::result()`. This preserves the extra
`mat_SMNNLO2::resvpol()` contribution for supported processes.
The following accessors expose components of the calculation. Adding them
to `result()` would double count contributions.

| Accessor | Meaning |
|---|---|
| `coeff4f()` | Constant contact, independent of form factors and kinematics |
| `coeffR()` | Parent pole residue constructed with the supplied form factors |
| `coeffS()` | Parent regular coefficient plus the constant contact |
| `coeffSp()` | Parent derivative coefficient, unchanged by a constant contact |
| `resoffZ6()` | Contact plus the direct crossed Z shift for Bhabha, contact alone otherwise |
| `resoffZ()` | Parent background plus `resoffZ6()` |

The parent calls its own nonvirtual background method. Consequently,
`result()` and `resoffZ()` each include the same explicit correction once.
`coeffS()` checks the process but omits the angle-dependent crossed
correction. For `mat_SMNNLO2` it inherits the lower-order SM coefficient,
so its evaluation alone cannot establish that the higher-order background
supports a process. The [prediction equations](USER_GUIDE.md#exact-prescription)
describe how the pole and background combine.

The matrix borrows four `const psobs&` form factors and a `const SMEFTInput&`.
Supply consistent FA and SW objects for each external species and the same
input. The matrix accepts SM, SMEFT, fixed or custom form factors without
checking their flavor or inserting direct shifts into them. The full
`result()` requires positive real FA values. A neutrino leg still needs
an SW object, but the pole calculation skips its evaluation.

Keep the input and form factors alive as long as any matrix or cross
section uses them. Updates to a borrowed point affect subsequent results.
Changes to a separate input from which the point was copied have no effect.
To change points, call `setinput(newPoint)` on every borrowed form factor
and the matrix, then recreate the cross section. Rebinding through the
`psobs` interface also requires a `SMEFTInput` or derived object.

## Partonic amplitude scope

`matsmeft::result()` provides neutral-current amplitudes for
$f_i\bar f_i\to f_j\bar f_j$ with massless external kinematics. There
are 84 ordered pairs of distinct species among the 11 supported fermions
when at least one pair is leptonic and same-generation charged-lepton
and neutrino combinations are excluded. The latter have a local contact
but require t-channel W exchange for a complete amplitude.

| SM matrix selection | SM content | Channels in `matsmeft::result()` |
|---|---|---|
| `matel` (also `mat_SMNLO`) | Supplied pole form factors and tree background | 84 distinct pairs and 3 same-flavor charged-lepton channels |
| `mat_SMNNLO` (default) | NNLO pole and NLO background | 84 distinct pairs and 3 same-flavor charged-lepton channels |
| `mat_SMaas` | Additional mixed electroweak–QCD terms | 84 distinct pairs |
| `mat_SMNNLO2` | Additional fermionic two-loop terms | 30 distinct pairs of charged leptons or a charged lepton and $u,d,s,c$ in either order |

All distinct pairs use VV, AV, VA and AA. The three same-flavor charged-lepton
channels also use SS and PP. Other identical species, four-quark processes,
external top quarks and flavor-changing external currents are unsupported. The partonic
[usage example](USER_GUIDE.md#partonic-neutral-current-amplitudes) shows
the distinction between matrix elements and normalized rates.

## Cross-section scope

[`DifferentialCrossSection<Matrix>`](../include/core/tools.h) stores a
copy of the matrix with its own energy, angle and current selection.
Use the wrapper's `setkinvar()` to scan kinematics. Its `result()`
evaluates four channels for distinct species and six for identical
charged leptons. It returns the unpolarized $d\sigma/d\cos\theta$ from
the full square, including SM–SMEFT interference, contact squares and
vertex–contact products.

[`differentialCrossSectionFromAmplitudes()`](../src/core/tools.cc)
applies the same angular square to six amplitudes in the order
`VV, AV, VA, AA, SS, PP`. Supply zeros for absent SS and PP contributions.
For Bhabha the amplitudes must already contain the crossed terms.
There is no extra symmetry factor. See the
[angular formula](USER_GUIDE.md#sm-bhabha-scattering).

| Incoming pair | Outgoing pair | Color factor |
|---|---|---:|
| Charged leptons | Charged leptons or neutrinos | 1 |
| Charged leptons | Quarks $u,d,s,c,b$ | 3 |
| Quarks $u,d,s,c,b$ | Charged leptons or neutrinos | 1/3 |

The factor $N_c(f)/N_c(i)$ sums final colors and averages initial colors.
For quark beams the angle runs from the incoming quark to the outgoing
fermion. Neutrino beams require a different spin average and are excluded.
The matrix wrapper also enforces its matrix's process restrictions and
rejects a charged lepton paired with its own neutrino. The low-level
converter can square complete supplied amplitudes for those pairs, including
the required W exchange. Hadronic Drell–Yan predictions additionally
require PDF convolution. Neither helper integrates real radiation.

### Numerical domain

- Both cross-section interfaces require finite $s>0$ in $\mathrm{GeV}^2$,
  $-1\leq\cos\theta\leq1$ and a finite positive unit conversion. The
  default returns $\mathrm{GeV}^{-2}$. Pass `0.38937966e9` for pb.
- The matrix wrapper rejects forward identical-lepton scattering and a
  nonfinite final rate. The low-level converter can square finite supplied
  amplitudes at either endpoint and leaves nonfinite results to its caller.
- Raw `matsmeft` objects rely on callers to supply valid kinematics.
  `matel` supports either angular endpoint for distinct species. Avoid both
  endpoints for loop boxes with logarithmic or collinear singularities.
- External kinematics are massless, but SM loop functions can require
  nonzero masses. Supply positive charged-fermion masses for `mat_SMNNLO2`.
  Its box interpolation uses the matrix's stored `s` in parts of
  `compboxfb(sval)`. See the [implementation](../src/sm/xscnnlo2.cc)
  when studying the interpolation region.
