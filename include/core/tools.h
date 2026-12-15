/*
  File: tools.h
  Purpose: Declare decay-width utilities and conversion of supplied amplitudes
           into a differential cross section.
  Original utility declarations: GRIFFIN contributors; see src/core/tools.cc.
  Integration contributors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-15
*/

#ifndef GRIFFIN_CORE_TOOLS_H
#define GRIFFIN_CORE_TOOLS_H

/* tools.h: header file for tools.cc */

#include <array>
#include <cmath>
#include <stdexcept>

#include "core/classes.h"

namespace griffin {

using namespace std;

#define COMPPOLESCHEME  0
#define RUNWIDTHSCHEME  1

// Convert six supplied matrix elements, ordered VV, AV, VA, AA, SS, PP, into
// unpolarized d sigma / d cos(theta) for massless external fermions.
// Set absent contributions to zero (SS=PP=0 for ordinary V/A annihilation).
// Supports charged-lepton annihilation to lepton or u,d,s,c,b quark pairs,
// and neutral-current q qbar -> lepton pairs, including final-state neutrinos.
// Also supports identical charged leptons (Bhabha).
// Includes final-color sums and initial-color averages (factors 1, 3 or 1/3).
// Four-quark channels and neutrino beams are rejected; neutrino beams need a
// different initial-spin average. Final neutrinos require no extra spin factor.
// cosTheta is measured from the incoming fermion (quark for Drell-Yan) to the
// outgoing fermion. This is a partonic result without PDFs.
// This is only the angular square: it neither constructs amplitudes nor adds
// SM/SMEFT corrections. The input amplitudes must use GRIFFIN's normalization.
// s is in GeV^2; output is GeV^-2 by default (unitConversion=0.38937966e9 for pb).
// Requires finite s>0, -1<=cosTheta<=1 and unitConversion>0. Whether the
// amplitudes themselves are valid at a given energy/angle is the caller's
// responsibility; this utility does not repair near-pole/collinear limits.
// In particular, same-generation charged-lepton/neutrino amplitudes must
// already contain their t-channel W contribution.
// For identical charged leptons the coefficients must already include
// the rearranged t-channel contributions.
// Adds |SS|^2+|PP|^2 to the angular square, with no extra symmetry factor.
double differentialCrossSectionFromAmplitudes(
    const array<Cplx,6>& amplitudes, Fermion initial, Fermion final,
    double invariantMassSquared, double cosTheta, double unitConversion = 1.0);

// Integer-label compatibility overload; forwards to the Fermion overload above.
inline double differentialCrossSectionFromAmplitudes(
    const array<Cplx,6>& amplitudes, int initial, int final,
    double invariantMassSquared, double cosTheta, double unitConversion = 1.0)
{
  return differentialCrossSectionFromAmplitudes(
      amplitudes,static_cast<Fermion>(initial),static_cast<Fermion>(final),
      invariantMassSquared,cosTheta,unitConversion);
}

// Shared by the public converter and matrix wrapper. The point check returns
// the color factor; the square assumes its kinematics have already been checked.
double validateCrossSectionPoint(Fermion initial, Fermion final,
                                double invariantMassSquared, double cosTheta);
void validateCrossSectionConversion(double conversion);
double squareCrossSectionAmplitudes(const array<Cplx,6>& amplitudes,
                                   double invariantMassSquared, double cosTheta,
                                   double unitConversion, double color);

// Compute amplitudes from a matrix and apply the same angular square as
// differentialCrossSectionFromAmplitudes(). Matrix must
// provide matel's result(), setform(), setkinvar() and kinematic getters.
// The matrix is copied, while any inputs/form factors it borrows remain
// borrowed and must outlive this object. Four currents are evaluated for
// distinct species, six for identical charged leptons, without changing the
// original matrix or this object's stored current selection. The chosen
// matrix must support the process. matel, mat_SMNNLO and their matsmeft
// wrappers support Bhabha scattering for all three charged leptons.
// mat_SMaas and mat_SMNNLO2 reject identical species.
// The forward Bhabha pole (cosTheta=1) is rejected before evaluating amplitudes.
// Same-generation charged-lepton/neutrino pairs are rejected because the
// available matrix classes do not include their t-channel W exchange.
template<typename Matrix>
class DifferentialCrossSection {
public:
  explicit DifferentialCrossSection(const Matrix& matrix,
                                    double unitConversion = 1.0)
    : matrix_(matrix), unitConversion_(unitConversion)
  {
    validateCrossSectionConversion(unitConversion_);
  }

  double result() const
  {
    const double color = validatePoint();
    Matrix matrix(matrix_);
    const Current initialCurrents[6] = {
      VEC, AXV, VEC, AXV, SCA, PSC
    };
    const Current finalCurrents[6] = {
      VEC, VEC, AXV, AXV, SCA, PSC
    };
    array<Cplx,6> amplitudes = {};
    const size_t count = matrix.initialFermion() == matrix.finalFermion() ? 6 : 4;
    for(size_t k = 0; k < count; ++k)
    {
      matrix.setform(initialCurrents[k],finalCurrents[k]);
      amplitudes[k] = matrix.result();
    }
    const double value = squareCrossSectionAmplitudes(
        amplitudes,matrix.invariantMassSquared(),matrix.cosTheta(),unitConversion_,color);
    if(!isfinite(value))
      throw domain_error("nonfinite differential cross section");
    return value;
  }

  void setkinvar(double invariantMassSquared, double cosTheta)
  { matrix_.setkinvar(invariantMassSquared,cosTheta); }

  void setUnitConversion(double conversion)
  {
    validateCrossSectionConversion(conversion);
    unitConversion_ = conversion;
  }

  double unitConversion() const { return unitConversion_; }
  const Matrix& matrix() const { return matrix_; }

private:
  double validatePoint() const
  {
    // Validate before entering the low-level matrix kernels. The conversion
    // factor was checked when stored, and the final square need not repeat it.
    const Fermion initial = matrix_.initialFermion(), final = matrix_.finalFermion();
    const double color = validateCrossSectionPoint(
        initial,final,matrix_.invariantMassSquared(),matrix_.cosTheta());
    if((initial == ELE && final == NUE) || (initial == MUO && final == NUM)
        || (initial == TAU && final == NUT))
      throw domain_error("same-generation charged-lepton/neutrino scattering requires t-channel W exchange");
    if(initial == final && matrix_.cosTheta() == 1.0)
      throw domain_error("massless Bhabha scattering has a forward t-channel pole");
    return color;
  }

  Matrix matrix_;
  double unitConversion_;
};

// Compute partial width for Z->ff using form factor objects provided, and
//  additionally including final-state QCD/QED corrections
// Note: partzwidth will modify the FA and FV objects passed to it,
//        by setting the fermion type and input
// type: fermion type f
// scheme: definition of the output value for the width,
//          can take values COMPPOLESCHEME (for complex-pole scheme)
//          or RUNWIDTHSCHEME (for the running-width scheme)
double partzwidth(FA_SMLO& fa, FV_SMLO& fv, const Fermion type,
                  const inval& input, int scheme = COMPPOLESCHEME);

inline double partzwidth(FA_SMLO& fa, FV_SMLO& fv, int type,
                        const inval& input, int scheme = COMPPOLESCHEME)
{ return partzwidth(fa,fv,static_cast<Fermion>(type),input,scheme); }

// Compute total width for Z->ff using form factor objects provided
// Note: zwidth will modify the FA and FV objects passed to it,
//        by setting the fermion type and input
double zwidth(FA_SMLO& fa, FV_SMLO& fv, const inval& input,
	      int scheme = COMPPOLESCHEME);

} // namespace

#endif // GRIFFIN_CORE_TOOLS_H
