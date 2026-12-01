/*
  File: tools.h
  Purpose: Declare decay-width utilities and conversion of supplied amplitudes
           into a differential cross section.
  Original utility declarations: GRIFFIN contributors; see src/core/tools.cc.
  Integration contributors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-01
*/

#ifndef GRIFFIN_CORE_TOOLS_H
#define GRIFFIN_CORE_TOOLS_H

/* tools.h: header file for tools.cc */

#include <array>
#include <cmath>
#include <stdexcept>

#include "griffin/core/classes.h"

namespace griffin {

#define COMPPOLESCHEME  0
#define RUNWIDTHSCHEME  1

// Convert four supplied reduced amplitudes, ordered VV, AV, VA, AA, into
// unpolarized d sigma / d cos(theta) for massless external fermions.
// Supports charged-lepton annihilation to a different charged-lepton species
// or u,d,s,c,b quark pairs; includes the final-state color factor (1 or 3).
// Identical-species scattering and neutrino/quark beams are rejected, as are
// neutrino final states.
// This is only the angular square: it neither constructs amplitudes nor adds
// SM/SMEFT corrections. The input amplitudes must use GRIFFIN's normalization.
// s is in GeV^2; output is GeV^-2 by default (unitConversion=0.38937966e9 for pb).
// Requires finite s>0, -1<=cosTheta<=1 and unitConversion>0. Whether the
// amplitudes themselves are valid at a given energy/angle is the caller's
// responsibility; this utility does not repair near-pole/collinear limits.
double differentialCrossSectionFromAmplitudes(
    const std::array<Cplx,4>& amplitudes, Fermion initial, Fermion final,
    double invariantMassSquared, double cosTheta, double unitConversion = 1.0);

inline double differentialCrossSectionFromAmplitudes(
    const std::array<Cplx,4>& amplitudes, int initial, int final,
    double invariantMassSquared, double cosTheta, double unitConversion = 1.0)
{
  return differentialCrossSectionFromAmplitudes(
      amplitudes,static_cast<Fermion>(initial),static_cast<Fermion>(final),
      invariantMassSquared,cosTheta,unitConversion);
}

// The same result() workflow for SM and SMEFT cross sections. Matrix must
// provide matel's result(), setform(), setkinvar() and kinematic getters.
// The matrix is copied, while any inputs/form factors it borrows remain
// borrowed and must outlive this object. Evaluating the four currents never
// changes the original matrix or this object's stored current selection.
template<typename Matrix>
class DifferentialCrossSection {
public:
  explicit DifferentialCrossSection(const Matrix& matrix,
                                    double unitConversion = 1.0)
    : matrix_(matrix), unitConversion_(unitConversion)
  {
    validateConversion(unitConversion_);
  }

  double result() const
  {
    validatePoint();
    Matrix matrix(matrix_);
    const Current initialCurrents[4] = {
      Current::vector, Current::axial, Current::vector, Current::axial
    };
    const Current finalCurrents[4] = {
      Current::vector, Current::vector, Current::axial, Current::axial
    };
    std::array<Cplx,4> amplitudes;
    for(std::size_t k = 0; k < amplitudes.size(); ++k)
    {
      matrix.setform(initialCurrents[k],finalCurrents[k]);
      amplitudes[k] = matrix.result();
      if(!std::isfinite(real(amplitudes[k]))
          || !std::isfinite(imag(amplitudes[k])))
        throw std::domain_error("nonfinite cross-section amplitude");
    }
    const double value = differentialCrossSectionFromAmplitudes(
        amplitudes,matrix.initialFermion(),matrix.finalFermion(),
        matrix.invariantMassSquared(),matrix.cosTheta(),unitConversion_);
    if(!std::isfinite(value))
      throw std::domain_error("nonfinite differential cross section");
    return value;
  }

  void setkinvar(double invariantMassSquared, double cosTheta)
  { matrix_.setkinvar(invariantMassSquared,cosTheta); }

  void setUnitConversion(double conversion)
  {
    validateConversion(conversion);
    unitConversion_ = conversion;
  }

  double unitConversion() const { return unitConversion_; }
  const Matrix& matrix() const { return matrix_; }

private:
  static void validateConversion(double conversion)
  {
    if(!std::isfinite(conversion))
      throw std::invalid_argument("cross-section unit conversion must be finite");
    if(conversion <= 0.0)
      throw std::domain_error("cross-section unit conversion must be positive");
  }

  void validatePoint() const
  {
    // Reject invalid requests before entering low-level SM kernels. These
    // bounds match the amplitude-to-cross-section conversion utility; the
    // chosen matrix class may impose stricter process or kinematic limits.
    if(!std::isfinite(matrix_.invariantMassSquared())
        || !std::isfinite(matrix_.cosTheta()))
      throw std::invalid_argument("cross-section kinematics must be finite");
    if(matrix_.invariantMassSquared() <= 0.0
        || std::fabs(matrix_.cosTheta()) > 1.0)
      throw std::domain_error("cross-section kinematics are outside the physical domain");
    const Fermion initial = matrix_.initialFermion();
    if(initial != Fermion::ELE && initial != Fermion::MUO && initial != Fermion::TAU)
      throw std::invalid_argument("annihilation cross sections require a charged-lepton initial state");
    if(initial == matrix_.finalFermion())
      throw std::domain_error("identical-species scattering requires dedicated s/t-channel structures");
    switch(matrix_.finalFermion())
    {
      case Fermion::ELE: case Fermion::MUO: case Fermion::TAU:
      case Fermion::DQU: case Fermion::UQU: case Fermion::SQU:
      case Fermion::CQU: case Fermion::BQU:
        return;
      case Fermion::NUE: case Fermion::NUM: case Fermion::NUT:
        throw std::domain_error("neutrino final states require a dedicated process implementation");
      default:
        throw std::invalid_argument("unsupported final state for the annihilation cross section");
    }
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
