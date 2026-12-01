/*
  File: xsc_smeft.h
  Purpose: Provide matrix elements parameterized by the SM implementation
           and local dimension-six four-fermion contact amplitudes.
           matsmeft adds the contact once before the amplitude is squared.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-01
*/

#ifndef GRIFFIN_SMEFT_XSC_H
#define GRIFFIN_SMEFT_XSC_H

#include <cmath>
#include <stdexcept>
#include <type_traits>

#include "griffin/core/classes.h"
#include "griffin/sm/xscnnlo2.h"
#include "griffin/smeft/SMEFTInput.h"

namespace griffin {

/*
  Massless vector/axial matching documented in docs/SMEFT_IMPLEMENTATION.md.
  Matches distinct lepton pairs and lepton-quark pairs in both directions,
  including neutrinos, for all available generations. Identical-species,
  four-quark, scalar and pseudoscalar channels are rejected. This local
  coefficient does not imply support for the complete scattering process.
*/
Cplx fourFermionContactAmplitude(Fermion intype, Fermion outtype, Current inform, Current outform,
                                const SMEFTInput& eftInput);

inline Cplx fourFermionContactAmplitude(int intype, int outtype,
                                      int inform, int outform,
                                      const SMEFTInput& eftInput)
{
  return fourFermionContactAmplitude(
      static_cast<Fermion>(intype),static_cast<Fermion>(outtype),
      static_cast<Current>(inform),static_cast<Current>(outform),eftInput);
}

// One reduced V/A amplitude, with the same result()/setform()/setkinvar()
// workflow as an SM matrix element. The selected SM class consumes the
// supplied, already-shifted FA/SW; this wrapper adds the local contact once.
// Both the point and the four form factors are borrowed and must outlive the
// matrix. Copies retain those borrowed references, as in the SM interface.
//
// As in the SM, callers supply consistent FA/SW for the input and species,
// and rebind them when either changes. No W-mass or vertex shift is added here.
// Neutral-current amplitudes include quark and neutrino legs. A neutrino's
// vector/axial pole ratio is one, so its supplied SW object is not evaluated.
// Same-generation charged-lepton/neutrino pairs require missing W exchange;
// NNLO2 additionally excludes neutrinos and bottom on either leg. Cross-section
// helpers have their own narrower process and spin/color-normalization scope.
template<typename SMMatrix = mat_SMNNLO>
class matsmeft : public SMMatrix {
  const SMEFTInput* point_;
public:
  matsmeft(Fermion initial, Fermion final,
           Current initialCurrent, Current finalCurrent,
           const psobs& initialFA, const psobs& finalFA,
           const psobs& initialSW, const psobs& finalSW,
           double invariantMassSquared, double cosine,
           const SMEFTInput& point)
    : SMMatrix(initial,final,initialCurrent,finalCurrent,
               initialFA,finalFA,initialSW,finalSW,
               invariantMassSquared,cosine,point),
      point_(&point) {}

  matsmeft(Fermion, Fermion, Current, Current,
           const psobs&, const psobs&, const psobs&, const psobs&,
           double, double, SMEFTInput&&) = delete;
  matsmeft(Fermion, Fermion, Current, Current,
           const psobs&, const psobs&, const psobs&, const psobs&,
           double, double, const SMEFTInput&&) = delete;

  Cplx result() const override
  {
    const Cplx contact = contactAmplitude();
    validateScattering(true);
    if(!this->FAi || !this->FAo || !this->SWi || !this->SWo)
      throw std::logic_error("reassign a moved-from matsmeft before evaluation");
    if(real(this->FAi->result()) <= 0.0 || real(this->FAo->result()) <= 0.0)
      throw std::domain_error("SMEFT FA must be positive for the pole construction");
    // The parent's internal coefficients are nonvirtual. Calling its complete
    // result explicitly retains its precision prescription without adding our
    // resoffZ()/coeffS() contact a second time.
    return SMMatrix::result()+contact;
  }

  // Standalone matching checks its currents, species and scale. The contact
  // has no kinematic dependence; neutrino/quark beams are also available.
  Cplx contactAmplitude() const
  {
    return fourFermionContactAmplitude(
        this->it,this->ot,this->iff,this->off,*point_);
  }

  // A constant contact contributes to the regular Laurent coefficient and
  // off-resonance remainder. Inherit the unchanged coeffR() and coeffSp().
  Cplx coeffS() const
  {
    const Cplx contact = contactAmplitude();
    validateScattering(false);
    return SMMatrix::coeffS()+contact;
  }

  Cplx resoffZ() const
  {
    const Cplx contact = contactAmplitude();
    validateScattering(true);
    return SMMatrix::resoffZ()+contact;
  }

  void setinput(const inval& input) override
  {
    const SMEFTInput* point = dynamic_cast<const SMEFTInput*>(&input);
    if(!point)
      throw std::invalid_argument("matsmeft requires SMEFTInput when changing input");
    setinput(*point);
  }

  void setinput(const SMEFTInput& point)
  {
    SMMatrix::setinput(point);
    point_ = &point;
  }

  void setinput(SMEFTInput&&) = delete;
  void setinput(const SMEFTInput&&) = delete;

private:
  // Each caller matches the contact first, rejecting unsupported labels before
  // entering SM kernels. Only full-scattering restrictions remain here.
  void validateScattering(bool excludeRealPole) const
  {
    const bool sameLeptonDoublet =
        (this->it == Fermion::ELE && this->ot == Fermion::NUE)
        || (this->it == Fermion::NUE && this->ot == Fermion::ELE)
        || (this->it == Fermion::MUO && this->ot == Fermion::NUM)
        || (this->it == Fermion::NUM && this->ot == Fermion::MUO)
        || (this->it == Fermion::TAU && this->ot == Fermion::NUT)
        || (this->it == Fermion::NUT && this->ot == Fermion::TAU);
    if(sameLeptonDoublet)
      throw std::domain_error(
          "same-generation charged-lepton/neutrino scattering requires t-channel W exchange");
    if(!std::isfinite(this->s) || !std::isfinite(this->cost))
      throw std::invalid_argument("SMEFT scattering kinematics must be finite");
    if(this->s <= 0.0 || std::fabs(this->cost) >= 1.0)
      throw std::domain_error("SMEFT scattering requires s > 0 and -1 < cos(theta) < 1");
    const bool nnlo2 = std::is_base_of<mat_SMNNLO2,SMMatrix>::value;
    if(nnlo2 && (this->it == Fermion::BQU || this->ot == Fermion::BQU
                  || isNeutrino(this->it) || isNeutrino(this->ot)))
      throw std::domain_error(
          "mat_SMNNLO2 does not implement neutrino or bottom-quark box sectors");
    const double mz = this->ival->get(InputPar::MZc);
    if(excludeRealPole && this->s == mz*mz)
      throw std::domain_error(
          "exact-real-Z-pole evaluation is unsupported; see docs/KNOWN_ISSUES.md");
  }
};

} // namespace griffin

#endif // GRIFFIN_SMEFT_XSC_H
