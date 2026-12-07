/*
  File: xsc_smeft.h
  Purpose: Provide matrix elements parameterized by the SM implementation
           and local dimension-six four-fermion contact amplitudes.
           matsmeft adds the contact once before the amplitude is squared.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-07
*/

#ifndef GRIFFIN_SMEFT_XSC_H
#define GRIFFIN_SMEFT_XSC_H

#include <stdexcept>

#include "griffin/core/classes.h"
#include "griffin/sm/xscnnlo2.h"
#include "griffin/smeft/SMEFTInput.h"

namespace griffin {

using namespace std;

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
// Callers also respect the selected SM implementation's kinematic domain,
// including angular endpoints and the exact real pole of mixed backgrounds.
// Neutral-current amplitudes include quark and neutrino legs. A neutrino's
// vector/axial pole ratio is one, so its supplied SW object is not evaluated.
// Same-generation charged-lepton/neutrino pairs require missing W exchange;
// NNLO2's off-resonance sectors exclude neutrinos and bottom on either leg. Cross-section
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
    validateScattering();
    if(!this->FAi || !this->FAo || !this->SWi || !this->SWo)
      throw logic_error("reassign a moved-from matsmeft before evaluation");
    if(real(this->FAi->result()) <= 0.0 || real(this->FAo->result()) <= 0.0)
      throw domain_error("SMEFT FA must be positive for the pole construction");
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
    validateScattering();
    return SMMatrix::coeffS()+contact;
  }

  Cplx resoffZ() const
  {
    const Cplx contact = contactAmplitude();
    validateScattering();
    return SMMatrix::resoffZ()+contact;
  }

  void setinput(const inval& input) override
  {
    const SMEFTInput* point = dynamic_cast<const SMEFTInput*>(&input);
    if(!point)
      throw invalid_argument("matsmeft requires SMEFTInput when changing input");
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
  // Contact matching has already checked currents/species.
  // Restrictions of additional NNLO2 sectors are checked by those SM sectors.
  void validateScattering() const
  {
    const bool sameLeptonDoublet =
        (this->it == Fermion::ELE && this->ot == Fermion::NUE)
        || (this->it == Fermion::NUE && this->ot == Fermion::ELE)
        || (this->it == Fermion::MUO && this->ot == Fermion::NUM)
        || (this->it == Fermion::NUM && this->ot == Fermion::MUO)
        || (this->it == Fermion::TAU && this->ot == Fermion::NUT)
        || (this->it == Fermion::NUT && this->ot == Fermion::TAU);
    if(sameLeptonDoublet)
      throw domain_error(
          "same-generation charged-lepton/neutrino scattering requires t-channel W exchange");
  }
};

} // namespace griffin

#endif // GRIFFIN_SMEFT_XSC_H
