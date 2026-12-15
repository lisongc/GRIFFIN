/*
  File: xsc_smeft.h
  Purpose: Declare the SMEFT matrix in the SM coefficient/background/result
           order, with selectable SM precision and tree-level SMEFT corrections.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-15
*/

#ifndef GRIFFIN_SMEFT_XSC_H
#define GRIFFIN_SMEFT_XSC_H

#include <stdexcept>

#include "core/classes.h"
#include "sm/xscnnlo2.h"
#include "smeft/SMEFTInput.h"

namespace griffin {

using namespace std;

// Shared numerical implementations in xsc_smeft.cc for every SM precision.
Cplx coeff4f(Fermion it, Fermion ot, Current iff, Current off,
             const SMEFTInput& input);
Cplx resoffZ6(Fermion it, Fermion ot, Current iff, Current off,
              double s, double cost, const SMEFTInput& input);

// One matrix element, with the same result()/setform()/setkinvar()
// workflow as an SM matrix element. The selected SM class uses the supplied
// shifted FA/SW for the pole. The background adds the local contact and,
// for identical charged leptons, the direct t-channel Z shift. Use matel or
// mat_SMNNLO for (ELE,ELE), (MUO,MUO) or (TAU,TAU).
// Both the point and the four form factors are borrowed and must outlive the
// matrix. Copies retain those borrowed references, as in the SM interface.
//
// As in the SM, callers supply consistent FA/SW for the input and species,
// and rebind them when either changes. The W mass is already resolved.
// Callers also respect the selected SM implementation's kinematic domain,
// including angular endpoints and the exact real pole of mixed backgrounds.
// Neutral-current matrix elements include quark and neutrino legs. A neutrino's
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

  // Local four-fermion matrix element, independent of FA/SW and kinematics.
  // Distinct lepton pairs and lepton-quark pairs use V/A currents.
  // Identical charged leptons also accept SS and PP, with Cll, Cee and Cle
  // evaluated at [iiii] for generation i. Other identical species are unsupported.
  // Matching formulas are documented in docs/SMEFT_IMPLEMENTATION.md.
  Cplx coeff4f() const;

  // Pole coefficient R: inherit SMMatrix::coeffR(). The selected SM class
  // already uses the supplied shifted FA/SW; the contact adds no pole.

  // Regular coefficient S: selected SM coefficient + constant contact.
  Cplx coeffS() const
  {
    const Cplx contact = coeff4f();
    validateScattering();
    return SMMatrix::coeffS()+contact;
  }

  // Derivative S': inherit SMMatrix::coeffSp(); the contact is constant.

  // Dimension-six background, including coeff4f() exactly once.
  Cplx resoffZ6() const;

  // Total off-resonance contribution, as in mat_SMNNLO::resoffZ().
  Cplx resoffZ() const
  {
    const Cplx correction = resoffZ6();
    validateScattering();
    return SMMatrix::resoffZ()+correction;
  }

  Cplx result() const override;

  // Rebind the borrowed SM inputs and Wilson coefficients together.
  void setinput(const inval& input) override;
  void setinput(const SMEFTInput& point);

private:
  void validateScattering() const;
};

// Template implementations must be visible to callers selecting SMMatrix.
// The common matching calculation is implemented in xsc_smeft.cc.
template<typename SMMatrix>
Cplx matsmeft<SMMatrix>::coeff4f() const
{
  return griffin::coeff4f(this->it,this->ot,this->iff,this->off,*point_);
}

template<typename SMMatrix>
Cplx matsmeft<SMMatrix>::resoffZ6() const
{
  return griffin::resoffZ6(this->it,this->ot,this->iff,this->off,
                           this->s,this->cost,*point_);
}

template<typename SMMatrix>
Cplx matsmeft<SMMatrix>::result() const
{
  const Cplx correction = resoffZ6();
  validateScattering();
  if(!this->FAi || !this->FAo || !this->SWi || !this->SWo)
    throw logic_error("reassign a moved-from matsmeft before evaluation");
  if(real(this->FAi->result()) <= 0.0 || real(this->FAo->result()) <= 0.0)
    throw domain_error("SMEFT FA must be positive for the pole construction");

  // Keep the full SM prescription, including mat_SMNNLO2::resvpol().
  // The parent's nonvirtual resoffZ() does not include our resoffZ6().
  return SMMatrix::result()+correction;
}

template<typename SMMatrix>
void matsmeft<SMMatrix>::setinput(const inval& input)
{
  const SMEFTInput* point = dynamic_cast<const SMEFTInput*>(&input);
  if(!point)
    throw invalid_argument("matsmeft requires SMEFTInput when changing input");
  setinput(*point);
}

template<typename SMMatrix>
void matsmeft<SMMatrix>::setinput(const SMEFTInput& point)
{
  SMMatrix::setinput(point);
  point_ = &point;
}

template<typename SMMatrix>
void matsmeft<SMMatrix>::validateScattering() const
{
  // Contact matching has already checked currents/species.
  // Restrictions of additional NNLO2 sectors are checked by those SM sectors.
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

} // namespace griffin

#endif // GRIFFIN_SMEFT_XSC_H
