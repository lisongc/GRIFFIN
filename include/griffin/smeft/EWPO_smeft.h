/*
  File: EWPO_smeft.h
  Purpose: Declare SMEFT form factors with selectable SM precision;
           the direct corrections are implemented in EWPO_smeft.cc.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-30
*/

#ifndef GRIFFIN_SMEFT_EWPO_H
#define GRIFFIN_SMEFT_EWPO_H

#include <memory>
#include <stdexcept>

#include "griffin/sm/EWPOZ2.h"
#include "griffin/smeft/SMEFTInput.h"

namespace griffin {

// Direct dimension-six corrections to FA and sin^2(theta_eff) at the supplied
// masses. Implemented in EWPO_smeft.cc using the tree-level vertex shifts.
double deltaFA_smeft(Fermion type, const SMEFTInput& input);
double deltaSW_smeft(Fermion type, const SMEFTInput& input);

inline double deltaFA_smeft(int type, const SMEFTInput& input)
{ return deltaFA_smeft(static_cast<Fermion>(type),input); }
inline double deltaSW_smeft(int type, const SMEFTInput& input)
{ return deltaSW_smeft(static_cast<Fermion>(type),input); }

// The template parameter selects only the SM form-factor implementation.
// The direct dimension-six shift is at LO at the supplied resolved masses;
// the finite Gmu solution belongs to SMEFTvalGmu, not to each form factor.
// SM parameters and Wilson coefficients come from the same SMEFTInput.
// Keep it alive. Copies borrow the same input; their flavor can change
// independently. Input mutations are visible through the borrowed object;
// setinput() requires another SMEFTInput, including through the psobs interface.
template<typename SMFormFactor = FA_SMNNLO>
class FA_smeft : public SMFormFactor {
  const SMEFTInput* point_;
protected:
  // FV copies must preserve the SMEFT correction and selected SM precision.
  std::unique_ptr<FA_SMLO> clone() const override
  { return std::unique_ptr<FA_SMLO>(new FA_smeft(*this)); }
public:
  FA_smeft(Fermion fermion, const SMEFTInput& point)
    : SMFormFactor(fermion,point), point_(&point) {}
  FA_smeft(Fermion, SMEFTInput&&) = delete;
  FA_smeft(Fermion, const SMEFTInput&&) = delete;

  Cplx result() const override
  {
    const double correction = deltaFA_smeft(this->ftyp,*point_);
    return SMFormFactor::result()+correction;
  }
  void setinput(const SMEFTInput& point)
  {
    SMFormFactor::setinput(point);
    point_ = &point;
  }
  void setinput(SMEFTInput&&) = delete;
  void setinput(const SMEFTInput&&) = delete;
  // A polymorphic rebind must carry the Wilson coefficients with the SM inputs.
  void setinput(const inval& input) override
  {
    const SMEFTInput* point = dynamic_cast<const SMEFTInput*>(&input);
    if(!point)
      throw std::invalid_argument("FA_smeft requires SMEFTInput when changing input");
    setinput(*point);
  }
};

template<typename SMFormFactor = SW_SMNNLO>
class SW_smeft : public SMFormFactor {
  const SMEFTInput* point_;
protected:
  // FV copies must preserve the SMEFT correction and selected SM precision.
  std::unique_ptr<SW_SMLO> clone() const override
  { return std::unique_ptr<SW_SMLO>(new SW_smeft(*this)); }
public:
  SW_smeft(Fermion fermion, const SMEFTInput& point)
    : SMFormFactor(fermion,point), point_(&point) {}
  SW_smeft(Fermion, SMEFTInput&&) = delete;
  SW_smeft(Fermion, const SMEFTInput&&) = delete;

  Cplx result() const override
  {
    const double correction = deltaSW_smeft(this->ftyp,*point_);
    return SMFormFactor::result()+correction;
  }
  void setinput(const SMEFTInput& point)
  {
    SMFormFactor::setinput(point);
    point_ = &point;
  }
  void setinput(SMEFTInput&&) = delete;
  void setinput(const SMEFTInput&&) = delete;
  // A polymorphic rebind must carry the Wilson coefficients with the SM inputs.
  void setinput(const inval& input) override
  {
    const SMEFTInput* point = dynamic_cast<const SMEFTInput*>(&input);
    if(!point)
      throw std::invalid_argument("SW_smeft requires SMEFTInput when changing input");
    setinput(*point);
  }
};

// Reuse the selected SM FV formula with SMEFT FA/SW at the matching precision.
// FV owns these helpers; they borrow the input, just as standalone FA/SW do.
template<typename SMFormFactor = FV_SMNNLO>
class FV_smeft : public SMFormFactor {
public:
  FV_smeft(Fermion fermion, const SMEFTInput& point)
    : SMFormFactor(fermion,point)
  {
    this->fa.reset(new FA_smeft<typename SMFormFactor::AxialFormFactor>(fermion,point));
    this->sw.reset(new SW_smeft<typename SMFormFactor::WeakAngleFormFactor>(fermion,point));
  }
  FV_smeft(Fermion, SMEFTInput&&) = delete;
  FV_smeft(Fermion, const SMEFTInput&&) = delete;

  Cplx result() const override
  {
    // Neutrinos have equal vector/axial couplings and no defined SW.
    if(isNeutrino(this->ftyp)) return this->fa->result();
    return SMFormFactor::result();
  }
  void setinput(const SMEFTInput& point)
  { SMFormFactor::setinput(point); }
  void setinput(SMEFTInput&&) = delete;
  void setinput(const SMEFTInput&&) = delete;
  void setinput(const inval& input) override
  {
    const SMEFTInput* point = dynamic_cast<const SMEFTInput*>(&input);
    if(!point)
      throw std::invalid_argument("FV_smeft requires SMEFTInput when changing input");
    setinput(*point);
  }
};

} // namespace griffin

#endif // GRIFFIN_SMEFT_EWPO_H
