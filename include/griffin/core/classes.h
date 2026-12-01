/*
  File: classes.h
  Purpose: Define typed SM input, fermion and current labels and the base
           input, form-factor and scattering classes. Internally created form
           factors are owned and copied safely; external inputs remain borrowed.
           Familiar short names are typed constants for the enum labels.
  Merged-version authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-17
*/

#ifndef __classes__
#define __classes__

#include <vector>
#include <memory>
#include <utility>
#include <stdexcept>
#include <string>
#include <math.h>
#include <iostream>
using namespace std;
#include "griffin/core/Cplx.h"

namespace griffin {

/******************************************************************************
 inval: base class for input parameters
 There can be derived versions that, e.g., compute MW from Gmu.
******************************************************************************/
#define SIZE1 100 // default for data array

// W/Z quantities with c use the complex-pole scheme; unsuffixed ones use running widths.
// Ordinary enums preserve scoped names and also convert to legacy integer labels.
// Keep their enumerators nested so names such as Current::vector do not leak.
namespace labels {
enum InputPar : int {
  MWc = 0,
  MZc = 1,
  MH = 2,
  ME = 3,
  MM = 4,
  ML = 5, // tau mass
  MD = 6,
  MS = 7,
  MB = 8,
  MU = 9,
  MC = 10,
  MT = 11,
  al = 12,
  als = 13,
  Delal = 14,
  Delalhad = 15,
  Gmu = 16,
  GamWc = 17,
  GamZc = 18,
  MW = 20,
  MZ = 21,
  GamW = 22,
  GamZ = 23
};
} // namespace labels
using InputPar = labels::InputPar;

// Short names retain the enum type; both enum and integer calls use the same inputs.
constexpr InputPar MWc = InputPar::MWc;
constexpr InputPar MZc = InputPar::MZc;
constexpr InputPar MH = InputPar::MH;
constexpr InputPar ME = InputPar::ME;
constexpr InputPar MM = InputPar::MM;
constexpr InputPar ML = InputPar::ML;
constexpr InputPar MD = InputPar::MD;
constexpr InputPar MS = InputPar::MS;
constexpr InputPar MB = InputPar::MB;
constexpr InputPar MU = InputPar::MU;
constexpr InputPar MC = InputPar::MC;
constexpr InputPar MT = InputPar::MT;
constexpr InputPar al = InputPar::al;
constexpr InputPar als = InputPar::als;
constexpr InputPar Delal = InputPar::Delal;
constexpr InputPar Delalhad = InputPar::Delalhad;
constexpr InputPar Gmu = InputPar::Gmu;
constexpr InputPar GamWc = InputPar::GamWc;
constexpr InputPar GamZc = InputPar::GamZc;
constexpr InputPar MW = InputPar::MW;
constexpr InputPar MZ = InputPar::MZ;
constexpr InputPar GamW = InputPar::GamW;
constexpr InputPar GamZ = InputPar::GamZ;
constexpr InputPar GWc = InputPar::GamWc;
constexpr InputPar GZc = InputPar::GamZc;

inline int index(InputPar par)
{
  return static_cast<int>(par);
}

class inval {
protected:
  std::vector<double> data;
  virtual void compute(void) {};  // compute some input pars. in terms of others

public:
  inval(const int sizealloc) : data(sizealloc, NAN) {};
  inval(void) : inval(SIZE1) {};
  inval(const inval& copyfrom) : data(copyfrom.data) {};
  inval& operator=(const inval& copyfrom)
  {
    if(this != &copyfrom)
    {
      data = copyfrom.data;
      compute();
    }
    return *this;
  }
  virtual ~inval() = default;

  unsigned int getsize() const
  { return data.size(); }
     
  void set(const InputPar par, const double val)
  {
    const int idx = index(par);
    if(idx < data.size())
      data[idx] = val;
    else
    {
      throw std::out_of_range("Input value index " + std::to_string(idx)
                              + " outside of range");
    }
    compute();
  }

  void set(int par, double val)
  { set(static_cast<InputPar>(par),val); }

  double get(const InputPar par) const
  {
    const int idx = index(par);
    if(idx < data.size())
    {
      if(isfinite(data[idx]))
        return(data[idx]);
    }
    throw std::invalid_argument("Invalid or undefined input value for index "
                                 + std::to_string(idx));
  }

  double get(int par) const
  { return get(static_cast<InputPar>(par)); }

};

/******************************************************************************
 psobs: base class for a pseudo-observable or form factor
******************************************************************************/
class psobs {
protected:
  // Borrowed input; the caller must keep it alive.
  const inval* ival;
public:
  psobs(const inval& input) { ival = &input; }

  // Release derived objects correctly when deleted through psobs/FA/SW pointers.
  virtual ~psobs() = default;
  virtual void setinput(const inval& input) { ival = &input; }
  const inval& getinput() const { return *ival; }
  virtual Cplx result(void) const = 0;
  virtual Cplx errest(void) const { return 0; }
};

// dummy object that returns a fixed value
class psobsfix : public psobs {
protected:
  double myval;
public:
  psobsfix(const double value, const inval& input) : psobs(input)
  { myval = value; }
  
  void setval(const double value) { myval = value; }
  Cplx result(void) const override { return myval; }
};

// Particle codes used by the internal charge/isospin tables.

namespace labels {
enum Fermion : int {
  DQU = 1,
  UQU = 2,
  SQU = 3,
  CQU = 4,
  BQU = 5,
  ELE = 11,
  NUE = 12,
  MUO = 13,
  NUM = 14,
  TAU = 15,
  NUT = 16
};
} // namespace labels
using Fermion = labels::Fermion;

constexpr Fermion DQU = Fermion::DQU;
constexpr Fermion UQU = Fermion::UQU;
constexpr Fermion SQU = Fermion::SQU;
constexpr Fermion CQU = Fermion::CQU;
constexpr Fermion BQU = Fermion::BQU;
constexpr Fermion ELE = Fermion::ELE;
constexpr Fermion NUE = Fermion::NUE;
constexpr Fermion MUO = Fermion::MUO;
constexpr Fermion NUM = Fermion::NUM;
constexpr Fermion TAU = Fermion::TAU;
constexpr Fermion NUT = Fermion::NUT;

inline int index(Fermion type)
{
  return static_cast<int>(type);
}

inline bool isNeutrino(Fermion type)
{
  return type == Fermion::NUE
      || type == Fermion::NUM
      || type == Fermion::NUT;
}

inline bool isNeutrino(int type)
{ return isNeutrino(static_cast<Fermion>(type)); }

// Scalar and pseudoscalar currents are relevant only for Bhabha scattering.

namespace labels {
enum Current : int {
  vector = 0,
  axial = 1,
  scalar = 2,
  pseudoscalar = 3
};
} // namespace labels
using Current = labels::Current;

constexpr Current VEC = Current::vector;
constexpr Current AXV = Current::axial;
constexpr Current SCA = Current::scalar;
constexpr Current PSC = Current::pseudoscalar;

inline int index(Current current)
{
  return static_cast<int>(current);
}

// Preserve unqualified helper calls through argument-dependent lookup.
namespace labels {
using ::griffin::index;
using ::griffin::isNeutrino;
}

// object for matrix element computation
class matel : public psobs {
private:
  // Present only for numerical-value construction. External form factors
  // supplied through the other constructor are never owned or deleted here.
  std::unique_ptr<psobsfix> ownedFAi, ownedFAo, ownedSWi, ownedSWo;
protected:
  Fermion it, ot;
  Current iff, off;
  double s, cost;
  // Non-owning views of either our fixed values or external form factors.
  const psobs *FAi, *FAo, *SWi, *SWo;
public:
  // Own fixed form factors made from the supplied numerical values.
  matel(const Fermion intype, const Fermion outtype,
        const Current inform, const Current outform,
        const double FAin, const double FAout, const double SWin, const double SWout,
        const double sval, const double costheta, const inval& input)
    : psobs(input),
      ownedFAi(new psobsfix(FAin,input)), ownedFAo(new psobsfix(FAout,input)),
      ownedSWi(new psobsfix(SWin,input)), ownedSWo(new psobsfix(SWout,input)),
      it(intype), ot(outtype), iff(inform), off(outform), s(sval), cost(costheta),
      FAi(ownedFAi.get()), FAo(ownedFAo.get()),
      SWi(ownedSWi.get()), SWo(ownedSWo.get()) {}

  // Borrow existing form factors; they and input must outlive this object.
  matel(const Fermion intype, const Fermion outtype,
        const Current inform, const Current outform,
        const psobs& FAin, const psobs& FAout, const psobs& SWin, const psobs& SWout,
        const double sval, const double costheta, const inval& input)
    : psobs(input), it(intype), ot(outtype), iff(inform), off(outform),
      s(sval), cost(costheta), FAi(&FAin), FAo(&FAout), SWi(&SWin), SWo(&SWout) {}

  // Copies duplicate owned values, while external form factors remain borrowed.
  matel(const matel& other)
    : psobs(other),
      ownedFAi(other.ownedFAi ? new psobsfix(*other.ownedFAi) : nullptr),
      ownedFAo(other.ownedFAo ? new psobsfix(*other.ownedFAo) : nullptr),
      ownedSWi(other.ownedSWi ? new psobsfix(*other.ownedSWi) : nullptr),
      ownedSWo(other.ownedSWo ? new psobsfix(*other.ownedSWo) : nullptr),
      it(other.it), ot(other.ot), iff(other.iff), off(other.off),
      s(other.s), cost(other.cost),
      FAi(ownedFAi ? ownedFAi.get() : other.FAi),
      FAo(ownedFAo ? ownedFAo.get() : other.FAo),
      SWi(ownedSWi ? ownedSWi.get() : other.SWi),
      SWo(ownedSWo ? ownedSWo.get() : other.SWo) {}

  matel& operator=(const matel& other)
  {
    if(this != &other)
    {
      // Complete all allocations before changing the destination.
      matel copy(other);
      *this = std::move(copy);
    }
    return *this;
  }

  // Moves transfer ownership. Reassign the source before evaluating it.
  matel(matel&& other) noexcept
    : psobs(other),
      ownedFAi(std::move(other.ownedFAi)), ownedFAo(std::move(other.ownedFAo)),
      ownedSWi(std::move(other.ownedSWi)), ownedSWo(std::move(other.ownedSWo)),
      it(other.it), ot(other.ot), iff(other.iff), off(other.off),
      s(other.s), cost(other.cost),
      FAi(other.FAi), FAo(other.FAo), SWi(other.SWi), SWo(other.SWo)
  {
    other.FAi = other.FAo = other.SWi = other.SWo = nullptr;
  }

  matel& operator=(matel&& other) noexcept
  {
    if(this != &other)
    {
      psobs::operator=(other);
      ownedFAi = std::move(other.ownedFAi);
      ownedFAo = std::move(other.ownedFAo);
      ownedSWi = std::move(other.ownedSWi);
      ownedSWo = std::move(other.ownedSWo);
      it = other.it; ot = other.ot; iff = other.iff; off = other.off;
      s = other.s; cost = other.cost;
      FAi = other.FAi; FAo = other.FAo; SWi = other.SWi; SWo = other.SWo;
      other.FAi = other.FAo = other.SWi = other.SWo = nullptr;
    }
    return *this;
  }

  void setinput(const inval& input) override
  {
    psobs::setinput(input);
    if(ownedFAi) ownedFAi->setinput(input);
    if(ownedFAo) ownedFAo->setinput(input);
    if(ownedSWi) ownedSWi->setinput(input);
    if(ownedSWo) ownedSWo->setinput(input);
  }

  // Change initial-state and final-state currents.
  void setform(const Current inform, const Current outform)
  {
    iff = inform; off = outform;
  }

  void setform(int inform, int outform)
  { setform(static_cast<Current>(inform),static_cast<Current>(outform)); }

  // change initial-state and final-state fermion types
  void setftype(const Fermion intype, const Fermion outtype)
  {
    it = intype; ot = outtype;
  }

  void setftype(int intype, int outtype)
  { setftype(static_cast<Fermion>(intype),static_cast<Fermion>(outtype)); }

  // change kinematic variables
  void setkinvar(const double sval, const double costheta)
  {
    s = sval; cost = costheta;
  }

  Fermion initialFermion() const { return it; }
  Fermion finalFermion() const { return ot; }
  double invariantMassSquared() const { return s; }
  double cosTheta() const { return cost; }

  /* in the base version of matel, the following functions implement tree-level
     expressions; see classes.cc for the code */
  Cplx coeffR(void) const;  // R coefficient of complex pole expansion
  Cplx coeffS(void) const;  // S coefficient of complex pole expansion
  Cplx coeffSp(void) const; // S' coefficient of complex pole expansion
  Cplx resoffZ(void) const; // off-resonance contribution, M^{noexp} - M^{R,mz^2}
  Cplx result(void) const override; // total result (complex pole exp.+ off-res. piece)
};


// form factor for sw_eff predicted in the SM (at LO)
class SW_SMLO : public psobs {
protected:
  Fermion ftyp;
  friend class FV_SMLO;
  // FV copies its helper without losing the derived correction order.
  // The copy still borrows the same SM input.
  virtual std::unique_ptr<SW_SMLO> clone() const
  { return std::unique_ptr<SW_SMLO>(new SW_SMLO(*this)); }
public:
  SW_SMLO(const Fermion type, const inval& input) : psobs(input)
  {
    ftyp = type;
  }
  Fermion getftype() const { return ftyp; }
  void setftype(const Fermion type) // change fermion type
  {
    ftyp = type;
  }
  void setftype(int type)
  { setftype(static_cast<Fermion>(type)); }
  
  Cplx result(void) const override;  // see classes.cc for code
};

// form factor for F_A predicted in the SM (at LO)
class FA_SMLO : public psobs {
protected:
  Fermion ftyp;
  friend class FV_SMLO;
  // Independent helper, same borrowed SM input; derived versions override this.
  virtual std::unique_ptr<FA_SMLO> clone() const
  { return std::unique_ptr<FA_SMLO>(new FA_SMLO(*this)); }
public:
  FA_SMLO(const Fermion type, const inval& input) : psobs(input)
  {
    ftyp = type;
  }
  Fermion getftype() const { return ftyp; }
  void setftype(const Fermion type) // change fermion type
  {
    ftyp = type;
  }
  void setftype(int type)
  { setftype(static_cast<Fermion>(type)); }
    
  Cplx result(void) const override;  // see classes.cc for code
};

// F_V owns its FA/SW helpers; unique_ptr releases them automatically.
// Copies get independent helpers of the same correction order, while the
// SM input remains borrowed. Moves transfer ownership of the helpers.
class FV_SMLO : public psobs {
protected:
  Fermion ftyp;
  std::unique_ptr<FA_SMLO> fa;
  std::unique_ptr<SW_SMLO> sw;

  // Create a form-factor object, and return an owner that will automatically
  // delete it when it is no longer needed.
  template<typename FormFactor>
  static std::unique_ptr<FormFactor> makeFormFactor(const Fermion type,
                                                   const inval& input)
  { return std::unique_ptr<FormFactor>(new FormFactor(type, input)); }

  // Accept the final-order pair directly, avoiding unused lower-order pairs.
  FV_SMLO(const Fermion type, const inval& input,
          std::unique_ptr<FA_SMLO> axiaff, std::unique_ptr<SW_SMLO> swtheff)
    : psobs(input), ftyp(type), fa(std::move(axiaff)), sw(std::move(swtheff)) {}
public:
  // The FA/SW precision used by this FV implementation.
  using AxialFormFactor = FA_SMLO;
  using WeakAngleFormFactor = SW_SMLO;

  FV_SMLO(const Fermion type, const inval& input)
    : FV_SMLO(type, input,
              makeFormFactor<FA_SMLO>(type, input),  // Create the owned FA helper.
              makeFormFactor<SW_SMLO>(type, input)) {}

  // Make a new FV from other, with independent copies of its FA/SW helpers.
  FV_SMLO(const FV_SMLO& other)
    : psobs(other), ftyp(other.ftyp),
      fa(other.fa ? other.fa->clone() : nullptr),   // A missing helper stays empty.
      sw(other.sw ? other.sw->clone() : nullptr) {}
  // Update an FV object that already exists.
  FV_SMLO& operator=(const FV_SMLO& other)
  {
    if(this != &other)
    {
      // Finish both copies first; a failure leaves the destination unchanged.
      std::unique_ptr<FA_SMLO> axiaff = other.fa ? other.fa->clone() : nullptr;
      std::unique_ptr<SW_SMLO> swtheff = other.sw ? other.sw->clone() : nullptr;
      psobs::operator=(other);
      ftyp = other.ftyp;
      fa = std::move(axiaff);
      sw = std::move(swtheff);
    }
    return *this;
  }
  // Reassign a moved-from FV before evaluating it or calling its setters.
  FV_SMLO(FV_SMLO&&) noexcept = default;
  FV_SMLO& operator=(FV_SMLO&&) noexcept = default;

  void setinput(const inval& input) override
  {
    psobs::setinput(input);
    fa->setinput(input);
    sw->setinput(input);
  }
  void setftype(const Fermion type) // change fermion type
  {
    ftyp = type;
    fa->setftype(type);
    sw->setftype(type);
  }
  void setftype(int type)
  { setftype(static_cast<Fermion>(type)); }
  
  Cplx result(void) const override;  // see classes.cc for code
  Cplx errest(void) const override;  // see classes.cc for code
};

} // namespace

#endif // __classes__
