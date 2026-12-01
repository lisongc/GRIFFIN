/*
  File: SMEFTInput.cc
  Purpose: Implement coefficient storage, validation, equivalent-label handling
           and the private particle-to-generation lookup.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-16
*/

/* SMEFTInput.cc: scheme-independent SMEFT input parameters */

#include "griffin/smeft/SMEFTInput.h"
#include "griffin/core/classes.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace griffin {

SMEFTInput::FermionInfo SMEFTInput::lookupFermion(Fermion type)
{
  switch(type)
  {
    case Fermion::NUE: return {Generation::first,FermionCategory::neutrino};
    case Fermion::NUM: return {Generation::second,FermionCategory::neutrino};
    case Fermion::NUT: return {Generation::third,FermionCategory::neutrino};
    case Fermion::ELE: return {Generation::first,FermionCategory::chargedLepton};
    case Fermion::MUO: return {Generation::second,FermionCategory::chargedLepton};
    case Fermion::TAU: return {Generation::third,FermionCategory::chargedLepton};
    case Fermion::UQU: return {Generation::first,FermionCategory::upQuark};
    case Fermion::CQU: return {Generation::second,FermionCategory::upQuark};
    case Fermion::DQU: return {Generation::first,FermionCategory::downQuark};
    case Fermion::SQU: return {Generation::second,FermionCategory::downQuark};
    case Fermion::BQU: return {Generation::third,FermionCategory::downQuark};
    default:
      throw std::invalid_argument("unsupported fermion type in SMEFT calculation");
  }
}

// Wilson coefficients start at the SM point. Lambda remains deliberately unset.
SMEFTInput::SMEFTInput()
  : lambdaGeV_(0.0), lambdaIsSet_(false), CphiWB_(0.0), CphiD_(0.0)
{
  clearWilsonCoefficients();
}

SMEFTInput::SMEFTInput(const inval& smInput)
  : SMEFTInput()
{
  inval::operator=(smInput);
}

SMEFTInput::SMEFTInput(const inval& smInput, const SMEFTInput& coefficients)
  : SMEFTInput(coefficients)
{
  inval::operator=(smInput);
}

SMEFTInput& SMEFTInput::operator=(const SMEFTInput& input)
{
  if(this != &input)
  {
    copyInputs(input);
    compute();
  }
  return *this;
}

void SMEFTInput::copyInputs(const SMEFTInput& input)
{
  data = input.data;
  lambdaGeV_ = input.lambdaGeV_;
  lambdaIsSet_ = input.lambdaIsSet_;
  CphiWB_ = input.CphiWB_;
  CphiD_ = input.CphiD_;
  Cphil1_ = input.Cphil1_;
  Cphil3_ = input.Cphil3_;
  Cphie_ = input.Cphie_;
  Cphiq1_ = input.Cphiq1_;
  Cphiq3_ = input.Cphiq3_;
  Cphiu_ = input.Cphiu_;
  Cphid_ = input.Cphid_;
  Cll_ = input.Cll_;
  Clq1_ = input.Clq1_;
  Clq3_ = input.Clq3_;
  Clu_ = input.Clu_;
  Cld_ = input.Cld_;
  Cqe_ = input.Cqe_;
  Ceu_ = input.Ceu_;
  Ced_ = input.Ced_;
  Cle_ = input.Cle_;
  Cee_ = input.Cee_;
}

void SMEFTInput::setLambdaGeV(double value)
{
  if(!std::isfinite(value) || value <= 0.0)
    throw std::invalid_argument("SMEFT Lambda must be finite and positive");

  lambdaGeV_ = value;
  lambdaIsSet_ = true;
  compute();
}

double SMEFTInput::lambdaGeV() const
{
  if(!lambdaIsSet_)
    throw std::logic_error("SMEFT Lambda has not been set");

  return lambdaGeV_;
}

double SMEFTInput::inverseLambdaSquaredGeV() const
{
  const double lambda = lambdaGeV();
  return 1.0/(lambda*lambda);
}

std::size_t SMEFTInput::generationIndex(Generation generation)
{
  // Physics notation is one-based; std::array storage is zero-based.
  const int value = static_cast<int>(generation);
  if(value < 1 || value > 3)
    throw std::out_of_range("SMEFT generation must be 1, 2, or 3");

  return static_cast<std::size_t>(value - 1);
}

std::size_t SMEFTInput::matrixIndex(Generation i, Generation j)
{
  // Row-major layout for the 3x3 matrix: [i][j] -> 3*i+j.
  return 3*generationIndex(i) + generationIndex(j);
}

std::size_t SMEFTInput::tensorIndex(Generation p, Generation r,
                               Generation s, Generation t)
{
  // Row-major layout for a 3x3x3x3 tensor.
  return 27*generationIndex(p) + 9*generationIndex(r)
       + 3*generationIndex(s) + generationIndex(t);
}

std::size_t SMEFTInput::cllIndex(Generation p, Generation r,
                           Generation s, Generation t)
{
  // The SU(2)-singlet doublet currents can be exchanged. Do not additionally
  // exchange r and t: those Cll contractions are independent operators.
  return std::min(tensorIndex(p,r,s,t),tensorIndex(s,t,p,r));
}

std::size_t SMEFTInput::ceeIndex(Generation p, Generation r,
                           Generation s, Generation t)
{
  // Current exchange plus the 4D chiral Fierz identity generate this orbit.
  // Taking its minimum also handles coincident indices without multiplicity.
  return std::min(cllIndex(p,r,s,t),cllIndex(p,t,s,r));
}

void SMEFTInput::validateWilsonValue(double value)
{
  if(!std::isfinite(value))
    throw std::invalid_argument("SMEFT Wilson coefficient must be finite");
}

void SMEFTInput::setMatrix(Matrix3& coefficient, Generation i, Generation j,
                      double value)
{
  validateWilsonValue(value);
  coefficient[matrixIndex(i,j)] = value;
}

double SMEFTInput::getMatrix(const Matrix3& coefficient, Generation i,
                        Generation j)
{
  return coefficient[matrixIndex(i,j)];
}

void SMEFTInput::setTensor(Tensor4& coefficient, Generation p, Generation r,
                      Generation s, Generation t, double value)
{
  validateWilsonValue(value);
  coefficient[tensorIndex(p,r,s,t)] = value;
}

double SMEFTInput::getTensor(const Tensor4& coefficient, Generation p,
                        Generation r, Generation s, Generation t)
{
  return coefficient[tensorIndex(p,r,s,t)];
}

void SMEFTInput::setCphiWB(double value)
{
  validateWilsonValue(value);
  CphiWB_ = value;
  compute();
}

double SMEFTInput::CphiWB() const
{
  return CphiWB_;
}

void SMEFTInput::setCphiD(double value)
{
  validateWilsonValue(value);
  CphiD_ = value;
  compute();
}

double SMEFTInput::CphiD() const
{
  return CphiD_;
}

void SMEFTInput::setCphil1(Generation i, Generation j, double value)
{
  setMatrix(Cphil1_,i,j,value);
  compute();
}

double SMEFTInput::Cphil1(Generation i, Generation j) const
{
  return getMatrix(Cphil1_,i,j);
}

void SMEFTInput::setCphil3(Generation i, Generation j, double value)
{
  setMatrix(Cphil3_,i,j,value);
  compute();
}

double SMEFTInput::Cphil3(Generation i, Generation j) const
{
  return getMatrix(Cphil3_,i,j);
}

void SMEFTInput::setCphie(Generation i, Generation j, double value)
{
  setMatrix(Cphie_,i,j,value);
  compute();
}

double SMEFTInput::Cphie(Generation i, Generation j) const
{
  return getMatrix(Cphie_,i,j);
}

void SMEFTInput::setCphiq1(Generation i, Generation j, double value)
{
  setMatrix(Cphiq1_,i,j,value);
  compute();
}

double SMEFTInput::Cphiq1(Generation i, Generation j) const
{
  return getMatrix(Cphiq1_,i,j);
}

void SMEFTInput::setCphiq3(Generation i, Generation j, double value)
{
  setMatrix(Cphiq3_,i,j,value);
  compute();
}

double SMEFTInput::Cphiq3(Generation i, Generation j) const
{
  return getMatrix(Cphiq3_,i,j);
}

void SMEFTInput::setCphiu(Generation i, Generation j, double value)
{
  setMatrix(Cphiu_,i,j,value);
  compute();
}

double SMEFTInput::Cphiu(Generation i, Generation j) const
{
  return getMatrix(Cphiu_,i,j);
}

void SMEFTInput::setCphid(Generation i, Generation j, double value)
{
  setMatrix(Cphid_,i,j,value);
  compute();
}

double SMEFTInput::Cphid(Generation i, Generation j) const
{
  return getMatrix(Cphid_,i,j);
}

void SMEFTInput::setCll(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  validateWilsonValue(value);
  Cll_[cllIndex(p,r,s,t)] = value;
  compute();
}

double SMEFTInput::Cll(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return Cll_[cllIndex(p,r,s,t)];
}

void SMEFTInput::setClq1(Generation p, Generation r, Generation s, Generation t,
                    double value)
{
  setTensor(Clq1_,p,r,s,t,value);
  compute();
}

double SMEFTInput::Clq1(Generation p, Generation r, Generation s,
                   Generation t) const
{
  return getTensor(Clq1_,p,r,s,t);
}

void SMEFTInput::setClq3(Generation p, Generation r, Generation s, Generation t,
                    double value)
{
  setTensor(Clq3_,p,r,s,t,value);
  compute();
}

double SMEFTInput::Clq3(Generation p, Generation r, Generation s,
                   Generation t) const
{
  return getTensor(Clq3_,p,r,s,t);
}

void SMEFTInput::setClu(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  setTensor(Clu_,p,r,s,t,value);
  compute();
}

double SMEFTInput::Clu(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return getTensor(Clu_,p,r,s,t);
}

void SMEFTInput::setCld(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  setTensor(Cld_,p,r,s,t,value);
  compute();
}

double SMEFTInput::Cld(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return getTensor(Cld_,p,r,s,t);
}

void SMEFTInput::setCqe(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  setTensor(Cqe_,p,r,s,t,value);
  compute();
}

double SMEFTInput::Cqe(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return getTensor(Cqe_,p,r,s,t);
}

void SMEFTInput::setCeq(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  // Ceq[p,r,s,t] is the legacy current-reordered spelling of Cqe[s,t,p,r].
  setCqe(s,t,p,r,value);
}

double SMEFTInput::Ceq(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return Cqe(s,t,p,r);
}

void SMEFTInput::setCeu(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  setTensor(Ceu_,p,r,s,t,value);
  compute();
}

double SMEFTInput::Ceu(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return getTensor(Ceu_,p,r,s,t);
}

void SMEFTInput::setCed(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  setTensor(Ced_,p,r,s,t,value);
  compute();
}

double SMEFTInput::Ced(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return getTensor(Ced_,p,r,s,t);
}

void SMEFTInput::setCle(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  setTensor(Cle_,p,r,s,t,value);
  compute();
}

double SMEFTInput::Cle(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return getTensor(Cle_,p,r,s,t);
}

void SMEFTInput::setCee(Generation p, Generation r, Generation s, Generation t,
                   double value)
{
  validateWilsonValue(value);
  Cee_[ceeIndex(p,r,s,t)] = value;
  compute();
}

double SMEFTInput::Cee(Generation p, Generation r, Generation s,
                  Generation t) const
{
  return Cee_[ceeIndex(p,r,s,t)];
}

void SMEFTInput::clearWilsonCoefficients()
{
  // Lambda is a separate model scale and is intentionally preserved.
  CphiWB_ = 0.0;
  CphiD_ = 0.0;

  Cphil1_.fill(0.0);
  Cphil3_.fill(0.0);
  Cphie_.fill(0.0);
  Cphiq1_.fill(0.0);
  Cphiq3_.fill(0.0);
  Cphiu_.fill(0.0);
  Cphid_.fill(0.0);

  Cll_.fill(0.0);
  Clq1_.fill(0.0);
  Clq3_.fill(0.0);
  Clu_.fill(0.0);
  Cld_.fill(0.0);
  Cqe_.fill(0.0);
  Ceu_.fill(0.0);
  Ced_.fill(0.0);
  Cle_.fill(0.0);
  Cee_.fill(0.0);
  compute();
}

} // namespace griffin
