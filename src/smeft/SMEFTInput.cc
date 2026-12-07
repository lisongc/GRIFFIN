/*
  File: SMEFTInput.cc
  Purpose: Implement coefficient storage, validation, equivalent-label handling
           and the private particle-to-generation lookup.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-07
*/

/* SMEFTInput.cc: scheme-independent SMEFT input parameters */

#include "griffin/smeft/SMEFTInput.h"
#include "griffin/core/classes.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace griffin {

using namespace std;

// Row-major storage offset after the four generation labels were validated.
static size_t tensorOffset(size_t p, size_t r, size_t s, size_t t)
{
  return 27*p + 9*r + 3*s + t;
}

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
      throw invalid_argument("unsupported fermion type in SMEFT calculation");
  }
}

// Wilson coefficients start at the SM point. Lambda remains deliberately unset.
SMEFTInput::SMEFTInput()
  : lambdaGeV_(0.0), lambdaIsSet_(false)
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
  scalarCoefficients_ = input.scalarCoefficients_;
  matrixCoefficients_ = input.matrixCoefficients_;
  tensorCoefficients_ = input.tensorCoefficients_;
}

void SMEFTInput::setLambdaGeV(double value)
{
  if(!isfinite(value) || value <= 0.0)
    throw invalid_argument("SMEFT Lambda must be finite and positive");

  lambdaGeV_ = value;
  lambdaIsSet_ = true;
  compute();
}

double SMEFTInput::lambdaGeV() const
{
  if(!lambdaIsSet_)
    throw logic_error("SMEFT Lambda has not been set");

  return lambdaGeV_;
}

double SMEFTInput::inverseLambdaSquaredGeV() const
{
  const double lambda = lambdaGeV();
  return 1.0/(lambda*lambda);
}

size_t SMEFTInput::generationIndex(Generation generation)
{
  // Physics notation is one-based; array storage is zero-based.
  const int value = static_cast<int>(generation);
  if(value < 1 || value > 3)
    throw out_of_range("SMEFT generation must be 1, 2, or 3");

  return static_cast<size_t>(value - 1);
}

size_t SMEFTInput::matrixIndex(Generation i, Generation j)
{
  // Row-major layout for the 3x3 matrix: [i][j] -> 3*i+j.
  return 3*generationIndex(i) + generationIndex(j);
}

pair<size_t,size_t> SMEFTInput::tensorIndices(Wilson4 coefficient,
    Generation p, Generation r, Generation s, Generation t)
{
  const size_t pi = generationIndex(p), ri = generationIndex(r),
               si = generationIndex(s), ti = generationIndex(t);
  const size_t direct = tensorOffset(pi,ri,si,ti);
  const size_t reverse = tensorOffset(si,ti,pi,ri);
  size_t flavor = direct;
  switch(coefficient)
  {
    case Wilson4::Cll:
      // Exchange currents, but retain the independent weak contractions.
      flavor = min(direct,reverse);
      break;
    case Wilson4::Cee:
      flavor = min({direct,reverse,tensorOffset(pi,ti,si,ri),
                    tensorOffset(si,ri,pi,ti)});
      break;
    case Wilson4::Ceq:
      coefficient = Wilson4::Cqe;
      flavor = reverse;
      break;
    default:
      break;
  }
  return {static_cast<size_t>(coefficient), flavor};
}

void SMEFTInput::set(SMEFTPar coefficient, double value)
{
  scalarCoefficients_.at(static_cast<size_t>(coefficient)) = value;
  compute();
}

double SMEFTInput::get(SMEFTPar coefficient) const
{
  return scalarCoefficients_.at(static_cast<size_t>(coefficient));
}

void SMEFTInput::set(Wilson2 coefficient, int i, int j, double value)
{
  set(coefficient,static_cast<Generation>(i),static_cast<Generation>(j),value);
}

double SMEFTInput::get(Wilson2 coefficient, int i, int j) const
{
  return get(coefficient,static_cast<Generation>(i),static_cast<Generation>(j));
}

void SMEFTInput::set(Wilson2 coefficient, Generation i, Generation j,
                     double value)
{
  const size_t flavor = matrixIndex(i,j);
  matrixCoefficients_.at(static_cast<size_t>(coefficient))[flavor] = value;
  compute();
}

double SMEFTInput::get(Wilson2 coefficient, Generation i, Generation j) const
{
  const size_t flavor = matrixIndex(i,j);
  return matrixCoefficients_.at(static_cast<size_t>(coefficient))[flavor];
}

void SMEFTInput::set(Wilson4 coefficient, int p, int r, int s, int t,
                     double value)
{
  set(coefficient,static_cast<Generation>(p),static_cast<Generation>(r),
      static_cast<Generation>(s),static_cast<Generation>(t),value);
}

double SMEFTInput::get(Wilson4 coefficient, int p, int r, int s, int t) const
{
  return get(coefficient,static_cast<Generation>(p),static_cast<Generation>(r),
             static_cast<Generation>(s),static_cast<Generation>(t));
}

void SMEFTInput::set(Wilson4 coefficient, Generation p, Generation r,
                     Generation s, Generation t, double value)
{
  const auto indices = tensorIndices(coefficient,p,r,s,t);
  tensorCoefficients_.at(indices.first)[indices.second] = value;
  compute();
}

double SMEFTInput::get(Wilson4 coefficient, Generation p, Generation r,
                       Generation s, Generation t) const
{
  const auto indices = tensorIndices(coefficient,p,r,s,t);
  return tensorCoefficients_.at(indices.first)[indices.second];
}

void SMEFTInput::clearWilsonCoefficients()
{
  // Lambda is a separate model scale and is intentionally preserved.
  scalarCoefficients_.fill(0.0);
  for(Matrix3& coefficient : matrixCoefficients_) coefficient.fill(0.0);
  for(Tensor4& coefficient : tensorCoefficients_) coefficient.fill(0.0);
  compute();
}

} // namespace griffin
