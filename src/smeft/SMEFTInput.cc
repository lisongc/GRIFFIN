/*
  File: SMEFTInput.cc
  Purpose: Implement coefficient storage, validation, Ceq/Cqe translation
           and the private particle-to-generation lookup.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-22
*/

/* SMEFTInput.cc: scheme-independent SMEFT input parameters */

#include "smeft/SMEFTInput.h"
#include "core/classes.h"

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
  using Category = FermionCategory;
  switch(type)
  {
    case NUE: return {Generation::first, Category::neutrino};
    case NUM: return {Generation::second, Category::neutrino};
    case NUT: return {Generation::third, Category::neutrino};
    case ELE: return {Generation::first, Category::chargedLepton};
    case MUO: return {Generation::second, Category::chargedLepton};
    case TAU: return {Generation::third, Category::chargedLepton};
    case UQU: return {Generation::first, Category::upQuark};
    case CQU: return {Generation::second, Category::upQuark};
    case DQU: return {Generation::first, Category::downQuark};
    case SQU: return {Generation::second, Category::downQuark};
    case BQU: return {Generation::third, Category::downQuark};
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
  // Ceq is an alternative name for Cqe with the two currents reversed.
  // Keep each ordered Cll and Cee entry separate until matching.
  if(coefficient == Ceq)
    return {static_cast<size_t>(Cqe), tensorOffset(si,ti,pi,ri)};
  return {static_cast<size_t>(coefficient), tensorOffset(pi,ri,si,ti)};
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

void SMEFTInput::setIndependent(Wilson4 coefficient, int p, int r, int s, int t,
                                double total)
{
  setIndependent(coefficient,static_cast<Generation>(p),static_cast<Generation>(r),
                 static_cast<Generation>(s),static_cast<Generation>(t),total);
}

double SMEFTInput::getIndependent(Wilson4 coefficient, int p, int r, int s, int t) const
{
  return getIndependent(coefficient,static_cast<Generation>(p),static_cast<Generation>(r),
                        static_cast<Generation>(s),static_cast<Generation>(t));
}

// Both independent accessors use the same distinct orderings. Keep conjugate
// slots separate because only a write needs to update the partner operator.
struct SMEFTInput::OperatorSlots {
  struct Entry { size_t slot, conjugate; };
  size_t tensor;
  array<Entry,4> entries;
  size_t count = 0;

  OperatorSlots(Wilson4 coefficient, Generation p, Generation r,
                Generation s, Generation t)
    : tensor(tensorIndices(coefficient,p,r,s,t).first)
  {
    const auto add = [&](Generation a, Generation b, Generation c, Generation d) {
      const size_t slot = tensorIndices(coefficient,a,b,c,d).second;
      for(size_t n = 0; n < count; ++n)
        if(entries[n].slot == slot) return;
      entries[count++] = {slot,tensorIndices(coefficient,b,a,d,c).second};
    };
    add(p,r,s,t);
    if(coefficient == Cll || coefficient == Cee)
      add(s,t,p,r);
    // Applying these Fierz permutations to Cll would mix independent
    // weak-doublet contractions.
    if(coefficient == Cee)
    {
      add(p,t,s,r);
      add(s,r,p,t);
    }
  }
};

void SMEFTInput::setIndependent(Wilson4 coefficient, Generation p, Generation r,
                                Generation s, Generation t, double total)
{
  const OperatorSlots group(coefficient,p,r,s,t);
  Tensor4& tensor = tensorCoefficients_.at(group.tensor);

  // A distinct Hermitian conjugate receives the full real coefficient too.
  // For a self-adjoint operator the same slots are simply overwritten.
  const double share = total/group.count;
  for(size_t n = 0; n < group.count; ++n)
  {
    tensor[group.entries[n].slot] = share;
    tensor[group.entries[n].conjugate] = share;
  }
  compute();
}

double SMEFTInput::getIndependent(Wilson4 coefficient, Generation p, Generation r,
                                  Generation s, Generation t) const
{
  const OperatorSlots group(coefficient,p,r,s,t);
  const Tensor4& tensor = tensorCoefficients_.at(group.tensor);
  // Sum each current-exchange pair first, as in the contact calculation.
  // Equivalent Cee labels then give the same result even for unequal inputs.
  array<double,4> values{};
  for(size_t n = 0; n < group.count; ++n)
    values[n] = tensor[group.entries[n].slot];
  return (values[0]+values[1])+(values[2]+values[3]);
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
