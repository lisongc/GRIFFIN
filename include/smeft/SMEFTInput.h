/*
  File: SMEFTInput.h
  Purpose: Declare typed Wilson-coefficient inputs, scale conventions and their
           private storage and particle-to-generation lookup.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-22
*/

/*
  SMEFTInput.h: scheme-independent SMEFT input parameters

  This input class stores the SM parameters and the coefficients of

    L_SMEFT = L_SM + Sum_i C_i Q_i / Lambda^2,

  with dimensionless Wilson coefficients C_i and Lambda expressed in GeV.
  It extends inval directly: ordinary parameters use the inherited set/get
  interface, and Wilson coefficients use the typed set/get overloads below. Derived
  input classes SMEFTval and SMEFTvalGmu implement compute() to resolve
  dependent parameters after either kind of input changes.

  The public API follows the coefficient names and flavor-index conventions
  documented in docs/SMEFT_IMPLEMENTATION.md. All coefficients default to zero;
  Lambda has no default and must be set explicitly before it is used.
*/

#ifndef GRIFFIN_SMEFT_INPUT_H
#define GRIFFIN_SMEFT_INPUT_H

#include "core/classes.h"

#include <array>
#include <cstddef>
#include <utility>

namespace griffin {

using namespace std;

// Public generation labels follow the one-based Warsaw-basis convention.
enum class Generation {
  first = 1,
  second = 2,
  third = 3
};

// Separate label types keep the number of flavor indices explicit.
enum class SMEFTPar { CphiWB, CphiD };
enum class Wilson2 { Cphil1, Cphil3, Cphie, Cphiq1, Cphiq3, Cphiu, Cphid };
enum class Wilson4 { Cll, Clq1, Clq3, Clu, Cld, Cqe, Ceu, Ced, Cle, Cee, Ceq };

// Optional short names retain the selector type and its required flavor rank.
constexpr SMEFTPar CphiWB = SMEFTPar::CphiWB;
constexpr SMEFTPar CphiD  = SMEFTPar::CphiD;
constexpr Wilson2 Cphil1 = Wilson2::Cphil1, Cphil3 = Wilson2::Cphil3,
                  Cphie = Wilson2::Cphie, Cphiq1 = Wilson2::Cphiq1,
                  Cphiq3 = Wilson2::Cphiq3, Cphiu = Wilson2::Cphiu,
                  Cphid = Wilson2::Cphid;
constexpr Wilson4 Cll = Wilson4::Cll, Clq1 = Wilson4::Clq1,
                  Clq3 = Wilson4::Clq3, Clu = Wilson4::Clu,
                  Cld = Wilson4::Cld, Cqe = Wilson4::Cqe,
                  Ceu = Wilson4::Ceu, Ced = Wilson4::Ced,
                  Cle = Wilson4::Cle, Cee = Wilson4::Cee,
                  Ceq = Wilson4::Ceq;

// Defined only in the vertex implementation file, not user interfaces.
struct ChiralWilsonCoefficients;

/*
  Scheme-independent SMEFT input container.

  All 3x3 and 3^4 flavor labels are accepted. Ordinary set() stores ordered
  entries. setIndependent() and getIndependent() work with operator totals.
*/
class SMEFTInput : public inval {
public:
  SMEFTInput();
  SMEFTInput(const SMEFTInput&) = default;
  SMEFTInput& operator=(const SMEFTInput& input);
  explicit SMEFTInput(const inval& smInput);
  SMEFTInput(const inval& smInput, const SMEFTInput& coefficients);

  // Views of the same owned parameter point, for observable/adaptor code.
  const inval& smInput() const { return *this; }
  const SMEFTInput& coefficients() const { return *this; }

  // Lambda is mandatory, uses GeV, and must be finite and positive.
  void setLambdaGeV(double value);
  bool hasLambdaGeV() const { return lambdaIsSet_; }
  double lambdaGeV() const;
  // Returns 1/Lambda^2 in GeV^-2 and also checks that Lambda was set.
  double inverseLambdaSquaredGeV() const;

  using inval::set;
  using inval::get;

  // Coefficient values are stored as supplied; callers provide valid numbers.
  // Bosonic coefficients with no generation indices.
  void set(SMEFTPar coefficient, double value);
  double get(SMEFTPar coefficient) const;

  // Current coefficients C[i,j], with one-based generation labels.
  // Accept integers 1, 2, 3 or the corresponding Generation enum labels;
  // out-of-range generations throw std::out_of_range for both set and get.
  void set(Wilson2 coefficient, int i, int j, double value);
  double get(Wilson2 coefficient, int i, int j) const;
  void set(Wilson2 coefficient, Generation i, Generation j, double value);
  double get(Wilson2 coefficient, Generation i, Generation j) const;

  // For (bar psi_p ... psi_r)(bar chi_s ... chi_t), p,r label the first
  // bilinear and s,t the second. set() replaces the specified entry, and
  // get() returns that entry. Matching sums the contributing permutations
  // of Cll and Cee. No flavor symmetry or Hermiticity is imposed by set().
  // Ceq[p,r,s,t] remains an alternative spelling of Cqe[s,t,p,r].
  // Generation labels follow the same 1, 2, 3 convention as Wilson2.
  void set(Wilson4 coefficient, int p, int r, int s, int t, double value);
  double get(Wilson4 coefficient, int p, int r, int s, int t) const;
  void set(Wilson4 coefficient, Generation p, Generation r,
           Generation s, Generation t, double value);
  double get(Wilson4 coefficient, Generation p, Generation r,
             Generation s, Generation t) const;

  // Replace one independent real coefficient. Split the total equally over
  // distinct labels of the same operator and fill its Hermitian conjugate
  // with the same normalization. Cll[1122] and Cll[1221] stay independent.
  // getIndependent() sums the current entries for the requested operator
  // only. A distinct Hermitian conjugate has its own total. get() continues
  // to read one entry. See docs/SMEFT_IMPLEMENTATION.md.
  void setIndependent(Wilson4 coefficient, int p, int r, int s, int t,
                      double total);
  double getIndependent(Wilson4 coefficient, int p, int r, int s, int t) const;
  void setIndependent(Wilson4 coefficient, Generation p, Generation r,
                      Generation s, Generation t, double total);
  double getIndependent(Wilson4 coefficient, Generation p, Generation r,
                        Generation s, Generation t) const;

  // Reset every Wilson coefficient to zero without changing Lambda.
  void clearWilsonCoefficients();

protected:
  // Copy stored values without calling virtual compute(). Base assignment
  // recomputes afterward; SMEFTvalGmu assignment instead copies the resolved
  // values together with its Delta-r evaluator, without recomputing.
  void copyInputs(const SMEFTInput& input);

private:
  // Internal particle lookup used to select coefficient generation indices.
  // It neither changes coefficients nor calculates observables. Only the
  // vertex/contact matching routines may use it; it is not a public SMEFTInput API.
  // These friends use the private flavor lookup; coefficients are read via get().
  friend struct ChiralWilsonCoefficients;
  friend Cplx coeff4f(Fermion initial, Fermion final,
                      Current initialCurrent, Current finalCurrent,
                      const SMEFTInput& input);

  enum class FermionCategory {
    neutrino,
    chargedLepton,
    upQuark,
    downQuark
  };
  struct FermionInfo {
    Generation generation;
    FermionCategory category;
  };
  // Maps the existing GRIFFIN particle identifiers; rejects unsupported ones.
  // The shared mapping is implemented in SMEFTInput.cc.
  static FermionInfo lookupFermion(Fermion type);

  // Fixed-size storage stays separate from inval::data so assigning SM inputs
  // through an inval reference preserves the coefficients and Lambda.
  typedef array<double, 9> Matrix3;
  typedef array<double, 81> Tensor4;

  static size_t generationIndex(Generation generation);
  static size_t matrixIndex(Generation i, Generation j);
  // Return the tensor slot and ordered flavor offset, including Ceq/Cqe.
  static pair<size_t,size_t> tensorIndices(Wilson4 coefficient,
      Generation p, Generation r, Generation s, Generation t);
  struct OperatorSlots;

  // lambdaIsSet_ distinguishes an omitted scale from any numerical value.
  double lambdaGeV_;
  bool lambdaIsSet_;

  array<double, 2> scalarCoefficients_;
  array<Matrix3, 7> matrixCoefficients_;
  // Ceq aliases Cqe, so eleven public labels need only ten tensors.
  array<Tensor4, 10> tensorCoefficients_;
};

} // namespace griffin

#endif // GRIFFIN_SMEFT_INPUT_H
