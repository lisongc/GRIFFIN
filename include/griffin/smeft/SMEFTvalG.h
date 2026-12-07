/*
  SMEFTvalG.h: Gmu-derived SMEFT inputs and SM Delta-r precision selection.

  Like SMvalGmu, this is an inval-compatible parameter object. Its compute()
  hook converts running-width Z inputs to pole values and solves the finite
  SMEFT mass equation whenever an SM parameter, Wilson coefficient or Lambda
  changes. The default constructor permits setting inputs one at a time.
  Missing inputs leave the derived W slots undefined until the point is ready.
*/

#ifndef GRIFFIN_SMEFT_VALG_H
#define GRIFFIN_SMEFT_VALG_H

#include <type_traits>

#include "griffin/smeft/SMEFTInput.h"
#include "griffin/sm/deltar.h"

namespace griffin {

class SMEFTvalGmu : public SMEFTInput {
public:
  SMEFTvalGmu() = default;
  explicit SMEFTvalGmu(const SMEFTInput& input);
  SMEFTvalGmu(const SMEFTvalGmu&) = default;
  SMEFTvalGmu& operator=(const SMEFTvalGmu& input);

protected:
  // Precision adapters evaluate Delta r at the current iterate without retaining it.
  using DeltaREvaluator = Cplx (*)(const inval&);
  SMEFTvalGmu(const SMEFTInput& input, DeltaREvaluator evaluateDeltaR);
  void compute() override;

private:
  static Cplx evaluateDefaultDeltaR(const inval& input);
  // A null evaluator selects the analytic tree-level mass equation.
  DeltaREvaluator evaluateDeltaR_ = &evaluateDefaultDeltaR;
};

// Owns one SMEFTInput through the input-class hierarchy. Copies have independent
// parameter values. Observables borrow this object, just as they borrow inval.
// SMEFTvalGmu is sufficient for the default NNLO Delta-r calculation; this
// adapter additionally selects dr_SMLO, dr_SMNLO, or another SM evaluator.
template<typename SMDeltaR = dr_SMNNLO>
class InputPoint : public SMEFTvalGmu {
public:
  explicit InputPoint(const SMEFTInput& input)
    : SMEFTvalGmu(input,std::is_same<SMDeltaR,dr_SMLO>::value
                           ? nullptr : &evaluateDeltaR) {}

private:
  static Cplx evaluateDeltaR(const inval& input)
  { return SMDeltaR(input).result(); }
};

} // namespace griffin

#endif // GRIFFIN_SMEFT_VALG_H
