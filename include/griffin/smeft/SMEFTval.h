/*
  SMEFTval.h: supplied-mass SMEFT inputs with SMval-style pole conversion.

  MW, MZ, GamW and GamZ are running-width inputs. Their complex-pole
  (fixed-width) values are recomputed by compute() after each input change.
  Neither Wilson coefficients nor Gmu change the supplied masses or widths.
  Use the base SMEFTInput for already-resolved pole-only inputs, or
  SMEFTvalGmu to derive the W mass and width from Gmu.
*/

#ifndef GRIFFIN_SMEFT_VAL_H
#define GRIFFIN_SMEFT_VAL_H

#include "griffin/smeft/SMEFTInput.h"

namespace griffin {

class SMEFTval : public SMEFTInput {
public:
  SMEFTval() = default;
  SMEFTval(const SMEFTval&) = default;
  SMEFTval& operator=(const SMEFTval&) = default;
  explicit SMEFTval(const inval& input) : SMEFTInput(input) { compute(); }
  explicit SMEFTval(const SMEFTInput& input) : SMEFTInput(input) { compute(); }
  SMEFTval(const inval& input, const SMEFTInput& coefficients)
    : SMEFTInput(input,coefficients) { compute(); }

protected:
  void compute() override
  {
    // Copies of smaller inval objects still need room for all mass slots.
    if(data.size() <= GamZ) data.resize(GamZ+1,NAN);
    // Always read the running-width slots: repeated updates cannot convert
    // a pole mass twice. Missing members of a pair invalidate its pole slots.
    const double wConversion = sqrt(1+sqr(data[GamW]/data[MW]));
    data[MWc] = data[MW]/wConversion;
    data[GamWc] = data[GamW]/wConversion;
    const double zConversion = sqrt(1+sqr(data[GamZ]/data[MZ]));
    data[MZc] = data[MZ]/zConversion;
    data[GamZc] = data[GamZ]/zConversion;
  }
};

} // namespace griffin

#endif // GRIFFIN_SMEFT_VAL_H
