/* SMval.h: define input class that converts PDG masses to complex-pole masses
   for MW,MZ */

#ifndef __SMval__
#define __SMval__

#include "griffin/core/classes.h"

namespace griffin {

// Running-width inputs and derived pole values use separate, explicit keys.
// Including this header never changes the meaning of another header's inputs.

/* input parameter class for SM computations in the complex pole scheme;
   it computes the complex poles masses from user-provided masses in the
   running-width scheme */

class SMval : public inval {
protected:
  void compute(void)
  {
    data[index(InputPar::MWc)] = data[index(InputPar::MW)]
        /sqrt(1+sqr(data[index(InputPar::GamW)]
                  /data[index(InputPar::MW)]));
    data[index(InputPar::GamWc)] = data[index(InputPar::GamW)]
        /sqrt(1+sqr(data[index(InputPar::GamW)]
                  /data[index(InputPar::MW)]));
    data[index(InputPar::MZc)] = data[index(InputPar::MZ)]
        /sqrt(1+sqr(data[index(InputPar::GamZ)]
                  /data[index(InputPar::MZ)]));
    data[index(InputPar::GamZc)] = data[index(InputPar::GamZ)]
        /sqrt(1+sqr(data[index(InputPar::GamZ)]
                  /data[index(InputPar::MZ)]));
  }
public:
  using inval::inval;
  SMval(void) : inval() {};
  SMval(const inval& copyfrom) : inval(copyfrom) {};
};

} // namespace

#endif // __SMval__
