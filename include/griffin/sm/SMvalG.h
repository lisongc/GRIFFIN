#ifndef GRIFFIN_SM_SMVALG_H
#define GRIFFIN_SM_SMVALG_H

/* SMvalG.h: define input class that converts PDG masses from/to complex-pole 
   masses for MW,MZ, using G_Fermi as input */

#include "griffin/sm/deltar.h"
#include "griffin/sm/SMval.h"

namespace griffin {

/* input class that computes MW and GamW from Gmu, 
   and in addition translates between running-width and complex pole masses */
class SMvalGmu : public invalGmu {
protected:
  void compute(void)
  {
    data[index(InputPar::MZc)] = data[index(InputPar::MZ)]
        /sqrt(1+sqr(data[index(InputPar::GamZ)]
                  /data[index(InputPar::MZ)]));
    data[index(InputPar::GamZc)] = data[index(InputPar::GamZ)]
        /sqrt(1+sqr(data[index(InputPar::GamZ)]
                  /data[index(InputPar::MZ)]));
    invalGmu::compute();
    data[index(InputPar::GamWc)] =
        0.3376186*data[index(InputPar::Gmu)]
        *powint(data[index(InputPar::MWc)],3)
        *(1+ 0.2122066*data[index(InputPar::als)]);
    data[index(InputPar::MW)] = data[index(InputPar::MWc)]
        *sqrt(1+sqr(data[index(InputPar::GamWc)]
                  /data[index(InputPar::MWc)]));
    data[index(InputPar::GamW)] = data[index(InputPar::GamWc)]
        *sqrt(1+sqr(data[index(InputPar::GamWc)]
                  /data[index(InputPar::MWc)]));
  }
public:
  using invalGmu::invalGmu;
  SMvalGmu(void) : invalGmu() {};
  SMvalGmu(const inval& copyfrom) : invalGmu(copyfrom) { compute(); };
};

} // namespace

#endif // GRIFFIN_SM_SMVALG_H
