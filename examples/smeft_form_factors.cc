// Choose the SM precision in electron FA, SW and FV, keeping the SMEFT inputs fixed.
// The NNLO choice uses SMNNLO, which also includes selected higher-loop terms.
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <griffin/sm/SMval.h>
#include <griffin/smeft/EWPO_smeft.h>

int main() try
{
  using namespace griffin;

  // 1. Supply the same ordinary inputs for every precision choice.
  SMval sm;
  sm.set(InputPar::al,1.0/137.03599976);
  sm.set(InputPar::MW,80.377);
  sm.set(InputPar::MZ,91.1876);
  sm.set(InputPar::GamW,2.085);
  sm.set(InputPar::GamZ,2.4952);
  sm.set(InputPar::MH,125.1);
  sm.set(InputPar::MT,172.5);
  sm.set(InputPar::MB,2.87);
  sm.set(InputPar::MC,0.652);
  sm.set(InputPar::ML,1.777);
  sm.set(InputPar::ME,0.0);
  sm.set(InputPar::MM,0.0);
  sm.set(InputPar::MU,0.0);
  sm.set(InputPar::MD,0.0);
  sm.set(InputPar::MS,0.0);
  sm.set(InputPar::als,0.1179);
  sm.set(InputPar::Delal,0.059);

  // 2. Copy the converted SM values into the unified input and add one
  // Wilson coefficient. SMEFTInput inherits inval and keeps MW fixed.
  SMEFTInput point(sm);
  point.setLambdaGeV(1000.0);
  point.setCphiWB(0.01);

  // 3. The class inside <...> selects the SM part of each SM + SMEFT result.
  const Fermion f = Fermion::ELE;
  const FA_smeft<FA_SMLO>   faLO(f,point);
  const FA_smeft<FA_SMNLO>  faNLO(f,point);
  const FA_smeft<FA_SMNNLO> faNNLO(f,point);
  const SW_smeft<SW_SMLO>   swLO(f,point);
  const SW_smeft<SW_SMNLO>  swNLO(f,point);
  const SW_smeft<SW_SMNNLO> swNNLO(f,point);
  const FV_smeft<FV_SMLO>   fvLO(f,point);
  const FV_smeft<FV_SMNLO>  fvNLO(f,point);
  const FV_smeft<FV_SMNNLO> fvNNLO(f,point);

  // 4. Evaluate and print the real parts; SW = sin^2(theta_eff).
  const double fa[] = {real(faLO.result()),real(faNLO.result()),real(faNNLO.result())};
  const double sw[] = {real(swLO.result()),real(swNLO.result()),real(swNNLO.result())};
  const double fv[] = {real(fvLO.result()),real(fvNLO.result()),real(fvNNLO.result())};
  const char* labels[] = {"LO", "NLO", "NNLO"};
  std::cout << "Electron SM + SMEFT form factors: CphiWB = 0.01, Lambda = 1000 GeV\n"
            << "NNLO includes the selected higher-loop terms in SMNNLO.\n"
            << std::setprecision(12)
            << std::left << std::setw(20) << "SM precision"
            << std::setw(20) << "FA" << std::setw(20) << "SW" << "FV\n";
  for(unsigned i=0;i<3;++i)
  {
    if(!std::isfinite(fa[i]) || !std::isfinite(sw[i]) || !std::isfinite(fv[i]))
      throw std::runtime_error("smeft_form_factors: nonfinite FA, SW or FV result");
    std::cout << std::setw(20) << labels[i] << std::setw(20) << fa[i]
              << std::setw(20) << sw[i] << fv[i] << '\n';
  }
  // At this input point all three choices must give distinct form factors.
  if(fa[0]==fa[1] || fa[1]==fa[2] || fa[0]==fa[2]
      || sw[0]==sw[1] || sw[1]==sw[2] || sw[0]==sw[2]
      || fv[0]==fv[1] || fv[1]==fv[2] || fv[0]==fv[2])
    throw std::runtime_error("smeft_form_factors: expected distinct LO, NLO and NNLO form factors");
  return 0;
}
catch(const std::exception& error)
{
  std::cerr << error.what() << '\n';
  return 1;
}
