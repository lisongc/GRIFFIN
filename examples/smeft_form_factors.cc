// Choose the SM precision in electron FA, SW and FV, keeping the SMEFT inputs fixed.
// The NNLO choice uses SMNNLO, which also includes selected higher-loop terms.
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <griffin/smeft/SMEFTval.h>
#include <griffin/smeft/EWPO_smeft.h>

using namespace std;

int main() try
{
  using namespace griffin;

  // 1. Supply the same ordinary inputs for every precision choice.
  SMEFTval point;
  point.set(InputPar::al,1.0/137.03599976);
  point.set(InputPar::MW,80.377);
  point.set(InputPar::MZ,91.1876);
  point.set(InputPar::GamW,2.085);
  point.set(InputPar::GamZ,2.4952);
  point.set(InputPar::MH,125.1);
  point.set(InputPar::MT,172.5);
  point.set(InputPar::MB,2.87);
  point.set(InputPar::MC,0.652);
  point.set(InputPar::ML,1.777);
  point.set(InputPar::ME,0.0);
  point.set(InputPar::MM,0.0);
  point.set(InputPar::MU,0.0);
  point.set(InputPar::MD,0.0);
  point.set(InputPar::MS,0.0);
  point.set(InputPar::als,0.1179);
  point.set(InputPar::Delal,0.059);

  // 2. Add one Wilson coefficient to the same input. SMEFTval converts
  // running-width masses after setters and keeps the supplied MW fixed.
  point.setLambdaGeV(1000.0);
  point.set(SMEFTPar::CphiWB,0.01);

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
  cout << "Electron SM + SMEFT form factors: CphiWB = 0.01, Lambda = 1000 GeV\n"
            << "NNLO includes the selected higher-loop terms in SMNNLO.\n"
            << setprecision(12)
            << left << setw(20) << "SM precision"
            << setw(20) << "FA" << setw(20) << "SW" << "FV\n";
  for(unsigned i=0;i<3;++i)
  {
    if(!isfinite(fa[i]) || !isfinite(sw[i]) || !isfinite(fv[i]))
      throw runtime_error("smeft_form_factors: nonfinite FA, SW or FV result");
    cout << setw(20) << labels[i] << setw(20) << fa[i]
              << setw(20) << sw[i] << fv[i] << '\n';
  }
  // At this input point all three choices must give distinct form factors.
  if(fa[0]==fa[1] || fa[1]==fa[2] || fa[0]==fa[2]
      || sw[0]==sw[1] || sw[1]==sw[2] || sw[0]==sw[2]
      || fv[0]==fv[1] || fv[1]==fv[2] || fv[0]==fv[2])
    throw runtime_error("smeft_form_factors: expected distinct LO, NLO and NNLO form factors");
  return 0;
}
catch(const exception& error)
{
  cerr << error.what() << '\n';
  return 1;
}
