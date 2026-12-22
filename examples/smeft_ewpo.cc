// Compare electron form factors with the same SM order and input scheme.
#include <iomanip>
#include <iostream>

#include <SMEFT.h>

using namespace std;
using namespace griffin;

int main()
{
  // Use the same ordinary inputs as sm_ewpo.cc, in GeV for masses and widths.
  SMval myinput;
  myinput.set(MZ,91.1876); myinput.set(GamZ,2.4952);
  myinput.set(MW,80.377);  myinput.set(GamW,2.085);
  myinput.set(al,1.0/137.03599976); myinput.set(als,0.1179);
  myinput.set(Delal,0.059); myinput.set(Gmu,1.166379e-5);
  myinput.set(MH,125.1); myinput.set(MT,172.5);
  myinput.set(MB,2.877); myinput.set(MC,0.652);
  myinput.set(ML,1.777);
  myinput.set(ME, 0.0);
  myinput.set(MM, 0.0);
  myinput.set(MU, 0.0);
  myinput.set(MD, 0.0);
  myinput.set(MS, 0.0);

  SMEFTval eft(myinput);
  eft.setLambdaGeV(1000.0);

  // Illustrative dimensionless coefficients. The last argument is the value.
  // These five enter the Z-electron vertex in both input schemes.
  eft.set(CphiWB,  0.010);
  eft.set(CphiD,  -0.005);
  eft.set(Cphil1, 1,1,  0.002);
  eft.set(Cphil3, 1,1,  0.003);
  eft.set(Cphie,  1,1, -0.004);

  // Muon decay also enters the Gmu prediction of MW. Here 1 = e and 2 = mu.
  // The combination is Cphil3[11] + Cphil3[22] - (Cll[1221]+Cll[2112])/2.
  // Here Cll[2112] defaults to zero. Setting both entries to 0.004 is equivalent.
  eft.set(Cphil3, 2,2, 0.006);
  eft.set(Cll, 1,2, 2,1, 0.008);

  // Predict MW from Gmu by varying only the SM order of Delta r.
  // The SMEFT corrections stay at tree level in all three predictions.
  // dr_smeft<> and SMEFTvalGmu both use NNLO+ by default.
  const SMvalGmu myinput2(myinput);
  const dr_smeft<dr_SMLO>   eftWithSMDeltaR_LO(eft);
  const dr_smeft<dr_SMNLO>  eftWithSMDeltaR_NLO(eft);
  const dr_smeft<dr_SMNNLO> eftWithSMDeltaR_NNLO(eft);
  cout << "Wilson coefficients at Lambda = " << eft.lambdaGeV() << " GeV\n"
       << "CphiWB = " << eft.get(CphiWB)
       << "    CphiD = " << eft.get(CphiD) << '\n'
       << "Cphil1[11] = " << eft.get(Cphil1,1,1)
       << "    Cphil3[11] = " << eft.get(Cphil3,1,1)
       << "    Cphie[11] = " << eft.get(Cphie,1,1) << '\n'
       << "Cphil3[22] = " << eft.get(Cphil3,2,2)
       << "    Cll[1221] = " << eft.get(Cll,1,2,2,1) << "\n\n"
       << fixed << setprecision(9)
       << "SW = sin^2(theta_eff). NNLO+ includes selected higher-loop terms.\n"
       << "\nSMEFT W mass from Gmu\n"
       << "SM Delta r" << setw(17) << "MW [GeV]" << setw(17) << "pole MW [GeV]" << '\n'
       << "LO        " << setw(17) << eftWithSMDeltaR_LO.get(MW)
                       << setw(17) << eftWithSMDeltaR_LO.get(MWc) << '\n'
       << "NLO       " << setw(17) << eftWithSMDeltaR_NLO.get(MW)
                       << setw(17) << eftWithSMDeltaR_NLO.get(MWc) << '\n'
       << "NNLO+     " << setw(17) << eftWithSMDeltaR_NNLO.get(MW)
                       << setw(17) << eftWithSMDeltaR_NNLO.get(MWc) << '\n';

  // Vary the SM form factors at a fixed mass point for each theory.
  // The direct SMEFT corrections stay at tree level throughout.
  const inval* smPoints[] = {&myinput,&myinput2};
  const SMEFTInput* eftPoints[] = {&eft,&eftWithSMDeltaR_NNLO};
  for(unsigned i=0;i<2;++i)
  {
    const inval& sm = *smPoints[i];
    const SMEFTInput& point = *eftPoints[i];
    cout << (i == 0 ? "\nMW input" : "\nGmu input (NNLO+ Delta r)")
         << "\nPole MW [GeV]    SM " << sm.get(MWc) << "    SMEFT " << point.get(MWc)
         << "\nElectron form factors with tree-level SMEFT shifts\n"
         << "SM order  Theory" << setw(16) << "FA" << setw(16) << "SW"
         << setw(16) << "FV" << '\n'
         << "LO        SM    " << setw(16) << real(FA_SMLO(ELE,sm).result())
         << setw(16) << real(SW_SMLO(ELE,sm).result())
         << setw(16) << real(FV_SMLO(ELE,sm).result()) << '\n'
         << "LO        SMEFT " << setw(16) << real(FA_smeft<FA_SMLO>(ELE,point).result())
         << setw(16) << real(SW_smeft<SW_SMLO>(ELE,point).result())
         << setw(16) << real(FV_smeft<FV_SMLO>(ELE,point).result()) << '\n'
         << "NLO       SM    " << setw(16) << real(FA_SMNLO(ELE,sm).result())
         << setw(16) << real(SW_SMNLO(ELE,sm).result())
         << setw(16) << real(FV_SMNLO(ELE,sm).result()) << '\n'
         << "NLO       SMEFT " << setw(16) << real(FA_smeft<FA_SMNLO>(ELE,point).result())
         << setw(16) << real(SW_smeft<SW_SMNLO>(ELE,point).result())
         << setw(16) << real(FV_smeft<FV_SMNLO>(ELE,point).result()) << '\n'
         << "NNLO+     SM    " << setw(16) << real(FA_SMNNLO(ELE,sm).result())
         << setw(16) << real(SW_SMNNLO(ELE,sm).result())
         << setw(16) << real(FV_SMNNLO(ELE,sm).result()) << '\n'
         << "NNLO+     SMEFT " << setw(16) << real(FA_smeft<FA_SMNNLO>(ELE,point).result())
         << setw(16) << real(SW_smeft<SW_SMNNLO>(ELE,point).result())
         << setw(16) << real(FV_smeft<FV_SMNNLO>(ELE,point).result()) << '\n';
  }
  return 0;
}
