// SM electron form factors and Z widths with MW or Gmu as input.
#include <iomanip>
#include <iostream>

#include <core/tools.h>
#include <sm/EWPOZ2.h>
#include <sm/SMvalG.h>

using namespace std;
using namespace griffin;

int main()
{
  // Running-width masses and widths in GeV. Use mc and mb at the Z scale.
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

  // SMvalGmu replaces MW and GamW, solving for the pole MW with dr_SMNNLO.
  const SMvalGmu myinput2(myinput);
  const inval* points[] = {&myinput,&myinput2};
  cout << fixed << setprecision(9)
       << "SM electron form factors and Z widths\n"
       << "SW = sin^2(theta_eff). NNLO+ includes selected higher-loop terms.\n"
       << "The W mass is fixed across each table.\n";

  for(const inval* point : points)
  {
    const inval& input = *point;
    cout << (point == &myinput ? "\nMW input" : "\nGmu input (NNLO+ Delta r)")
         << "\nMW [GeV] = " << input.get(MW)
         << "    pole MW [GeV] = " << input.get(MWc) << '\n';

    FA_SMLO fa0(ELE,input);   FV_SMLO fv0(ELE,input);
    FA_SMNLO fa1(ELE,input);  FV_SMNLO fv1(ELE,input);
    FA_SMNNLO fa2(ELE,input); FV_SMNNLO fv2(ELE,input);
    cout << setw(12) << "Quantity" << setw(15) << "LO"
         << setw(15) << "NLO" << setw(15) << "NNLO+" << '\n'
         << setw(12) << "Delta r" << setw(15) << real(dr_SMLO(input).result())
         << setw(15) << real(dr_SMNLO(input).result())
         << setw(15) << real(dr_SMNNLO(input).result()) << '\n'
         << setw(12) << "FA" << setw(15) << real(fa0.result())
         << setw(15) << real(fa1.result()) << setw(15) << real(fa2.result()) << '\n'
         << setw(12) << "SW" << setw(15) << real(SW_SMLO(ELE,input).result())
         << setw(15) << real(SW_SMNLO(ELE,input).result())
         << setw(15) << real(SW_SMNNLO(ELE,input).result()) << '\n'
         << setw(12) << "FV" << setw(15) << real(fv0.result())
         << setw(15) << real(fv1.result()) << setw(15) << real(fv2.result()) << '\n';

    // Both width functions change the flavor of the FA and FV objects.
    const Fermion species[] = {ELE,MUO,TAU,NUE,NUM,NUT,UQU,DQU,SQU,CQU,BQU};
    const char* names[] = {"e","mu","tau","nu_e","nu_mu","nu_tau","u","d","s","c","b"};
    cout << "\nZ -> f fbar, running widths [GeV] with QED/QCD radiators\n"
         << setw(12) << "f" << setw(15) << "LO" << setw(15) << "NLO"
         << setw(15) << "NNLO+" << '\n';
    for(unsigned i=0;i<11;++i)
      cout << setw(12) << names[i]
           << setw(15) << partzwidth(fa0,fv0,species[i],input,RUNWIDTHSCHEME)
           << setw(15) << partzwidth(fa1,fv1,species[i],input,RUNWIDTHSCHEME)
           << setw(15) << partzwidth(fa2,fv2,species[i],input,RUNWIDTHSCHEME) << '\n';
    cout << setw(12) << "Total"
         << setw(15) << zwidth(fa0,fv0,input,RUNWIDTHSCHEME)
         << setw(15) << zwidth(fa1,fv1,input,RUNWIDTHSCHEME)
         << setw(15) << zwidth(fa2,fv2,input,RUNWIDTHSCHEME) << '\n';
  }
  return 0;
}
