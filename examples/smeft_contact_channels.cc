// Local contacts and neutral-current amplitudes beyond electron beams.
// Partonic Drell-Yan rates include initial-spin and initial-color averaging.
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <griffin/SMEFT.h>
#include <griffin/core/tools.h>

using namespace std;

namespace {
void printProcess(const char* label, griffin::Fermion initial,
                  griffin::Fermion final, const griffin::SMEFTInput& input)
{
  using namespace griffin;
  const FA_smeft<> fai(initial,input), faf(final,input);
  const SW_smeft<> swi(initial,input), swf(final,input);
  // A neutrino leg uses equal vector/axial couplings: the matrix does not
  // evaluate its SW object. Standalone neutrino SW.result() is undefined.
  matsmeft<> matrix(initial,final,VEC,VEC,fai,faf,swi,swf,
                   120.0*120.0,0.2,input);
  const Current initialCurrents[] = {VEC,VEC,AXV,AXV};
  const Current finalCurrents[] = {VEC,AXV,VEC,AXV};
  const char* names[] = {"VV","VA","AV","AA"};
  cout << '\n' << label << '\n';
  for(unsigned k=0;k<4;++k)
  {
    matrix.setform(initialCurrents[k],finalCurrents[k]);
    cout << "  " << names[k] << " = " << matrix.result() << '\n';
  }
  if(!isNeutrino(initial))
  {
    const double toPicobarns = 0.38937966e9;
    const DifferentialCrossSection<decltype(matrix)> crossSection(matrix,toPicobarns);
    cout << "  d sigma / d cos(theta) [pb] = " << crossSection.result() << '\n';
  }
  else
    cout << "  Neutrino beam: amplitudes only.\n";
}
} // namespace

int main()
{
  try
  {
    using namespace griffin;
    const auto two = Generation::second;
    const auto three = Generation::third;
    SMEFTInput input;
    input.setLambdaGeV(1000.0);
    input.set(Wilson4::Cll,two,two,three,three,0.2);
    input.set(Wilson4::Cle,two,two,three,three,0.1);
    input.set(Wilson4::Clq3,two,two,two,two,0.3);
    input.set(Wilson4::Clu,two,two,two,two,0.4);
    input.set(Wilson4::Cll,two,two,two,two,0.15);

    const struct { const char* name; Fermion initial; Fermion final; } channels[] = {
      {"mu mu -> tau tau",Fermion::MUO,Fermion::TAU},
      {"mu mu -> nu_mu nu_mu",Fermion::MUO,Fermion::NUM},
      {"nu_mu nu_mu -> nu_tau nu_tau",Fermion::NUM,Fermion::NUT},
      {"mu mu -> c c",Fermion::MUO,Fermion::CQU},
      {"nu_mu nu_mu -> c c",Fermion::NUM,Fermion::CQU},
      {"c c -> nu_mu nu_mu",Fermion::CQU,Fermion::NUM}
    };
    const Current initialCurrents[] = {VEC,VEC,AXV,AXV};
    const Current finalCurrents[] = {VEC,AXV,VEC,AXV};
    cout << "Local reduced contact amplitudes in GeV^-2, Lambda = 1000 GeV.\n"
              << "Each repeated species denotes a fermion-antifermion pair.\n"
              << "These rows need only Wilson coefficients and Lambda.\n"
              << "mu mu -> nu_mu nu_mu remains contact-only: t-channel W is missing.\n\n"
              << left << setw(32) << "Process"
              << right << setw(16) << "VV" << setw(16) << "VA"
              << setw(16) << "AV" << setw(16) << "AA" << '\n'
              << scientific << setprecision(6);
    for(const auto& channel : channels)
    {
      cout << left << setw(32) << channel.name << right;
      for(unsigned k=0;k<4;++k)
        cout << setw(16) << real(fourFermionContactAmplitude(
            channel.initial,channel.final,initialCurrents[k],finalCurrents[k],input));
      cout << '\n';
    }

    // Full neutral-current amplitudes additionally need the ordinary SM inputs.
    SMEFTval point(input);
    point.set(MZ,91.1876);
    point.set(MW,80.377);
    point.set(GamZ,2.4952);
    point.set(GamW,2.085);
    point.set(al,1.0/137.03599976);
    point.set(als,0.1179);
    point.set(MH,125.1);
    point.set(MT,172.5);
    point.set(MB,2.87);
    point.set(MC,1.27);
    point.set(ML,1.777);
    point.set(MS,0.342);
    point.set(MU,0.246);
    point.set(MD,0.246);
    point.set(MM,0.1057);
    point.set(ME,0.000511);
    point.set(Delal,0.059);
    point.set(SMEFTPar::CphiWB,0.01);
    point.set(Wilson4::Clq3,two,two,Generation::first,Generation::first,0.3);
    point.set(Wilson4::Clq1,three,three,Generation::first,Generation::first,-0.2);
    cout << "\nFull reduced neutral-current amplitudes in GeV^-2,"
                 " sqrt(s) = 120 GeV, cos(theta) = 0.2.\n"
              << "Default mat_SMNNLO plus finite SMEFT shifts and local contacts.\n"
              << "Quark-to-lepton rates include spin/color averaging, without PDF convolution.\n"
              << "The angle runs from the incoming quark to the outgoing negative lepton.\n";
    printProcess("u u -> mu mu",UQU,MUO,point);
    printProcess("d d -> tau tau",DQU,TAU,point);
    printProcess("nu_mu nu_mu -> u u",NUM,UQU,point);
    return 0;
  }
  catch(const exception& error)
  {
    cerr << "Contact/amplitude example failed: " << error.what() << '\n';
    return 1;
  }
}
