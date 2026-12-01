// Local contacts and neutral-current amplitudes beyond electron beams.
// Cross-section helpers remain restricted to charged-lepton beams.
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <griffin/SMEFT.h>

namespace {
void printAmplitudes(const char* label, griffin::Fermion initial,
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
  std::cout << '\n' << label << '\n';
  for(unsigned k=0;k<4;++k)
  {
    matrix.setform(initialCurrents[k],finalCurrents[k]);
    std::cout << "  " << names[k] << " = " << matrix.result() << '\n';
  }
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
    input.setCll(two,two,three,three,0.2);
    input.setCle(two,two,three,three,0.1);
    input.setClq3(two,two,two,two,0.3);
    input.setClu(two,two,two,two,0.4);
    input.setCll(two,two,two,two,0.15);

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
    std::cout << "Local reduced contact amplitudes in GeV^-2, Lambda = 1000 GeV.\n"
              << "Each repeated species denotes a fermion-antifermion pair.\n"
              << "These rows need only Wilson coefficients and Lambda.\n"
              << "mu mu -> nu_mu nu_mu remains contact-only: t-channel W is missing.\n\n"
              << std::left << std::setw(32) << "Process"
              << std::right << std::setw(16) << "VV" << std::setw(16) << "VA"
              << std::setw(16) << "AV" << std::setw(16) << "AA" << '\n'
              << std::scientific << std::setprecision(6);
    for(const auto& channel : channels)
    {
      std::cout << std::left << std::setw(32) << channel.name << std::right;
      for(unsigned k=0;k<4;++k)
        std::cout << std::setw(16) << real(fourFermionContactAmplitude(
            channel.initial,channel.final,initialCurrents[k],finalCurrents[k],input));
      std::cout << '\n';
    }

    // Full neutral-current amplitudes additionally need the ordinary SM inputs.
    SMval sm;
    sm.set(MZ,91.1876);
    sm.set(MW,80.377);
    sm.set(GamZ,2.4952);
    sm.set(GamW,2.085);
    sm.set(al,1.0/137.03599976);
    sm.set(als,0.1179);
    sm.set(MH,125.1);
    sm.set(MT,172.5);
    sm.set(MB,2.87);
    sm.set(MC,1.27);
    sm.set(ML,1.777);
    sm.set(MS,0.342);
    sm.set(MU,0.246);
    sm.set(MD,0.246);
    sm.set(MM,0.1057);
    sm.set(ME,0.000511);
    sm.set(Delal,0.059);
    SMEFTInput point(sm,input);
    point.setCphiWB(0.01);
    point.setClq3(two,two,Generation::first,Generation::first,0.3);
    point.setClq1(three,three,Generation::first,Generation::first,-0.2);
    std::cout << "\nFull reduced neutral-current amplitudes in GeV^-2,"
                 " sqrt(s) = 120 GeV, cos(theta) = 0.2.\n"
              << "Default mat_SMNNLO plus finite SMEFT shifts and local contacts.\n"
              << "No spin/color-averaged cross section or PDF convolution is applied.\n";
    printAmplitudes("u u -> mu mu",UQU,MUO,point);
    printAmplitudes("d d -> tau tau",DQU,TAU,point);
    printAmplitudes("nu_mu nu_mu -> u u",NUM,UQU,point);
    return 0;
  }
  catch(const std::exception& error)
  {
    std::cerr << "Contact/amplitude example failed: " << error.what() << '\n';
    return 1;
  }
}
