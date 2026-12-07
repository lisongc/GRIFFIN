// Massless, unpolarized Bhabha cross sections checked against QED and direct
// photon/Z spin sums, independently of the reduced-amplitude angular formula.
#include "griffin/core/tools.h"
#include "griffin/sm/ff0.h"
#include "griffin/sm/EWPOZ2.h"
#include "griffin/sm/SMval.h"
#include "griffin/sm/xscnnlo2.h"
#include "griffin/smeft/xsc_smeft.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace std;
using namespace griffin;

typedef array<Cplx,4> Spinor;
typedef array<Spinor,4> DiracMatrix;
typedef array<Cplx,6> Amplitudes;
static const double toPB=0.38937966e9;

static void require(bool condition,const string& message)
{ if(!condition) throw runtime_error(message); }

static void close(Cplx actual,Cplx expected,const string& message)
{
  if(!isfinite(real(actual)) || !isfinite(imag(actual))
      || !isfinite(real(expected)) || !isfinite(imag(expected))
      || abs(actual-expected)>1e-25+2e-11*max(abs(actual),abs(expected)))
    throw runtime_error(message);
}

template<class Call> static void rejects(Call call,const string& message)
{
  try { call(); } catch(const domain_error&) { return; }
  throw runtime_error(message);
}

static DiracMatrix product(const DiracMatrix& a,const DiracMatrix& b)
{
  DiracMatrix result={};
  for(unsigned i=0;i<4;++i)
    for(unsigned j=0;j<4;++j)
      for(unsigned k=0;k<4;++k) result[i][j]+=a[i][k]*b[k][j];
  return result;
}

struct DiracAlgebra {
  array<DiracMatrix,4> gamma;
  DiracMatrix identity,gamma5;
  DiracAlgebra() : gamma(),identity(),gamma5()
  {
    for(unsigned i=0;i<4;++i)
    {
      identity[i][i]=1;
      gamma[0][i][i]=i<2 ? 1 : -1;
    }
    gamma[1][0][3]=gamma[1][1][2]=1;
    gamma[1][2][1]=gamma[1][3][0]=-1;
    gamma[2][0][3]=gamma[2][3][0]=-I;
    gamma[2][1][2]=gamma[2][2][1]=I;
    gamma[3][0][2]=gamma[3][3][1]=1;
    gamma[3][1][3]=gamma[3][2][0]=-1;
    gamma5=product(product(product(gamma[0],gamma[1]),gamma[2]),gamma[3]);
    for(auto& row:gamma5) for(auto& value:row) value*=I;
    // Validate the reference algebra itself: {gamma^mu,gamma^nu}=2g^mu nu.
    for(unsigned mu=0;mu<4;++mu)
      for(unsigned nu=0;nu<4;++nu)
      {
        const DiracMatrix ab=product(gamma[mu],gamma[nu]);
        const DiracMatrix ba=product(gamma[nu],gamma[mu]);
        for(unsigned i=0;i<4;++i)
          for(unsigned j=0;j<4;++j)
            close(ab[i][j]+ba[i][j],
                  mu==nu && i==j ? (mu==0 ? 2 : -2) : 0,
                  "reference Clifford algebra");
      }
  }
};

// u=sqrt(E)(chi, sigma.n chi), v=sqrt(E)(sigma.n chi, chi).
// The two fixed chi spin states give sum u ubar = sum v vbar = slash(p).
static Spinor spinor(double energy,double nx,double nz,unsigned spin,bool antiparticle)
{
  const Cplx chi[2]={spin==0 ? 1.0 : 0.0,spin==1 ? 1.0 : 0.0};
  const Cplx lower[2]={nz*chi[0]+nx*chi[1],nx*chi[0]-nz*chi[1]};
  Spinor result;
  for(unsigned i=0;i<2;++i)
  {
    result[i]=sqrt(energy)*(antiparticle ? lower[i] : chi[i]);
    result[i+2]=sqrt(energy)*(antiparticle ? chi[i] : lower[i]);
  }
  return result;
}

static Cplx bilinear(const Spinor& left,const DiracMatrix& gamma,const Spinor& right)
{
  Cplx result=0;
  for(unsigned i=0;i<4;++i)
    for(unsigned j=0;j<4;++j)
      result+=(i<2 ? 1.0 : -1.0)*conj(left[i])*gamma[i][j]*right[j];
  return result;
}

// Directly square the original s- and t-channel Feynman amplitudes; no Fierz
// transformation or six-coefficient angular expression is used here.
static double diagramSpinSum(double s,double c,double photon,double zv,double za,
                             double mz,double width)
{
  const DiracAlgebra d;
  array<DiracMatrix,4> zvertex=d.gamma;
  for(unsigned mu=0;mu<4;++mu)
  {
    const DiracMatrix axial=product(d.gamma[mu],d.gamma5);
    for(unsigned i=0;i<4;++i)
      for(unsigned j=0;j<4;++j)
        zvertex[mu][i][j]=zv*d.gamma[mu][i][j]-za*axial[i][j];
  }
  const double energy=sqrt(s)/2,sine=sqrt(max(0.0,1-c*c)),t=-s*(1-c)/2;
  const Cplx ds=1.0/Cplx(s-mz*mz,mz*width);
  const double dt=1.0/(t-mz*mz);
  double result=0;
  for(unsigned spins=0;spins<16;++spins)
  {
    const Spinor u1=spinor(energy,0,1,spins&1,false);
    const Spinor v2=spinor(energy,0,-1,(spins>>1)&1,true);
    const Spinor u3=spinor(energy,sine,c,(spins>>2)&1,false);
    const Spinor v4=spinor(energy,-sine,-c,(spins>>3)&1,true);
    Cplx amplitude=0;
    for(unsigned mu=0;mu<4;++mu)
    {
      const DiracMatrix& g=d.gamma[mu];
      const DiracMatrix& z=zvertex[mu];
      amplitude+=(mu==0 ? 1.0 : -1.0)*(
          photon*photon*(bilinear(v2,g,u1)*bilinear(u3,g,v4)/s
                       -bilinear(u3,g,u1)*bilinear(v2,g,v4)/t)
          +ds*bilinear(v2,z,u1)*bilinear(u3,z,v4)
          -dt*bilinear(u3,z,u1)*bilinear(v2,z,v4));
    }
    result+=norm(amplitude)/4;
  }
  return result;
}

// Independent spin sum of the six bilinears, including arbitrary complex
// scalar coefficients. This checks interference rather than copying the
// angular polynomial from tools.cc or the legacy Bhabha example.
static double reducedSpinSum(double s,double c,const Amplitudes& a)
{
  const DiracAlgebra d;
  array<DiracMatrix,4> axial;
  for(unsigned mu=0;mu<4;++mu) axial[mu]=product(d.gamma[mu],d.gamma5);
  const double energy=sqrt(s)/2,sine=sqrt(max(0.0,1-c*c));
  double result=0;
  for(unsigned spins=0;spins<16;++spins)
  {
    const Spinor u1=spinor(energy,0,1,spins&1,false);
    const Spinor v2=spinor(energy,0,-1,(spins>>1)&1,true);
    const Spinor u3=spinor(energy,sine,c,(spins>>2)&1,false);
    const Spinor v4=spinor(energy,-sine,-c,(spins>>3)&1,true);
    Cplx amplitude=0;
    for(unsigned mu=0;mu<4;++mu)
    {
      const Cplx vi=bilinear(v2,d.gamma[mu],u1),vf=bilinear(u3,d.gamma[mu],v4);
      const Cplx ai=bilinear(v2,axial[mu],u1),af=bilinear(u3,axial[mu],v4);
      amplitude+=(mu==0 ? 1.0 : -1.0)*(a[0]*vi*vf-a[1]*ai*vf-a[2]*vi*af+a[3]*ai*af);
    }
    amplitude+=a[4]*bilinear(v2,d.identity,u1)*bilinear(u3,d.identity,v4)
              +a[5]*bilinear(v2,d.gamma5,u1)*bilinear(u3,d.gamma5,v4);
    result+=norm(amplitude)/4;
  }
  return result;
}

template<class Matrix> static Amplitudes amplitudes(Matrix matrix)
{
  const Current initial[]={VEC,AXV,VEC,AXV,SCA,PSC};
  const Current final[]={VEC,VEC,AXV,AXV,SCA,PSC};
  Amplitudes values;
  for(unsigned i=0;i<6;++i)
  {
    matrix.setform(initial[i],final[i]);
    values[i]=matrix.result();
  }
  return values;
}

static SMval makeInput()
{
  SMval input;
  input.set(MZ,91.1876); input.set(MW,80.377);
  input.set(GamZ,2.4952); input.set(GamW,2.085);
  input.set(al,1.0/137.03599976); input.set(als,0.1179);
  input.set(MH,125.1); input.set(MT,172.5); input.set(MB,2.87);
  input.set(MC,1.27); input.set(ML,1.777); input.set(MM,0.1057);
  input.set(ME,0.000511); input.set(MS,0.342);
  input.set(MU,0.246); input.set(MD,0.246);
  input.set(Delal,0.059); input.set(Gmu,1.166379e-5);
  return input;
}

static void testSuppliedAmplitudes()
{
  const double alpha=1.0/137.03599976,e2=4*Pi*alpha;
  unsigned qedPoints=0;
  for(double energy:{10.0,91.1876,120.0})
    for(double c:{-0.99,-0.8,0.0,0.2,0.6,0.95,0.999})
    {
      const double s=energy*energy,t=-s*(1-c)/2;
      const Amplitudes a={{e2/s+e2/(2*t),0,0,e2/(2*t),e2/t,e2/t}};
      // QED result from independently squaring the two diagrams:
      // d sigma/dc = pi alpha^2/(2s) * (3+c^2)^2/(1-c)^2.
      const double expected=Pi*alpha*alpha/(2*s)*sqr(3+c*c)/sqr(1-c);
      close(differentialCrossSectionFromAmplitudes(a,ELE,ELE,s,c),expected,
            "QED Bhabha differential cross section");
      close(differentialCrossSectionFromAmplitudes(a,int(ELE),int(ELE),s,c,toPB),
            expected*toPB,"integer forwarding and pb conversion");
      close(diagramSpinSum(s,c,sqrt(e2),0,0,91.1876,2.4952)/(32*Pi*s),
            expected,"direct QED spinors versus analytic reference");
      ++qedPoints;
    }
  const double s=14400;
  const Amplitudes a={{Cplx(1,.2),Cplx(-.4,.3),Cplx(.1,-.5),
                       Cplx(.7,.2),Cplx(-.3,.8),Cplx(.6,-.4)}};
  for(double c:{-1.0,-.8,0.0,.6,.95,1.0})
  {
    close(differentialCrossSectionFromAmplitudes(a,ELE,ELE,s,c),
          reducedSpinSum(s,c,a)/(32*Pi*s),"complex six-bilinear spin sum");
    for(unsigned k:{4u,5u})
    {
      Amplitudes scalar={}; scalar[k]=Cplx(.3,.4);
      for(Fermion particle:{ELE,MUO,TAU})
        close(differentialCrossSectionFromAmplitudes(scalar,particle,particle,s,c),
              s/(32*Pi)*.25,"SS/PP coefficient and charged-lepton color factor");
    }
    Amplitudes six=a; six[4]=six[5]=0;
    const Cplx ll=six[0]+six[1]+six[2]+six[3],rr=six[0]-six[1]-six[2]+six[3];
    const Cplx lr=six[0]+six[1]-six[2]-six[3],rl=six[0]-six[1]+six[2]-six[3];
    const double chiral=.25*(sqr(1+c)*(norm(ll)+norm(rr))
                            +sqr(1-c)*(norm(lr)+norm(rl)));
    const Fermion initial[]={ELE,ELE,DQU},final[]={MUO,UQU,MUO};
    const double colors[]={1.0,3.0,1.0/3.0};
    for(unsigned i=0;i<3;++i)
      close(differentialCrossSectionFromAmplitudes(six,initial[i],final[i],s,c),
            colors[i]*s/(32*Pi)*chiral,
            "zero-scalar annihilation versus independent chiral square");
  }
  rejects([&]{ differentialCrossSectionFromAmplitudes(a,UQU,UQU,s,0); },
          "six amplitudes bypassed four-quark rejection");
  rejects([&]{ differentialCrossSectionFromAmplitudes(a,NUE,NUE,s,0); },
          "six amplitudes bypassed neutrino-beam rejection");
  cout << "PASS: " << qedPoints << " QED points, complex bilinear spin sums, scalar terms and API checks\n";
}

static void testTreeMatrix()
{
  inval input;
  input.set(al,1.0/137.03599976); input.set(MZc,91.1876);
  input.set(MWc,80.377); input.set(GamZc,2.4952);
  const double photon=vg0(ELE,input),zv=vz0(ELE,input),za=az0(ELE,input);
  const double sw=1-sqr(input.get(MWc)/input.get(MZc));
  cout << "SM tree Bhabha (massless, unpolarized)\n"
       << "sqrt(s) [GeV]  cos(theta)  d sigma/dcos(theta) [pb]\n";
  unsigned points=0;
  for(double energy:{10.0,91.1876,120.0})
    for(double c:{-.8,0.0,.6,.95})
    {
      const double s=energy*energy;
      matel matrix(ELE,ELE,AXV,VEC,za*za,za*za,sw,sw,s,c,input);
      const Cplx original=matrix.result();
      const double reference=diagramSpinSum(s,c,photon,zv,za,
          input.get(MZc),input.get(GamZc))/(32*Pi*s);
      DifferentialCrossSection<matel> crossSection(matrix);
      close(crossSection.result(),reference,"SM tree wrapper versus direct photon/Z diagrams");
      close(differentialCrossSectionFromAmplitudes(amplitudes(matrix),ELE,ELE,s,c),
            reference,"SM tree six coefficients versus direct photon/Z diagrams");
      close(matrix.result(),original,"wrapper mutated original selected current");
      close(crossSection.matrix().result(),original,"wrapper mutated its stored selected current");
      crossSection.setUnitConversion(toPB);
      const double resultPB=crossSection.result();
      close(resultPB,reference*toPB,"wrapper pb conversion");
      crossSection.setkinvar(s,.2);
      close(crossSection.result(),diagramSpinSum(s,.2,photon,zv,za,
            input.get(MZc),input.get(GamZc))/(32*Pi*s)*toPB,"wrapper kinematic update");
      close(matrix.cosTheta(),c,"kinematic update mutated original matrix");
      crossSection.setkinvar(s,1.0);
      rejects([&]{ crossSection.result(); },"wrapper accepted forward Bhabha pole");
      cout << fixed << setprecision(4) << setw(13) << energy << "  " << setw(10) << c
           << "  " << scientific << setprecision(9) << resultPB << '\n';
      ++points;
    }
  cout << "PASS: " << points << " SM tree points versus direct photon/Z spin sums\n";
}

static void testCorrectedMatrix()
{
  const SMval input=makeInput();
  const FA_SMNNLO fa(ELE,input);
  const SW_SMNNLO sw(ELE,input);
  unsigned points=0;
  for(double energy:{90.0,120.0})
    for(double c:{0.0,.5})
    {
      mat_SMNNLO matrix(ELE,ELE,AXV,VEC,fa,fa,sw,sw,energy*energy,c,input);
      const Amplitudes a=amplitudes(matrix);
      // Integration check of the corrected amplitudes and wrapper. This does
      // not independently establish the correctness of the loop corrections.
      const double expected=reducedSpinSum(energy*energy,c,a)/(32*Pi*energy*energy);
      const double result=DifferentialCrossSection<mat_SMNNLO>(matrix).result();
      require(result>0,"corrected SM Bhabha cross section is not positive");
      close(result,expected,"corrected SM wrapper versus six-bilinear spin sum");
      ++points;
    }
  const mat_SMaas aas(ELE,ELE,VEC,VEC,fa,fa,sw,sw,14400,.2,input);
  const mat_SMNNLO2 nnlo2(ELE,ELE,VEC,VEC,fa,fa,sw,sw,14400,.2,input);
  rejects([&]{ DifferentialCrossSection<mat_SMaas>(aas).result(); },
          "Bhabha wrapper bypassed mat_SMaas restriction");
  rejects([&]{ DifferentialCrossSection<mat_SMNNLO2>(nnlo2).result(); },
          "Bhabha wrapper bypassed mat_SMNNLO2 restriction");
  SMEFTInput point(input);
  point.setLambdaGeV(1000.0);
  const matsmeft<matel> eft(ELE,ELE,VEC,VEC,fa,fa,sw,sw,14400,.2,point);
  rejects([&]{ DifferentialCrossSection<matsmeft<matel> >(eft).result(); },
          "Bhabha wrapper bypassed incomplete SMEFT contact restriction");
  cout << "PASS: " << points << " mat_SMNNLO integration points and unsupported-backend guards\n";
}

int main() try
{
  testSuppliedAmplitudes();
  testTreeMatrix();
  testCorrectedMatrix();
  return 0;
}
catch(const exception& error)
{
  cerr << "Bhabha cross-section test failed: " << error.what() << '\n';
  return 1;
}
