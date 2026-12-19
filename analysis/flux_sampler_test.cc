#include "CosmicFlux.hh"
#include <cstdio>
#include <random>
using namespace B1;
int main(){ std::mt19937_64 g(7); std::uniform_real_distribution<double> U(0,1);
  const double cmax=0.75; const double wmax=CosmicFlux::WeightMax(cmax); const double l0=std::log(CosmicFlux::kEmin), l1=std::log(CosmicFlux::kEmax);
  printf("c,E\n"); for(int i=0;i<2000000;){ double c=cmax*U(g), l=l0+(l1-l0)*U(g); if(U(g)*wmax<=CosmicFlux::Weight(c,l)){printf("%.8f,%.8f\n",c,std::exp(l));++i;} }
  fprintf(stderr,"F_angle=%.5f cos^4=%.5f Phi=%.1f /m2/min wmax=%g\n",CosmicFlux::AngularFraction(cmax),std::pow(cmax,4),CosmicFlux::HorizontalFluxPerM2Min(),wmax);}
