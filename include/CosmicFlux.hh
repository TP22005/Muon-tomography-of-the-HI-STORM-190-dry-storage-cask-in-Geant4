// Sea-level cosmic-muon flux: Guan et al., arXiv:1509.06176 (modified Gaisser parametrisation).
//   dI/dE = 0.14 [E (1 + 3.64/(E cos*^1.29))]^-2.7 [1/(1 + 1.1 E cos*/115) + 0.054/(1 + 1.1 E cos*/850)]
//   cm^-2 s^-1 sr^-1 GeV^-1, E = total muon energy in GeV, cos* = effective cos(zenith) (Earth curvature).
// A horizontal plane is crossed by I(E,theta) cos(theta) per unit area and solid angle, so for the generator
// dN/(dcos dE) ~ I(E,theta) cos(theta); with I ~ cos^2 this is the cos^3 law of the horizontal-plane flux.
#ifndef CosmicFlux_h
#define CosmicFlux_h 1

#include <algorithm>
#include <cmath>

namespace B1 { namespace CosmicFlux {

inline constexpr double kMuonMass = 0.105658;   // GeV
inline constexpr double kEmin = 0.1, kEmax = 100.0;   // kinetic energy range, GeV

inline double CosStar(double c)
{
    const double p1 = 0.102573, p2 = -0.068287, p3 = 0.958633, p4 = 0.0407253, p5 = 0.817285;
    return std::sqrt((c * c + p1 * p1 + p2 * std::pow(c, p3) + p4 * std::pow(c, p5)) / (1.0 + p1 * p1 + p2 + p4));
}

// differential intensity per sr, cm^-2 s^-1 GeV^-1; kinetic energy in GeV
inline double Intensity(double Ekin, double c)
{
    const double E = Ekin + kMuonMass, cs = CosStar(c);
    return 0.14 * std::pow(E * (1.0 + 3.64 / (E * std::pow(cs, 1.29))), -2.7) *
           (1.0 / (1.0 + 1.1 * E * cs / 115.0) + 0.054 / (1.0 + 1.1 * E * cs / 850.0));
}

// horizontal-plane flux density per du and per d(ln E) (unnormalised, without 2*pi)
inline double Weight(double u, double lnE)
{
    const double Ek = std::exp(lnE);
    return Intensity(Ek, u) * u * Ek;
}

// integral of Weight over u in [0,umax], lnE in [ln Emin, ln Emax] (trapezoid, n x n)
inline double Integral(double umax, int n = 1200)
{
    const double l0 = std::log(kEmin), l1 = std::log(kEmax);
    double s = 0.0;
    for (int i = 0; i <= n; ++i) {
        const double u = umax * i / n; const double wu = (i == 0 || i == n) ? 0.5 : 1.0;
        for (int j = 0; j <= n; ++j) {
            const double l = l0 + (l1 - l0) * j / n; const double wl = (j == 0 || j == n) ? 0.5 : 1.0;
            s += wu * wl * Weight(u, l);
        }
    }
    return s * (umax / n) * ((l1 - l0) / n);
}

// fraction of the horizontal-plane flux with cos(theta) <= umax (energy range 0.1-100 GeV)
inline double AngularFraction(double umax) { return Integral(umax) / Integral(1.0); }

// total horizontal-plane flux, muons / m^2 / min, energy range 0.1-100 GeV
inline double HorizontalFluxPerM2Min() { return 2.0 * M_PI * Integral(1.0) * 1.0e4 * 60.0; }

// upper bound of Weight on [0,umax] x [ln Emin, ln Emax] (grid maximum, 5 % safety margin)
inline double WeightMax(double umax)
{
    double m = 0.0; const int n = 400; const double l0 = std::log(kEmin), l1 = std::log(kEmax);
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= n; ++j)
            m = std::max(m, Weight(umax * i / n, l0 + (l1 - l0) * j / n));
    return 1.05 * m;
}

}} // namespace

#endif
