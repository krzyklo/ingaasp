#include <Rcpp.h>
using namespace Rcpp;
#include <math.h>
#include <algorithm>
#include "constants.h"

// In(1-x-z)Ga(x)Al(z)As on InP, x = Ga, z = Al. The paper calls Al y.
// J. Minch et al., IEEE JQE 35(5) 1999, eq. (2), (4)-(15), Table I.

// eq. (2), linear interpolation between InAs, GaAs and AlAs
static double AQ_interp(double InAs, double GaAs, double AlAs, double x, double z) {
	return(InAs*(1-x-z) + GaAs*x + AlAs*z);
}

//' AlInGaAs unstrained bandgap Eg in eV from polynomial eq. 4
//'
//' Strain effects are not included.
//'
//' @param x Ga molar fraction
//' @param z Al molar fraction
//' @export
// [[Rcpp::export]]
double AQ_Eg_unstrained(double x, double z) {
	return(0.36 + 2.093*z + 0.629*x + 0.577*z*z + 0.436*x*x + 1.013*x*z - 2.0*x*z*(1-x-z));
}

//' AlInGaAs strain in absolute units from X and Z
//'
//' In-plane strain on InP substrate, eq. 5. Positive is tensile.
//'
//' @param x Ga molar fraction
//' @param z Al molar fraction
//' @export
// [[Rcpp::export]]
double AQ_eps_xz_f1(double x, double z) {
	double a = AQ_interp(a0_InAs, a0_GaAs, a0_AlAs, x, z);
	return((a0_InP - a) / a);
}

//' AlInGaAs bandgap Eg in eV from X and Z, with strain
//'
//' Smaller of the heavy hole and light hole bandgaps, eq. 14 and 15.
//'
//' @param x Ga molar fraction
//' @param z Al molar fraction
//' @export
// [[Rcpp::export]]
double AQ_Eg_XZ(double x, double z) {
	double eps = AQ_eps_xz_f1(x, z);
	double c11 = AQ_interp(c11_InAs, c11_GaAs, c11_AlAs, x, z);
	double c12 = AQ_interp(c12_InAs, c12_GaAs, c12_AlAs, x, z);
	double ac = AQ_interp(ac_InAs, ac_GaAs, ac_AlAs, x, z);
	double av = AQ_interp(av_InAs, av_GaAs, av_AlAs, x, z);
	double b = AQ_interp(b_InAs, b_GaAs, b_AlAs, x, z);
	double dEc = 2*ac*(1 - c12/c11)*eps;           // eq. 7
	double P = -2*av*(1 - c12/c11)*eps;            // eq. 11
	double Q = -b*(1 + 2*c12/c11)*eps;             // eq. 13
	double Eg0 = AQ_Eg_unstrained(x, z);
	double Echh = Eg0 + dEc - (-P - Q);            // eq. 8, 14
	double Eclh = Eg0 + dEc - (-P + Q);            // eq. 9, 15
	return(std::min(Echh, Eclh));
}

//' AlInGaAs Z from X and strain
//'
//' Lattice constant is linear in x and z, so z follows directly from
//' the strain. Result can lie outside 0..1-x.
//'
//' @param x Ga molar fraction
//' @param eps_xy Strain in absolute units
//' @export
// [[Rcpp::export]]
double AQ_Z_XStrain(double x, double eps_xy) {
	double a = a0_InP / (eps_xy + 1);
	return((a - a0_InAs - x*(a0_GaAs - a0_InAs)) / (a0_AlAs - a0_InAs));
}

static double AQ_Eg_on_line(double x, double eps_xy, double Eg) {
	double z = std::min(std::max(AQ_Z_XStrain(x, eps_xy), 0.0), 1 - x);
	return(AQ_Eg_XZ(x, z) - Eg);
}

//' AlInGaAs X from Eg and strain
//'
//' Searches the constant strain line inside the composition triangle,
//' including its ends, for the composition with bandgap Eg.
//'
//' @param Eg bandgap in eV
//' @param eps_xy Strain in absolute units
//' @return x (Ga) molar fraction, NA when no composition has Eg and strain
//' @export
// [[Rcpp::export]]
double AQ_X_EgStrain(double Eg, double eps_xy) {
	double a = a0_InP / (eps_xy + 1);
	double x_z0 = (a - a0_InAs) / (a0_GaAs - a0_InAs);   // z = 0
	double x_z1 = (a - a0_AlAs) / (a0_GaAs - a0_AlAs);   // z = 1 - x
	double lo = std::max(0.0, std::min(x_z0, x_z1));
	double hi = std::min(1.0, std::max(x_z0, x_z1));
	if (lo > hi) {
		if (lo - hi > 1e-12) return(NA_REAL);
		hi = lo;
	}
	const int n = 200;
	const double Eg_tol = 1e-10;
	double x_prev = lo, f_prev = AQ_Eg_on_line(lo, eps_xy, Eg);
	if (std::abs(f_prev) < Eg_tol) return(lo);
	for (int i = 1; i <= n; i++) {
		double x = lo + (hi - lo) * i / n;
		double f = AQ_Eg_on_line(x, eps_xy, Eg);
		if (std::abs(f) < Eg_tol) return(x);
		if ((f_prev < 0) != (f < 0)) {
			double l = x_prev, h = x, fl = f_prev;
			for (int k = 0; k < 200 && h - l > 1e-14; k++) {
				double m = (l + h) / 2, fm = AQ_Eg_on_line(m, eps_xy, Eg);
				if ((fl < 0) == (fm < 0)) { l = m; fl = fm; } else { h = m; }
			}
			return((l + h) / 2);
		}
		x_prev = x; f_prev = f;
	}
	return(NA_REAL);
}
