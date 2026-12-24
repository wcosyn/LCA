#include "pair_waves.h"
#include "lca_error.h"
#include "sphbessel.h"
#include "threej.h"
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_coupling.h>
#include <algorithm>
#include <cmath>

namespace lca {

Nodes gauss_legendre( int n, double a, double b )
{
    // Newton iteration for the zeros of P_n. (The tables that GSL makes for an arbitrary n are accurate to 1e-10 only.)
    Nodes r = { std::vector<double>( n ), std::vector<double>( n ) };
    for( int i= 0; i < (n+1)/2; i++ ) {
        double z = std::cos( M_PI*( i+0.75 )/( n+0.5 ) ), derivative= 0.;
        for( int step= 0; step < 20; step++ ) {
            double p= 1., before= 0.;
            for( int l= 1; l <= n; l++ ) {
                const double next = ( (2.*l-1.)*z*p-(l-1.)*before )/l;
                before= p;
                p= next;
            }
            derivative= n*( z*p-before )/( z*z-1. );
            const double change = p/derivative;
            z-= change;
            if( std::fabs( change ) < 1e-15 ) break;
        }
        const double weight = ( b-a )/( ( 1.-z*z )*derivative*derivative );
        r.x[i]= 0.5*( a+b )-0.5*( b-a )*z;
        r.x[n-1-i]= 0.5*( a+b )+0.5*( b-a )*z;
        r.w[i]= r.w[n-1-i]= weight;
    }
    return r;
}

namespace {
/// The numbers in the recursion of oscillator() that do not depend on r, for l < SIZE and n < SIZE
struct OscillatorConstants {
    static const int SIZE = 64;
    std::array<double, SIZE> first;                      ///< [l] sqrt(2/Gamma(l+3/2))
    std::array<std::array<double, SIZE>, SIZE> inverse;  ///< [l][n] 1/sqrt(n (n+l+1/2))
    std::array<std::array<double, SIZE>, SIZE> previous; ///< [l][n] sqrt((n-1)(n+l-1/2)/(n (n+l+1/2)))
    OscillatorConstants() {
        for (int l = 0; l < SIZE; l++) {
            const double a = l + 0.5;
            first[l] = std::sqrt(2. / std::tgamma(l + 1.5));
            inverse[l][0] = previous[l][0] = 0.;
            for (int n = 1; n < SIZE; n++) {
                inverse[l][n] = 1. / std::sqrt(n * (n + a));
                previous[l][n] = std::sqrt((n - 1.) * (n - 1. + a)) * inverse[l][n];
            }
        }
    }
};
} // namespace

void oscillator(int nmax, int l, double r, double nu, double* out) {
    static const OscillatorConstants table;
    if (l >= OscillatorConstants::SIZE || nmax >= OscillatorConstants::SIZE)
        throw Error("oscillator: n = " + std::to_string(nmax) + ", l = " + std::to_string(l) + " is too large");
    const double root = std::sqrt(nu), y = root * r, t = y * y, a = l + 0.5;
    double power = 1.;
    for (int i = 0; i < l; i++)
        power *= y;
    const std::array<double, OscillatorConstants::SIZE>&inverse = table.inverse[l], &previous = table.previous[l];
    out[0] = table.first[l] * root * std::sqrt(root) * power * std::exp(-0.5 * t);
    if (nmax > 0)
        out[1] = (1. + a - t) * inverse[1] * out[0];
    for (int n = 2; n <= nmax; n++)
        out[n] = (2. * n - 1. + a - t) * inverse[n] * out[n - 1] - previous[n] * out[n - 2];
}

Nodes oscillator_rule(int n, double nu) {
    Nodes rule;
    std::vector<double> R(n + 1);
    const auto value = [&](double r) { oscillator(n, 0, r, nu, R.data()); return R[n] * std::exp(0.5 * nu * r * r); };
    const double limit = std::sqrt((4. * n + 6.) / nu), step = limit / (40. * n);
    double before = value(0.);
    for (double r = step; (int)rule.x.size() < n && r < 2. * limit; r += step) {
        const double here = value(r);
        if ((before < 0.) != (here < 0.)) {
            double a = r - step, b = r;
            const bool negative = before < 0.;
            for (int i = 0; i < 60; i++) {
                const double middle = 0.5 * (a + b);
                ((value(middle) < 0.) == negative ? a : b) = middle;
            }
            rule.x.push_back(0.5 * (a + b));
            oscillator(n, 0, rule.x.back(), nu, R.data());
            double sum = 0.;
            for (int k = 0; k < n; k++)
                sum += R[k] * R[k];
            rule.w.push_back(1. / sum);
        }
        before = here;
    }
    return rule;
}

void bessel_table( int lmax, double q, const std::vector<double>& x, std::vector<std::vector<double>>& table )
{
    table.resize( lmax+1 );
    for( std::vector<double>& t : table ) t.resize( x.size() );
    std::vector<double> all( lmax+1 );
    for( size_t i= 0; i < x.size(); i++ ) {
        if( lmax <= 12 ) {
            for( int l= 0; l <= lmax; l++ ) table[l][i]= sph_bessel_jl( l, q*x[i] );
        } else {
            gsl_sf_bessel_jl_steed_array( lmax, q*x[i], all.data() );
            for( int l= 0; l <= lmax; l++ ) table[l][i]= all[l];
        }
    }
}


double reduced( int l, int K, int lp )
{
    return (l & 1? -1. : 1.)*std::sqrt( (2.*l+1.)*(2.*lp+1.) )*threej::local().get( 2*l, 2*K, 2*lp, 0, 0, 0 );
}

double angular( int K, int S, int lA, int jA, int LA, int lB, int jB, int LB, int J )
{
    const double radial = reduced( lA, K, lB )*reduced( LA, K, LB );
    if( radial == 0. ) {
        return 0.;
    }
    double sum= 0.;
    for( int Lambda= std::max( std::abs( lA-LA ), std::abs( lB-LB ) ); Lambda <= std::min( lA+LA, lB+LB ); Lambda++ ) {
        const double six = gsl_sf_coupling_6j( 2*Lambda, 2*LA, 2*lA, 2*K, 2*lB, 2*LB );
        if( six != 0. ) {
            sum+= ((lB+LA+Lambda) & 1? -1. : 1.)*six*recoupling( lA, S, jA, LA, Lambda, J )*recoupling( lB, S, jB, LB, Lambda, J );
        }
    }
    const int phase = (lA+LA-lB-LB)/2; // even difference: parity
    return (2.*K+1.)*(phase & 1? -1. : 1.)*radial*sum;
}

Interpolation::Interpolation(std::vector<double> candidates, int number, double nu) : nu(nu) {
    while ((int)nodes.size() < number) {
        size_t best = 0;
        double largest = -1.;
        for (size_t i = 0; i < candidates.size(); i++) {
            double value = std::exp(-0.25 * nu * candidates[i] * candidates[i]);
            for (double x : nodes)
                value *= nu * std::fabs(candidates[i] * candidates[i] - x * x);
            if (value > largest) {
                largest = value;
                best = i;
            }
        }
        nodes.push_back(candidates[best]);
        candidates.erase(candidates.begin() + best);
    }
}

Interpolation::Weights Interpolation::weights(double x) const {
    Weights w;
    for (int odd = 0; odd < 2; odd++) {
        for (size_t n = 1; n <= nodes.size(); n++) {
            std::vector<double> row(n);
            for (size_t i = 0; i < n; i++) {
                row[i] = std::exp(0.25 * nu * (nodes[i] * nodes[i] - x * x)) * (odd ? x / nodes[i] : 1.);
                for (size_t j = 0; j < n; j++)
                    if (j != i)
                        row[i] *= (x * x - nodes[j] * nodes[j]) / (nodes[i] * nodes[i] - nodes[j] * nodes[j]);
            }
            w[odd].push_back(row);
        }
    }
    return w;
}

} // namespace lca
