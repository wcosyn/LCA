#include "pair_density.h"
#include "lca_error.h"
#include "log.h"
#include "projected_links.h"
#include "provenance.h"
#include "spectator_density.h"
#include "tensor_me.h"
#include "threej.h"
#include "wavefunctionp.h"
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <tuple>

namespace lca {

namespace {
typedef ProjectedLinks::State State;

/// Relative wave function of a pair state in one partial wave lp: without and with the correlation operator, for all k
struct Wave {
    int lp; ///< orbital angular momentum after the correlation operator
    std::vector<double> bare; ///< empty if lp is not that of the state
    std::vector<double> full; ///< including the correlation operator
};

/// The partial waves of one pair state; the correlation operator conserves S, j and T
std::vector<Wave> partial_waves( const State& a, const WavefunctionP& wf, const options::Correlations& on, const std::vector<double>& ks )
{
    std::vector<Wave> waves;
    for( int lp= a.l < 2? a.l : a.l-2; lp <= a.l+2; lp+= 2 ) {
        const bool same = lp == a.l;
        double tensor= 0.;
        if( on.tensor && !tensor_me( lp, a.l, a.S, a.j, a.T, tensor ) ) {
            tensor= 0.;
        }
        if( !same && tensor == 0. ) {
            continue;
        }
        const double spinisospin = same && on.spinisospin? (4*a.S-3)*(4*a.T-3) : 0.;
        Wave w = { lp, {}, std::vector<double>( ks.size() ) };
        for( size_t i= 0; i < ks.size(); i++ ) {
            const double p = ks[i]*std::sqrt( 2. ); // momentum of the oscillator coordinate (r1-r2)/sqrt(2)
            const double bare = same? wf.bare.get( a.n, a.l, lp, p ) : 0.;
            if( same ) {
                w.bare.push_back( bare );
            }
            w.full[i]= bare;
            if( same && on.central ) w.full[i]+= wf.central.get( a.n, a.l, lp, p );
            if( tensor != 0. ) w.full[i]+= tensor*wf.tensor.get( a.n, a.l, lp, p );
            if( spinisospin != 0. ) w.full[i]+= spinisospin*wf.spinisospin.get( a.n, a.l, lp, p );
        }
        waves.push_back( std::move( w ) );
    }
    return waves;
}

/// Reduced matrix element <l||C_K||lp> of the spherical harmonics sqrt(4pi/(2K+1)) Y_K
double reduced( int l, int K, int lp )
{
    return (l & 1? -1. : 1.)*std::sqrt( (2.*l+1.)*(2.*lp+1.) )*threej::local().get( 2*l, 2*K, 2*lp, 0, 0, 0 );
}

/// (2K+1) i^(lA+LA-lB-LB) <((lA S)jA LA)J| P_K(cos theta) |((lB S)jB LB)J>, theta = angle between the relative and the c.m. momentum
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
}

const std::vector<std::string>& PairDensity::names()
{
    static const std::vector<std::string> n = { "all", "pp", "nn", "np" };
    return n;
}

int PairDensity::largest_multipole( const NucleusIso& nucleus, bool tensor )
{
    const ProjectedLinks& projected = nucleus.projected_links();
    int largest= 0;
    for( const ProjectedLinks::Link& link : projected.links() ) {
        const State& a = projected.states()[link.a];
        const State& b = projected.states()[link.b];
        if( a.T == b.T ) {
            largest= std::max( largest, std::min( std::min( a.l+b.l+(tensor && a.S == 1? 4 : 0), a.L+b.L ), a.j+b.j ) );
        }
    }
    return largest-(largest & 1);
}

PairDensity::PairDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, const std::vector<double>& P, int Kmax )
    : ks( k ), Ps( P ), Kmax( Kmax )
{
    if( Kmax < 0 || (Kmax & 1) ) {
        throw Error( "PairDensity: Kmax must be even and not negative" );
    }
    const int multipoles = Kmax/2+1;
    for( std::vector<double>& v : values ) {
        v.assign( 2*multipoles*Ps.size()*ks.size(), 0. );
    }
    const ProjectedLinks& projected = nucleus.projected_links();
    const std::vector<State>& states = projected.states();
    const WavefunctionP wf( s.central, s.nu( nucleus.getA() ) );

    std::vector< std::vector<Wave> > waves( states.size() );
    #pragma omp parallel for schedule( dynamic, 4 )
    for( size_t a= 0; a < states.size(); a++ ) {
        waves[a]= partial_waves( states[a], wf, s.corr, ks );
    }

    // links with the same c.m. functions: their relative parts are added first
    std::map< std::array<int,4>, std::vector<const ProjectedLinks::Link*> > by_cm;
    for( const ProjectedLinks::Link& link : projected.links() ) {
        const State& a = states[link.a];
        const State& b = states[link.b];
        if( a.T != b.T || ((a.L-b.L) & 1) ) {
            continue; // T = 0 with 1 is the difference of the two orders of an np pair (odd K), it cancels in their sum
        }
        std::array<int,4> key = {{ a.N, a.L, b.N, b.L }};
        if( std::make_pair( a.N, a.L ) > std::make_pair( b.N, b.L ) ) {
            key= {{ b.N, b.L, a.N, a.L }};
        }
        by_cm[key].push_back( &link );
    }
    std::vector< std::pair< std::array<int,4>, std::vector<const ProjectedLinks::Link*> > > groups( by_cm.begin(), by_cm.end() );
    std::vector< std::array<std::vector<double>, 3> > relative( groups.size() ); // [part][K][k]

    #pragma omp parallel for schedule( dynamic, 1 )
    for( size_t g= 0; g < groups.size(); g++ ) {
        for( std::vector<double>& v : relative[g] ) {
            v.assign( 2*multipoles*ks.size(), 0. );
        }
        std::map< std::array<int,9>, double > known; // angular factors
        for( const ProjectedLinks::Link* link : groups[g].second ) {
            const State& a = states[link->a];
            const State& b = states[link->b];
            const double order = link->a == link->b? 1. : 2.; // (a,b) and (b,a)
            for( const Wave& A : waves[link->a] ) {
                for( const Wave& B : waves[link->b] ) {
                    for( int K= std::max( std::abs( A.lp-B.lp ), std::abs( a.L-b.L ) ); K <= std::min( std::min( Kmax, a.j+b.j ), std::min( A.lp+B.lp, a.L+b.L ) ); K+= 2 ) {
                        IsoMatrixElement strength;
                        for( size_t i= 0; i < link->s.size(); i++ ) {
                            const int J = link->Jmin+(int)i;
                            const std::array<int,9> key = {{ K, a.S, A.lp, a.j, a.L*64+b.L, B.lp, b.j, J, 0 }};
                            const auto found = known.insert( std::make_pair( key, 0. ) );
                            if( found.second ) {
                                found.first->second= angular( K, a.S, A.lp, a.j, a.L, B.lp, b.j, b.L, J );
                            }
                            strength+= link->s[i]*(order*found.first->second);
                        }
                        const double v[3] = { strength.pp_res, strength.nn_res, strength.np_p_res+strength.np_n_res };
                        const bool mf = !A.bare.empty() && !B.bare.empty();
                        for( int type= 0; type < 3; type++ ) {
                            if( v[type] == 0. ) {
                                continue;
                            }
                            double* bare = relative[g][type].data()+(K/2)*ks.size();
                            double* corr = bare+multipoles*ks.size();
                            for( size_t i= 0; i < ks.size(); i++ ) {
                                const double uncorrelated = mf? A.bare[i]*B.bare[i] : 0.;
                                bare[i]+= v[type]*uncorrelated;
                                corr[i]+= v[type]*(A.full[i]*B.full[i]-uncorrelated);
                            }
                        }
                    }
                }
            }
        }
    }

    #pragma omp parallel for schedule( static )
    for( size_t iP= 0; iP < Ps.size(); iP++ ) {
        const double Q = Ps[iP]/std::sqrt( 2. ); // momentum of (r1+r2)/sqrt(2); p^2 dp Q^2 dQ = k^2 dk P^2 dP
        for( size_t g= 0; g < groups.size(); g++ ) {
            const std::array<int,4>& c = groups[g].first;
            const double cm = wf.bare.get( c[0], c[1], c[1], Q )*wf.bare.get( c[2], c[3], c[3], Q );
            for( int type= 0; type < 3; type++ ) {
                for( int part= 0; part < 2; part++ ) {
                    for( int m= 0; m < multipoles; m++ ) {
                        const double* source = relative[g][type].data()+(part*multipoles+m)*ks.size();
                        double* target = values[type].data()+index( Part( part ), 2*m, iP, 0 );
                        for( size_t i= 0; i < ks.size(); i++ ) {
                            target[i]+= cm*source[i];
                        }
                    }
                }
            }
        }
    }
}

double PairDensity::get( Type type, Part part, int K, size_t iP, size_t ik ) const
{
    const size_t i = index( part, K, iP, ik );
    return type == ALL? values[0].at( i )+values[1].at( i )+values[2].at( i ) : values[type-PP].at( i );
}

double PairDensity::at_angle( Type type, Part part, double costheta, size_t iP, size_t ik ) const
{
    double sum= 0.;
    for( int K= 0; K <= Kmax; K+= 2 ) {
        sum+= 0.5*get( type, part, K, iP, ik )*gsl_sf_legendre_Pl( K, costheta );
    }
    return sum;
}

namespace {
/// Isospin projections of the two nucleons, 0: both kinds
std::array<int,2> projections( PairDensity::Type type )
{
    if( type == PairDensity::ALL ) return {{ 0, 0 }};
    return {{ type == PairDensity::PP? 1 : -1, type == PairDensity::NN? -1 : 1 }};
}
}

std::string pair_density_file( const std::string& outputdir, const std::string& name, const options::Settings& s, const options::PairGrid& grid, const PairOutput& out, bool three_body )
{
    const std::array<int,2> t = projections( out.type );
    const auto digit = []( bool on ) { return on? "1" : "0"; };
    std::ostringstream tag;
    tag << s.difference( options::Settings() ) << grid.tag() << ( out.two_body? "" : "_3b" ) << ( three_body? "" : "_2b" );
    if( out.Kmax > 0 ) tag << "_K" << out.Kmax;
    for( size_t i= 0; i < out.angles.size(); i++ ) tag << ( i == 0? "_angles" : "-" ) << out.angles[i];
    if( three_body && !out.triplets ) tag << "_notriplets";
    if( out.normalised ) tag << "_normalised";
    return outputdir+"/dens_td."+std::to_string( t[0] )+std::to_string( t[1] )+"."+digit( s.corr.central )+digit( s.corr.tensor )+digit( s.corr.spinisospin )+"."+name+options::file_suffix( tag.str() );
}

void write_pair_density( const std::string& name, const PairDensity& density, const SpectatorDensity* three, const PairOutput& out, const options::Settings& s, int A, int Z )
{
    if( density.kmax() < out.Kmax ) {
        throw Error( "write_pair_density: the multipoles were calculated up to K = "+std::to_string( density.kmax() )+" only" );
    }
    const std::vector<double> &ks = density.k(), &Ps = density.P();
    // the sum over the pair types, each divided by its norm
    const auto sum = [&]( const std::function<double( int )>& value ) {
        double total= 0.;
        for( int type= 0; type < 3; type++ ) {
            if( out.type == PairDensity::ALL || out.type-PairDensity::PP == type ) total+= value( type )/out.norm[type];
        }
        return total;
    };
    const auto pair_type = []( int type ) { return PairDensity::Type( PairDensity::PP+type ); };

    // columns: for every quantity the parts mf, corr, 3b (as far as they are wanted) and, if there are several of them, the total
    std::vector<std::string> suffixes = { "" };
    for( int K= 2; K <= out.Kmax; K+= 2 ) suffixes.push_back( std::to_string( K ) );
    for( const double angle : out.angles ) {
        std::ostringstream text;
        text << "@" << angle;
        suffixes.push_back( text.str() );
    }
    const size_t multipoles = out.Kmax/2+1;
    const auto has_total = [&]( size_t quantity ) { return out.two_body && ( quantity == 0 || quantity >= multipoles ); };
    std::vector<std::string> columns;
    for( size_t i= 0; i < suffixes.size(); i++ ) {
        if( out.two_body ) columns.insert( columns.end(), { "mf"+suffixes[i], "corr"+suffixes[i] } );
        if( three ) columns.push_back( "3b"+suffixes[i] );
        if( has_total( i ) ) columns.push_back( "total"+suffixes[i] );
    }

    // the names of the channels of the three-body part and the channels of every name; their columns come after all others
    std::vector<std::string> split;
    std::array<int, SpectatorChannel::COUNT> position;
    position.fill( -1 );
    for( int c= 0; c < SpectatorChannel::COUNT && out.triplets && three; c++ ) {
        const SpectatorChannel channel = SpectatorChannel::at( c );
        if( out.type != PairDensity::ALL && out.type-PairDensity::PP != channel.type() ) continue;
        const auto known = std::find( split.begin(), split.end(), channel.name() );
        position[c]= known-split.begin();
        if( known == split.end() ) split.push_back( channel.name() );
    }
    const size_t split_first = columns.size();
    for( const std::string& suffix : suffixes ) {
        for( const std::string& name : split ) columns.push_back( "3b"+suffix+"["+name+"]" );
    }

    std::vector<double> rows( Ps.size()*ks.size()*columns.size() );
    std::array<double, 3> integral = {{ 0., 0., 0. }}; // mf, corr, 3b
    std::vector<double> split_integral( split.size(), 0. );
    const double cell = (ks.size() > 1? ks[1]-ks[0] : 0.)*(Ps.size() > 1? Ps[1]-Ps[0] : 0.);
    std::vector<std::array<double, 3>> first( Ps.size()*ks.size() ); // parts of n2(k, P)
    #pragma omp parallel for collapse( 2 ) schedule( dynamic, 16 )
    for( size_t iP= 0; iP < Ps.size(); iP++ ) {
        for( size_t ik= 0; ik < ks.size(); ik++ ) {
            double* column = rows.data()+(iP*ks.size()+ik)*columns.size();
            double* const split_column = column+split_first;
            std::vector<SpectatorDensity::Channels> spectator; // [K/2], then the angles
            if( three ) {
                spectator= three->channel_multipoles( ks[ik], Ps[iP], out.Kmax );
                for( const double angle : out.angles ) spectator.push_back( three->channels_at_angle( ks[ik], Ps[iP], std::cos( angle*M_PI/180. ) ) );
            }
            for( size_t i= 0; i < suffixes.size(); i++ ) {
                std::array<double, 3> part = {{ 0., 0., 0. }};
                if( i < multipoles ) {
                    for( int p= 0; p < 2 && out.two_body; p++ ) part[p]= sum( [&]( int type ) { return density.get( pair_type( type ), PairDensity::Part( p ), 2*(int)i, iP, ik ); } );
                } else {
                    const double u = std::cos( out.angles[i-multipoles]*M_PI/180. );
                    for( int p= 0; p < 2 && out.two_body; p++ ) part[p]= sum( [&]( int type ) { return density.at_angle( pair_type( type ), PairDensity::Part( p ), u, iP, ik ); } );
                }
                for( int c= 0; c < SpectatorChannel::COUNT && three; c++ ) {
                    const int type = SpectatorChannel::at( c ).type();
                    if( out.type != PairDensity::ALL && out.type-PairDensity::PP != type ) continue;
                    const double value = spectator[i][c]/out.norm[type];
                    part[2]+= value;
                    if( position[c] >= 0 ) split_column[i*split.size()+position[c]]+= value;
                }
                if( i == 0 ) first[iP*ks.size()+ik]= part;
                if( out.two_body ) {
                    *column++= part[0];
                    *column++= part[1];
                }
                if( three ) *column++= part[2];
                if( has_total( i ) ) *column++= part[0]+part[1]+part[2];
            }
        }
    }

    std::ofstream file;
    open_out( file, name );
    const time_t now = time( nullptr );
    char date[80];
    strftime( date, sizeof( date ), "%Y-%m-%d.%X", localtime( &now ) );
    const int t1 = projections( out.type )[0], t2 = projections( out.type )[1];
    const auto number = [&]( int t ) { return t == 0? A : t == 1? Z : A-Z; };
    file << provenance::header() << "# " << date << "\n# P= k1+k2, k = (k1-k2)/2 \n# A= " << A << "\t T1= " << t1 << "\t T2= " << t2 << "\t A1= " << number( t1 ) << "\t A2= " << number( t2 ) << "\n";
    file << "# central = " << s.corr.central << "\t tensor = " << s.corr.tensor << "\t spinisospin = " << s.corr.spinisospin << "\n";
    file << "# correlations = " << options::describe( s.corr, options::name( s.central ) ) << ", a = " << s.a << ", b = " << s.b << ", nu = " << s.nu( A ) << "\n# norm =";
    for( int type= 0; type < 3; type++ ) {
        if( out.type == PairDensity::ALL? out.normalised || type == 0 : out.type-PairDensity::PP == type ) file << " " << out.norm[type];
    }
    file << ( out.normalised && out.type == PairDensity::ALL? " (pp, nn, np pairs, each divided by its own norm)\n" : "\n" );
    for( const std::string& line : out.notes ) file << "# " << line << "\n";
    if( !three ) file << "# the three-body part is not included\n";
    if( out.Kmax > 0 || !out.angles.empty() ) {
        file << "# mf, corr, 3b, total: n2(k, P), integrated over the angle theta between k and P = multipole K = 0\n";
        file << "# n2(k, P, theta) = 1/2 sum_K n_K(k, P) P_K(cos theta) pairs per k^2 dk P^2 dP dcos(theta)\n";
    }
    if( out.Kmax > 0 ) {
        file << "# mf<K>, corr<K>, 3b<K>: multipoles n_K. " << ( three? "The sum over K does not end for the three-body part (use angles=)\n" : "\n" );
    }
    if( !out.angles.empty() ) file << "# mf@<theta>, ...: n2(k, P, theta), theta in degrees; the same for 180-theta\n";
    if( !split.empty() ) {
        file << "# 3b[correlated pair + spectator]: parts of 3b. The measured pair is the spectator and one nucleon of the correlated pair; the other one is not measured\n";
        for( int c= 0; c < SpectatorChannel::COUNT; c++ ) {
            if( position[c] < 0 ) continue;
            const SpectatorChannel channel = SpectatorChannel::at( c );
            const auto letter = []( int charge ) { return charge == 0? "p" : "n"; };
            file << "#   3b[" << channel.name() << "]: triplet " << channel.triplet() << ", measured " << PairDensity::names()[1+channel.type()] << " = " << letter( channel.measured )
                 << " of the correlated " << PairDensity::names()[1+channel.correlated()] << " pair and the spectator " << letter( channel.spectator ) << "\n";
        }
        if( out.type == PairDensity::ALL ) file << "#   a column with two lines is the sum of both\n";
    }
    file << "#P \t k";
    for( const std::string& column : columns ) file << " \t " << column;
    file << "\n";
    for( size_t iP= 0; iP < Ps.size(); iP++ ) {
        for( size_t ik= 0; ik < ks.size(); ik++ ) {
            file << Ps[iP] << "\t" << ks[ik];
            for( size_t c= 0; c < columns.size(); c++ ) file << "\t" << rows[(iP*ks.size()+ik)*columns.size()+c];
            file << "\n";
            for( size_t c= 0; c < split.size(); c++ ) split_integral[c]+= cell*ks[ik]*ks[ik]*Ps[iP]*Ps[iP]*rows[(iP*ks.size()+ik)*columns.size()+split_first+c];
            for( int p= 0; p < 3; p++ ) integral[p]+= cell*ks[ik]*ks[ik]*Ps[iP]*Ps[iP]*first[iP*ks.size()+ik][p];
        }
        file << "\n";
    }
    std::ostringstream summary; // the lines of the footer
    if( out.two_body ) summary << "mf integral is " << integral[0] << "\ncor integral is " << integral[1] << "\n";
    if( three ) summary << "cor 3b integral is " << integral[2] << "\n";
    for( size_t c= 0; c < split.size(); c++ ) summary << "cor 3b[" << split[c] << "] integral is " << split_integral[c] << "\n";
    summary << "tot integral is " << integral[0]+integral[1]+integral[2] << "\n";
    std::istringstream lines( summary.str() );
    for( std::string line; std::getline( lines, line ); ) file << "# " << line << "\n";
    close_out( file, name );
    logger::info() << "written to file " << name << "\n" << summary.str() << std::flush;
}

}
