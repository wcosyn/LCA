#include "relative_density.h"
#include "lca_error.h"
#include "log.h"
#include "projected_links.h"
#include <gsl/gsl_integration.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

namespace lca {

RelativeDensity::RelativeDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, bool three_body, const StateSelection& selection, bool terms )
    : ks( k ), spectator( k.size() )
{
    // mean field and two-body part: the integral over P of oscillator functions of the c.m. motion, polynomials times a Gaussian
    int highest= 0;
    for( const ProjectedLinks::State& state : nucleus.projected_links().states() ) highest= std::max( highest, 2*state.N+state.L );
    const double Pmax = std::sqrt( 2.*s.nu( nucleus.getA() ) )*(std::sqrt( 2.*highest+3. )+7.);
    const int nodes = 40+2*highest;
    std::vector<double> Ps( nodes ), weights( nodes );
    gsl_integration_glfixed_table* rule = gsl_integration_glfixed_table_alloc( nodes );
    for( int i= 0; i < nodes; i++ ) gsl_integration_glfixed_point( 0., Pmax, i, &Ps[i], &weights[i], rule );
    gsl_integration_glfixed_table_free( rule );
    typedef std::array<std::vector<double>, 3> Types;
    const auto integrated = [&]( const PairDensity& density, PairDensity::Part part ) {
        Types sum;
        for( int type= 0; type < 3; type++ ) {
            sum[type].assign( ks.size(), 0. );
            for( int i= 0; i < nodes; i++ ) {
                for( size_t ik= 0; ik < ks.size(); ik++ ) sum[type][ik]+= weights[i]*Ps[i]*Ps[i]*density.get( PairDensity::Type( PairDensity::PP+type ), part, 0, i, ik );
            }
        }
        return sum;
    };
    const PairDensity density( nucleus, s, ks, Ps, 0, selection );
    const Types mf = integrated( density, PairDensity::MF ), two = integrated( density, PairDensity::TWO_BODY );
    for( int type= 0; type < 3; type++ ) pair[type]= {{ mf[type], two[type] }};
    if( terms ) { // the two-body part takes little time: calculated with one and with two functions
        const std::array<std::array<int, 2>, TERMS> functions = {{ {{ 0, 0 }}, {{ 1, 1 }}, {{ 2, 2 }}, {{ 0, 1 }}, {{ 0, 2 }}, {{ 1, 2 }} }};
        const std::array<bool, 3> on = {{ s.corr.central, s.corr.tensor, s.corr.spinisospin }};
        for( int t= 0; t < TERMS; t++ ) {
            const int f = functions[t][0], g = functions[t][1];
            for( auto& type : term_two ) type[t].assign( ks.size(), 0. );
            if( !on[f] || !on[g] ) continue;
            options::Settings part = s;
            part.corr= options::Correlations( f == 0, f == 1 || g == 1, g == 2 );
            const Types sum = integrated( PairDensity( nucleus, part, ks, Ps, 0, selection ), PairDensity::TWO_BODY );
            for( int type= 0; type < 3; type++ ) {
                for( size_t ik= 0; ik < ks.size(); ik++ ) term_two[type][t][ik]= sum[type][ik]-( f == g? 0. : term_two[type][f][ik]+term_two[type][g][ik] );
            }
        }
        term_three.assign( ks.size(), {} );
    }
    if( !three_body || ks.empty() ) return; // the channels are 0
    const SpectatorDensity three( nucleus, s, SpectatorDensity::largest_momentum( nucleus, s, *std::max_element( ks.begin(), ks.end() ) ), selection, terms );
    #pragma omp parallel for schedule( dynamic, 1 )
    for( size_t ik= 0; ik < ks.size(); ik++ ) spectator[ik]= three.relative( ks[ik], terms? &term_three[ik] : nullptr );
}

double RelativeDensity::get( PairDensity::Type type, PairDensity::Part part, size_t ik ) const
{
    if( type == PairDensity::ALL ) return pair[0][part].at( ik )+pair[1][part].at( ik )+pair[2][part].at( ik );
    return pair[type-PairDensity::PP][part].at( ik );
}

double RelativeDensity::three_body( PairDensity::Type type, size_t ik ) const
{
    double sum= 0.;
    for( int c= 0; c < SpectatorChannel::COUNT; c++ ) {
        if( type == PairDensity::ALL || SpectatorChannel::at( c ).type() == type-PairDensity::PP ) sum+= spectator.at( ik )[c];
    }
    return sum;
}

const std::array<std::string, RelativeDensity::TERMS>& RelativeDensity::term_names()
{
    static const std::array<std::string, TERMS> n = {{ "central", "tensor", "spiniso", "ce/te", "ce/si", "te/si" }};
    return n;
}

double RelativeDensity::term( PairDensity::Type type, int term, size_t ik, bool two_body ) const
{
    if( !has_terms() ) throw Error( "RelativeDensity: the terms per correlation function were not calculated" );
    const int t = type-PairDensity::PP;
    double sum = two_body? term_two.at( t ).at( term ).at( ik ) : 0.;
    for( int c= 0; c < SpectatorChannel::COUNT; c++ ) {
        if( SpectatorChannel::at( c ).type() == t ) sum+= term_three.at( ik )[term][c];
    }
    return sum;
}

std::string relative_density_file( const std::string& outputdir, const std::string& name, const options::Settings& s, const PairOutput& out, bool three_body, bool terms )
{
    const std::array<int,2> t = pair_projections( out.type );
    const auto digit = []( bool on ) { return on? "1" : "0"; };
    const std::string tag = s.difference( options::Settings() )+out.selection.tag()+( out.two_body? "" : "_3b" )+( three_body? "" : "_2b" )+( three_body && !out.triplets? "_notriplets" : "" )
        +( terms? "" : "_noterms" )+( out.normalised? "_normalised" : "" );
    return outputdir+"/dens_rel."+std::to_string( t[0] )+std::to_string( t[1] )+"."+digit( s.corr.central )+digit( s.corr.tensor )+digit( s.corr.spinisospin )+"."+name+options::file_suffix( tag );
}

void write_relative_density( const std::string& name, const RelativeDensity& density, bool three_body, const PairOutput& out, const options::Settings& s, int A, int Z )
{
    std::vector<int> split;
    for( int c= 0; c < SpectatorChannel::COUNT && three_body && out.triplets; c++ ) {
        if( out.type-PairDensity::PP == SpectatorChannel::at( c ).type() ) split.push_back( c );
    }
    const bool terms = density.has_terms();
    std::ofstream file;
    open_out( file, name );
    file << pair_header( out, three_body, s, A, Z );
    file << "# n2(k): pairs per k^2 dk, integrated over P and the angle between k and P\n" << channel_header( split );
    if( terms ) {
        file << "# central ... te/si: corr" << ( three_body? out.two_body? " + 3b" : " (3b only)" : "" ) << " per correlation function; ce/te, ce/si, te/si are the interference terms. They add up to the correlated part\n";
    }
    file << "#k";
    if( out.two_body ) file << " \t mf \t corr";
    if( three_body ) file << " \t 3b";
    if( out.two_body ) file << " \t total";
    for( const int c : split ) file << " \t 3b[" << SpectatorChannel::at( c ).name() << "]";
    for( int t= 0; t < RelativeDensity::TERMS && terms; t++ ) file << " \t " << RelativeDensity::term_names()[t];
    file << "\n";

    const std::vector<double>& ks = density.k();
    const double step = ks.size() > 1? ks[1]-ks[0] : 0.;
    std::array<double, 3> integral = {{ 0., 0., 0. }}; // mf, corr, 3b
    std::vector<double> split_integral( split.size(), 0. );
    for( size_t ik= 0; ik < ks.size(); ik++ ) {
        const double weight = step*ks[ik]*ks[ik];
        std::array<double, 3> part = {{ 0., 0., 0. }};
        if( out.two_body ) {
            part[0]= density.get( out.type, PairDensity::MF, ik )/out.norm;
            part[1]= density.get( out.type, PairDensity::TWO_BODY, ik )/out.norm;
        }
        if( three_body ) part[2]= density.three_body( out.type, ik )/out.norm;
        for( int p= 0; p < 3; p++ ) integral[p]+= weight*part[p];
        file << ks[ik];
        if( out.two_body ) file << "\t" << part[0] << "\t" << part[1];
        if( three_body ) file << "\t" << part[2];
        if( out.two_body ) file << "\t" << part[0]+part[1]+part[2];
        for( size_t c= 0; c < split.size(); c++ ) {
            const double value = density.channels( ik )[split[c]]/out.norm;
            split_integral[c]+= weight*value;
            file << "\t" << value;
        }
        for( int t= 0; t < RelativeDensity::TERMS && terms; t++ ) file << "\t" << density.term( out.type, t, ik, out.two_body )/out.norm;
        file << "\n";
    }
    std::ostringstream summary; // the lines of the footer
    if( out.two_body ) summary << "mf integral is " << integral[0] << "\ncor integral is " << integral[1] << "\n";
    if( three_body ) summary << "cor 3b integral is " << integral[2] << "\n";
    for( size_t c= 0; c < split.size(); c++ ) summary << "cor 3b[" << SpectatorChannel::at( split[c] ).name() << "] integral is " << split_integral[c] << "\n";
    summary << "tot integral is " << integral[0]+integral[1]+integral[2] << "\n";
    std::istringstream lines( summary.str() );
    for( std::string line; std::getline( lines, line ); ) file << "# " << line << "\n";
    close_out( file, name );
    logger::info() << "written to file " << name << "\n" << summary.str() << std::flush;
}

}
