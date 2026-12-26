#include "relative_density.h"
#include "lca_error.h"
#include "log.h"
#include "pair_waves.h"
#include "projected_links.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

namespace lca {

RelativeDensity::RelativeDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, bool three_body, const StateSelection& selection, bool terms, const MeasuredPair& measured )
    : RelativeDensity( nucleus, s, k, nullptr, selection, terms, measured )
{
    if( !three_body || ks.empty() ) return; // the channels are 0
    SpectatorDensity::Accuracy accuracy;
    accuracy.relative_only= true;
    add_three_body( SpectatorDensity( nucleus, s, 2.*( *std::max_element( ks.begin(), ks.end() ) ), accuracy, selection, terms, measured ), terms );
}

RelativeDensity::RelativeDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, const SpectatorDensity* three, const StateSelection& selection, bool terms, const MeasuredPair& measured )
    : ks( k ), spectator( k.size() )
{
    nucleus.check( s );
    // mean field and two-body part: the integral over P of oscillator functions of the c.m. motion, polynomials times a Gaussian
    int highest= 0;
    for( const ProjectedLinks::State& state : nucleus.projected_links().states() ) highest= std::max( highest, 2*state.N+state.L );
    const double Pmax = std::sqrt( 2.*s.nu( nucleus.getA() ) )*(std::sqrt( 2.*highest+3. )+7.);
    const int nodes = 40+2*highest;
    const Nodes rule = gauss_legendre( nodes, 0., Pmax );
    const std::vector<double> &Ps = rule.x, &weights = rule.w;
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
    options::Settings moving = s; // the integral over P does not depend on the motion of the centre of mass (and for A = 2 there is no distribution in P without it)
    moving.cm= false;
    const PairDensity density( nucleus, moving, ks, Ps, 0, selection.with( measured ), false, terms );
    const Types mf = integrated( density, PairDensity::MF ), two = integrated( density, PairDensity::TWO_BODY );
    for( int type= 0; type < 3; type++ ) pair[type]= {{ mf[type], two[type] }};
    if( terms ) {
        for( int type= 0; type < 3; type++ ) {
            for( int t= 0; t < TERMS; t++ ) {
                term_two[type][t].assign( ks.size(), 0. );
                for( int i= 0; i < nodes; i++ ) {
                    for( size_t ik= 0; ik < ks.size(); ik++ ) term_two[type][t][ik]+= weights[i]*Ps[i]*Ps[i]*density.term( PairDensity::Type( PairDensity::PP+type ), t, i, ik );
                }
            }
        }
        term_three.assign( ks.size(), {} );
    }
    if( three ) add_three_body( *three, terms );
}

void RelativeDensity::add_three_body( const SpectatorDensity& three, bool terms )
{
    norms= three.channel_norms();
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
    const std::string tag = s.difference( options::Settings() )+out.selection.tag()+out.measured.tag()+( out.two_body? "" : "_3b" )+( three_body? "" : "_2b" )+( three_body && !out.triplets? "_notriplets" : "" )
        +( terms? "" : "_noterms" )+( out.normalised? "_normalised" : "" );
    return outputdir+"/dens_rel."+std::to_string( t[0] )+std::to_string( t[1] )+"."+digit( s.corr.central )+digit( s.corr.tensor )+digit( s.corr.spinisospin )+"."+name+options::file_suffix( tag );
}

PairTable relative_table(const RelativeDensity& density, bool three_body, const PairOutput& out) {
    if (out.type == PairDensity::ALL)
        throw Error("relative_table: one pair type at a time");
    const size_t points = density.k().size();
    PairTable table;
    const auto add = [&](const std::string& column, const auto& value) {
        std::vector<double> v(points);
        for (size_t ik = 0; ik < points; ik++)
            v[ik] = value(ik) / out.norm;
        table.columns.push_back(column);
        table.values.push_back(v);
    };
    if (out.two_body) {
        add("mf", [&](size_t ik) { return density.get(out.type, PairDensity::MF, ik); });
        add("corr", [&](size_t ik) { return density.get(out.type, PairDensity::TWO_BODY, ik); });
    }
    if (three_body)
        add("3b", [&](size_t ik) { return density.three_body(out.type, ik); });
    if (out.two_body) {
        add("total", [&](size_t ik) {
            return density.get(out.type, PairDensity::MF, ik) + density.get(out.type, PairDensity::TWO_BODY, ik) + (three_body ? density.three_body(out.type, ik) : 0.);
        });
    }
    for (const int c : three_body&& out.triplets ? spectator_channels(out.type) : std::vector<int>()) {
        add("3b[" + SpectatorChannel::at(c).name() + "]", [&](size_t ik) { return density.channels(ik)[c]; });
    }
    for (int t = 0; t < RelativeDensity::TERMS && density.has_terms(); t++) {
        add(PairTerms::names()[t], [&](size_t ik) { return density.term(out.type, t, ik, out.two_body); });
    }
    return table;
}

void write_relative_density(const std::string& name, const RelativeDensity& density, bool three_body, const PairOutput& out, const options::Settings& s, int A, int Z) {
    const PairTable table = relative_table(density, three_body, out);
    const std::vector<int> split = three_body && out.triplets ? spectator_channels(out.type) : std::vector<int>();
    const std::vector<double>& ks = density.k();
    std::ofstream file;
    open_out( file, name );
    file << pair_header( out, three_body, s, A, Z );
    file << "# n2(k): pairs per k^2 dk, integrated over P and the angle between k and P\n" << channel_header( split );
    if (density.has_terms())
        file << term_header(out.two_body, three_body);
    file << "#k";
    for (const std::string& column : table.columns)
        file << " \t " << column;
    file << "\n";
    for( size_t ik= 0; ik < ks.size(); ik++ ) {
        file << ks[ik];
        for (const std::vector<double>& value : table.values)
            file << "\t" << value[ik];
        file << "\n";
    }
    const std::string summary = integral_lines(table, split, ks); // the lines of the footer
    std::istringstream lines(summary);
    for( std::string line; std::getline( lines, line ); ) file << "# " << line << "\n";
    close_out( file, name );
    logger::info() << "written to file " << name << "\n"
                   << summary << std::flush;
}
}
