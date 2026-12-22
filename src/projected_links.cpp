#include "projected_links.h"
#include "flat_key_map.h"
#include "threej.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <map>
#include <unordered_map>

namespace lca {

double clebsch( int ja, int ma, int jb, int mb, int J, int M )
{
    const double phase = ((ja-jb+M) & 1)? -1. : 1.;
    return phase*sqrt( 2.*J+1. )*threej::local().get( 2*ja, 2*jb, 2*J, 2*ma, 2*mb, -2*M );
}

double recoupling( int k, int S, int j, int L, int Lambda, int J )
{
    double sum= 0.;
    for( int MS= -S; MS <= S; MS++ ) { // at M = J, the result does not depend on M
        const int mu = J-MS;
        const double cg = clebsch( Lambda, mu, S, MS, J, J );
        if( cg == 0. ) {
            continue;
        }
        for( int ML= -L; ML <= L; ML++ ) {
            const int mk = mu-ML;
            sum+= cg*clebsch( k, mk, L, ML, Lambda, mu )*clebsch( k, mk, S, MS, j, mk+MS )*clebsch( j, mk+MS, L, ML, J, J );
        }
    }
    return sum;
}

VectorCoupling::VectorCoupling( int jA, int LA, int jB, int LB )
    : jA( jA ), LA( LA ), jB( jB ), LB( LB ), ref{ 0, 0, 0, 0 }, largest( 0. )
{
    for( int mjA= -jA; mjA <= jA; mjA++ ) {
        for( int MLA= -LA; MLA <= LA; MLA++ ) {
            for( int mjB= std::max( -jB, mjA-1 ); mjB <= std::min( jB, mjA+1 ); mjB++ ) {
                const Projections m = { mjA, MLA, mjB, mjA+MLA-mjB };
                const double g = G( m );
                if( std::fabs( g ) > std::fabs( largest )+1e-12 ) { // 1e-12: the choice does not depend on rounding
                    largest = g;
                    ref = m;
                }
            }
        }
    }
}

double VectorCoupling::G( const Projections& m ) const
{
    const int q = m.mjA-m.mjB;
    if( std::abs( q ) > 1 || std::abs( m.MLB ) > LB || m.MLA != m.MLB-q ) {
        return 0.;
    }
    return ((q & 1)? -1. : 1.)*clebsch( jB, m.mjB, 1, q, jA, m.mjA )*clebsch( LB, m.MLB, 1, -q, LA, m.MLA );
}

double VectorCoupling::ratio( int J ) const
{
    double sum= 0.; // at M = J
    for( int mjA= std::max( -jA, J-LA ); mjA <= std::min( jA, J+LA ); mjA++ ) {
        for( int mjB= std::max( std::max( -jB, J-LB ), mjA-1 ); mjB <= std::min( std::min( jB, J+LB ), mjA+1 ); mjB++ ) {
            sum+= clebsch( jA, mjA, LA, J-mjA, J, J )*clebsch( jB, mjB, LB, J-mjB, J, J )*G( { mjA, J-mjA, mjB, J-mjB } );
        }
    }
    return sum/largest;
}

ProjectedLinks::ProjectedLinks( const NucleusIso& nucleus )
{
    // the pair states with the index of their state without projections, M and the Clebsch-Gordan coefficients <j mj L ML|J M> for J = |j-L| ... j+L
    struct Projected {
        int state;
        int M;
        std::vector<double> cg;
    };
    std::map< std::array<int,7>, int > index;
    std::unordered_map< const IsoPaircoef*, Projected > projected;
    const std::map< std::string, IsoPaircoef >& coefs = nucleus.getIsoPaircoefs();
    projected.reserve( coefs.size() );
    for( const auto& entry : coefs ) {
        const IsoPaircoef& pc = entry.second;
        const State st = { pc.getn(), pc.getl(), pc.getS(), pc.getj(), pc.getT(), pc.getN(), pc.getL() };
        const std::array<int,7> key = {{ st.n, st.l, st.S, st.j, st.T, st.N, st.L }};
        const auto found = index.insert( std::make_pair( key, (int)state_list.size() ) );
        if( found.second ) {
            state_list.push_back( st );
        }
        Projected p = { found.first->second, pc.getmj()+pc.getML(), std::vector<double>() };
        for( int J= std::abs( st.j-st.L ); J <= st.j+st.L; J++ ) {
            p.cg.push_back( clebsch( st.j, pc.getmj(), st.L, pc.getML(), J, p.M ) );
        }
        projected.emplace( &pc, std::move( p ) );
    }

    FlatKeyMap<int> pairs; // (a,b) -> index in link_list
    const auto accumulate = [&]( const Projected& A, const Projected& B, const Isolinkstrength& v, double weight ) {
        if( A.M != B.M || state_list[A.state].S != state_list[B.state].S ) {
            return; // no contribution to a scalar operator summed over spin
        }
        const bool ordered = A.state <= B.state;
        const Projected& first = ordered? A : B;
        const Projected& second = ordered? B : A;
        const State& a = state_list[first.state];
        const State& b = state_list[second.state];
        const int Ja = std::abs( a.j-a.L ), Jb = std::abs( b.j-b.L );
        const int Jmin = std::max( Ja, Jb ), Jmax = std::min( a.j+a.L, b.j+b.L );
        if( Jmin > Jmax ) {
            return;
        }
        const FlatKeyMap<int>::Key key = FlatKeyMap<int>::Key( first.state )*state_list.size() + second.state;
        const int* known = pairs.find( key );
        const int position = known? *known : (int)link_list.size();
        if( !known ) {
            pairs.insert( key, position );
            link_list.push_back( { first.state, second.state, Jmin, std::vector<IsoMatrixElement>( Jmax-Jmin+1 ) } );
        }
        std::vector<IsoMatrixElement>& s = link_list[position].s;
        // isospin projection of the np pairs: factor 1/2, and a sign for the neutron if T differs (manual, isospin projection part)
        const IsoMatrixElement val( v.pplink, v.nnlink, 0.5*v.nplink, (a.T == b.T? 0.5 : -0.5)*v.nplink );
        for( int J= Jmin; J <= Jmax; J++ ) {
            s[J-Jmin]+= val*(weight*first.cg[J-Ja]*second.cg[J-Jb]);
        }
    };
    for( const auto& entry : coefs ) {
        const IsoPaircoef& pc = entry.second;
        const Projected& A = projected.at( &pc );
        accumulate( A, A, pc.get_linkvalue(), 1. );
        for( const auto& link : pc.getLinksmap() ) { // a link is stored with one of its two states only
            const Projected& B = projected.at( link.first );
            // (A,B) and (B,A): one goes to s(a,b) and the other to s(b,a), or both to s(a,a)
            accumulate( A, B, link.second, A.state == B.state? 2. : 1. );
        }
    }
}

OrbitalTable::OrbitalTable( int kA, int LA, int kB, int LB, int qmax )
    : Lmin( std::max( std::abs( kA-LA ), std::abs( kB-LB ) ) ), Lmax( std::min( kA+LA, kB+LB ) ), entries( 0 )
{
    if( Lmin > Lmax ) {
        return;
    }
    threej::Table& t3 = threej::local();
    for( int l= std::max( 0, LA-qmax ); l <= LA+qmax; l++ ) {
        for( int la= std::max( 0, LB-qmax ); la <= LB+qmax; la++ ) {
            if( (LA-LB+l-la) & 1 ) {
                continue; // i^a[1+(-1)^a] vanishes for odd a
            }
            if( std::max( std::abs( LA-l ), std::abs( LB-la ) ) > std::min( std::min( LA+l, LB+la ), qmax ) || ((kB+l+kA+la) & 1) ) {
                continue; // no q, or the parities of k from the two sides differ
            }
            int kmin= std::max( std::abs( kB-l ), std::abs( kA-la ) );
            if( (kmin+kB+l) & 1 ) {
                kmin++;
            }
            const int kmax = std::min( kB+l, kA+la );
            if( kmin > kmax ) {
                continue;
            }
            const Block block = { l, la, kmin, (kmax-kmin)/2+1, entries };
            block_list.push_back( block );
            entries+= block.nk;
        }
    }
    g.assign( (Lmax-Lmin+1)*entries, 0. );

    // projection at mu = Lmin, which exists for all Lambda; coefficients <kA mkA LA MLA|Lambda mu> and the same for B
    const int mu = Lmin, nL = Lmax-Lmin+1;
    std::vector<double> cgA( (2*LA+1)*nL ), cgB( (2*LB+1)*nL );
    for( int i= 0; i < nL; i++ ) {
        for( int M= -LA; M <= LA; M++ ) {
            cgA[(M+LA)*nL+i]= clebsch( kA, mu-M, LA, M, Lmin+i, mu );
        }
        for( int M= -LB; M <= LB; M++ ) {
            cgB[(M+LB)*nL+i]= clebsch( kB, mu-M, LB, M, Lmin+i, mu );
        }
    }
    const double hats = sqrt( (2.*LA+1.)*(2.*LB+1.)*(2.*kA+1.)*(2.*kB+1.) );
    for( const Block& block : block_list ) {
        const int l = block.l, la = block.la;
        const double phase = ((LA-LB+l-la) & 2)? -2. : 2.; // see density_iso_ob3::get_me12_factor
        std::vector<double> zero( block.nk );
        for( int i= 0; i < block.nk; i++ ) {
            const int k = block.kmin+2*i;
            zero[i]= phase*hats*(2*l+1)*(2*la+1)*(2*k+1)*t3.get( 2*kB, 2*l, 2*k, 0, 0, 0 )*t3.get( 2*kA, 2*la, 2*k, 0, 0, 0 );
        }
        // the sum over q does not involve k: w(MLA, MLB, ml) first (mq = -MLA-ml), then the sum over ml for every k
        for( int MA= std::max( -LA, mu-kA ); MA <= std::min( LA, mu+kA ); MA++ ) {
            const int mkA = mu-MA;
            for( int MB= std::max( -LB, mu-kB ); MB <= std::min( LB, mu+kB ); MB++ ) {
                const int mkB = mu-MB;
                for( int ml= std::max( -l, -la-MA+MB ); ml <= std::min( l, la-MA+MB ); ml++ ) {
                    const int mq = -ml-MA, mla = -mq-MB, mk = -ml-mkB;
                    double w= 0.;
                    for( int q= std::max( std::max( std::abs( LA-l ), std::abs( LB-la ) ), std::abs( mq ) ); q <= std::min( std::min( LA+l, LB+la ), qmax ); q++ ) {
                        if( (LA+l+q) & 1 ) {
                            continue; // the 3j symbols with zero projections vanish
                        }
                        w+= (2*q+1)*t3.get( 2*LA, 2*l, 2*q, 0, 0, 0 )*t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 )
                            *t3.get( 2*LA, 2*l, 2*q, -2*MA, -2*ml, -2*mq )*t3.get( 2*LB, 2*la, 2*q, 2*MB, 2*mla, 2*mq );
                    }
                    if( w == 0. ) {
                        continue;
                    }
                    for( int i= 0; i < block.nk; i++ ) {
                        const int k = block.kmin+2*i;
                        const double f = w*zero[i]*t3.get( 2*kB, 2*l, 2*k, 2*mkB, 2*ml, 2*mk )*t3.get( 2*kA, 2*la, 2*k, -2*mkA, -2*mla, -2*mk );
                        if( f == 0. ) {
                            continue;
                        }
                        for( int L= 0; L < nL; L++ ) {
                            g[L*entries+block.offset+i]+= f*cgA[(MA+LA)*nL+L]*cgB[(MB+LB)*nL+L];
                        }
                    }
                }
            }
        }
    }
}

} // namespace lca
