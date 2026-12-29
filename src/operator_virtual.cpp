#include <vector>
#include "log.h"
#include "operator_virtual.h"
#include "two_body_norm.h"
#include "triplet_relative_density.h"
#include "pair_sum_density.h"

#include <omp.h>
#include <iostream>
using std::endl;

//#include <gsl/gsl_sf_hyperg.h>

/*
 * Left and right terms: for a selection <nA lA | O | nB lB> with different states in bra and ket the terms with the correlation operator on the left and
 * on the right differ. The functions get_me_*_left contain the average of (A,B) and (B,A) (lca::StateSelection::weight), so twice the left term is the sum.
 */

template <class Params>
operator_virtual<Params>::operator_virtual( Nucleus* nucleus, const options::Settings& s, double norm )
    : nucleus( nucleus ), settings( s ), central_type( s.central ), central( s.corr.central ), tensor( s.corr.tensor ), spinisospin( s.corr.spinisospin ), norm( norm ),
      A( nucleus->getA() ), nu( s.nu( nucleus->getA() ) )
{
}


template <class Params>
operator_virtual<Params>::~operator_virtual()
{

}


template <class Params>
double operator_virtual<Params>::sum_me_3b_corr( const Params& params )
{
    double sum= 0;
    int max = nucleus->get_number_of_triplets();


    /*
     * Sum over all triplets in the nucleus
     */
    #pragma omp parallel for schedule( dynamic, 5 ) reduction(+:sum) //num_threads(1)
    for( int i= 0; i < max; i++ ) {
        Triplet* triplet= nucleus->getTriplet(i);
        // 2*left = left + right, see the comment at the top of the file
        double me=
            2*get_me_3b_corr_left( triplet, params )
            + get_me_3b_corr_both( triplet, params );

        if( !(i%1000) ) {
            lca::logger::debug() << i << " of the " << max << " done 3b by " << omp_get_thread_num() << "/" << omp_get_num_threads() << endl;
        }
        sum+= me;
    }
    return sum/norm;
}


template <class Params>
double operator_virtual<Params>::sum_me_3b_corr_coefs( const Params& params )
{
    double sum= 0;

    int max= nucleus->get_number_of_tripletcoefs();
    /*
     * Sum over all tripletscoefs in the nucleus and calculated the diagonal EV,
     * and also sum over the links between the tripletcoefs for the
     * non-diagonal elements
     */
    #pragma omp parallel for schedule( dynamic, 5 ) reduction(+:sum) //num_threads(1)
    for( int i= 0; i < max; i++ ) {
        Tripletcoef* tc1= nucleus->getTripletcoef(i);
        double val= tc1->get_value();

        // 2*left = left + right, see the comment at the top of the file
        double sum_i=
            2*get_me_3b_corr_left( tc1, tc1, params, val )
            + get_me_3b_corr_both( tc1, tc1, params, val );


        for( const auto& link : tc1->get_links() ) {
            Tripletcoef* tc2= link.first;
            val= link.second;

            // Sometimes (if selected nAlA = nBlB) is left(tc1, tc2 ) == right(tc2, tc1 )
            // But not in general
            // it should be
            //   get_me_3b_corr_left( tc1, tc2, params, val )
            //   + get_me_3b_corr_right( tc1, tc2, params, val )
            //  +  get_me_3b_corr_left( tc2, tc1, params, val )
            //  +  get_me_3b_corr_right( tc2, tc1, params, val )
            //  Therefore _left is adapted with a factor factor_right.
            //  If _right is ever implemented this should be adapted
            //  And this should also be incorporated in new classes
            double me=
                2* get_me_3b_corr_left( tc1, tc2, params, val )
                + 2* get_me_3b_corr_left( tc2, tc1, params, val )
                + get_me_3b_corr_both( tc1, tc2, params, val )
                + get_me_3b_corr_both( tc2, tc1, params, val );

            sum_i+= me;
        }
        if( !(i%1000) ) {
            lca::logger::debug() << i << " of the " << max << " done 3b coefs by " << omp_get_thread_num() << "/" << omp_get_num_threads() << endl;
        }
        sum+= sum_i;
    }
    return sum/ norm;
}

template <class Params>
double operator_virtual<Params>::sum_me_corr( const Params& params )
{
    double sum= 0;
    int max= nucleus->get_number_of_pairs();

    /*
     * Sum over all pairs in the nucleus
     */
    #pragma omp parallel for schedule( dynamic, 5 ) reduction(+:sum) //num_threads(1)
    for( int i= 0; i < max; i++ ) {
        Pair* pair= nucleus->getPair(i);

        double me=
            get_me_corr_left( pair, params )
            + get_me_corr_right( pair, params)
            + get_me_corr_both( pair, params );

        sum+= me;
    }
    return sum/ norm;
}

template <class Params>
double operator_virtual<Params>::sum_me_corr_coefs( const Params& params )
{
    double sum= 0;

    (void)nucleus->get_number_of_paircoefs(); // builds the pair coefficients on first use (lazy), needed before getPaircoefs()
    /*
     * Sum over all paircoefs in the nucleus,
     * and sum over the links between the paircoefs
     */
    //this construction is because we cannot use iterator together with omp, so we make array with all the pointers to the values and loop over that
    std::vector<Paircoef*> loop_array(nucleus->getPaircoefs().size()); // a std::vector, not a variable length array (size 0 is undefined behaviour, large sizes overflow the stack)
    int index=0;
    for (auto& value : nucleus->getPaircoefs()){
        loop_array[index]=&value.second;
        index++;
    }

    #pragma omp parallel for schedule( dynamic, 5 ) reduction(+:sum) //num_threads(1)
    for( size_t i= 0; i < nucleus->getPaircoefs().size() ; i++ ) {
        Paircoef* pc1= loop_array[i];
        double val= pc1->get_value();

        // is left= right?
        double sum_i=
            get_me_corr_left( pc1, pc1, params, val )
            + get_me_corr_both( pc1, pc1, params, val )
            + get_me_corr_right( pc1, pc1, params, val );


        Paircoef* pc2;
        for( std::map< Paircoef*, double >::const_iterator it=pc1->getLinksmap().begin(); it!=pc1->getLinksmap().end(); ++it ) {
            /*
             * pc2 is set to the "j"-th link in the link map of pc1 (linear search every time, VERY INEFFICIENT) ~ O(link^2)
             * value here is overwritten with the "link strength" $C_{\alpha_1,\alpha_2}^{A} C_{\alpha_1,\alpha_2}^{B}$.
             */
            pc2=it->first;
            val=it->second;

        // for( int j= 0; j< max_links; j++ ) {
        //     pc1->get_links( j, &pc2, &val );

            // Sometimes is left pc1, pc2 ) == right( pc2, pc1 )
            double me=
                get_me_corr_left( pc1, pc2, params, val )
                + get_me_corr_left( pc2, pc1, params, val )
                + get_me_corr_both( pc1, pc2, params, val )
                + get_me_corr_both( pc2, pc1, params, val )
                + get_me_corr_right( pc1, pc2, params, val )
                + get_me_corr_right( pc2, pc1, params, val );

            sum_i+= me;
        }

        sum+= sum_i;
    }
    return sum/ norm;
}

template <class Params>
double operator_virtual<Params>::sum_me( const Params& params )
{
    double sum= 0;
    int max= nucleus->get_number_of_pairs();
    /*
     * Sum over all pairs in the nucleus
     */
    #pragma omp parallel for schedule( dynamic, 5 ) reduction(+:sum) //num_threads(1)
    for( int i= 0; i < max; i++ ) {
        Pair* pair= nucleus->getPair(i);
        double me= get_me( pair, params );
        sum+= me;
    }
    return sum/ norm;
}

// the parameter types of the operators in the library; a new operator with another type needs a line here
template class operator_virtual<lca::TwoBodyNormParams>;
template class operator_virtual<lca::TripletRelativeParams>;
template class operator_virtual<lca::PairSumParams>;
