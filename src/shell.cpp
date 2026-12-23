#include "shell.h"
#include "lca_error.h"
#include <string>

#include <vector>
using std::vector;

const vector< Shell > Shell::shells={
    Shell(0,0,1), //2

    Shell(0,1,3), //6
    Shell(0,1,1), //8
    
    Shell(0,2,5), //14
    Shell(1,0,1), //16
    Shell(0,2,3), //20

    Shell(0,3,7), //28

    Shell(1,1,3), //32
    Shell(0,3,5), //38
    Shell(1,1,1), //40
    Shell(0,4,9), //50

    Shell(0,4,7), //58
    Shell(1,2,5), //64
    Shell(1,2,3), //68
    Shell(2,0,1), //70
    Shell(0,5,11), //82

    Shell(0,5,9), //92
    Shell(1,3,7), //100
    Shell(1,3,5), //106
    Shell(2,1,3), //110
    Shell(2,1,1), //112
    Shell(0,6,13), //126
 };

std::string Shell::name() const {
    return std::to_string(n) + std::string("spdfghi").at(l) + std::to_string(two_j) + "/2";
}

// Also see shell.h
void Shell::get_shell_max( const int A,  int& shell_max,  int& max )
{
    // cumulative number of nucleons (per species) when shell i is closed, same order as Shell::shells
    static const int capacity[]= { 2, 6, 8, 14, 16, 20, 28, 32, 38, 40, 50, 58, 64, 68, 70, 82, 92, 100, 106, 110, 112, 126 };
    const int nshell= sizeof( capacity )/ sizeof( capacity[0] );
    for( int i= 0; i < nshell; i++ ) {
        if( A <= capacity[i] ) {
            shell_max= i;
            max= capacity[i];
            return;
        }
    }
    throw lca::Error( "Shell::get_shell_max: " + std::to_string( A ) + " nucleons of one species do not fit in the 22 shells (up to 126)" );
}
