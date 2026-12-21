// Unit test: shell table and Shell::get_shell_max (valence-shell bookkeeping for A = 1..126).
#include "check.h"
#include "lca_error.h"
#include "shell.h"
#include <cstdlib>

int main() {
    const int nshell = (int)Shell::shells.size();
    CHECK(nshell == 22);

    // quantum numbers are valid and each shell has 2j+1 states
    std::vector<int> cum(nshell);
    int total = 0;
    for (int i = 0; i < nshell; i++) {
        const Shell& s = Shell::shells[i];
        CHECK(s.getN() >= 0);
        CHECK(s.getL() >= 0);
        CHECK(s.getTwo_j() == 2 * s.getL() + 1 || s.getTwo_j() == 2 * s.getL() - 1);
        CHECK(s.getTwo_j() > 0);
        total += s.getTwo_j() + 1;
        cum[i] = total;
    }
    CHECK(total == 126);

    // no shell appears twice
    for (int i = 0; i < nshell; i++)
        for (int k = i + 1; k < nshell; k++)
            CHECK(!Shell::shells[i].equal(Shell::shells[k]));

    // magic numbers are closed-shell boundaries at the expected indices
    const int magic[][2] = {{2, 0}, {8, 2}, {20, 5}, {28, 6}, {50, 10}, {82, 15}, {126, 21}};
    for (auto& m : magic) CHECK(cum[m[1]] == m[0]);

    // 1s1/2 .. 0p1/2 filling order of the lightest shells
    CHECK(Shell::shells[0].getN() == 0 && Shell::shells[0].getL() == 0 && Shell::shells[0].getTwo_j() == 1);
    CHECK(Shell::shells[1].getL() == 1 && Shell::shells[1].getTwo_j() == 3); // 0p3/2 before 0p1/2
    CHECK(Shell::shells[2].getL() == 1 && Shell::shells[2].getTwo_j() == 1);

    // get_shell_max: valence shell index and cumulative capacity for every A
    for (int A = 1; A <= 126; A++) {
        int shell_max = -1, max = -1;
        Shell::get_shell_max(A, shell_max, max);
        CHECK(shell_max >= 0 && shell_max < nshell);
        if (shell_max < 0 || shell_max >= nshell) continue;
        CHECK(max == cum[shell_max]);              // capacity through the valence shell
        CHECK(max >= A);                            // A nucleons fit
        CHECK(shell_max == 0 || cum[shell_max - 1] < A); // and the valence shell is really occupied
    }
    // more than 126 nucleons of one species: no shell, must not leave the outputs untouched silently
    bool threw = false;
    try { int s = -1, m = -1; Shell::get_shell_max(127, s, m); } catch (const lca::Error&) { threw = true; }
    CHECK(threw);
    return test_report();
}
