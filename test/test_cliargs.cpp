// Unit test of the command-line helpers (include/cliargs.h).
#include "check.h"
#include "cliargs.h"
#include <unistd.h>

template <class F> static bool throws(F f) { try { f(); } catch (cli::Error&) { return true; } return false; }

int main() {
    CHECK(cli::parse_int("12", "A", 1, 300) == 12);
    CHECK(cli::parse_int("-3", "x", -5, 5) == -3);
    CHECK(throws([] { cli::parse_int("abc", "A", 1, 300); }));
    CHECK(throws([] { cli::parse_int("12x", "A", 1, 300); }));
    CHECK(throws([] { cli::parse_int("", "A", 1, 300); }));
    CHECK(throws([] { cli::parse_int("1.5", "A", 1, 300); }));
    CHECK(throws([] { cli::parse_int("0", "A", 1, 300); }));
    CHECK(throws([] { cli::parse_int("301", "A", 1, 300); }));
    CHECK(throws([] { cli::parse_int("99999999999999999999", "A", 1, 300); }));

    CHECK_NEAR(cli::parse_double("45.5", "a", 0, 1e3), 45.5, 1e-15);
    CHECK_NEAR(cli::parse_double("1e1", "a", 0, 1e3), 10., 1e-15);
    CHECK(throws([] { cli::parse_double("x", "a", 0, 1e3); }));
    CHECK(throws([] { cli::parse_double("nan", "a", 0, 1e3); }));
    CHECK(throws([] { cli::parse_double("inf", "a", 0, 1e3); }));
    CHECK(throws([] { cli::parse_double("-1", "a", 0, 1e3); }));
    CHECK(throws([] { cli::parse_double("4 5", "a", 0, 1e3); }));

    const std::vector<std::string> ch = {"p", "n", "all"};
    CHECK(cli::parse_choice("all", "nucleons", ch) == 2);
    CHECK(throws([&] { cli::parse_choice("proton", "nucleons", ch); }));
    try { cli::parse_choice("q", "nucleons", ch); } catch (cli::Error& e) { CHECK(std::string(e.what()).find("p|n|all") != std::string::npos); }

    CHECK(cli::parse_hard("1") && cli::parse_hard("hard") && cli::parse_hard("hardcore"));
    CHECK(!cli::parse_hard("0") && !cli::parse_hard("vmc") && !cli::parse_hard("soft"));
    CHECK(throws([] { cli::parse_hard("2"); }));
    CHECK(throws([] { cli::parse_hard("yes"); }));

    { // central= key: moved into the positional slot, argument count unchanged
        char* v[] = {(char*)"x", (char*)"4", (char*)"2", (char*)"He4", (char*)"/out", (char*)"a=40", (char*)"central=vmc"};
        CHECK(cli::take_central_key(7, v, 4));
        CHECK(std::string(v[4]) == "vmc" && std::string(v[5]) == "/out" && std::string(v[6]) == "a=40" && std::string(v[3]) == "He4");
    }
    { // --central= first on the line, with the slot after other positional arguments
        char* v[] = {(char*)"x", (char*)"--central=hard", (char*)"4", (char*)"2", (char*)"He4", (char*)"/out"};
        CHECK(cli::take_central_key(6, v, 4));
        CHECK(std::string(v[1]) == "4" && std::string(v[3]) == "He4" && std::string(v[4]) == "hard" && std::string(v[5]) == "/out");
    }
    { // no key: untouched
        char* v[] = {(char*)"x", (char*)"4", (char*)"2", (char*)"He4", (char*)"vmc", (char*)"/out"};
        CHECK(!cli::take_central_key(6, v, 4));
        CHECK(std::string(v[4]) == "vmc" && std::string(v[5]) == "/out");
    }
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"central=vmc", (char*)"--central=hard"}; cli::take_central_key(3, v, 4); }));  // twice
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"central=vmc"}; cli::take_central_key(2, v, 4); }));                           // positional arguments missing
    cli::check_nucleus(4, 2); cli::check_nucleus(1, 0); cli::check_nucleus(2, 1); cli::check_nucleus(208, 82);
    CHECK(throws([] { cli::check_nucleus(0, 0); }));
    CHECK(throws([] { cli::check_nucleus(4, 5); }));
    CHECK(throws([] { cli::check_nucleus(4, -1); }));

    CHECK(cli::check_name("He4") == "He4");
    CHECK(throws([] { cli::check_name(""); }));
    CHECK(throws([] { cli::check_name("../He4"); }));
    CHECK(throws([] { cli::check_name("a b"); }));

    CHECK(cli::dir_exists(DATA_MOSH_DIR));
    CHECK(!cli::dir_exists("/nonexistent/dir"));
    CHECK(!cli::dir_exists(__FILE__)); // a file is not a directory
    cli::check_dir(DATA_MOSH_DIR, "d");
    CHECK(throws([] { cli::check_dir("/nonexistent/dir", "out"); }));

    cli::check_argc(4, 3, 5);
    CHECK(throws([] { cli::check_argc(2, 3, 5); }));
    CHECK(throws([] { cli::check_argc(7, 3, 5); }));
    return test_report();
}
