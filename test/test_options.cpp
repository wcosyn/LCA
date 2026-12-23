// Unit test of the named options (include/options.h) and the key=value parsing in include/cliargs.h.
#include "check.h"
#include "cliargs.h"
#include "options.h"
#include "output_layout.h"

template <class F> static bool throws(F f) { try { f(); } catch (cli::Error&) { return true; } catch (std::invalid_argument&) { return true; } return false; }

int main() {
    using namespace options;
    // enums <-> names, legacy numeric forms
    CHECK(parse_central("hardcore") == Central::HardCore && parse_central("hard") == Central::HardCore && parse_central("1") == Central::HardCore);
    CHECK(parse_central("vmc") == Central::VMC && parse_central("soft") == Central::VMC && parse_central("0") == Central::VMC);
    CHECK(throws([] { parse_central("2"); }));
    CHECK(std::string(name(Central::HardCore)) == "hardcore" && std::string(name(Central::VMC)) == "vmc");
    CHECK(is_hard(Central::HardCore) && !is_hard(Central::VMC));
    CHECK(int(Nucleon::Proton) == 1 && int(Nucleon::Neutron) == -1 && int(Nucleon::All) == 0); // legacy isospin projection t
    CHECK(parse_nucleon("p") == Nucleon::Proton && parse_nucleon("n") == Nucleon::Neutron && parse_nucleon("all") == Nucleon::All);
    CHECK(throws([] { parse_nucleon("proton"); }));
    CHECK(parse_pairs("pn") == Pairs::NP && parse_pairs("np") == Pairs::NP && parse_pairs("iso") == Pairs::Iso && parse_pairs("pp") == Pairs::PP);
    CHECK(throws([] { parse_pairs("xx"); }));
    CHECK(std::string(name(Pairs::NN)) == "nn" && std::string(name(Nucleon::Proton)) == "p");

    // correlations
    Correlations c = parse_correlations("all");
    CHECK(c.central && c.tensor && c.spinisospin);
    c = parse_correlations("central");
    CHECK(c.central && !c.tensor && !c.spinisospin);
    c = parse_correlations("spinisospin,central");
    CHECK(c.central && !c.tensor && c.spinisospin);
    c = parse_correlations("none");
    CHECK(!c.central && !c.tensor && !c.spinisospin);
    CHECK(throws([] { parse_correlations("none,central"); }));
    CHECK(throws([] { parse_correlations("tensor"); }));       // tensor needs central
    CHECK(throws([] { parse_correlations("central,foo"); }));
    CHECK(throws([] { parse_correlations(""); }));
    CHECK(describe(Correlations(true, true, true)) == "central,tensor,spinisospin");
    CHECK(describe(Correlations(true, false, true), "vmc") == "central(vmc),spinisospin");

    // key=value run options
    {
        char* argv[] = {(char*)"x", (char*)"qmax=7", (char*)"correlations=central,tensor", (char*)"a=40.5"};
        cli::RunOptions r = cli::parse_run_options(argv, 1, 4);
        CHECK(r.qmax == 7 && r.a == 40.5 && r.b == 25. && r.corr.central && r.corr.tensor && !r.corr.spinisospin);
    }
    { // --key=value is the same as key=value, also mixed
        char* argv[] = {(char*)"x", (char*)"--qmax=7", (char*)"correlations=central", (char*)"--layout=tree", (char*)"--a=40.5"};
        cli::RunOptions r = cli::parse_run_options(argv, 1, 5);
        CHECK(r.qmax == 7 && r.a == 40.5 && r.corr.central && !r.corr.tensor && r.layout == options::Layout::Tree);
    }
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"--qmax=7", (char*)"qmax=8"}; cli::parse_run_options(v, 1, 3); }));  // duplicate across forms
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"--foo=1"}; cli::parse_run_options(v, 1, 2); }));                    // unknown
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"--"}; cli::parse_run_options(v, 1, 2); }));                          // no key
    { // defaults
        char* argv[] = {(char*)"x"};
        cli::RunOptions r = cli::parse_run_options(argv, 1, 1);
        CHECK(r.qmax == 18 && r.a == 45. && r.b == 25. && r.corr.spinisospin);
    }
    { // legacy positional a b
        char* argv[] = {(char*)"x", (char*)"41.3", (char*)"15.6"};
        cli::RunOptions r = cli::parse_run_options(argv, 1, 3);
        CHECK(r.a == 41.3 && r.b == 15.6);
    }
    {
        char *legacy[] = {(char*)"x", (char*)"36.4215", (char*)"-0.3632"}, *key[] = {(char*)"x", (char*)"b=-0.3632"};
        CHECK(cli::parse_run_options(legacy, 1, 3).b == -0.3632 && cli::parse_run_options(key, 1, 2).b == -0.3632);
    }
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"41.3"}; cli::parse_run_options(v, 1, 2); }));              // only one legacy number
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"qmax=7", (char*)"qmax=8"}; cli::parse_run_options(v, 1, 3); })); // duplicate
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"foo=1"}; cli::parse_run_options(v, 1, 2); }));             // unknown
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"qmax=0"}; cli::parse_run_options(v, 1, 2); }));            // range
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"qmax=7", (char*)"45"}; cli::parse_run_options(v, 1, 3); })); // mixed
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"correlations=tensor"}; cli::parse_run_options(v, 1, 2); }));
    { // RunOptions is a Settings; central is set by the driver
        char* argv[] = {(char*)"x", (char*)"a=40", (char*)"correlations=central"};
        cli::RunOptions r = cli::parse_run_options(argv, 1, 3);
        r.central = Central::VMC;
        CHECK(r.tag() == "vmc_c_a40_b25" && !r.hard());
    }
    // layout
    CHECK(parse_layout("tree") == Layout::Tree && parse_layout("legacy") == Layout::Legacy && throws([] { parse_layout("flat"); }));
    {
        char* argv[] = {(char*)"x", (char*)"layout=legacy"};
        cli::RunOptions r = cli::parse_run_options(argv, 1, 2);
        CHECK(r.layout == Layout::Legacy && Settings().layout == Layout::Tree);
        CHECK(throws([] { char* v[] = {(char*)"x", (char*)"layout=x"}; cli::parse_run_options(v, 1, 2); }));
    }
    { // file names of the tree layout
        Settings s; s.central = Central::VMC; s.layout = Layout::Tree;
        const std::string top = "/tmp/test_options_layout";
        std::vector<std::string> f = layout::tree_files("obmd", top, "He4", s);
        CHECK(f.size() == 7 && f[0] == top + "/He4/vmc_all_a45_b25/obmd.pp.dat" && f[2].substr(f[2].rfind('/')) == "/obmd.np_p.dat" && f[6].substr(f[6].rfind('/')) == "/obmd.all.dat");
        lca::StateSelection selected;
        selected.nA = 1;
        selected.lA = 0;
        selected.S = 1;
        CHECK(layout::tree_files("obwd", top, "He4", s, selected)[3] == top + "/He4/vmc_all_a45_b25/obwd.np_n_nA1_lA0_S1.dat");
        CHECK(layout::json_stem("obmd", top, "He4", s) == top + "/He4/vmc_all_a45_b25/obmd");
        s.layout = Layout::Legacy;
        CHECK(layout::json_stem("obmd", top, "He4", s) == top + "/obmd.He4.vmc_all_a45_b25");
        CHECK(layout::channels().size() == 7 && layout::channels()[4] == "all_p");
    }
    return test_report();
}
