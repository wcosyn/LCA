// Unit test of the provenance header (include/provenance.h).
#include "check.h"
#include "provenance.h"
#include <sstream>
#include <fstream>
#include <cstdio>

static bool contains(const std::string& s, const std::string& t) { return s.find(t) != std::string::npos; }

int main() {
    provenance::reset();
    char a0[] = "obmd", a1[] = "4", a2[] = "2";
    char* argv[] = {a0, a1, a2};
    provenance::init(3, argv);
    provenance::set("A", 4);
    provenance::set("a", 45.);
    provenance::set("hard", true);
    provenance::set("name", "He4");
    provenance::set("A", 5); // overwrites, does not duplicate
    const std::string h = provenance::header();

    CHECK(contains(h, "# provenance: command = obmd 4 2\n"));
    CHECK(contains(h, "# provenance: A = 5\n"));
    CHECK(!contains(h, "A = 4"));
    CHECK(contains(h, "# provenance: a = 45\n"));
    CHECK(contains(h, "# provenance: hard = true\n"));
    CHECK(contains(h, "# provenance: name = He4\n"));
    CHECK(contains(h, "# provenance: code = "));
    CHECK(contains(h, "commit "));
    const bool have_git = !contains(h, "commit unknown"); // no git metadata in e.g. a docker build context
    CHECK(contains(h, "omp_max_threads"));
    // every line is a comment, so existing readers that skip '#' lines still work
    std::istringstream in(h); std::string line; int n = 0;
    while (std::getline(in, line)) { ++n; CHECK(line.compare(0, 2, "# ") == 0); }
    CHECK(n >= 8);

    const std::string v = provenance::version();
    CHECK(v.size() > 8 && (contains(v, "(clean)") || contains(v, "(dirty)") || (!have_git && contains(v, "(unknown)"))));

    const std::string f = "/tmp/test_provenance_sidecar.txt";
    provenance::write_sidecar(f);
    std::ifstream sc((f + ".provenance").c_str());
    CHECK(bool(sc));
    std::string first; std::getline(sc, first);
    CHECK(first == "# provenance: command = obmd 4 2");
    std::remove((f + ".provenance").c_str());

    provenance::reset();
    CHECK(contains(provenance::header(), "(not recorded)"));
    return test_report();
}
