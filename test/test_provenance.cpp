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

    // JSON form: same fields, quotes / newlines / backslashes escaped
    provenance::reset();
    provenance::init(3, argv);
    provenance::set("note", "say \"hi\"\nback\\slash");
    provenance::set("A", 4);
    const std::string js = provenance::json();
    CHECK(js[0] == '{' && js[js.size() - 2] == '}');
    CHECK(contains(js, "\"command\": \"obmd 4 2\""));
    CHECK(contains(js, "\"note\": \"say \\\"hi\\\"\\nback\\\\slash\""));
    CHECK(contains(js, "\"A\": \"4\""));
    CHECK(contains(js, "\"diff_sha1\"") && contains(js, "\"changed_files\"") && contains(js, "\"omp_max_threads\""));
    // write_json: only the JSON file, no text sidecar
    const std::string fj = "/tmp/test_provenance_json.dat";
    provenance::write_json(fj);
    std::ifstream jf((fj + ".provenance.json").c_str());
    CHECK(bool(jf));
    std::string jfirst; std::getline(jf, jfirst);
    CHECK(jfirst == "{");
    std::ifstream jt((fj + ".provenance").c_str());
    CHECK(!jt);
    std::remove((fj + ".provenance.json").c_str());
    // a dirty build records which uncommitted state it is
    if (contains(provenance::version(), "(dirty)")) CHECK(contains(provenance::header(), "# provenance: uncommitted changes = diff sha1 "));
    else CHECK(!contains(provenance::header(), "uncommitted changes"));
    provenance::write_sidecar(f);
    std::ifstream js2((f + ".provenance.json").c_str());
    CHECK(bool(js2));
    std::remove((f + ".provenance").c_str());
    std::remove((f + ".provenance.json").c_str());

    // the container image, only inside a container
    unsetenv("LCA_CONTAINER");
    CHECK(!contains(provenance::header(), "container") && !contains(provenance::json(), "container"));
    setenv("LCA_CONTAINER", "lca v1\nsha256:12", 1);
    CHECK(contains(provenance::header(), "\n# provenance: container = lca v1 sha256:12\n"));
    CHECK(contains(provenance::json(), ", \"container\": \"lca v1\\nsha256:12\"}\n}\n"));
    unsetenv("LCA_CONTAINER");

    provenance::reset();
    CHECK(contains(provenance::header(), "(not recorded)"));
    return test_report();
}
