#include "lca_error.h"
#include "provenance.h"
#include <algorithm>
#include <map>
#include <vector>
#include <sstream>
#include <fstream>
#include <ctime>
#include <iomanip>
#include <omp.h>
#include <unistd.h>
#include <cstring>
#include <cstdlib>
#include <iostream>

namespace provenance {
namespace build { // defined in the generated nmd_gitversion.cpp
extern const char* const git_describe; extern const char* const git_hash; extern const char* const git_branch;
extern const char* const git_state; extern const char* const build_type; extern const char* const flags;
extern const char* const git_diff_sha; extern const char* const git_changed;
}

namespace {
std::string& cmdline() { static std::string s; return s; }
std::vector<std::pair<std::string, std::string> >& params() { static std::vector<std::pair<std::string, std::string> > p; return p; }
}

void init(int argc, char** argv) {
    std::ostringstream s;
    for (int i = 0; i < argc; ++i) s << (i ? " " : "") << argv[i];
    cmdline() = s.str();
}

void set(const std::string& key, const std::string& value) {
    for (size_t i = 0; i < params().size(); ++i)
        if (params()[i].first == key) { params()[i].second = value; return; }
    params().push_back(std::make_pair(key, value));
}
void set(const std::string& key, double value) { std::ostringstream s; s << std::setprecision(10) << value; set(key, s.str()); }
void set(const std::string& key, int value) { set(key, std::to_string(value)); }
void set(const std::string& key, bool value) { set(key, std::string(value ? "true" : "false")); }

void set_settings(const options::Settings& s) {
    set("central correlation function", options::name(s.central));
    set("correlations", options::describe(s.corr, options::name(s.central)));
    set("a", s.a); set("b", s.b); // hbar omega = a A^-1/3 - b A^-2/3 [MeV]
    set("output layout", options::name(s.layout));
    if (s.mean_field != options::MeanField::Oscillator) set("mean field", s.mean_field == options::MeanField::WoodsSaxonFit ? "Woods-Saxon, fitted with correlations" : "Woods-Saxon"); // potential and energies: driver::make_nucleus
    if (s.cm) set("centre of mass", std::string(s.mean_field == options::MeanField::Oscillator ? "motion of the nucleus removed" : "motion of the nucleus removed approximately, correction of the oscillator with the same radius"));
}

std::string version() { return std::string(build::git_describe) + " (" + build::git_state + ")"; }

namespace {
/// name of the container image, from the environment variable LCA_CONTAINER (set in Dockerfile and lca.def); empty outside a container
std::string container() {
    const char* name = std::getenv("LCA_CONTAINER");
    return name ? name : "";
}
}

std::string header() {
    std::ostringstream s;
    char host[256] = "unknown";
    gethostname(host, sizeof(host) - 1);
    host[sizeof(host) - 1] = '\0';
    time_t now = time(nullptr);
    char buf[100];
    struct tm tm_;
    localtime_r(&now, &tm_);
    strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", &tm_);
    s << "# provenance: command = " << (cmdline().empty() ? "(not recorded)" : cmdline()) << "\n";
    for (size_t i = 0; i < params().size(); ++i)
        s << "# provenance: " << params()[i].first << " = " << params()[i].second << "\n";
    s << "# provenance: code = " << build::git_describe << " " << build::git_state << " commit " << build::git_hash
      << " branch " << build::git_branch << "\n";
    if (std::string(build::git_state) == "dirty")
        s << "# provenance: uncommitted changes = diff sha1 " << build::git_diff_sha << ", files " << build::git_changed << "\n";
    s << "# provenance: build = " << build::build_type << ", " << build::flags << "\n";
    s << "# provenance: run = " << buf << " on " << host << ", omp_max_threads " << omp_get_max_threads() << "\n";
    if (!container().empty()) {
        std::string name = container();
        std::replace(name.begin(), name.end(), '\n', ' '); // the header has one line per item
        s << "# provenance: container = " << name << "\n";
    }
    return s.str();
}

namespace {
/// JSON string literal (escapes quotes, backslashes and control characters)
std::string quote(const std::string& in) {
    std::string o = "\"";
    for (unsigned char c : in) {
        if (c == '"') o += "\\\"";
        else if (c == '\\') o += "\\\\";
        else if (c == '\n') o += "\\n";
        else if (c == '\t') o += "\\t";
        else if (c < 0x20) { char b[8]; snprintf(b, sizeof(b), "\\u%04x", c); o += b; }
        else o += c;
    }
    return o + "\"";
}
}

std::string json() {
    char host[256] = "unknown";
    gethostname(host, sizeof(host) - 1);
    host[sizeof(host) - 1] = '\0';
    time_t now = time(nullptr);
    char buf[100];
    struct tm tm_;
    localtime_r(&now, &tm_);
    strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", &tm_);
    std::ostringstream s;
    s << "{\n  \"command\": " << quote(cmdline()) << ",\n  \"parameters\": {";
    for (size_t i = 0; i < params().size(); ++i)
        s << (i ? "," : "") << "\n    " << quote(params()[i].first) << ": " << quote(params()[i].second);
    s << "\n  },\n  \"code\": {\"describe\": " << quote(build::git_describe) << ", \"state\": " << quote(build::git_state)
      << ", \"commit\": " << quote(build::git_hash) << ", \"branch\": " << quote(build::git_branch)
      << ", \"diff_sha1\": " << quote(build::git_diff_sha) << ", \"changed_files\": " << quote(build::git_changed) << "},\n"
      << "  \"build\": {\"type\": " << quote(build::build_type) << ", \"compiler\": " << quote(build::flags) << "},\n"
      << "  \"run\": {\"time\": " << quote(buf) << ", \"host\": " << quote(host) << ", \"omp_max_threads\": " << omp_get_max_threads();
    if (!container().empty()) s << ", \"container\": " << quote(container());
    s << "}\n}\n";
    return s.str();
}

void write_sidecar(const std::string& file) {
    std::ofstream out; lca::open_out(out, file + ".provenance");
    out << header();
    lca::close_out(out, file + ".provenance");
    std::ofstream js; lca::open_out(js, file + ".provenance.json");
    js << json();
    lca::close_out(js, file + ".provenance.json");
}

void write_json(const std::string& file) {
    std::ofstream js; lca::open_out(js, file + ".provenance.json");
    js << json();
    lca::close_out(js, file + ".provenance.json");
}

void handle_version(int argc, char** argv) {
    if (argc == 2 && (!strcmp(argv[1], "--version") || !strcmp(argv[1], "-V"))) {
        std::cout << argv[0] << ": LCA code " << version() << ", commit " << build::git_hash << ", " << build::build_type << " build ("
                  << build::flags << ")" << std::endl;
        exit(0);
    }
}

void reset() { cmdline().clear(); params().clear(); }

}
