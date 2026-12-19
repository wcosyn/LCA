#include "provenance.h"
#include <map>
#include <vector>
#include <sstream>
#include <fstream>
#include <ctime>
#include <iomanip>
#include <omp.h>
#include <unistd.h>

namespace provenance {
namespace build { // defined in the generated nmd_gitversion.cpp
extern const char* const git_describe; extern const char* const git_hash; extern const char* const git_branch;
extern const char* const git_state; extern const char* const build_type; extern const char* const flags;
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

std::string version() { return std::string(build::git_describe) + " (" + build::git_state + ")"; }

std::string header() {
    std::ostringstream s;
    char host[256] = "unknown";
    gethostname(host, sizeof(host) - 1);
    host[sizeof(host) - 1] = '\0';
    time_t now = time(0);
    char buf[100];
    struct tm tm_;
    localtime_r(&now, &tm_);
    strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", &tm_);
    s << "# provenance: command = " << (cmdline().empty() ? "(not recorded)" : cmdline()) << "\n";
    for (size_t i = 0; i < params().size(); ++i)
        s << "# provenance: " << params()[i].first << " = " << params()[i].second << "\n";
    s << "# provenance: code = " << build::git_describe << " " << build::git_state << " commit " << build::git_hash
      << " branch " << build::git_branch << "\n";
    s << "# provenance: build = " << build::build_type << ", " << build::flags << "\n";
    s << "# provenance: run = " << buf << " on " << host << ", omp_max_threads " << omp_get_max_threads() << "\n";
    return s.str();
}

void write_sidecar(const std::string& file) {
    std::ofstream out((file + ".provenance").c_str());
    out << header();
}

void reset() { cmdline().clear(); params().clear(); }

}
