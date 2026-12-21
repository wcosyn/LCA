#include "output_layout.h"
#include <cerrno>
#include <cstring>
#include <stdexcept>
#include <sys/stat.h>
#include <sys/types.h>

namespace layout {

const std::vector<std::string>& channels() {
    static const std::vector<std::string> c = {"pp", "nn", "np_p", "np_n", "all_p", "all_n", "all"};
    return c;
}

static void make_dirs(const std::string& path) {
    for (size_t pos = 1; pos <= path.size(); pos++) {
        if (pos != path.size() && path[pos] != '/') continue;
        const std::string part = path.substr(0, pos);
        if (mkdir(part.c_str(), 0777) != 0 && errno != EEXIST)
            throw std::runtime_error("cannot create directory " + part + ": " + std::strerror(errno));
    }
}

std::string run_dir(const std::string& outdir, const std::string& name, const options::Settings& s) {
    const std::string d = outdir + "/" + name + "/" + s.tag();
    make_dirs(d);
    return d;
}

std::vector<std::string> tree_files(const std::string& program, const std::string& outdir, const std::string& name, const options::Settings& s,
                                    int nA, int lA, int nB, int lB) {
    const std::string d = run_dir(outdir, name, s);
    std::string shells;
    if (nA != -1 || lA != -1 || nB != -1 || lB != -1)
        shells = ".shell" + std::to_string(nA) + "_" + std::to_string(lA) + "_" + std::to_string(nB) + "_" + std::to_string(lB);
    std::vector<std::string> f;
    for (const std::string& c : channels()) f.push_back(d + "/" + program + "." + c + shells + ".dat");
    return f;
}

std::string json_stem(const std::string& program, const std::string& outdir, const std::string& name, const options::Settings& s) {
    if (s.layout == options::Layout::Tree) return run_dir(outdir, name, s) + "/" + program;
    return outdir + "/" + program + "." + name + "." + s.tag();
}

}
