#include "output_layout.h"
#include <filesystem>
#include <stdexcept>
#include <system_error>

namespace layout {

const std::vector<std::string>& channels() {
    static const std::vector<std::string> c = {"pp", "nn", "np_p", "np_n", "all_p", "all_n", "all"};
    return c;
}

static void make_dirs(const std::string& path) {
    std::error_code ec;
    std::filesystem::create_directories(path, ec);
    if (ec) throw std::runtime_error("cannot create directory " + path + ": " + ec.message());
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
