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
                                    const lca::StateSelection& selection) {
    const std::string d = run_dir(outdir, name, s);
    std::vector<std::string> f;
    for (const std::string& c : channels()) f.push_back(d + "/" + program + "." + c + selection.tag() + ".dat");
    return f;
}

std::string json_stem(const std::string& program, const std::string& outdir, const std::string& name, const options::Settings& s, const lca::StateSelection& selection) {
    if (s.layout == options::Layout::Tree) return run_dir(outdir, name, s) + "/" + program + selection.tag();
    return outdir + "/" + program + selection.tag() + "." + name + "." + s.tag();
}

}
