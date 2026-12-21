#include "lca_error.h"
#include <cstdlib>
#include <exception>
#include <iostream>

namespace lca {

void open_out(std::ofstream& f, const std::string& path) {
    if (f.is_open()) f.close();
    f.clear();
    f.open(path.c_str());
    if (!f) throw Error("cannot open '" + path + "' for writing (does the directory exist?)");
}

void close_out(std::ofstream& f, const std::string& path) {
    f.flush();
    const bool ok = f.good();
    f.close();
    if (!ok || f.fail()) throw Error("writing '" + path + "' failed (disk full?)");
}

static void handler() {
    std::exception_ptr p = std::current_exception();
    if (p) {
        try { std::rethrow_exception(p); }
        catch (const std::exception& e) { std::cerr << "[Error] " << e.what() << std::endl; }
        catch (...) { std::cerr << "[Error] unknown exception" << std::endl; }
    } else {
        std::cerr << "[Error] terminate called" << std::endl;
    }
    std::_Exit(1);
}

void install_terminate_handler() { std::set_terminate(handler); }

}
