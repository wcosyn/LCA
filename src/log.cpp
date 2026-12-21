/**
 * @file log.cpp
 * @brief Implementation of lca::logger.
 */
#include "log.h"
#include "lca_error.h"
#include <atomic>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <streambuf>

namespace lca {
namespace logger {

namespace {
/// streambuf that discards everything but keeps the stream in a good state
struct NullBuf : std::streambuf {
    int overflow(int c) override { return c; }
    std::streamsize xsputn(const char*, std::streamsize n) override { return n; }
};

/// -1 = not yet read from the environment
std::atomic<int>& state() { static std::atomic<int> l(-1); return l; }

/// null stream of the calling thread; intentionally never destroyed (messages may be written during static destruction)
std::ostream& null_stream() {
    static thread_local NullBuf* buf = new NullBuf;
    static thread_local std::ostream* os = new std::ostream(buf);
    return *os;
}
}

int level() {
    int l = state().load();
    if (l < 0) {
        const char* e = std::getenv("LCA_VERBOSE");
        l = normal;
        if (e && (!strcmp(e, "0") || !strcmp(e, "1") || !strcmp(e, "2"))) l = atoi(e);
        state().store(l);
    }
    return l;
}

void set_level(int l) { state().store(l < quiet ? quiet : (l > verbose ? verbose : l)); }

void init(int& argc, char** argv) {
    lca::install_terminate_handler(); // uncaught lca::Error -> "[Error] message", exit status 1
    int out = 1;
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "-v") || !strcmp(argv[i], "--verbose")) set_level(verbose);
        else if (!strcmp(argv[i], "-q") || !strcmp(argv[i], "--quiet")) set_level(quiet);
        else argv[out++] = argv[i];
    }
    for (int i = out; i < argc; ++i)
        argv[i] = nullptr;
    argc = out;
}

std::ostream& info() { return level() >= normal ? std::cout : null_stream(); }
std::ostream& debug() { return level() >= verbose ? std::cout : null_stream(); }

const char* usage() {
    return "options: -v | --verbose (internal progress messages), -q | --quiet (no library messages); environment LCA_VERBOSE=0|1|2";
}

} // namespace logger
} // namespace lca
