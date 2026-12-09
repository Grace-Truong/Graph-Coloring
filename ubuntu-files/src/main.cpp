#include "kempe.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <thread>

namespace {
void usage(std::ostream& out) {
    out << "Usage: kempe-reducibility [options] configuration.ggb\n"
           "  --colors N       Number of colors (default 6; range 1..64)\n"
           "  --threads N      Independent solver workers (default CPUs, capped at 8)\n"
           "  --inspect        Print graph/boundary JSON without solving\n"
           "  --init-only      Classify frontier colorings without reduction rounds\n"
           "  --dump-u FILE    Write remaining U as JSON (also with --init-only)\n"
           "  --dot FILE       Write graph and frontier slots in Graphviz format\n"
           "  --equiv-classes  Report color-permutation classes of remaining U (<=8 colors)\n"
           "  --help           Show this help\n";
}
unsigned positive(const std::string& value, const std::string& option) {
    if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
        throw std::runtime_error(option + " requires a positive integer");
    std::size_t used = 0;
    const auto number = std::stoull(value, &used);
    if (!number || number > std::numeric_limits<unsigned>::max() || used != value.size())
        throw std::runtime_error("Invalid value for " + option);
    return static_cast<unsigned>(number);
}
std::ofstream output_file(const std::string& path) {
    std::ofstream output(path);
    if (!output) throw std::runtime_error("Cannot open output file: " + path);
    output.exceptions(std::ios::badbit | std::ios::failbit);
    return output;
}
}
int main(int argc, char** argv) {
    try {
        unsigned colors = 6;
        unsigned threads = std::min(8u, std::max(1u, std::thread::hardware_concurrency()));
        bool inspect = false, init_only = false, equivalence = false;
        std::string filename, dump, dot;
        for (int i = 1; i < argc; ++i) {
            const std::string arg = argv[i];
            auto value = [&]() -> std::string {
                if (++i == argc) throw std::runtime_error("Missing value for " + arg);
                return argv[i];
            };
            if (arg == "--help" || arg == "-h") { usage(std::cout); return 0; }
            if (arg == "--colors") colors = positive(value(), arg);
            else if (arg == "--threads") threads = positive(value(), arg);
            else if (arg == "--inspect") inspect = true;
            else if (arg == "--init-only") init_only = true;
            else if (arg == "--equiv-classes") equivalence = true;
            else if (arg == "--dump-u") dump = value();
            else if (arg == "--dot") dot = value();
            else if (arg.starts_with('-')) throw std::runtime_error("Unknown option: " + arg);
            else if (filename.empty()) filename = arg;
            else throw std::runtime_error("Expected one GeoGebra filename");
        }
        if (filename.empty()) { usage(std::cerr); return 2; }
        if (colors > 64) throw std::runtime_error("Number of colors must be in 1..64");
        if (equivalence && colors > 8)
            throw std::runtime_error("--equiv-classes requires at most 8 colors");
        const auto graph = kempe::import_geogebra(filename);
        if (!dot.empty()) { auto file = output_file(dot); kempe::write_dot(file, graph); }
        if (inspect) { kempe::write_graph_json(std::cout, graph); return 0; }
        kempe::Configuration config(graph, static_cast<int>(colors));
        const auto result = config.run(threads, init_only, std::cout);
        if (!dump.empty()) {
            auto file = output_file(dump);
            kempe::write_colorings_json(file, result.unextendable);
        }
        if (equivalence)
            std::cout << "Color-permutation classes: "
                      << kempe::find_equiv_classes(result.unextendable, colors).size() << '\n';
        if (init_only) std::cout << "Initialization complete; |U|=" << result.unextendable.size() << '\n';
        else std::cout << (result.unextendable.empty() ? "Reducible" : "Not reducible") << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 2;
    }
}
