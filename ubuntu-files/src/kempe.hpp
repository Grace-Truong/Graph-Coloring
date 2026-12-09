#pragma once

#include <bit>
#include <cstdint>
#include <filesystem>
#include <iosfwd>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

namespace kempe {
using Mask = std::uint64_t;
using Coloring = std::vector<Mask>;
struct ColoringHash {
    std::size_t operator()(const Coloring& coloring) const noexcept;
};
using ColoringSet = std::unordered_set<Coloring, ColoringHash>;

struct Vertex {
    std::string label;
    double x = 0, y = 0;
};
struct Edge {
    int u, v;
    bool frontier = false;
    int boundary = -1, slot = -1;
};
struct Graph {
    std::vector<Vertex> vertices;
    std::vector<Edge> edges;
    std::vector<std::vector<int>> incident; // indexed by the vertex indices, incident[v] gives all edges touching v
    std::vector<int> boundary_order;
    std::vector<int> degrees;
    // Normalizes edge order and assigns deterministic frontier slots.
    void finalize();
};
Graph import_geogebra(const std::filesystem::path& filename);
void write_graph_json(std::ostream& out, const Graph& graph);
void write_dot(std::ostream& out, const Graph& graph);

struct Auxiliary {
    Mask vertices = 0;
    std::vector<Mask> edges;
};
bool are_crossing(Mask edge1, Mask edge2);
Auxiliary create_auxiliary(const Coloring& coloring, int i, int j,
                           const ColoringSet& unextendable);
bool has_ncpm(const Auxiliary& auxiliary);
bool is_good(const Coloring& coloring, int colors, const ColoringSet& unextendable);

class ExtensionSolver {
public:
    ExtensionSolver(const Graph& graph, int colors);
    ~ExtensionSolver();
    ExtensionSolver(const ExtensionSolver&) = delete;
    ExtensionSolver& operator=(const ExtensionSolver&) = delete;
    bool does_extend(const Coloring& coloring);
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

struct Result {
    std::uint64_t total_colorings = 0;
    std::size_t initial_unextendable = 0;
    std::vector<std::size_t> round_sizes;
    ColoringSet unextendable;
};
class Configuration {
public:
    Configuration(Graph graph, int colors);
    const Graph& graph() const { return graph_; }
    Result run(unsigned threads, bool init_only, std::ostream& progress) const;
private:
    Graph graph_;
    int colors_;
};
void write_colorings_json(std::ostream& out, const ColoringSet& colorings);
std::vector<Coloring> find_equiv_classes(const ColoringSet& colorings, int colors);
} // namespace kempe
