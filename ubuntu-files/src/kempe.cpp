#include "kempe.hpp"
#include <scip/scip.h>
#include <scip/scipdefplugins.h>
#include <scip/cons_linear.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <exception>
#include <functional>
#include <limits>
#include <mutex>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <thread>

namespace kempe {
namespace {
void checked(SCIP_RETCODE result) {
    if (result != SCIP_OKAY)
        throw std::runtime_error("SCIP API error " + std::to_string(static_cast<int>(result)));
}
class Model {
public:
    SCIP* scip = nullptr;
    explicit Model(const char* name) {
        checked(SCIPcreate(&scip));
        try {
            checked(SCIPincludeDefaultPlugins(scip));
            checked(SCIPsetIntParam(scip, "display/verblevel", 0));
            checked(SCIPcreateProbBasic(scip, name));
            checked(SCIPsetIntParam(scip, "limits/solutions", 1));
        } catch (...) {
            SCIPfree(&scip);
            throw;
        }
    }
    ~Model() { SCIPfree(&scip); }
    Model(const Model&) = delete;
    Model& operator=(const Model&) = delete;
    SCIP_VAR* binary() {
        SCIP_VAR* var = nullptr;
        checked(SCIPcreateVarBasic(scip, &var, "", 0, 1, 0, SCIP_VARTYPE_BINARY));
        const auto result = SCIPaddVar(scip, var);
        auto* borrowed = var;
        checked(SCIPreleaseVar(scip, &var));
        checked(result);
        return borrowed; // The problem owns a reference until Model destruction.
    }
    void row(std::vector<SCIP_VAR*> vars, double lower, double upper) {
        std::vector<SCIP_Real> values(vars.size(), 1);
        SCIP_CONS* cons = nullptr;
        checked(SCIPcreateConsBasicLinear(scip, &cons, "", static_cast<int>(vars.size()),
                                          vars.data(), values.data(), lower, upper));
        const auto result = SCIPaddCons(scip, cons);
        checked(SCIPreleaseCons(scip, &cons));
        checked(result);
    }
    bool feasible() {
        checked(SCIPsolve(scip));
        if (SCIPgetNSols(scip) > 0) return true;
        if (SCIPgetStatus(scip) == SCIP_STATUS_INFEASIBLE) return false;
        throw std::runtime_error("SCIP did not establish feasibility or infeasibility (status " +
                                 std::to_string(static_cast<int>(SCIPgetStatus(scip))) + ")");
    }
};

int first(Mask mask) { return std::countr_zero(mask); }
int last(Mask mask) { return 63 - std::countl_zero(mask); }
void require_colors(int colors) {
    if (colors < 1 || colors > 64) throw std::runtime_error("Number of colors must be in 1..64");
}
void parallel_for(std::size_t count, unsigned threads,
                  const std::function<void(std::size_t, unsigned)>& function) {
    if (!count) return;
    threads = static_cast<unsigned>(std::min<std::size_t>(threads, count));
    if (threads == 1) {
        for (std::size_t i = 0; i < count; ++i) function(i, 0);
        return;
    }
    std::atomic<std::size_t> next{0};
    std::atomic<bool> failed{false};
    std::mutex error_mutex;
    std::exception_ptr error;
    std::vector<std::jthread> workers;
    for (unsigned worker = 0; worker < threads; ++worker) {
        workers.emplace_back([&, worker] {
            try {
                while (!failed.load(std::memory_order_relaxed)) {
                    const auto i = next.fetch_add(1, std::memory_order_relaxed);
                    if (i >= count) break;
                    function(i, worker);
                }
            } catch (...) {
                std::lock_guard lock(error_mutex);
                if (!error) error = std::current_exception();
                failed.store(true, std::memory_order_relaxed);
            }
        });
    }
    for (auto& worker : workers) worker.join();
    if (error) std::rethrow_exception(error);
}
std::vector<Mask> combinations(int colors, int degree) {
    std::vector<Mask> result;
    if (degree > colors) return result;
    // Gosper's hack enumerates all degree-bit masks without a color-set allocation.
    if (degree == 0) return {0};
    if (degree == 64) return {~Mask{0}};
    Mask mask = (Mask{1} << degree) - 1;
    const Mask allowed = colors == 64 ? ~Mask{0} : (Mask{1} << colors) - 1;
    while ((mask & ~allowed) == 0) {
        result.push_back(mask);
        const Mask low = mask & (~mask + 1);
        const Mask raised = mask + low;
        if (!raised) break;
        mask = raised | (((raised ^ mask) >> 2) / low);
    }
    return result;
}
Coloring decode(std::uint64_t index, const std::vector<std::vector<Mask>>& options) {
    Coloring coloring(options.size());
    for (std::size_t b = options.size(); b-- > 0;) {
        coloring[b] = options[b][index % options[b].size()];
        index /= options[b].size();
    }
    return coloring;
}
double seconds(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}
} // namespace

std::size_t ColoringHash::operator()(const Coloring& coloring) const noexcept {
    std::size_t hash = coloring.size();
    for (auto mask : coloring)
        hash ^= std::hash<Mask>{}(mask) + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
    return hash;
}

struct ExtensionSolver::Impl {
    const Graph& graph;
    int colors;
    Model model{"edge_coloring"};
    std::vector<SCIP_VAR*> vars;
    std::vector<SCIP_VAR*> fixed;
    bool solved = false;
    Impl(const Graph& graph_, int colors_) : graph(graph_), colors(colors_) {
        require_colors(colors);
        vars.reserve(graph.edges.size() * static_cast<std::size_t>(colors));
        for (std::size_t i = 0; i < graph.edges.size() * static_cast<std::size_t>(colors); ++i)
            vars.push_back(model.binary());
        for (std::size_t e = 0; e < graph.edges.size(); ++e) {
            std::vector<SCIP_VAR*> row;
            for (int c = 0; c < colors; ++c) row.push_back(vars[e * colors + c]);
            model.row(std::move(row), 1, 1);
        }
        for (const auto& incident : graph.incident) {
            if (incident.size() < 2) continue;
            for (int c = 0; c < colors; ++c) {
                std::vector<SCIP_VAR*> row;
                for (int e : incident) row.push_back(vars[e * colors + c]);
                model.row(std::move(row), -SCIPinfinity(model.scip), 1);
            }
        }
    }
};
ExtensionSolver::ExtensionSolver(const Graph& graph, int colors)
    : impl_(std::make_unique<Impl>(graph, colors)) {}
ExtensionSolver::~ExtensionSolver() = default;
bool ExtensionSolver::does_extend(const Coloring& coloring) {
    auto& s = *impl_;
    if (coloring.size() != s.graph.degrees.size())
        throw std::runtime_error("Frontier coloring has the wrong number of boundary vertices");
    const Mask allowed = s.colors == 64 ? ~Mask{0} : (Mask{1} << s.colors) - 1;
    for (std::size_t b = 0; b < coloring.size(); ++b)
        if ((coloring[b] & ~allowed) || std::popcount(coloring[b]) != s.graph.degrees[b])
            throw std::runtime_error("Frontier coloring has an invalid color or degree");
    if (s.solved) checked(SCIPfreeTransform(s.model.scip));
    s.solved = false;
    for (auto* var : s.fixed) checked(SCIPchgVarLb(s.model.scip, var, 0));
    s.fixed.clear();
    for (std::size_t e = 0; e < s.graph.edges.size(); ++e) {
        const auto& edge = s.graph.edges[e];
        if (edge.boundary < 0) continue;
        Mask mask = coloring[edge.boundary];
        for (int j = 0; j < edge.slot; ++j) mask &= mask - 1;
        auto* var = s.vars[e * s.colors + first(mask)];
        checked(SCIPchgVarLb(s.model.scip, var, 1));
        s.fixed.push_back(var);
    }
    const bool result = s.model.feasible();
    s.solved = true;
    return result;
}

bool are_crossing(Mask edge1, Mask edge2) {
    if (!edge1 || !edge2) throw std::runtime_error("Auxiliary hyperedges must be nonempty");
    if (std::popcount(edge1) == 1 || std::popcount(edge2) == 1) return false;
    const bool edge1_starts = first(edge1) <= first(edge2);
    Mask start = edge1_starts ? edge1 : edge2;
    const Mask test = edge1_starts ? edge2 : edge1;
    const int low = first(test), high = last(test);
    while (start) {
        const int vertex = first(start);
        if (low < vertex && vertex < high) return true;
        start &= start - 1;
    }
    return false;
}

Auxiliary create_auxiliary(const Coloring& coloring, int i, int j,
                           const ColoringSet& unextendable) {
    if (coloring.size() > 64 || i < 0 || j < 0 || i >= 64 || j >= 64 || i == j)
        throw std::runtime_error("Invalid auxiliary graph dimensions or color pair");
    const Mask pair = (Mask{1} << i) | (Mask{1} << j);
    Auxiliary auxiliary;
    Mask couples = 0;
    for (std::size_t b = 0; b < coloring.size(); ++b) {
        const auto used = coloring[b] & pair;
        if (used) auxiliary.vertices |= Mask{1} << b;
        if (used == pair) couples |= Mask{1} << b;
    }
    const Mask singles = auxiliary.vertices & ~couples;
    Coloring changed = coloring;
    for (Mask starts = auxiliary.vertices; starts; starts &= starts - 1) {
        const int start = first(starts);
        const Mask start_bit = Mask{1} << start;
        for (Mask ends = starts; ends; ends &= ends - 1) {
            const int end = first(ends);
            const Mask end_bit = Mask{1} << end;
            if (singles & start_bit) changed[start] ^= pair;
            if (end != start && (singles & end_bit)) changed[end] ^= pair;
            if (unextendable.contains(changed)) {
                if (start == end) {
                    auxiliary.edges.push_back(start_bit);
                } else {
                    const Mask middle = couples & ~(start_bit | end_bit);
                    Mask subset = middle;
                    while (true) {
                        auxiliary.edges.push_back(subset | start_bit | end_bit);
                        if (!subset) break;
                        subset = (subset - 1) & middle;
                    }
                }
            }
            if (singles & start_bit) changed[start] ^= pair;
            if (end != start && (singles & end_bit)) changed[end] ^= pair;
        }
    }
    return auxiliary;
}

bool has_ncpm(const Auxiliary& auxiliary) {
    if (!auxiliary.vertices) return true;
    Mask covered = 0;
    Mask singletons = 0;
    bool has_full_edge = false;
    for (Mask edge : auxiliary.edges) {
        if (!edge || (edge & ~auxiliary.vertices))
            throw std::runtime_error("Invalid auxiliary hyperedge");
        covered |= edge;
        if (std::has_single_bit(edge)) singletons |= edge;
        has_full_edge |= edge == auxiliary.vertices;
    }
    if (covered != auxiliary.vertices) return false;
    if (has_full_edge || singletons == auxiliary.vertices) return true;

    constexpr auto vertex_limit = std::numeric_limits<Mask>::digits;
    std::array<std::vector<Mask>, vertex_limit> edges_by_first;
    for (Mask edge : auxiliary.edges) edges_by_first[first(edge)].push_back(edge);

    // Each subproblem is an interval of the original vertex order, even for sparse masks.
    // For a fixed first vertex, each bit records the result for one last vertex.
    std::array<Mask, vertex_limit> checked_intervals{};
    std::array<Mask, vertex_limit> feasible_intervals{};
    const auto search = [&](const auto& self, Mask vertices) -> bool {
        if (!(vertices & ~singletons)) return true;
        const int start = first(vertices);
        const Mask end_bit = Mask{1} << last(vertices);
        if (checked_intervals[start] & end_bit) return (feasible_intervals[start] & end_bit) != 0;

        for (Mask edge : edges_by_first[start]) {
            if (edge & ~vertices) continue;

            // The edge covering the first vertex confines every other edge to one gap.
            // Test the interior gaps, then the suffix after the last vertex of the edge.
            Mask remaining = vertices ^ edge;
            Mask boundaries = edge & (edge - 1);
            for (; boundaries; boundaries &= boundaries - 1) {
                const Mask boundary = Mask{1} << first(boundaries);
                const Mask gap = remaining & (boundary - 1);
                if (!self(self, gap)) break;
                remaining ^= gap;
            }
            if (!boundaries && self(self, remaining)) {
                checked_intervals[start] |= end_bit;
                feasible_intervals[start] |= end_bit;
                return true;
            }
        }
        checked_intervals[start] |= end_bit;
        return false;
    };
    return search(search, auxiliary.vertices);
}
bool is_good(const Coloring& coloring, int colors, const ColoringSet& unextendable) {
    for (int i = 0; i < colors; ++i)
        for (int j = i + 1; j < colors; ++j)
            if (!has_ncpm(create_auxiliary(coloring, i, j, unextendable))) return true;
    return false;
}

Configuration::Configuration(Graph graph, int colors) : graph_(std::move(graph)), colors_(colors) {
    require_colors(colors);
    graph_.finalize();
}
Result Configuration::run(unsigned threads, bool init_only, std::ostream& progress) const {
    if (!threads) throw std::runtime_error("Thread count must be positive");
    Result result;
    std::vector<std::vector<Mask>> options;
    result.total_colorings = 1;
    for (int degree : graph_.degrees) {
        options.push_back(combinations(colors_, degree));
        const auto count = options.back().size();
        if (!count) { result.total_colorings = 0; break; }
        if (result.total_colorings > std::numeric_limits<std::uint64_t>::max() / count)
            throw std::runtime_error("Frontier coloring count exceeds uint64_t capacity");
        result.total_colorings *= count;
    }
    progress << "Frontier colorings: " << result.total_colorings << '\n';
    auto start = std::chrono::steady_clock::now();
    const unsigned worker_count = static_cast<unsigned>(std::min<std::uint64_t>(
        threads, std::max<std::uint64_t>(1, result.total_colorings)));
    std::vector<std::unique_ptr<ExtensionSolver>> solvers;
    if (result.total_colorings)
        for (unsigned worker = 0; worker < worker_count; ++worker)
            solvers.push_back(std::make_unique<ExtensionSolver>(graph_, colors_));
    // Bound temporary storage independently of the exponential coloring count.
    constexpr std::size_t batch_size = 2048;
    for (std::uint64_t offset = 0; offset < result.total_colorings;) {
        const auto count = static_cast<std::size_t>(std::min<std::uint64_t>(
            batch_size, result.total_colorings - offset));
        std::vector<Coloring> batch;
        batch.reserve(count);
        for (std::size_t i = 0; i < count; ++i) batch.push_back(decode(offset + i, options));
        std::vector<unsigned char> extends(count);
        parallel_for(count, worker_count, [&](std::size_t i, unsigned worker) {
            extends[i] = solvers[worker]->does_extend(batch[i]);
        });
        for (std::size_t i = 0; i < count; ++i)
            if (!extends[i]) result.unextendable.insert(std::move(batch[i]));
        offset += count;
        progress << "Checked " << offset << '/' << result.total_colorings
                 << "; |U|=" << result.unextendable.size() << '\n' << std::flush;
    }
    solvers.clear();
    result.initial_unextendable = result.unextendable.size();
    progress << "Initial |U|=" << result.initial_unextendable << "; initialization seconds="
             << seconds(start) << '\n';
    if (init_only) return result;
    while (!result.unextendable.empty()) {
        start = std::chrono::steady_clock::now();
        std::vector<Coloring> snapshot(result.unextendable.begin(), result.unextendable.end());
        std::vector<unsigned char> remove(snapshot.size());
        // All workers read the same U; apply removals only after the round completes.
        parallel_for(snapshot.size(), threads, [&](std::size_t i, unsigned) {
            remove[i] = is_good(snapshot[i], colors_, result.unextendable);
        });
        for (std::size_t i = 0; i < snapshot.size(); ++i)
            if (remove[i]) result.unextendable.erase(snapshot[i]);
        result.round_sizes.push_back(result.unextendable.size());
        progress << "Round " << result.round_sizes.size() << ": |U|=" << result.unextendable.size()
                 << "; seconds=" << seconds(start) << '\n' << std::flush;
        if (result.unextendable.size() == snapshot.size()) break;
    }
    return result;
}

void write_colorings_json(std::ostream& out, const ColoringSet& colorings) {
    std::vector<Coloring> ordered(colorings.begin(), colorings.end());
    std::sort(ordered.begin(), ordered.end());
    out << '[';
    bool first_coloring = true;
    for (const auto& coloring : ordered) {
        if (!first_coloring) out << ',';
        first_coloring = false;
        out << '[';
        for (std::size_t b = 0; b < coloring.size(); ++b) {
            if (b) out << ',';
            out << '[';
            bool first_color = true;
            for (Mask mask = coloring[b]; mask; mask &= mask - 1) {
                if (!first_color) out << ',';
                first_color = false;
                out << first(mask);
            }
            out << ']';
        }
        out << ']';
    }
    out << "]\n";
}
std::vector<Coloring> find_equiv_classes(const ColoringSet& colorings, int colors) {
    require_colors(colors);
    if (colors > 8) throw std::runtime_error("Equivalence enumeration is limited to at most 8 colors");
    ColoringSet seen;
    std::vector<Coloring> representatives;
    std::vector<Coloring> ordered(colorings.begin(), colorings.end());
    std::sort(ordered.begin(), ordered.end());
    for (const auto& coloring : ordered) {
        if (seen.contains(coloring)) continue;
        representatives.push_back(coloring);
        std::vector<int> permutation(colors);
        std::iota(permutation.begin(), permutation.end(), 0);
        do {
            Coloring image(coloring.size());
            for (std::size_t b = 0; b < coloring.size(); ++b)
                for (Mask mask = coloring[b]; mask; mask &= mask - 1) {
                    const int color = first(mask);
                    if (color >= colors) throw std::runtime_error("Invalid color in equivalence input");
                    image[b] |= Mask{1} << permutation[color];
                }
            seen.insert(std::move(image));
        } while (std::next_permutation(permutation.begin(), permutation.end()));
    }
    return representatives;
}
} // namespace kempe
