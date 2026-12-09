#include "kempe.hpp"
#include <pugixml.hpp>
#include <zip.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <memory>
#include <ostream>
#include <stdexcept>
#include <unordered_map>

namespace kempe {
namespace {
std::string required(pugi::xml_node node, const char* attribute) {
    const auto value = node.attribute(attribute);
    if (!value || !*value.value())
        throw std::runtime_error(std::string("Missing XML attribute '") + attribute + "'");
    return value.value();
}
double number(pugi::xml_node node, const char* attribute) {
    const auto text = required(node, attribute);
    std::size_t used = 0;
    const double value = std::stod(text, &used);
    if (used != text.size() || !std::isfinite(value))
        throw std::runtime_error("Invalid coordinate or color value: " + text);
    return value;
}
std::string read_xml(const std::filesystem::path& filename) {
    int error = 0;
    std::unique_ptr<zip_t, decltype(&zip_discard)> archive(
        zip_open(filename.string().c_str(), ZIP_RDONLY, &error), zip_discard);
    if (!archive) throw std::runtime_error("Cannot open GeoGebra archive: " + filename.string());
    zip_stat_t stat;
    zip_stat_init(&stat);
    if (zip_stat(archive.get(), "geogebra.xml", 0, &stat) != 0)
        throw std::runtime_error("GeoGebra archive has no geogebra.xml");
    constexpr zip_uint64_t max_xml = 64 * 1024 * 1024;
    if (stat.size > max_xml) throw std::runtime_error("geogebra.xml exceeds 64 MiB");
    std::unique_ptr<zip_file_t, decltype(&zip_fclose)> file(
        zip_fopen(archive.get(), "geogebra.xml", 0), zip_fclose);
    if (!file) throw std::runtime_error("Cannot read geogebra.xml");
    std::string data(static_cast<std::size_t>(stat.size), '\0');
    std::size_t offset = 0;
    while (offset < data.size()) {
        auto count = zip_fread(file.get(), data.data() + offset, data.size() - offset);
        if (count <= 0) throw std::runtime_error("Truncated or unreadable geogebra.xml");
        offset += static_cast<std::size_t>(count);
    }
    return data;
}
} // namespace

void Graph::finalize() {
    incident.assign(vertices.size(), {});
    boundary_order.clear();
    degrees.clear();
    for (auto& edge : edges) {
        if (edge.u > edge.v) std::swap(edge.u, edge.v);
        if (edge.u < 0 || edge.v >= static_cast<int>(vertices.size()) || edge.u == edge.v)
            throw std::runtime_error("Expected a loopless graph with valid endpoints");
        edge.boundary = edge.slot = -1;
    }
    std::sort(edges.begin(), edges.end(), [](const Edge& a, const Edge& b) {
        return std::pair(a.u, a.v) < std::pair(b.u, b.v);
    });
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const auto& edge = edges[e];
        if (e && edges[e - 1].u == edge.u && edges[e - 1].v == edge.v)
            throw std::runtime_error("Parallel/duplicate segments are not supported");
        incident[edge.u].push_back(static_cast<int>(e));
        incident[edge.v].push_back(static_cast<int>(e));
    }
    std::vector<bool> boundary(vertices.size(), false);
    for (const auto& edge : edges) {
        if (!edge.frontier) continue;
        const bool u_boundary = incident[edge.u].size() > 1;
        const bool v_boundary = incident[edge.v].size() > 1;
        if (u_boundary == v_boundary)
            throw std::runtime_error("Each blue frontier segment must join a boundary vertex to a leaf");
        boundary[u_boundary ? edge.u : edge.v] = true;
    }
    for (std::size_t v = 0; v < vertices.size(); ++v)
        if (boundary[v]) boundary_order.push_back(static_cast<int>(v));
    std::sort(boundary_order.begin(), boundary_order.end(), [&](int a, int b) {
        const double aa = std::atan2(vertices[a].y, vertices[a].x);
        const double ab = std::atan2(vertices[b].y, vertices[b].x);
        return aa == ab ? a < b : aa < ab;
    });
    if (boundary_order.size() > 64)
        throw std::runtime_error("This implementation supports at most 64 boundary vertices");
    for (std::size_t b = 0; b < boundary_order.size(); ++b) {
        int slot = 0;
        for (int e : incident[boundary_order[b]]) {
            if (!edges[e].frontier) continue;
            edges[e].boundary = static_cast<int>(b);
            edges[e].slot = slot++;
        }
        degrees.push_back(slot);
    }
}

Graph import_geogebra(const std::filesystem::path& filename) {
    const auto xml = read_xml(filename);
    pugi::xml_document document;
    const auto parsed = document.load_buffer(xml.data(), xml.size());
    if (!parsed) throw std::runtime_error(std::string("Invalid GeoGebra XML: ") + parsed.description());
    const auto construction = document.child("geogebra").child("construction");
    if (!construction) throw std::runtime_error("GeoGebra XML has no construction");
    Graph graph;
    std::unordered_map<std::string, int> points;
    std::unordered_map<std::string, pugi::xml_node> segments;
    for (auto element : construction.children("element")) {
        const std::string type = required(element, "type");
        const auto label = required(element, "label");
        if (type == "point") {
            const auto coords = element.child("coords");
            const double z = number(coords, "z");
            if (z == 0) throw std::runtime_error("Point at infinity is not supported: " + label);
            const double x = number(coords, "x") / z, y = number(coords, "y") / z;
            if (!std::isfinite(x) || !std::isfinite(y))
                throw std::runtime_error("Nonfinite position for point: " + label);
            if (!points.emplace(label, static_cast<int>(graph.vertices.size())).second)
                throw std::runtime_error("Duplicate point label: " + label);
            graph.vertices.push_back({label, x, y});
        } else if (type == "segment") {
            if (!segments.emplace(label, element).second)
                throw std::runtime_error("Duplicate segment label: " + label);
        }
    }
    for (auto command : construction.children("command")) {
        if (std::string(command.attribute("name").value()) != "Segment") continue;
        const auto input = command.child("input");
        const auto from = required(input, "a0"), to = required(input, "a1");
        const auto label = required(command.child("output"), "a0");
        if (!points.contains(from) || !points.contains(to))
            throw std::runtime_error("Segment endpoints must be explicit 2D points: " + label);
        if (!segments.contains(label)) throw std::runtime_error("Missing segment metadata: " + label);
        const auto color = segments.at(label).child("objColor");
        // Match the original Python RGBA tuple, including alpha == 0.
        const bool frontier = number(color, "r") == 0 && number(color, "g") == 0 &&
                              number(color, "b") == 255 && number(color, "alpha") == 0;
        graph.edges.push_back({points.at(from), points.at(to), frontier});
        segments.erase(label);
    }
    if (!segments.empty())
        throw std::runtime_error("Unsupported segment construction: " + segments.begin()->first);
    graph.finalize();
    return graph;
}

void write_graph_json(std::ostream& out, const Graph& graph) {
    out << "{\"vertices\":" << graph.vertices.size() << ",\"edges\":" << graph.edges.size();
    out << ",\"boundary_order\":[";
    for (std::size_t i = 0; i < graph.boundary_order.size(); ++i) {
        if (i) out << ',';
        out << graph.boundary_order[i];
    }
    out << "],\"degrees\":[";
    for (std::size_t i = 0; i < graph.degrees.size(); ++i) {
        if (i) out << ',';
        out << graph.degrees[i];
    }
    out << "],\"edge_data\":[";
    for (std::size_t i = 0; i < graph.edges.size(); ++i) {
        if (i) out << ',';
        const auto& e = graph.edges[i];
        out << '[' << e.u << ',' << e.v << ',' << e.boundary << ',' << e.slot << ']';
    }
    out << "]}\n";
}
void write_dot(std::ostream& out, const Graph& graph) {
    out << "graph configuration {\n";
    for (std::size_t v = 0; v < graph.vertices.size(); ++v) {
        const auto& p = graph.vertices[v];
        out << "  " << v << " [label=" << std::quoted(p.label)
            << ", pos=\"" << p.x << ',' << p.y << "!\"];\n";
    }
    for (const auto& e : graph.edges) {
        out << "  " << e.u << " -- " << e.v;
        if (e.frontier) out << " [color=blue,label=\"(" << e.boundary << ',' << e.slot << ")\"]";
        out << ";\n";
    }
    out << "}\n";
}
} // namespace kempe
