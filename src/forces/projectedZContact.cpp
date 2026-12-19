#include "ProjectedZContact.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {
constexpr double epsilon = 1e-12; // mm, geometric roundoff guard
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}
Point scale(Point a, double s) {
    return {a.x * s, a.y * s, a.z * s};
}
Point add(Point a, Point b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}
Point lerp(Point a, Point b, double s) {
    return add(a, scale(b - a, s));
}
double dot(Point a, Point b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
Point cross(Point a, Point b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
double norm(Point a) {
    return std::sqrt(dot(a, a));
}
bool finite(Point a) {
    return std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z);
}
Point point(const Displacement &d) {
    return {d.ux, d.uy, d.uz};
}
[[noreturn]] void fail(const char *reason, const char *side, int i, int j, Point p) {
    std::ostringstream message;
    message << "projected_z_3d: " << reason << " side=" << side << " i=" << i << " j=" << j
            << " x/y/z_mm=" << p.x << '/' << p.y << '/' << p.z;
    throw std::runtime_error(message.str());
}

std::pair<double, double> range(const Geometry &g, const std::vector<Displacement> &data, const char *side) {
    double low = std::numeric_limits<double>::infinity(), high = -low;
    if (g.nxsup < 3 || g.nsurfz < 2 || static_cast<int>(g.surfp.size()) < g.nxsup)
        throw std::runtime_error("projected_z_3d: invalid candidate surface dimensions");
    for (int i = 1; i < g.nxsup; ++i) {
        if (static_cast<int>(g.surfp[i].size()) < g.nsurfz)
            throw std::runtime_error("projected_z_3d: missing surface grid entries");
        double last = -std::numeric_limits<double>::infinity();
        for (int j = 0; j < g.nsurfz; ++j) {
            const int id = g.surfp[i][j];
            if (id == -1)
                continue;
            if (id < 0 || id >= static_cast<int>(data.size()))
                fail("invalid node ID", side, i, j, {});
            const Point p = point(data[id]);
            if (!finite(p))
                fail("nonfinite vertex", side, i, j, p);
            if (p.z - last <= epsilon)
                fail("AP z reversal or degenerate edge", side, i, j, p);
            last = p.z;
            low = std::min(low, p.z);
            high = std::max(high, p.z);
        }
    }
    if (!std::isfinite(low) || !std::isfinite(high))
        fail("no valid candidate vertices", side, -1, -1, {});
    return {low, high};
}
std::pair<double, double> commonRange(const Geometry &l, const std::vector<Displacement> &a,
                                      const Geometry &r, const std::vector<Displacement> &b) {
    const auto lr = range(l, a, "L"), rr = range(r, b, "R");
    return {std::max(lr.first, rr.first), std::min(lr.second, rr.second)};
}
bool hasRange(const std::pair<double, double> &r) {
    return std::isfinite(r.first) && std::isfinite(r.second) && r.second - r.first > epsilon;
}
} // namespace

ContactZGrid ProjectedZContact::makeGrid(const Geometry &l, const State &a, const Geometry &r, const State &b,
                                         int sections) {
    if (sections <= 0)
        throw std::runtime_error("projected_z_3d: nonpositive AP section count");
    const auto committed = commonRange(l, a.disp, r, b.disp);
    const auto predicted = commonRange(l, a.predictedDisp, r, b.predictedDisp);
    ContactZGrid grid{};
    grid.sections = sections;
    if (!hasRange(committed) && !hasRange(predicted))
        return grid;
    auto base = hasRange(committed) ? committed : predicted;
    if (hasRange(predicted)) {
        base.first = std::min(base.first, predicted.first);
        base.second = std::max(base.second, predicted.second);
    }
    grid.commonLow = base.first;
    grid.commonHigh = base.second;
    // With M>=3, each guard is exactly one final midpoint cell wide.
    // With only one or two cells, use a half nominal cell guard so there
    // are still integration points in the base interval.
    const double guard = (base.second - base.first) / (sections >= 3 ? sections - 2 : 2 * sections);
    grid.low = base.first - guard;
    grid.high = base.second + guard;
    grid.dz = (grid.high - grid.low) / sections;
    grid.valid = true;
    return grid;
}

void ProjectedZContact::interpolate(const Geometry &g, const State &state, const ContactZGrid &grid,
                                    Surface &work, const char *side, ContactSummary &stats) {
    work.vertices.assign(static_cast<std::size_t>(g.nxsup) * grid.sections, Vertex{});
    for (int i = 1; i < g.nxsup; ++i) {
        int m = 0;
        for (int j = 0; j + 1 < g.nsurfz && m < grid.sections; ++j) {
            const int a = g.surfp[i][j], b = g.surfp[i][j + 1];
            if (a < 0 || b < 0)
                continue;
            const Point p = point(state.predictedDisp[a]), q = point(state.predictedDisp[b]);
            const Point v = point(state.vel.at(a)), w = point(state.vel.at(b));
            const Point pRef = g.points.at(a), qRef = g.points.at(b);
            if (!finite(v) || !finite(w) || !finite(pRef) || !finite(qRef))
                fail("nonfinite velocity/reference", side, i, j, p);
            if (qRef.z - pRef.z <= epsilon)
                fail("reference AP reversal or degeneracy", side, i, j, pRef);
            while (m < grid.sections) {
                double z = grid.low + (m + 0.5) * grid.dz;
                if (z > q.z)
                    break;
                if (z >= p.z) {
                    double tau = (z - p.z) / (q.z - p.z);
                    if (tau < 0 || tau > 1)
                        fail("AP interpolation outside edge", side, i, j, p);
                    auto &vtx = work.vertices[static_cast<std::size_t>(i) * grid.sections + m];
                    vtx = {lerp(p, q, tau),
                           lerp(v, w, tau),
                           scale(q - p, 1 / (q.z - p.z)),
                           lerp(pRef, qRef, tau),
                           scale(qRef - pRef, 1 / (qRef.z - pRef.z)),
                           i,
                           j,
                           tau};
                    vtx.position.z = z;
                }
                ++m;
            }
        }
        for (int slice = 0; slice < grid.sections; ++slice)
            if (work.vertices[static_cast<std::size_t>(i) * grid.sections + slice].i < 0)
                ++stats.missing;
    }
}

void ProjectedZContact::envelope(const Geometry &g, const ContactZGrid &grid, int slice, bool left,
                                 Surface &work, ContactSummary &stats) {
    auto &segments = work.segments;
    auto &pieces = work.pieces;
    segments.clear();
    pieces.clear();
    for (int i = 1; i + 1 < g.nxsup; ++i) {
        const auto &a = work.vertices[static_cast<std::size_t>(i) * grid.sections + slice];
        const auto &b = work.vertices[static_cast<std::size_t>(i + 1) * grid.sections + slice];
        if (a.i < 0 || b.i < 0)
            continue;
        const double low = std::min(a.position.x, b.position.x), high = std::max(a.position.x, b.position.x);
        if (high - low <= epsilon) {
            ++stats.zeroWidth;
            continue;
        }
        segments.push_back({i, &a, &b, low, high});
    }
    std::sort(segments.begin(), segments.end(), [](const Segment &a, const Segment &b) {
        return a.low < b.low || (a.low == b.low && a.row < b.row);
    });
    bool ordered = true;
    for (std::size_t i = 1; i < segments.size(); ++i)
        if (segments[i].low < segments[i - 1].high) {
            ordered = false;
            break;
        }
    if (ordered) {
        for (int i = 0; i < static_cast<int>(segments.size()); ++i)
            pieces.push_back({i, segments[i].low, segments[i].high});
        return;
    }
    // Sweep only segments active on the current x interval. Split at crossings
    // of their linear y functions and select the inner envelope once.
    auto yAt = [](const Segment &s, double x) {
        double t = (x - s.a->position.x) / (s.b->position.x - s.a->position.x);
        return s.a->position.y + t * (s.b->position.y - s.a->position.y);
    };
    auto &bounds = work.boundaries;
    auto &active = work.active;
    auto &cuts = work.cuts;
    bounds.clear();
    active.clear();
    for (const auto &s : segments) {
        bounds.push_back(s.low);
        bounds.push_back(s.high);
    }
    std::sort(bounds.begin(), bounds.end());
    bounds.erase(std::unique(bounds.begin(), bounds.end()), bounds.end());
    std::size_t cursor = 0;
    for (std::size_t k = 1; k < bounds.size(); ++k) {
        double a = bounds[k - 1], b = bounds[k];
        active.erase(
            std::remove_if(active.begin(), active.end(), [&](int i) { return segments[i].high <= a; }),
            active.end());
        while (cursor < segments.size() && segments[cursor].low <= a) {
            if (segments[cursor].high > a)
                active.push_back(static_cast<int>(cursor));
            ++cursor;
        }
        if (active.empty() || b - a <= epsilon)
            continue;
        cuts.clear();
        cuts.push_back(a);
        cuts.push_back(b);
        for (std::size_t u = 0; u < active.size(); ++u)
            for (std::size_t v = u + 1; v < active.size(); ++v) {
                const auto &s = segments[active[u]];
                const auto &t = segments[active[v]];
                double g0 = yAt(s, a) - yAt(t, a), g1 = yAt(s, b) - yAt(t, b);
                if ((g0 < 0 && g1 > 0) || (g0 > 0 && g1 < 0))
                    cuts.push_back(a + (b - a) * g0 / (g0 - g1));
            }
        std::sort(cuts.begin(), cuts.end());
        for (std::size_t c = 1; c < cuts.size(); ++c) {
            if (cuts[c] - cuts[c - 1] <= epsilon)
                continue;
            const double x = (cuts[c] + cuts[c - 1]) * 0.5;
            int selected = active.front();
            double y = yAt(segments[selected], x);
            for (int id : active) {
                const double candidate = yAt(segments[id], x);
                if (left ? candidate > y : candidate < y) {
                    selected = id;
                    y = candidate;
                }
            }
            for (int id : active)
                if (id != selected && std::abs(yAt(segments[id], x) - y) <= epsilon &&
                    std::abs(yAt(segments[id], cuts[c]) - yAt(segments[selected], cuts[c])) <= epsilon)
                    fail("ambiguous coincident inner envelope", left ? "L" : "R", segments[id].row,
                         segments[id].a->j, {x, y, segments[id].a->position.z});
            pieces.push_back({selected, cuts[c - 1], cuts[c]});
        }
    }
}

template <bool Collect>
void ProjectedZContact::integrate(const Segment &l, const Segment &r, double low, double high, double z,
                                  const ContactZGrid &grid, int nzL, int nzR, double kc1, double kc2,
                                  double kc3, double omega2, int gaussPoints, ProjectedContactResult &out,
                                  bool record) {
    auto fraction = [](const Segment &s, double x) {
        return (x - s.a->position.x) / (s.b->position.x - s.a->position.x);
    };
    auto gap = [&](double x) {
        return lerp(r.a->position, r.b->position, fraction(r, x)).y -
               lerp(l.a->position, l.b->position, fraction(l, x)).y;
    };
    const double a = gap(low), b = gap(high);
    if (a >= 0 && b >= 0)
        return;
    if (a >= 0 || b >= 0) {
        const double zero = low + (high - low) * a / (a - b);
        if (a >= 0)
            low = zero;
        else
            high = zero;
    }
    if (high - low <= epsilon)
        return;
    if constexpr (Collect) {
        if (record)
            out.patches.push_back({z, low, high});
    }
    auto &stats = out.summary;
    auto normal = [&](const Segment &s, double u, const char *side) {
        Point tx = s.b->position - s.a->position, tz = lerp(s.a->tz, s.b->tz, u);
        // The matching material edges in the reference shape (after the
        // initial rigid rotation) define the signed xz projection. Keep
        // that orientation for the current cross product and reject a
        // reversed or degenerate projection. Use the reference sign to
        // orient both unit normals in the positive-y (left-to-right)
        // direction, independently of the current signed gap.
        Point ref = cross(s.b->reference - s.a->reference, lerp(s.a->referenceTz, s.b->referenceTz, u));
        Point n = cross(tx, tz);
        const Point p = lerp(s.a->position, s.b->position, u);
        if (!finite(ref) || !finite(n) || std::abs(ref.y) <= epsilon || ref.y * n.y <= 0)
            fail("reference/current xz projection orientation mismatch", side, s.row, s.a->j, p);
        const double len = norm(n);
        if (!(len > epsilon))
            fail("degenerate normal", side, s.row, s.a->j, p);
        n = scale(n, (ref.y > 0 ? 1.0 : -1.0) / len);
        if (!(n.y >= minNormalY))
            fail("normal y below guard", side, s.row, s.a->j, p);
        return n;
    };
    auto normals = [&](double sl, double sr, double x, Point &nl, Point &nr) {
        nl = normal(l, sl, "L");
        nr = normal(r, sr, "R");
        Point sum = add(nl, nr);
        double length = norm(sum);
        if (!(length > epsilon))
            fail("opposing normals", "LR", l.row, l.a->j, {x, 0, z});
        Point n = scale(sum, 1 / length);
        if (!(n.y >= minNormalY))
            fail("common normal below guard", "LR", l.row, l.a->j, {x, 0, z});
        if constexpr (Collect) {
            stats.minNyL = std::min(stats.minNyL, nl.y);
            stats.minNyR = std::min(stats.minNyR, nr.y);
            stats.minNy = std::min(stats.minNy, n.y);
            stats.normalDotMin = std::min(stats.normalDotMin, dot(nl, nr));
            stats.maxAreaFactor = std::max(stats.maxAreaFactor, 1 / n.y);
        }
        return n;
    };
    // Endpoints capture the exact maximum for a linear gap with constant normal.
    for (double x : {low, high})
        if (gap(x) < 0) {
            Point nl, nr;
            Point n = normals(fraction(l, x), fraction(r, x), x, nl, nr);
            if constexpr (Collect)
                stats.maxPenetration = std::max(stats.maxPenetration, -gap(x) * n.y * 1e-3);
        }
    const double offset = gaussPoints == 2 ? 1 / std::sqrt(3.0) : std::sqrt(3.0 / 5.0);
    const std::array<double, 3> xg{(1 - offset) / 2, gaussPoints == 2 ? (1 + offset) / 2 : 0.5,
                                   (1 + offset) / 2};
    const std::array<double, 3> wg{gaussPoints == 2 ? 0.5 : 5.0 / 18, gaussPoints == 2 ? 0.5 : 4.0 / 9,
                                   5.0 / 18};
    auto scatter = [&](const Segment &s, double u, int nz, Point f, std::vector<Point> &dst) {
        auto addVertex = [&](const Vertex &v, double weight) {
            const std::size_t index = static_cast<std::size_t>(v.i) * nz + v.j;
            const double w0 = weight * (1 - v.tau), w1 = weight * v.tau;
            if (w0 < 0 || w1 < 0)
                fail("negative nodal weight", "LR", v.i, v.j, v.position);
            if constexpr (Collect) {
                dst[index] = add(dst[index], scale(f, w0));
                dst[index + 1] = add(dst[index + 1], scale(f, w1));
            }
        };
        addVertex(*s.a, 1 - u);
        addVertex(*s.b, u);
    };
    for (int k = 0; k < gaussPoints; ++k) {
        double x = low + (high - low) * (gaussPoints == 1 ? 0.5 : xg[k]);
        double sl = fraction(l, x), sr = fraction(r, x);
        if (sl < -epsilon || sl > 1 + epsilon || sr < -epsilon || sr > 1 + epsilon)
            fail("x interpolation outside edge", "LR", l.row, l.a->j, {x, 0, z});
        // Only roundoff outside the interval may be clipped.
        sl = std::clamp(sl, 0.0, 1.0);
        sr = std::clamp(sr, 0.0, 1.0);
        Point nl, nr;
        const Point n = normals(sl, sr, x, nl, nr);
        double pen = -gap(x) * n.y * 1e-3;
        if (!(pen > 0))
            continue;
        const Point vl = lerp(l.a->velocity, l.b->velocity, sl), vr = lerp(r.a->velocity, r.b->velocity, sr);
        const Point relative = vr - vl;
        const double velocity = std::max(0.0, -dot(relative, n)) * 1e-3;
        const double spring = kc1 * omega2 * pen * (1 + kc2 * omega2 * pen * pen), damping = kc3 * velocity;
        const double projected = (high - low) * grid.dz * (gaussPoints == 1 ? 1 : wg[k]);
        const double area = projected / n.y;
        const Point force = scale(n, std::max(0.0, spring + damping) * area * 1e-6);
        if (!finite(force) || !std::isfinite(area))
            fail("nonfinite contact load", "LR", l.row, l.a->j, {x, 0, z});
        if constexpr (Collect) {
            stats.projectedArea += projected;
            stats.area += area;
            stats.areaL += projected / nl.y;
            stats.areaR += projected / nr.y;
            stats.maxPenetration = std::max(stats.maxPenetration, pen);
            stats.maxDampingPressure = std::max(stats.maxDampingPressure, damping);
            stats.forceL = add(stats.forceL, scale(force, -1));
            stats.forceR = add(stats.forceR, force);
            stats.moment = add(stats.moment, scale(cross(lerp(r.a->position, r.b->position, sr) -
                                                             lerp(l.a->position, l.b->position, sl),
                                                         force),
                                                   1e-3));
            stats.springWorkRate += dot(relative, n) * spring * area * 1e-9;
            stats.dampingWorkRate += dot(relative, n) * damping * area * 1e-9;
            for (int end = 0; end < 2; ++end)
                if (end == 0 ? z - grid.commonLow <= 0.5 : grid.commonHigh - z <= 0.5) {
                    stats.endArea[end] += area;
                    stats.endForceR[end] = add(stats.endForceR[end], force);
                }
            ++stats.points;
        }
        auto begin = record ? Clock::now() : Clock::time_point{};
        scatter(l, sl, nzL, scale(force, -1), out.left);
        scatter(r, sr, nzR, force, out.right);
        if (record)
            stats.scatterMs += elapsed(begin);
    }
}

void ProjectedZContact::evaluate(const Geometry &l, const State &a, const Geometry &r, const State &b,
                                 const ContactZGrid &grid, double kc1, double kc2, double kc3, double hz,
                                 int gaussPoints, ProjectedContactResult &out, bool record) {
    evaluateImpl<true>(l, a, r, b, grid, kc1, kc2, kc3, hz, gaussPoints, out, record);
}

void ProjectedZContact::validate(const Geometry &l, const State &a, const Geometry &r, const State &b,
                                 const ContactZGrid &grid, double kc1, double kc2, double kc3, double hz,
                                 int gaussPoints) {
    ProjectedContactResult scratch;
    evaluateImpl<false>(l, a, r, b, grid, kc1, kc2, kc3, hz, gaussPoints, scratch, false);
}

template <bool Collect>
void ProjectedZContact::evaluateImpl(const Geometry &l, const State &a, const Geometry &r, const State &b,
                                     const ContactZGrid &grid, double kc1, double kc2, double kc3, double hz,
                                     int gaussPoints, ProjectedContactResult &out, bool record) {
    if (gaussPoints < 1 || gaussPoints > 3)
        throw std::runtime_error("projected_z_3d: Gauss points must be 1, 2 or 3");
    auto start = record ? Clock::now() : Clock::time_point{};
    out.summary = {};
    out.patches.clear();
    if constexpr (Collect) {
        out.left.assign(static_cast<std::size_t>(l.nxsup) * l.nsurfz, Point{});
        out.right.assign(static_cast<std::size_t>(r.nxsup) * r.nsurfz, Point{});
    }
    auto actual = commonRange(l, a.predictedDisp, r, b.predictedDisp);
    if (!hasRange(actual))
        return;
    if (!grid.valid || actual.first < grid.low - epsilon || actual.second > grid.high + epsilon) {
        std::ostringstream message;
        message << "projected_z_3d: common z range [" << actual.first << ',' << actual.second
                << "] outside fixed grid [" << grid.low << ',' << grid.high << ']';
        throw std::runtime_error(message.str());
    }
    const double omega = 2 * std::acos(-1.) * hz;
    interpolate(l, a, grid, leftWorkspace, "L", out.summary);
    interpolate(r, b, grid, rightWorkspace, "R", out.summary);
    if (record)
        out.summary.interpolationMs = elapsed(start);
    for (int m = 0; m < grid.sections; ++m) {
        auto begin = record ? Clock::now() : Clock::time_point{};
        envelope(l, grid, m, true, leftWorkspace, out.summary);
        envelope(r, grid, m, false, rightWorkspace, out.summary);
        if (record)
            out.summary.searchMs += elapsed(begin);
        const double z = grid.low + (m + 0.5) * grid.dz;
        const auto &ls = leftWorkspace.pieces;
        const auto &rs = rightWorkspace.pieces;
        std::size_t i = 0, j = 0;
        while (i < ls.size() && j < rs.size()) {
            const auto &x = ls[i];
            const auto &y = rs[j];
            double lo = std::max(x.low, y.low), hi = std::min(x.high, y.high);
            if (hi - lo > epsilon) {
                ++out.summary.candidates;
                begin = record ? Clock::now() : Clock::time_point{};
                integrate<Collect>(leftWorkspace.segments[x.segment], rightWorkspace.segments[y.segment], lo,
                                   hi, z, grid, l.nsurfz, r.nsurfz, kc1, kc2, kc3, omega * omega, gaussPoints,
                                   out, record);
                if (record)
                    out.summary.integrationMs += elapsed(begin);
            }
            if (x.high <= y.high)
                ++i;
            if (y.high <= x.high)
                ++j;
        }
    }
    if (record) {
        out.summary.integrationMs -= out.summary.scatterMs;
        out.summary.totalMs = elapsed(start);
    }
}
