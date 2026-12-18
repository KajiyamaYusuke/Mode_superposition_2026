#include "RigidOpening.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace {
double length(Point p) {
    return std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
}

double triangleArea(Point p, Point q, Point r) {
    Point a = q - p, b = r - p;
    return 0.5 * length({a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x});
}
} // namespace

OpeningAxis findOpeningAxis(const Geometry &left, const Geometry &right, bool anteriorAtZMin,
                            std::ostream &candidates, std::optional<OpeningAxis> explicitAxis) {
    const int jl = anteriorAtZMin ? 0 : left.nsurfz - 1;
    const int jr = anteriorAtZMin ? 0 : right.nsurfz - 1;
    constexpr double coordinateTolerance = 1e-6; // mm
    double minimumGap = std::numeric_limits<double>::infinity();
    std::vector<std::pair<double, OpeningAxis>> possible;
    candidates << "i,jL,jR,nodeL,nodeR,xL_mm,yL_mm,zL_mm,xR_mm,yR_mm,zR_mm,gap_mm\n";
    for (int i = 1; i < std::min(left.nxsup, right.nxsup); ++i) {
        const int l = left.surfp[i][jl], r = right.surfp[i][jr];
        if (l < 0 || r < 0)
            continue;
        const auto &p = left.points.at(l);
        const auto &q = right.points.at(r);
        double gap = q.y - p.y;
        candidates << i << ',' << jl << ',' << jr << ',' << l << ',' << r << ',' << p.x << ',' << p.y << ','
                   << p.z << ',' << q.x << ',' << q.y << ',' << q.z << ',' << gap << '\n';
        if (std::abs(q.x - p.x) > coordinateTolerance || std::abs(q.z - p.z) > coordinateTolerance)
            continue;
        minimumGap = std::min(minimumGap, gap);
        possible.push_back({gap, {(p.y + q.y) * 0.5, (p.z + q.z) * 0.5}});
    }
    if (explicitAxis)
        return *explicitAxis;
    if (possible.empty() || !std::isfinite(minimumGap))
        throw std::runtime_error(
            "Cannot locate paired anterior surface points; specify both opening pivot coordinates");
    OpeningAxis axis{};
    bool found = false;
    for (const auto &candidate : possible) {
        if (candidate.first > minimumGap + coordinateTolerance)
            continue;
        if (found && (std::abs(axis.y - candidate.second.y) > coordinateTolerance ||
                      std::abs(axis.z - candidate.second.z) > coordinateTolerance))
            throw std::runtime_error(
                "Ambiguous anterior opening axis; specify both opening pivot coordinates");
        axis = candidate.second;
        found = true;
    }
    return axis;
}

OpeningInvariants rotateFold(Geometry &geometry, ModeData &modes, OpeningAxis axis, double signedDegrees) {
    OpeningInvariants diagnostics;
    if (signedDegrees == 0.0)
        return diagnostics;
    const double angle = signedDegrees * std::acos(-1.0) / 180.0;
    const double c = std::cos(angle), s = std::sin(angle);
    const auto original = geometry.points;
    for (auto &p : geometry.points) {
        const double y = p.y - axis.y, z = p.z - axis.z;
        p.y = axis.y + c * y - s * z;
        p.z = axis.z + s * y + c * z;
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            throw std::runtime_error("Nonfinite rotated volume coordinate");
    }

    // Check distances and triangle areas on all input mesh cells. The surface
    // weight cache is unchanged by a rigid rotation.
    for (const auto &cell : geometry.connect) {
        for (std::size_t i = 0; i < cell.size(); ++i) {
            const int a = cell[i];
            for (std::size_t j = i + 1; j < cell.size(); ++j) {
                const int b = cell[j];
                const double before = length(original.at(a) - original.at(b));
                const double after = length(geometry.points.at(a) - geometry.points.at(b));
                diagnostics.maxDistanceErrorMm =
                    std::max(diagnostics.maxDistanceErrorMm, std::abs(after - before));
                for (std::size_t k = j + 1; k < cell.size(); ++k) {
                    const int d = cell[k];
                    const double areaBefore = triangleArea(original.at(a), original.at(b), original.at(d));
                    const double areaAfter =
                        triangleArea(geometry.points.at(a), geometry.points.at(b), geometry.points.at(d));
                    diagnostics.maxAreaErrorMm2 =
                        std::max(diagnostics.maxAreaErrorMm2, std::abs(areaAfter - areaBefore));
                }
            }
        }
    }
    for (auto &mode : modes.modes) {
        double before = 0, after = 0;
        for (auto &u : mode) {
            before += u.ux * u.ux + u.uy * u.uy + u.uz * u.uz;
            const double y = u.uy, z = u.uz;
            u.uy = c * y - s * z;
            u.uz = s * y + c * z;
            after += u.ux * u.ux + u.uy * u.uy + u.uz * u.uz;
        }
        if (!std::isfinite(before) || !std::isfinite(after))
            throw std::runtime_error("Nonfinite rotated mode norm");
        diagnostics.maxModeNormRelativeError = std::max(diagnostics.maxModeNormRelativeError,
                                                        std::abs(after - before) / std::max(before, 1e-300));
    }
    if (diagnostics.maxDistanceErrorMm > 1e-10 || diagnostics.maxAreaErrorMm2 > 1e-10 ||
        diagnostics.maxModeNormRelativeError > 1e-12)
        throw std::runtime_error("Rigid opening invariants failed");

    geometry.zmax = -std::numeric_limits<double>::infinity();
    for (const auto &row : geometry.surfp) {
        for (int id : row) {
            if (id >= 0)
                geometry.zmax = std::max(geometry.zmax, geometry.points.at(id).z);
        }
    }
    return diagnostics;
}
