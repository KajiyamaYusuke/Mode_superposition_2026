#include "ChannelSections.h"
#include "ForceCalculator.h"
#include "ProjectedZContact.h"
#include "RigidOpening.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
constexpr double kc1 = 5, kc2 = 6000, kc3 = 5000, hz = 40;
const double omega2 = std::pow(2 * std::acos(-1.) * hz, 2);

void check(bool value, const char *message) {
    if (!value)
        throw std::runtime_error(message);
}
void near(double value, double expected, double absolute = 1e-12, double relative = 1e-10) {
    if (!std::isfinite(value) || std::abs(value - expected) > absolute + relative * std::abs(expected)) {
        std::cerr << std::setprecision(17) << "value=" << value << " expected=" << expected << '\n';
        throw std::runtime_error("numeric assertion failed");
    }
}
struct Fold {
    Geometry geom;
    State state;
    Fold(std::vector<double> x, std::vector<double> z, double a, double b, double c,
         double referenceOffset = 0) {
        geom.nsurfz = static_cast<int>(z.size());
        geom.nsurfl = geom.nxsup = static_cast<int>(x.size());
        geom.surfp.resize(x.size(), std::vector<int>(z.size()));
        for (std::size_t i = 0; i < x.size(); ++i)
            for (std::size_t j = 0; j < z.size(); ++j) {
                const double y = a * x[i] + b * z[j] + c;
                geom.surfp[i][j] = static_cast<int>(geom.points.size());
                geom.points.push_back({x[i], y + referenceOffset, z[j]});
                state.predictedDisp.push_back({x[i], y, z[j]});
            }
        geom.nPoints = static_cast<int>(geom.points.size());
        state.nPoints = geom.nPoints;
        state.disp = state.predictedDisp;
        state.vel.resize(geom.nPoints);
        geom.sarea.assign(x.size(), std::vector<double>(z.size(), 1));
    }
    void velocity(Point speed) {
        for (auto &v : state.vel)
            v = {speed.x, speed.y, speed.z};
    }
};
ProjectedContactResult evaluate(const Fold &l, const Fold &r, int m = 68, double spring = kc1,
                                double nonlinear = kc2, double damp = kc3, int gauss = 3) {
    ProjectedZContact contact;
    ProjectedContactResult result;
    auto grid = contact.makeGrid(l.geom, l.state, r.geom, r.state, m);
    contact.evaluate(l.geom, l.state, r.geom, r.state, grid, spring, nonlinear, damp, hz, gauss, result,
                     true);
    return result;
}
double pressure(double pen) {
    return kc1 * omega2 * pen * (1 + kc2 * omega2 * pen * pen);
}
void conservation(const ProjectedContactResult &r, const Fold &l, const Fold &f) {
    Point total{}, moment{};
    for (int side = 0; side < 2; ++side) {
        const auto &forces = side ? r.right : r.left;
        const auto &fold = side ? f : l;
        Point sum{};
        for (std::size_t i = 0; i < forces.size(); ++i) {
            auto a = forces[i];
            auto p = fold.state.predictedDisp[i];
            sum.x += a.x;
            sum.y += a.y;
            sum.z += a.z;
            moment.x += (p.uy * a.z - p.uz * a.y) * 1e-3;
            moment.y += (p.uz * a.x - p.ux * a.z) * 1e-3;
            moment.z += (p.ux * a.y - p.uy * a.x) * 1e-3;
        }
        Point expected = side ? r.summary.forceR : r.summary.forceL;
        near(sum.x, expected.x);
        near(sum.y, expected.y);
        near(sum.z, expected.z);
        total.x += sum.x;
        total.y += sum.y;
        total.z += sum.z;
    }
    near(total.x, 0);
    near(total.y, 0);
    near(total.z, 0);
    near(moment.x, r.summary.moment.x);
    near(moment.y, r.summary.moment.y);
    near(moment.z, r.summary.moment.z);
}
template <typename F> void throws(F fn, const char *text) {
    try {
        fn();
    } catch (const std::runtime_error &error) {
        check(std::string(error.what()).find(text) != std::string::npos, "unexpected guard reason");
        return;
    }
    throw std::runtime_error("expected geometric guard");
}
} // namespace

int main() {
    try {
        const std::vector<double> x{-1, 0, 2}, z{0, 0.7, 3};
        Fold l(x, z, 0, 0, 0), r(x, z, 0, 0, 0.03);
        r.velocity({0, -100, 0});
        near(evaluate(l, r).summary.forceR.y, 0); // T01 open despite closing velocity
        Fold touching(x, z, 0, 0, 0);
        touching.velocity({0, -100, 0});
        near(evaluate(l, touching).summary.forceR.y, 0);
        Fold closed(x, z, 0, 0, -0.1, 0.2);
        auto c = evaluate(l, closed); // T02
        near(c.summary.projectedArea, 6);
        near(c.summary.area, 6);
        near(c.summary.maxPenetration, 1e-4);
        near(c.summary.forceR.y, pressure(1e-4) * 6e-6);
        conservation(c, l, closed);
        for (int m : {1, 2})
            check(evaluate(l, closed, m).summary.forceR.y > 0, "coarse AP grid missed a fully closed plane");

        // T03 and T07: three-dimensional normal and damping work.
        Fold sl(x, z, 0.2, 0.5, 0), sr(x, z, 0.2, 0.5, -0.1, 0.2);
        const double ny = 1 / std::sqrt(1 + 0.2 * 0.2 + 0.5 * 0.5);
        sr.velocity({100, -80, 30});
        auto s = evaluate(sl, sr);
        const double damp = kc3 * (0.2 * 100 + 80 + 0.5 * 30) * ny * 1e-3;
        const double force = (pressure(1e-4 * ny) + damp) * 6e-6 / ny;
        near(s.summary.area, 6 / ny);
        near(s.summary.forceR.x, -0.2 * ny * force);
        near(s.summary.forceR.y, ny * force);
        near(s.summary.forceR.z, -0.5 * ny * force);
        check(s.summary.dampingWorkRate < 0, "damping must dissipate work");
        conservation(s, sl, sr);
        sr.velocity({100, 20, 0});
        near(evaluate(sl, sr, 68, 0, 0, kc3).summary.forceR.y, 0);
        sr.velocity({0, 100, 0});
        near(evaluate(sl, sr, 68, 0, 0, kc3).summary.forceR.y, 0);
        // T04: material-grid mismatch and partial penetration.
        Fold ml(x, z, 0, 0.5, 0), mr({-1, 0, 0.4, 2}, {-0.1, 0.2, 1.7, 2.9}, 0, 0.5, 0.03);
        near(evaluate(ml, mr).summary.forceR.y, 0);
        Fold mp({-1, 0, 0.4, 2}, {-0.1, 0.2, 1.7, 2.9}, 0, 0.5, -0.03, 0.1);
        auto partial = evaluate(ml, mp);
        near(partial.summary.projectedArea, 2 * 2.9);
        conservation(partial, ml, mp); // T08
        // T05: triangular negative gap, cubic pressure and linear nodal weight.
        Fold triangle(x, z, 0.1, 0, -0.1, 0.2);
        auto tr = evaluate(l, triangle);
        const double n2 = 1 / std::sqrt(1.01), yn = (1 + n2) / std::hypot(0.1 * n2, 1 + n2);
        const double pMax = 1e-4 * yn, coeff = kc1 * omega2, cubic = kc2 * omega2;
        near(tr.summary.projectedArea, 3);
        near(tr.summary.maxPenetration, pMax);
        near(tr.summary.forceR.y, 3e-6 * coeff * (pMax / 2 + cubic * pMax * pMax * pMax / 4));
        double rowForce = 0;
        for (int j = 0; j < triangle.geom.nsurfz; ++j)
            rowForce += tr.right[triangle.geom.nsurfz + j].y;
        near(rowForce, 3e-6 * coeff * (pMax * 5 / 12 + cubic * pMax * pMax * pMax * 9 / 40));
        conservation(tr, l, triangle);
        // T06: AP midpoint convergence against a partial-contact analytic integral.
        Fold ap(x, z, 0, 0.1, -0.132, 0.3);
        std::cout << "M,projected_mm2,area_mm2,force_y_N,pen_m,ny,ms\n";
        const double apNy = (1 + n2) / std::hypot(0.1 * n2, 1 + n2);
        const double apPen = .132 * apNy * 1e-3;
        const double exact = 2 * 1.32e-6 * coeff * (apPen / 2 + cubic * apPen * apPen * apPen / 4);
        for (int m : {34, 68, 136, 272}) {
            auto ares = evaluate(l, ap, m);
            auto q = ares.summary;
            std::cout << m << ',' << q.projectedArea << ',' << q.area << ',' << q.forceR.y << ','
                      << q.maxPenetration << ',' << q.minNy << ',' << q.totalMs << '\n';
            conservation(ares, l, ap);
            if (m == 272)
                near(q.forceR.y, exact, 1e-12, 0.002);
        }
        // T06: translate the AP contact boundary and compare with the analytic
        // continuous-area integral at every offset.
        std::cout << "boundary_mm,M,area_mm2,force_y_N,exact_area_mm2,exact_force_y_N\n";
        for (int offset = 0; offset <= 40; ++offset) {
            const double boundary = 1.2 + .006 * offset;
            Fold shifted(x, z, 0, 0.1, -0.1 * boundary, 0.3);
            const double p = .1 * boundary * apNy * 1e-3;
            const double exactForce = 2 * boundary * 1e-6 * coeff * (p / 2 + cubic * p * p * p / 4);
            for (int m : {34, 68, 136, 272}) {
                auto q = evaluate(l, shifted, m).summary;
                std::cout << boundary << ',' << m << ',' << q.projectedArea << ',' << q.forceR.y << ','
                          << 2 * boundary << ',' << exactForce << '\n';
                if (m == 272)
                    near(q.forceR.y, exactForce, 1e-12, .002);
            }
        }
        // A folded x projection: the inner envelope chooses the first segment;
        // a second, outer segment must contribute no duplicate contact.
        Fold overlap({-1, 0, 2, 1}, z, 0, 0, 0);
        for (int j = 0; j < 3; ++j) {
            overlap.geom.points[9 + j].y = -.3;
            overlap.state.predictedDisp[9 + j].uy = -.3;
        }
        overlap.state.disp = overlap.state.predictedDisp;
        auto envelope = evaluate(overlap, closed);
        near(envelope.summary.projectedArea, 6);
        near(envelope.summary.forceR.y, c.summary.forceR.y);
        // T09: adoption, cancellation, diagnostic isolation, and z modal force.
        Fold dl(x, z, 0, 2.0, 0), dr(x, z, 0, 2.0, -0.1, 0.2);
        ModeData modeL, modeR;
        modeL.nModes = modeR.nModes = 1;
        modeL.modes.resize(1, std::vector<Displacement>(dl.geom.nPoints, {0, 0, 1}));
        modeR.modes = modeL.modes;
        dl.state.nSteps = dr.state.nSteps = 2;
        SimulationParams params;
        check(params.contactAPSections == 136 && params.contactDiagnosticInterval == 1,
              "unexpected contact diagnostic defaults");
        params.contactMethod = "projected_z_3d";
        params.kc1 = kc1;
        params.kc2 = kc2;
        params.kc3 = kc3;
        params.contactReferenceFrequencyHz = hz;
        ForceCalculator fc(dl.geom, dr.geom, modeL, modeR, dl.state, dr.state, params);
        fc.initialize();
        for (auto *field : {&fc.fxL, &fc.fyL, &fc.fzL, &fc.fxR, &fc.fyR, &fc.fzR})
            for (auto &row : *field)
                std::fill(row.begin(), row.end(), 0.001);
        fc.resetPreviousContactForce();
        fc.applyContactLoads(0, 1);
        check(fc.contactFlag, "missing contact");
        auto saved = fc.fzR;
        auto previous = fc.prevFdisZR;
        auto gridBefore = fc.contactGrid();
        auto residual = fc.contact_force_residual;
        double expectedMax = 0.0, expectedNormSquared = 0.0, maxXY = 0.0;
        for (auto *field : {&fc.fdisXL, &fc.fdisYL, &fc.fdisXR, &fc.fdisYR})
            for (const auto &row : *field)
                for (double value : row)
                    maxXY = std::max(maxXY, std::abs(value));
        for (auto *field : {&fc.fdisXL, &fc.fdisYL, &fc.fdisZL, &fc.fdisXR, &fc.fdisYR, &fc.fdisZR})
            for (const auto &row : *field)
                for (double value : row) {
                    expectedMax = std::max(expectedMax, std::abs(value));
                    expectedNormSquared += value * value;
                }
        check(expectedMax > maxXY, "z component should dominate this residual test");
        near(fc.max_force_diff, expectedMax);
        near(residual, expectedMax / std::sqrt(expectedNormSquared));

        fc.projectLoadsToModes();
        double sumZ = 0;
        for (const auto &row : saved)
            for (double value : row)
                sumZ += value;
        near(fc.fiR[0], sumZ);
        check(std::abs(fc.contactSummary().forceR.z) > 0, "missing z reaction");
        fc.validateContactPrediction(0, 2);
        check(fc.fzR == saved && fc.prevFdisZR == previous && fc.contact_force_residual == residual,
              "validation modified adopted state");
        check(!fc.contactGrid(true).valid, "validation created a diagnostic grid");
        fc.applyContactLoads(0, 2, true);
        check(fc.fzR == saved && fc.prevFdisZR == previous && fc.contact_force_residual == residual,
              "diagnostic modified state");
        check(fc.contactGrid().low == gridBefore.low && fc.contactGrid().dz == gridBefore.dz,
              "diagnostic changed grid");
        check(fc.contactGrid(true).low == gridBefore.low && fc.contactGrid(true).dz == gridBefore.dz,
              "observed grid differs from the fixed iteration grid");

        fc.applyContactLoads(0, 2);
        check(fc.fzR == saved, "repeated load accumulated");
        near(fc.contact_force_residual, 0);
        for (auto &v : dr.state.predictedDisp)
            v.uy += 0.2;
        fc.applyContactLoads(0, 3);
        check(!fc.contactFlag, "contact did not disappear");
        near(fc.contact_force_residual, fc.max_force_diff / 1e-9, 1e-8);
        for (auto *field : {&fc.fxL, &fc.fyL, &fc.fzL, &fc.fxR, &fc.fyR, &fc.fzR})
            for (const auto &row : *field)
                for (double value : row)
                    near(value, 0.001);
        fc.resetPreviousContactForce();
        check(!fc.contactGrid().valid, "reset retained grid");
        // With ncont=0 there is no adopted grid. Observation must report
        // the locally created grid and leave the adopted state untouched.
        for (auto &v : dr.state.predictedDisp)
            v.uy -= 0.2;
        auto beforeObservation = fc.fzR;
        fc.validateContactPrediction(1, 1);
        check(!fc.contactGrid().valid && !fc.contactGrid(true).valid, "validation adopted a grid");
        fc.applyContactLoads(1, 1, true);
        auto observedGrid = fc.contactGrid(true);
        check(!fc.contactGrid().valid && observedGrid.valid && observedGrid.sections == 136,
              "ncont=0 observation lost the diagnostic grid");
        near(observedGrid.high - observedGrid.low, observedGrid.sections * observedGrid.dz);
        check(fc.contactSummary(true).maxPenetration > 0 && fc.contactSummary().points == 0,
              "ncont=0 observation adopted a contact load");
        check(fc.fzR == beforeObservation && fc.contact_force_residual == 0 && !fc.contactFlag,
              "ncont=0 observation modified solver state");
        for (auto &row : fc.prevFdisZR)
            for (double value : row)
                near(value, 0.0);

        // The legacy detailed observation also preserves the active force
        // buffers and candidate cache.
        SimulationParams legacyParams = params;
        legacyParams.contactMethod = "legacy_same_j";
        ForceCalculator legacy(dl.geom, dr.geom, modeL, modeR, dl.state, dr.state, legacyParams);
        legacy.initialize();
        legacy.resetPreviousContactForce();
        legacy.applyContactLoads(0, 1);
        auto legacyX = legacy.fdisXR;
        auto legacyY = legacy.fdisYR;
        auto legacyPrev = legacy.prevFdisYR;
        auto legacyFy = legacy.fyR;
        auto legacyCache = legacy.contactPairCache;
        const auto legacyResidual = legacy.contact_force_residual;
        const bool legacyFlag = legacy.contactFlag;
        for (auto &v : dr.state.predictedDisp)
            v.uy += 0.2;
        legacy.applyContactLoads(0, 2, true);
        check(legacy.fdisXR == legacyX && legacy.fdisYR == legacyY && legacy.prevFdisYR == legacyPrev &&
                  legacy.fyR == legacyFy && legacy.contactPairCache == legacyCache &&
                  legacy.contact_force_residual == legacyResidual && legacy.contactFlag == legacyFlag,
              "legacy observation modified solver state");

        // T10: no crossing of missing grid entries, reversed AP, degenerate normal,
        // reversed x projection, and expanding beyond a fixed z grid.
        Fold missing(x, {0, 1, 2, 3}, 0, 0, -0.1, 0.2);
        missing.geom.surfp[1][1] = -1;
        auto mr0 = evaluate(l, missing);
        check(mr0.summary.projectedArea < 6, "missing vertex bridged");
        Fold empty(x, z, 0, 0, -.1);
        for (auto &row : empty.geom.surfp)
            std::fill(row.begin(), row.end(), -1);
        throws([&] { evaluate(l, empty); }, "no valid candidate vertices");
        Fold bad(x, z, 0, 0, -0.1);
        bad.state.predictedDisp[4].uz = -1;
        throws([&] { evaluate(l, bad); }, "AP z reversal");
        Fold nonfinite(x, z, 0, 0, -.1);
        nonfinite.state.predictedDisp[4].uy = std::numeric_limits<double>::quiet_NaN();
        throws([&] { evaluate(l, nonfinite); }, "nonfinite vertex");
        Fold vertical(x, z, 2000, 0, 0), verticalR(x, z, 2000, 0, -0.1, 0.2);
        throws([&] { evaluate(vertical, verticalR); }, "normal y below guard");
        ProjectedZContact guardKernel;
        auto verticalGrid =
            guardKernel.makeGrid(vertical.geom, vertical.state, verticalR.geom, verticalR.state, 136);
        throws(
            [&] {
                guardKernel.validate(vertical.geom, vertical.state, verticalR.geom, verticalR.state,
                                     verticalGrid, kc1, kc2, kc3, hz, 3);
            },
            "normal y below guard");

        Fold reversed(x, z, 0, 0, -0.1);
        for (int j = 0; j < 3; ++j)
            std::swap(reversed.state.predictedDisp[3 + j].ux, reversed.state.predictedDisp[6 + j].ux);
        throws([&] { evaluate(l, reversed); }, "orientation mismatch");
        auto grid = ProjectedZContact::makeGrid(l.geom, l.state, closed.geom, closed.state, 68);
        for (auto *f : {&l, &closed})
            for (auto &p : f->state.predictedDisp)
                p.uz += 1;
        ProjectedZContact kernel;
        ProjectedContactResult temp;
        throws(
            [&] {
                kernel.evaluate(l.geom, l.state, closed.geom, closed.state, grid, kc1, kc2, kc3, hz, 3, temp);
            },
            "outside fixed grid");
        throws(
            [&] { kernel.validate(l.geom, l.state, closed.geom, closed.state, grid, kc1, kc2, kc3, hz, 3); },
            "outside fixed grid");
        // T11: one-time rigid coordinate and modal-vector rotation.
        const double angle = 5 * std::acos(-1.0) / 180.0;
        for (bool anteriorAtZMin : {true, false}) {
            Fold left(x, {0, 7.5, 15}, 0, 0, 0), right(x, {0, 7.5, 15}, 0, 0, 0);
            right.geom.connect = {{3, 4, 6}, {4, 6, 7}};
            ModeData modes;
            modes.nModes = 2;
            modes.nPoints = right.geom.nPoints;
            modes.modes = {std::vector<Displacement>(modes.nPoints, {1, 2, 3}),
                           std::vector<Displacement>(modes.nPoints, {4, -2, 1})};
            modes.frequencies = {100, 200};
            modes.dampingRatios = {.06, .06};
            std::ostringstream candidates;
            const auto axis = findOpeningAxis(left.geom, right.geom, anteriorAtZMin, candidates);
            near(axis.y, 0);
            near(axis.z, anteriorAtZMin ? 0 : 15);
            auto before = right.geom.points;
            auto beforeModes = modes.modes;
            rotateFold(right.geom, modes, axis, 0);
            for (std::size_t n = 0; n < before.size(); ++n) {
                check(before[n].x == right.geom.points[n].x && before[n].y == right.geom.points[n].y &&
                          before[n].z == right.geom.points[n].z,
                      "zero rotation changed coordinates");
            }
            const auto invariants = rotateFold(right.geom, modes, axis, anteriorAtZMin ? -5 : 5);
            near(invariants.maxDistanceErrorMm, 0, 1e-10);
            near(invariants.maxAreaErrorMm2, 0, 1e-10);
            near(invariants.maxModeNormRelativeError, 0, 1e-12);
            const int front = anteriorAtZMin ? 0 : 2, back = anteriorAtZMin ? 2 : 0;
            near(right.geom.points[front].y, 0);
            near(right.geom.points[front].z, axis.z);
            near(right.geom.points[back].y, 15 * std::sin(angle), 1e-10);
            for (int n = 0; n < right.geom.nPoints; ++n) {
                near(right.geom.points[n].x, before[n].x);
                auto a = modes.modes[0][n], b = modes.modes[1][n];
                const auto &u = beforeModes[0][n];
                const auto &v = beforeModes[1][n];
                near(a.ux * b.ux + a.uy * b.uy + a.uz * b.uz, u.ux * v.ux + u.uy * v.uy + u.uz * v.uz);
                const auto &p = right.geom.points[n];
                right.state.predictedDisp[n] = {p.x, p.y, p.z};
            }
            check(modes.frequencies == std::vector<double>{100, 200}, "frequency changed");
            check(modes.dampingRatios == std::vector<double>{.06, .06}, "damping changed");
            right.state.disp = right.state.predictedDisp;
            near(evaluate(left, right).summary.forceR.y, 0);
            ChannelSections opened;
            opened.resize(left.geom, right.geom, 50);
            ChannelSectionBuilder{}.build(left.geom, left.state, right.geom, right.state, opened);
            near(opened.area[25], .5 * 15 * 15 * std::sin(angle) * std::cos(angle), 1e-10);
            near(opened.commonSpan[25], 15 * std::cos(angle), 1e-10);
            ModeData noModes;
            rotateFold(left.geom, noModes, axis, anteriorAtZMin ? 5 : -5);
            near(left.geom.points[back].y, -15 * std::sin(angle), 1e-10);
        }
        // T12: existing flow section integration is independent of contact.
        Fold fl(x, z, 0, 0, 0), fr(x, z, 0, 0.2, 0);
        ChannelSections sections;
        sections.resize(fl.geom, fr.geom, 50);
        ChannelSectionBuilder{}.build(fl.geom, fl.state, fr.geom, fr.state, sections);
        near(sections.area[25], 3 * .6 / 2);
        near(sections.gapCubed[25], 3 * std::pow(.6, 3) / 4);
        fr = Fold(x, z, 0, 0.2, -.2);
        sections.resize(fl.geom, fr.geom, 50);
        ChannelSectionBuilder{}.build(fl.geom, fl.state, fr.geom, fr.state, sections);
        near(sections.area[25], 2 * .4 / 2);
        std::cout << "PASS T01–T12\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
