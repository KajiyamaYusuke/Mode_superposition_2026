#pragma once

#include "Geometry.h"
#include "State.h"
#include <array>
#include <vector>

struct ContactZGrid {
    double low = 0, high = 0, dz = 0;
    double commonLow = 0, commonHigh = 0;
    int sections = 0;
    bool valid = false;
};

struct ContactSummary {
    Point forceL{}, forceR{}, moment{};                       // N, N and total N m about the origin
    double projectedArea = 0, area = 0, areaL = 0, areaR = 0; // mm^2
    double maxPenetration = 0;                                // m
    double minNy = 1, minNyL = 1, minNyR = 1, normalDotMin = 1;
    double maxAreaFactor = 1, maxDampingPressure = 0;
    double springWorkRate = 0, dampingWorkRate = 0; // W
    std::array<double, 2> endArea{};                // within 0.5 mm of each common z end
    std::array<Point, 2> endForceR{};
    long long candidates = 0, points = 0, missing = 0, zeroWidth = 0;
    double interpolationMs = 0, searchMs = 0, integrationMs = 0, scatterMs = 0, totalMs = 0;
};

struct ContactPatch {
    double z, x0, x1;
};

struct ProjectedContactResult {
    // Flattened surface indices i*nsurfz+j, in N.
    std::vector<Point> left, right;
    ContactSummary summary;
    std::vector<ContactPatch> patches;
};

class ProjectedZContact {
  public:
    static constexpr double minNormalY = 1e-3;
    static ContactZGrid makeGrid(const Geometry &left, const State &leftState, const Geometry &right,
                                 const State &rightState, int sections);
    void evaluate(const Geometry &left, const State &leftState, const Geometry &right,
                  const State &rightState, const ContactZGrid &grid, double kc1, double kc2, double kc3,
                  double referenceHz, int gaussPoints, ProjectedContactResult &result,
                  bool recordPatches = false);
    // Run the same numerical guards without calculating diagnostic summaries
    // or distributing forces to nodes.
    void validate(const Geometry &left, const State &leftState, const Geometry &right,
                  const State &rightState, const ContactZGrid &grid, double kc1, double kc2, double kc3,
                  double referenceHz, int gaussPoints);

  private:
    struct Vertex {
        Point position{}, velocity{}, tz{}, reference{}, referenceTz{};
        int i = -1, j = -1;
        double tau = 0;
    };
    struct Segment {
        int row;
        const Vertex *a;
        const Vertex *b;
        double low, high;
    };
    struct Piece {
        int segment;
        double low, high;
    };
    struct Surface {
        std::vector<Vertex> vertices;
        std::vector<Segment> segments;
        std::vector<Piece> pieces;
        std::vector<double> boundaries, cuts;
        std::vector<int> active;
    };
    Surface leftWorkspace, rightWorkspace;
    static void interpolate(const Geometry &geometry, const State &state, const ContactZGrid &grid,
                            Surface &work, const char *side, ContactSummary &summary);
    static void envelope(const Geometry &geometry, const ContactZGrid &grid, int slice, bool left,
                         Surface &work, ContactSummary &summary);
    template <bool Collect>
    static void integrate(const Segment &left, const Segment &right, double low, double high, double z,
                          const ContactZGrid &grid, int nzLeft, int nzRight, double kc1, double kc2,
                          double kc3, double omega2, int gaussPoints, ProjectedContactResult &result,
                          bool recordPatches);
    template <bool Collect>
    void evaluateImpl(const Geometry &left, const State &leftState, const Geometry &right,
                      const State &rightState, const ContactZGrid &grid, double kc1, double kc2, double kc3,
                      double referenceHz, int gaussPoints, ProjectedContactResult &result,
                      bool recordPatches);
};
