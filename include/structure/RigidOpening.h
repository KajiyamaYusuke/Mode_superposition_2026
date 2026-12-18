#pragma once

#include "Geometry.h"
#include "ModeData.h"
#include <iosfwd>
#include <optional>

struct OpeningAxis {
    double y = 0.0;
    double z = 0.0;
};

struct OpeningInvariants {
    double maxDistanceErrorMm = 0.0;
    double maxAreaErrorMm2 = 0.0;
    double maxModeNormRelativeError = 0.0;
};

// Write the paired material end coordinates used by the automatic axis
// selection. Both input surfaces must already have their initial gap applied.
OpeningAxis findOpeningAxis(const Geometry &left, const Geometry &right, bool anteriorAtZMin,
                            std::ostream &candidates, std::optional<OpeningAxis> explicitAxis = std::nullopt);

// Signed right-hand rotation about x, applied once to the full volume and
// all displacement mode vectors. Zero degrees returns without modifying data.
OpeningInvariants rotateFold(Geometry &geometry, ModeData &modes, OpeningAxis axis, double signedDegrees);
