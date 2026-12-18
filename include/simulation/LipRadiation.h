#pragma once

#include <cmath>

// Compact monopole in free space. The input is the updated lip volume flow
// in m^3/s. Only the observer's previous sample is stored.
class LipRadiation {
public:
    struct Sample {
        double flowDerivative;
        double pressure;
    };

    LipRadiation(double rho, double distanceM, double dt, double initialFlow)
        : dt(dt), scale(rho / (4.0 * std::acos(-1.0) * distanceM)), previousFlow(initialFlow) {}

    Sample update(double lipFlow) {
        const double derivative = (lipFlow - previousFlow) / dt;
        previousFlow = lipFlow;
        return {derivative, scale * derivative};
    }

private:
    double dt;
    double scale;
    double previousFlow;
};
