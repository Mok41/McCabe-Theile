#ifndef MCCABE_THIELE_H
#define MCCABE_THIELE_H

#include <vector>
#include <utility>
#include <cmath>
#include <stdexcept>

namespace mct {

// --- Data ---

struct Parameters {
    double alpha;
    double xD;
    double xB;
    double zF;
    double q;
    double R;
};

struct Result {
    int num_stages;
    int feed_stage;
    double R_min;
    std::vector<std::pair<double, double>> stages;
};

// --- VLE ---

inline double vle(double x, double alpha) {
    return alpha * x / (1.0 + (alpha - 1.0) * x);
}

inline double vle_inv(double y, double alpha) {
    return y / (alpha - (alpha - 1.0) * y);
}

// --- Operating lines ---

inline double rectifying(double x, double R, double xD) {
    return (R / (R + 1.0)) * x + xD / (R + 1.0);
}

inline double stripping(double x, double xB, double x_int, double y_int) {
    double slope = (y_int - xB) / (x_int - xB);
    return slope * (x - xB) + xB;
}

// --- Intersection ---

inline std::pair<double, double> find_intersection(const Parameters& p) {
    double x_int, y_int;
    if (std::abs(p.q - 1.0) < 1e-9) {
        x_int = p.zF;
        y_int = rectifying(x_int, p.R, p.xD);
    } else {
        double m_r = p.R / (p.R + 1.0);
        double b_r = p.xD / (p.R + 1.0);
        double m_q = p.q / (p.q - 1.0);
        double b_q = -p.zF / (p.q - 1.0);
        x_int = (b_q - b_r) / (m_r - m_q);
        y_int = m_r * x_int + b_r;
    }
    return {x_int, y_int};
}

// --- Minimum reflux ---

inline double calc_R_min(const Parameters& p) {
    double x_eq, y_eq;
    if (std::abs(p.q - 1.0) < 1e-9) {
        x_eq = p.zF;
        y_eq = vle(x_eq, p.alpha);
    } else {
        double lo = p.xB, hi = p.xD;
        for (int i = 0; i < 100; i++) {
            double mid = (lo + hi) / 2.0;
            double y_q = (p.q / (p.q - 1.0)) * mid - p.zF / (p.q - 1.0);
            double y_v = vle(mid, p.alpha);
            double diff = y_q - y_v;
            if (p.q > 1.0) {
                if (diff < 0) lo = mid; else hi = mid;
            } else {
                if (diff > 0) lo = mid; else hi = mid;
            }
        }
        x_eq = (lo + hi) / 2.0;
        y_eq = vle(x_eq, p.alpha);
    }
    return (p.xD - y_eq) / (y_eq - x_eq);
}

// --- Solver ---

inline Result solve(const Parameters& p) {
    if (p.alpha <= 1.0) throw std::invalid_argument("alpha must be > 1");
    if (p.xD <= p.xB) throw std::invalid_argument("xD must be > xB");
    if (p.R <= 0.0)   throw std::invalid_argument("R must be > 0");

    Result result;
    result.R_min = calc_R_min(p);

    if (p.R <= result.R_min)
        throw std::invalid_argument("R must be > R_min (" + std::to_string(result.R_min) + ")");

    auto [x_int, y_int] = find_intersection(p);

    double x = p.xD;
    double y = p.xD;
    result.stages.push_back({x, y});
    result.feed_stage = -1;

    for (int i = 0; i < 200; i++) {
        x = vle_inv(y, p.alpha);

        if (x <= p.xB) {
            result.stages.push_back({p.xB, y});
            break;
        }

        bool use_stripping = (x < x_int);
        if (use_stripping) {
            y = stripping(x, p.xB, x_int, y_int);
            if (result.feed_stage < 0)
                result.feed_stage = (int)result.stages.size();
        } else {
            y = rectifying(x, p.R, p.xD);
        }

        result.stages.push_back({x, y});
    }

    result.num_stages = (int)result.stages.size() - 1;
    if (result.feed_stage < 0) result.feed_stage = result.num_stages;

    return result;
}

} // namespace mct

#endif
