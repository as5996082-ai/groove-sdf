#pragma once

// Periodic radial cross-sections with grooves.
//
// A cross-section is described in polar coordinates by a radius function
// r(theta) that is 2*pi-periodic. Grooves (concave features running along
// the tube axis) are subtracted from a base radius using a smooth
// raised-cosine profile, which is C1 at the groove edges.
//
// This is the standard "star-shaped section" model used for splined,
// fluted, or otherwise non-circular tubes: every ray from the section
// center intersects the boundary exactly once.

#include <array>
#include <cmath>
#include <vector>

namespace groove_sdf {

inline constexpr double kPi = 3.14159265358979323846;

// Wrap an angle difference to [-pi, pi].
inline double wrap_angle(double angle) {
  double a = std::fmod(angle + kPi, 2.0 * kPi);
  if (a < 0.0) a += 2.0 * kPi;
  return a - kPi;
}

// One groove carved into the section boundary.
struct Groove {
  double center = 0.0;     // center angle, radians
  double half_width = 0.2; // angular half width, radians (> 0)
  double depth = 0.1;      // radial depth at the groove center (>= 0)
};

class CrossSection {
 public:
  explicit CrossSection(double base_radius) : base_radius_(base_radius) {}

  void add_groove(const Groove& groove) { grooves_.push_back(groove); }

  double base_radius() const { return base_radius_; }
  const std::vector<Groove>& grooves() const { return grooves_; }

  // Radius of the boundary at angle theta (radians, any real value).
  double radius(double theta) const {
    double r = base_radius_;
    for (const Groove& g : grooves_) {
      const double d = wrap_angle(theta - g.center);
      if (std::abs(d) < g.half_width) {
        // Raised-cosine profile: 1 at the center, 0 with zero slope
        // at the edges, so the boundary stays C1 across the groove rim.
        const double profile = 0.5 * (1.0 + std::cos(kPi * d / g.half_width));
        r -= g.depth * profile;
      }
    }
    return r;
  }

  // Boundary point at angle theta.
  std::array<double, 2> point(double theta) const {
    const double r = radius(theta);
    return {r * std::cos(theta), r * std::sin(theta)};
  }

  // Uniformly sample n boundary points over [0, 2*pi).
  std::vector<std::array<double, 2>> sample(std::size_t n) const {
    std::vector<std::array<double, 2>> pts;
    pts.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
      const double theta = 2.0 * kPi * static_cast<double>(i) /
                           static_cast<double>(n);
      pts.push_back(point(theta));
    }
    return pts;
  }

  // Approximate signed distance from (x, y) to the boundary:
  // negative inside, positive outside.
  //
  // This is the radial approximation rho - r(theta). It is exact for a
  // circle and has the correct sign for any star-shaped section with
  // r(theta) > 0, but its magnitude is the distance measured along the
  // ray through (x, y), not the true Euclidean distance to the closest
  // boundary point. That is usually sufficient for implicit modeling
  // and blending experiments; do not use it where exact distances or
  // unit gradients are required.
  double signed_distance(double x, double y) const {
    const double rho = std::hypot(x, y);
    const double theta = std::atan2(y, x);
    return rho - radius(theta);
  }

 private:
  double base_radius_;
  std::vector<Groove> grooves_;
};

}  // namespace groove_sdf
