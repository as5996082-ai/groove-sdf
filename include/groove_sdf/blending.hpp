#pragma once

// Classic implicit blending (union) operators.
//
// Each operator combines two signed distance fields a and b into one.
// They differ in smoothness at the junction and in how much they inflate
// the volume near the seam -- the two properties that decide whether
// fine boundary features such as grooves survive a blend.
//
// All operators here are textbook constructions, credited inline.

#include <algorithm>
#include <cmath>

namespace groove_sdf {

// Hard minimum: exact union of the two solids.
// C0 only -- the seam is a sharp crease. No volume inflation, so
// features away from the seam are preserved exactly.
inline double hard_min(double a, double b) { return std::min(a, b); }

// Polynomial smooth-minimum (Inigo Quilez, "Distance Functions",
// https://iquilezles.org/articles/distfunctions/).
// C1 everywhere. The blend is local: it only deviates from hard_min
// where |a - b| < k, and the surface bulges outward by at most k/4
// (reached where a == b). Larger k means a wider, softer seam.
inline double poly_smin(double a, double b, double k) {
  const double h = std::clamp(0.5 + 0.5 * (b - a) / k, 0.0, 1.0);
  return b * (1.0 - h) + a * h - k * h * (1.0 - h);
}

// Exponential smooth-minimum (LogSumExp form).
// C-infinity, but the influence is global: the result is below
// hard_min everywhere, by up to ln(2)/k where a == b, decaying
// exponentially away from the seam. Small k approaches hard_min
// but makes the exponentials stiff; the implementation below shifts
// by min(a, b) for numerical stability.
inline double exp_smin(double a, double b, double k) {
  const double m = std::min(a, b);
  const double ea = std::exp(-k * (a - m));
  const double eb = std::exp(-k * (b - m));
  return m - std::log(ea + eb) / k;
}

// Power smooth-minimum: (a^-k + b^-k)^(-1/k).
// C-infinity on the positive domain; where a == b the result is
// a * 2^(-1/k), i.e. a relative (multiplicative) inflation instead
// of an absolute one. Only defined for a, b > 0 (outside both
// solids); inside either solid it falls back to hard_min.
inline double power_smin(double a, double b, double k) {
  if (a <= 0.0 || b <= 0.0) return hard_min(a, b);
  const double pa = std::pow(a, -k);
  const double pb = std::pow(b, -k);
  return std::pow(pa + pb, -1.0 / k);
}

}  // namespace groove_sdf
