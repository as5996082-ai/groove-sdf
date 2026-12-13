#pragma once

// Per-groove fidelity metrics.
//
// When grooved sections are blended (for example at a tube junction),
// a single slice or a global average can hide the loss of individual
// grooves. These metrics therefore evaluate every groove over its full
// angular extent and report the mean, the worst groove, and the pass
// count k/G, instead of collapsing everything into one score. The
// groove set (the denominator G) is fixed by the target section before
// evaluation, so a groove that disappears entirely counts as a failure
// rather than dropping out of the average.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <vector>

#include "groove_sdf/cross_section.hpp"

namespace groove_sdf {

struct MetricThresholds {
  double rms_tol = 0.01;       // max area-weighted RMS error per groove
  double hd95_tol = 0.03;      // max 95th-percentile error per groove
  double coverage_tol = 0.01;  // a sample counts as covered if |err| <= this
  double coverage_min = 0.9;   // min covered fraction per groove
};

struct GrooveMetric {
  double rms = 0.0;       // area-weighted RMS radial error over the groove
  double hd95 = 0.0;      // 95th percentile of |radial error| (sampled)
  double coverage = 0.0;  // fraction of samples within coverage_tol
  bool pass = false;
};

struct MetricsSummary {
  std::vector<GrooveMetric> per_groove;
  double mean_rms = 0.0;
  double worst_rms = 0.0;
  double mean_hd95 = 0.0;
  double worst_hd95 = 0.0;
  double mean_coverage = 0.0;
  std::size_t passed = 0;  // k
  std::size_t total = 0;   // G
};

namespace detail {

// Nearest-rank percentile of an already-sorted vector, p in [0, 1].
inline double percentile_sorted(const std::vector<double>& sorted, double p) {
  if (sorted.empty()) return 0.0;
  const double rank = p * static_cast<double>(sorted.size() - 1);
  const std::size_t idx = static_cast<std::size_t>(std::ceil(rank));
  return sorted[std::min(idx, sorted.size() - 1)];
}

}  // namespace detail

// Evaluate a reconstructed radius function against the target section,
// groove by groove. reconstructed(theta) returns the boundary radius of
// the reconstruction along the ray at angle theta, in the same frame as
// the target section.
inline MetricsSummary evaluate(
    const CrossSection& target,
    const std::function<double(double)>& reconstructed,
    const MetricThresholds& thresholds = MetricThresholds{},
    std::size_t samples_per_groove = 720) {
  MetricsSummary summary;
  summary.total = target.grooves().size();

  double sum_rms = 0.0;
  double sum_hd95 = 0.0;
  double sum_coverage = 0.0;

  for (const Groove& g : target.grooves()) {
    std::vector<double> abs_err;
    abs_err.reserve(samples_per_groove);
    double weighted_sq = 0.0;
    double weight_sum = 0.0;
    std::size_t covered = 0;

    for (std::size_t i = 0; i < samples_per_groove; ++i) {
      // Midpoint samples across the groove's angular extent.
      const double t = (static_cast<double>(i) + 0.5) /
                       static_cast<double>(samples_per_groove);
      const double theta = g.center + (2.0 * t - 1.0) * g.half_width;
      const double r_target = target.radius(theta);
      const double err = std::abs(reconstructed(theta) - r_target);
      abs_err.push_back(err);
      // Weight by r_target: approximates the surface area element
      // r d(theta), so wider parts of the groove count proportionally.
      weighted_sq += r_target * err * err;
      weight_sum += r_target;
      if (err <= thresholds.coverage_tol) ++covered;
    }

    GrooveMetric metric;
    metric.rms = weight_sum > 0.0 ? std::sqrt(weighted_sq / weight_sum) : 0.0;
    std::vector<double> sorted = abs_err;
    std::sort(sorted.begin(), sorted.end());
    metric.hd95 = detail::percentile_sorted(sorted, 0.95);
    metric.coverage = samples_per_groove > 0
                          ? static_cast<double>(covered) /
                                static_cast<double>(samples_per_groove)
                          : 0.0;
    metric.pass = metric.rms <= thresholds.rms_tol &&
                  metric.hd95 <= thresholds.hd95_tol &&
                  metric.coverage >= thresholds.coverage_min;

    sum_rms += metric.rms;
    sum_hd95 += metric.hd95;
    sum_coverage += metric.coverage;
    summary.worst_rms = std::max(summary.worst_rms, metric.rms);
    summary.worst_hd95 = std::max(summary.worst_hd95, metric.hd95);
    if (metric.pass) ++summary.passed;
    summary.per_groove.push_back(metric);
  }

  if (summary.total > 0) {
    const double n = static_cast<double>(summary.total);
    summary.mean_rms = sum_rms / n;
    summary.mean_hd95 = sum_hd95 / n;
    summary.mean_coverage = sum_coverage / n;
  }
  return summary;
}

// Convenience overload: reconstructed section given directly.
inline MetricsSummary evaluate(
    const CrossSection& target, const CrossSection& reconstructed,
    const MetricThresholds& thresholds = MetricThresholds{},
    std::size_t samples_per_groove = 720) {
  return evaluate(
      target,
      [&reconstructed](double theta) { return reconstructed.radius(theta); },
      thresholds, samples_per_groove);
}

}  // namespace groove_sdf
