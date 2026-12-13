// Lightweight assertion tests (no third-party framework).

#include <cmath>
#include <cstdio>

#include "groove_sdf/blending.hpp"
#include "groove_sdf/cross_section.hpp"
#include "groove_sdf/metrics.hpp"

namespace {

int failures = 0;
int checks = 0;

void check(bool condition, const char* expr, int line) {
  ++checks;
  if (!condition) {
    ++failures;
    std::printf("FAIL line %d: %s\n", line, expr);
  }
}

bool near(double a, double b, double eps = 1e-9) {
  return std::abs(a - b) <= eps;
}

#define CHECK(cond) check((cond), #cond, __LINE__)

using groove_sdf::CrossSection;
using groove_sdf::Groove;
using groove_sdf::kPi;

CrossSection make_section() {
  CrossSection section(1.0);
  for (int i = 0; i < 7; ++i) {
    Groove g;
    g.center = 2.0 * kPi * static_cast<double>(i) / 7.0;
    g.half_width = 0.22;
    g.depth = 0.18;
    section.add_groove(g);
  }
  return section;
}

void test_cross_section() {
  CrossSection circle(2.0);
  CHECK(near(circle.radius(0.0), 2.0));
  CHECK(near(circle.radius(1.234), 2.0));
  CHECK(near(circle.signed_distance(3.0, 0.0), 1.0));
  CHECK(near(circle.signed_distance(0.0, 0.0), -2.0));
  CHECK(near(circle.signed_distance(0.0, -2.0), 0.0));

  const CrossSection section = make_section();
  // Groove center: full depth subtracted.
  CHECK(near(section.radius(0.0), 1.0 - 0.18));
  // Midway between grooves: back to base radius.
  CHECK(near(section.radius(kPi / 7.0), 1.0));
  // Periodicity.
  CHECK(near(section.radius(0.3), section.radius(0.3 + 2.0 * kPi)));
  CHECK(near(section.radius(-0.3), section.radius(-0.3 + 4.0 * kPi)));
  // Groove rim is C1: radius returns to base at the edge.
  CHECK(near(section.radius(0.22), 1.0, 1e-12));
  // Boundary point lies on the zero level set.
  const auto p = section.point(0.1);
  CHECK(near(section.signed_distance(p[0], p[1]), 0.0, 1e-12));
  // Sampling returns the requested count.
  CHECK(section.sample(64).size() == 64u);
}

void test_blending() {
  using groove_sdf::exp_smin;
  using groove_sdf::hard_min;
  using groove_sdf::poly_smin;
  using groove_sdf::power_smin;

  CHECK(near(hard_min(0.3, -0.2), -0.2));
  CHECK(near(hard_min(-0.2, 0.3), -0.2));

  // Polynomial smin: bulge of exactly k/4 where a == b.
  CHECK(near(poly_smin(0.5, 0.5, 0.4), 0.5 - 0.1));
  // Far from the seam it coincides with hard min.
  CHECK(near(poly_smin(0.0, 1.0, 0.4), 0.0));
  CHECK(near(poly_smin(1.0, 0.0, 0.4), 0.0));

  // Exponential smin: offset of ln(2)/k where a == b.
  CHECK(near(exp_smin(0.5, 0.5, 10.0), 0.5 - std::log(2.0) / 10.0));
  // Large arguments must not overflow.
  CHECK(std::isfinite(exp_smin(1000.0, 1000.0, 10.0)));
  CHECK(near(exp_smin(1000.0, 1000.0, 10.0),
             1000.0 - std::log(2.0) / 10.0, 1e-9));

  // Power smin: multiplicative factor 2^(-1/k) where a == b.
  CHECK(near(power_smin(0.8, 0.8, 4.0), 0.8 * std::pow(2.0, -0.25)));
  // Inside either solid it falls back to hard min.
  CHECK(near(power_smin(-0.1, 0.5, 4.0), -0.1));

  // All smooth operators stay at or below hard min (union inflation)
  // and are symmetric.
  for (double a = -0.5; a <= 0.5; a += 0.1) {
    for (double b = -0.5; b <= 0.5; b += 0.1) {
      CHECK(poly_smin(a, b, 0.3) <= hard_min(a, b) + 1e-12);
      CHECK(exp_smin(a, b, 8.0) <= hard_min(a, b) + 1e-12);
      CHECK(near(poly_smin(a, b, 0.3), poly_smin(b, a, 0.3)));
      CHECK(near(exp_smin(a, b, 8.0), exp_smin(b, a, 8.0)));
    }
  }
}

void test_metrics() {
  const CrossSection section = make_section();

  // Perfect reconstruction: zero error, full coverage, all pass.
  const auto perfect = groove_sdf::evaluate(section, section);
  CHECK(perfect.total == 7u);
  CHECK(perfect.passed == 7u);
  CHECK(near(perfect.mean_rms, 0.0));
  CHECK(near(perfect.worst_hd95, 0.0));
  CHECK(near(perfect.mean_coverage, 1.0));

  // Constant radial offset: RMS and HD95 equal the offset everywhere.
  const auto offset = groove_sdf::evaluate(
      section, [&section](double theta) { return section.radius(theta) + 0.05; });
  CHECK(near(offset.mean_rms, 0.05, 1e-12));
  CHECK(near(offset.worst_rms, 0.05, 1e-12));
  CHECK(near(offset.mean_hd95, 0.05, 1e-12));
  CHECK(near(offset.mean_coverage, 0.0));
  CHECK(offset.passed == 0u);

  // One groove flattened (filled to base radius), the rest intact:
  // exactly that groove fails, the denominator stays 7.
  CrossSection flattened(1.0);
  for (int i = 1; i < 7; ++i) {
    Groove g;
    g.center = 2.0 * kPi * static_cast<double>(i) / 7.0;
    g.half_width = 0.22;
    g.depth = 0.18;
    flattened.add_groove(g);
  }
  const auto one_lost = groove_sdf::evaluate(section, flattened);
  CHECK(one_lost.total == 7u);
  CHECK(one_lost.passed == 6u);
  CHECK(one_lost.per_groove[0].rms > 0.05);
  CHECK(!one_lost.per_groove[0].pass);
  CHECK(near(one_lost.per_groove[1].rms, 0.0));
  CHECK(one_lost.worst_rms == one_lost.per_groove[0].rms);
}

}  // namespace

int main() {
  test_cross_section();
  test_blending();
  test_metrics();
  std::printf("%d checks, %d failures\n", checks, failures);
  if (failures == 0) std::printf("ALL TESTS PASSED\n");
  return failures == 0 ? 0 : 1;
}
