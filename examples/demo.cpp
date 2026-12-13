// Demo: blend two grooved sections and measure groove fidelity.
//
// Two identical 7-groove sections are placed side by side with
// overlapping extents, mimicking a tube junction. Their implicit
// fields are combined with hard min and with polynomial smooth-min,
// the blended boundary is traced ray-by-ray from the first section's
// center, and per-groove fidelity metrics show which grooves survive
// each operator. An SVG overlay of the three outlines is written to
// groove_demo.svg in the working directory.

#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <vector>

#include "groove_sdf/blending.hpp"
#include "groove_sdf/cross_section.hpp"
#include "groove_sdf/metrics.hpp"

namespace {

using groove_sdf::CrossSection;
using groove_sdf::Groove;
using groove_sdf::kPi;

CrossSection make_section() {
  CrossSection section(1.0);
  const int groove_count = 7;
  for (int i = 0; i < groove_count; ++i) {
    Groove g;
    g.center = 2.0 * kPi * static_cast<double>(i) / groove_count;
    g.half_width = 0.22;
    g.depth = 0.18;
    section.add_groove(g);
  }
  return section;
}

// Trace the zero level set of field(x, y) along the ray at angle theta
// from the origin. Returns the radius of the first inside->outside
// crossing, or rho_max if the ray never exits.
double trace_radius(const std::function<double(double, double)>& field,
                    double theta, double rho_max) {
  const double dx = std::cos(theta);
  const double dy = std::sin(theta);
  const int steps = 2000;
  double prev_rho = 0.0;
  double prev_val = field(0.0, 0.0);
  for (int i = 1; i <= steps; ++i) {
    const double rho = rho_max * static_cast<double>(i) / steps;
    const double val = field(rho * dx, rho * dy);
    if (prev_val < 0.0 && val >= 0.0) {
      double lo = prev_rho;
      double hi = rho;
      for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (field(mid * dx, mid * dy) < 0.0) {
          lo = mid;
        } else {
          hi = mid;
        }
      }
      return 0.5 * (lo + hi);
    }
    prev_rho = rho;
    prev_val = val;
  }
  return rho_max;
}

void print_table(const char* name, const groove_sdf::MetricsSummary& s) {
  std::printf("\n%s\n", name);
  std::printf("groove |    RMS |   HD95 | coverage | pass\n");
  std::printf("-------+--------+--------+----------+-----\n");
  for (std::size_t i = 0; i < s.per_groove.size(); ++i) {
    const groove_sdf::GrooveMetric& m = s.per_groove[i];
    std::printf("  %zu    | %.4f | %.4f |   %.3f  | %s\n", i, m.rms, m.hd95,
                m.coverage, m.pass ? "yes" : "NO");
  }
  std::printf("mean RMS %.4f | worst RMS %.4f | mean HD95 %.4f | "
              "worst HD95 %.4f | mean coverage %.3f | passed %zu/%zu\n",
              s.mean_rms, s.worst_rms, s.mean_hd95, s.worst_hd95,
              s.mean_coverage, s.passed, s.total);
}

std::vector<std::array<double, 2>> outline(
    const std::function<double(double)>& radius_fn, std::size_t n) {
  std::vector<std::array<double, 2>> pts;
  pts.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double theta =
        2.0 * kPi * static_cast<double>(i) / static_cast<double>(n);
    const double r = radius_fn(theta);
    pts.push_back({r * std::cos(theta), r * std::sin(theta)});
  }
  return pts;
}

void write_svg(const std::vector<std::array<double, 2>>& target,
               const std::vector<std::array<double, 2>>& hard,
               const std::vector<std::array<double, 2>>& smooth) {
  std::ofstream out("groove_demo.svg");
  const double scale = 180.0;
  const double cx = 260.0;
  const double cy = 260.0;
  out << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"760\" "
         "height=\"520\" viewBox=\"0 0 760 520\">\n";
  out << "<rect width=\"760\" height=\"520\" fill=\"white\"/>\n";
  auto polyline = [&](const std::vector<std::array<double, 2>>& pts,
                      const char* color, const char* dash) {
    out << "<polyline fill=\"none\" stroke=\"" << color
        << "\" stroke-width=\"1.6\"";
    if (dash[0] != '\0') out << " stroke-dasharray=\"" << dash << "\"";
    out << " points=\"";
    for (const auto& p : pts) {
      out << (cx + scale * p[0]) << "," << (cy - scale * p[1]) << " ";
    }
    if (!pts.empty()) {
      out << (cx + scale * pts[0][0]) << "," << (cy - scale * pts[0][1]);
    }
    out << "\"/>\n";
  };
  polyline(target, "#333333", "");
  polyline(hard, "#1f77b4", "");
  polyline(smooth, "#d62728", "5,3");
  out << "<text x=\"20\" y=\"30\" font-family=\"sans-serif\" "
         "font-size=\"14\" fill=\"#333333\">target section</text>\n";
  out << "<text x=\"20\" y=\"52\" font-family=\"sans-serif\" "
         "font-size=\"14\" fill=\"#1f77b4\">hard min blend</text>\n";
  out << "<text x=\"20\" y=\"74\" font-family=\"sans-serif\" "
         "font-size=\"14\" fill=\"#d62728\">polynomial smin blend (k=0.15)"
         "</text>\n";
  out << "</svg>\n";
}

}  // namespace

int main() {
  const CrossSection section = make_section();
  const double offset = 1.1;  // second section center at (offset, 0)
  const double k = 0.15;

  auto field_a = [&section](double x, double y) {
    return section.signed_distance(x, y);
  };
  auto field_b = [&section, offset](double x, double y) {
    return section.signed_distance(x - offset, y);
  };
  auto field_hard = [&](double x, double y) {
    return groove_sdf::hard_min(field_a(x, y), field_b(x, y));
  };
  auto field_smooth = [&](double x, double y) {
    return groove_sdf::poly_smin(field_a(x, y), field_b(x, y), k);
  };

  const double rho_max = 3.0;
  auto radius_hard = [&](double theta) {
    return trace_radius(field_hard, theta, rho_max);
  };
  auto radius_smooth = [&](double theta) {
    return trace_radius(field_smooth, theta, rho_max);
  };

  std::printf("7-groove section, base radius 1.0, groove depth 0.18\n");
  std::printf("second section offset by %.2f along +x (junction overlap)\n",
              offset);

  const groove_sdf::MetricsSummary hard =
      groove_sdf::evaluate(section, radius_hard);
  const groove_sdf::MetricsSummary smooth =
      groove_sdf::evaluate(section, radius_smooth);
  print_table("Hard min blend", hard);
  print_table("Polynomial smooth-min blend (k=0.15)", smooth);

  std::printf("\nGroove 0 faces the junction (+x) and is filled in by the "
              "second section under both operators;\n");
  std::printf("smooth-min additionally bulges the neighboring grooves, "
              "which the per-groove table makes visible.\n");

  write_svg(outline([&section](double t) { return section.radius(t); }, 720),
            outline(radius_hard, 720), outline(radius_smooth, 720));
  std::printf("\nWrote groove_demo.svg\n");
  return 0;
}
