# groove-sdf

异形凹槽截面管的隐式建模与凹槽保真评价工具包：用周期径向函数描述带凹槽的管截面，提供经典隐式融合算子的对比实现，并按每条凹槽分别计算保真指标（面积加权 RMS、HD95、覆盖率与达标数 k/G），避免单张切片或全局平均掩盖单条凹槽的丢失。Header-only C++17，无第三方依赖。

Header-only C++17 toolkit for implicit modeling of tubes with grooved
cross-sections, plus per-groove fidelity metrics.

## Motivation

Tubes with non-circular, grooved cross-sections (splined shafts, fluted
heat-exchanger tubes, cable conduits, ...) are easy to describe
implicitly: a periodic radius function r(theta) defines the section,
and a signed distance field defines the solid. The hard part is what
happens at a junction, where two such tubes are blended into one
implicit field. Classic blending operators trade smoothness against
volume inflation, and the first casualties are exactly the fine
boundary features -- the grooves -- on the junction side.

Evaluating that loss with a single slice or one global average is
misleading: a slice can miss the damaged groove, and an average can
hide it. groove-sdf therefore evaluates **every groove over its full
angular extent** and reports the mean, the worst groove, and the pass
count k/G, with the groove set fixed by the target section up front --
a groove that disappears counts as a failure instead of dropping out
of the denominator.

## What's inside

| Header | Contents |
| --- | --- |
| `groove_sdf/cross_section.hpp` | Periodic radial cross-section r(theta) with raised-cosine grooves; boundary sampling; radial-approximation signed distance |
| `groove_sdf/blending.hpp` | Classic union operators: hard min, polynomial smooth-min (Quilez), exponential smooth-min, power smooth-min |
| `groove_sdf/metrics.hpp` | Per-groove fidelity metrics: area-weighted RMS, sampled HD95, coverage, pass count k/G |

### Blending operators at a glance

| Operator | Smoothness | Inflation near seam | Reach |
| --- | --- | --- | --- |
| `hard_min` | C0 (sharp crease) | none | exact union |
| `poly_smin(a, b, k)` | C1 | up to k/4 | local, only where \|a-b\| < k |
| `exp_smin(a, b, k)` | C-infinity | up to ln(2)/k | global, exponentially decaying |
| `power_smin(a, b, k)` | C-infinity (a, b > 0) | relative, factor 2^(-1/k) | global |

### Metrics

For each groove of the target section, sampled over its angular
extent:

- **RMS** -- area-weighted root-mean-square radial error (weights
  proportional to r(theta), approximating the surface area element).
- **HD95** -- 95th percentile of the absolute radial error, a robust
  stand-in for Hausdorff distance that ignores a few outlier samples.
- **Coverage** -- fraction of samples whose error is within tolerance.
- A groove **passes** when all three meet their thresholds; the
  summary reports mean and worst values plus the pass count **k/G**.

## Build

Requires CMake >= 3.16 and a C++17 compiler. No third-party
dependencies.

```sh
cmake -S . -B build
cmake --build build
cd build && ctest --output-on-failure   # run tests
./groove_demo                            # run the demo
```

Or just add `include/` to your include path -- the library is
header-only.

## Example

```cpp
#include "groove_sdf/cross_section.hpp"
#include "groove_sdf/blending.hpp"
#include "groove_sdf/metrics.hpp"

using namespace groove_sdf;

int main() {
  // A 7-groove section, base radius 1.0.
  CrossSection section(1.0);
  for (int i = 0; i < 7; ++i) {
    Groove g;
    g.center = 2.0 * kPi * i / 7.0;
    g.half_width = 0.22;  // radians
    g.depth = 0.18;
    section.add_groove(g);
  }

  // Blend with a second section offset along +x (a junction).
  auto field = [&](double x, double y) {
    return poly_smin(section.signed_distance(x, y),
                     section.signed_distance(x - 1.1, y), 0.15);
  };

  // ... trace the blended boundary into a radius function, then:
  // MetricsSummary s = evaluate(section, traced_radius);
  // s.passed / s.total  ->  how many grooves survived
}
```

The bundled demo (`examples/demo.cpp`) does the full pipeline: it
blends two 7-groove sections with hard min and with polynomial
smooth-min, prints a per-groove RMS/HD95/coverage table for both, and
writes an SVG overlay of the outlines. In that setup the groove facing
the junction is filled in under both operators (4/7 grooves pass), and
smooth-min additionally bulges the neighboring grooves -- visible in
their coverage dropping from 0.229 to 0.085 -- exactly the kind of
localized damage a global average would smooth over.

## Notes and limitations

- `CrossSection::signed_distance` is the radial approximation
  rho - r(theta): exact for a circle, correct sign for any star-shaped
  section, but not the true Euclidean distance. See the header comment.
- Metrics compare radial functions in a shared frame; they assume the
  reconstruction is also star-shaped w.r.t. the section center.
- HD95 is computed from samples, so it is an approximation whose
  accuracy improves with `samples_per_groove`.

## License

MIT. See [LICENSE](LICENSE).

Author: Taiwei Ren.
