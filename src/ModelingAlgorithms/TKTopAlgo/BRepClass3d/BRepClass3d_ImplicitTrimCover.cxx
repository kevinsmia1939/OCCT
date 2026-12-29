// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimMotion.pxx"

namespace BRepClass3d_Trim
{
namespace
{
using Cover = BRep_TImplicitRegion::Cover;
using Cell  = Cover::Cell;
} // namespace

// Cells intersecting the expanded reference triangle boxes must have a
// unique owner. Store disjoint leaves, subdividing contested cells only.
std::vector<BRep_TImplicitRegion::Cover> separate(const Input&          input,
                                                  Reference&            ref,
                                                  double                distance,
                                                  const Trim::Settings& limits)
{
  std::vector<Cover> result(ref.FacePatches.size());
  if (std::count(ref.FacePatches.begin(), ref.FacePatches.end(), 0) <= 1)
    return result;
  const gp_Pnt origin = input.Low;
  const double step   = std::max(2 * limits.Tolerance, input.Low.Distance(input.High) / 128);
  std::vector<std::map<Cell, double>> split;
  CoverBudget                         budget{limits.MaximumCoverCells};
  MotionIndex                         motion(ref.Motion, budget);
  for (int level = 0; level < Cover::MaxLevels; ++level)
  {
    std::map<Cell, int> owner;
    for (size_t i = 0; i < ref.Triangles.size(); ++i)
    {
      if (ref.Patches[i])
        continue;
      Work::Checkpoint();
      const auto&           t = ref.Triangles[i];
      std::array<double, 3> low, high;
      for (int axis = 0; axis < 3; ++axis)
      {
        const double a = ref.Nodes[t[0]].Coord(axis + 1), b = ref.Nodes[t[1]].Coord(axis + 1),
                     c = ref.Nodes[t[2]].Coord(axis + 1), start = origin.Coord(axis + 1);
        low[axis]              = std::min({a, b, c}) - start;
        high[axis]             = std::max({a, b, c}) - start;
        constexpr double limit = std::numeric_limits<int>::max() >> Cover::MaxLevels;
        check(std::abs(low[axis] - distance) < limit * step
                && std::abs(high[axis] + distance) < limit * step,
              "component_cover_coordinates",
              Trim::Status::Precision);
      }
      auto claim = [&](auto&& self, int depth, const Cell* parent, double padding) -> void {
        Cell         first, last;
        const double side = std::ldexp(step, -depth);
        for (int axis = 0; axis < 3; ++axis)
        {
          first[axis] = int(std::floor((low[axis] - padding) / side));
          last[axis]  = int(std::floor((high[axis] + padding) / side));
          if (parent)
          {
            first[axis] = std::max(first[axis], 2 * (*parent)[axis]);
            last[axis]  = std::min(last[axis], 2 * (*parent)[axis] + 1);
            if (first[axis] > last[axis])
              return; // Local motion cannot reach this parent.
          }
        }
        for (int x = first[0]; x <= last[0]; ++x)
          for (int y = first[1]; y <= last[1]; ++y)
            for (int z = first[2]; z <= last[2]; ++z)
            {
              budget.visit();
              const Cell cell{x, y, z};
              if (depth < level)
              {
                const auto branch = split[depth].find(cell);
                if (branch != split[depth].end())
                  self(self, depth + 1, &cell, std::min(padding, branch->second));
                continue;
              }
              const auto insertion = owner.emplace(cell, ref.Faces[i]);
              if (insertion.second)
                budget.insert();
              else if (insertion.first->second != ref.Faces[i])
                insertion.first->second = -1;
            }
      };
      claim(claim, 0, nullptr, distance);
    }
    split.emplace_back();
    for (const auto& pair : owner)
    {
      if (pair.second < 0)
      {
        const double d =
          motion.distance(origin, pair.first, std::ldexp(step, -level), distance, input.Reserve);
        split.back().emplace(pair.first, d);
        continue;
      }
      auto& cover  = result[pair.second];
      cover.Origin = origin;
      cover.Step   = step;
      cover.Levels.resize(level + 1);
      cover.Levels.back().push_back(pair.first);
    }
    if (split.back().empty())
    {
      for (size_t i = 0; i < result.size(); ++i)
        check(ref.FacePatches[i] || !result[i].Levels.empty(), "missing_component_cover");
      return result;
    }
  }
  throw Failure{Trim::Status::Unresolved, "component_separation"};
}
} // namespace BRepClass3d_Trim
