// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitTrimInternal.pxx"

#include <Bnd_Box.hxx>
#include <cstdint>
#include <numeric>
#include <unordered_map>

namespace BRepClass3d_Trim
{
namespace
{
class Groups
{
public:
  explicit Groups(int count)
      : Parents(count)
  {
    std::iota(Parents.begin(), Parents.end(), 0);
  }

  int find(int index)
  {
    while (Parents[index] != index)
    {
      Parents[index] = Parents[Parents[index]];
      index          = Parents[index];
    }
    return index;
  }

  void join(int first, int second)
  {
    first                            = find(first);
    second                           = find(second);
    Parents[std::max(first, second)] = std::min(first, second);
  }

private:
  std::vector<int> Parents;
};

struct Component
{
  std::vector<int> Triangles;
  Bnd_Box          Box;
  long double      Volume6 = 0, Sum = 0;
  int              Parent = -1, Region = -1;
};

// The combinatorial reference is embedded because the affine clips share
// their supporting tetrahedra. Use an oriented solid-angle winding check
// only to distinguish enclosures from independent islands. No mesh
// classification is used to evaluate a point against the native field.
bool encloses(const Reference& ref,
              const Component& comp,
              const gp_Pnt&    p,
              size_t&          tests,
              size_t           limit)
{
  if (comp.Box.IsOut(p))
    return false;
  long double angle = 0;
  for (int id : comp.Triangles)
  {
    Work::Checkpoint();
    check(++tests <= limit, "component_nesting_budget", Trim::Status::Budget);
    const auto&  t = ref.Triangles[id];
    const gp_Vec a(p, ref.Nodes[t[0]]), b(p, ref.Nodes[t[1]]), c(p, ref.Nodes[t[2]]);
    const double u = a.Magnitude(), v = b.Magnitude(), w = c.Magnitude();
    const double det = a.Dot(b.Crossed(c));
    const double den = u * v * w + a.Dot(b) * w + a.Dot(c) * v + b.Dot(c) * u;
    check(std::hypot(det, den) > 1024 * Eps * u * v * w,
          "ambiguous_component_winding",
          Trim::Status::Precision);
    angle += 2 * std::atan2(det, den);
  }
  if (std::abs(angle) < 1.e-6)
    return false;
  const double expected = (comp.Volume6 > 0 ? 4 : -4) * std::acos(-1.);
  check(std::abs(angle - expected) < 1.e-6, "unresolved_component_winding");
  return true;
}

void regions(Reference& ref, std::vector<Component>& comps, const Trim::Settings& settings)
{
  int next = 0;
  for (auto& comp : comps)
  {
    check(std::abs(comp.Volume6) > 8192 * Eps * comp.Sum, "ambiguous_component_orientation");
    if (comp.Volume6 > 0)
      comp.Region = next++;
  }
  size_t tests = 0;
  for (int i = 0; i < int(comps.size()); ++i)
  {
    auto&       c       = comps[i];
    const auto& witness = ref.Nodes[ref.Triangles[c.Triangles.front()][0]];
    for (int j = 0; j < int(comps.size()); ++j)
    {
      if (j == i)
        continue;
      check(++tests <= settings.MaximumCells * 8, "nesting_budget", Trim::Status::Budget);
      if (std::abs(comps[j].Volume6) <= std::abs(c.Volume6)
          || (c.Parent >= 0 && std::abs(comps[c.Parent].Volume6) <= std::abs(comps[j].Volume6)))
        continue;
      if (encloses(ref, comps[j], witness, tests, settings.MaximumCells * 8))
        c.Parent = j;
    }
    if (c.Parent < 0)
      check(c.Volume6 > 0, "orphan_cavity");
    else
    {
      check((comps[c.Parent].Volume6 > 0) != (c.Volume6 > 0), "nested_same_sign_regions");
      if (c.Volume6 < 0)
        c.Region = comps[c.Parent].Region;
    }
  }
  for (int c : ref.FaceComponents)
    ref.FaceRegions.push_back(comps[c].Region);
}
} // namespace

void connect(Reference& ref, const Trim::Settings& settings)
{
  const int                              count = int(ref.Triangles.size());
  Groups                                 components(count), faces(count);
  std::unordered_map<std::uint64_t, int> firstUse;
  firstUse.reserve(size_t(count) * 3 / 2);
  std::vector<Triangle> adjacent(count, {-1, -1, -1});
  std::vector<int>      first(ref.Nodes.size(), -1), degree(ref.Nodes.size(), 0);
  for (int i = 0; i < count; ++i)
  {
    Work::Checkpoint();
    const auto& t = ref.Triangles[i];
    for (int j = 0; j < 3; ++j)
    {
      const int a = t[j], b = t[(j + 1) % 3];
      check(a != b, "collapsed_reference_edge");
      first[a] = i;
      ++degree[a];
      const auto key       = (std::uint64_t(std::min(a, b)) << 32) | std::uint64_t(std::max(a, b));
      const auto insertion = firstUse.emplace(key, 3 * i + j);
      if (insertion.second)
        continue;
      const int code = insertion.first->second, k = code / 3, l = code % 3;
      check(adjacent[k][l] < 0 && ref.Triangles[k][l] == b, "nonmanifold_edge_or_winding");
      adjacent[k][l] = i;
      adjacent[i][j] = k;
      components.join(i, k);
      if (ref.Patches[k] == ref.Patches[i])
        faces.join(i, k);
    }
  }
  check(firstUse.size() * 2 == size_t(count) * 3, "open_reference_boundary");

  // A pair of otherwise closed sheets sharing only a point also passes
  // edge incidence. Require one connected oriented link at every node.
  for (int i = 0; i < int(first.size()); ++i)
  {
    Work::Checkpoint();
    check(first[i] >= 0 && degree[i] >= 3, "unused_or_isolated_node");
    int current = first[i];
    for (int step = 0; step < degree[i]; ++step)
    {
      const auto& t = ref.Triangles[current];
      const int   j = t[0] == i ? 0 : t[1] == i ? 1 : 2;
      check(t[j] == i && adjacent[current][j] >= 0, "broken_node_link");
      current = adjacent[current][j];
      check((current == first[i]) == (step + 1 == degree[i]), "disconnected_node_link");
    }
  }

  std::vector<Component> comps;
  std::vector<int>       componentIndex(count, -1), faceIndex(count, -1);
  ref.Faces.resize(count);
  for (int i = 0; i < count; ++i)
  {
    Work::Checkpoint();
    auto& c = componentIndex[components.find(i)];
    if (c < 0)
    {
      c = int(comps.size());
      comps.emplace_back();
    }
    auto& f = faceIndex[faces.find(i)];
    if (f < 0)
    {
      f = int(ref.FacePatches.size());
      ref.FacePatches.push_back(ref.Patches[i]);
      ref.FaceComponents.push_back(c);
    }
    ref.Faces[i] = f;
    auto& comp   = comps[c];
    comp.Triangles.push_back(i);
    const auto& origin = ref.Nodes[ref.Triangles[comp.Triangles.front()][0]];
    const auto& t      = ref.Triangles[i];
    for (int v : t)
      comp.Box.Add(ref.Nodes[v]);
    const double v6 =
      gp_Vec(origin, ref.Nodes[t[0]])
        .Dot(gp_Vec(origin, ref.Nodes[t[1]]).Crossed(gp_Vec(origin, ref.Nodes[t[2]])));
    comp.Volume6 += v6;
    comp.Sum += std::abs(v6);
  }
  for (int i = 0; i < count; ++i)
    for (int j = 0; j < 3; ++j)
    {
      const int k = adjacent[i][j];
      if (ref.Faces[i] >= ref.Faces[k])
        continue;
      const auto& t = ref.Triangles[i];
      ref.Segments.push_back({t[j], t[(j + 1) % 3], ref.Faces[i], ref.Faces[k]});
    }
  regions(ref, comps, settings);
}
} // namespace BRepClass3d_Trim
