// Copyright (c) 2026 Kavin Teenakul
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include "BRepClass3d_ImplicitBodyInternal.pxx"
#include "BRepClass3d_ImplicitBodyContact.pxx"
#include "BRepClass3d_ImplicitTrimMotion.pxx"
#include <numeric>

namespace BRepClass3d_Body
{
namespace
{
using Contact::Points;
using Contact::Ray;

void extend(Box& box, const gp_Pnt& p)
{
  for (int i = 1; i <= 3; ++i)
  {
    box.Low.SetCoord(i, std::min(box.Low.Coord(i), p.Coord(i)));
    box.High.SetCoord(i, std::max(box.High.Coord(i), p.Coord(i)));
  }
}

struct Node
{
  Box Bounds;
  int Begin, End, Left = 0, Right = 0;
};

struct Index
{
  const Construction&   Data;
  const Body::Settings& Limits;
  Body::Result&         Out;
  const Trim::Result&   B;
  const Trim::Display&  D;
  const Points&         P;
  std::vector<Box>      Boxes, Regions;
  std::vector<Node>     Tree;
  std::vector<int>      Order;

  Index(const Construction&   data,
        const Body::Settings& limits,
        Body::Result&         out,
        const Points&         points)
      : Data(data),
        Limits(limits),
        Out(out),
        B(out.Boundary),
        D(B.Preview),
        P(points),
        Regions(out.Solids.size()),
        Order(D.Triangles.size())
  {
    std::iota(Order.begin(), Order.end(), 0);
    Boxes.reserve(Order.size());
    std::vector<bool> used(Regions.size());
    for (int i : Order)
    {
      Work::Checkpoint();
      const auto& t = D.Triangles[i];
      Box         box{P[t[0]], P[t[0]]};
      extend(box, P[t[1]]);
      extend(box, P[t[2]]);
      Boxes.push_back(box);
      const int r = region(i);
      if (!used[r])
      {
        Regions[r] = box;
        used[r]    = true;
      }
      extend(Regions[r], box.Low);
      extend(Regions[r], box.High);
    }
    check(std::find(used.begin(), used.end(), false) == used.end(), "body_missing_region");
    build(0, int(Order.size()));
  }

  int region(int i) const { return B.FaceRegions[D.TriangleFaces[i]]; }

  int shell(int i) const { return B.FaceComponents[D.TriangleFaces[i]]; }

  int  build(int begin, int end);
  void contacts(int a, int b);
  bool crossing(int id, const Ray&, int skip, int selected, std::vector<int>&) const;
  void nesting();
  bool near(int id, const Box& box, double pad, int selected) const;
  bool possible(const Box& box, double pad, int selected) const;

  void tick() const
  {
    check(++Out.ContactTests <= Limits.MaximumContactTests,
          "body_contact_budget",
          Trim::Status::Budget);
    if ((Out.ContactTests & 1023) == 0)
      Work::Checkpoint();
  }
};

int Index::build(int begin, int end)
{
  Work::Checkpoint();
  const int index = int(Tree.size());
  Box       box   = Boxes[Order[begin]];
  for (int k = begin + 1; k < end; ++k)
  {
    if ((k & 4095) == 0)
      Work::Checkpoint();
    extend(box, Boxes[Order[k]].Low);
    extend(box, Boxes[Order[k]].High);
  }
  Tree.push_back({box, begin, end});
  if (end - begin > 6)
  {
    const auto span = box.High.XYZ() - box.Low.XYZ();
    int        axis = span.Y() > span.X() ? 2 : 1;
    if (span.Z() > span.Coord(axis))
      axis = 3;
    auto      center = [&](int i) { return Boxes[i].Low.Coord(axis) + Boxes[i].High.Coord(axis); };
    const int mid    = begin + (end - begin) / 2;
    std::nth_element(Order.begin() + begin,
                     Order.begin() + mid,
                     Order.begin() + end,
                     [&](int i, int j) { return center(i) < center(j); });
    const int left = build(begin, mid), right = build(mid, end);
    Tree[index].Left  = left;
    Tree[index].Right = right;
  }
  return index;
}

void Index::contacts(int a, int b)
{
  tick();
  const auto& x = Tree[a];
  const auto& y = Tree[b];
  if (!x.Bounds.overlaps(y.Bounds))
    return;
  if (a == b && x.Left)
  {
    contacts(x.Left, x.Left);
    contacts(x.Left, x.Right);
    contacts(x.Right, x.Right);
  }
  else if (x.Left && (!y.Left || x.End - x.Begin >= y.End - y.Begin))
  {
    contacts(x.Left, b);
    contacts(x.Right, b);
  }
  else if (y.Left)
  {
    contacts(a, y.Left);
    contacts(a, y.Right);
  }
  else
    for (int i = x.Begin; i < x.End; ++i)
      for (int j = (a == b ? i + 1 : y.Begin); j < y.End; ++j)
      {
        tick();
        const int u = Order[i], v = Order[j];
        if (!Boxes[u].overlaps(Boxes[v]))
          continue;
        ++Out.ContactPairs;
        check(Contact::separated(P, D.Triangles[u], D.Triangles[v]), "body_nonindexed_contact");
      }
}

// An independent, oriented axis-ray count. A ray through an edge or
// tangent to a triangle is inconclusive. Retry with another ray instead
// of inventing an odd/even tie-break at a shared vertex.
bool Index::crossing(int               id,
                     const Ray&        ray,
                     int               skip,
                     int               selected,
                     std::vector<int>& winding) const
{
  const auto& node = Tree[id];
  tick();
  if (ray.misses(node.Bounds.Low, node.Bounds.High))
    return true;
  if (node.Left)
    return crossing(node.Left, ray, skip, selected, winding)
           && crossing(node.Right, ray, skip, selected, winding);
  for (int k = node.Begin; k < node.End; ++k)
  {
    tick();
    const int i = Order[k];
    if (i == skip || (selected >= 0 && region(i) != selected)
        || ray.misses(Boxes[i].Low, Boxes[i].High))
      continue;
    if (!ray.crossing(P, D.Triangles[i], winding[selected < 0 ? shell(i) : 0]))
      return false;
  }
  return true;
}

void Index::nesting()
{
  // A point just beyond one oriented triangle is inside its own shell
  // precisely when the positive ray there has a nonzero signed count.
  // Ignore that triangle for the limiting ray and restore its contribution
  // on the negative side. Other shells have the same count on both sides.
  const int           n = int(Out.Shells.size());
  std::vector<int>    best(n, -1);
  std::vector<gp_Vec> normals(n);
  for (int i : Order)
  {
    const auto& t      = D.Triangles[i];
    const auto  normal = gp_Vec(P[t[0]], P[t[1]]).Crossed(gp_Vec(P[t[0]], P[t[2]]));
    const int   s      = shell(i);
    if (normal.SquareMagnitude() > normals[s].SquareMagnitude())
    {
      normals[s] = normal;
      best[s]    = i;
    }
  }
  std::vector<std::vector<int>> parents(n);
  std::vector<int>              outer(Out.Solids.size(), -1);
  std::vector<int>              winding(n);
  for (int s = 0; s < n; ++s)
  {
    Work::Checkpoint();
    check(best[s] >= 0, "body_missing_shell_orientation");
    auto&       spec   = Out.Shells[s];
    const auto& t      = D.Triangles[best[s]];
    const auto& normal = normals[s];
    int         axis   = 1;
    for (int j = 2; j <= 3; ++j)
      if (std::abs(normal.Coord(j)) > std::abs(normal.Coord(axis)))
        axis = j;
    bool found = false;
    for (int attempt = 0; attempt < 24; ++attempt)
    {
      const double u = .14 + std::fmod(.271581247 * (1 + attempt), .31);
      const double v = .16 + std::fmod(.173215833 * (1 + attempt), .29);
      const auto   p =
        P[t[0]].Translated(gp_Vec(P[t[0]], P[t[1]]) * u + gp_Vec(P[t[0]], P[t[2]]) * v);
      std::fill(winding.begin(), winding.end(), 0);
      Ray ray{p, axis};
      if (ray.start(P, t, normal.Coord(axis) > 0 ? 1 : -1)
          && crossing(0, ray, best[s], -1, winding))
      {
        found = true;
        break;
      }
    }
    check(found, "body_shell_crossing_precision", Trim::Status::Precision);
    const int side = winding[s] + (normal.Coord(axis) > 0. ? 1 : 0);
    check(side == 0 || side == 1, "body_shell_winding");
    spec.Cavity = side == 0;
    if (!spec.Cavity)
    {
      check(outer[spec.Region] < 0, "body_multiple_outer_shells");
      outer[spec.Region] = s;
    }
    for (int other = 0; other < n; ++other)
    {
      tick();
      if (other != s && winding[other])
      {
        check(std::abs(winding[other]) == 1, "body_nesting_winding");
        parents[s].push_back(winding[other] * (other + 1));
      }
    }
  }
  for (int s = 0; s < n; ++s)
  {
    auto& spec = Out.Shells[s];
    check(spec.Cavity == (parents[s].size() % 2 == 1), "body_cavity_orientation");
    for (int signedIndex : parents[s])
    {
      tick();
      const int id = std::abs(signedIndex) - 1;
      check((signedIndex < 0) == Out.Shells[id].Cavity && parents[id].size() < parents[s].size(),
            "body_nesting_order");
      if (parents[id].size() + 1 == parents[s].size())
      {
        check(spec.Parent < 0, "body_ambiguous_parent_shell");
        spec.Parent = id;
      }
    }
    check(parents[s].empty() || (spec.Parent >= 0 && Out.Shells[spec.Parent].Cavity != spec.Cavity),
          "body_missing_parent_shell");
    check(outer[spec.Region] == (spec.Cavity ? spec.Parent : s), "body_incorrect_region_owner");
  }
}

bool Index::near(int id, const Box& box, double pad, int selected) const
{
  tick();
  const auto& node = Tree[id];
  if (!node.Bounds.overlaps(box, pad))
    return false;
  if (node.Left)
    return near(node.Left, box, pad, selected) || near(node.Right, box, pad, selected);
  for (int k = node.Begin; k < node.End; ++k)
    if (region(Order[k]) == selected && Boxes[Order[k]].overlaps(box, pad))
      return true;
  return false;
}

bool Index::possible(const Box& box, double pad, int selected) const
{
  tick();
  if (!Regions[selected].overlaps(box, pad))
    return false;
  if (near(0, box, pad, selected))
    return true;
  // No point of this region's boundary can enter the box during
  // transport. One unambiguous ray therefore decides the entire box.
  std::vector<int> winding(1);
  for (int attempt = 0; attempt < 12; ++attempt)
  {
    winding[0] = 0;
    gp_Pnt p   = box.center();
    for (int j = 1; j <= 3; ++j)
      p.SetCoord(j,
                 p.Coord(j)
                   + (.36 - std::fmod(.23571113 * (attempt + 1) * j, .72))
                       * (box.High.Coord(j) - box.Low.Coord(j)));
    if (crossing(0, Ray{p, attempt % 3 + 1}, -1, selected, winding))
    {
      check(winding[0] == 0 || winding[0] == 1, "body_invalid_material_winding");
      return winding[0] != 0;
    }
  }
  return true;
}

bool outside(const Box& box, const Input& input)
{
  const auto   p = box.center();
  const double r = .5 * box.Low.Distance(box.High) + 4 * input.Reserve;
  for (int i = 0; i < input.Count(); ++i)
  {
    if (input.ignored(i))
      continue;
    const auto&  eq = input.Functions[i];
    const double limit =
      eq.Error + r * (eq.Gradient(p).Magnitude() + eq.GradientError + .5 * eq.Hessian * r);
    if (eq.Value(p) > limit * (1. + 256 * Eps) + input.Reserve)
      return true;
  }
  return false;
}

struct Divide
{
  const Index& Surface;
  MotionIndex& Motion;
  Partition&   Owners;

  void visit(const Box& box, int cell, const std::vector<int>& parents, int depth, double pad)
  {
    Work::Checkpoint();
    const auto& data    = Surface.Data;
    const auto  reserve = data.Source.Reserve + data.PlacementError;
    if (outside(box, data.Source))
      return;
    std::vector<int> retained;
    for (int r : parents)
      if (Surface.possible(box, pad, r))
        retained.push_back(r);
    const double side = box.Low.Distance(box.High);
    if (retained.size() > 1 && side < 8 * pad && side > 16 * reserve)
    {
      const auto local = Motion.distance(box.Low, box.High, side, pad, reserve);
      if (local < pad)
      {
        pad = local;
        retained.erase(std::remove_if(retained.begin(),
                                      retained.end(),
                                      [&](int r) { return !Surface.possible(box, pad, r); }),
                       retained.end());
      }
    }
    if (retained.size() <= 1)
    {
      if (!retained.empty())
        Owners.Cells[cell].Region = retained.front();
      return;
    }
    check(depth < 22 && side > 16 * reserve, "body_region_separation", Trim::Status::Unresolved);
    check(Owners.Cells.size() + 8 <= Surface.Limits.Boundary.MaximumCoverCells,
          "body_region_budget",
          Trim::Status::Budget);
    const int first               = int(Owners.Cells.size());
    Owners.Cells[cell].FirstChild = first;
    Owners.Cells.resize(first + 8);
    for (int i = 0; i < 8; ++i)
      visit(box.child(i), first + i, retained, depth + 1, pad);
  }
};

bool disjoint(const Partition& owners,
              int              id,
              const Box&       box,
              int              r,
              const gp_Pnt&    p,
              double           distance)
{
  const auto& cell = owners.Cells[id];
  if (!cell.FirstChild)
    return cell.Region != r;
  for (int i = 0; i < 8; ++i)
  {
    const auto child = box.child(i);
    if (child.overlaps({p, p}, distance)
        && !disjoint(owners, cell.FirstChild + i, child, r, p, distance))
      return false;
  }
  return true;
}
} // namespace

int Partition::locate(const gp_Pnt& p) const
{
  if (Cells.empty() || !Domain.overlaps({p, p}))
    return -1;
  int i   = 0;
  Box box = Domain;
  while (Cells[i].FirstChild)
  {
    const auto center = box.center();
    const int  k =
      (p.X() >= center.X() ? 1 : 0) | (p.Y() >= center.Y() ? 2 : 0) | (p.Z() >= center.Z() ? 4 : 0);
    box = box.child(k);
    i   = Cells[i].FirstChild + k;
  }
  return Cells[i].Region;
}

bool Partition::excludes(int region, const gp_Pnt& p, double distance) const
{
  return disjoint(*this, 0, Domain, region, p, distance);
}

void enclosures(Construction&         data,
                const Body::Settings& limits,
                Body::Result&         out,
                Partition&            owners)
{
  if (out.Solids.empty())
    return;
  const double reserve = data.Source.Reserve + data.PlacementError;
  const gp_Vec margin(8 * reserve, 8 * reserve, 8 * reserve);
  owners.Domain = {data.Source.Low.Translated(-margin), data.Source.High.Translated(margin)};
  owners.Cells.emplace_back();
  auto qualify = [&](Index& index) {
    index.nesting();
    if (out.Solids.size() == 1)
      owners.Cells.front().Region = 0;
    else
    {
      CoverBudget      budget{limits.Boundary.MaximumCoverCells};
      MotionIndex      motion(data.Motion, budget);
      std::vector<int> regions(out.Solids.size());
      std::iota(regions.begin(), regions.end(), 0);
      Divide partition{index, motion, owners};
      partition.visit(owners.Domain, 0, regions, 0, out.Boundary.TransportBound + 8 * reserve);
    }
    out.RegionCells = owners.Cells.size();
  };
  const auto& p = out.Boundary.Preview.Nodes;
  {
    Index world(data, limits, out, p);
    world.contacts(0, 0);
    if (data.PlacementError == 0.)
    {
      qualify(world);
      return;
    }
  }
  // Test contacts in the actual published frame. Use the same local
  // coordinates as the equations and motion bounds for separation.
  Points local;
  local.reserve(p.size());
  for (const auto& v : p)
  {
    Work::Checkpoint();
    local.push_back(v.Transformed(data.ToLocal));
  }
  Index index(data, limits, out, local);
  index.contacts(0, 0);
  qualify(index);
}
} // namespace BRepClass3d_Body
