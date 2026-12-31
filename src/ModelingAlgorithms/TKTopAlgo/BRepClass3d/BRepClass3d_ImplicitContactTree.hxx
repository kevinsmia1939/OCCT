// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#ifndef _BRepClass3d_ImplicitContactTree_HeaderFile
#define _BRepClass3d_ImplicitContactTree_HeaderFile

#include <BRepClass3d_ImplicitWork.hxx>
#include <OSD_ThreadPool.hxx>
#include <Standard_RangeError.hxx>
#include <algorithm>
#include <array>
#include <numeric>
#include <utility>
#include <vector>

//! Broad phase for checking a triangle embedding. Each client builds its
//! own tree over the actual stored coordinates, with its own box arithmetic,
//! separating predicates and budget. Only disjoint ranges and read-only
//! triangle tests run on the OCCT pool. A busy pool can run them serially.
//! Cancellation and budget callbacks stay on the calling thread.
template <class Box, int LeafSize>
class BRepClass3d_ImplicitContactTree
{
  static_assert(LeafSize >= 1 && LeafSize <= 64, "Bound the number of tests in each block");

protected:
  struct Node
  {
    Box Bounds;
    int Begin, End, Left = 0, Right = 0;
  };

  std::vector<Box>  Boxes;
  std::vector<int>  Order;
  std::vector<Node> Tree;

  explicit BRepClass3d_ImplicitContactTree(size_t theSize)
  {
    // ImplicitTrim also limits triangles to two million. Keep even the
    // smallest leaves and both children within the signed index range.
    if (theSize > 2000000)
      throw Standard_RangeError("Too many implicit triangles");
    Order.resize(theSize);
    Boxes.reserve(theSize);
    std::iota(Order.begin(), Order.end(), 0);
  }

  //! Boxes must contain one entry per triangle. Split by the widest
  //! extent and the median sort key, independently of worker count.
  void Build()
  {
    if (Boxes.size() != Order.size())
      throw Standard_RangeError("Missing implicit triangle bounds");
    if (Order.empty())
      return;
    Tree.resize(nodes(int(Order.size())));
    std::vector<int> pending;
    split(0, 0, int(Order.size()), &pending);
    // Bound the time between cancellation polls even for a serial pool.
    for (int first = 0; first < int(pending.size()); first += 32)
    {
      run(std::min(32, int(pending.size()) - first), [&](int i) {
        const int id = pending[first + i];
        split(id, Tree[id].Begin, Tree[id].End, nullptr);
      });
    }
  }

  //! Charge the exact leaf comparison count before dispatch. The test
  //! is a pure predicate on two triangle indices. Equal-node comparisons
  //! are counted only when requested by the caller's existing policy.
  template <class Charge, class Test>
  bool Audit(size_t&       theOverlaps,
             const Charge& theCharge,
             const Test&   theTest,
             bool          theCountSelf = true) const
  {
    if (Tree.empty())
      return true;
    constexpr int capacity = 8192, block = 64;
    // Each entry is one pair of BVH leaves. Within a diagonal leaf
    // visit its strict upper triangle. Distinct leaves are disjoint.
    std::vector<std::pair<int, int>> batch;
    batch.reserve(capacity);
    auto flush = [&]() {
      const int                         size   = int(batch.size());
      const int                         blocks = (size + block - 1) / block;
      std::array<int, capacity / block> counts;
      run(blocks, [&](int id) {
        int count = 0;
        for (int k = id * block; k < std::min(size, (id + 1) * block); ++k)
        {
          const auto [a, b] = batch[k];
          const auto& x     = Tree[a];
          const auto& y     = Tree[b];
          for (int i = x.Begin; i < x.End; ++i)
          {
            const int u = Order[i];
            for (int j = a == b ? i + 1 : y.Begin; j < y.End; ++j)
            {
              const int v = Order[j];
              if (!Boxes[u].overlaps(Boxes[v]))
                continue;
              ++count;
              if (!theTest(u, v))
              {
                counts[id] = -1;
                return;
              }
            }
          }
        }
        counts[id] = count;
      });
      batch.clear();
      for (int i = 0; i < blocks; ++i)
      {
        if (counts[i] < 0)
          return false;
        theOverlaps += counts[i];
      }
      return true;
    };

    size_t visited = 0;
    auto   visit   = [&](auto& self, int a, int b) -> bool {
      if ((++visited & 1023) == 0)
        BRepClass3d_ImplicitWork::Checkpoint();
      if (a != b || theCountSelf)
        theCharge(1);
      const auto& x = Tree[a];
      const auto& y = Tree[b];
      if (a != b && !x.Bounds.overlaps(y.Bounds))
        return true;
      if (a == b && x.Left)
        return self(self, x.Left, x.Left) && self(self, x.Left, x.Right)
               && self(self, x.Right, x.Right);
      if (x.Left && (!y.Left || x.End - x.Begin >= y.End - y.Begin))
        return self(self, x.Left, b) && self(self, x.Right, b);
      if (y.Left)
        return self(self, a, y.Left) && self(self, a, y.Right);
      const size_t n = x.End - x.Begin;
      theCharge(a == b ? n * (n - 1) / 2 : n * (y.End - y.Begin));
      batch.emplace_back(a, b);
      return batch.size() < capacity || flush();
    };
    return visit(visit, 0, 0) && flush();
  }

private:
  // On the last full level, the groups differ by at most one element.
  // Each group exceeding LeafSize splits exactly once more. This gives
  // disjoint slots in depth-first order without concurrent allocation.
  static int nodes(int n)
  {
    int groups = 1;
    while (n > 2 * groups * LeafSize)
      groups *= 2;
    const int extra = std::clamp(n - groups * LeafSize, 0, groups);
    return 2 * (groups + extra) - 1;
  }

  void split(int id, int begin, int end, std::vector<int>* pending)
  {
    auto& node = Tree[id];
    node.Begin = begin;
    node.End   = end;
    if (pending && end - begin <= 2048)
    {
      pending->push_back(id);
      return;
    }
    node.Bounds = Boxes[Order[begin]];
    for (int i = begin + 1; i < end; ++i)
    {
      if (pending && (i & 4095) == 0)
        BRepClass3d_ImplicitWork::Checkpoint();
      node.Bounds.extend(Boxes[Order[i]]);
    }
    if (end - begin <= LeafSize)
      return;
    const int axis = node.Bounds.axis();
    const int mid  = begin + (end - begin) / 2;
    std::nth_element(Order.begin() + begin,
                     Order.begin() + mid,
                     Order.begin() + end,
                     [&](int a, int b) { return Boxes[a].key(axis, a) < Boxes[b].key(axis, b); });
    node.Left  = id + 1;
    node.Right = node.Left + nodes(mid - begin);
    split(node.Left, begin, mid, pending);
    split(node.Right, mid, end, pending);
  }

  template <class Task>
  static void run(int size, const Task& task)
  {
    BRepClass3d_ImplicitWork::Checkpoint();
    if (size < 8)
    {
      for (int i = 0; i < size; ++i)
        task(i);
    }
    else
    {
      auto& pool = *OSD_ThreadPool::DefaultPool();
      // Respect the configured default and limit contention with other
      // concurrent document jobs. Launcher falls back to the caller.
      OSD_ThreadPool::Launcher workers(pool, std::clamp(pool.NbDefaultThreadsToLaunch(), 1, 6));
      workers.Perform(0, size, [&](int, int i) { task(i); });
    }
    BRepClass3d_ImplicitWork::Checkpoint();
  }
};

#endif
