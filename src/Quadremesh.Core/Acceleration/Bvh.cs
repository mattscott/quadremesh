using Quadremesh.Core.Math;

namespace Quadremesh.Core.Acceleration;

/// <summary>
/// A bounding-volume hierarchy over a static triangle set, supporting nearest-point queries. Used by
/// the isotropic remesher to project relaxed vertices back onto the original surface (Stage 0).
/// Build is one-shot (median split); the tree is immutable afterwards.
/// </summary>
public sealed class Bvh
{
    private const int LeafSize = 4;

    private readonly Vector3[] _positions;
    private readonly int[] _indices;       // 3 per triangle
    private readonly int[] _triangleOrder; // triangle ids permuted by the build
    private readonly Node[] _nodes;

    private Bvh(Vector3[] positions, int[] indices, int[] triangleOrder, Node[] nodes)
    {
        _positions = positions;
        _indices = indices;
        _triangleOrder = triangleOrder;
        _nodes = nodes;
    }

    /// <summary>Number of triangles indexed.</summary>
    public int TriangleCount => _indices.Length / 3;

    /// <summary>Builds a BVH over the triangles of <paramref name="mesh"/>.</summary>
    public static Bvh Build(Mesh.TriangleMesh mesh)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        return Build(mesh.Positions, mesh.Indices);
    }

    /// <summary>Builds a BVH over the given triangle soup.</summary>
    public static Bvh Build(Vector3[] positions, int[] indices)
    {
        ArgumentNullException.ThrowIfNull(positions);
        ArgumentNullException.ThrowIfNull(indices);

        int triCount = indices.Length / 3;
        var order = new int[triCount];
        var centroids = new Vector3[triCount];
        var triBounds = new Aabb[triCount];
        for (int t = 0; t < triCount; t++)
        {
            order[t] = t;
            Vector3 a = positions[indices[(t * 3) + 0]];
            Vector3 b = positions[indices[(t * 3) + 1]];
            Vector3 c = positions[indices[(t * 3) + 2]];
            triBounds[t] = Aabb.FromTriangle(a, b, c);
            centroids[t] = (a + b + c) / 3.0;
        }

        var nodes = new List<Node>(System.Math.Max(1, triCount));
        if (triCount > 0)
        {
            BuildRecursive(order, centroids, triBounds, 0, triCount, nodes);
        }
        else
        {
            nodes.Add(new Node { Bounds = Aabb.Empty, Start = 0, Count = 0, Left = -1, Right = -1 });
        }

        return new Bvh(positions, indices, order, nodes.ToArray());
    }

    /// <summary>Returns the closest point to <paramref name="query"/> on the triangle surface.</summary>
    public Vector3 ClosestPoint(Vector3 query) => ClosestPoint(query, out _);

    /// <summary>Returns the closest point on the surface and the squared distance to it.</summary>
    public Vector3 ClosestPoint(Vector3 query, out double distanceSquared)
    {
        Vector3 best = _positions[_indices[0]];
        double bestSq = double.PositiveInfinity;
        SearchClosest(0, query, ref best, ref bestSq);
        distanceSquared = bestSq;
        return best;
    }

    /// <summary>Closest surface point plus the triangle it lies on (index into the build's triangle list).</summary>
    public Vector3 ClosestPoint(Vector3 query, out double distanceSquared, out int triangle)
    {
        Vector3 best = _positions[_indices[0]];
        double bestSq = double.PositiveInfinity;
        int bestTri = 0;
        SearchClosestTri(0, query, ref best, ref bestSq, ref bestTri);
        distanceSquared = bestSq;
        triangle = bestTri;
        return best;
    }

    /// <summary>Distance along the ray <paramref name="origin"/> + t·<paramref name="direction"/> (unit) to the first
    /// triangle hit with t &gt; 0, or +∞ when nothing is hit.</summary>
    public double Raycast(Vector3 origin, Vector3 direction) => Raycast(origin, direction, out _);

    /// <summary><see cref="Raycast(Vector3,Vector3)"/> that also returns the hit triangle (-1 when nothing is hit).</summary>
    public double Raycast(Vector3 origin, Vector3 direction, out int triangle)
    {
        double best = double.PositiveInfinity;
        triangle = -1;
        var stack = new Stack<int>();
        stack.Push(0);
        while (stack.Count > 0)
        {
            Node node = _nodes[stack.Pop()];
            if (node.Count == 0 && node.IsLeaf)
            {
                continue;
            }

            if (!RayHitsBox(node.Bounds, origin, direction, best))
            {
                continue;
            }

            if (!node.IsLeaf)
            {
                stack.Push(node.Left);
                stack.Push(node.Right);
                continue;
            }

            for (int i = 0; i < node.Count; i++)
            {
                int t = _triangleOrder[node.Start + i];
                double d = RayTriangle(origin, direction, _positions[_indices[t * 3]], _positions[_indices[(t * 3) + 1]], _positions[_indices[(t * 3) + 2]]);
                if (d < best)
                {
                    best = d;
                    triangle = t;
                }
            }
        }

        return best;
    }

    private static bool RayHitsBox(Aabb b, Vector3 o, Vector3 d, double tMax)
    {
        const double pad = 1e-12; // boxes are tight around their triangles; keep grazing rays
        double t0 = 0.0, t1 = tMax;
        for (int a = 0; a < 3; a++)
        {
            double oa = Axis(o, a), da = Axis(d, a), lo = Axis(b.Min, a) - pad, hi = Axis(b.Max, a) + pad;
            if (System.Math.Abs(da) < 1e-300)
            {
                if (oa < lo || oa > hi)
                {
                    return false; // parallel to this slab and outside it
                }

                continue;
            }

            double tn = (lo - oa) / da, tf = (hi - oa) / da;
            if (tn > tf)
            {
                (tn, tf) = (tf, tn);
            }

            t0 = System.Math.Max(t0, tn);
            t1 = System.Math.Min(t1, tf);
            if (t0 > t1)
            {
                return false;
            }
        }

        return true;
    }

    private static double RayTriangle(Vector3 o, Vector3 d, Vector3 a, Vector3 b, Vector3 c)
    {
        Vector3 e1 = b - a, e2 = c - a;
        Vector3 p = Vector3.Cross(d, e2);
        double det = Vector3.Dot(e1, p);
        if (System.Math.Abs(det) < 1e-300)
        {
            return double.PositiveInfinity;
        }

        double invDet = 1.0 / det;
        Vector3 s = o - a;
        const double tol = 1e-9; // rays through a shared edge or vertex must not slip between the two triangles
        double u = Vector3.Dot(s, p) * invDet;
        if (u < -tol || u > 1.0 + tol)
        {
            return double.PositiveInfinity;
        }

        Vector3 q = Vector3.Cross(s, e1);
        double v = Vector3.Dot(d, q) * invDet;
        if (v < -tol || u + v > 1.0 + tol)
        {
            return double.PositiveInfinity;
        }

        double t = Vector3.Dot(e2, q) * invDet;
        return t > 0.0 ? t : double.PositiveInfinity;
    }

    private void SearchClosestTri(int nodeIndex, Vector3 q, ref Vector3 best, ref double bestSq, ref int bestTri)
    {
        Node node = _nodes[nodeIndex];
        if (node.Bounds.DistanceSquared(q) >= bestSq)
        {
            return;
        }

        if (node.IsLeaf)
        {
            for (int i = 0; i < node.Count; i++)
            {
                int t = _triangleOrder[node.Start + i];
                Vector3 p = ClosestPointOnTriangle(q, _positions[_indices[t * 3]], _positions[_indices[(t * 3) + 1]], _positions[_indices[(t * 3) + 2]]);
                double dSq = Vector3.DistanceSquared(q, p);
                if (dSq < bestSq)
                {
                    bestSq = dSq;
                    best = p;
                    bestTri = t;
                }
            }

            return;
        }

        double dl = _nodes[node.Left].Bounds.DistanceSquared(q);
        double dr = _nodes[node.Right].Bounds.DistanceSquared(q);
        if (dl <= dr)
        {
            SearchClosestTri(node.Left, q, ref best, ref bestSq, ref bestTri);
            SearchClosestTri(node.Right, q, ref best, ref bestSq, ref bestTri);
        }
        else
        {
            SearchClosestTri(node.Right, q, ref best, ref bestSq, ref bestTri);
            SearchClosestTri(node.Left, q, ref best, ref bestSq, ref bestTri);
        }
    }

    private void SearchClosest(int nodeIndex, Vector3 q, ref Vector3 best, ref double bestSq)
    {
        Node node = _nodes[nodeIndex];
        if (node.Bounds.DistanceSquared(q) >= bestSq)
        {
            return; // whole subtree is farther than the current best
        }

        if (node.IsLeaf)
        {
            for (int i = 0; i < node.Count; i++)
            {
                int t = _triangleOrder[node.Start + i];
                Vector3 a = _positions[_indices[(t * 3) + 0]];
                Vector3 b = _positions[_indices[(t * 3) + 1]];
                Vector3 c = _positions[_indices[(t * 3) + 2]];
                Vector3 p = ClosestPointOnTriangle(q, a, b, c);
                double dSq = Vector3.DistanceSquared(q, p);
                if (dSq < bestSq)
                {
                    bestSq = dSq;
                    best = p;
                }
            }

            return;
        }

        // Descend into the nearer child first to tighten the bound sooner.
        double dl = _nodes[node.Left].Bounds.DistanceSquared(q);
        double dr = _nodes[node.Right].Bounds.DistanceSquared(q);
        if (dl <= dr)
        {
            SearchClosest(node.Left, q, ref best, ref bestSq);
            SearchClosest(node.Right, q, ref best, ref bestSq);
        }
        else
        {
            SearchClosest(node.Right, q, ref best, ref bestSq);
            SearchClosest(node.Left, q, ref best, ref bestSq);
        }
    }

    private static int BuildRecursive(
        int[] order, Vector3[] centroids, Aabb[] triBounds, int start, int count, List<Node> nodes)
    {
        Aabb bounds = Aabb.Empty;
        for (int i = 0; i < count; i++)
        {
            bounds = bounds.Union(triBounds[order[start + i]]);
        }

        int nodeIndex = nodes.Count;
        nodes.Add(default);

        if (count <= LeafSize)
        {
            nodes[nodeIndex] = new Node { Bounds = bounds, Start = start, Count = count, Left = -1, Right = -1 };
            return nodeIndex;
        }

        // Split along the largest centroid extent, at the median.
        Aabb centroidBounds = Aabb.Empty;
        for (int i = 0; i < count; i++)
        {
            centroidBounds = centroidBounds.Include(centroids[order[start + i]]);
        }

        int axis = centroidBounds.LargestAxis();
        int mid = start + (count / 2);
        SortByAxis(order, centroids, start, count, axis, mid);

        int left = BuildRecursive(order, centroids, triBounds, start, mid - start, nodes);
        int right = BuildRecursive(order, centroids, triBounds, mid, start + count - mid, nodes);
        nodes[nodeIndex] = new Node { Bounds = bounds, Start = start, Count = count, Left = left, Right = right };
        return nodeIndex;
    }

    /// <summary>Partitions <paramref name="order"/>[start, start+count) so the element at <paramref name="nth"/> is the median along <paramref name="axis"/> (quickselect).</summary>
    private static void SortByAxis(int[] order, Vector3[] centroids, int start, int count, int axis, int nth)
    {
        int lo = start;
        int hi = start + count - 1;
        while (lo < hi)
        {
            int pivot = Partition(order, centroids, lo, hi, axis);
            if (pivot == nth)
            {
                return;
            }

            if (pivot < nth)
            {
                lo = pivot + 1;
            }
            else
            {
                hi = pivot - 1;
            }
        }
    }

    private static int Partition(int[] order, Vector3[] centroids, int lo, int hi, int axis)
    {
        double pivot = Axis(centroids[order[hi]], axis);
        int i = lo;
        for (int j = lo; j < hi; j++)
        {
            if (Axis(centroids[order[j]], axis) < pivot)
            {
                (order[i], order[j]) = (order[j], order[i]);
                i++;
            }
        }

        (order[i], order[hi]) = (order[hi], order[i]);
        return i;
    }

    private static double Axis(Vector3 v, int axis) => axis == 0 ? v.X : axis == 1 ? v.Y : v.Z;

    /// <summary>Closest point to <paramref name="p"/> on triangle (a, b, c). Ericson, Real-Time Collision Detection.</summary>
    public static Vector3 ClosestPointOnTriangle(Vector3 p, Vector3 a, Vector3 b, Vector3 c)
    {
        Vector3 ab = b - a;
        Vector3 ac = c - a;
        Vector3 ap = p - a;
        double d1 = Vector3.Dot(ab, ap);
        double d2 = Vector3.Dot(ac, ap);
        if (d1 <= 0 && d2 <= 0)
        {
            return a;
        }

        Vector3 bp = p - b;
        double d3 = Vector3.Dot(ab, bp);
        double d4 = Vector3.Dot(ac, bp);
        if (d3 >= 0 && d4 <= d3)
        {
            return b;
        }

        double vc = (d1 * d4) - (d3 * d2);
        if (vc <= 0 && d1 >= 0 && d3 <= 0)
        {
            double v = d1 / (d1 - d3);
            return a + (ab * v);
        }

        Vector3 cp = p - c;
        double d5 = Vector3.Dot(ab, cp);
        double d6 = Vector3.Dot(ac, cp);
        if (d6 >= 0 && d5 <= d6)
        {
            return c;
        }

        double vb = (d5 * d2) - (d1 * d6);
        if (vb <= 0 && d2 >= 0 && d6 <= 0)
        {
            double w = d2 / (d2 - d6);
            return a + (ac * w);
        }

        double va = (d3 * d6) - (d5 * d4);
        if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
        {
            double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
            return b + ((c - b) * w);
        }

        double denom = 1.0 / (va + vb + vc);
        double vv = vb * denom;
        double ww = vc * denom;
        return a + (ab * vv) + (ac * ww);
    }

    private struct Node
    {
        public Aabb Bounds;
        public int Start;
        public int Count;
        public int Left;
        public int Right;

        public readonly bool IsLeaf => Left < 0;
    }
}
