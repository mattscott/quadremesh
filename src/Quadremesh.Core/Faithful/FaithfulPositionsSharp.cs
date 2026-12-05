using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Extraction;
using Quadremesh.Core.Math;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// Port of QuadriFlow's <c>Optimizer::optimize_positions_sharp</c> (optimizer.cpp:733), run in <c>-sharp</c> mode
/// before <see cref="FaithfulPositionsFixed"/>.
/// </summary>
/// <remarks>
/// The lattice points lying on creases (groups of field vertices joined by zero-offset edges that touch a crease
/// dedge) are linked along the crease edges into chains, each chain is walked into an ordered polyline (or loop),
/// and its points are re-spaced evenly along it. Every field vertex in a chain point gets a constraint: the
/// point's position and the crease direction there (zero at chain ends that are not open crease ends — i.e.
/// corners). Those constraints pin the following fixed/dynamic passes onto the creases. The per-point respacing
/// weight is QuadriFlow's <c>S</c> component, which is 1 without adaptive scale.
/// </remarks>
internal static class FaithfulPositionsSharp
{
    /// <summary>Returns the crease constraints and moves crease lattice points onto their resampled chains.</summary>
    public static Dictionary<int, (Vector3 Pos, Vector3 Dir)> Optimize(IntegerGridMesh grid, SortedSet<int> sharpVertices)
    {
        ArgumentNullException.ThrowIfNull(grid);
        ArgumentNullException.ThrowIfNull(sharpVertices);
        var constraints = new Dictionary<int, (Vector3, Vector3)>();
        int nv = grid.VertexCount;

        var tree = new UnionFind(nv);
        for (int e = 0; e < grid.EdgeCount; e++)
        {
            Vec2i d = grid.EdgeDiff(e);
            if (System.Math.Abs(d.X) + System.Math.Abs(d.Y) == 0)
            {
                (int a, int b) = grid.EdgeValue(e);
                tree.Union(a, b);
            }
        }

        int Index(int v) => tree.Find(v);

        // Crease edges between lattice points, and the lattice points that carry a crease vertex.
        var compactSharpEdges = new HashSet<long>(PackedEdgeComparer.Instance);
        for (int i = 0; i < grid.FaceCount * 3; i++)
        {
            if (grid.IsSharpDedge(i))
            {
                compactSharpEdges.Add(Sorted(Index(grid.FaceCorner(i / 3, i % 3)), Index(grid.FaceCorner(i / 3, (i + 1) % 3))));
            }
        }

        var compactSharpIndices = new Dictionary<int, int>();
        foreach (int v in sharpVertices)
        {
            int p = Index(v);
            if (!compactSharpIndices.ContainsKey(p))
            {
                compactSharpIndices[p] = compactSharpIndices.Count;
            }
        }

        var sharpLinks = new SortedDictionary<int, SortedSet<int>>();
        for (int i = 0; i < grid.FaceCount * 3; i++)
        {
            if (!grid.IsSharpDedge(i))
            {
                continue;
            }

            int v1 = grid.FaceCorner(i / 3, i % 3);
            int v2 = grid.FaceCorner(i / 3, (i + 1) % 3);
            if (!sharpLinks.TryGetValue(v1, out SortedSet<int>? set))
            {
                set = new SortedSet<int>();
                sharpLinks[v1] = set;
            }

            set.Add(v2);
        }

        int num = compactSharpIndices.Count;
        var toOriginal = new List<int>[num];
        for (int i = 0; i < num; i++)
        {
            toOriginal[i] = new List<int>();
        }

        foreach ((int v, SortedSet<int> l) in sharpLinks)
        {
            if (l.Count != 2)
            {
                toOriginal[compactSharpIndices[Index(v)]].Add(v);
            }
        }

        foreach ((int v, SortedSet<int> l) in sharpLinks)
        {
            if (l.Count == 2)
            {
                toOriginal[compactSharpIndices[Index(v)]].Add(v);
            }
        }

        for (int i = 0; i < nv; i++)
        {
            if (sharpVertices.Contains(i))
            {
                continue;
            }

            if (compactSharpIndices.TryGetValue(Index(i), out int s))
            {
                toOriginal[s].Add(i);
            }
        }

        var links = new SortedSet<int>[num];
        for (int i = 0; i < num; i++)
        {
            links[i] = new SortedSet<int>();
        }

        for (int e = 0; e < grid.EdgeCount; e++)
        {
            (int v1, int v2) = grid.EdgeValue(e);
            int p1 = Index(v1);
            int p2 = Index(v2);
            if (p1 == p2 || !compactSharpEdges.Contains(Sorted(p1, p2)))
            {
                continue;
            }

            p1 = compactSharpIndices[p1];
            p2 = compactSharpIndices[p2];
            links[p1].Add(p2);
            links[p2].Add(p1);
        }

        int NextAlong(int v, int prev)
        {
            int next = -1;
            foreach (int x in links[v])
            {
                if (x != prev)
                {
                    next = x;
                }
            }

            return next;
        }

        var hash = new bool[num];
        for (int start = 0; start < num; start++)
        {
            if (hash[start] || links[start].Count != 2)
            {
                continue;
            }

            var q = new List<int> { start };
            hash[start] = true;
            int v = start;
            int prevV = -1;
            bool isLoop = false;
            while (links[v].Count == 2)
            {
                int nextV = NextAlong(v, prevV);
                if (hash[nextV])
                {
                    isLoop = true;
                    break;
                }

                if (links[nextV].Count == 2)
                {
                    hash[nextV] = true;
                }

                q.Add(nextV);
                prevV = v;
                v = nextV;
            }

            if (!isLoop && q.Count >= 2)
            {
                var q1 = new List<int>();
                v = start;
                prevV = q[1];
                while (links[v].Count == 2)
                {
                    int nextV = NextAlong(v, prevV);
                    if (hash[nextV])
                    {
                        isLoop = true;
                        break;
                    }

                    if (links[nextV].Count == 2)
                    {
                        hash[nextV] = true;
                    }

                    q1.Add(nextV);
                    prevV = v;
                    v = nextV;
                }

                q1.Reverse();
                q1.AddRange(q);
                q = q1;
            }

            if (q.Count < 3)
            {
                continue;
            }

            if (isLoop)
            {
                q.Add(q[0]);
            }

            int m = q.Count;
            var o = new Vector3[m];
            var newO = new Vector3[m];
            var sc = new double[m];
            for (int i = 0; i < m; i++)
            {
                if (toOriginal[q[i]].Count == 0)
                {
                    continue;
                }

                o[i] = grid.Anchor(toOriginal[q[i]][0]);
                sc[i] = 1.0;
                newO[i] = o[i];
            }

            if (isLoop)
            {
                for (int i = 0; i < m; i++)
                {
                    Vector3 dir = (o[(i + 1) % m] - o[(i + m - 1) % m]).TryNormalize(out Vector3 u) ? u : Vector3.Zero;
                    foreach (int ind in toOriginal[q[i]])
                    {
                        constraints[ind] = (o[i], dir);
                    }
                }
            }
            else
            {
                for (int i = 0; i < m; i++)
                {
                    Vector3 dir = Vector3.Zero;
                    if (i != 0 && i + 1 != m)
                    {
                        dir = (o[i + 1] - o[i - 1]).TryNormalize(out Vector3 u) ? u : Vector3.Zero;
                    }
                    else if (links[q[i]].Count == 1)
                    {
                        dir = i == 0
                            ? ((o[i + 1] - o[i]).TryNormalize(out Vector3 u1) ? u1 : Vector3.Zero)
                            : ((o[i] - o[i - 1]).TryNormalize(out Vector3 u2) ? u2 : Vector3.Zero);
                    }

                    foreach (int ind in toOriginal[q[i]])
                    {
                        constraints[ind] = (o[i], dir);
                    }
                }
            }

            double len = 0.0, scale = 0.0;
            for (int i = 0; i < m - 1; i++)
            {
                len += (o[i + 1] - o[i]).Length;
                scale += sc[i];
            }

            int nextM = m - 1;
            double leftNorm = len * sc[0] / scale;
            int currentV = 0;
            double currentNorm = (o[1] - o[0]).Length;
            for (int i = 1; i < nextM; i++)
            {
                while (leftNorm >= currentNorm)
                {
                    leftNorm -= currentNorm;
                    currentV += 1;
                    currentNorm = (o[currentV + 1] - o[currentV]).Length;
                }

                newO[i] = ((o[currentV + 1] * leftNorm) + (o[currentV] * (currentNorm - leftNorm))) / currentNorm;
                o[currentV] = newO[i];
                currentNorm -= leftNorm;
                leftNorm = len * sc[currentV] / scale;
            }

            for (int i = 0; i < m; i++)
            {
                foreach (int vv in toOriginal[q[i]])
                {
                    grid.SetAnchor(vv, newO[i]);
                }
            }
        }

        return constraints;
    }

    private static long Sorted(int a, int b) => ((long)System.Math.Min(a, b) << 32) | (uint)System.Math.Max(a, b);
}
