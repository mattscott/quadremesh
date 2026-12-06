using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Extraction;
using Quadremesh.Core.Math;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// Port of QuadriFlow's <c>Optimizer::optimize_positions_fixed</c> (optimizer.cpp:967), the post-solve
/// position pass that runs after the integer flow + subdivide/FixFlip and before quad extraction.
/// </summary>
/// <remarks>
/// After the integer solve every field edge carries an integer lattice offset. Field vertices joined by
/// zero-offset edges are the same output lattice point; this pass groups them and re-solves each group's
/// position (two tangent coordinates in its representative vertex's frame) by sparse least squares so that,
/// across every field edge, the 3D offset between the two groups equals the edge's integer offset times the
/// lattice scale. The result is written back as every vertex's anchor, so the extractor's averaged quad
/// corners are consistent with the integer grid instead of being the raw (pre-solve) position field. The
/// previous port skipped this stage and only closest-point-projected the extracted corners, which is what
/// bevelled creases and thin features (plan 04 F1, plan 07 D10).
/// QuadriFlow solves the system with a direct sparse factorisation; this uses preconditioned conjugate
/// gradient from the current positions, which reaches the same minimiser (the system is symmetric positive
/// semi-definite) and leaves any unpinned global shift at its current value.
/// </remarks>
internal static class FaithfulPositionsFixed
{
    /// <summary>Runs the pass on <paramref name="grid"/>, updating every vertex anchor in place.</summary>
    /// <param name="grid">The subdivided, flip-fixed integer grid mesh.</param>
    /// <param name="sharpVertices">Field vertices on crease dedges (QuadriFlow's <c>sharp_vertices</c>); empty without -sharp.</param>
    /// <param name="sharpConstraints">Per-vertex crease constraints from <see cref="FaithfulPositionsSharp"/> (position,
    /// direction; zero direction = fixed point). Null or empty for the plain -mcf pipeline.</param>
    public static void Optimize(
        IntegerGridMesh grid, IReadOnlyCollection<int>? sharpVertices = null,
        IReadOnlyDictionary<int, (Vector3 Pos, Vector3 Dir)>? sharpConstraints = null)
    {
        ArgumentNullException.ThrowIfNull(grid);
        sharpVertices ??= Array.Empty<int>();
        sharpConstraints ??= new Dictionary<int, (Vector3, Vector3)>();
        int nv = grid.VertexCount;

        // Group vertices joined by zero-offset edges (DisajointTree + BuildCompactParent).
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

        var compact = new int[nv];
        var rootIndex = new Dictionary<int, int>();
        for (int v = 0; v < nv; v++)
        {
            int root = tree.Find(v);
            if (!rootIndex.TryGetValue(root, out int idx))
            {
                idx = rootIndex.Count;
                rootIndex[root] = idx;
            }

            compact[v] = idx;
        }

        int num = rootIndex.Count;

        // Group centroid of the anchors, and its most descriptive vertex (closest field vertex).
        var groupPos = new Vector3[num];
        var count = new int[num];
        for (int v = 0; v < nv; v++)
        {
            groupPos[compact[v]] += grid.Anchor(v);
            count[compact[v]]++;
        }

        for (int i = 0; i < num; i++)
        {
            if (count[i] > 0)
            {
                groupPos[i] /= count[i];
            }
        }

        var rep = new int[num];
        var repDist = new double[num];
        Array.Fill(rep, -1);
        Array.Fill(repDist, double.MaxValue);
        for (int v = 0; v < nv; v++)
        {
            int p = compact[v];
            double dist = Vector3.DistanceSquared(groupPos[p], grid.Position(v));
            if (dist < repDist[p])
            {
                repDist[p] = dist;
                rep[p] = v;
            }
        }

        // Crease vertices pin their group to their own anchor, and (as in the reference) their surface position
        // becomes that anchor for every later stage.
        foreach (int v in sharpVertices)
        {
            groupPos[compact[v]] = grid.Anchor(v);
            rep[compact[v]] = v;
            grid.SetPosition(v, grid.Anchor(v));
        }

        var origin = new Vector3[nv];
        for (int v = 0; v < nv; v++)
        {
            origin[v] = grid.Position(v);
        }

        // Ideal group-to-group offsets, averaged over every field edge between the two groups.
        var ideal = new Dictionary<int, (int Count, Vector3 Sum)>[num];
        for (int i = 0; i < num; i++)
        {
            ideal[i] = new Dictionary<int, (int, Vector3)>();
        }

        for (int e = 0; e < grid.EdgeCount; e++)
        {
            (int v1, int v2) = grid.EdgeValue(e);
            int p1 = compact[v1];
            int p2 = compact[v2];
            int r1 = rep[p1];
            int r2 = rep[p2];
            Vector3 c = LatticeOffset(grid, v1, v2, grid.EdgeDiff(e)) + origin[r1] - origin[r2];
            ideal[p1][p2] = ideal[p1].TryGetValue(p2, out (int Count, Vector3 Sum) acc) ? (acc.Count + 1, acc.Sum + c) : (1, c);
        }

        // Normal equations over two tangent unknowns per group: x[2p] along q, x[2p+1] along n×q.
        var system = new SparseSymmetricSolver(num * 2);
        var rhs = new double[num * 2];
        for (int m = 0; m < num; m++)
        {
            int v1 = rep[m];
            foreach ((int other, (int cnt, Vector3 sum)) in ideal[m])
            {
                int v2 = rep[other];
                Vector3 q1 = Frame(grid, v1, sharpConstraints);
                Vector3 q2 = Frame(grid, v2, sharpConstraints);
                Vector3 q1y = Vector3.Cross(grid.Normal(v1), q1);
                Vector3 q2y = Vector3.Cross(grid.Normal(v2), q2);
                Vector3[] w = { q2, q2y, -q1, -q1y };
                int[] vid = { other * 2, (other * 2) + 1, m * 2, (m * 2) + 1 };
                Vector3 dis = sum / cnt;
                for (int i = 0; i < 4; i++)
                {
                    for (int j = 0; j < 4; j++)
                    {
                        system.Add(vid[i], vid[j], Vector3.Dot(w[i], w[j]));
                    }

                    rhs[vid[i]] += Vector3.Dot(w[i], dis);
                }
            }
        }

        // Current positions as the starting point (and the values of fixed dimensions).
        var x = new double[num * 2];
        var fixedDim = new bool[num * 2];
        for (int i = 0; i < num; i++)
        {
            int p = rep[i];
            Vector3 q = grid.Orientation(p);
            if (sharpConstraints.TryGetValue(p, out (Vector3 Pos, Vector3 Dir) sc))
            {
                fixedDim[(i * 2) + 1] = true;
                if (sc.Dir.LengthSquared > 0.0)
                {
                    q = sc.Dir;
                }
                else
                {
                    fixedDim[i * 2] = true;
                }
            }

            Vector3 qy = Vector3.Cross(grid.Normal(p), q);
            x[i * 2] = Vector3.Dot(groupPos[i] - origin[p], q);
            x[(i * 2) + 1] = Vector3.Dot(groupPos[i] - origin[p], qy);
        }

        // Eliminate fixed dimensions (crease constraints) exactly as the reference does.
        for (int i = 0; i < num * 2; i++)
        {
            Dictionary<int, double> row = system.Row(i);
            if (fixedDim[i])
            {
                rhs[i] = x[i];
                row.Clear();
                row[i] = 1.0;
                continue;
            }

            foreach (int j in row.Keys.Where(k => fixedDim[k]).ToList())
            {
                rhs[i] -= row[j] * x[j];
                row.Remove(j);
            }
        }

        for (int i = 0; i < num * 2; i++)
        {
            if (system.Row(i).Count == 0)
            {
                system.Row(i)[i] = 1.0;
            }
        }

        var solved = (double[])x.Clone();
        system.Solve(rhs, solved);
        for (int i = 0; i < x.Length; i++)
        {
            if (!double.IsNaN(solved[i]))
            {
                x[i] = solved[i];
            }
        }

        for (int v = 0; v < nv; v++)
        {
            int p = compact[v];
            int c = rep[p];
            Vector3 q = grid.Orientation(c);
            if (fixedDim[(p * 2) + 1] && sharpConstraints.TryGetValue(c, out (Vector3 Pos, Vector3 Dir) sc) && sc.Dir.LengthSquared > 0.0)
            {
                q = sc.Dir;
            }

            Vector3 qy = Vector3.Cross(grid.Normal(c), q);
            grid.SetAnchor(v, origin[c] + (q * x[p * 2]) + (qy * x[(p * 2) + 1]));
        }
    }

    /// <summary>
    /// The 3D lattice offset an edge's integer difference stands for, in the averaged frame of its endpoints
    /// (the <c>qd_x</c>/<c>qd_y</c> construction shared by optimize_positions_fixed and _dynamic).
    /// </summary>
    internal static Vector3 LatticeOffset(IntegerGridMesh grid, int v1, int v2, Vec2i diff)
    {
        Vector3 q1 = grid.Orientation(v1);
        Vector3 q2 = grid.Orientation(v2);
        Vector3 n1 = grid.Normal(v1);
        Vector3 n2 = grid.Normal(v2);
        Vector3 q1y = Vector3.Cross(n1, q1);
        Vector3 q2y = Vector3.Cross(n2, q2);
        (int first, int second) = FaithfulOrientation.CompatIndex(q1, n1, q2, n2);
        int rankDiff = (second + 4 - first) % 4;
        double s1 = grid.VertexScale(v1);
        double s2 = grid.VertexScale(v2);
        Vector3 qdX = (FaithfulIntegerSolve.Rotate90By(q2, n2, rankDiff) + q1) * 0.5;
        Vector3 qdY = (FaithfulIntegerSolve.Rotate90By(q2y, n2, rankDiff) + q1y) * 0.5;
        double scale = 0.5 * (s1 + s2);
        return (qdX * (diff.X * scale)) + (qdY * (diff.Y * scale));
    }

    private static Vector3 Frame(IntegerGridMesh grid, int v, IReadOnlyDictionary<int, (Vector3 Pos, Vector3 Dir)> sharp) =>
        sharp.TryGetValue(v, out (Vector3 Pos, Vector3 Dir) sc) && sc.Dir.LengthSquared > 0.0 ? sc.Dir : grid.Orientation(v);
}
