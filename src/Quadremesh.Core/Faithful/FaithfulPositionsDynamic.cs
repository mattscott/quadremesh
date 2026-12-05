using Quadremesh.Core.Extraction;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// Port of QuadriFlow's final geometry pass: the target-offset construction at the end of
/// <c>Parametrizer::ComputeIndexMap</c> (parametrizer.cpp) plus <c>Optimizer::optimize_positions_dynamic</c>
/// (optimizer.cpp:376). It replaces the previous closest-point projection of the extracted quad corners.
/// </summary>
/// <remarks>
/// Every quad edge gets a target 3D offset taken from the integer solution: the averaged lattice step of the
/// field edges whose endpoints map one-to-one onto the quad edge's endpoints (edges around flipped field faces
/// are discarded; unobserved edges are interpolated around each vertex by angle and length). Each quad vertex is
/// anchored to its nearest field vertex — found from its own field members, then by walking the field mesh as it
/// moves, rotating its edge targets into the new tangent frame — and ten least-squares rounds solve every quad
/// vertex's tangent position so all quad edges match their targets. The last round finishes with five
/// tangential smoothing passes over irregular and uncertain vertices. Faces of any size are supported (the
/// cleanup can leave the odd triangle); QuadriFlow assumes pure quads.
/// </remarks>
internal static class FaithfulPositionsDynamic
{
    private const int MaxIterations = 10;

    /// <summary>Returns <paramref name="quads"/> with optimised vertex positions (same topology, same frame).</summary>
    /// <param name="quads">Extracted, cleaned quad mesh in the field's (normalised) frame.</param>
    /// <param name="vset">Per quad vertex, the field vertices merged into it.</param>
    /// <param name="grid">The integer grid mesh the quads were extracted from.</param>
    /// <param name="sharpConstraints">Crease constraints per field vertex (from <see cref="FaithfulPositionsSharp"/>);
    /// null or empty without -sharp.</param>
    public static QuadMesh Optimize(
        QuadMesh quads, int[][] vset, IntegerGridMesh grid,
        IReadOnlyDictionary<int, (Vector3 Pos, Vector3 Dir)>? sharpConstraints = null)
    {
        ArgumentNullException.ThrowIfNull(quads);
        ArgumentNullException.ThrowIfNull(vset);
        ArgumentNullException.ThrowIfNull(grid);
        int nv = quads.VertexCount;
        int nf = quads.FaceCount;

        // --- Polygon dedge structure: dedge d = faceStart[f] + j runs face[j] -> face[j+1].
        var faceStart = new int[nf + 1];
        for (int f = 0; f < nf; f++)
        {
            faceStart[f + 1] = faceStart[f] + quads.FaceSize(f);
        }

        int nd = faceStart[nf];
        var dedgeFace = new int[nd];
        var src = new int[nd];
        var dst = new int[nd];
        for (int f = 0; f < nf; f++)
        {
            ReadOnlySpan<int> face = quads.Face(f);
            for (int j = 0; j < face.Length; j++)
            {
                int d = faceStart[f] + j;
                dedgeFace[d] = f;
                src[d] = face[j];
                dst[d] = face[(j + 1) % face.Length];
            }
        }

        int Next(int d) => faceStart[dedgeFace[d]] + ((d - faceStart[dedgeFace[d]] + 1) % (faceStart[dedgeFace[d] + 1] - faceStart[dedgeFace[d]]));
        int Prev(int d)
        {
            int f = dedgeFace[d];
            int k = faceStart[f + 1] - faceStart[f];
            return faceStart[f] + ((d - faceStart[f] + k - 1) % k);
        }

        var o2e = new Dictionary<long, int>(PackedEdgeComparer.Instance);
        for (int d = 0; d < nd; d++)
        {
            o2e[Key(src[d], dst[d])] = d;
        }

        var e2e = new int[nd];
        var v2e = new int[nv];
        Array.Fill(v2e, -1);
        for (int d = 0; d < nd; d++)
        {
            e2e[d] = o2e.TryGetValue(Key(dst[d], src[d]), out int twin) ? twin : -1;
            if (v2e[src[d]] == -1)
            {
                v2e[src[d]] = d;
            }
        }

        // --- Target offsets from the integer solution (ComputeIndexMap tail).
        var v2o = new List<int>?[grid.VertexCount];
        for (int i = 0; i < nv; i++)
        {
            foreach (int v in vset[i])
            {
                (v2o[v] ??= new List<int>(1)).Add(i);
            }
        }

        var diffs = new Vector3[nd];
        var diffCount = new int[nd];
        for (int f = 0; f < grid.FaceCount; f++)
        {
            for (int j = 0; j < 3; j++)
            {
                int v1 = grid.FaceCorner(f, j);
                int v2 = grid.FaceCorner(f, (j + 1) % 3);
                int e = grid.FaceEdgeId(f, j);
                if (v1 != grid.EdgeValue(e).X)
                {
                    continue;
                }

                Vec2i diff = grid.EdgeDiff(e);
                if (System.Math.Abs(diff.X) + System.Math.Abs(diff.Y) != 1)
                {
                    continue;
                }

                List<int>? o1s = v2o[v1];
                List<int>? o2s = v2o[v2];
                if (o1s is null || o2s is null || o1s.Count > 1 || o2s.Count > 1)
                {
                    continue;
                }

                int o1 = o1s[0];
                int o2 = o2s[0];
                if (!o2e.TryGetValue(Key(o1, o2), out int de))
                {
                    continue;
                }

                Vector3 c = FaithfulPositionsFixed.LatticeOffset(grid, v1, v2, diff);
                diffCount[de]++;
                diffs[de] += c;
                if (o2e.TryGetValue(Key(o2, o1), out int re))
                {
                    diffCount[re]++;
                    diffs[re] -= c;
                }
            }
        }

        // Discard targets around flipped field faces.
        for (int f = 0; f < grid.FaceCount; f++)
        {
            if (grid.FaceArea(f) >= 0)
            {
                continue;
            }

            for (int j = 0; j < 3; j++)
            {
                List<int>? o1s = v2o[grid.FaceCorner(f, j)];
                List<int>? o2s = v2o[grid.FaceCorner(f, (j + 1) % 3)];
                if (o1s is null || o2s is null)
                {
                    continue;
                }

                foreach (int o1 in o1s)
                {
                    foreach (int o2 in o2s)
                    {
                        if (o2e.TryGetValue(Key(o1, o2), out int de))
                        {
                            diffCount[de] = 0;
                            diffs[de] = Vector3.Zero;
                        }
                    }
                }
            }
        }

        for (int d = 0; d < nd; d++)
        {
            if (diffCount[d] != 0)
            {
                diffs[d] /= diffCount[d];
                diffCount[d] = 1;
            }
        }

        // --- Crease constraints per quad vertex (ComputeIndexMap: sharp_o / compact_sharp_constraints). A corner
        // (zero direction) wins over a crease-line constraint once set, as in the reference.
        var o = (Vector3[])quads.Positions.Clone();
        var sharpO = new bool[nv];
        var compactSharp = new Dictionary<int, (Vector3 Pos, Vector3 Dir)>();
        if (sharpConstraints is { Count: > 0 })
        {
            for (int i = 0; i < nv; i++)
            {
                foreach (int p in vset[i])
                {
                    if (!sharpConstraints.TryGetValue(p, out (Vector3 Pos, Vector3 Dir) sc))
                    {
                        continue;
                    }

                    sharpO[i] = true;
                    if (!compactSharp.TryGetValue(i, out (Vector3 Pos, Vector3 Dir) cur) || cur.Dir.LengthSquared != 0.0)
                    {
                        o[i] = grid.Anchor(p);
                        compactSharp[i] = (o[i], sc.Dir);
                    }
                }
            }
        }

        // --- optimize_positions_dynamic.
        var uncertain = new HashSet<int>();
        for (int d = 0; d < nd; d++)
        {
            if (diffCount[d] == 0)
            {
                uncertain.Add(src[d]);
                uncertain.Add(dst[d]);
            }
        }

        var adj = new List<int>[grid.VertexCount];
        for (int v = 0; v < grid.VertexCount; v++)
        {
            adj[v] = new List<int>();
        }

        for (int f = 0; f < grid.FaceCount; f++)
        {
            for (int j = 0; j < 3; j++)
            {
                adj[grid.FaceCorner(f, j)].Add(grid.FaceCorner(f, (j + 1) % 3));
            }
        }

        // One-ring of each quad vertex: neighbours (links) and the outgoing dedges to them, in order.
        var links = new List<int>[nv];
        var dedges = new List<int>[nv];
        for (int i = 0; i < nv; i++)
        {
            links[i] = new List<int>();
            dedges[i] = new List<int>();
            int d0 = v2e[i];
            if (d0 == -1)
            {
                continue;
            }

            // Fan rotations are bounded by the dedge count: a pinched (non-manifold) fan, which crease locks can
            // leave behind, may never return to its start.
            int d = d0;
            int spin = 0;
            do
            {
                links[i].Add(dst[d]);
                dedges[i].Add(d);
                d = e2e[Prev(d)];
            }
            while (d != -1 && d != d0 && ++spin < nd);
            if (d == -1)
            {
                d = d0;
                int back = 0;
                while (++back < nd)
                {
                    d = e2e[d];
                    if (d == -1)
                    {
                        break;
                    }

                    d = Next(d);
                    links[i].Insert(0, dst[d]);
                    dedges[i].Insert(0, d);
                }
            }
        }

        var vind = new int[nv];
        Array.Fill(vind, -1);
        double cos10 = System.Math.Cos(10.0 / 180.0 * 3.141592654);

        void FindNearest()
        {
            for (int i = 0; i < nv; i++)
            {
                if (vind[i] == -1)
                {
                    double minDis = 1e30;
                    int minInd = -1;
                    foreach (int v in vset[i])
                    {
                        double dis = Vector3.DistanceSquared(grid.Position(v), o[i]);
                        if (dis < minDis)
                        {
                            minDis = dis;
                            minInd = v;
                        }
                    }

                    if (minInd > -1)
                    {
                        vind[i] = minInd;
                        Vector3 n0 = grid.Normal(minInd);
                        o[i] -= n0 * Vector3.Dot(o[i] - grid.Position(minInd), n0);
                    }
                }
                else
                {
                    int current = vind[i];
                    Vector3 n = grid.Normal(current);
                    double currentDis = Vector3.DistanceSquared(o[i], grid.Position(current));
                    while (true)
                    {
                        int nextV = -1;
                        foreach (int v in adj[current])
                        {
                            if (Vector3.Dot(grid.Normal(v), n) < cos10)
                            {
                                continue;
                            }

                            double dis = Vector3.DistanceSquared(o[i], grid.Position(v));
                            if (dis < currentDis)
                            {
                                currentDis = dis;
                                nextV = v;
                            }
                        }

                        if (nextV == -1)
                        {
                            break;
                        }

                        // Rotate this vertex's edge targets into the new tangent frame. QuadriFlow builds the
                        // rotation from an axis it never normalises (axis.normalized() discards its result);
                        // that is reproduced here so the output matches the reference.
                        Vector3 n1 = grid.Normal(current);
                        Vector3 n2 = grid.Normal(nextV);
                        Vector3 axis = Vector3.Cross(n1, n2);
                        double angle = System.Math.Atan2(axis.Length, Vector3.Dot(n1, n2));
                        foreach (int e in dedges[i])
                        {
                            diffs[e] = RotateEigenAngleAxis(diffs[e], angle, axis);
                        }

                        current = nextV;
                    }

                    vind[i] = current;
                }
            }
        }

        void ComputeDistance()
        {
            var unobserved = new HashSet<int>();
            for (int d = 0; d < nd; d++)
            {
                if (diffCount[d] == 0)
                {
                    unobserved.Add(src[d]);
                }
            }

            while (true)
            {
                bool update = false;
                var observed = new HashSet<int>();
                foreach (int p in unobserved.OrderBy(x => x))
                {
                    List<int> edges = dedges[p];
                    var observations = new int[edges.Count];
                    int count = 0;
                    for (int k = 0; k < edges.Count; k++)
                    {
                        if (diffCount[edges[k]] != 0)
                        {
                            count++;
                            observations[k] = 1;
                        }
                    }

                    if (count <= 1)
                    {
                        continue;
                    }

                    update = true;
                    observed.Add(p);
                    for (int i = 0; i < observations.Length; i++)
                    {
                        if (observations[i] == 1)
                        {
                            continue;
                        }

                        var interp = new LinkedList<int>();
                        int j = i;
                        while (observations[j] == 0)
                        {
                            interp.AddFirst(j);
                            j -= 1;
                            if (j < 0)
                            {
                                j = edges.Count - 1;
                            }
                        }

                        j = (i + 1) % edges.Count;
                        while (observations[j] == 0)
                        {
                            interp.AddLast(j);
                            j += 1;
                            if (j == edges.Count)
                            {
                                j = 0;
                            }
                        }

                        Vector3 dl = diffs[edges[(interp.First!.Value + edges.Count - 1) % edges.Count]];
                        double lenl = dl.Length;
                        Vector3 dr = diffs[edges[(interp.Last!.Value + 1) % edges.Count]];
                        double lenr = dr.Length;
                        dl /= lenl;
                        dr /= lenr;
                        Vector3 cr = Vector3.Cross(dl, dr);
                        Vector3 nn = cr.TryNormalize(out Vector3 un) ? un : Vector3.Zero;
                        double ang = System.Math.Atan2(cr.Length, Vector3.Dot(dl, dr));
                        if (ang < 0)
                        {
                            ang += 2 * 3.141592654;
                        }

                        Vector3 nc = grid.Normal(vind[p]);
                        if (Vector3.Dot(nn, nc) < 0)
                        {
                            ang = (2 * 3.141592654) - ang;
                        }

                        double step = (lenr - lenl) / (interp.Count + 1);
                        ang /= interp.Count + 1;
                        Vector3 dlp = Vector3.Cross(nc, dl).TryNormalize(out Vector3 u2) ? u2 : Vector3.Zero;
                        int t = 0;
                        foreach (int q in interp)
                        {
                            t += 1;
                            observations[q] = 1;
                            double ad = ang * t;
                            int e = edges[q];
                            int re = e2e[e];
                            diffCount[e] = 2;
                            diffs[e] = ((dl * System.Math.Cos(ad)) + (dlp * System.Math.Sin(ad))) * (lenl + (step * t));
                            if (re != -1)
                            {
                                diffCount[re] = 2;
                                diffs[re] = -diffs[e];
                            }
                        }
                    }
                }

                if (!update)
                {
                    break;
                }

                foreach (int p in observed)
                {
                    unobserved.Remove(p);
                }
            }
        }

        for (int iter = 0; iter < MaxIterations; iter++)
        {
            FindNearest();
            ComputeDistance();

            var qc = new Vector3[nv];
            var nc = new Vector3[nv];
            var vc = new Vector3[nv];
            var x = new double[nv * 2];
            var fixedDim = new bool[nv * 2];
            foreach ((int i, (Vector3 _, Vector3 dir)) in compactSharp)
            {
                fixedDim[(i * 2) + 1] = true;
                if (dir.Length < 0.5)
                {
                    fixedDim[i * 2] = true;
                }
            }

            for (int i = 0; i < nv; i++)
            {
                int vi = vind[i] >= 0 ? vind[i] : 0;
                qc[i] = grid.Orientation(vi);
                nc[i] = grid.Normal(vi);
                vc[i] = vind[i] >= 0 ? grid.Position(vi) : o[i];
                if (fixedDim[(i * 2) + 1] && !fixedDim[i * 2])
                {
                    qc[i] = compactSharp[i].Dir;
                    vc[i] = compactSharp[i].Pos;
                }

                Vector3 qy = Vector3.Cross(nc[i], qc[i]);
                x[i * 2] = Vector3.Dot(o[i] - vc[i], qc[i]);
                x[(i * 2) + 1] = Vector3.Dot(o[i] - vc[i], qy);
            }

            var system = new SparseSymmetricSolver(nv * 2);
            var b = new double[nv * 2];
            for (int i = 0; i < nv; i++)
            {
                Vector3 qx = qc[i];
                Vector3 qy = Vector3.Cross(nc[i], qx);
                for (int k = 0; k < links[i].Count; k++)
                {
                    int j = links[i][k];
                    if (!o2e.TryGetValue(Key(i, j), out int de))
                    {
                        continue;
                    }

                    Vector3 qx2 = qc[j];
                    Vector3 qy2 = Vector3.Cross(nc[j], qx2);
                    Vector3 c = diffs[de] - (vc[j] - vc[i]);
                    Vector3[] w = { qx2, qy2, -qx, -qy };
                    int[] vid = { j * 2, (j * 2) + 1, i * 2, (i * 2) + 1 };
                    for (int ii = 0; ii < 4; ii++)
                    {
                        for (int jj = 0; jj < 4; jj++)
                        {
                            system.Add(vid[ii], vid[jj], Vector3.Dot(w[ii], w[jj]));
                        }

                        b[vid[ii]] += Vector3.Dot(w[ii], c);
                    }
                }
            }

            for (int i = 0; i < nv * 2; i++)
            {
                Dictionary<int, double> row = system.Row(i);
                if (row.Count == 0)
                {
                    row[i] = 1.0;
                    b[i] = x[i];
                }

                if (fixedDim[i])
                {
                    b[i] = x[i];
                    row.Clear();
                    row[i] = 1.0;
                }
                else
                {
                    foreach (int j in row.Keys.Where(k => fixedDim[k]).ToList())
                    {
                        b[i] -= row[j] * x[j];
                        row.Remove(j);
                    }
                }
            }

            var solved = (double[])x.Clone();
            system.Solve(b, solved);
            for (int i = 0; i < nv; i++)
            {
                Vector3 qy = Vector3.Cross(nc[i], qc[i]);
                double sx = double.IsNaN(solved[i * 2]) ? x[i * 2] : solved[i * 2];
                double sy = double.IsNaN(solved[(i * 2) + 1]) ? x[(i * 2) + 1] : solved[(i * 2) + 1];
                o[i] = vc[i] + (qc[i] * sx) + (qy * sy);
            }

            if (iter + 1 == MaxIterations)
            {
                for (int pass = 0; pass < 5; pass++)
                {
                    for (int i = 0; i < nv; i++)
                    {
                        if (sharpO[i] || dedges[i].Count == 0 || (dedges[i].Count == 4 && !uncertain.Contains(i)))
                        {
                            continue;
                        }

                        Vector3 n = Vector3.Zero;
                        Vector3 sum = Vector3.Zero;
                        Vector3 v0 = o[i];
                        foreach (int e in dedges[i])
                        {
                            Vector3 v1 = o[dst[e]];
                            Vector3 v2 = o[src[Prev(e)]];
                            n += Vector3.Cross(v1 - v0, v2 - v0);
                            sum += v1;
                        }

                        if (!n.TryNormalize(out Vector3 un))
                        {
                            continue;
                        }

                        Vector3 offset = (sum / dedges[i].Count) - v0;
                        offset -= un * Vector3.Dot(offset, un);
                        o[i] += offset;
                    }
                }
            }
        }

        var faces = new int[nf][];
        for (int f = 0; f < nf; f++)
        {
            faces[f] = quads.Face(f).ToArray();
        }

        return new QuadMesh(o, faces);
    }

    /// <summary>
    /// Eigen's AngleAxis::toRotationMatrix applied to <paramref name="v"/>, with the axis used as given (not
    /// normalised), exactly as QuadriFlow calls it.
    /// </summary>
    private static Vector3 RotateEigenAngleAxis(Vector3 v, double angle, Vector3 axis)
    {
        double s = System.Math.Sin(angle);
        double c = System.Math.Cos(angle);
        Vector3 sinAxis = axis * s;
        Vector3 cos1Axis = axis * (1.0 - c);
        double r01 = (cos1Axis.X * axis.Y) - sinAxis.Z;
        double r10 = (cos1Axis.X * axis.Y) + sinAxis.Z;
        double r02 = (cos1Axis.X * axis.Z) + sinAxis.Y;
        double r20 = (cos1Axis.X * axis.Z) - sinAxis.Y;
        double r12 = (cos1Axis.Y * axis.Z) - sinAxis.X;
        double r21 = (cos1Axis.Y * axis.Z) + sinAxis.X;
        double r00 = (cos1Axis.X * axis.X) + c;
        double r11 = (cos1Axis.Y * axis.Y) + c;
        double r22 = (cos1Axis.Z * axis.Z) + c;
        return new Vector3(
            (r00 * v.X) + (r01 * v.Y) + (r02 * v.Z),
            (r10 * v.X) + (r11 * v.Y) + (r12 * v.Z),
            (r20 * v.X) + (r21 * v.Y) + (r22 * v.Z));
    }

    private static long Key(int a, int b) => ((long)a << 32) | (uint)b;
}
