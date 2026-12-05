using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// Protects sheets thinner than a quad (cloth flaps, capes, fins) by cutting each one open along its rim, so its front
/// and back are remeshed as two separate surfaces, and zipping the rims back together afterwards.
/// </summary>
/// <remarks>
/// <para>Why: the integer-grid solve cannot resolve a surface that folds back on itself within one lattice step. The
/// hierarchy and the position field average the front and back of such a sheet through its rim, their lattice points
/// round together, and whole flaps are dropped or torn at extraction. Reference QuadriFlow does the same; the ablation
/// on generated characters showed no pipeline switch fixes it, and results swing chaotically between runs. Once the
/// sheet is cut along the rim, the front and back are no longer neighbours anywhere on the field mesh, so nothing can
/// merge them; the rim becomes an open boundary, which the boundary mode aligns quads to (crisp outlines).</para>
/// <para>Detection (<see cref="Cut"/>): a triangle is "thin" when the ray along its inward normal hits an opposite-facing
/// triangle within <see cref="ThinRatio"/> lattice steps. Connected thin regions of a few quads' area are sheets. Each
/// sheet is split into its two faces by the sign of the triangle normal against the sheet's axis (the dominant normal
/// direction, averaged over a lattice step in space, consistently signed across the sheet), so the cut runs along the
/// middle of the rim even when the rim is rounded. Small same-side islands are absorbed (noise).</para>
/// <para>Zipping (<see cref="Zip"/>): the remeshed rims of the two faces lie on the same curve; their boundary vertices
/// are paired by mutual nearest neighbour across the cut and welded. Where the two faces got a different number of
/// rim vertices, the extra ones weld to their nearest partner, leaving a triangle.</para>
/// </remarks>
public static class FaithfulSheetCut
{
    /// <summary>Sheets thinner than this many lattice steps are cut.</summary>
    private static readonly double ThinRatio = EnvOr("QUADREMESH_SHEETCUT_THIN", 1.25);

    /// <summary>Share of the local normal spread along the dominant axis needed to count as a flat sheet (a tube —
    /// finger, strap — spreads its normals round a circle and stays below it).</summary>
    private static readonly double MinFlatness = EnvOr("QUADREMESH_SHEETCUT_FLAT", 0.6);

    /// <summary>Default smallest sheet (in quad areas) worth cutting. Small sheets (hair strands, ornaments, crown fins)
    /// are better left to the inflation pass: cutting them stretched a character's head; 60 keeps flaps, capes, skirt
    /// panels.</summary>
    public const double DefaultMinSheetQuads = 60.0;

    private static double EnvOr(string name, double fallback) =>
        double.TryParse(Environment.GetEnvironmentVariable(name), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out double v) ? v : fallback;

    /// <summary>A cut-open copy of the input plus what <see cref="Zip"/> needs to close it again.</summary>
    public sealed class CutResult
    {
        internal CutResult(TriangleMesh mesh, int[] side, (Vector3 A, Vector3 B)[] segments, int sheets)
        {
            Mesh = mesh;
            TriangleSide = side;
            Segments = segments;
            Sheets = sheets;
        }

        /// <summary>The input with every rim vertex duplicated per side (same triangles, same order).</summary>
        public TriangleMesh Mesh { get; }

        /// <summary>Per triangle: 2·sheet + face (0/1) for sheet triangles, -1 elsewhere.</summary>
        public int[] TriangleSide { get; }

        /// <summary>The cut edges (rim curves) in input coordinates.</summary>
        public (Vector3 A, Vector3 B)[] Segments { get; }

        /// <summary>Number of sheets cut.</summary>
        public int Sheets { get; }

        /// <summary>Number of cut edges.</summary>
        public int CutEdges => Segments.Length;
    }

    /// <summary>How far (in lattice steps) a remeshed rim vertex may sit from the cut curve and still be zipped: without
    /// boundary constraints each face's lattice stops up to about a step short of the true rim.</summary>
    private static readonly double ZipReach = EnvOr("QUADREMESH_SHEETCUT_ZIPREACH", 1.0);

    /// <summary>Detection counts from the last <see cref="Cut(TriangleMesh,double)"/> (diagnostics).</summary>
    public static string LastDiagnostics { get; private set; } = string.Empty;

    /// <summary>Welds refused by reason (collapse, repeated corner, same-direction edge, 3+ faces), cumulative.</summary>
    public static string LastGuardRejections { get; private set; } = string.Empty;

    /// <summary>Vertex pairs welded by the last <see cref="Zip"/>.</summary>
    public static int LastWelded { get; private set; }

    /// <summary>Faces left as triangles by the last <see cref="Zip"/>.</summary>
    public static int LastTriangles { get; private set; }

    /// <summary>Boundary edges remaining after the last <see cref="Zip"/>.</summary>
    public static int LastOpenBoundary { get; private set; }

    /// <summary>Lattice step for <paramref name="targetFaces"/> quads on <paramref name="mesh"/>.</summary>
    public static double LatticeStep(TriangleMesh mesh, int targetFaces)
    {
        double area = 0.0;
        for (int t = 0; t < mesh.Indices.Length / 3; t++)
        {
            (int a, int b, int c) = mesh.Triangle(t);
            area += 0.5 * Vector3.Cross(mesh.Positions[b] - mesh.Positions[a], mesh.Positions[c] - mesh.Positions[a]).Length;
        }

        return System.Math.Sqrt(area / System.Math.Max(1, targetFaces));
    }

    /// <summary>Cuts every sheet thinner than <see cref="ThinRatio"/> lattice steps open along its rim; null when there is
    /// none. Sheets smaller than <paramref name="minSheetQuads"/> quad areas are left whole.</summary>
    public static CutResult? Cut(TriangleMesh input, int targetFaces, double minSheetQuads = DefaultMinSheetQuads) =>
        Cut(input, LatticeStep(input, targetFaces), minSheetQuads);

    /// <summary><see cref="Cut(TriangleMesh,int,double)"/> with an explicit lattice step.</summary>
    public static CutResult? Cut(TriangleMesh input, double step, double minSheetQuads = DefaultMinSheetQuads)
    {
        ArgumentNullException.ThrowIfNull(input);
        Vector3[] v = input.Positions;
        int[] idx = input.Indices;
        int nt = idx.Length / 3;
        if (nt == 0 || step <= 0.0)
        {
            return null;
        }

        var n = new Vector3[nt];
        var area = new double[nt];
        var centroid = new Vector3[nt];
        for (int t = 0; t < nt; t++)
        {
            Vector3 a = v[idx[3 * t]], b = v[idx[(3 * t) + 1]], c = v[idx[(3 * t) + 2]];
            Vector3 fn = Vector3.Cross(b - a, c - a);
            area[t] = 0.5 * fn.Length;
            n[t] = fn.TryNormalize(out Vector3 u) ? u : Vector3.Zero;
            centroid[t] = (a + b + c) / 3.0;
        }

        int[] adj = TriangleAdjacency(idx, v.Length); // 3 per triangle, -1 = boundary / non-manifold

        // 1. thin triangles: inward ray meets an opposite-facing triangle within ThinRatio steps
        Bvh bvh = Bvh.Build(input);
        double eps = 1e-4 * step, reach = ThinRatio * step;
        var hit = new int[nt];
        Parallel.For(0, nt, t =>
        {
            hit[t] = -1;
            if (n[t].LengthSquared == 0.0)
            {
                return;
            }

            double d = bvh.Raycast(centroid[t] - (n[t] * eps), -n[t], out int h);
            if (d < reach && h >= 0 && Vector3.Dot(n[t], n[h]) < -0.5)
            {
                hit[t] = h;
            }
        });

        // 2. sheets: connected thin regions, joined with the regions their rays land in (a flat-sided slab's front and
        // back are separate regions, linked only through the rays); keep sheets of at least minSheetQuads quad areas
        int[] comp = Components(nt, adj, t => hit[t] >= 0, (t, u) => true);
        int nc = comp.Length == 0 ? 0 : comp.Max() + 1;
        var cparent = Enumerable.Range(0, nc).ToArray();
        int CFind(int x)
        {
            while (cparent[x] != x)
            {
                cparent[x] = cparent[cparent[x]];
                x = cparent[x];
            }

            return x;
        }

        var links = new Dictionary<long, int>(PackedEdgeComparer.Instance);
        for (int t = 0; t < nt; t++)
        {
            if (hit[t] >= 0 && comp[hit[t]] >= 0 && comp[hit[t]] != comp[t])
            {
                long key = EdgeKey(comp[t], comp[hit[t]]);
                links[key] = links.GetValueOrDefault(key) + 1;
            }
        }

        foreach ((long key, int count) in links)
        {
            if (count >= 3)
            {
                cparent[CFind((int)(key >> 32))] = CFind((int)(key & 0xffffffff));
            }
        }

        var sheet = new int[nt];
        var sheetArea = new Dictionary<int, double>();
        for (int t = 0; t < nt; t++)
        {
            sheet[t] = comp[t] >= 0 ? CFind(comp[t]) : -1;
            if (sheet[t] >= 0)
            {
                sheetArea[sheet[t]] = sheetArea.GetValueOrDefault(sheet[t]) + area[t];
            }
        }

        double minArea = minSheetQuads * step * step;
        for (int t = 0; t < nt; t++)
        {
            if (sheet[t] >= 0 && sheetArea[sheet[t]] < minArea)
            {
                sheet[t] = -1;
            }
        }

        // 3. sheet axis: dominant (unsigned) normal direction over a lattice step in space
        var cells = new Dictionary<(int, int, int), double[]>();
        (int, int, int) Key(Vector3 p) => ((int)System.Math.Floor(p.X / step), (int)System.Math.Floor(p.Y / step), (int)System.Math.Floor(p.Z / step));
        for (int t = 0; t < nt; t++)
        {
            if (sheet[t] < 0)
            {
                continue;
            }

            if (!cells.TryGetValue(Key(centroid[t]), out double[]? m))
            {
                m = new double[6];
                cells[Key(centroid[t])] = m;
            }

            AddOuter(m, n[t], area[t]);
        }

        var cellAxis = new Dictionary<(int, int, int), Vector3>();
        var cellFlat = new Dictionary<(int, int, int), bool>();
        foreach ((int x, int y, int z) in cells.Keys)
        {
            var m = new double[6];
            for (int dx = -1; dx <= 1; dx++)
            {
                for (int dy = -1; dy <= 1; dy++)
                {
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        if (cells.TryGetValue((x + dx, y + dy, z + dz), out double[]? c))
                        {
                            for (int k = 0; k < 6; k++)
                            {
                                m[k] += c[k];
                            }
                        }
                    }
                }
            }

            Vector3 ax = DominantAxis(m);
            cellAxis[(x, y, z)] = ax;
            double lambda = (m[0] * ax.X * ax.X) + (m[1] * ax.Y * ax.Y) + (m[2] * ax.Z * ax.Z)
                + (2.0 * ((m[3] * ax.X * ax.Y) + (m[4] * ax.X * ax.Z) + (m[5] * ax.Y * ax.Z)));
            cellFlat[(x, y, z)] = lambda >= MinFlatness * (m[0] + m[1] + m[2]);
        }

        for (int t = 0; t < nt; t++)
        {
            if (sheet[t] >= 0 && !cellFlat[Key(centroid[t])])
            {
                sheet[t] = -1; // tube-like (normals all round), not a sheet
            }
        }

        // consistent sign over each sheet (BFS over edges and rays), then the face = sign of the normal against the axis
        var axis = new Vector3[nt];
        var seen = new bool[nt];
        var queue = new Queue<int>();
        for (int s = 0; s < nt; s++)
        {
            if (sheet[s] < 0 || seen[s])
            {
                continue;
            }

            axis[s] = cellAxis[Key(centroid[s])];
            seen[s] = true;
            queue.Enqueue(s);
            while (queue.Count > 0)
            {
                int t = queue.Dequeue();
                for (int k = 0; k < 4; k++)
                {
                    int u = k < 3 ? adj[(3 * t) + k] : hit[t];
                    if (u < 0 || seen[u] || sheet[u] != sheet[t])
                    {
                        continue;
                    }

                    Vector3 au = cellAxis[Key(centroid[u])];
                    axis[u] = Vector3.Dot(au, axis[t]) < 0.0 ? -au : au;
                    seen[u] = true;
                    queue.Enqueue(u);
                }
            }
        }

        var face = new int[nt];
        for (int t = 0; t < nt; t++)
        {
            face[t] = sheet[t] >= 0 && Vector3.Dot(n[t], axis[t]) < 0.0 ? 1 : 0;
        }

        // 4. absorb small same-face islands (noise) into the surrounding face
        int[] island = Components(nt, adj, t => sheet[t] >= 0, (t, u) => sheet[t] == sheet[u] && face[t] == face[u]);
        var islandArea = new Dictionary<int, double>();
        for (int t = 0; t < nt; t++)
        {
            if (island[t] >= 0)
            {
                islandArea[island[t]] = islandArea.GetValueOrDefault(island[t]) + area[t];
            }
        }

        for (int t = 0; t < nt; t++)
        {
            if (island[t] >= 0 && islandArea[island[t]] < step * step)
            {
                face[t] = 1 - face[t];
            }
        }

        // a sheet with (almost) only one face is not two-sided: leave it alone
        var faceArea = new Dictionary<int, (double F0, double F1)>();
        for (int t = 0; t < nt; t++)
        {
            if (sheet[t] >= 0)
            {
                (double f0, double f1) = faceArea.GetValueOrDefault(sheet[t]);
                faceArea[sheet[t]] = face[t] == 0 ? (f0 + area[t], f1) : (f0, f1 + area[t]);
            }
        }

        var side = new int[nt];
        var sheetIds = new Dictionary<int, int>();
        for (int t = 0; t < nt; t++)
        {
            side[t] = -1;
            if (sheet[t] < 0)
            {
                continue;
            }

            (double f0, double f1) = faceArea[sheet[t]];
            if (System.Math.Min(f0, f1) < 0.15 * (f0 + f1))
            {
                continue;
            }

            if (!sheetIds.TryGetValue(sheet[t], out int id))
            {
                id = sheetIds.Count;
                sheetIds[sheet[t]] = id;
            }

            side[t] = (2 * id) + face[t];
        }

        // 5. grow both faces across the rim strip (triangles too steep to be "thin": a flat-sided or rounded rim) up to
        // ThinRatio steps; the rim is cut where the two faces meet
        var grown = (int[])side.Clone();
        var dist = new double[nt];
        Array.Fill(dist, double.PositiveInfinity);
        var heap = new PriorityQueue<int, double>();
        var seed = new int[nt];
        for (int t = 0; t < nt; t++)
        {
            seed[t] = t;
            if (side[t] >= 0)
            {
                dist[t] = 0.0;
                heap.Enqueue(t, 0.0);
            }
        }

        while (heap.TryDequeue(out int t, out double dt))
        {
            if (dt > dist[t])
            {
                continue;
            }

            for (int k = 0; k < 3; k++)
            {
                int u = adj[(3 * t) + k];
                if (u < 0 || side[u] >= 0)
                {
                    continue;
                }

                // straight-line distance to the face triangle the growth started from: hop sums overestimate badly
                // across the skinny triangles of a flat rim
                double du = (centroid[u] - centroid[seed[t]]).Length;
                if (du < dist[u] && du <= reach)
                {
                    dist[u] = du;
                    seed[u] = seed[t];
                    grown[u] = grown[t];
                    heap.Enqueue(u, du);
                }
            }
        }

        var cutEdge = new HashSet<long>(PackedEdgeComparer.Instance);
        var segments = new List<(Vector3, Vector3)>();
        for (int t = 0; t < nt; t++)
        {
            for (int k = 0; k < 3; k++)
            {
                int u = adj[(3 * t) + k];
                if (u <= t || grown[t] < 0 || grown[u] < 0 || grown[t] / 2 != grown[u] / 2 || grown[t] == grown[u])
                {
                    continue;
                }

                int a = idx[(3 * t) + k], b = idx[(3 * t) + ((k + 1) % 3)];
                cutEdge.Add(EdgeKey(a, b));
                segments.Add((v[a], v[b]));
            }
        }

        LastDiagnostics = $"thin={hit.Count(h => h >= 0)} regions={nc} sheets={sheetIds.Count} labelled={side.Count(x => x >= 0)} rim={grown.Count(x => x >= 0) - side.Count(x => x >= 0)} cutEdges={cutEdge.Count}";
        if (cutEdge.Count == 0)
        {
            return null;
        }

        side = grown;

        // 6. duplicate each rim vertex once per group of its triangles not separated by a cut edge
        int[] outIdx = (int[])idx.Clone();
        var outV = new List<Vector3>(v);
        var fanStart = new int[v.Length + 1];
        for (int i = 0; i < idx.Length; i++)
        {
            fanStart[idx[i] + 1]++;
        }

        for (int i = 0; i < v.Length; i++)
        {
            fanStart[i + 1] += fanStart[i];
        }

        var fan = new int[idx.Length];
        var fill = (int[])fanStart.Clone();
        for (int i = 0; i < idx.Length; i++)
        {
            fan[fill[idx[i]]++] = i / 3;
        }

        var rimVertices = new HashSet<int>();
        for (int t = 0; t < nt; t++)
        {
            for (int k = 0; k < 3; k++)
            {
                int a = idx[(3 * t) + k], b = idx[(3 * t) + ((k + 1) % 3)];
                if (cutEdge.Contains(EdgeKey(a, b)))
                {
                    rimVertices.Add(a);
                    rimVertices.Add(b);
                }
            }
        }

        foreach (int vtx in rimVertices)
        {
            int lo = fanStart[vtx], hi = fanStart[vtx + 1];
            var parent = new Dictionary<int, int>();
            for (int i = lo; i < hi; i++)
            {
                parent[fan[i]] = fan[i];
            }

            int Find(int x)
            {
                while (parent[x] != x)
                {
                    parent[x] = parent[parent[x]];
                    x = parent[x];
                }

                return x;
            }

            for (int i = lo; i < hi; i++)
            {
                int t = fan[i];
                for (int k = 0; k < 3; k++)
                {
                    int a = idx[(3 * t) + k], b = idx[(3 * t) + ((k + 1) % 3)];
                    if ((a != vtx && b != vtx) || cutEdge.Contains(EdgeKey(a, b)))
                    {
                        continue;
                    }

                    int u = adj[(3 * t) + k];
                    if (u >= 0 && parent.ContainsKey(u))
                    {
                        parent[Find(t)] = Find(u);
                    }
                }
            }

            var copyOf = new Dictionary<int, int>();
            for (int i = lo; i < hi; i++)
            {
                int t = fan[i], root = Find(t);
                if (!copyOf.TryGetValue(root, out int target))
                {
                    target = copyOf.Count == 0 ? vtx : outV.Count;
                    if (target != vtx)
                    {
                        outV.Add(v[vtx]);
                    }

                    copyOf[root] = target;
                }

                for (int k = 0; k < 3; k++)
                {
                    if (idx[(3 * t) + k] == vtx)
                    {
                        outIdx[(3 * t) + k] = target;
                    }
                }
            }
        }

        return new CutResult(new TriangleMesh(outV.ToArray(), outIdx), side, segments.ToArray(), sheetIds.Count);
    }

    /// <summary>
    /// Welds the remeshed rims of every cut sheet back together: boundary vertices on a cut curve are paired with the
    /// nearest boundary vertex of the sheet's other face (mutual nearest first, then the leftovers to their nearest).
    /// </summary>
    public static QuadMesh Zip(QuadMesh mesh, CutResult cut, double step)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        ArgumentNullException.ThrowIfNull(cut);
        int nv = mesh.VertexCount;

        // boundary edges + one incident face per boundary vertex
        var edgeCount = new Dictionary<long, int>(PackedEdgeComparer.Instance);
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            for (int i = 0; i < fc.Length; i++)
            {
                long key = EdgeKey(fc[i], fc[(i + 1) % fc.Length]);
                edgeCount[key] = edgeCount.GetValueOrDefault(key) + 1;
            }
        }

        var bFace = new int[nv];
        Array.Fill(bFace, -1);
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            for (int i = 0; i < fc.Length; i++)
            {
                int a = fc[i], b = fc[(i + 1) % fc.Length];
                if (edgeCount[EdgeKey(a, b)] == 1)
                {
                    bFace[a] = bFace[a] < 0 ? f : bFace[a];
                    bFace[b] = bFace[b] < 0 ? f : bFace[b];
                }
            }
        }

        // cut curves: chain the cut segments into polylines with arclength, sampled into a spatial hash
        List<(Vector3[] Points, double[] T)> curves = ChainSegments(cut.Segments);
        double cell = step, onCut = ZipReach * step;
        var cutHash = new Dictionary<(int, int, int), List<(int Curve, double T, Vector3 P)>>();
        (int, int, int) Key(Vector3 p, double c) => ((int)System.Math.Floor(p.X / c), (int)System.Math.Floor(p.Y / c), (int)System.Math.Floor(p.Z / c));
        for (int ci = 0; ci < curves.Count; ci++)
        {
            (Vector3[] pts, double[] tt) = curves[ci];
            for (int k = 0; k + 1 < pts.Length; k++)
            {
                int m = System.Math.Max(1, (int)System.Math.Ceiling((pts[k + 1] - pts[k]).Length / (0.1 * step)));
                for (int i = 0; i < m; i++)
                {
                    double w = (double)i / m;
                    Vector3 p = Vector3.Lerp(pts[k], pts[k + 1], w);
                    if (!cutHash.TryGetValue(Key(p, cell), out var list))
                    {
                        list = new List<(int, double, Vector3)>();
                        cutHash[Key(p, cell)] = list;
                    }

                    list.Add((ci, tt[k] + (w * (tt[k + 1] - tt[k])), p));
                }
            }
        }

        (int Curve, double T, Vector3 P, double D) Project(Vector3 q)
        {
            (int x, int y, int z) = Key(q, cell);
            (int, double, Vector3, double) best = (-1, 0.0, Vector3.Zero, double.PositiveInfinity);
            for (int dx = -1; dx <= 1; dx++)
            {
                for (int dy = -1; dy <= 1; dy++)
                {
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        if (!cutHash.TryGetValue((x + dx, y + dy, z + dz), out var list))
                        {
                            continue;
                        }

                        foreach ((int c, double t, Vector3 p) in list)
                        {
                            double d = (p - q).Length;
                            if (d < best.Item4)
                            {
                                best = (c, t, p, d);
                            }
                        }
                    }
                }
            }

            return best;
        }

        // side of each boundary vertex near a cut: the side of the nearest SHEET triangle under its boundary face (a cape
        // lying against the body is closer to the body than to its own inner face, so the body must not compete)
        var sheetTris = Enumerable.Range(0, cut.TriangleSide.Length).Where(t => cut.TriangleSide[t] >= 0).ToArray();
        var sheetIdx = new int[sheetTris.Length * 3];
        for (int k = 0; k < sheetTris.Length; k++)
        {
            (int ta, int tb, int tc) = cut.Mesh.Triangle(sheetTris[k]);
            sheetIdx[3 * k] = ta;
            sheetIdx[(3 * k) + 1] = tb;
            sheetIdx[(3 * k) + 2] = tc;
        }

        Bvh bvh = Bvh.Build(cut.Mesh.Positions, sheetIdx);
        var vside = new int[nv];
        var vcurve = new int[nv];
        var vt = new double[nv];
        Array.Fill(vside, -1);
        Parallel.For(0, nv, i =>
        {
            if (bFace[i] < 0)
            {
                return;
            }

            (int curve, double t, _, double d) = Project(mesh.Positions[i]);
            if (curve < 0 || d > onCut)
            {
                return;
            }

            ReadOnlySpan<int> fc = mesh.Face(bFace[i]);
            Vector3 c = Vector3.Zero;
            foreach (int x in fc)
            {
                c += mesh.Positions[x];
            }

            bvh.ClosestPoint(c / fc.Length, out _, out int tri);
            vside[i] = tri >= 0 ? cut.TriangleSide[sheetTris[tri]] : -1;
            vcurve[i] = curve;
            vt[i] = t;
        });

        var parent = Enumerable.Range(0, nv).ToArray();
        int Find(int x)
        {
            while (parent[x] != x)
            {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }

            return x;
        }

        // per cut curve: the two faces' rim vertices in curve order, aligned monotonically (dynamic time warping on
        // the curve parameter) and welded pairwise; pairs farther apart than the reach stay open
        int welded = 0;
        var target = new Dictionary<int, (Vector3 Sum, int N)>();
        // diagnostics: why each boundary vertex did or did not weld (0 far from any cut, 1 no side, 2 lone side on its
        // curve, 3 pair rejected, 4 welded)
        var why = new int[nv];
        for (int i = 0; i < nv; i++)
        {
            why[i] = bFace[i] < 0 ? -1 : vside[i] >= 0 ? 2 : Project(mesh.Positions[i]).D <= onCut ? 1 : 0;
        }

        // Pair the two faces' rims through the remeshed boundary itself, not the cut curves (those come out jagged at
        // triangle scale and split into many pieces, so partners land on different pieces): each face's rim is an
        // ordered run of labelled vertices along a boundary loop. For each run, the opposite face's run it lies against
        // is found by nearest neighbours, oriented, and the overlapping stretches aligned by 3D distance.
        var chains = new List<int[]>();
        var cyclic = new List<bool>();
        var chainOf = new int[nv];
        var posIn = new int[nv];
        Array.Fill(chainOf, -1);
        foreach (List<int> loop in BoundaryLoops(mesh, out _))
        {
            int n = loop.Count;
            int start0 = Enumerable.Range(0, n).FirstOrDefault(k => vside[loop[k]] != vside[loop[(k + n - 1) % n]], -1);
            bool wholeLoop = start0 < 0;
            start0 = wholeLoop ? 0 : start0;
            var run = new List<int>();
            for (int k = 0; k <= n; k++)
            {
                int v = k < n ? loop[(start0 + k) % n] : -1;
                if (run.Count > 0 && (v < 0 || vside[v] != vside[run[0]]))
                {
                    if (vside[run[0]] >= 0)
                    {
                        for (int q = 0; q < run.Count; q++)
                        {
                            chainOf[run[q]] = chains.Count;
                            posIn[run[q]] = q;
                        }

                        chains.Add(run.ToArray());
                        cyclic.Add(wholeLoop);
                    }

                    run = new List<int>();
                }

                if (v >= 0)
                {
                    run.Add(v);
                }
            }
        }

        double reachW = 1.5 * step;
        var vh = new Dictionary<(int, int, int), List<int>>();
        foreach (int[] ch in chains)
        {
            foreach (int v in ch)
            {
                if (!vh.TryGetValue(Key(mesh.Positions[v], reachW), out List<int>? l))
                {
                    l = new List<int>();
                    vh[Key(mesh.Positions[v], reachW)] = l;
                }

                l.Add(v);
            }
        }

        int NearestOpposite(int v)
        {
            (int x, int y, int z) = Key(mesh.Positions[v], reachW);
            int best = -1;
            double bd = reachW;
            for (int dx = -1; dx <= 1; dx++)
            {
                for (int dy = -1; dy <= 1; dy++)
                {
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        if (!vh.TryGetValue((x + dx, y + dy, z + dz), out List<int>? l))
                        {
                            continue;
                        }

                        foreach (int u in l)
                        {
                            double d = (mesh.Positions[u] - mesh.Positions[v]).Length;
                            if (vside[u] == (vside[v] ^ 1) && d < bd)
                            {
                                bd = d;
                                best = u;
                            }
                        }
                    }
                }
            }

            return best;
        }

        var nearestOpp = new Dictionary<int, int>();
        foreach (int[] ch in chains)
        {
            foreach (int v in ch)
            {
                nearestOpp[v] = NearestOpposite(v);
            }
        }

        var candidates = new List<(int I, int J, double Dist)>();

        // chain pairs (even face, odd face) with their nearest-neighbour hits, collected from both sides
        var pairHits = new Dictionary<(int A, int B), List<(int A, int B)>>();
        foreach ((int v, int u) in nearestOpp)
        {
            if (u < 0)
            {
                continue;
            }

            (int ea, int eb) = vside[v] % 2 == 0 ? (v, u) : (u, v);
            var key = (chainOf[ea], chainOf[eb]);
            if (!pairHits.TryGetValue(key, out var list))
            {
                list = new List<(int, int)>();
                pairHits[key] = list;
            }

            list.Add((posIn[ea], posIn[eb]));
        }

        foreach (((int ca, int cb), List<(int A, int B)> hitList) in pairHits)
        {
            int[] a = chains[ca];
            {
                int[] b = chains[cb];
                var hits = hitList.Distinct().OrderBy(h => h.A).ThenBy(h => h.B).ToArray();
                if (hits.Length < 2 && a.Length > 1 && b.Length > 1)
                {
                    continue;
                }

                // direction of b along a: the opposite face's rim runs the other way round its loop
                double corr = 0.0;
                for (int k = 1; k < hits.Length; k++)
                {
                    corr += System.Math.Sign(hits[k].B - hits[k - 1].B);
                }

                // Both faces are wound outward, so along the rim their boundary loops run in opposite directions: b
                // always aligns reversed. (The hit correlation is noisy on short chains and only kept as a diagnostic.)
                bool reversed = true;
                _ = corr;
                int[] aSeg, bSeg;
                if (cyclic[ca] && cyclic[cb])
                {
                    // two closed rims (a sheet cut all the way round): align whole loops, the back one reversed and
                    // rotated to start opposite the front one's start, closing the seam
                    aSeg = a.Append(a[0]).ToArray();
                    int[] rb = b.Reverse().ToArray();
                    int start = nearestOpp[a[0]] >= 0 && chainOf[nearestOpp[a[0]]] == cb ? Array.IndexOf(rb, nearestOpp[a[0]]) : 0;
                    bSeg = Enumerable.Range(0, rb.Length + 1).Select(k => rb[(start + k) % rb.Length]).ToArray();
                }
                else
                {
                    int a0 = hits[0].A, a1 = hits[^1].A;
                    int b0 = hits.Min(h => h.B), b1 = hits.Max(h => h.B);
                    aSeg = a[a0..(a1 + 1)];
                    bSeg = b[b0..(b1 + 1)];
                    if (reversed)
                    {
                        Array.Reverse(bSeg);
                    }
                }

                foreach ((int i, int j) in Align(aSeg, bSeg, _ => 0.0, (i, j) => (mesh.Positions[i] - mesh.Positions[j]).Length))
                {
                    if ((mesh.Positions[i] - mesh.Positions[j]).Length > reachW)
                    {
                        why[i] = System.Math.Max(why[i], 3);
                        why[j] = System.Math.Max(why[j], 3);
                        continue;
                    }

                    candidates.Add((i, j, (mesh.Positions[i] - mesh.Positions[j]).Length));
                }
            }
        }

        // apply the welds closest-first, each only if it keeps the mesh a clean oriented surface
        var guard = new WeldGuard(mesh);
        foreach ((int i, int j, double _) in candidates.OrderBy(c => c.Dist))
        {
            if (guard.TryWeld(i, j))
            {
                why[i] = why[j] = 4;
                welded++;
            }
            else
            {
                why[i] = System.Math.Max(why[i], 3);
                why[j] = System.Math.Max(why[j], 3);
            }
        }

        for (int v = 0; v < nv; v++)
        {
            parent[v] = guard.Find(v);
        }

        LastGuardRejections = string.Join(" ", WeldGuard.Rejected);

        if (Environment.GetEnvironmentVariable("QUADREMESH_ZIPDIAG") is { Length: > 0 } diagPath)
        {
            using var w = new StreamWriter(diagPath);
            for (int i = 0; i < nv; i++)
            {
                if (why[i] >= 0)
                {
                    Vector3 q = mesh.Positions[i];
                    w.WriteLine(FormattableString.Invariant($"{i} {why[i]} {vside[i]} {vcurve[i]} {vt[i]:R} {Project(q).D / step:F3} {q.X:R} {q.Y:R} {q.Z:R}"));
                }
            }
        }

        // welded vertices go onto the rim curve, at their mean curve position
        var sum = new Vector3[nv];
        var count = new int[nv];
        var rimSum = new Vector3[nv];
        var rimCount = new int[nv];
        for (int i = 0; i < nv; i++)
        {
            int r = Find(i);
            sum[r] += mesh.Positions[i];
            count[r]++;
            if (vside[i] >= 0)
            {
                rimSum[r] += Project(mesh.Positions[i]).P;
                rimCount[r]++;
            }
        }

        var newIndex = new int[nv];
        Array.Fill(newIndex, -1);
        var positions = new List<Vector3>();
        var faces = new List<int[]>();
        int triangles = 0;
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            var corners = new List<int>();
            foreach (int x in mesh.Face(f))
            {
                int r = Find(x);
                if (corners.Count == 0 || corners[^1] != r)
                {
                    corners.Add(r);
                }
            }

            while (corners.Count > 1 && corners[0] == corners[^1])
            {
                corners.RemoveAt(corners.Count - 1);
            }

            if (corners.Count < 3 || corners.Distinct().Count() != corners.Count)
            {
                continue;
            }

            var face = new int[corners.Count];
            for (int k = 0; k < corners.Count; k++)
            {
                int r = corners[k];
                if (newIndex[r] < 0)
                {
                    newIndex[r] = positions.Count;
                    positions.Add(count[r] > 1 && rimCount[r] > 0 ? rimSum[r] / rimCount[r] : sum[r] / count[r]);
                }

                face[k] = newIndex[r];
            }

            triangles += face.Length == 3 ? 1 : 0;
            faces.Add(face);
        }

        _ = triangles;
        DebugDump(Environment.GetEnvironmentVariable("QUADREMESH_ZIPSTAGES"), "z0a_welds", new QuadMesh(positions.ToArray(), faces));
        QuadMesh result = CloseGaps(new QuadMesh(positions.ToArray(), faces), step, p => Project(p).D <= onCut);
        LastWelded = welded;
        LastTriangles = Enumerable.Range(0, result.FaceCount).Count(f => result.FaceSize(f) == 3);
        LastOpenBoundary = OpenEdges(result);
        return result;
    }

    private static long EdgeKey(int a, int b) => a < b ? ((long)a << 32) | (uint)b : ((long)b << 32) | (uint)a;

    /// <summary>Per triangle corner k: the triangle across edge (k, k+1), or -1 at boundary / non-manifold edges.</summary>
    private static int[] TriangleAdjacency(int[] idx, int vertexCount)
    {
        int nt = idx.Length / 3;
        var adj = new int[idx.Length];
        Array.Fill(adj, -1);
        var first = new Dictionary<long, int>(idx.Length, PackedEdgeComparer.Instance);
        var uses = new Dictionary<long, int>(idx.Length, PackedEdgeComparer.Instance);
        for (int d = 0; d < idx.Length; d++)
        {
            long key = EdgeKey(idx[d], idx[(d / 3 * 3) + ((d + 1) % 3)]);
            uses[key] = uses.GetValueOrDefault(key) + 1;
        }

        for (int d = 0; d < idx.Length; d++)
        {
            long key = EdgeKey(idx[d], idx[(d / 3 * 3) + ((d + 1) % 3)]);
            if (uses[key] != 2)
            {
                continue;
            }

            if (first.TryGetValue(key, out int other))
            {
                adj[d] = other / 3;
                adj[other] = d / 3;
            }
            else
            {
                first[key] = d;
            }
        }

        _ = vertexCount;
        _ = nt;
        return adj;
    }

    /// <summary>Connected components of the triangles passing <paramref name="member"/>, joined where <paramref name="join"/> holds; -1 for non-members.</summary>
    private static int[] Components(int nt, int[] adj, Func<int, bool> member, Func<int, int, bool> join)
    {
        var comp = new int[nt];
        Array.Fill(comp, -1);
        var stack = new Stack<int>();
        int next = 0;
        for (int s = 0; s < nt; s++)
        {
            if (comp[s] >= 0 || !member(s))
            {
                continue;
            }

            comp[s] = next;
            stack.Push(s);
            while (stack.Count > 0)
            {
                int t = stack.Pop();
                for (int k = 0; k < 3; k++)
                {
                    int u = adj[(3 * t) + k];
                    if (u >= 0 && comp[u] < 0 && member(u) && join(t, u))
                    {
                        comp[u] = next;
                        stack.Push(u);
                    }
                }
            }

            next++;
        }

        return comp;
    }

    // symmetric 3×3 as xx, yy, zz, xy, xz, yz
    private static void AddOuter(double[] m, Vector3 n, double w)
    {
        m[0] += w * n.X * n.X;
        m[1] += w * n.Y * n.Y;
        m[2] += w * n.Z * n.Z;
        m[3] += w * n.X * n.Y;
        m[4] += w * n.X * n.Z;
        m[5] += w * n.Y * n.Z;
    }

    private static Vector3 DominantAxis(double[] m)
    {
        // power iteration from the column with the largest diagonal
        Vector3 x = m[0] >= m[1] && m[0] >= m[2] ? new Vector3(m[0], m[3], m[4]) : m[1] >= m[2] ? new Vector3(m[3], m[1], m[5]) : new Vector3(m[4], m[5], m[2]);
        for (int it = 0; it < 30; it++)
        {
            var y = new Vector3(
                (m[0] * x.X) + (m[3] * x.Y) + (m[4] * x.Z),
                (m[3] * x.X) + (m[1] * x.Y) + (m[5] * x.Z),
                (m[4] * x.X) + (m[5] * x.Y) + (m[2] * x.Z));
            if (!y.TryNormalize(out x))
            {
                return Vector3.UnitZ;
            }
        }

        return x;
    }

    /// <summary>Chains cut segments (exact shared endpoints) into polylines with cumulative arclength.</summary>
    private static List<(Vector3[] Points, double[] T)> ChainSegments((Vector3 A, Vector3 B)[] segments)
    {
        var id = new Dictionary<Vector3, int>();
        var pos = new List<Vector3>();
        int Id(Vector3 p)
        {
            if (!id.TryGetValue(p, out int i))
            {
                i = pos.Count;
                id[p] = i;
                pos.Add(p);
            }

            return i;
        }

        var nbr = new List<List<int>>();
        var used = new HashSet<long>(PackedEdgeComparer.Instance);
        foreach ((Vector3 a, Vector3 b) in segments)
        {
            int ia = Id(a), ib = Id(b);
            while (nbr.Count < pos.Count)
            {
                nbr.Add(new List<int>());
            }

            nbr[ia].Add(ib);
            nbr[ib].Add(ia);
        }

        var curves = new List<(Vector3[], double[])>();
        void Walk(int s, int next)
        {
            var pts = new List<int> { s };
            int prev = s, cur = next;
            used.Add(EdgeKey(s, next));
            while (true)
            {
                pts.Add(cur);
                if (nbr[cur].Count != 2)
                {
                    break;
                }

                int nx = nbr[cur][0] == prev ? nbr[cur][1] : nbr[cur][0];
                if (!used.Add(EdgeKey(cur, nx)))
                {
                    break;
                }

                prev = cur;
                cur = nx;
            }

            var p = pts.Select(i => pos[i]).ToArray();
            var t = new double[p.Length];
            for (int k = 1; k < p.Length; k++)
            {
                t[k] = t[k - 1] + (p[k] - p[k - 1]).Length;
            }

            curves.Add((p, t));
        }

        for (int i = 0; i < pos.Count; i++)
        {
            if (nbr[i].Count != 2)
            {
                foreach (int j in nbr[i])
                {
                    if (!used.Contains(EdgeKey(i, j)))
                    {
                        Walk(i, j);
                    }
                }
            }
        }

        for (int i = 0; i < pos.Count; i++)
        {
            foreach (int j in nbr[i])
            {
                if (!used.Contains(EdgeKey(i, j)))
                {
                    Walk(i, j); // closed loop
                }
            }
        }

        return curves;
    }

    /// <summary>Monotone many-to-one alignment of two ordered sequences (dynamic time warping) minimizing
    /// <paramref name="cost"/>; returns the matched pairs.</summary>
    private static List<(int A, int B)> Align(int[] a, int[] b, Func<int, double> t, Func<int, int, double> cost)
    {
        int n = a.Length, m = b.Length;
        var d = new double[n + 1, m + 1];
        for (int i = 0; i <= n; i++)
        {
            for (int j = 0; j <= m; j++)
            {
                d[i, j] = double.PositiveInfinity;
            }
        }

        d[0, 0] = 0.0;
        for (int i = 1; i <= n; i++)
        {
            for (int j = 1; j <= m; j++)
            {
                double c = cost(a[i - 1], b[j - 1]);
                d[i, j] = c + System.Math.Min(d[i - 1, j - 1], System.Math.Min(d[i - 1, j], d[i, j - 1]));
            }
        }

        var pairs = new List<(int, int)>();
        int x = n, y = m;
        while (x > 0 && y > 0)
        {
            pairs.Add((a[x - 1], b[y - 1]));
            double diag = d[x - 1, y - 1], up = d[x - 1, y], left = d[x, y - 1];
            if (diag <= up && diag <= left)
            {
                x--;
                y--;
            }
            else if (up <= left)
            {
                x--;
            }
            else
            {
                y--;
            }
        }

        _ = t;
        return pairs;
    }

    /// <summary>
    /// Opening test for the hole fillers after <see cref="Zip"/>: a boundary loop is a genuine opening only if it runs
    /// along a boundary of the original (uncut) input. Leftover gaps along cut rims are artifacts and get filled.
    /// </summary>
    public static Func<IReadOnlyList<Vector3>, bool> GenuineOpenings(TriangleMesh original, double step)
    {
        ArgumentNullException.ThrowIfNull(original);
        var uses = new Dictionary<long, int>(PackedEdgeComparer.Instance);
        int[] idx = original.Indices;
        for (int d = 0; d < idx.Length; d++)
        {
            long key = EdgeKey(idx[d], idx[(d / 3 * 3) + ((d + 1) % 3)]);
            uses[key] = uses.GetValueOrDefault(key) + 1;
        }

        var cells = new HashSet<(int, int, int)>();
        (int, int, int) Key(Vector3 p) => ((int)System.Math.Floor(p.X / step), (int)System.Math.Floor(p.Y / step), (int)System.Math.Floor(p.Z / step));
        foreach ((long key, int count) in uses)
        {
            if (count == 1)
            {
                Vector3 a = original.Positions[(int)(key >> 32)], b = original.Positions[(int)(key & 0xffffffff)];
                cells.Add(Key(a));
                cells.Add(Key(b));
                cells.Add(Key(0.5 * (a + b)));
            }
        }

        if (cells.Count == 0)
        {
            return _ => false;
        }

        bool Near(Vector3 q)
        {
            (int x, int y, int z) = Key(q);
            for (int dx = -1; dx <= 1; dx++)
            {
                for (int dy = -1; dy <= 1; dy++)
                {
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        if (cells.Contains((x + dx, y + dy, z + dz)))
                        {
                            return true;
                        }
                    }
                }
            }

            return false;
        }

        return loop => loop.Count(Near) >= 0.6 * loop.Count;
    }

    /// <summary>Number of boundary edges (used by one face) of <paramref name="mesh"/>.</summary>
    public static int OpenEdges(QuadMesh mesh)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        var count = new Dictionary<long, int>(PackedEdgeComparer.Instance);
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            for (int i = 0; i < fc.Length; i++)
            {
                long key = EdgeKey(fc[i], fc[(i + 1) % fc.Length]);
                count[key] = count.GetValueOrDefault(key) + 1;
            }
        }

        return count.Values.Count(c => c == 1);
    }

    /// <summary>
    /// Closes what the zip leaves along the rims: open boundary vertices near a cut are welded to the nearest other open
    /// boundary vertex (closest pairs first, each weld checked by <see cref="WeldGuard"/>), first within a quarter step,
    /// then within 0.6 steps; then small loops near a cut are capped (<see cref="CapLoops"/>).
    /// </summary>
    private static QuadMesh CloseGaps(QuadMesh mesh, double step, Func<Vector3, bool> nearCut)
    {
        foreach (double reach in new[] { 0.25 * step, 0.6 * step })
        {
            BoundaryLoops(mesh, out HashSet<int> boundary);
            var open = boundary.Where(v => nearCut(mesh.Positions[v])).ToArray();
            if (open.Length == 0)
            {
                break;
            }

            var hash = new Dictionary<(int, int, int), List<int>>();
            (int, int, int) Key(Vector3 p) => ((int)System.Math.Floor(p.X / reach), (int)System.Math.Floor(p.Y / reach), (int)System.Math.Floor(p.Z / reach));
            foreach (int v in open)
            {
                if (!hash.TryGetValue(Key(mesh.Positions[v]), out List<int>? l))
                {
                    l = new List<int>();
                    hash[Key(mesh.Positions[v])] = l;
                }

                l.Add(v);
            }

            var pairs = new List<(int, int, double)>();
            foreach (int v in open)
            {
                (int x, int y, int z) = Key(mesh.Positions[v]);
                for (int dx = -1; dx <= 1; dx++)
                {
                    for (int dy = -1; dy <= 1; dy++)
                    {
                        for (int dz = -1; dz <= 1; dz++)
                        {
                            if (!hash.TryGetValue((x + dx, y + dy, z + dz), out List<int>? l))
                            {
                                continue;
                            }

                            foreach (int u in l)
                            {
                                double d = (mesh.Positions[u] - mesh.Positions[v]).Length;
                                if (u > v && d < reach)
                                {
                                    pairs.Add((v, u, d));
                                }
                            }
                        }
                    }
                }
            }

            var guard = new WeldGuard(mesh);
            int done = 0;
            foreach ((int v, int u, double _) in pairs.OrderBy(q => q.Item3))
            {
                done += guard.TryWeld(v, u) ? 1 : 0;
            }

            if (done > 0)
            {
                mesh = guard.Rebuild(mesh);
            }
        }

        DebugDump(Environment.GetEnvironmentVariable("QUADREMESH_ZIPSTAGES"), "z0b_gapwelds", mesh);
        return CapLoops(mesh, 12, loop => 3 * loop.Count(v => nearCut(v)) >= loop.Count, p => p);
    }

    /// <summary>
    /// Caps boundary loops of up to <paramref name="maxEdges"/> edges that <paramref name="accept"/> admits: simple
    /// directed loops (consistent winding; pinched vertices are walked through) and, for what remains, simple cycles
    /// traced without direction. Up to 6 edges: a quad fan from one corner; larger: quads around a centre vertex placed
    /// by <paramref name="place"/>. A triangle closes an odd count.
    /// </summary>
    private static QuadMesh CapLoops(QuadMesh mesh, int maxEdges, Func<IReadOnlyList<Vector3>, bool> accept, Func<Vector3, Vector3> place)
    {
        var loops = BoundaryLoops(mesh, out _).SelectMany(SplitAtRepeats).ToList();
        var covered = new HashSet<int>(loops.SelectMany(l => l));
        List<int[]> cycles = BoundaryCycles(mesh, out Dictionary<(int, int), int> directed);
        loops.AddRange(cycles.Where(c => !c.Any(covered.Contains)));
        var pos = mesh.Positions.ToList();
        var faces = Enumerable.Range(0, mesh.FaceCount).Select(f => mesh.Face(f).ToArray()).ToList();
        var dir = new Dictionary<(int, int), int>();
        foreach (int[] f in faces)
        {
            for (int k = 0; k < f.Length; k++)
            {
                (int, int) e = (f[k], f[(k + 1) % f.Length]);
                dir[e] = dir.GetValueOrDefault(e) + 1;
            }
        }

        // a cap is added only if it keeps the surface clean: no directed edge used twice, no edge with 3+ faces
        bool Valid(List<int[]> cap)
        {
            var add = new Dictionary<(int, int), int>();
            foreach (int[] f in cap)
            {
                for (int k = 0; k < f.Length; k++)
                {
                    (int, int) e = (f[k], f[(k + 1) % f.Length]);
                    add[e] = add.GetValueOrDefault(e) + 1;
                }
            }

            foreach (((int x, int y), int n) in add)
            {
                int same = dir.GetValueOrDefault((x, y)) + n;
                int back = dir.GetValueOrDefault((y, x)) + add.GetValueOrDefault((y, x));
                if (same > 1 || same + back > 2)
                {
                    return false;
                }
            }

            return true;
        }

        List<int[]> Fan(int[] r)
        {
            var cap = new List<int[]>();
            int k = 1;
            for (; k + 2 < r.Length; k += 2)
            {
                cap.Add(new[] { r[0], r[k], r[k + 1], r[k + 2] });
            }

            if (k + 1 < r.Length)
            {
                cap.Add(new[] { r[0], r[k], r[k + 1] });
            }

            return cap;
        }

        List<int[]> CentreFan(int[] r, int centre)
        {
            var cap = new List<int[]>();
            int i = 0;
            for (; i + 2 <= r.Length; i += 2)
            {
                cap.Add(new[] { centre, r[i], r[(i + 1) % r.Length], r[(i + 2) % r.Length] });
            }

            if (i < r.Length)
            {
                cap.Add(new[] { centre, r[i], r[(i + 1) % r.Length] });
            }

            return cap;
        }

        int capped = 0, refused = 0;
        foreach (int[] loop in loops)
        {
            if (loop.Length < 3 || loop.Length > maxEdges || !accept(loop.Select(v => mesh.Positions[v]).ToList()))
            {
                continue;
            }

            // preferred winding: each rim edge against its neighbouring face; the reverse is tried too, and Valid rejects
            // whichever would run an edge the same way as an existing face
            int[] pref = directed.ContainsKey((loop[0], loop[1])) ? Enumerable.Reverse(loop).ToArray() : loop;
            int[][] windings = { pref, Enumerable.Reverse(pref).ToArray() };
            List<int[]>? chosen = null;
            bool usesCentre = false;
            foreach (int[] w in windings)
            {
                if (w.Length <= 6)
                {
                    for (int rot = 0; rot < w.Length && chosen is null; rot++)
                    {
                        List<int[]> cap = Fan(w.Skip(rot).Concat(w.Take(rot)).ToArray());
                        chosen = Valid(cap) ? cap : null;
                    }
                }

                if (chosen is null)
                {
                    List<int[]> cap = CentreFan(w, pos.Count);
                    if (Valid(cap))
                    {
                        chosen = cap;
                        usesCentre = true;
                    }
                }

                if (chosen is not null)
                {
                    break;
                }
            }

            if (chosen is null)
            {
                refused++;
                continue;
            }

            if (usesCentre)
            {
                Vector3 c = Vector3.Zero;
                foreach (int v in loop)
                {
                    c += mesh.Positions[v];
                }

                pos.Add(place(c / loop.Length));
            }

            foreach (int[] f in chosen)
            {
                faces.Add(f);
                for (int k = 0; k < f.Length; k++)
                {
                    (int, int) e = (f[k], f[(k + 1) % f.Length]);
                    dir[e] = dir.GetValueOrDefault(e) + 1;
                }
            }

            capped++;
        }

        LastCapRefused = refused;
        LastCapped = capped;
        return capped == 0 ? mesh : new QuadMesh(pos.ToArray(), faces);
    }

    private static QuadMesh Compact(Vector3[] positions, List<int[]> faces)
    {
        var map = new Dictionary<int, int>();
        var pos = new List<Vector3>();
        var outFaces = new List<int[]>(faces.Count);
        foreach (int[] f in faces)
        {
            var g = new int[f.Length];
            for (int k = 0; k < f.Length; k++)
            {
                if (!map.TryGetValue(f[k], out int n))
                {
                    n = pos.Count;
                    map[f[k]] = n;
                    pos.Add(positions[f[k]]);
                }

                g[k] = n;
            }

            outFaces.Add(g);
        }

        return new QuadMesh(pos.ToArray(), outFaces);
    }

    /// <summary>Boundary loops (vertex cycles along edges used by one face, in face-edge direction).</summary>
    private static List<List<int>> BoundaryLoops(QuadMesh mesh, out HashSet<int> boundary)
    {
        var count = new Dictionary<long, int>(PackedEdgeComparer.Instance);
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            for (int i = 0; i < fc.Length; i++)
            {
                long key = EdgeKey(fc[i], fc[(i + 1) % fc.Length]);
                count[key] = count.GetValueOrDefault(key) + 1;
            }
        }

        var next = new Dictionary<int, List<int>>();
        boundary = new HashSet<int>();
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            for (int i = 0; i < fc.Length; i++)
            {
                int a = fc[i], b = fc[(i + 1) % fc.Length];
                if (count[EdgeKey(a, b)] == 1)
                {
                    if (!next.TryGetValue(a, out List<int>? list))
                    {
                        list = new List<int>();
                        next[a] = list;
                    }

                    list.Add(b);
                    boundary.Add(a);
                    boundary.Add(b);
                }
            }
        }

        var used = new HashSet<(int, int)>();
        var loops = new List<List<int>>();
        foreach ((int s, List<int> outs) in next)
        {
            foreach (int first in outs)
            {
                if (used.Contains((s, first)))
                {
                    continue;
                }

                var loop = new List<int> { s };
                int a = s, b = first;
                bool closed = false;
                while (used.Add((a, b)))
                {
                    if (b == s)
                    {
                        closed = true;
                        break;
                    }

                    loop.Add(b);
                    if (!next.TryGetValue(b, out List<int>? nb))
                    {
                        break;
                    }

                    int c = nb.FirstOrDefault(x => !used.Contains((b, x)), -1);
                    if (c < 0)
                    {
                        break;
                    }

                    a = b;
                    b = c;
                }

                if (closed)
                {
                    loops.Add(loop);
                }
            }
        }

        return loops;
    }

    /// <summary>Copies the positions of <paramref name="mesh"/>'s boundary vertices back from <paramref name="before"/>
    /// (same vertices); returns how many were restored.</summary>
    public static int PinBoundary(QuadMesh mesh, QuadMesh before)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        ArgumentNullException.ThrowIfNull(before);
        BoundaryLoops(mesh, out HashSet<int> boundary);
        foreach (int v in boundary)
        {
            mesh.Positions[v] = before.Positions[v];
        }

        return boundary.Count;
    }

    /// <summary>
    /// Caps every boundary loop of up to <paramref name="maxEdges"/> edges that is not a genuine opening: loops of up to
    /// 6 edges with a quad fan from one corner, larger ones with a fan of quads around a new centre vertex placed by
    /// <paramref name="place"/> (the loop centroid mapped onto the surface). A triangle closes an odd count.
    /// </summary>
    public static QuadMesh CapHoles(QuadMesh mesh, int maxEdges, Func<IReadOnlyList<Vector3>, bool> isOpening, Func<Vector3, Vector3> place)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        ArgumentNullException.ThrowIfNull(isOpening);
        ArgumentNullException.ThrowIfNull(place);
        return CapLoops(mesh, maxEdges, loop => !isOpening(loop), place);
    }

    /// <summary>Loops the last cap pass could not close without breaking the surface (left open).</summary>
    public static int LastCapRefused { get; private set; }

    /// <summary>Loops capped by the last <see cref="CapHoles"/>.</summary>
    public static int LastCapped { get; private set; }

    /// <summary>
    /// Simple boundary cycles, traced without regard to edge direction (welds can leave the winding inconsistent):
    /// connected components of boundary edges in which every vertex has exactly two boundary edges. Also returns the
    /// directed boundary edges (as the faces use them).
    /// </summary>
    private static List<int[]> BoundaryCycles(QuadMesh mesh, out Dictionary<(int, int), int> directed)
    {
        var count = new Dictionary<long, int>(PackedEdgeComparer.Instance);
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            for (int i = 0; i < fc.Length; i++)
            {
                long key = EdgeKey(fc[i], fc[(i + 1) % fc.Length]);
                count[key] = count.GetValueOrDefault(key) + 1;
            }
        }

        directed = new Dictionary<(int, int), int>();
        var nbr = new Dictionary<int, List<int>>();
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            for (int i = 0; i < fc.Length; i++)
            {
                int a = fc[i], b = fc[(i + 1) % fc.Length];
                if (count[EdgeKey(a, b)] != 1)
                {
                    continue;
                }

                directed[(a, b)] = f;
                foreach ((int x, int y) in new[] { (a, b), (b, a) })
                {
                    if (!nbr.TryGetValue(x, out List<int>? list))
                    {
                        list = new List<int>();
                        nbr[x] = list;
                    }

                    list.Add(y);
                }
            }
        }

        var cycles = new List<int[]>();
        var seen = new HashSet<int>();
        foreach (int s in nbr.Keys)
        {
            if (seen.Contains(s))
            {
                continue;
            }

            // flood the component; keep it only if it is a single simple cycle
            var comp = new List<int>();
            var stack = new Stack<int>();
            stack.Push(s);
            seen.Add(s);
            while (stack.Count > 0)
            {
                int v = stack.Pop();
                comp.Add(v);
                foreach (int u in nbr[v])
                {
                    if (seen.Add(u))
                    {
                        stack.Push(u);
                    }
                }
            }

            if (comp.Any(v => nbr[v].Count != 2))
            {
                continue;
            }

            var cyc = new List<int> { s };
            int prev = s, cur = nbr[s][0];
            while (cur != s)
            {
                cyc.Add(cur);
                int nx = nbr[cur][0] == prev ? nbr[cur][1] : nbr[cur][0];
                prev = cur;
                cur = nx;
            }

            if (cyc.Count == comp.Count)
            {
                cycles.Add(cyc.ToArray());
            }
        }

        return cycles;
    }

    /// <summary>
    /// <see cref="Zip"/> followed by the gap closing the pipeline runs after it: the extraction hole fillers and
    /// <see cref="CapHoles"/>, with only the uncut input's own boundaries kept as openings.
    /// </summary>
    public static QuadMesh ZipAndClose(QuadMesh mesh, CutResult cut, TriangleMesh uncut, double step)
    {
        ArgumentNullException.ThrowIfNull(uncut);
        string? stageDir = Environment.GetEnvironmentVariable("QUADREMESH_ZIPSTAGES"); // debug: mesh after each step
        QuadMesh result = Zip(mesh, cut, step);
        DebugDump(stageDir, "z1_zip", result);
        Func<IReadOnlyList<Vector3>, bool> genuine = GenuineOpenings(uncut, step);
        result = Extraction.QuadHoleFiller.Fill(result, genuine);
        DebugDump(stageDir, "z2_fill", result);
        result = Extraction.QuadHoleFiller.CloseOddBoundaryLoops(result, genuine);
        DebugDump(stageDir, "z3_oddloops", result);
        result = Extraction.QuadHoleFiller.CloseRemainingSmallLoops(result, genuine);
        DebugDump(stageDir, "z4_smallloops", result);
        Bvh surface = Bvh.Build(uncut);
        result = CapHoles(result, 64, genuine, p => surface.ClosestPoint(p));
        DebugDump(stageDir, "z5_caps", result);
        result = PairTriangles(result);
        DebugDump(stageDir, "z6_pair", result);
        result = PairTrianglesThroughQuads(result);
        DebugDump(stageDir, "z7_triwalk", result);
        return result;
    }

    /// <summary>
    /// Incremental vertex welding that refuses any weld breaking the surface: a face losing a corner below three, a
    /// face visiting a vertex twice, an edge with more than two faces, or two faces running an edge the same way
    /// (inconsistent winding).
    /// </summary>
    private sealed class WeldGuard
    {
        /// <summary>Refusals by reason: face collapse, repeated corner, same-direction edge, edge with 3+ faces.</summary>
        public static readonly int[] Rejected = new int[4];

        private readonly int[] _parent;
        private readonly int[][] _faces;
        private readonly Dictionary<int, List<int>> _facesOf = new();
        private readonly Dictionary<(int, int), int> _dir = new();

        public WeldGuard(QuadMesh mesh)
        {
            _parent = Enumerable.Range(0, mesh.VertexCount).ToArray();
            _faces = Enumerable.Range(0, mesh.FaceCount).Select(f => mesh.Face(f).ToArray()).ToArray();
            for (int f = 0; f < _faces.Length; f++)
            {
                foreach (int v in _faces[f])
                {
                    if (!_facesOf.TryGetValue(v, out List<int>? l))
                    {
                        l = new List<int>();
                        _facesOf[v] = l;
                    }

                    l.Add(f);
                }

                foreach ((int, int) e in Edges(Corners(f, -1, -1)))
                {
                    _dir[e] = _dir.GetValueOrDefault(e) + 1;
                }
            }
        }

        public int Find(int x)
        {
            while (_parent[x] != x)
            {
                _parent[x] = _parent[_parent[x]];
                x = _parent[x];
            }

            return x;
        }

        private List<int> Corners(int f, int from, int to)
        {
            var c = new List<int>(4);
            foreach (int v in _faces[f])
            {
                int r = Find(v);
                r = r == from ? to : r;
                if (c.Count == 0 || c[^1] != r)
                {
                    c.Add(r);
                }
            }

            while (c.Count > 1 && c[0] == c[^1])
            {
                c.RemoveAt(c.Count - 1);
            }

            return c;
        }

        private static IEnumerable<(int, int)> Edges(List<int> c)
        {
            for (int k = 0; k < c.Count; k++)
            {
                yield return (c[k], c[(k + 1) % c.Count]);
            }
        }

        /// <summary>The welded mesh: each welded group at its root's position, collapsed corners removed.</summary>
        public QuadMesh Rebuild(QuadMesh mesh)
        {
            var faces = new List<int[]>(_faces.Length);
            for (int f = 0; f < _faces.Length; f++)
            {
                List<int> c = Corners(f, -1, -1);
                if (c.Count >= 3 && c.Distinct().Count() == c.Count)
                {
                    faces.Add(c.ToArray());
                }
            }

            return Compact(mesh.Positions, faces);
        }

        public bool TryWeld(int i, int j)
        {
            int ri = Find(i), rj = Find(j);
            if (ri == rj)
            {
                return true;
            }

            var affected = _facesOf.GetValueOrDefault(ri, new List<int>()).Concat(_facesOf.GetValueOrDefault(rj, new List<int>())).Distinct().ToList();
            var delta = new Dictionary<(int, int), int>();
            foreach (int f in affected)
            {
                List<int> before = Corners(f, -1, -1), after = Corners(f, rj, ri);
                if (after.Count < 3)
                {
                    Rejected[0]++;
                    return false;
                }

                if (after.Distinct().Count() != after.Count)
                {
                    Rejected[1]++;
                    return false;
                }

                foreach ((int, int) e in Edges(before))
                {
                    delta[e] = delta.GetValueOrDefault(e) - 1;
                }

                foreach ((int, int) e in Edges(after))
                {
                    delta[e] = delta.GetValueOrDefault(e) + 1;
                }
            }

            foreach (((int a, int b), int d) in delta)
            {
                if (d <= 0)
                {
                    continue;
                }

                int same = _dir.GetValueOrDefault((a, b)) + d;
                int back = _dir.GetValueOrDefault((b, a)) + delta.GetValueOrDefault((b, a));
                if (same > 1)
                {
                    Rejected[2]++;
                    return false;
                }

                if (same + back > 2)
                {
                    Rejected[3]++;
                    return false;
                }
            }

            foreach (((int, int) e, int d) in delta)
            {
                _dir[e] = _dir.GetValueOrDefault(e) + d;
            }

            _parent[rj] = ri;
            if (_facesOf.Remove(rj, out List<int>? moved))
            {
                if (!_facesOf.TryGetValue(ri, out List<int>? l))
                {
                    l = new List<int>();
                    _facesOf[ri] = l;
                }

                l.AddRange(moved);
            }

            return true;
        }
    }

    /// <summary>Splits a boundary loop that passes a pinched vertex more than once (a figure-eight) into simple loops.</summary>
    private static IEnumerable<int[]> SplitAtRepeats(List<int> loop)
    {
        var stack = new List<int>();
        var at = new Dictionary<int, int>();
        foreach (int v in loop)
        {
            if (at.TryGetValue(v, out int k))
            {
                // close the sub-loop v ... (back to v)
                int[] sub = stack.GetRange(k, stack.Count - k).ToArray();
                if (sub.Length >= 3)
                {
                    yield return sub;
                }

                for (int q = k + 1; q < stack.Count; q++)
                {
                    at.Remove(stack[q]);
                }

                stack.RemoveRange(k + 1, stack.Count - k - 1);
                continue;
            }

            at[v] = stack.Count;
            stack.Add(v);
        }

        if (stack.Count >= 3)
        {
            yield return stack.ToArray();
        }
    }

    /// <summary>Triangles merged into quads by the last <see cref="PairTriangles"/>.</summary>
    public static int LastPairedTriangles { get; private set; }

    /// <summary>
    /// Merges pairs of edge-adjacent triangles (left by many-to-one welds and caps) into quads, best-shaped first: a
    /// pair merges if every corner of the quad stays within 60° of square and the two triangles are within 40° of
    /// coplanar.
    /// </summary>
    public static QuadMesh PairTriangles(QuadMesh mesh)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        var faces = Enumerable.Range(0, mesh.FaceCount).Select(f => mesh.Face(f).ToArray()).ToList();
        var edgeFaces = new Dictionary<long, List<int>>(PackedEdgeComparer.Instance);
        for (int f = 0; f < faces.Count; f++)
        {
            if (faces[f].Length != 3)
            {
                continue;
            }

            for (int k = 0; k < 3; k++)
            {
                long key = EdgeKey(faces[f][k], faces[f][(k + 1) % 3]);
                if (!edgeFaces.TryGetValue(key, out List<int>? l))
                {
                    l = new List<int>();
                    edgeFaces[key] = l;
                }

                l.Add(f);
            }
        }

        Vector3 P(int v) => mesh.Positions[v];
        Vector3 Normal(int[] t) => Vector3.Cross(P(t[1]) - P(t[0]), P(t[2]) - P(t[0]));
        var options = new List<(double Score, int F, int G, int[] Quad)>();
        foreach (List<int> pair in edgeFaces.Values)
        {
            if (pair.Count != 2)
            {
                continue;
            }

            int[] t = faces[pair[0]], u = faces[pair[1]];
            // shared edge (a -> b) in t; u must run it b -> a (same winding)
            for (int k = 0; k < 3; k++)
            {
                int a = t[k], b = t[(k + 1) % 3], c = t[(k + 2) % 3];
                int m = Array.IndexOf(u, b);
                if (m < 0 || u[(m + 1) % 3] != a)
                {
                    continue;
                }

                int d = u[(m + 2) % 3];
                int[] quad = { a, d, b, c };
                if (!Normal(t).TryNormalize(out Vector3 nt) || !Normal(u).TryNormalize(out Vector3 nu) || Vector3.Dot(nt, nu) < System.Math.Cos(40 * System.Math.PI / 180))
                {
                    break;
                }

                double worst = 0.0;
                for (int q = 0; q < 4; q++)
                {
                    Vector3 e1 = P(quad[(q + 1) % 4]) - P(quad[q]), e0 = P(quad[(q + 3) % 4]) - P(quad[q]);
                    if (!e1.TryNormalize(out e1) || !e0.TryNormalize(out e0))
                    {
                        worst = 180;
                        break;
                    }

                    double ang = System.Math.Acos(System.Math.Clamp(Vector3.Dot(e0, e1), -1, 1)) * 180 / System.Math.PI;
                    worst = System.Math.Max(worst, System.Math.Abs(ang - 90));
                }

                if (worst <= 60)
                {
                    options.Add((worst, pair[0], pair[1], quad));
                }

                break;
            }
        }

        var used = new HashSet<int>();
        int merged = 0;
        foreach ((double _, int f, int g, int[] quad) in options.OrderBy(o => o.Score))
        {
            if (used.Contains(f) || used.Contains(g))
            {
                continue;
            }

            used.Add(f);
            used.Add(g);
            faces[f] = quad;
            faces[g] = Array.Empty<int>();
            merged++;
        }

        LastPairedTriangles = 2 * merged;
        return merged == 0 ? mesh : new QuadMesh(mesh.Positions, faces.Where(x => x.Length > 0).ToList());
    }

    /// <summary>
    /// Spatial test for "on or within a lattice step of a cut sheet" (input coordinates): curvature alignment is switched
    /// off there.
    /// </summary>
    public static Func<Vector3, bool> SheetMask(CutResult cut, double step)
    {
        ArgumentNullException.ThrowIfNull(cut);
        var cells = new HashSet<(int, int, int)>();
        (int, int, int) Key(Vector3 p) => ((int)System.Math.Floor(p.X / step), (int)System.Math.Floor(p.Y / step), (int)System.Math.Floor(p.Z / step));
        for (int t = 0; t < cut.TriangleSide.Length; t++)
        {
            if (cut.TriangleSide[t] < 0)
            {
                continue;
            }

            (int a, int b, int c) = cut.Mesh.Triangle(t);
            (int x, int y, int z) = Key((cut.Mesh.Positions[a] + cut.Mesh.Positions[b] + cut.Mesh.Positions[c]) / 3.0);
            for (int dx = -1; dx <= 1; dx++)
            {
                for (int dy = -1; dy <= 1; dy++)
                {
                    for (int dz = -1; dz <= 1; dz++)
                    {
                        cells.Add((x + dx, y + dy, z + dz));
                    }
                }
            }
        }

        return p => cells.Contains(Key(p));
    }

    // triangle walk: smallest corner of a new quad (degrees), smallest normal dot of its two halves (not folded), and
    // smallest normal dot between consecutive faces on a path (no turn beyond 90 degrees)
    private const double TriWalkMinAngle = 20.0;
    private const double TriWalkPlanar = 0.2;
    private const double TriWalkStep = 0.0;

    /// <summary>Triangle pairs turned into quads by the last <see cref="PairTrianglesThroughQuads"/>.</summary>
    public static int LastTrianglePairsJoined { get; private set; }

    /// <summary>
    /// Removes triangles in pairs. Welds that pair rim vertices many-to-one leave triangles; they come in pairs, but the two of a pair are often a few quads apart, or adjacent across a sheet's rim
    /// where merging would fold a quad over the edge. For each triangle the nearest other triangle is found through
    /// quads without turning more than 90 degrees between consecutive faces, up to <paramref name="maxHops"/> faces away; the
    /// triangle is walked to it (each triangle + quad pentagon is re-split so the triangle moves one face along) and the
    /// two are merged into a quad. A pair is changed only if every resulting quad keeps its corners within 20-160 degrees,
    /// is not folded (normal dot of its halves > 0.2) and creates no edge the mesh already has.
    /// </summary>
    public static QuadMesh PairTrianglesThroughQuads(QuadMesh mesh, int maxHops = 6)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        LastTrianglePairsJoined = 0;
        Vector3[] p = mesh.Positions;
        var faces = Enumerable.Range(0, mesh.FaceCount).Select(f => (int[]?)mesh.Face(f).ToArray()).ToList();
        var edgeFaces = new Dictionary<long, List<int>>(PackedEdgeComparer.Instance);
        void Link(int f)
        {
            int[] fc = faces[f]!;
            for (int k = 0; k < fc.Length; k++)
            {
                long key = EdgeKey(fc[k], fc[(k + 1) % fc.Length]);
                if (!edgeFaces.TryGetValue(key, out List<int>? l))
                {
                    l = new List<int>(2);
                    edgeFaces[key] = l;
                }

                l.Add(f);
            }
        }

        void Unlink(int f)
        {
            int[] fc = faces[f]!;
            for (int k = 0; k < fc.Length; k++)
            {
                long key = EdgeKey(fc[k], fc[(k + 1) % fc.Length]);
                if (edgeFaces.TryGetValue(key, out List<int>? l))
                {
                    l.Remove(f);
                    if (l.Count == 0)
                    {
                        edgeFaces.Remove(key);
                    }
                }
            }
        }

        for (int f = 0; f < faces.Count; f++)
        {
            Link(f);
        }

        Vector3 Normal(int[] fc)
        {
            Vector3 n = Vector3.Zero;
            for (int k = 0; k < fc.Length; k++)
            {
                Vector3 a = p[fc[k]], b = p[fc[(k + 1) % fc.Length]];
                n += new Vector3((a.Y - b.Y) * (a.Z + b.Z), (a.Z - b.Z) * (a.X + b.X), (a.X - b.X) * (a.Y + b.Y));
            }

            return n.TryNormalize(out Vector3 u) ? u : Vector3.Zero;
        }

        IEnumerable<int> Neighbours(int f)
        {
            int[] fc = faces[f]!;
            for (int k = 0; k < fc.Length; k++)
            {
                if (edgeFaces.TryGetValue(EdgeKey(fc[k], fc[(k + 1) % fc.Length]), out List<int>? l) && l.Count == 2)
                {
                    yield return l[0] == f ? l[1] : l[0];
                }
            }
        }

        // union of two faces sharing exactly one edge, in the winding of the first
        int[]? Merge(int[] a, int[] b)
        {
            for (int i = 0; i < a.Length; i++)
            {
                int u = a[i], v = a[(i + 1) % a.Length];
                int k = Array.IndexOf(b, v);
                if (k < 0 || b[(k + 1) % b.Length] != u)
                {
                    continue;
                }

                var poly = new List<int>();
                for (int s = 1; s <= a.Length; s++)
                {
                    poly.Add(a[(i + s) % a.Length]); // v ... u
                }

                for (int s = 2; s < b.Length; s++)
                {
                    poly.Add(b[(k + s) % b.Length]); // b's path from u back to v, endpoints excluded
                }

                return poly.Distinct().Count() == poly.Count ? poly.ToArray() : null;
            }

            return null;
        }

        bool GoodQuad(int[] q)
        {
            for (int k = 0; k < 4; k++)
            {
                Vector3 u = p[q[(k + 3) % 4]] - p[q[k]], w = p[q[(k + 1) % 4]] - p[q[k]];
                double lu = u.Length, lw = w.Length;
                if (lu < 1e-12 || lw < 1e-12)
                {
                    return false;
                }

                double ang = System.Math.Acos(System.Math.Clamp(Vector3.Dot(u, w) / (lu * lw), -1.0, 1.0)) * 180.0 / System.Math.PI;
                if (ang < TriWalkMinAngle || ang > 180.0 - TriWalkMinAngle)
                {
                    return false;
                }
            }

            Vector3 n1 = Vector3.Cross(p[q[1]] - p[q[0]], p[q[2]] - p[q[0]]), n2 = Vector3.Cross(p[q[2]] - p[q[0]], p[q[3]] - p[q[0]]);
            return n1.TryNormalize(out Vector3 a) && n2.TryNormalize(out Vector3 b) && Vector3.Dot(a, b) > TriWalkPlanar;
        }

        // repeated while it still joins pairs: each join reshapes the neighbourhood and can open a path for another
        for (int round = 0; round < 4; round++)
        {
            int before = LastTrianglePairsJoined;
            for (int t = 0; t < faces.Count; t++)
            {
                if (faces[t] is not { Length: 3 })
                {
                    continue;
                }

                // nearest other triangle through quads, without stepping across a fold
                var parent = new Dictionary<int, int> { [t] = -1 };
                var frontier = new List<int> { t };
                var partners = new List<int>();
                for (int depth = 0; depth < maxHops && partners.Count < 3 && frontier.Count > 0; depth++)
                {
                    var nextFrontier = new List<int>();
                    foreach (int f in frontier)
                    {
                        Vector3 nf = Normal(faces[f]!);
                        foreach (int g in Neighbours(f))
                        {
                            if (parent.ContainsKey(g) || faces[g] is null || Vector3.Dot(nf, Normal(faces[g]!)) < TriWalkStep)
                            {
                                continue;
                            }

                            parent[g] = f;
                            if (faces[g]!.Length == 3)
                            {
                                partners.Add(g);
                                continue;
                            }

                            if (faces[g]!.Length == 4)
                            {
                                nextFrontier.Add(g);
                            }
                        }

                    }

                    frontier = nextFrontier;
                }

                if (partners.Count == 0)
                {
                    continue;
                }

                // up to three partners, nearest first; the first whose walk passes the checks is used
                foreach (int found in partners)
                {
                    var path = new List<int>();
                    for (int f = found; f >= 0; f = parent[f])
                    {
                        path.Add(f);
                    }

                    path.Reverse(); // t, quads..., found

                    // walk the triangle along the path on copies (both re-splits tried at each step, depth first), then
                    // merge it with the partner
                    var made = new List<int[]>();
                    var newEdges = new HashSet<long>(PackedEdgeComparer.Instance);
                    int[]? last = null;
                    bool Walk(int k, int[] tri)
                    {
                        if (k + 1 >= path.Count)
                        {
                            int[]? q = Merge(tri, faces[found]!);
                            if (q is { Length: 4 } && GoodQuad(q))
                            {
                                last = q;
                                return true;
                            }

                            return false;
                        }

                        int[]? pent = Merge(tri, faces[path[k]]!);
                        if (pent is not { Length: 5 })
                        {
                            return false;
                        }

                        // the new triangle must hold the edge shared with the next face on the path
                        int[] next = faces[path[k + 1]]!;
                        for (int i = 0; i < 5; i++)
                        {
                            int[] nt = { pent[i], pent[(i + 1) % 5], pent[(i + 2) % 5] };
                            int[] nq = { pent[(i + 2) % 5], pent[(i + 3) % 5], pent[(i + 4) % 5], pent[i] };
                            bool holds = false;
                            for (int e = 0; e < 2; e++)
                            {
                                int ix = Array.IndexOf(next, nt[e]);
                                holds |= ix >= 0 && next[(ix + next.Length - 1) % next.Length] == nt[e + 1]; // next runs y -> x
                            }

                            // the split edge must be new: not in the mesh, and not made earlier in this walk
                            long diag = EdgeKey(pent[i], pent[(i + 2) % 5]);
                            if (!holds || edgeFaces.ContainsKey(diag) || newEdges.Contains(diag) || !GoodQuad(nq))
                            {
                                continue;
                            }

                            made.Add(nq);
                            newEdges.Add(diag);
                            if (Walk(k + 1, nt))
                            {
                                return true;
                            }

                            made.RemoveAt(made.Count - 1);
                            newEdges.Remove(diag);
                        }

                        return false;
                    }

                    if (!Walk(1, faces[t]!) || last is null)
                    {
                        continue;
                    }

                    // apply: the path's faces are replaced by the made quads and the merged pair
                    foreach (int f in path)
                    {
                        Unlink(f);
                        faces[f] = null;
                    }

                    made.Add(last);
                    foreach (int[] q in made)
                    {
                        faces.Add(q);
                        Link(faces.Count - 1);
                    }

                    LastTrianglePairsJoined++;
                    break;
                }
            }

            if (LastTrianglePairsJoined == before)
            {
                break;
            }
        }

        return LastTrianglePairsJoined == 0 ? mesh : new QuadMesh(p, faces.Where(f => f is not null).Select(f => f!).ToList());
    }

    private static void DebugDump(string? dir, string name, QuadMesh mesh)
    {
        if (string.IsNullOrEmpty(dir))
        {
            return;
        }

        Directory.CreateDirectory(dir);
        using var w = new StreamWriter(Path.Combine(dir, name + ".obj"));
        foreach (Vector3 p in mesh.Positions)
        {
            w.WriteLine(FormattableString.Invariant($"v {p.X:R} {p.Y:R} {p.Z:R}"));
        }

        for (int f = 0; f < mesh.FaceCount; f++)
        {
            w.WriteLine("f " + string.Join(' ', mesh.Face(f).ToArray().Select(v => (v + 1).ToString(System.Globalization.CultureInfo.InvariantCulture))));
        }
    }
}
