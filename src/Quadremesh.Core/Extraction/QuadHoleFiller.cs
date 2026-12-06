using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;

namespace Quadremesh.Core.Extraction;

/// <summary>
/// Port of QuadriFlow's <c>Parametrizer::FixHoles</c> (parametrizer-flip.cpp:72–166) + the
/// <c>QuadEnergy</c> polygon quadrangulator (11–70). The integer-grid extractor leaves small boundary
/// loops wherever a residual parametrization foldover (a negative-area lattice cell FixFlip could not
/// clear — common where sharp-edge locks freeze the offsets near a crease) prevents a quad cell from
/// closing. This walks every boundary loop of the extracted quad mesh and, for loops short enough to be
/// such an artifact (&lt; 25 boundary edges), fills them with the minimal-corner-angle quadrangulation,
/// skipping any quad that would duplicate an existing directed edge. Closed inputs whose extraction is
/// already watertight (sphere/torus) have no boundary loops, so this is a no-op there.
/// Reimplemented clean-room from QuadriFlow (MIT, read for understanding only).
/// </summary>
internal static class QuadHoleFiller
{
    /// <summary>Boundary loops longer than this are treated as genuine open boundaries, not artifacts.</summary>
    private const int MaxLoopVertices = 25;

    private static Vector3[] _o = Array.Empty<Vector3>();
    private static Vector3[] _n = Array.Empty<Vector3>();

    // Diagnostics for the foldover/hole investigation.
    internal static List<int> LastLoopSizes { get; } = new();

    /// <summary>Boundary loops skipped because the walk hit a pinched vertex (diagnostic, last <see cref="Fill"/>).</summary>
    internal static int LastUnwalkableLoops { get; private set; }

    internal static int LastQuadsAdded { get; private set; }

    /// <summary>Fills small boundary-loop holes; returns the (possibly augmented) mesh.</summary>
    public static QuadMesh Fill(QuadMesh mesh) => Fill(mesh, isOpening: null);

    /// <summary>
    /// <see cref="Fill(QuadMesh)"/>, leaving alone any loop <paramref name="isOpening"/> reports as a genuine opening
    /// of the input (given the loop's vertex positions). QuadriFlow fills every short loop; on an open scan that also
    /// seals small real openings, which this predicate prevents.
    /// </summary>
    public static QuadMesh Fill(QuadMesh mesh, Func<IReadOnlyList<Vector3>, bool>? isOpening)
    {
        ArgumentNullException.ThrowIfNull(mesh);

        // The extractor emits pure quads; bail (unchanged) if anything else slipped through, since the
        // dedge bookkeeping below assumes 4 corners per face.
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            if (mesh.FaceSize(f) != 4)
            {
                return mesh;
            }
        }

        var faces = new List<int[]>(mesh.FaceCount);
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            faces.Add(new[] { fc[0], fc[1], fc[2], fc[3] });
        }

        _o = mesh.Positions;
        _n = ComputeVertexNormals(_o, faces);

        int[] e2e = BuildDedgeTwins(faces, _o.Length);

        // Quad_edges: every directed edge currently present. A candidate fill quad is rejected if it
        // would re-add one (that would fold the new quad back onto an existing face).
        var quadEdges = new HashSet<long>(PackedEdgeComparer.Instance);
        foreach (int[] q in faces)
        {
            for (int j = 0; j < 4; j++)
            {
                quadEdges.Add(Key(q[j], q[(j + 1) % 4]));
            }
        }

        var detected = new bool[faces.Count * 4];
        int added = 0;
        LastLoopSizes.Clear();
        LastUnwalkableLoops = 0;
        for (int i = 0; i < e2e.Length; i++)
        {
            if (detected[i] || e2e[i] != -1)
            {
                continue;
            }

            var loopEdges = new List<int>();
            int cur = i;
            bool walkable = true;
            while (!detected[cur])
            {
                detected[cur] = true;
                loopEdges.Add(cur);
                cur = NextInFace(cur);

                // Rotate around the vertex to the next boundary dedge. At a pinched (non-manifold) vertex the
                // rotation can cycle without ever reaching one; bound it by the dedge count and give up on this
                // loop instead of spinning forever (crease locks in -sharp mode produce such vertices).
                int guard = e2e.Length;
                while (e2e[cur] != -1 && guard-- > 0)
                {
                    cur = e2e[cur];
                    cur = NextInFace(cur);
                }

                if (e2e[cur] != -1)
                {
                    walkable = false;
                    break;
                }
            }

            if (!walkable)
            {
                LastUnwalkableLoops++;
                continue;
            }

            var loopVerts = new List<int>(loopEdges.Count);
            foreach (int le in loopEdges)
            {
                loopVerts.Add(faces[le / 4][le % 4]);
            }

            LastLoopSizes.Add(loopVerts.Count);
            if (loopVerts.Count < MaxLoopVertices && !IsOpening(isOpening, loopVerts, _o))
            {
                added += FillLoop(loopVerts, quadEdges, faces);
            }
        }

        LastQuadsAdded = added;
        if (added == 0)
        {
            return mesh;
        }

        return new QuadMesh(_o, faces);
    }

    /// <summary>Triangles added by the last <see cref="CloseOddBoundaryLoops"/> call.</summary>
    internal static int LastOddTrianglesAdded { get; private set; }

    /// <summary>
    /// Last-resort closer for short boundary loops that survive <see cref="Fill"/> and
    /// <see cref="CloseOddBoundaryLoops"/> (typically at crease junctions in -sharp mode, where the dedge walk meets a
    /// pinched vertex). Each closed loop of 3..<see cref="MaxLoopVertices"/>-1 vertices, found by following directed
    /// boundary edges, is fanned from a new centre vertex: quads two loop vertices at a time, plus one triangle for an
    /// odd loop. Loops through a vertex with more than one outgoing boundary edge are left alone, as are long loops
    /// (genuine open boundaries). New faces run against the loop's boundary edges, so orientation stays consistent.
    /// </summary>
    public static QuadMesh CloseRemainingSmallLoops(QuadMesh mesh) => CloseRemainingSmallLoops(mesh, isOpening: null);

    /// <summary><see cref="CloseRemainingSmallLoops(QuadMesh)"/>, skipping loops that are genuine input openings.</summary>
    public static QuadMesh CloseRemainingSmallLoops(QuadMesh mesh, Func<IReadOnlyList<Vector3>, bool>? isOpening)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        var faces = new List<int[]>(mesh.FaceCount);
        var directed = new HashSet<long>(PackedEdgeComparer.Instance);
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            int[] face = mesh.Face(f).ToArray();
            faces.Add(face);
            for (int j = 0; j < face.Length; j++)
            {
                directed.Add(Key(face[j], face[(j + 1) % face.Length]));
            }
        }

        // Boundary half-edges (a -> b with no b -> a), indexed by their start vertex.
        var outgoing = new Dictionary<int, List<int>>();
        foreach (int[] face in faces)
        {
            for (int j = 0; j < face.Length; j++)
            {
                int a = face[j];
                int b = face[(j + 1) % face.Length];
                if (directed.Contains(Key(b, a)))
                {
                    continue;
                }

                if (!outgoing.TryGetValue(a, out List<int>? list))
                {
                    list = new List<int>(1);
                    outgoing[a] = list;
                }

                list.Add(b);
            }
        }

        var positions = new List<Vector3>(mesh.Positions);
        var used = new HashSet<int>();
        int closed = 0;
        foreach (int start in outgoing.Keys.OrderBy(k => k))
        {
            if (used.Contains(start) || outgoing[start].Count != 1)
            {
                continue;
            }

            var loop = new List<int> { start };
            int cur = outgoing[start][0];
            bool ok = true;
            while (cur != start)
            {
                if (loop.Count >= MaxLoopVertices || !outgoing.TryGetValue(cur, out List<int>? next) || next.Count != 1 || used.Contains(cur))
                {
                    ok = false;
                    break;
                }

                loop.Add(cur);
                cur = next[0];
            }

            if (!ok || loop.Count < 3 || IsOpening(isOpening, loop, mesh.Positions))
            {
                continue;
            }

            foreach (int v in loop)
            {
                used.Add(v);
            }

            Vector3 centre = Vector3.Zero;
            foreach (int v in loop)
            {
                centre += positions[v];
            }

            int c = positions.Count;
            positions.Add(centre / loop.Count);
            int n = loop.Count;
            int i0 = 0;
            for (; i0 + 2 <= n; i0 += 2)
            {
                // Quad (c, v[i+2], v[i+1], v[i]) runs against the boundary edges v[i]->v[i+1]->v[i+2].
                faces.Add(new[] { c, loop[(i0 + 2) % n], loop[i0 + 1], loop[i0] });
            }

            if (n % 2 == 1)
            {
                faces.Add(new[] { c, loop[0], loop[n - 1] });
            }

            closed++;
        }

        LastSmallLoopsClosed = closed;
        return closed == 0 ? mesh : new QuadMesh(positions.ToArray(), faces);
    }

    private static bool IsOpening(Func<IReadOnlyList<Vector3>, bool>? isOpening, IReadOnlyList<int> loop, Vector3[] positions)
    {
        if (isOpening is null)
        {
            return false;
        }

        var p = new Vector3[loop.Count];
        for (int i = 0; i < loop.Count; i++)
        {
            p[i] = positions[loop[i]];
        }

        return isOpening(p);
    }

    /// <summary>Loops closed by the last <see cref="CloseRemainingSmallLoops"/> call (diagnostic).</summary>
    internal static int LastSmallLoopsClosed { get; private set; }

    /// <summary>
    /// Robustness pass (run AFTER FixValence, on an all-quad mesh): closes any short ODD-length boundary loop
    /// that <see cref="Fill"/> left open. A quad mesh cannot tile an odd boundary, so at coarse resolution the
    /// integer extraction can leave small triangular holes — QuadriFlow leaves them too (its FixHoles routes
    /// odd loops through the same quadrangulator, which can't fill them). We cut ONE triangle off each short
    /// odd loop (so the output is quad-DOMINANT by a handful of triangles, not pure-quad) and quad-fill any
    /// even remainder, guaranteeing a watertight result at any resolution. No-op when every loop is even
    /// (the common case — and always, with the resolution headroom in <see cref="FaithfulPipeline"/>).
    /// </summary>
    public static QuadMesh CloseOddBoundaryLoops(QuadMesh mesh) => CloseOddBoundaryLoops(mesh, isOpening: null);

    /// <summary><see cref="CloseOddBoundaryLoops(QuadMesh)"/>, skipping loops that are genuine input openings.</summary>
    public static QuadMesh CloseOddBoundaryLoops(QuadMesh mesh, Func<IReadOnlyList<Vector3>, bool>? isOpening)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        LastOddTrianglesAdded = 0;

        // The dedge bookkeeping below assumes 4 corners per face; bail if anything else slipped through.
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            if (mesh.FaceSize(f) != 4)
            {
                return mesh;
            }
        }

        var faces = new List<int[]>(mesh.FaceCount);
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            ReadOnlySpan<int> fc = mesh.Face(f);
            faces.Add(new[] { fc[0], fc[1], fc[2], fc[3] });
        }

        _o = mesh.Positions;
        _n = ComputeVertexNormals(_o, faces);
        int[] e2e = BuildDedgeTwins(faces, _o.Length);

        var quadEdges = new HashSet<long>(PackedEdgeComparer.Instance);
        foreach (int[] q in faces)
        {
            for (int j = 0; j < 4; j++)
            {
                quadEdges.Add(Key(q[j], q[(j + 1) % 4]));
            }
        }

        var added = new List<int[]>();
        var detected = new bool[faces.Count * 4];
        for (int i = 0; i < e2e.Length; i++)
        {
            if (detected[i] || e2e[i] != -1)
            {
                continue;
            }

            var loopEdges = new List<int>();
            int cur = i;
            bool walkable = true;
            while (!detected[cur])
            {
                detected[cur] = true;
                loopEdges.Add(cur);
                cur = NextInFace(cur);
                int guard = e2e.Length;
                while (e2e[cur] != -1 && guard-- > 0)
                {
                    cur = e2e[cur];
                    cur = NextInFace(cur);
                }

                if (e2e[cur] != -1)
                {
                    walkable = false;
                    break;
                }
            }

            if (!walkable)
            {
                continue;
            }

            // Even loops were handled by Fill; long loops are genuine open boundaries, not artifacts.
            if (loopEdges.Count % 2 == 0 || loopEdges.Count >= MaxLoopVertices || loopEdges.Count < 3)
            {
                continue;
            }

            var lv = new List<int>(loopEdges.Count);
            foreach (int le in loopEdges)
            {
                lv.Add(faces[le / 4][le % 4]);
            }

            if (IsOpening(isOpening, lv, _o))
            {
                continue;
            }

            // Cut one triangle (reversed winding, so its edges twin the boundary half-edges); this leaves an
            // even remainder loop [lv0, lv2, lv3, …] that the quadrangulator can tile.
            AddIfNoClash(new[] { lv[0], lv[2], lv[1] }, quadEdges, added);
            if (lv.Count > 3)
            {
                var remainder = new List<int> { lv[0] };
                for (int k = 2; k < lv.Count; k++)
                {
                    remainder.Add(lv[k]);
                }

                var quads = new List<int[]>();
                QuadEnergy(remainder, quads);
                foreach (int[] p in quads)
                {
                    AddIfNoClash(p, quadEdges, added);
                }
            }
        }

        if (added.Count == 0)
        {
            return mesh;
        }

        faces.AddRange(added);
        return new QuadMesh(_o, faces);
    }

    private static void AddIfNoClash(int[] face, HashSet<long> quadEdges, List<int[]> added)
    {
        for (int j = 0; j < face.Length; j++)
        {
            if (quadEdges.Contains(Key(face[j], face[(j + 1) % face.Length])))
            {
                return;
            }
        }

        for (int j = 0; j < face.Length; j++)
        {
            quadEdges.Add(Key(face[j], face[(j + 1) % face.Length]));
        }

        if (face.Length == 3)
        {
            LastOddTrianglesAdded++;
        }

        added.Add(face);
    }

    /// <summary>Port of <c>FixHoles(loop_vertices)</c>: split a boundary walk into even sub-loops, then fill each.</summary>
    private static int FillLoop(List<int> loopVertices, HashSet<long> quadEdges, List<int[]> faces)
    {
        // Split the walk at repeated vertices into simple even-length sub-loops (a figure-eight boundary
        // shares a pinch vertex; each lobe is filled separately).
        var loops = new List<List<int>>();
        var mapLoops = new Dictionary<int, int>();
        for (int i = 0; i < loopVertices.Count; i++)
        {
            int v = loopVertices[i];
            if (mapLoops.TryGetValue(v, out int j))
            {
                var sub = new List<int>();
                if (i - j > 3 && (i - j) % 2 == 0)
                {
                    for (int k = j; k < i; k++)
                    {
                        if (mapLoops.ContainsKey(loopVertices[k]))
                        {
                            sub.Add(loopVertices[k]);
                            mapLoops.Remove(loopVertices[k]);
                        }
                    }
                }

                loops.Add(sub);
            }

            mapLoops[v] = i;
        }

        if (mapLoops.Count >= 3)
        {
            var sub = new List<int>();
            for (int k = 0; k < loopVertices.Count; k++)
            {
                if (mapLoops.ContainsKey(loopVertices[k]))
                {
                    sub.Add(loopVertices[k]);
                    mapLoops.Remove(loopVertices[k]);
                }
            }

            loops.Add(sub);
        }

        int added = 0;
        foreach (List<int> loop in loops)
        {
            if (loop.Count == 0)
            {
                continue;
            }

            var quads = new List<int[]>();
            QuadEnergy(loop, quads);
            foreach (int[] p in quads)
            {
                bool clash = false;
                for (int j = 0; j < 4; j++)
                {
                    if (quadEdges.Contains(Key(p[j], p[(j + 1) % 4])))
                    {
                        clash = true;
                        break;
                    }
                }

                if (!clash)
                {
                    for (int j = 0; j < 4; j++)
                    {
                        quadEdges.Add(Key(p[j], p[(j + 1) % 4]));
                    }

                    faces.Add(p);
                    added++;
                }
            }
        }

        return added;
    }

    /// <summary>
    /// Port of <c>QuadEnergy</c>: recursively quadrangulate the polygon <paramref name="loopVertices"/>
    /// minimising the sum of squared corner-angle deviations (a 90°-corner preference), appending the
    /// chosen quads to <paramref name="resQuads"/> and returning the energy.
    /// </summary>
    private static double QuadEnergy(List<int> loopVertices, List<int[]> resQuads)
    {
        int n = loopVertices.Count;
        if (n < 4)
        {
            return 0;
        }

        if (n == 4)
        {
            double energy = 0;
            for (int j = 0; j < 4; j++)
            {
                int v0 = loopVertices[j];
                int v2 = loopVertices[(j + 1) % 4];
                int v1 = loopVertices[(j + 3) % 4];

                // Coincident loop vertices (degenerate corner) → treat as a zero direction, mirroring
                // Eigen's non-throwing normalized(); the corner then contributes ~0 to the energy.
                _ = (_o[v1] - _o[v0]).TryNormalize(out Vector3 pt1);
                _ = (_o[v2] - _o[v0]).TryNormalize(out Vector3 pt2);
                Vector3 cross = Vector3.Cross(pt1, pt2);
                double sina = cross.Length;
                if (Vector3.Dot(cross, _n[v0]) < 0)
                {
                    sina = -sina;
                }

                double cosa = Vector3.Dot(pt1, pt2);
                double angle = System.Math.Atan2(sina, cosa) / System.Math.PI * 180.0;
                if (angle < 0)
                {
                    angle = 360 + angle;
                }

                energy += angle * angle;
            }

            resQuads.Add(new[] { loopVertices[0], loopVertices[3], loopVertices[2], loopVertices[1] });
            return energy;
        }

        double maxEnergy = 1e30;
        for (int seg1 = 2; seg1 < n; seg1 += 2)
        {
            for (int seg2 = seg1 + 1; seg2 < n; seg2 += 2)
            {
                var quads = new List<int[]>[4];
                for (int i = 0; i < 4; i++)
                {
                    quads[i] = new List<int[]>();
                }

                var center = new List<int> { loopVertices[0], loopVertices[1], loopVertices[seg1], loopVertices[seg2] };
                double energy = QuadEnergy(center, quads[0]);

                if (seg1 > 2)
                {
                    var v = loopVertices.GetRange(1, seg1 - 1);
                    v.Add(loopVertices[seg1]);
                    energy += QuadEnergy(v, quads[1]);
                }

                if (seg2 != seg1 + 1)
                {
                    var v = loopVertices.GetRange(seg1, seg2 - seg1);
                    v.Add(loopVertices[seg2]);
                    energy += QuadEnergy(v, quads[2]);
                }

                if (seg2 + 1 != n)
                {
                    var v = loopVertices.GetRange(seg2, n - seg2);
                    v.Add(loopVertices[0]);
                    energy += QuadEnergy(v, quads[3]);
                }

                if (maxEnergy > energy)
                {
                    maxEnergy = energy;
                    resQuads.Clear();
                    for (int i = 0; i < 4; i++)
                    {
                        resQuads.AddRange(quads[i]);
                    }
                }
            }
        }

        return maxEnergy;
    }

    private static int NextInFace(int e) => (e / 4 * 4) + ((e + 1) % 4);

    private static long Key(int a, int b) => ((long)a << 32) | (uint)b;

    /// <summary>Directed-dedge twin map (face*4+corner → opposite dedge, −1 on a boundary).</summary>
    private static int[] BuildDedgeTwins(List<int[]> faces, int vertexCount)
    {
        var dedgeOf = new Dictionary<long, int>(faces.Count * 4, PackedEdgeComparer.Instance);
        for (int f = 0; f < faces.Count; f++)
        {
            int[] q = faces[f];
            for (int j = 0; j < 4; j++)
            {
                dedgeOf[Key(q[j], q[(j + 1) % 4])] = (f * 4) + j;
            }
        }

        var e2e = new int[faces.Count * 4];
        for (int f = 0; f < faces.Count; f++)
        {
            int[] q = faces[f];
            for (int j = 0; j < 4; j++)
            {
                e2e[(f * 4) + j] = dedgeOf.TryGetValue(Key(q[(j + 1) % 4], q[j]), out int twin) ? twin : -1;
            }
        }

        return e2e;
    }

    private static Vector3[] ComputeVertexNormals(Vector3[] pos, List<int[]> faces)
    {
        var normals = new Vector3[pos.Length];
        foreach (int[] q in faces)
        {
            // Newell's method over the quad gives a robust normal even for non-planar cells.
            var nrm = Vector3.Zero;
            for (int j = 0; j < 4; j++)
            {
                Vector3 a = pos[q[j]];
                Vector3 b = pos[q[(j + 1) % 4]];
                nrm += new Vector3(
                    (a.Y - b.Y) * (a.Z + b.Z),
                    (a.Z - b.Z) * (a.X + b.X),
                    (a.X - b.X) * (a.Y + b.Y));
            }

            for (int j = 0; j < 4; j++)
            {
                normals[q[j]] += nrm;
            }
        }

        for (int v = 0; v < normals.Length; v++)
        {
            double len = normals[v].Length;
            normals[v] = len > 1e-20 ? normals[v] / len : new Vector3(0, 0, 1);
        }

        return normals;
    }
}
