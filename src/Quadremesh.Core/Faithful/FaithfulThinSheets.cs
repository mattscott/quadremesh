using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Extraction;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// Keeps sheets thinner than a quad (cloth flaps, capes, fins) through the faithful pipeline by remeshing an
/// inflated copy of the input and mapping the result back onto the true surface.
/// </summary>
/// <remarks>
/// <para>The integer-grid solve is unstable where a surface folds back on itself within one lattice step: the
/// lattice points of a sheet's front and back faces round together, the field over the sheet distorts, and whole
/// flaps are dropped or torn at extraction (reference QuadriFlow loses them as well). On generated characters these
/// sheets are a quarter to half a quad thick.</para>
/// <para><see cref="Inflate"/> measures each vertex's thickness (ray along the inward normal to the opposite face) and
/// pushes thin regions outward along their normals until the sheet is about one lattice step thick. The push is
/// spread and smoothed so the inflated surface stays fair, and capped at half the clearance to whatever lies outside
/// it (a neighbouring sheet or limb) so inflated parts never interpenetrate. Connectivity is unchanged, which is what
/// makes the way back exact: <see cref="Deflate"/> takes each output vertex's closest point on the inflated surface
/// (triangle + barycentric coordinates) and places it at the same barycentric point of the same triangle of the
/// original — no vertex can jump to a neighbouring surface the way a nearest-point snap onto the original would.</para>
/// </remarks>
public static class FaithfulThinSheets
{
    // lattice steps / max push as a share of the outside clearance (QUADREMESH_THIN_TARGET / _CLEAR override, experiments)
    private static readonly double TargetThickness = EnvOr("QUADREMESH_THIN_TARGET", 1.0);
    private static readonly double ClearanceShare = EnvOr("QUADREMESH_THIN_CLEAR", 0.5);

    private static double EnvOr(string name, double fallback) =>
        double.TryParse(Environment.GetEnvironmentVariable(name), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out double v) ? v : fallback;

    /// <summary>Vertices placed by the nearest-original fallback in the last <see cref="Deflate(QuadMesh,TriangleMesh,TriangleMesh,double)"/>.</summary>
    public static int LastDeflateFallbacks { get; private set; }

    /// <summary>Vertices pushed by the last <see cref="Inflate"/> call (diagnostics).</summary>
    public static int LastInflatedVertices { get; private set; }

    /// <summary>
    /// Returns the inflated copy of <paramref name="input"/> (same triangles), or <c>null</c> when no part of it is
    /// thinner than the lattice step for <paramref name="targetFaces"/> quads.
    /// </summary>
    public static TriangleMesh? Inflate(TriangleMesh input, int targetFaces)
    {
        ArgumentNullException.ThrowIfNull(input);
        Vector3[] v = input.Positions;
        int[] idx = input.Indices;
        int n = v.Length;
        LastInflatedVertices = 0;
        if (n == 0 || targetFaces <= 0)
        {
            return null;
        }

        // area-weighted vertex normals, surface area, adjacency
        var normal = new Vector3[n];
        double area = 0.0;
        var nbr = new HashSet<int>[n];
        for (int i = 0; i < n; i++)
        {
            nbr[i] = new HashSet<int>();
        }

        for (int t = 0; t < idx.Length; t += 3)
        {
            int a = idx[t], b = idx[t + 1], c = idx[t + 2];
            Vector3 fn = Vector3.Cross(v[b] - v[a], v[c] - v[a]);
            area += 0.5 * fn.Length;
            normal[a] += fn;
            normal[b] += fn;
            normal[c] += fn;
            nbr[a].Add(b); nbr[a].Add(c);
            nbr[b].Add(a); nbr[b].Add(c);
            nbr[c].Add(a); nbr[c].Add(b);
        }

        for (int i = 0; i < n; i++)
        {
            normal[i] = normal[i].TryNormalize(out Vector3 u) ? u : Vector3.Zero;
        }

        double step = System.Math.Sqrt(area / targetFaces);
        double want = TargetThickness * step;
        double eps = 1e-4 * step;
        Bvh bvh = Bvh.Build(input);

        // thickness (inward) and clearance (outward)
        var push = new double[n];
        var clear = new double[n];
        Parallel.For(0, n, i =>
        {
            Vector3 nn = normal[i];
            if (nn.LengthSquared == 0.0)
            {
                clear[i] = double.PositiveInfinity;
                return;
            }

            double thick = bvh.Raycast(v[i] - (nn * eps), -nn);
            push[i] = thick < want ? System.Math.Min(0.5 * (want - thick), 0.5 * want) : 0.0;
            clear[i] = bvh.Raycast(v[i] + (nn * eps), nn);
        });

        if (!push.Any(p => p > 0.0))
        {
            return null;
        }

        // spread (so the whole sheet moves, not just measured points) then fair the push field
        var next = new double[n];
        for (int pass = 0; pass < 10; pass++)
        {
            for (int i = 0; i < n; i++)
            {
                double mean = 0.0;
                foreach (int j in nbr[i])
                {
                    mean += push[j];
                }

                mean = nbr[i].Count > 0 ? mean / nbr[i].Count : 0.0;
                next[i] = System.Math.Max(0.5 * push[i], mean);
            }

            (push, next) = (next, push);
        }

        for (int pass = 0; pass < 5; pass++)
        {
            for (int i = 0; i < n; i++)
            {
                double mean = 0.0;
                foreach (int j in nbr[i])
                {
                    mean += push[j];
                }

                next[i] = nbr[i].Count > 0 ? (0.5 * push[i]) + (0.5 * mean / nbr[i].Count) : push[i];
            }

            (push, next) = (next, push);
        }

        var outV = new Vector3[n];
        int moved = 0;
        for (int i = 0; i < n; i++)
        {
            double p = System.Math.Min(push[i], ClearanceShare * clear[i]);
            if (p > 1e-3 * step)
            {
                moved++;
            }

            outV[i] = v[i] + (normal[i] * System.Math.Max(0.0, p));
        }

        LastInflatedVertices = moved;
        return moved == 0 ? null : new TriangleMesh(outV, (int[])idx.Clone());
    }

    /// <summary>Maps <paramref name="mesh"/> from the inflated surface back onto the original (same triangles).</summary>
    public static QuadMesh Deflate(QuadMesh mesh, TriangleMesh inflated, TriangleMesh original) =>
        Deflate(mesh, inflated, original, double.PositiveInfinity);

    /// <summary>
    /// <see cref="Deflate(QuadMesh,TriangleMesh,TriangleMesh)"/> with a safeguard: where the inflated surface folds over
    /// itself (rims of strongly pushed sheets), the closest inflated triangle can belong to the wrong part of the sheet
    /// and the barycentric transfer then drags the vertex far inward — peeling the sheet from its edges (a character's front
    /// flap lost half its width this way). If the transferred point lands more than <paramref name="tolerance"/> farther
    /// from the vertex than the closest point of the original surface, the closest original point is used instead.
    /// Genuine deflation moves a vertex by at most the inflation push (half a lattice step), so tolerance = half a step
    /// only catches the fold cases.
    /// </summary>
    public static QuadMesh Deflate(QuadMesh mesh, TriangleMesh inflated, TriangleMesh original, double tolerance)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        ArgumentNullException.ThrowIfNull(inflated);
        ArgumentNullException.ThrowIfNull(original);
        Bvh bvh = Bvh.Build(inflated);
        Bvh orig = double.IsPositiveInfinity(tolerance) ? bvh : Bvh.Build(original);
        int[] idx = inflated.Indices;
        var positions = new Vector3[mesh.VertexCount];
        int fallbacks = 0;
        Parallel.For(0, mesh.VertexCount, k =>
        {
            Vector3 q = mesh.Positions[k];
            Vector3 p = bvh.ClosestPoint(q, out _, out int t);
            Vector3 a = inflated.Positions[idx[t * 3]], b = inflated.Positions[idx[(t * 3) + 1]], c = inflated.Positions[idx[(t * 3) + 2]];
            (double wa, double wb, double wc) = Barycentric(p, a, b, c);
            Vector3 mapped = (original.Positions[idx[t * 3]] * wa) + (original.Positions[idx[(t * 3) + 1]] * wb) + (original.Positions[idx[(t * 3) + 2]] * wc);
            if (!double.IsPositiveInfinity(tolerance))
            {
                Vector3 nearest = orig.ClosestPoint(q, out double dn2);
                if ((mapped - q).Length > System.Math.Sqrt(dn2) + tolerance)
                {
                    mapped = nearest;
                    Interlocked.Increment(ref fallbacks);
                }
            }

            positions[k] = mapped;
        });
        LastDeflateFallbacks = fallbacks;

        var faces = new int[mesh.FaceCount][];
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            faces[f] = mesh.Face(f).ToArray();
        }

        return new QuadMesh(positions, faces);
    }

    private static (double A, double B, double C) Barycentric(Vector3 p, Vector3 a, Vector3 b, Vector3 c)
    {
        Vector3 v0 = b - a, v1 = c - a, v2 = p - a;
        double d00 = Vector3.Dot(v0, v0), d01 = Vector3.Dot(v0, v1), d11 = Vector3.Dot(v1, v1);
        double d20 = Vector3.Dot(v2, v0), d21 = Vector3.Dot(v2, v1);
        double den = (d00 * d11) - (d01 * d01);
        if (System.Math.Abs(den) < 1e-300)
        {
            return (1.0, 0.0, 0.0);
        }

        double wb = ((d11 * d20) - (d01 * d21)) / den;
        double wc = ((d00 * d21) - (d01 * d20)) / den;
        return (1.0 - wb - wc, wb, wc);
    }
}
