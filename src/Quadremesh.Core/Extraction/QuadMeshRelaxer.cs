using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;

namespace Quadremesh.Core.Extraction;

/// <summary>
/// Post-extraction quad relaxation. The integer extraction places each output vertex at the average of the
/// field anchors that collapsed into it, which leaves quads skewed (mean corner deviation ~17-23 degrees on
/// the dense corpus). This runs a few Jacobi passes of tangential Laplacian smoothing, re-projecting every
/// move onto the input surface. Topology is never changed: only positions move.
/// </summary>
/// <remarks>
/// Safety rules, so relaxation can only improve shape and never damage the surface:
/// <list type="bullet">
/// <item>Boundary vertices are pinned (open scans keep their rims).</item>
/// <item>Crease vertices are pinned: a vertex touching an edge whose two faces meet at a dihedral sharper than
/// <c>featureAngleDegrees</c> keeps its position, so hard edges are not rounded off.</item>
/// <item>A move is rejected if projecting it onto the surface jumps further than half the local edge length,
/// which is what happens when the closest point lies on the far side of a thin feature.</item>
/// <item>A move is rejected if it would flip any incident face against its current orientation.</item>
/// </list>
/// </remarks>
public static class QuadMeshRelaxer
{
    /// <summary>Relaxes <paramref name="mesh"/> in place of a copy and returns the result.</summary>
    /// <param name="mesh">The extracted quad mesh (already projected onto the surface).</param>
    /// <param name="surface">BVH of the original input surface.</param>
    /// <param name="iterations">Jacobi smoothing passes.</param>
    /// <param name="weight">Step toward the neighbour centroid per pass, in (0, 1].</param>
    /// <param name="featureAngleDegrees">Dihedral angle above which an edge counts as a crease.</param>
    public static QuadMesh Relax(QuadMesh mesh, Bvh surface, int iterations = 10, double weight = 0.5,
        double featureAngleDegrees = 40.0)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        ArgumentNullException.ThrowIfNull(surface);
        int n = mesh.VertexCount;
        int faceCount = mesh.FaceCount;
        var faces = new int[faceCount][];
        for (int f = 0; f < faceCount; f++)
        {
            faces[f] = mesh.Face(f).ToArray();
        }

        // Edge -> incident faces, vertex -> neighbours and incident faces.
        var edgeFaces = new Dictionary<long, List<int>>(PackedEdgeComparer.Instance);
        var neighbours = new HashSet<int>[n];
        var vertexFaces = new List<int>[n];
        for (int v = 0; v < n; v++)
        {
            neighbours[v] = new HashSet<int>();
            vertexFaces[v] = new List<int>();
        }

        for (int f = 0; f < faceCount; f++)
        {
            int[] face = faces[f];
            for (int i = 0; i < face.Length; i++)
            {
                int a = face[i];
                int b = face[(i + 1) % face.Length];
                vertexFaces[a].Add(f);
                neighbours[a].Add(b);
                neighbours[b].Add(a);
                long key = EdgeKey(a, b);
                if (!edgeFaces.TryGetValue(key, out List<int>? list))
                {
                    list = new List<int>(2);
                    edgeFaces[key] = list;
                }

                list.Add(f);
            }
        }

        Vector3[] pos = (Vector3[])mesh.Positions.Clone();
        bool[] pinned = ClassifyPinned(n, faces, edgeFaces, pos, System.Math.Cos(featureAngleDegrees * System.Math.PI / 180.0));

        var next = new Vector3[n];
        for (int iter = 0; iter < iterations; iter++)
        {
            Array.Copy(pos, next, n);
            for (int v = 0; v < n; v++)
            {
                if (pinned[v] || neighbours[v].Count == 0)
                {
                    continue;
                }

                Vector3 p = pos[v];
                Vector3 centroid = Vector3.Zero;
                double edgeSum = 0.0;
                foreach (int u in neighbours[v])
                {
                    centroid += pos[u];
                    edgeSum += Vector3.Distance(p, pos[u]);
                }

                centroid /= neighbours[v].Count;
                double meanEdge = edgeSum / neighbours[v].Count;

                Vector3 normal = VertexNormal(v, vertexFaces, faces, pos);
                Vector3 delta = centroid - p;
                Vector3 tangential = delta - (Vector3.Dot(delta, normal) * normal);
                Vector3 moved = p + (tangential * weight);
                Vector3 projected = surface.ClosestPoint(moved);

                // Thin-feature guard: the closest point should be right under the moved point.
                if (Vector3.Distance(projected, moved) > 0.5 * meanEdge)
                {
                    continue;
                }

                if (KeepsOrientation(v, projected, vertexFaces[v], faces, pos))
                {
                    next[v] = projected;
                }
            }

            (pos, next) = (next, pos);
        }

        return new QuadMesh(pos, faces);
    }

    private static bool[] ClassifyPinned(
        int n, int[][] faces, Dictionary<long, List<int>> edgeFaces, Vector3[] pos, double featureCos)
    {
        var pinned = new bool[n];
        foreach ((long key, List<int> list) in edgeFaces)
        {
            int a = (int)(key >> 32);
            int b = (int)(key & 0xFFFFFFFF);
            bool sharp;
            if (list.Count != 2)
            {
                sharp = true; // boundary or non-manifold edge
            }
            else
            {
                Vector3 n0 = FaceNormal(faces[list[0]], pos);
                Vector3 n1 = FaceNormal(faces[list[1]], pos);
                sharp = n0.TryNormalize(out Vector3 u0) && n1.TryNormalize(out Vector3 u1) && Vector3.Dot(u0, u1) < featureCos;
            }

            if (sharp)
            {
                pinned[a] = true;
                pinned[b] = true;
            }
        }

        return pinned;
    }

    private static bool KeepsOrientation(int v, Vector3 candidate, List<int> incident, int[][] faces, Vector3[] pos)
    {
        foreach (int f in incident)
        {
            int[] face = faces[f];
            Vector3 before = FaceNormal(face, pos);
            Vector3 after = Vector3.Zero;
            for (int i = 0; i < face.Length; i++)
            {
                Vector3 a = face[i] == v ? candidate : pos[face[i]];
                Vector3 b = face[(i + 1) % face.Length] == v ? candidate : pos[face[(i + 1) % face.Length]];
                after += Vector3.Cross(a, b);
            }

            if (Vector3.Dot(before, after) <= 0.0 || after.LengthSquared < 1e-12 * before.LengthSquared)
            {
                return false;
            }

            // Never make a face less convex: the move may not add reflex (folded) corners. Faces that were
            // already non-convex out of the extractor may still be relaxed toward convexity.
            if (ReflexCorners(face, v, candidate, pos, after) > ReflexCorners(face, -1, candidate, pos, before))
            {
                return false;
            }
        }

        return true;
    }

    private static int ReflexCorners(int[] face, int moved, Vector3 candidate, Vector3[] pos, Vector3 faceNormal)
    {
        int count = 0;
        int k = face.Length;
        for (int i = 0; i < k; i++)
        {
            Vector3 prev = At(face[(i + k - 1) % k]);
            Vector3 cur = At(face[i]);
            Vector3 nxt = At(face[(i + 1) % k]);
            if (Vector3.Dot(Vector3.Cross(nxt - cur, prev - cur), faceNormal) <= 0.0)
            {
                count++;
            }
        }

        return count;

        Vector3 At(int id) => id == moved ? candidate : pos[id];
    }

    private static Vector3 VertexNormal(int v, List<int>[] vertexFaces, int[][] faces, Vector3[] pos)
    {
        Vector3 sum = Vector3.Zero;
        foreach (int f in vertexFaces[v])
        {
            sum += FaceNormal(faces[f], pos);
        }

        return sum.TryNormalize(out Vector3 unit) ? unit : Vector3.UnitZ;
    }

    /// <summary>Newell normal (twice the vector area) of a planar or non-planar polygon.</summary>
    private static Vector3 FaceNormal(int[] face, Vector3[] pos)
    {
        Vector3 sum = Vector3.Zero;
        for (int i = 0; i < face.Length; i++)
        {
            sum += Vector3.Cross(pos[face[i]], pos[face[(i + 1) % face.Length]]);
        }

        return sum;
    }

    private static long EdgeKey(int a, int b) =>
        ((long)System.Math.Min(a, b) << 32) | (uint)System.Math.Max(a, b);
}
