using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// Regional repair: find input surface a remesh failed to cover and build a lattice-size multiplier that
/// refines the grid there for a re-run. Lost geometry on generated characters is almost always a sheet or a slender
/// part too small for the local quad size (a flap folding away, a tail thinning to a strip); a finer lattice there lets
/// the integer solve resolve it, while everywhere else keeps its size.
/// </summary>
public static class FaithfulRepair
{
    /// <summary>The uniform lattice step for <paramref name="targetFaces"/> quads on <paramref name="mesh"/> (input units).</summary>
    public static double LatticeStep(TriangleMesh mesh, int targetFaces)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        double area = 0.0;
        int[] idx = mesh.Indices;
        for (int t = 0; t < idx.Length; t += 3)
        {
            Vector3 a = mesh.Positions[idx[t]], b = mesh.Positions[idx[t + 1]], c = mesh.Positions[idx[t + 2]];
            area += 0.5 * Vector3.Cross(b - a, c - a).Length;
        }

        return System.Math.Sqrt(area / System.Math.Max(1, targetFaces));
    }

    /// <summary>
    /// Input vertices farther than <paramref name="tolerance"/> from the remesh, thinned to one representative per
    /// cell of half the tolerance (so the result stays small on dense inputs), keeping only clustered ones.
    /// </summary>
    public static Vector3[] MissedSurface(TriangleMesh input, QuadMesh output, double tolerance)
    {
        ArgumentNullException.ThrowIfNull(input);
        ArgumentNullException.ThrowIfNull(output);
        var tris = new List<int>();
        for (int f = 0; f < output.FaceCount; f++)
        {
            int[] q = output.Face(f).ToArray();
            for (int i = 1; i + 1 < q.Length; i++)
            {
                tris.Add(q[0]);
                tris.Add(q[i]);
                tris.Add(q[i + 1]);
            }
        }

        if (tris.Count == 0)
        {
            return input.Positions.ToArray();
        }

        Bvh bvh = Bvh.Build(output.Positions.ToArray(), tris.ToArray());
        double tol2 = tolerance * tolerance;
        var far = new bool[input.Positions.Length];
        Parallel.For(0, far.Length, i =>
        {
            bvh.ClosestPoint(input.Positions[i], out double d2);
            far[i] = d2 > tol2;
        });

        double cell = 0.5 * tolerance;
        var seen = new HashSet<(long, long, long)>();
        var result = new List<Vector3>();
        for (int i = 0; i < far.Length; i++)
        {
            if (!far[i])
            {
                continue;
            }

            Vector3 p = input.Positions[i];
            if (seen.Add(((long)System.Math.Floor(p.X / cell), (long)System.Math.Floor(p.Y / cell), (long)System.Math.Floor(p.Z / cell))))
            {
                result.Add(p);
            }
        }

        // Keep only clustered misses (lost geometry), not scattered approximation error: a representative needs at
        // least three others within one tolerance.
        var counts = new Dictionary<(long, long, long), int>();
        (long, long, long) Coarse(Vector3 p) => ((long)System.Math.Floor(p.X / tolerance), (long)System.Math.Floor(p.Y / tolerance), (long)System.Math.Floor(p.Z / tolerance));
        foreach (Vector3 p in result)
        {
            counts[Coarse(p)] = counts.GetValueOrDefault(Coarse(p)) + 1;
        }

        return result.Where(p =>
        {
            (long x, long y, long z) = Coarse(p);
            int n = -1;
            for (long dx = -1; dx <= 1; dx++)
            {
                for (long dy = -1; dy <= 1; dy++)
                {
                    for (long dz = -1; dz <= 1; dz++)
                    {
                        n += counts.GetValueOrDefault((x + dx, y + dy, z + dz));
                    }
                }
            }

            return n >= 3;
        }).ToArray();
    }

    /// <summary>
    /// Multiplies <paramref name="previous"/> by <paramref name="scale"/> within 1.5 lattice steps of any missed point,
    /// blending back to 1 by 3 steps (so the density change is gradual).
    /// </summary>
    public static Func<Vector3, double> Refine(Func<Vector3, double>? previous, IReadOnlyList<Vector3> missed, double step, double scale)
    {
        ArgumentNullException.ThrowIfNull(missed);
        var grid = new Dictionary<(long, long, long), List<Vector3>>();
        (long, long, long) Key(Vector3 p) => ((long)System.Math.Floor(p.X / step), (long)System.Math.Floor(p.Y / step), (long)System.Math.Floor(p.Z / step));
        foreach (Vector3 p in missed)
        {
            if (!grid.TryGetValue(Key(p), out List<Vector3>? list))
            {
                list = new List<Vector3>();
                grid[Key(p)] = list;
            }

            list.Add(p);
        }

        double inner = 1.5 * step, outer = 3.0 * step;
        return p =>
        {
            double best = double.PositiveInfinity;
            (long x, long y, long z) = Key(p);
            for (long dx = -3; dx <= 3; dx++)
            {
                for (long dy = -3; dy <= 3; dy++)
                {
                    for (long dz = -3; dz <= 3; dz++)
                    {
                        if (grid.TryGetValue((x + dx, y + dy, z + dz), out List<Vector3>? list))
                        {
                            foreach (Vector3 q in list)
                            {
                                best = System.Math.Min(best, (q - p).Length);
                            }
                        }
                    }
                }
            }

            double m = best <= inner ? scale : best >= outer ? 1.0 : scale + ((1.0 - scale) * (best - inner) / (outer - inner));
            return (previous?.Invoke(p) ?? 1.0) * m;
        };
    }
}
