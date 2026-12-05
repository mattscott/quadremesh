using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Faithful;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;
using Xunit;

namespace Quadremesh.Tests;

public class ThinSheetTests
{
    /// <summary>Closed box (size sx × sy × sz) tessellated with an n×n grid on every side, shared vertices.</summary>
    internal static TriangleMesh Box(double sx, double sy, double sz, int n)
    {
        var verts = new List<Vector3>();
        var index = new Dictionary<(long, long, long), int>();
        var tris = new List<int>();
        int Vert(Vector3 p)
        {
            var key = ((long)System.Math.Round(p.X * 1e9), (long)System.Math.Round(p.Y * 1e9), (long)System.Math.Round(p.Z * 1e9));
            if (!index.TryGetValue(key, out int i))
            {
                i = verts.Count;
                verts.Add(p);
                index[key] = i;
            }

            return i;
        }

        var h = new Vector3(sx / 2, sy / 2, sz / 2);
        Vector3[] axes = { Vector3.UnitX, Vector3.UnitY, Vector3.UnitZ };
        for (int a = 0; a < 3; a++)
        {
            Vector3 nrm = axes[a], u = axes[(a + 1) % 3], w = axes[(a + 2) % 3];
            foreach (int sign in new[] { 1, -1 })
            {
                Vector3 Corner(double s, double t)
                {
                    Vector3 p = (nrm * sign) + (u * ((2 * s) - 1)) + (w * ((2 * t) - 1));
                    return new Vector3(p.X * h.X, p.Y * h.Y, p.Z * h.Z);
                }

                for (int i = 0; i < n; i++)
                {
                    for (int j = 0; j < n; j++)
                    {
                        int p00 = Vert(Corner((double)i / n, (double)j / n)), p10 = Vert(Corner((double)(i + 1) / n, (double)j / n));
                        int p01 = Vert(Corner((double)i / n, (double)(j + 1) / n)), p11 = Vert(Corner((double)(i + 1) / n, (double)(j + 1) / n));
                        if (sign > 0)
                        {
                            tris.AddRange(new[] { p00, p10, p11, p00, p11, p01 });
                        }
                        else
                        {
                            tris.AddRange(new[] { p00, p11, p10, p00, p01, p11 });
                        }
                    }
                }
            }
        }

        return new TriangleMesh(verts.ToArray(), tris.ToArray());
    }

    [Fact]
    public void Thick_solid_is_left_alone()
    {
        TriangleMesh cube = Box(1, 1, 1, 8);
        Assert.Null(FaithfulThinSheets.Inflate(cube, 500));
    }

    [Fact]
    public void Thin_slab_is_inflated_to_about_one_lattice_step_without_changing_connectivity()
    {
        TriangleMesh slab = Box(1, 1, 0.01, 16);
        TriangleMesh? inflated = FaithfulThinSheets.Inflate(slab, 100); // lattice step ~0.14 >> thickness 0.01
        Assert.NotNull(inflated);
        Assert.Equal(slab.Indices, inflated!.Indices);
        double thickness = inflated.Positions.Max(p => p.Z) - inflated.Positions.Min(p => p.Z);
        var zs = inflated.Positions.Where(p => System.Math.Abs(p.X) < 0.3 && System.Math.Abs(p.Y) < 0.3).Select(p => p.Z).ToArray();
        Assert.True(thickness > 0.05 && thickness < 0.2, $"thickness {thickness}; centre z range {zs.Min()}..{zs.Max()} n={zs.Length}");
    }

    [Fact]
    public void Deflate_maps_points_on_the_inflated_surface_back_onto_the_original()
    {
        TriangleMesh slab = Box(1, 1, 0.01, 16);
        TriangleMesh inflated = FaithfulThinSheets.Inflate(slab, 100)!;

        // a quad mesh whose vertices are points on the inflated surface (here: its own vertices, plus a little noise)
        var pts = inflated.Positions.Select((p, i) => p + (new Vector3(1, 1, 1) * (1e-6 * (i % 3)))).ToArray();
        var quads = new QuadMesh(pts, new List<int[]> { new[] { 0, 1, 2, 3 } });
        QuadMesh back = FaithfulThinSheets.Deflate(quads, inflated, slab);

        Bvh original = Bvh.Build(slab);
        foreach (Vector3 p in back.Positions)
        {
            original.ClosestPoint(p, out double dSq);
            Assert.True(dSq < 1e-12, $"deflated point {p} is {System.Math.Sqrt(dSq)} off the original surface");
            Assert.InRange(p.Z, -0.0051, 0.0051);
        }
    }

    [Fact]
    public void Raycast_finds_the_opposite_face_of_a_slab()
    {
        TriangleMesh slab = Box(1, 1, 0.01, 4);
        Bvh bvh = Bvh.Build(slab);
        Assert.Equal(0.01 - 1e-4, bvh.Raycast(new Vector3(0.1, 0.1, 0.005 - 1e-4), -Vector3.UnitZ), 9);
        Assert.True(double.IsPositiveInfinity(bvh.Raycast(new Vector3(0.1, 0.1, 0.006), Vector3.UnitZ)));
    }
}
