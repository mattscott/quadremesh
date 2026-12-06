using Quadremesh.Core.Faithful;
using Quadremesh.Core.Math;
using Xunit;

namespace Quadremesh.Tests;

public class CurvatureAlignmentTests
{
    // grid over (u, v) mapped by f, triangulated; normals from the analytic normal function
    private static (Vector3[] V, int[][] F, Vector3[] N) Grid(int nu, int nv, Func<double, double, Vector3> f, Func<double, double, Vector3> normal)
    {
        var v = new List<Vector3>();
        var n = new List<Vector3>();
        for (int j = 0; j <= nv; j++)
        {
            for (int i = 0; i <= nu; i++)
            {
                double u = (double)i / nu, w = (double)j / nv;
                v.Add(f(u, w));
                n.Add(normal(u, w));
            }
        }

        var faces = new List<int[]>();
        for (int j = 0; j < nv; j++)
        {
            for (int i = 0; i < nu; i++)
            {
                int a = (j * (nu + 1)) + i, b = a + 1, c = a + nu + 2, d = a + nu + 1;
                faces.Add(new[] { a, b, c });
                faces.Add(new[] { a, c, d });
            }
        }

        return (v.ToArray(), faces.ToArray(), n.ToArray());
    }

    private static int[][,] NoLevels() => Array.Empty<int[,]>();

    [Fact]
    public void Flat_plane_gets_no_constraints()
    {
        (Vector3[] v, int[][] f, Vector3[] n) = Grid(30, 30, (u, w) => new Vector3(u, w, 0), (_, _) => Vector3.UnitZ);
        (_, double[][] w) = FaithfulCurvatureAlignment.Build(v, f, n, new[] { n }, NoLevels(), 0.1, 0.7);
        Assert.All(w[0], x => Assert.Equal(0.0, x));
    }

    [Fact]
    public void Cylinder_aligns_to_its_circumference_or_axis()
    {
        // radius 0.05 with lattice step 0.1: strongly anisotropic at quad scale (κ·step = 2)
        const double r = 0.05;
        (Vector3[] v, int[][] f, Vector3[] n) = Grid(
            60, 30,
            (u, w) => new Vector3(r * System.Math.Cos(2 * System.Math.PI * u), r * System.Math.Sin(2 * System.Math.PI * u), w),
            (u, _) => new Vector3(System.Math.Cos(2 * System.Math.PI * u), System.Math.Sin(2 * System.Math.PI * u), 0));
        (Vector3[][] q, double[][] w) = FaithfulCurvatureAlignment.Build(v, f, n, new[] { n }, NoLevels(), 0.1, 0.7);
        int checkedCount = 0;
        for (int i = 0; i < v.Length; i++)
        {
            if (v[i].Z < 0.2 || v[i].Z > 0.8)
            {
                continue; // away from the open ends
            }

            Assert.True(w[0][i] > 0.5, $"weight {w[0][i]}");
            // a cross field aligned to the circumference is also aligned to the axis: |q·axis| is 0 or 1
            double c = System.Math.Abs(Vector3.Dot(q[0][i], Vector3.UnitZ));
            Assert.True(c < 0.1 || c > 0.9, $"direction off by {c}");
            checkedCount++;
        }

        Assert.True(checkedCount > 100);
    }

    [Fact]
    public void Excluded_vertices_get_no_constraint()
    {
        const double r = 0.05;
        (Vector3[] v, int[][] f, Vector3[] n) = Grid(
            60, 30,
            (u, w) => new Vector3(r * System.Math.Cos(2 * System.Math.PI * u), r * System.Math.Sin(2 * System.Math.PI * u), w),
            (u, _) => new Vector3(System.Math.Cos(2 * System.Math.PI * u), System.Math.Sin(2 * System.Math.PI * u), 0));
        bool[] exclude = v.Select(p => p.Z > 0.5).ToArray();
        (_, double[][] w) = FaithfulCurvatureAlignment.Build(v, f, n, new[] { n }, NoLevels(), 0.1, 0.7, exclude);
        for (int i = 0; i < v.Length; i++)
        {
            if (exclude[i])
            {
                Assert.Equal(0.0, w[0][i]);
            }
        }
    }
}
