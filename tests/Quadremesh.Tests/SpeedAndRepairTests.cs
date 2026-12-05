using Quadremesh.Core.Extraction;
using Quadremesh.Core.Faithful;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;
using Quadremesh.CorpusGen;
using Xunit;

namespace Quadremesh.Tests;

/// <summary>Coarse-graph (hierarchical) flow, quad-scale crease validation and the regional-repair helpers.</summary>
public class SpeedAndRepairTests
{
    private static QuadriFlowSolver SolverFor(TriangleMesh input, int targetFaces)
    {
        FaithfulPipeline.FaithfulField field = FaithfulPipeline.ComputeField(input, targetFaces);
        var flat = new int[field.F.Length * 3];
        for (int f = 0; f < field.F.Length; f++)
        {
            flat[f * 3] = field.F[f][0];
            flat[(f * 3) + 1] = field.F[f][1];
            flat[(f * 3) + 2] = field.F[f][2];
        }

        var scale = new double[field.V.Length];
        Array.Fill(scale, field.Scale);
        return new QuadriFlowSolver(HalfEdgeMesh.FromTriangleMesh(new TriangleMesh(field.V, flat)), field.Q0, field.Normal, field.O, scale);
    }

    private static int DivergentFaces(QuadriFlowSolver s)
    {
        int n = 0;
        for (int f = 0; f < s.FaceCount; f++)
        {
            Vec2i d = s.FaceDivergence(f);
            if (!s.IsSingular(f) && (d.X != 0 || d.Y != 0))
            {
                n++;
            }
        }

        return n;
    }

    public static TheoryData<string> Shapes => new() { "torus", "blob" };

    [Theory]
    [MemberData(nameof(Shapes))]
    public void Hierarchical_flow_closes_every_face_constraint_like_the_flat_max_flow(string shape)
    {
        TriangleMesh mesh = shape == "torus" ? Primitives.Torus() : Primitives.Blob();
        QuadriFlowSolver flat = SolverFor(mesh, 400);
        QuadriFlowSolver hier = SolverFor(mesh, 400);
        flat.SolveMaxFlow();
        hier.SolveMaxFlowHierarchical();
        Assert.Equal(0L, hier.LastUnroutedFlow);
        Assert.Equal(0, DivergentFaces(hier));
        Assert.Equal(DivergentFaces(flat), DivergentFaces(hier));
    }

    [Fact]
    public void Crease_validation_keeps_a_real_box_edge_and_drops_a_noise_spike()
    {
        // Dense box: its 12 edges are 90-degree creases at every scale.
        TriangleMesh box = SubdividedBox(40);
        DirectedEdgeMesh dm = DirectedEdgeMesh.Build(box.Positions, Faces(box));
        dm.ComputeSharpEdges(markBoundary: false, markDihedral: true);
        int creases = dm.SharpEdges.Count(x => x);
        Assert.Equal(0, dm.ValidateSharpAtScale(0.25));
        Assert.Equal(creases, dm.SharpEdges.Count(x => x));

        // Same box with one vertex in the middle of a face pushed out: a spike the per-triangle test flags, which
        // averaged over a quarter of the box's width is gone.
        Vector3[] p = box.Positions.ToArray();
        int centre = Enumerable.Range(0, p.Length).OrderBy(i => (p[i] - new Vector3(0, 0, 0.5)).Length).First();
        p[centre] = p[centre] + new Vector3(0, 0, 0.05); // steep (63 deg) but tiny next to the 0.25 radius
        DirectedEdgeMesh spiky = DirectedEdgeMesh.Build(p, Faces(box));
        spiky.ComputeSharpEdges(markBoundary: false, markDihedral: true);
        Assert.True(spiky.SharpEdges.Count(x => x) > creases, "the spike should add per-triangle crease candidates");
        int before = spiky.SharpEdges.Count(x => x);
        int dropped = spiky.ValidateSharpAtScale(0.25);
        Assert.True(dropped > 0, $"validation should drop the spike's candidates ({before} candidates, box has {creases})");
        Assert.Equal(creases, spiky.SharpEdges.Count(x => x));
    }

    [Fact]
    public void Crease_validation_keeps_a_rounded_rim_made_of_parallel_crease_lines()
    {
        // A thin sheet (thickness = 2 grid steps) whose rim is a 2-step strip: both rim edges fold 90 degrees, so the
        // strip between them is fenced by crease candidates on both sides. It is a real fold (front vs back face).
        TriangleMesh slab = SlabBox(1.0, 0.05, 40);
        int[][] faces = Faces(slab);
        DirectedEdgeMesh dm = DirectedEdgeMesh.Build(slab.Positions, faces);
        dm.ComputeSharpEdges(markBoundary: false, markDihedral: true);

        // the long rims run along X or Y; the four corner edges through the 0.05 thickness are smaller than a quad
        bool Long(int d)
        {
            Vector3 a = slab.Positions[faces[d / 3][d % 3]], b = slab.Positions[faces[d / 3][(d + 1) % 3]];
            return System.Math.Abs(a.Z - b.Z) < 1e-9;
        }

        int rims = Enumerable.Range(0, dm.SharpEdges.Length).Count(d => dm.SharpEdges[d] && Long(d));
        Assert.True(rims > 0);
        dm.ValidateSharpAtScale(0.25);
        int kept = Enumerable.Range(0, dm.SharpEdges.Length).Count(d => dm.SharpEdges[d] && Long(d));
        Assert.True(kept == rims, $"rim creases kept: {kept} of {rims}");
    }

    /// <summary>Box of size s × s × thickness, grid step 1/n on the big faces (thin sides get proportionally few cells).</summary>
    private static TriangleMesh SlabBox(double s, double thickness, int n)
    {
        TriangleMesh b = SubdividedBox(n);
        Vector3[] p = b.Positions.Select(q => new Vector3(q.X * s, q.Y * s, q.Z * thickness)).ToArray();
        return new TriangleMesh(p, b.Indices);
    }

    [Fact]
    public void Normal_smoothing_removes_sub_quad_noise_but_keeps_the_shape()
    {
        // fine grid plane with random normal jitter: smoothing over a radius much larger than an edge restores +Z
        TriangleMesh box = SubdividedBox(40);
        int[][] f = Faces(box);
        var rng = new Random(3);
        Vector3[] noisy = box.Positions.Select(p =>
        {
            Vector3 n = p.Z > 0.49 ? Vector3.UnitZ : (p - Vector3.Zero).TryNormalize(out Vector3 u) ? u : Vector3.UnitZ;
            return (n + new Vector3(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5, 0) * 0.6).TryNormalize(out Vector3 m) ? m : n;
        }).ToArray();
        Vector3[] smooth = FaithfulPipeline.SmoothNormalsAtScale(box.Positions, f, noisy, 0.1);
        int[] top = Enumerable.Range(0, box.Positions.Length)
            .Where(i => box.Positions[i].Z > 0.49 && System.Math.Abs(box.Positions[i].X) < 0.3 && System.Math.Abs(box.Positions[i].Y) < 0.3).ToArray();
        double before = top.Average(i => Vector3.Dot(noisy[i], Vector3.UnitZ));
        double after = top.Average(i => Vector3.Dot(smooth[i], Vector3.UnitZ));
        Assert.True(after > 0.99 && after > before, $"mean cos to +Z: {before:F3} -> {after:F3}");
    }

    [Fact]
    public void Missed_surface_finds_the_part_the_remesh_left_out_and_refine_shrinks_the_step_only_there()
    {
        TriangleMesh box = SubdividedBox(10);
        // "Remesh" that covers only the bottom face (z = -0.5): everything above is missed.
        var quad = new QuadMesh(
            new[] { new Vector3(-0.5, -0.5, -0.5), new Vector3(0.5, -0.5, -0.5), new Vector3(0.5, 0.5, -0.5), new Vector3(-0.5, 0.5, -0.5) },
            new List<int[]> { new[] { 0, 1, 2, 3 } });
        Vector3[] missed = FaithfulRepair.MissedSurface(box, quad, 0.1);
        Assert.NotEmpty(missed);
        Assert.All(missed, m => Assert.True(m.Z > -0.4));

        Func<Vector3, double> mult = FaithfulRepair.Refine(null, missed, 0.1, 0.6);
        Assert.Equal(0.6, mult(new Vector3(0, 0, 0.5)), 9);    // on the missed top face
        Assert.Equal(1.0, mult(new Vector3(0, 0, -2.0)), 9);   // far away
        Assert.Equal(0.36, FaithfulRepair.Refine(mult, missed, 0.1, 0.6)(new Vector3(0, 0, 0.5)), 9); // passes compound
    }

    private static int[][] Faces(TriangleMesh m) =>
        Enumerable.Range(0, m.Indices.Length / 3).Select(t => new[] { m.Indices[t * 3], m.Indices[(t * 3) + 1], m.Indices[(t * 3) + 2] }).ToArray();

    /// <summary>Unit box centred at the origin, an n×n grid on each side, shared vertices.</summary>
    private static TriangleMesh SubdividedBox(int n)
    {
        var verts = new List<Vector3>();
        var index = new Dictionary<(long, long, long), int>();
        var tris = new List<int>();
        int V(Vector3 q)
        {
            var k = ((long)System.Math.Round(q.X * 1e9), (long)System.Math.Round(q.Y * 1e9), (long)System.Math.Round(q.Z * 1e9));
            if (!index.TryGetValue(k, out int i))
            {
                i = verts.Count;
                verts.Add(q);
                index[k] = i;
            }

            return i;
        }

        Vector3[] axes = { Vector3.UnitX, Vector3.UnitY, Vector3.UnitZ };
        for (int a = 0; a < 3; a++)
        {
            Vector3 nrm = axes[a], u = axes[(a + 1) % 3], w = axes[(a + 2) % 3];
            foreach (int sign in new[] { 1, -1 })
            {
                Vector3 C(double s, double t) => ((nrm * sign) + (u * ((2 * s) - 1)) + (w * ((2 * t) - 1))) * 0.5;
                for (int i = 0; i < n; i++)
                {
                    for (int j = 0; j < n; j++)
                    {
                        int p00 = V(C((double)i / n, (double)j / n)), p10 = V(C((double)(i + 1) / n, (double)j / n));
                        int p01 = V(C((double)i / n, (double)(j + 1) / n)), p11 = V(C((double)(i + 1) / n, (double)(j + 1) / n));
                        tris.AddRange(sign > 0 ? new[] { p00, p10, p11, p00, p11, p01 } : new[] { p00, p11, p10, p00, p01, p11 });
                    }
                }
            }
        }

        return new TriangleMesh(verts.ToArray(), tris.ToArray());
    }
}
