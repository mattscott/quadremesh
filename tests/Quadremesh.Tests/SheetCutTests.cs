using Quadremesh.Core.Faithful;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;
using Xunit;

namespace Quadremesh.Tests;

public class SheetCutTests
{
    private static int ComponentCount(TriangleMesh mesh, out int[] comp)
    {
        int n = mesh.Positions.Length;
        var parent = Enumerable.Range(0, n).ToArray();
        int Find(int x)
        {
            while (parent[x] != x)
            {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }

            return x;
        }

        for (int t = 0; t < mesh.Indices.Length / 3; t++)
        {
            (int a, int b, int c) = mesh.Triangle(t);
            parent[Find(a)] = Find(b);
            parent[Find(b)] = Find(c);
        }

        comp = Enumerable.Range(0, n).Select(Find).ToArray();
        var used = new HashSet<int>();
        foreach (int i in mesh.Indices)
        {
            used.Add(comp[i]);
        }

        return used.Count;
    }

    [Fact]
    public void Thick_solid_is_not_cut()
    {
        Assert.Null(FaithfulSheetCut.Cut(ThinSheetTests.Box(1, 1, 1, 8), 500));
    }

    [Fact]
    public void Sheets_smaller_than_the_minimum_are_left_whole()
    {
        // the 1 x 1 slab is about 100 quad areas at this step (both faces): cut at the default 60, kept whole at 200
        TriangleMesh slab = ThinSheetTests.Box(1, 1, 0.01, 16);
        Assert.NotNull(FaithfulSheetCut.Cut(slab, 0.14));
        Assert.Null(FaithfulSheetCut.Cut(slab, 0.14, minSheetQuads: 200));
    }

    [Fact]
    public void Thin_slab_is_cut_into_its_front_and_back_along_the_rim()
    {
        TriangleMesh slab = ThinSheetTests.Box(1, 1, 0.01, 16);
        FaithfulSheetCut.CutResult? cut = FaithfulSheetCut.Cut(slab, 0.14); // a lattice step 14x the thickness
        Assert.True(cut is not null, FaithfulSheetCut.LastDiagnostics);
        Assert.Equal(1, cut!.Sheets);
        Assert.Equal(slab.Indices.Length, cut.Mesh.Indices.Length);
        Assert.True(cut.Mesh.Positions.Length > slab.Positions.Length);

        // the cut runs all the way round the rim: front and back are now separate pieces, each on its own side
        Assert.Equal(2, ComponentCount(cut.Mesh, out int[] comp));
        var zSign = new Dictionary<int, int>();
        for (int t = 0; t < cut.Mesh.Indices.Length / 3; t++)
        {
            (int a, int b, int c) = cut.Mesh.Triangle(t);
            double z = (cut.Mesh.Positions[a].Z + cut.Mesh.Positions[b].Z + cut.Mesh.Positions[c].Z) / 3.0;
            if (System.Math.Abs(z) < 1e-9)
            {
                continue;
            }

            int s = System.Math.Sign(z);
            Assert.True(zSign.GetValueOrDefault(comp[a], s) == s, "a piece spans both faces of the sheet");
            zSign[comp[a]] = s;
        }

        // every cut edge lies on the rim (the slab's sides)
        Assert.All(cut.Segments, s => Assert.True(
            System.Math.Max(System.Math.Abs(s.A.X), System.Math.Abs(s.A.Y)) > 0.49 && System.Math.Max(System.Math.Abs(s.B.X), System.Math.Abs(s.B.Y)) > 0.49));
    }

    [Fact]
    public void Sheet_attached_to_a_body_is_cut_only_along_its_free_rim()
    {
        // a thick block with a thin fin sticking out of its top: the fin's free rim is cut, the block is untouched,
        // and the fin stays attached to the block (one piece)
        TriangleMesh block = ThinSheetTests.Box(1, 1, 1, 8);
        TriangleMesh fin = ThinSheetTests.Box(0.9, 0.01, 1.0, 16); // 2 x 0.9 area > 60 quads at step 0.14
        var v = block.Positions.ToList();
        var idx = block.Indices.ToList();
        int off = v.Count;
        v.AddRange(fin.Positions.Select(p => new Vector3(p.X, p.Y, p.Z + 0.95)));
        idx.AddRange(fin.Indices.Select(i => i + off));
        var both = new TriangleMesh(v.ToArray(), idx.ToArray());

        FaithfulSheetCut.CutResult? cut = FaithfulSheetCut.Cut(both, 0.14);
        Assert.NotNull(cut);
        Assert.All(cut!.Segments, s => Assert.True(s.A.Z > 0.44 && s.B.Z > 0.44)); // nothing on the block
        Assert.All(Enumerable.Range(0, block.Indices.Length / 3), t => Assert.Equal(-1, cut.TriangleSide[t]));
    }

    [Fact]
    public void Zip_welds_matching_rims_back_into_a_closed_quad_mesh()
    {
        TriangleMesh slab = ThinSheetTests.Box(1, 1, 0.01, 16);
        FaithfulSheetCut.CutResult cut = FaithfulSheetCut.Cut(slab, 0.14)!;

        // what a remesh of the cut slab looks like: an m×m quad grid on each face, rims open, coincident in x/y
        const int m = 6;
        var pos = new List<Vector3>();
        var faces = new List<int[]>();
        foreach (int sgn in new[] { 1, -1 })
        {
            int b0 = pos.Count;
            for (int j = 0; j <= m; j++)
            {
                for (int i = 0; i <= m; i++)
                {
                    pos.Add(new Vector3(-0.5 + ((double)i / m), -0.5 + ((double)j / m), sgn * 0.005));
                }
            }

            for (int j = 0; j < m; j++)
            {
                for (int i = 0; i < m; i++)
                {
                    int a = b0 + (j * (m + 1)) + i, b = a + 1, c = a + m + 2, d = a + m + 1;
                    faces.Add(sgn > 0 ? new[] { a, b, c, d } : new[] { a, d, c, b });
                }
            }
        }

        var open = new QuadMesh(pos.ToArray(), faces);
        QuadMesh zipped = FaithfulSheetCut.Zip(open, cut, 0.14);
        Assert.Equal(0, FaithfulSheetCut.LastOpenBoundary);
        Assert.Equal(0, FaithfulSheetCut.LastTriangles);
        Assert.Equal(2 * m * m, zipped.FaceCount);
        Assert.Equal((2 * (m + 1) * (m + 1)) - (4 * m), zipped.VertexCount);
    }

    [Fact]
    public void Thin_tube_is_not_mistaken_for_a_sheet()
    {
        // a finger-like closed tube, radius well under a lattice step: thin everywhere, but not a sheet
        const int seg = 24, rings = 40;
        var v = new List<Vector3>();
        var idx = new List<int>();
        for (int r = 0; r <= rings; r++)
        {
            for (int k = 0; k < seg; k++)
            {
                double a = 2 * System.Math.PI * k / seg;
                v.Add(new Vector3(0.02 * System.Math.Cos(a), 0.02 * System.Math.Sin(a), (double)r / rings));
            }
        }

        for (int r = 0; r < rings; r++)
        {
            for (int k = 0; k < seg; k++)
            {
                int a = (r * seg) + k, b = (r * seg) + ((k + 1) % seg), c = b + seg, d = a + seg;
                idx.AddRange(new[] { a, b, c, a, c, d });
            }
        }

        int bottom = v.Count, top = v.Count + 1;
        v.Add(new Vector3(0, 0, 0));
        v.Add(new Vector3(0, 0, 1));
        for (int k = 0; k < seg; k++)
        {
            idx.AddRange(new[] { bottom, (k + 1) % seg, k });
            idx.AddRange(new[] { top, (rings * seg) + k, (rings * seg) + ((k + 1) % seg) });
        }

        Assert.Null(FaithfulSheetCut.Cut(new TriangleMesh(v.ToArray(), idx.ToArray()), 0.1));
    }

    [Fact]
    public void Zip_closes_rims_that_stop_short_and_have_different_vertex_counts()
    {
        TriangleMesh slab = ThinSheetTests.Box(1, 1, 0.01, 16);
        FaithfulSheetCut.CutResult cut = FaithfulSheetCut.Cut(slab, 0.14)!;

        // without boundary constraints each face's lattice stops short of the rim, at its own spacing
        var pos = new List<Vector3>();
        var faces = new List<int[]>();
        foreach ((int sgn, int m, double half) in new[] { (1, 6, 0.47), (-1, 7, 0.45) })
        {
            int b0 = pos.Count;
            for (int j = 0; j <= m; j++)
            {
                for (int i = 0; i <= m; i++)
                {
                    pos.Add(new Vector3(-half + (2 * half * i / m), -half + (2 * half * j / m), sgn * 0.005));
                }
            }

            for (int j = 0; j < m; j++)
            {
                for (int i = 0; i < m; i++)
                {
                    int a = b0 + (j * (m + 1)) + i, b = a + 1, c = a + m + 2, d = a + m + 1;
                    faces.Add(sgn > 0 ? new[] { a, b, c, d } : new[] { a, d, c, b });
                }
            }
        }

        QuadMesh zipped = FaithfulSheetCut.Zip(new QuadMesh(pos.ToArray(), faces), cut, 0.14);
        Assert.Equal(0, FaithfulSheetCut.LastOpenBoundary);
        Assert.True(FaithfulSheetCut.LastTriangles <= 8, $"triangles {FaithfulSheetCut.LastTriangles}");
        // the welded rim sits on the true rim (the slab's sides), not where either lattice stopped
        double maxRim = zipped.Positions.Max(p => System.Math.Max(System.Math.Abs(p.X), System.Math.Abs(p.Y)));
        Assert.True(maxRim > 0.49, $"rim at {maxRim}");
    }

    [Fact]
    public void Zip_caps_a_small_gap_left_at_the_rim()
    {
        TriangleMesh slab = ThinSheetTests.Box(1, 1, 0.01, 16);
        FaithfulSheetCut.CutResult cut = FaithfulSheetCut.Cut(slab, 0.14)!;
        const int m = 6;
        var pos = new List<Vector3>();
        var faces = new List<int[]>();
        foreach (int sgn in new[] { 1, -1 })
        {
            int b0 = pos.Count;
            for (int j = 0; j <= m; j++)
            {
                for (int i = 0; i <= m; i++)
                {
                    pos.Add(new Vector3(-0.5 + ((double)i / m), -0.5 + ((double)j / m), sgn * 0.005));
                }
            }

            for (int j = 0; j < m; j++)
            {
                for (int i = 0; i < m; i++)
                {
                    if (sgn > 0 && j == 0 && i == 2)
                    {
                        continue; // a quad missing at the rim: the zip leaves a gap there
                    }

                    int a = b0 + (j * (m + 1)) + i, b = a + 1, c = a + m + 2, d = a + m + 1;
                    faces.Add(sgn > 0 ? new[] { a, b, c, d } : new[] { a, d, c, b });
                }
            }
        }

        FaithfulSheetCut.Zip(new QuadMesh(pos.ToArray(), faces), cut, 0.14);
        Assert.Equal(0, FaithfulSheetCut.LastOpenBoundary);
    }

    [Fact]
    public void CapHoles_closes_artifact_holes_and_keeps_genuine_openings()
    {
        // a 4x4 quad grid with two interior holes: a single missing quad and a 2x2 block
        const int m = 6;
        var pos = new List<Vector3>();
        for (int j = 0; j <= m; j++)
        {
            for (int i = 0; i <= m; i++)
            {
                pos.Add(new Vector3(i, j, 0));
            }
        }

        var faces = new List<int[]>();
        for (int j = 0; j < m; j++)
        {
            for (int i = 0; i < m; i++)
            {
                if ((i == 1 && j == 1) || (i >= 3 && i <= 4 && j >= 3 && j <= 4))
                {
                    continue;
                }

                int a = (j * (m + 1)) + i;
                faces.Add(new[] { a, a + 1, a + m + 2, a + m + 1 });
            }
        }

        var mesh = new QuadMesh(pos.ToArray(), faces);
        int outer = 4 * m;
        // the outer rim (24 edges) is a genuine opening; the two holes are not
        QuadMesh capped = FaithfulSheetCut.CapHoles(mesh, 40, loop => loop.Count == outer, p => p);
        Assert.Equal(2, FaithfulSheetCut.LastCapped);
        Assert.Equal(outer, FaithfulSheetCut.OpenEdges(capped));
    }

    [Fact]
    public void PairTriangles_merges_a_split_square_back_into_a_quad()
    {
        var pos = new[] { new Vector3(0, 0, 0), new Vector3(1, 0, 0), new Vector3(1, 1, 0), new Vector3(0, 1, 0) };
        var mesh = new QuadMesh(pos, new List<int[]> { new[] { 0, 1, 2 }, new[] { 0, 2, 3 } });
        QuadMesh merged = FaithfulSheetCut.PairTriangles(mesh);
        Assert.Equal(1, merged.FaceCount);
        Assert.Equal(4, merged.FaceSize(0));
        // winding kept: the quad's normal still points +Z
        ReadOnlySpan<int> q = merged.Face(0);
        Vector3 n = Vector3.Cross(pos[q[1]] - pos[q[0]], pos[q[2]] - pos[q[0]]);
        Assert.True(n.Z > 0);
    }

    [Fact]
    public void PairTrianglesThroughQuads_turns_a_triangle_quad_triangle_row_into_two_quads()
    {
        // bent bottom b0 (0,1) b1 (1,0) b2 (2,0) b3 (3,1), top t0 (0.6,2) t1 (2.4,2):
        // [b0 b1 t0] [b1 b2 t1 t0] [b2 b3 t1] -> two quads (a straight bottom would force a 180-degree corner)
        var pos = new List<Vector3> { new(0, 1, 0), new(1, 0, 0), new(2, 0, 0), new(3, 1, 0), new(0.6, 2, 0), new(2.4, 2, 0) };
        var faces = new List<int[]> { new[] { 0, 1, 4 }, new[] { 1, 2, 5, 4 }, new[] { 2, 3, 5 } };
        var mesh = new QuadMesh(pos.ToArray(), faces);
        QuadMesh paired = FaithfulSheetCut.PairTrianglesThroughQuads(mesh);
        Assert.Equal(1, FaithfulSheetCut.LastTrianglePairsJoined);
        Assert.Equal(2, paired.FaceCount);
        Assert.All(Enumerable.Range(0, paired.FaceCount), f => Assert.Equal(4, paired.FaceSize(f)));
        Assert.Equal(FaithfulSheetCut.OpenEdges(mesh), FaithfulSheetCut.OpenEdges(paired)); // same outline
    }

    [Fact]
    public void PairTrianglesThroughQuads_leaves_a_lone_triangle()
    {
        var pos = new List<Vector3> { new(0, 0, 0), new(1, 0, 0), new(2, 0, 0), new(1, 1, 0), new(2, 1, 0) };
        var faces = new List<int[]> { new[] { 0, 1, 3 }, new[] { 1, 2, 4, 3 } };
        QuadMesh paired = FaithfulSheetCut.PairTrianglesThroughQuads(new QuadMesh(pos.ToArray(), faces));
        Assert.Equal(0, FaithfulSheetCut.LastTrianglePairsJoined);
        Assert.Equal(2, paired.FaceCount);
    }
}
