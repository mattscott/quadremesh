using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Extraction;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// End-to-end faithful pipeline (plan 07 integration): chains the bit-exact-validated faithful field stack
/// — FaithfulPrepass → DirectedEdgeMesh (attributes + adjacency) → FaithfulHierarchy → FaithfulOrientation
/// → FaithfulPosition — from a raw triangle mesh, then feeds the resulting field (N, Q, O) into the
/// existing QuadriFlowSolver integer solve + IntegerGridMesh align + extraction. The bet: the faithful
/// field (bit-identical to QuadriFlow's, foldover-free) makes dense meshes watertight, where our old field
/// left holes. The MSVC rand seed (0) drives the field init, matching the reference's gauge.
/// </summary>
/// <summary>Optional behaviour of <see cref="FaithfulPipeline.Remesh(TriangleMesh,int,bool,FaithfulRemeshSettings)"/>.</summary>
public sealed class FaithfulRemeshSettings
{
    /// <summary>QuadriFlow -sharp: keep creases above 60 degrees on quad edges.</summary>
    public bool PreserveSharp { get; init; }

    /// <summary>With <see cref="PreserveSharp"/>: ignore crease chains shorter than this many quad edges (0 = all).</summary>
    public double SharpMinChainQuads { get; init; }

    /// <summary>QuadriFlow -boundary: constrain the fields along open boundaries.</summary>
    public bool PreserveBoundary { get; init; }

    /// <summary>Detail-driven sizing strength, 0 (uniform quads) to 1 (fully curvature-adaptive). See <see cref="FaithfulDetailSizing"/>.</summary>
    public double DetailSizing { get; init; }

    /// <summary>With <see cref="DetailSizing"/>: largest allowed ratio between the biggest and smallest quad edge.</summary>
    public double DetailMaxRatio { get; init; } = 4.0;

    /// <summary>Keep sheets thinner than a quad (cloth flaps) by remeshing an inflated copy (see <see cref="FaithfulThinSheets"/>).</summary>
    public bool ResolveThinSheets { get; init; }

    /// <summary>Cut sheets thinner than a quad along their rims, remesh front and back as separate surfaces, and zip the
    /// rims back together (see <see cref="FaithfulSheetCut"/>).</summary>
    public bool CutThinSheets { get; init; }

    /// <summary>With <see cref="CutThinSheets"/>: smallest sheet, in quad areas, that is cut (smaller ones are left to
    /// <see cref="ResolveThinSheets"/>).</summary>
    public double SheetCutMinQuads { get; init; } = FaithfulSheetCut.DefaultMinSheetQuads;

    /// <summary>Strength of the soft alignment of quad edges to principal curvature directions, 0 (off) to about 1
    /// (see <see cref="FaithfulCurvatureAlignment"/>); cut sheets are left unaligned.</summary>
    public double CurvatureAlignment { get; init; }

    /// <summary>
    /// Route the integer solve with a plain max flow (QuadriFlow's default mode) instead of the min-cost network simplex
    /// (<c>-mcf</c>). Same constraints and validity; orders of magnitude faster on dense inputs.
    /// </summary>
    public bool FastIntegerSolve { get; init; }

    /// <summary>With <see cref="FastIntegerSolve"/>: route on the coarse zero-edge-collapsed graph first (multi-level); false = one flat graph.</summary>
    public bool HierarchicalFlow { get; init; } = true;

    /// <summary>With <see cref="HierarchicalFlow"/>: exact min-cost flow on the coarsest graph (QuadriFlow -mcf with its hierarchy).</summary>
    public bool MinCostAtTop { get; init; } = true;

    /// <summary>
    /// Regional repair passes (F6): after a pass, input surface the output misses (clusters farther than a quad) gets a
    /// finer lattice (<see cref="RepairScale"/>) and the remesh is re-run; the pass with the least missed surface wins.
    /// </summary>
    public int RepairPasses { get; init; }

    /// <summary>Lattice-step multiplier applied around missed surface in a repair pass.</summary>
    public double RepairScale { get; init; } = 0.6;

    /// <summary>Per-point lattice-step multiplier in input coordinates (set by repair passes; null = none).</summary>
    internal Func<Vector3, double>? SizeMultiplier { get; init; }

    internal FaithfulRemeshSettings With(Func<Vector3, double>? sizeMultiplier) => new()
    {
        PreserveSharp = PreserveSharp, SharpMinChainQuads = SharpMinChainQuads, PreserveBoundary = PreserveBoundary,
        DetailSizing = DetailSizing, DetailMaxRatio = DetailMaxRatio, ResolveThinSheets = ResolveThinSheets, CutThinSheets = CutThinSheets, SheetCutMinQuads = SheetCutMinQuads,
        CurvatureAlignment = CurvatureAlignment,
        FastIntegerSolve = FastIntegerSolve, HierarchicalFlow = HierarchicalFlow, MinCostAtTop = MinCostAtTop, RepairPasses = RepairPasses,
        RepairScale = RepairScale, SizeMultiplier = sizeMultiplier,
    };
}

/// <summary>
/// A pass whose integer lattice did not converge: the first subdivision hit its split cap, which means a large region
/// of inconsistent offsets. Continuing would blow the grid up to several times the input size and exhaust memory, so
/// the pass is abandoned and the caller retries (nudged target) or keeps its best result.
/// </summary>
public sealed class LatticeBlowupException : Exception
{
    public LatticeBlowupException(string message) : base(message) { }

    public LatticeBlowupException() { }

    public LatticeBlowupException(string message, Exception inner) : base(message, inner) { }
}

/// <summary>Integer-solve flow algorithm for the faithful pipeline.</summary>
public enum IntegerFlowMode
{
    /// <summary>Min-cost network simplex (QuadriFlow -mcf); fewest offset changes, slow on dense meshes.</summary>
    MinCost,

    /// <summary>Plain max flow on the full graph (QuadriFlow's default).</summary>
    MaxFlow,

    /// <summary>Max flow on the coarse zero-edge-collapsed graph first, refined level by level.</summary>
    Hierarchical,
}

public static class FaithfulPipeline
{
    /// <summary>
    /// The converged faithful field on the subdivided, normalized field mesh: per-vertex normal,
    /// orientation (Q[0]) and position (O) plus the prepass round-trip transform. The integer solve +
    /// extraction consume this. <see cref="OrientationSingular"/> is the orientation-singularity face set
    /// (Phase 2), needed by the faithful <c>BuildEdgeDiff</c>.
    /// </summary>
    public sealed class FaithfulField
    {
        internal FaithfulField(
            Vector3[] v, int[][] f, int[] e2e, Vector3[] normal, Vector3[] q0, Vector3[] o, double scale,
            FaithfulPrepass prepass, ISet<int> orientationSingular)
        {
            V = v;
            F = f;
            E2E = e2e;
            Normal = normal;
            Q0 = q0;
            O = o;
            Scale = scale;
            Prepass = prepass;
            OrientationSingular = orientationSingular;
        }

        public Vector3[] V { get; }

        public int[][] F { get; }

        /// <summary>Directed-edge twin table (dedge face*3+slot → opposite, −1 on a boundary), from the dedge mesh.</summary>
        public int[] E2E { get; }

        public Vector3[] Normal { get; }

        public Vector3[] Q0 { get; }

        public Vector3[] O { get; }

        public double Scale { get; }

        internal FaithfulPrepass Prepass { get; }

        public ISet<int> OrientationSingular { get; }

        /// <summary>Crease flag per field dedge (face*3+slot) in -sharp mode; null otherwise.</summary>
        internal bool[]? SharpDedges { get; init; }

        /// <summary>Per-vertex lattice-scale multiplier (detail sizing); null for uniform quads.</summary>
        internal double[]? VertexScale { get; init; }
    }

    /// <summary>Runs the faithful field stack (prepass → dedge → hierarchy → orientation → position).</summary>
    public static FaithfulField ComputeField(TriangleMesh input, int targetFaces) => ComputeField(input, targetFaces, preserveSharp: false);

    /// <summary><see cref="ComputeField(TriangleMesh,int,bool,double)"/> without the crease chain filter.</summary>
    public static FaithfulField ComputeField(TriangleMesh input, int targetFaces, bool preserveSharp) =>
        ComputeField(input, targetFaces, preserveSharp, sharpMinChainQuads: 0.0);

    /// <summary><see cref="ComputeField(TriangleMesh,int,bool,double,bool)"/> without -boundary.</summary>
    public static FaithfulField ComputeField(TriangleMesh input, int targetFaces, bool preserveSharp, double sharpMinChainQuads) =>
        ComputeField(input, targetFaces, preserveSharp, sharpMinChainQuads, preserveBoundary: false);

    /// <summary>
    /// <see cref="ComputeField(TriangleMesh,int)"/>; with <paramref name="preserveSharp"/> (QuadriFlow -sharp) the
    /// field mesh's creases (dihedral above 60 degrees) are detected before the normals, so the normal fan breaks there.
    /// </summary>
    /// <param name="sharpMinChainQuads">With <paramref name="preserveSharp"/>: drop crease chains shorter than this many
    /// target quad edges (0 = QuadriFlow's unfiltered behaviour).</param>
    /// <param name="preserveBoundary">QuadriFlow -boundary: constrain the fields along open boundaries (orientation along
    /// the boundary edge, a lattice line through it) and treat boundary edges as creases.</param>
    public static FaithfulField ComputeField(
        TriangleMesh input, int targetFaces, bool preserveSharp, double sharpMinChainQuads, bool preserveBoundary) =>
        ComputeField(input, targetFaces, preserveSharp, sharpMinChainQuads, preserveBoundary, detailSizing: 0.0, detailMaxRatio: 4.0);

    /// <param name="detailSizing">Detail-driven sizing strength (0 = uniform; see <see cref="FaithfulDetailSizing"/>).</param>
    /// <param name="detailMaxRatio">Largest allowed ratio between the biggest and smallest quad edge.</param>
    public static FaithfulField ComputeField(
        TriangleMesh input, int targetFaces, bool preserveSharp, double sharpMinChainQuads, bool preserveBoundary,
        double detailSizing, double detailMaxRatio) =>
        ComputeField(input, targetFaces, preserveSharp, sharpMinChainQuads, preserveBoundary, detailSizing, detailMaxRatio, null);

    internal static FaithfulField ComputeField(
        TriangleMesh input, int targetFaces, bool preserveSharp, double sharpMinChainQuads, bool preserveBoundary,
        double detailSizing, double detailMaxRatio, Func<Vector3, double>? sizeMultiplier, Func<Vector3, bool>? noAlign = null,
        double curvatureAlignment = 0.0)
    {
        ArgumentNullException.ThrowIfNull(input);

        var rawV = new Vector3[input.VertexCount];
        Array.Copy(input.Positions, rawV, rawV.Length);
        var rawF = new int[input.TriangleCount][];
        for (int t = 0; t < input.TriangleCount; t++)
        {
            (int a, int b, int c) = input.Triangle(t);
            rawF[t] = new[] { a, b, c };
        }

        // Re-index vertices by first-appearance-in-faces and drop unreferenced ones, exactly as QuadriFlow's
        // loader.cpp does (NOT our ObjReader's file order). On symmetric / high-genus meshes the vertex
        // labeling drives the coarsening + field tie-breaks, so matching it is required for a faithful field.
        (Vector3[] inV, int[][] inF) = ReindexLikeQuadriflow(rawV, rawF);

        FaithfulPrepass pre = FaithfulPrepass.Run(inV, inF, targetFaces);
        DirectedEdgeMesh dm = DirectedEdgeMesh.Build(pre.V, pre.F);
        if (preserveSharp || preserveBoundary)
        {
            dm.ComputeSharpEdges(markBoundary: preserveBoundary, markDihedral: preserveSharp);
            if (preserveSharp && Environment.GetEnvironmentVariable("QUADREMESH_NO_SHARP_VALIDATE") != "1")
            {
                Stage($"sharpValidate:dropped={dm.ValidateSharpAtScale(0.25 * pre.Scale)}");
            }

            dm.FilterShortSharpChains(sharpMinChainQuads * pre.Scale);
        }

        Vector3[] normal = dm.ComputeSmoothNormal();
        double smoothRadius = double.TryParse(Environment.GetEnvironmentVariable("QUADREMESH_SMOOTH_NORMALS"), System.Globalization.NumberStyles.Float,
            System.Globalization.CultureInfo.InvariantCulture, out double envRadius) ? envRadius : AutoNormalSmoothing(pre);
        if (smoothRadius > 0)
        {
            normal = SmoothNormalsAtScale(pre.V, pre.F, normal, smoothRadius * pre.Scale);
        }
        double[] area = dm.ComputeVertexArea();
        int[][] adj0 = dm.GenerateAdjacency();
        FaithfulHierarchy h = FaithfulHierarchy.Build(pre.V, normal, area, adj0);

        int levels = h.LevelCount;
        var phases = new int[levels][][];
        for (int l = 0; l < levels; l++)
        {
            phases[l] = FaithfulHierarchy.GenerateColoring(h.Adj[l]);
        }

        Vector3[][] nLv = h.N.ToArray();
        Vector3[][] vLv = h.V.ToArray();
        int[][][] adjId = h.Adj.ToArray();
        double[][][] adjW = h.AdjWeight.ToArray();
        int[][,] toUpper = h.ToUpper.ToArray();

        Vector3[][]? cq = null, co = null;
        double[][]? cqw = null, cow = null;
        if (preserveBoundary)
        {
            (cq, cqw, co, cow) = BoundaryConstraints(pre.V, pre.F, dm.E2E, nLv, vLv, toUpper, pre.Scale);
        }

        // Soft alignment to principal curvature directions (strength, 0 = off)
        double curvAlign = curvatureAlignment;
        if (curvAlign > 0)
        {
            bool[]? exclude = null;
            if (noAlign is not null)
            {
                exclude = new bool[pre.V.Length];
                for (int i = 0; i < exclude.Length; i++)
                {
                    exclude[i] = noAlign((pre.V[i] * pre.NormalizeScale) + pre.NormalizeOffset);
                }
            }

            (Vector3[][] ccq, double[][] ccqw) = FaithfulCurvatureAlignment.Build(pre.V, pre.F, normal, nLv, toUpper, pre.Scale, curvAlign, exclude);
            Stage($"curvAlign:strength={curvAlign} constrained={FaithfulCurvatureAlignment.LastConstrainedShare:P1}");
            if (cq is null || cqw is null)
            {
                (cq, cqw) = (ccq, ccqw);
            }
            else
            {
                for (int l = 0; l < cq.Length; l++)
                {
                    for (int i = 0; i < cq[l].Length; i++)
                    {
                        if (cqw[l][i] == 0)
                        {
                            cq[l][i] = ccq[l][i];
                            cqw[l][i] = ccqw[l][i];
                        }
                    }
                }
            }
        }

        double[]? vertexScale = null;
        double[][]? levelScale = null;
        if (detailSizing > 0.0)
        {
            vertexScale = FaithfulDetailSizing.Compute(pre.V, pre.F, normal, area, pre.Scale, detailSizing, detailMaxRatio);
            if (Environment.GetEnvironmentVariable("QUADREMESH_SIZEDUMP") is { Length: > 0 } sizeDump)
            {
                // diagnostic: requested size multiplier per field vertex, input frame ("x y z multiplier")
                using var w = new StreamWriter(sizeDump);
                for (int i = 0; i < pre.V.Length; i++)
                {
                    Vector3 q = (pre.V[i] * pre.NormalizeScale) + pre.NormalizeOffset;
                    w.WriteLine(FormattableString.Invariant($"{q.X:R} {q.Y:R} {q.Z:R} {vertexScale[i]:R}"));
                }
            }

            levelScale = FaithfulDetailSizing.PropagateLevels(vertexScale, levels, toUpper, nLv.Select(x => x.Length).ToArray());
        }

        if (sizeMultiplier is not null)
        {
            var mult = new double[pre.V.Length];
            bool any = false;
            for (int i = 0; i < mult.Length; i++)
            {
                mult[i] = sizeMultiplier((pre.V[i] * pre.NormalizeScale) + pre.NormalizeOffset);
                any |= mult[i] < 1.0;
            }

            if (any)
            {
                vertexScale ??= Enumerable.Repeat(1.0, pre.V.Length).ToArray();
                for (int i = 0; i < mult.Length; i++)
                {
                    vertexScale[i] *= mult[i];
                }

                levelScale = FaithfulDetailSizing.PropagateLevels(vertexScale, levels, toUpper, nLv.Select(x => x.Length).ToArray());
            }
        }

        FaithfulOrientation.Result orient = FaithfulOrientation.Solve(
            nLv, adjId, adjW, phases, toUpper, pre.Scale, pre.F, seed: 0, cq, cqw);
        Vector3[] anchor = FaithfulPosition.Solve(
            vLv, nLv, orient.Q, adjId, adjW, phases, toUpper, pre.Scale, seed: 0, co, cow, cq, levelScale);

        return new FaithfulField(
            pre.V, pre.F, dm.E2E, normal, orient.Q[0], anchor, pre.Scale, pre,
            new HashSet<int>(orient.Singularities.Keys))
        {
            SharpDedges = preserveSharp || preserveBoundary ? dm.SharpEdges : null,
            VertexScale = vertexScale,
        };
    }

    /// <summary>
    /// QuadriFlow -boundary field constraints (main.cpp): every boundary dedge pins both endpoints' orientation to the
    /// edge direction and their position constraint to the endpoint (weight 1); then
    /// <c>Hierarchy::propagateConstraints</c> carries them up the levels, quirks included (the both-children orientation
    /// case passes the constraint vectors as normals; the coarse position constraint is corrected with
    /// <c>n·(cq - v)</c>; weights are clamped to 1).
    /// </summary>
    private static (Vector3[][] Cq, double[][] Cqw, Vector3[][] Co, double[][] Cow) BoundaryConstraints(
        Vector3[] v, int[][] f, int[] e2e, Vector3[][] n, Vector3[][] vLv, int[][,] toUpper, double scale)
    {
        int levels = n.Length;
        var cq = new Vector3[levels][];
        var co = new Vector3[levels][];
        var cqw = new double[levels][];
        var cow = new double[levels][];
        for (int l = 0; l < levels; l++)
        {
            cq[l] = new Vector3[n[l].Length];
            co[l] = new Vector3[n[l].Length];
            cqw[l] = new double[n[l].Length];
            cow[l] = new double[n[l].Length];
        }

        for (int i = 0; i < f.Length * 3; i++)
        {
            if (e2e[i] != -1)
            {
                continue;
            }

            int i0 = f[i / 3][i % 3];
            int i1 = f[i / 3][(i + 1) % 3];
            Vector3 p0 = v[i0];
            Vector3 p1 = v[i1];
            Vector3 edge = p1 - p0;
            if (edge.LengthSquared > 0)
            {
                edge /= edge.Length;
                co[0][i0] = p0;
                co[0][i1] = p1;
                cq[0][i0] = cq[0][i1] = edge;
                cqw[0][i0] = cqw[0][i1] = cow[0][i0] = cow[0][i1] = 1.0;
            }
        }

        for (int l = 0; l < levels - 1; l++)
        {
            int[,] tu = toUpper[l];
            for (int i = 0; i < n[l + 1].Length; i++)
            {
                int u0 = tu[0, i];
                int u1 = tu[1, i];
                Vector3 c = Vector3.Zero, o = Vector3.Zero;
                double cqwN = 0.0, cowN = 0.0;
                bool hasCq0 = cqw[l][u0] != 0;
                bool hasCq1 = u1 != -1 && cqw[l][u1] != 0;
                bool hasCo0 = cow[l][u0] != 0;
                bool hasCo1 = u1 != -1 && cow[l][u1] != 0;
                if (hasCq0 && !hasCq1)
                {
                    c = cq[l][u0];
                    cqwN = cqw[l][u0];
                }
                else if (hasCq1 && !hasCq0)
                {
                    c = cq[l][u1];
                    cqwN = cqw[l][u1];
                }
                else if (hasCq1 && hasCq0)
                {
                    (Vector3 a, Vector3 b) = FaithfulOrientation.CompatOrient(cq[l][u0], cq[l][u0], cq[l][u1], cq[l][u1]);
                    c = (a * cqw[l][u0]) + (b * cqw[l][u1]);
                    cqwN = cqw[l][u0] + cqw[l][u1];
                }

                if (c != Vector3.Zero)
                {
                    Vector3 nn = n[l + 1][i];
                    c -= Vector3.Dot(nn, c) * nn;
                    if (c.LengthSquared > 1e-9)
                    {
                        c /= c.Length;
                    }
                }

                if (hasCo0 && !hasCo1)
                {
                    o = co[l][u0];
                    cowN = cow[l][u0];
                }
                else if (hasCo1 && !hasCo0)
                {
                    o = co[l][u1];
                    cowN = cow[l][u1];
                }
                else if (hasCo1 && hasCo0)
                {
                    double inv = 1.0 / scale;
                    (Vector3 a, Vector3 b) = FaithfulPosition.CompatPosition(
                        vLv[l][u0], n[l][u0], cq[l][u0], co[l][u0], vLv[l][u1], n[l][u1], cq[l][u1], co[l][u1],
                        scale, scale, inv, inv, scale, scale, inv, inv);
                    cowN = cow[l][u0] + cow[l][u1];
                    o = ((a * cow[l][u0]) + (b * cow[l][u1])) / cowN;
                }

                if (o != Vector3.Zero)
                {
                    Vector3 nn = n[l + 1][i];
                    o -= Vector3.Dot(nn, c - vLv[l + 1][i]) * nn;
                }

                cqw[l + 1][i] = cqwN > 0 ? 1 : 0;
                cow[l + 1][i] = cowN > 0 ? 1 : 0;
                cq[l + 1][i] = c;
                co[l + 1][i] = o;
            }
        }

        return (cq, cqw, co, cow);
    }

    /// <summary>
    /// Remeshes a triangle mesh to a faithful quad mesh. <paramref name="targetFaces"/> is the field face
    /// budget — QuadriFlow's <c>-f N</c> — NOT the output count: the integer extraction undershoots it
    /// (mesh-dependently; a simple sphere undershoots far more than a dense organic mesh), exactly as
    /// QuadriFlow's <c>-f</c> does. Resolution matters for genus/holes — happy is genus-6 watertight at
    /// <c>-f5000</c> but develops triangular holes at coarser budgets (QuadriFlow does too); pick the budget,
    /// like <c>-f</c>.
    /// </summary>
    public static QuadMesh Remesh(TriangleMesh input, int targetFaces) => Remesh(input, targetFaces, faithfulFlow: true);

    /// <summary>The outcome of a <see cref="SearchMinBudget"/> run.</summary>
    public sealed class BudgetSearchResult
    {
        /// <summary>The recommended field budget to pass as <c>targetFaces</c> to <see cref="Remesh(TriangleMesh,int)"/>
        /// (QuadriFlow's <c>-f</c>) — the coarsest that met the gate, padded by the safety margin.</summary>
        public int Budget { get; init; }

        /// <summary>The OUTPUT quad count produced at <see cref="Budget"/> (undershoots the budget).</summary>
        public int OutputQuads { get; init; }

        /// <summary>Euler characteristic of the result (2 − 2·genus for a closed mesh).</summary>
        public int Chi { get; init; }

        /// <summary>Boundary edges of the result (0 = watertight).</summary>
        public int BoundaryEdges { get; init; }

        /// <summary>Hole-patches the extractor applied to reach watertight (0 = the raw extraction was clean).</summary>
        public int Patches { get; init; }

        /// <summary>How many full remeshes the search performed.</summary>
        public int Probes { get; init; }

        /// <summary>True if a budget meeting the gate (watertight + <c>expectedChi</c>) was found in range.</summary>
        public bool Found { get; init; }

        /// <summary>The remeshed result at <see cref="Budget"/>.</summary>
        public QuadMesh Mesh { get; init; } = null!;
    }

    /// <summary>
    /// SCANS field budgets (the <c>targetFaces</c> / QuadriFlow <c>-f</c> to pass to
    /// <see cref="Remesh(TriangleMesh,int)"/>) from coarse to fine and returns the LOWEST that yields a
    /// watertight mesh with the expected topology (Euler characteristic <paramref name="expectedChi"/> =
    /// 2 − 2·genus for a closed surface). A scan — NOT a bisection — because the gate is non-monotonic in the
    /// budget: position-field foldovers (which cause holes / spurious handles) appear and vanish as the field's
    /// singularities snap to discrete positions, so even a finer budget can fail where a coarser one passed.
    /// The result is therefore the lowest PROBED budget that passes, not a guaranteed floor; verify the value
    /// (and re-scan a tighter range) before relying on a coarse mesh. <see cref="BudgetSearchResult.Probes"/>
    /// reports the cost (each probe is a full remesh — an offline calibration step). The OUTPUT quad count
    /// undershoots the budget (mesh-dependently). The full scan is returned via <paramref name="scan"/>.
    /// </summary>
    /// <param name="expectedChi">Target Euler characteristic. Tip: remesh once at <paramref name="maxBudget"/>
    /// and read its χ if you don't know the genus a priori.</param>
    public static BudgetSearchResult SearchMinBudget(
        TriangleMesh input, int expectedChi, out IReadOnlyList<BudgetSearchResult> scan,
        int minBudget = 800, int maxBudget = 8000, int steps = 16)
    {
        ArgumentNullException.ThrowIfNull(input);
        if (minBudget < 4 || maxBudget <= minBudget || steps < 1)
        {
            throw new ArgumentException("Require 4 <= minBudget < maxBudget and steps >= 1.");
        }

        int probes = 0;
        BudgetSearchResult Probe(int budget)
        {
            QuadMesh m = Remesh(input, budget);
            probes++;
            HalfEdgeMesh he = HalfEdgeMesh.FromQuadMesh(m);
            int bd = 0;
            for (int e = 0; e < he.EdgeCount; e++)
            {
                if (he.Twin(he.EdgeHalfEdge(e)) < 0)
                {
                    bd++;
                }
            }

            return new BudgetSearchResult
            {
                Budget = budget,
                OutputQuads = m.FaceCount,
                Chi = he.VertexCount - he.EdgeCount + he.FaceCount,
                BoundaryEdges = bd,
                Patches = QuadHoleFiller.LastQuadsAdded + QuadHoleFiller.LastOddTrianglesAdded,
                Mesh = m,
            };
        }

        var probed = new List<BudgetSearchResult>();
        scan = probed;
        BudgetSearchResult? passing = null;
        BudgetSearchResult? bestEffort = null;
        for (int i = 0; i <= steps; i++)
        {
            int budget = minBudget + ((maxBudget - minBudget) * i / steps);
            BudgetSearchResult r = Probe(budget);
            probed.Add(r);

            // Best-effort fallback: prefer fewest boundary edges, then closest χ to the target.
            if (bestEffort is null
                || r.BoundaryEdges < bestEffort.BoundaryEdges
                || (r.BoundaryEdges == bestEffort.BoundaryEdges
                    && System.Math.Abs(r.Chi - expectedChi) < System.Math.Abs(bestEffort.Chi - expectedChi)))
            {
                bestEffort = r;
            }

            if (r.BoundaryEdges == 0 && r.Chi == expectedChi)
            {
                passing = r; // lowest passing (scan runs coarse → fine)
                break;
            }
        }

        BudgetSearchResult pick = passing ?? bestEffort!;
        return new BudgetSearchResult
        {
            Budget = pick.Budget, OutputQuads = pick.OutputQuads, Chi = pick.Chi,
            BoundaryEdges = pick.BoundaryEdges, Patches = pick.Patches, Probes = probes,
            Found = passing is not null, Mesh = pick.Mesh,
        };
    }

    /// <summary>
    /// Remeshes to a faithful quad mesh. When <paramref name="faithfulFlow"/> is true (the default) the integer
    /// flow uses the bit-exact <see cref="QuadriFlowSolver.SolveFaithful"/> (LEMON NetworkSimplex +
    /// mt19937/MSVC-shuffle Balance), which reproduces QuadriFlow's <c>-mcf</c> solution and makes the dense
    /// corpus watertight (6/7 at golden-count). Passing false selects the older SSP
    /// <see cref="QuadriFlowSolver.Solve"/>, kept for comparison.
    /// </summary>
    public static QuadMesh Remesh(TriangleMesh input, int targetFaces, bool faithfulFlow) =>
        Remesh(input, targetFaces, faithfulFlow, preserveSharp: false);

    /// <summary>
    /// <see cref="Remesh(TriangleMesh,int,bool)"/> with QuadriFlow's <c>-sharp</c> mode: creases are detected on the
    /// field mesh, locked in the integer solve, carried through subdivision, and the post-solve position passes
    /// keep the output's crease vertices on them.
    /// </summary>
    public static QuadMesh Remesh(TriangleMesh input, int targetFaces, bool faithfulFlow, bool preserveSharp) =>
        Remesh(input, targetFaces, faithfulFlow, preserveSharp, sharpMinChainQuads: 0.0);

    /// <summary>
    /// <see cref="Remesh(TriangleMesh,int,bool,bool)"/> with the crease chain filter (see
    /// <see cref="DirectedEdgeMesh.FilterShortSharpChains"/>).
    /// </summary>
    public static QuadMesh Remesh(TriangleMesh input, int targetFaces, bool faithfulFlow, bool preserveSharp, double sharpMinChainQuads) =>
        Remesh(input, targetFaces, faithfulFlow, preserveSharp, sharpMinChainQuads, preserveBoundary: false);

    /// <summary>-sharp (with chain filter) and -boundary.</summary>
    public static QuadMesh Remesh(
        TriangleMesh input, int targetFaces, bool faithfulFlow, bool preserveSharp, double sharpMinChainQuads, bool preserveBoundary) =>
        Remesh(input, targetFaces, faithfulFlow, new FaithfulRemeshSettings
        {
            PreserveSharp = preserveSharp, SharpMinChainQuads = sharpMinChainQuads, PreserveBoundary = preserveBoundary,
        });

    /// <summary>Full option set (see <see cref="FaithfulRemeshSettings"/>).</summary>
    public static QuadMesh Remesh(TriangleMesh input, int targetFaces, bool faithfulFlow, FaithfulRemeshSettings settings)
    {
        ArgumentNullException.ThrowIfNull(input);
        ArgumentNullException.ThrowIfNull(settings);
        QuadMesh best = RemeshWithRetry(input, targetFaces, faithfulFlow, settings);
        if (settings.RepairPasses <= 0)
        {
            return best;
        }

        double step = FaithfulRepair.LatticeStep(input, targetFaces);
        Vector3[] missed = FaithfulRepair.MissedSurface(input, best, step);
        Stage($"repair:pass0 missed={missed.Length}");
        Func<Vector3, double>? mult = settings.SizeMultiplier;
        for (int pass = 1; pass <= settings.RepairPasses && missed.Length > 0; pass++)
        {
            mult = FaithfulRepair.Refine(mult, missed, step, settings.RepairScale);
            QuadMesh candidate;
            try
            {
                candidate = RemeshOnce(input, targetFaces, faithfulFlow, settings.With(mult));
            }
            catch (LatticeBlowupException)
            {
                Stage($"repair:pass{pass} abandoned (lattice blowup)");
                break;
            }

            Vector3[] left = FaithfulRepair.MissedSurface(input, candidate, step);
            Stage($"repair:pass{pass} missed={left.Length} (was {missed.Length})");
            if (left.Length >= missed.Length)
            {
                break;
            }

            best = candidate;
            missed = left;
        }

        return best;
    }

    /// <summary>RemeshOnce; on a lattice blowup, retries with the target nudged by ±2% (the failure is chaotic in the
    /// target), up to three times.</summary>
    private static QuadMesh RemeshWithRetry(TriangleMesh input, int targetFaces, bool faithfulFlow, FaithfulRemeshSettings settings)
    {
        double[] nudges = { 1.0, 1.02, 0.98, 1.04 };
        for (int k = 0; ; k++)
        {
            try
            {
                return RemeshOnce(input, (int)System.Math.Round(targetFaces * nudges[k]), faithfulFlow, settings);
            }
            catch (LatticeBlowupException) when (k + 1 < nudges.Length)
            {
                Stage($"blowupRetry:{k + 1}");
            }
        }
    }

    private static QuadMesh RemeshOnce(TriangleMesh input, int targetFaces, bool faithfulFlow, FaithfulRemeshSettings settings)
    {

        TriangleMesh uncut = input;
        FaithfulSheetCut.CutResult? cut = settings.CutThinSheets ? FaithfulSheetCut.Cut(input, targetFaces, settings.SheetCutMinQuads) : null;
        if (cut is not null)
        {
            input = cut.Mesh;
            DumpTriangles("0_cut", input);
        }

        Stage($"sheetCut:sheets={cut?.Sheets ?? 0} edges={cut?.CutEdges ?? 0} {(settings.CutThinSheets ? FaithfulSheetCut.LastDiagnostics : "")}");
        TriangleMesh original = input;
        TriangleMesh? inflated = settings.ResolveThinSheets ? FaithfulThinSheets.Inflate(input, targetFaces) : null;
        if (inflated is not null)
        {
            input = inflated;
        }

        Stage($"thinSheets:{FaithfulThinSheets.LastInflatedVertices}");

        Stage("computeField:start");
        FaithfulField field = ComputeField(
            input, targetFaces, settings.PreserveSharp, settings.SharpMinChainQuads, settings.PreserveBoundary, settings.DetailSizing,
            settings.DetailMaxRatio, settings.SizeMultiplier, cut is null ? null : FaithfulSheetCut.SheetMask(cut, FaithfulSheetCut.LatticeStep(uncut, targetFaces)),
            settings.CurvatureAlignment);
        Stage("computeField:done");
        FaithfulPrepass pre = field.Prepass;
        Vector3[] normal = field.Normal;
        Vector3[] anchor = field.O;

        // --- Existing QuadriFlow integer solve + extraction, fed the faithful field --------------------
        var flatF = new int[pre.F.Length * 3];
        for (int f = 0; f < pre.F.Length; f++)
        {
            flatF[(f * 3) + 0] = pre.F[f][0];
            flatF[(f * 3) + 1] = pre.F[f][1];
            flatF[(f * 3) + 2] = pre.F[f][2];
        }

        var fieldMesh = new TriangleMesh(pre.V, flatF);
        HalfEdgeMesh he = HalfEdgeMesh.FromTriangleMesh(fieldMesh);
        var scaleArr = new double[pre.V.Length];
        for (int i = 0; i < scaleArr.Length; i++)
        {
            scaleArr[i] = field.VertexScale is { } vs ? pre.Scale * vs[i] : pre.Scale;
        }

        // Bit-exact faithful integer setup (validated vs the reference dump): the 4×4-midpoint-search
        // edge_diff + the DisjointOrientTree comb, instead of QuadriFlowSolver's naive round() + rank comb.
        // The solver then only runs Balance + the (single-level) integer flow on this faithful state.
        Stage("buildEdgeDiff:start");
        FaithfulIntegerSolve.EdgeInfo edgeInfo = FaithfulIntegerSolve.BuildEdgeDiff(
            field.V, normal, field.Q0, anchor, field.F, field.E2E, pre.Scale, field.OrientationSingular, field.VertexScale);
        int[][] faceEdgeOrients = FaithfulIntegerSolve.ComputeFaceEdgeOrients(
            normal, field.Q0, field.F, edgeInfo.FaceEdgeIds, edgeInfo.EdgeDiff.Length, field.OrientationSingular);
        Stage("buildEdgeDiff:done");
        if (StageOn)
        {
            int big = 0, mx = 0;
            foreach (Vec2i d in edgeInfo.EdgeDiff)
            {
                int m = System.Math.Max(System.Math.Abs(d.X), System.Math.Abs(d.Y));
                mx = System.Math.Max(mx, m);
                big += m > 1 ? 1 : 0;
            }

            double sMin = double.MaxValue, sMax = 0;
            if (field.VertexScale is { } vsd)
            {
                foreach (double x in vsd)
                {
                    sMin = System.Math.Min(sMin, x);
                    sMax = System.Math.Max(sMax, x);
                }
            }

            Stage($"diag:rawDiff max={mx} over1={big}/{edgeInfo.EdgeDiff.Length} orientSing={field.OrientationSingular.Count} vscale=[{sMin:F3},{sMax:F3}] scale={pre.Scale:G4}");
        }

        var solver = new QuadriFlowSolver(
            he, field.Q0, normal, anchor, scaleArr, field.F, edgeInfo.FaceEdgeIds, edgeInfo.EdgeDiff,
            edgeInfo.EdgeValues, faceEdgeOrients, field.OrientationSingular);
        if (field.SharpDedges is { } sharpDedges)
        {
            // The faithful solver's faces follow the field faces, so the field's crease dedges index straight in.
            Stage($"sharpLocks:{sharpDedges.Count(x => x)}");
            solver.ApplySharpDedges(AlignSharpToSolver(solver, field.F, sharpDedges));
        }
        // SolveFaithful (plan 08) is bit-exact to QuadriFlow's -mcf post-flow edge_diff; opt-in while it's
        // productionized (armadillo robustness + resolution reconciliation). Default stays the SSP Solve().
        Stage("solve:start");
        if (faithfulFlow && settings.FastIntegerSolve && settings.HierarchicalFlow)
        {
            solver.SolveMaxFlowHierarchical(minCostAtTop: settings.MinCostAtTop);
            Stage($"flowUnrouted:{solver.LastUnroutedFlow}");
        }
        else if (faithfulFlow && settings.FastIntegerSolve)
        {
            solver.SolveMaxFlow();
        }
        else if (faithfulFlow)
        {
            solver.SolveFaithful();
        }
        else
        {
            solver.Solve();
        }

        Stage("solve:done");
        if (StageOn)
        {
            int big = 0, mx = 0;
            for (int e = 0; e < solver.EdgeCount; e++)
            {
                Vec2i d = solver.EdgeDiff(e);
                int m = System.Math.Max(System.Math.Abs(d.X), System.Math.Abs(d.Y));
                mx = System.Math.Max(mx, m);
                big += m > 1 ? 1 : 0;
            }

            Stage($"diag:solvedDiff max={mx} over1={big}");
        }
        IntegerGridMesh grid = IntegerGridMesh.FromSolver(solver);
        if (field.SharpDedges is { } fieldSharp)
        {
            grid.SetSharpDedges(AlignSharpToGrid(grid, field.F, fieldSharp));
        }
        Stage("align:start");
        AlignLatticeFaithful(grid);
        Stage("align:done");

        // Post-solve position passes (QuadriFlow: optimize_positions_sharp, then optimize_positions_fixed): pin the
        // crease lattice points to their resampled crease chains (-sharp only), then re-solve every lattice point
        // so each edge's 3D offset matches its integer offset, before extraction averages them.
        var sharpVertices = new SortedSet<int>();
        for (int d = 0; d < grid.FaceCount * 3; d++)
        {
            if (grid.IsSharpDedge(d))
            {
                sharpVertices.Add(grid.FaceCorner(d / 3, d % 3));
                sharpVertices.Add(grid.FaceCorner(d / 3, (d + 1) % 3));
            }
        }

        Dictionary<int, (Vector3 Pos, Vector3 Dir)> sharpConstraints = sharpVertices.Count > 0
            ? FaithfulPositionsSharp.Optimize(grid, sharpVertices)
            : new Dictionary<int, (Vector3 Pos, Vector3 Dir)>();
        Stage($"positionsSharp:done constraints={sharpConstraints.Count}");
        Stage("positionsFixed:start");
        FaithfulPositionsFixed.Optimize(grid, sharpVertices, sharpConstraints);
        Stage("positionsFixed:done");

        // Faithful coarsening (plan 07 D10): the connectivity for extraction comes from the reference's
        // DownsampleEdgeGraph(...).back() (QuadriFlow's AdvancedExtractQuad), NOT the ad-hoc vertex union.
        // The ad-hoc dual keys coarse edges by vertex pair, which mis-pairs the diagonals around high-genus
        // handles and leaves unfillable boundary loops — the structural holes on happy (cuts its unpaired
        // diagonals 20→2, boundary 34→10). A wash on the lower-genus meshes (they already extract clean).
        Stage("extract:start");
        var extractor = new QuadriFlowExtractor(grid, faithfulCoarsening: true);
        QuadMesh raw = extractor.Extract();
        int[][] members = extractor.VertexMembers;
        Stage("extract:done");
        Dump("1_extract", raw, pre);

        // Fill small artifact holes UNCONDITIONALLY, exactly as QuadriFlow's AdvancedExtractQuad calls
        // FixHoles (parametrizer-flip.cpp:516) — it walks every boundary loop and fills only those shorter
        // than QuadHoleFiller.MaxLoopVertices (25, matching QuadriFlow), so genuine open boundaries are left
        // intact. The old `IsClosed` gate skipped filling whenever the field mesh had even one stray boundary
        // half-edge (e.g. happy has 7 on an 81k-vertex closed surface), which left happy's quad holes open.
        Stage("holeFill:start");
        Func<IReadOnlyList<Vector3>, bool>? isOpening = OpeningTest(field);
        if (Environment.GetEnvironmentVariable("QUADREMESH_SKIP_HOLEFILL") != "1") // ablation switch
        {
            raw = QuadHoleFiller.Fill(raw, isOpening);
        }
        Stage("holeFill:done");
        Dump("2_holefill", raw, pre);

        Stage("fixValence:start");
        QuadMesh quads = Environment.GetEnvironmentVariable("QUADREMESH_SKIP_VALENCE") == "1" ? raw : QuadMeshCleanup.FixValence(raw); // ablation switch
        Stage("fixValence:done");
        Dump("3_fixvalence", quads, pre);

        // Robustness: close any short ODD (e.g. triangular) boundary loop the quad hole-filler can't tile.
        // These only occur at coarse resolution (QuadriFlow leaves them too); the resolution headroom avoids
        // them in practice, so this is usually a no-op. Quad-dominant by a few triangles when it fires.
        if (Environment.GetEnvironmentVariable("QUADREMESH_SKIP_CLOSELOOPS") != "1") // ablation switch
        {
            quads = QuadHoleFiller.CloseOddBoundaryLoops(quads, isOpening);
        }

        // Final geometry pass (QuadriFlow's ComputeIndexMap tail + optimize_positions_dynamic): fit every quad
        // corner so its edges match the integer solution, anchored to the field surface. Hole filling and the
        // odd-loop closer keep vertex indices; FixValence only duplicates and compacts vertices without moving
        // them, so each final vertex's field members are recovered by exact position.
        Stage("positionsDynamic:start");
        if (Environment.GetEnvironmentVariable("QUADREMESH_SKIP_DYNAMIC") != "1") // experiment switch
        {
            QuadMesh beforeDynamic = quads;
            quads = FaithfulPositionsDynamic.Optimize(quads, MapMembers(raw, members, quads), grid, sharpConstraints);
            if (cut is not null && quads.VertexCount == beforeDynamic.VertexCount)
            {
                // The cut rims are free boundaries (no boundary constraint): the dynamic fit has nothing holding them
                // and pulls them inward, peeling up to several quads off a sheet's edge (a character's cape). Keep the rim
                // vertices where extraction put them; the zip snaps them onto the rim afterwards.
                int pinned = FaithfulSheetCut.PinBoundary(quads, beforeDynamic);
                Stage($"sheetCut:pinnedRim={pinned}");
            }
        }
        Stage("positionsDynamic:done");
        Dump("4_dynamic", quads, pre);

        // Close any short boundary loop the dedge-walking fillers could not reach (crease junctions in -sharp mode).
        if (Environment.GetEnvironmentVariable("QUADREMESH_SKIP_CLOSELOOPS") != "1") // ablation switch
        {
            quads = QuadHoleFiller.CloseRemainingSmallLoops(quads, isOpening);
        }
        Stage($"closeSmallLoops:{QuadHoleFiller.LastSmallLoopsClosed}");

        // The whole field/extraction runs in NormalizeMesh's unit-box space; map vertices back to the
        // input's coordinates before snapping to the original surface (else off-origin meshes collapse).
        var unnorm = new Vector3[quads.VertexCount];
        for (int i = 0; i < unnorm.Length; i++)
        {
            unnorm[i] = (quads.Positions[i] * pre.NormalizeScale) + pre.NormalizeOffset;
        }

        var unnormFaces = new int[quads.FaceCount][];
        for (int f = 0; f < quads.FaceCount; f++)
        {
            unnormFaces[f] = quads.Face(f).ToArray();
        }

        // QuadriFlow writes the dynamic positions as-is; a final closest-point snap onto the original input
        // (not the field mesh) measurably tightens creases on top of it (fandisk: crease distance 0.255% ->
        // 0.245%, max error 1.39% -> 1.36%), so it stays as the last step.
        Stage("project:start");
        QuadMesh result = inflated is null
            ? ProjectToSurface(new QuadMesh(unnorm, unnormFaces), Bvh.Build(input))
            : FaithfulThinSheets.Deflate(new QuadMesh(unnorm, unnormFaces), inflated, original, 0.5 * pre.Scale * pre.NormalizeScale);
        Stage($"deflateFallbacks:{FaithfulThinSheets.LastDeflateFallbacks}");
        if (cut is not null && Environment.GetEnvironmentVariable("QUADREMESH_SHEETCUT_NOZIP") != "1")
        {
            double zipStep = pre.Scale * pre.NormalizeScale;
            DumpMesh("4c_prezip", result);
            Stage($"sheetZip:step={zipStep.ToString("R", System.Globalization.CultureInfo.InvariantCulture)} target={targetFaces}");
            result = FaithfulSheetCut.ZipAndClose(result, cut, uncut, zipStep);
            Stage($"sheetZip:welded={FaithfulSheetCut.LastWelded} open={FaithfulSheetCut.OpenEdges(result)} capped={FaithfulSheetCut.LastCapped} triPairs={FaithfulSheetCut.LastTrianglePairsJoined}");
        }

        DumpMesh("5_final_pass", result);
        if (inflated is not null)
        {
            DumpTriangles("0_inflated", inflated);
        }
        Stage("project:done");
        return result;
    }

    /// <summary>When <c>QUADREMESH_STAGELOG</c> names a file path, stage markers are appended to it so a hung
    /// or crashed run still records the last stage it entered (this is how the SSP subdivide OOM was localized).</summary>
    private static readonly string? StageLogPath =
        Environment.GetEnvironmentVariable("QUADREMESH_STAGELOG") is { Length: > 0 } p ? p : null;

    private static bool StageOn => StageLogPath is not null;

    /// <summary>Appends a stage marker with a timestamp and flushes immediately. No-op (and never evaluated —
    /// callers guard interpolated messages with <see cref="StageOn"/>) unless stage logging is enabled.</summary>
    /// <summary>When <c>QUADREMESH_DUMPDIR</c> is set, writes the mesh after a post-solve stage there (input frame, OBJ).</summary>
    private static void Dump(string name, QuadMesh mesh, FaithfulPrepass pre)
    {
        string? dir = Environment.GetEnvironmentVariable("QUADREMESH_DUMPDIR");
        if (string.IsNullOrEmpty(dir))
        {
            return;
        }

        Directory.CreateDirectory(dir);
        using var w = new StreamWriter(Path.Combine(dir, name + ".obj"));
        for (int i = 0; i < mesh.VertexCount; i++)
        {
            Vector3 v = (mesh.Positions[i] * pre.NormalizeScale) + pre.NormalizeOffset;
            w.WriteLine(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"v {v.X:R} {v.Y:R} {v.Z:R}"));
        }

        for (int f = 0; f < mesh.FaceCount; f++)
        {
            w.WriteLine("f " + string.Join(' ', mesh.Face(f).ToArray().Select(i => (i + 1).ToString(System.Globalization.CultureInfo.InvariantCulture))));
        }
    }

    private static void DumpMesh(string name, QuadMesh mesh)
    {
        string? dir = Environment.GetEnvironmentVariable("QUADREMESH_DUMPDIR");
        if (string.IsNullOrEmpty(dir))
        {
            return;
        }

        Directory.CreateDirectory(dir);
        using var w = new StreamWriter(Path.Combine(dir, name + ".obj"));
        foreach (Vector3 v in mesh.Positions)
        {
            w.WriteLine(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"v {v.X:R} {v.Y:R} {v.Z:R}"));
        }

        for (int f = 0; f < mesh.FaceCount; f++)
        {
            w.WriteLine("f " + string.Join(' ', mesh.Face(f).ToArray().Select(i => (i + 1).ToString(System.Globalization.CultureInfo.InvariantCulture))));
        }
    }

    private static void DumpTriangles(string name, TriangleMesh mesh)
    {
        string? dir = Environment.GetEnvironmentVariable("QUADREMESH_DUMPDIR");
        if (string.IsNullOrEmpty(dir))
        {
            return;
        }

        Directory.CreateDirectory(dir);
        using var w = new StreamWriter(Path.Combine(dir, name + ".obj"));
        foreach (Vector3 v in mesh.Positions)
        {
            w.WriteLine(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"v {v.X:R} {v.Y:R} {v.Z:R}"));
        }

        for (int t = 0; t < mesh.Indices.Length; t += 3)
        {
            w.WriteLine(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"f {mesh.Indices[t] + 1} {mesh.Indices[t + 1] + 1} {mesh.Indices[t + 2] + 1}"));
        }
    }

    private static void Stage(string name)
    {
        if (StageLogPath is null)
        {
            return;
        }

        System.IO.File.AppendAllText(StageLogPath, $"{DateTime.Now:HH:mm:ss.fff} {name}{Environment.NewLine}");
    }

    /// <summary>
    /// Aligns the lattice to the integer grid in QuadriFlow's order (parametrizer.cpp:110–133):
    /// subdivide → FixFlip → subdivide. Production's <see cref="QuadRemesher.AlignLatticeForExtraction"/>
    /// adds a <i>leading</i> FixFlip to shrink the OLD dirty field's foldover rings before the first
    /// subdivide; the faithful field doesn't need it (and the leading FixFlip badly hurt the ref-order
    /// CAD meshes — rocker-arm's foldovers jumped 60→532). Subdividing first normalizes |edge_diff|≤1 so
    /// FixFlip then operates on a clean ±1 graph. We additionally run <see cref="IntegerGridMesh.FixFlipSat"/>
    /// — the reference gates it behind <c>-sat</c> (off by default) but it only ever removes foldovers, a
    /// strict quality gain (armadillo extraction negArea 259→237) at ~15% runtime on dense meshes.
    /// </summary>
    /// <summary>
    /// Field members of each vertex of <paramref name="cleaned"/>, matched by exact position to the extractor's
    /// output <paramref name="raw"/> (the cleanup stages copy positions verbatim; duplicates share members).
    /// </summary>
    private static int[][] MapMembers(QuadMesh raw, int[][] members, QuadMesh cleaned)
    {
        var byPos = new Dictionary<Vector3, List<int>>();
        for (int i = 0; i < raw.VertexCount; i++)
        {
            if (!byPos.TryGetValue(raw.Positions[i], out List<int>? list))
            {
                list = new List<int>();
                byPos[raw.Positions[i]] = list;
            }

            if (i < members.Length)
            {
                list.AddRange(members[i]);
            }
        }

        var result = new int[cleaned.VertexCount][];
        for (int i = 0; i < cleaned.VertexCount; i++)
        {
            result[i] = byPos.TryGetValue(cleaned.Positions[i], out List<int>? list) ? list.Distinct().ToArray() : Array.Empty<int>();
        }

        return result;
    }

    /// <summary>
    /// Field crease flags re-indexed onto the grid's faces. The grid is built from the solver, whose faces follow the
    /// field faces; this verifies that (corners in the same slots) and otherwise matches faces by their corner set.
    /// </summary>
    private static bool[] AlignSharpToGrid(IntegerGridMesh grid, int[][] fieldF, bool[] fieldSharp)
    {
        var result = new bool[grid.FaceCount * 3];
        Dictionary<(int, int, int), int>? byCorners = null;
        for (int f = 0; f < System.Math.Min(grid.FaceCount, fieldF.Length); f++)
        {
            int[] ff = fieldF[f];
            if (grid.FaceCorner(f, 0) == ff[0] && grid.FaceCorner(f, 1) == ff[1] && grid.FaceCorner(f, 2) == ff[2])
            {
                result[f * 3] = fieldSharp[f * 3];
                result[(f * 3) + 1] = fieldSharp[(f * 3) + 1];
                result[(f * 3) + 2] = fieldSharp[(f * 3) + 2];
                continue;
            }

            if (byCorners is null)
            {
                byCorners = new Dictionary<(int, int, int), int>();
                for (int g = 0; g < fieldF.Length; g++)
                {
                    int[] c = fieldF[g].OrderBy(x => x).ToArray();
                    byCorners[(c[0], c[1], c[2])] = g;
                }
            }

            int[] gc = { grid.FaceCorner(f, 0), grid.FaceCorner(f, 1), grid.FaceCorner(f, 2) };
            int[] sorted = gc.OrderBy(x => x).ToArray();
            if (!byCorners.TryGetValue((sorted[0], sorted[1], sorted[2]), out int src))
            {
                continue;
            }

            for (int j = 0; j < 3; j++)
            {
                for (int k = 0; k < 3; k++)
                {
                    if (fieldF[src][k] == gc[j] && fieldF[src][(k + 1) % 3] == gc[(j + 1) % 3])
                    {
                        result[(f * 3) + j] = fieldSharp[(src * 3) + k];
                    }
                }
            }
        }

        return result;
    }

    /// <summary>Field crease flags re-indexed onto the solver's faces (identity when the corner order matches).</summary>
    private static bool[] AlignSharpToSolver(QuadriFlowSolver solver, int[][] fieldF, bool[] fieldSharp)
    {
        bool identical = solver.FaceCount == fieldF.Length;
        for (int f = 0; identical && f < fieldF.Length; f++)
        {
            identical = solver.FaceCorner(f, 0) == fieldF[f][0] && solver.FaceCorner(f, 1) == fieldF[f][1]
                && solver.FaceCorner(f, 2) == fieldF[f][2];
        }

        if (identical)
        {
            return fieldSharp;
        }

        var byDedge = new Dictionary<long, bool>(PackedEdgeComparer.Instance);
        for (int d = 0; d < fieldSharp.Length; d++)
        {
            int[] ff = fieldF[d / 3];
            byDedge[((long)ff[d % 3] << 32) | (uint)ff[(d + 1) % 3]] = fieldSharp[d];
        }

        var result = new bool[solver.FaceCount * 3];
        for (int f = 0; f < solver.FaceCount; f++)
        {
            for (int j = 0; j < 3; j++)
            {
                long key = ((long)solver.FaceCorner(f, j) << 32) | (uint)solver.FaceCorner(f, (j + 1) % 3);
                result[(f * 3) + j] = byDedge.TryGetValue(key, out bool sh) && sh;
            }
        }

        return result;
    }

    /// <summary>
    /// A test for "this boundary loop of the output is a genuine opening of the input": at least 60% of its vertices lie
    /// within one quad edge of the field mesh's own boundary. The hole fillers skip such loops, so small real openings
    /// in open scans stay open instead of being sealed like extraction artifacts. Null for a closed input.
    /// </summary>
    private static Func<IReadOnlyList<Vector3>, bool>? OpeningTest(FaithfulField field)
    {
        double cell = field.Scale;
        var grid = new Dictionary<(int, int, int), List<Vector3>>();
        (int, int, int) Key(Vector3 p) =>
            ((int)System.Math.Floor(p.X / cell), (int)System.Math.Floor(p.Y / cell), (int)System.Math.Floor(p.Z / cell));
        for (int d = 0; d < field.E2E.Length; d++)
        {
            if (field.E2E[d] != -1)
            {
                continue;
            }

            Vector3 p = field.V[field.F[d / 3][d % 3]];
            if (!grid.TryGetValue(Key(p), out List<Vector3>? list))
            {
                list = new List<Vector3>();
                grid[Key(p)] = list;
            }

            list.Add(p);
        }

        if (grid.Count == 0)
        {
            return null;
        }

        bool NearBoundary(Vector3 q)
        {
            (int cx, int cy, int cz) = Key(q);
            for (int x = cx - 1; x <= cx + 1; x++)
            {
                for (int y = cy - 1; y <= cy + 1; y++)
                {
                    for (int z = cz - 1; z <= cz + 1; z++)
                    {
                        if (grid.TryGetValue((x, y, z), out List<Vector3>? list)
                            && list.Any(b => Vector3.DistanceSquared(b, q) <= cell * cell))
                        {
                            return true;
                        }
                    }
                }
            }

            return false;
        }

        return loop => loop.Count(NearBoundary) >= 0.6 * loop.Count;
    }

    /// <summary>
    /// Automatic normal smoothing: only for dense inputs, whose triangles are much smaller than a quad (more than 6
    /// mean edges per lattice step: dense generated or scanned meshes, where sub-quad surface noise otherwise seeds
    /// thousands of spurious singularities). Smoothed over 0.75 lattice steps (best on a 4M-triangle character: singularities
    /// 5308 -> ~1000, shape p95 0.36 -> 0.25%). Coarser inputs (the classic test meshes) are left exactly as before.
    /// </summary>
    private static double AutoNormalSmoothing(FaithfulPrepass pre)
    {
        double sum = 0.0;
        long count = 0;
        foreach (int[] t in pre.F)
        {
            for (int k = 0; k < 3; k++)
            {
                sum += (pre.V[t[k]] - pre.V[t[(k + 1) % 3]]).Length;
                count++;
            }
        }

        double meanEdge = count > 0 ? sum / count : pre.Scale;
        bool dense = pre.Scale > 6.0 * meanEdge; // test scans: 2.9-4.4; dense characters: 7-9
        Stage($"autoSmooth:{(dense ? "on" : "off")} stepPerEdge={pre.Scale / System.Math.Max(meanEdge, 1e-12):F1}");
        return dense ? 0.75 : 0.0;
    }

    /// <summary>
    /// Diffuses vertex normals over roughly <paramref name="radius"/> of surface (Jacobi averaging over the one-ring,
    /// iterations ~ (radius / mean edge)²), so the orientation field follows the shape at the lattice scale instead of
    /// sub-quad surface noise (dense generated meshes otherwise seed thousands of spurious singularities).
    /// </summary>
    internal static Vector3[] SmoothNormalsAtScale(Vector3[] v, int[][] f, Vector3[] normal, double radius)
    {
        int n = v.Length;
        var nbr = new List<int>[n];
        for (int i = 0; i < n; i++)
        {
            nbr[i] = new List<int>(6);
        }

        double edgeSum = 0.0;
        long edgeCount = 0;
        foreach (int[] t in f)
        {
            for (int k = 0; k < 3; k++)
            {
                int a = t[k], b = t[(k + 1) % 3];
                nbr[a].Add(b);
                edgeSum += (v[a] - v[b]).Length;
                edgeCount++;
            }
        }

        double meanEdge = edgeCount > 0 ? edgeSum / edgeCount : radius;
        int iterations = (int)System.Math.Clamp(System.Math.Round(System.Math.Pow(radius / System.Math.Max(meanEdge, 1e-12), 2)), 0, 400);
        Stage($"smoothNormals:iters={iterations}");
        var cur = (Vector3[])normal.Clone();
        var next = new Vector3[n];
        for (int it = 0; it < iterations; it++)
        {
            Parallel.For(0, n, i =>
            {
                Vector3 sum = cur[i];
                foreach (int j in nbr[i])
                {
                    sum += cur[j];
                }

                next[i] = sum.TryNormalize(out Vector3 u) ? u : cur[i];
            });
            (cur, next) = (next, cur);
        }

        return cur;
    }

    private static long UndirectedKey(int a, int b) =>
        ((long)System.Math.Min(a, b) << 32) | (uint)System.Math.Max(a, b);

    private static void AlignLatticeFaithful(IntegerGridMesh grid)
    {
        // A well-resolved field needs only a tiny fraction of FaceCount splits to drive offsets to a unit
        // step (≈1% in practice). A non-convergent field — e.g. the SSP flow can't fully resolve the
        // re-indexed faithful field, leaving foldover patches — would otherwise split without bound. Cap
        // both subdivide calls at a fraction of the ORIGINAL field size (computed once, so the bound can't
        // compound across calls as the mesh grows): generous headroom over any legitimate need, but it keeps
        // a pathological field to an input-comparable mesh instead of one so large the downstream hole-fill /
        // cleanup stages exhaust memory (the xyzrgb_dragon OOM was in QuadHoleFiller on a 4.2M-face blowup).
        int subdivideCap = (grid.FaceCount / 2) + 4096;
        if (StageOn)
        {
            Stage($"  subdiv1:start V={grid.VertexCount} F={grid.FaceCount} maxDiff={grid.MaxEdgeDiff()} cap={subdivideCap}");
        }

        grid.SubdivideEdgeDiff(1, subdivideCap);
        if (grid.LastHitGuard)
        {
            Stage($"  subdiv1:BLOWUP splits={grid.LastSplitCount} peak={grid.LastPeakDiff}");
            throw new LatticeBlowupException($"integer lattice did not converge ({grid.LastSplitCount} splits hit the cap)");
        }

        grid.ResetAllowFromSharp(); // QuadriFlow rebuilds allow_changes from sharp_edges after the first subdivide
        if (StageOn)
        {
            Stage($"  subdiv1:done V={grid.VertexCount} F={grid.FaceCount} splits={grid.LastSplitCount} hitGuard={grid.LastHitGuard} peak={grid.LastPeakDiff}");
        }

        grid.FixFlip();
        if (StageOn)
        {
            Stage($"  fixFlip:done V={grid.VertexCount} F={grid.FaceCount}");
        }

        grid.SubdivideEdgeDiff(1, subdivideCap);
        if (StageOn)
        {
            Stage($"  subdiv2:done V={grid.VertexCount} F={grid.FaceCount} splits={grid.LastSplitCount} hitGuard={grid.LastHitGuard} peak={grid.LastPeakDiff}");
        }

        grid.FixFlipSat();
        if (StageOn)
        {
            Stage($"  fixFlipSat:done V={grid.VertexCount} F={grid.FaceCount}");
        }
    }

    /// <summary>
    /// Re-indexes vertices by first-appearance-in-faces and drops unreferenced ones, replicating QuadriFlow's
    /// <c>loader.cpp</c> so the field's labeling-dependent tie-breaks match the reference (memory gotcha:
    /// our <c>ObjReader</c> keeps file v-order, which diverges on symmetric / high-genus meshes).
    /// </summary>
    private static (Vector3[] V, int[][] F) ReindexLikeQuadriflow(Vector3[] v, int[][] f)
    {
        var map = new Dictionary<int, int>(v.Length);
        var order = new List<int>(v.Length);
        var newF = new int[f.Length][];
        for (int i = 0; i < f.Length; i++)
        {
            var tri = new int[f[i].Length];
            for (int j = 0; j < f[i].Length; j++)
            {
                int old = f[i][j];
                if (!map.TryGetValue(old, out int idx))
                {
                    idx = order.Count;
                    map[old] = idx;
                    order.Add(old);
                }

                tri[j] = idx;
            }

            newF[i] = tri;
        }

        var newV = new Vector3[order.Count];
        for (int i = 0; i < order.Count; i++)
        {
            newV[i] = v[order[i]];
        }

        return (newV, newF);
    }

    private static QuadMesh ProjectToSurface(QuadMesh mesh, Bvh surface)
    {
        var positions = new Vector3[mesh.VertexCount];
        for (int v = 0; v < mesh.VertexCount; v++)
        {
            positions[v] = surface.ClosestPoint(mesh.Positions[v]);
        }

        var faces = new int[mesh.FaceCount][];
        for (int f = 0; f < mesh.FaceCount; f++)
        {
            faces[f] = mesh.Face(f).ToArray();
        }

        return new QuadMesh(positions, faces);
    }
}
