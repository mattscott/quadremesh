using Quadremesh.Core.Acceleration;
using Quadremesh.Core.Extraction;
using Quadremesh.Core.Faithful;
using Quadremesh.Core.Fields;
using Quadremesh.Core.Hierarchy;
using Quadremesh.Core.Math;
using Quadremesh.Core.Mesh;
using Quadremesh.Core.Remeshing;

namespace Quadremesh.Core;

/// <summary>Which extraction back-end to use.</summary>
public enum ExtractionMode
{
    /// <summary>Greedy lattice extraction (P5): quad-dominant, faster, some non-quads.</summary>
    QuadDominant,

    /// <summary>QuadriFlow integer-consistency solve (P6): far fewer non-quads/singularities.</summary>
    PureQuad,
}

/// <summary>Options controlling a quad-remesh run. Grows over later phases (features, guides, symmetry).</summary>
public sealed class QuadRemesherOptions
{
    /// <summary>
    /// The best validated settings (also the CLI's default): pure quads from the faithful QuadriFlow pipeline, with
    /// creases kept on quad edges (chains of 10+ quad lengths, so scan noise is ignored), open boundaries
    /// preserved, and detail-driven sizing (strength 0.75, up to 6x size range).
    /// </summary>
    public static QuadRemesherOptions Recommended(int targetQuadCount = 5000) => new()
    {
        TargetQuadCount = targetQuadCount,
        Extraction = ExtractionMode.PureQuad,
        UseFaithfulPipeline = true,
        FaithfulPreserveSharp = true,
        FaithfulSharpMinChainQuads = 10,
        FaithfulPreserveBoundary = true,
        DetailSizing = 0.75,
        DetailMaxRatio = 6.0,
    };

    /// <summary>
    /// Opt-in preset for characters and other organic models with cloth: <see cref="Recommended"/> plus a flat max-flow
    /// integer solve, thin-sheet inflation, sheet cutting (flaps and capes remeshed front and back, then zipped), and
    /// curvature alignment 0.7, with open-boundary constraints off (they fight the cut rims). On characters it keeps
    /// cloth and tracks the surface more closely; on general scans and CAD parts it adds irregular vertices, so it is
    /// not the default.
    /// </summary>
    public static QuadRemesherOptions Character(int targetQuadCount = 5000)
    {
        QuadRemesherOptions o = Recommended(targetQuadCount);
        o.FastIntegerSolve = true;
        o.HierarchicalFlow = false;
        o.MinCostAtTop = false;
        o.ResolveThinSheets = true;
        o.CutThinSheets = true;
        o.CurvatureAlignment = 0.7;
        o.FaithfulPreserveBoundary = false;
        return o;
    }

    /// <summary>
    /// Extraction back-end. Defaults to <see cref="ExtractionMode.QuadDominant"/>;
    /// <see cref="ExtractionMode.PureQuad"/> runs the QuadriFlow integer-grid-map (solve → subdivide →
    /// FixFlip → subdivide → manifold extraction) and now produces watertight, all-quad output with
    /// correct genus on closed inputs (sphere/torus). It stays opt-in until feature/boundary handling
    /// (P7) extends it to creased and open surfaces.
    /// </summary>
    public ExtractionMode Extraction { get; set; } = ExtractionMode.QuadDominant;

    /// <summary>Target quad edge length ℓ. Takes precedence over <see cref="TargetQuadCount"/>.</summary>
    public double? TargetEdgeLength { get; set; }

    /// <summary>Target quad count; ℓ is derived as sqrt(surfaceArea / count). Ignored if an edge length is set.</summary>
    public int? TargetQuadCount { get; set; }

    /// <summary>Isotropic pre-pass iterations (P2).</summary>
    public int RemeshIterations { get; set; } = 8;

    /// <summary>Gauss–Seidel sweeps per hierarchy level for each field solve (P3/P4).</summary>
    public int FieldSweeps { get; set; } = 20;

    /// <summary>
    /// When true (default), detects sharp creases (dihedral) and open boundaries and pins the
    /// orientation field to them, so the output's quad edge loops follow the model's hard edges (P7).
    /// </summary>
    public bool PreserveSharpFeatures { get; set; } = true;

    /// <summary>
    /// Tangential relaxation passes run on the PureQuad output after extraction (see
    /// <see cref="Extraction.QuadMeshRelaxer"/>): smooths quad shape while keeping every vertex on the input
    /// surface, with boundaries and creases pinned. 0 disables it.
    /// </summary>
    public int RelaxIterations { get; set; } = 10;

    /// <summary>
    /// When true and <see cref="Extraction"/> is <see cref="ExtractionMode.PureQuad"/>, runs the faithful
    /// QuadriFlow pipeline (<see cref="Faithful.FaithfulPipeline"/>: validated prepass, field, NetworkSimplex
    /// flow and extraction) instead of the shipped field stack, then calibrates the budget toward the target
    /// quad count and relaxes the result. The Stage-0 <see cref="Kernel"/> does not apply: the faithful
    /// pipeline has its own prepass.
    /// </summary>
    public bool UseFaithfulPipeline { get; set; }

    /// <summary>
    /// With <see cref="UseFaithfulPipeline"/>: QuadriFlow's <c>-sharp</c> mode (creases above 60 degrees are locked
    /// onto quad edges and kept sharp by the post-solve position passes). Off by default.
    /// </summary>
    public bool FaithfulPreserveSharp { get; set; }

    /// <summary>
    /// With <see cref="FaithfulPreserveSharp"/>: crease chains shorter than this many target quad edges are ignored
    /// (scan noise rather than hard edges). 0 reproduces QuadriFlow's unfiltered -sharp.
    /// </summary>
    public double FaithfulSharpMinChainQuads { get; set; }

    /// <summary>
    /// With <see cref="UseFaithfulPipeline"/>: QuadriFlow's <c>-boundary</c> mode (fields constrained along open
    /// boundaries, boundary edges locked as creases). Off by default.
    /// </summary>
    public bool FaithfulPreserveBoundary { get; set; }

    /// <summary>
    /// With <see cref="UseFaithfulPipeline"/>: detail-driven quad sizing, 0 (uniform) to 1 (fully
    /// curvature-adaptive) — smaller quads on detail, larger on flat areas (see <see cref="Faithful.FaithfulDetailSizing"/>).
    /// </summary>
    public double DetailSizing { get; set; }

    /// <summary>With <see cref="DetailSizing"/>: largest allowed ratio between the biggest and smallest quad edge.</summary>
    public double DetailMaxRatio { get; set; } = 4.0;

    /// <summary>
    /// With <see cref="UseFaithfulPipeline"/>: keep sheets thinner than a quad (cloth flaps, capes) by remeshing an
    /// inflated copy and mapping the result back onto the true surface (see <see cref="Faithful.FaithfulThinSheets"/>).
    /// </summary>
    public bool ResolveThinSheets { get; set; }

    /// <summary>
    /// With <see cref="UseFaithfulPipeline"/>: cut sheets thinner than a quad along their rims so their front and back
    /// are remeshed as separate surfaces, then zip the rims back (see <see cref="Faithful.FaithfulSheetCut"/>).
    /// </summary>
    public bool CutThinSheets { get; set; }

    /// <summary>With <see cref="CutThinSheets"/>: smallest sheet, in quad areas, that is cut (default 60). Smaller sheets
    /// (hair strands, ornaments) are left to <see cref="ResolveThinSheets"/>.</summary>
    public double SheetCutMinQuads { get; set; } = Faithful.FaithfulSheetCut.DefaultMinSheetQuads;

    /// <summary>
    /// With <see cref="UseFaithfulPipeline"/>: strength of the soft alignment of quad edges to principal curvature
    /// directions (eye rims, nose ridge, limb rings), 0 = off. 0.7 is the value used for characters.
    /// </summary>
    public double CurvatureAlignment { get; set; }

    /// <summary>
    /// With <see cref="UseFaithfulPipeline"/>: solve the integer layout with a plain max flow (QuadriFlow's default)
    /// instead of the min-cost flow. Much faster on dense meshes; the min-cost flow changes slightly fewer offsets.
    /// </summary>
    public bool FastIntegerSolve { get; set; }

    /// <summary>With <see cref="FastIntegerSolve"/>: multi-level (coarse graph first) instead of one flat max-flow graph.</summary>
    public bool HierarchicalFlow { get; set; } = true;

    /// <summary>With <see cref="HierarchicalFlow"/>: exact min-cost flow on the coarsest graph.</summary>
    public bool MinCostAtTop { get; set; } = true;

    /// <summary>With <see cref="UseFaithfulPipeline"/>: regional repair passes (refine the lattice where the first pass missed surface).</summary>
    public int RepairPasses { get; set; }

    /// <summary>
    /// Faithful-port toggle (plan 07, Phase 0 scaffold). When true, the PureQuad extractor takes its
    /// coarse triangle connectivity from the faithful edge-graph collapse
    /// (QuadriFlow's <c>DownsampleEdgeGraph(...).back()</c>) instead of the ad-hoc vertex union. Default
    /// false keeps the shipped behaviour; this is the first seam of the parallel faithful pipeline that
    /// later phases (faithful field / hierarchical flow) hang further toggles off of.
    /// </summary>
    public bool FaithfulExtraction { get; set; }
}

/// <summary>
/// Top-level orchestrator: triangle mesh in, quad-dominant mesh out. Wires the pipeline P2→P5
/// (isotropic pre-pass → orientation field → position field → lattice extraction). Pure-quad output
/// (P6), feature/guide/symmetry controls (P7), and the streaming/progress API arrive in later phases.
/// </summary>
public static class QuadRemesher
{
    /// <summary>Remeshes <paramref name="input"/> into a quad-dominant mesh.</summary>
    public static QuadMesh Remesh(TriangleMesh input, QuadRemesherOptions options)
    {
        ArgumentNullException.ThrowIfNull(input);
        ArgumentNullException.ThrowIfNull(options);

        double ell = ResolveEdgeLength(input, options);

        if (options.Extraction == ExtractionMode.PureQuad && options.UseFaithfulPipeline)
        {
            return RemeshFaithful(input, options, ell);
        }

        // PureQuad runs the fields on a mesh finer than the quad lattice ℓ, so each lattice cell holds
        // several vertices that collapse into one output vertex (QuadriFlow works this way).
        double fieldEll = options.Extraction == ExtractionMode.PureQuad ? ell * 0.5 : ell;

        // Feature-preserving remesh stays opt-in: razor-sharp creases combined with the sharp-edge
        // integer locks below currently leave a small hole in the box (a lock/closure interaction the
        // reference handles but our extractor does not yet). With the standard remesh the locks still
        // pull quad edges toward the creases while keeping the output watertight.
        TriangleMesh iso = IsotropicRemesher.Run(
            input, new IsotropicRemeshOptions
            {
                TargetEdgeLength = fieldEll,
                Iterations = options.RemeshIterations,
            });

        HalfEdgeMesh mesh = HalfEdgeMesh.FromTriangleMesh(iso);
        MultiresHierarchy hierarchy = MultiresHierarchy.Build(mesh);

        // Detect sharp creases / open boundaries once: they pin the orientation field (so quad loops
        // follow them) and, in PureQuad, lock the integer solve onto them (so quad edges land on them).
        FeatureResult? features = options.PreserveSharpFeatures && HasSharpFeatures(mesh, out FeatureResult fr) ? fr : null;
        OrientationConstraints? creaseConstraints = features is not null ? BuildCreaseConstraints(mesh, features) : null;

        OrientationSolveResult orientation = OrientationFieldSolver.Solve(
            hierarchy, new OrientationSolveOptions { SweepsPerLevel = options.FieldSweeps }, creaseConstraints);
        PositionSolveResult position = PositionFieldSolver.Solve(
            hierarchy, orientation.OrientationByLevel, new UniformSizingField(ell),
            new PositionSolveOptions { SweepsPerLevel = options.FieldSweeps });

        var scale = new double[mesh.VertexCount];
        Array.Fill(scale, ell);

        Bvh surface = Bvh.Build(input);

        if (options.Extraction == ExtractionMode.PureQuad)
        {
            // QuadriFlow integer-grid-map solve + extraction.
            var solver = new QuadriFlowSolver(mesh, orientation.Orientation, hierarchy.Finest.Normal, position.Position, scale);

            // Lock the integer solve onto the creases so a quad edge runs along each one.
            if (features is not null)
            {
                solver.ApplySharpConstraints(features.SharpEdge);
            }

            solver.Solve();

            IntegerGridMesh grid = IntegerGridMesh.FromSolver(solver);
            AlignLatticeForExtraction(grid);

            // Extract → fill the small boundary loops left by residual foldovers (FixHoles) → fix
            // valence, mirroring QuadriFlow's ComputeIndexMap order (AdvancedExtractQuad runs FixHoles
            // internally, then FixValence). FixHoles fills any boundary loop short enough to be a
            // foldover artifact, so it must only run when the input is closed — on an open surface a
            // genuine small boundary would be wrongly sealed.
            QuadMesh raw = new QuadriFlowExtractor(grid, options.FaithfulExtraction).Extract();
            if (IsClosed(mesh))
            {
                raw = QuadHoleFiller.Fill(raw);
            }

            QuadMesh quads = ProjectToSurface(QuadMeshCleanup.FixValence(raw), surface);
            return options.RelaxIterations > 0 ? QuadMeshRelaxer.Relax(quads, surface, options.RelaxIterations) : quads;
        }

        return QuadExtractor.Extract(new ExtractionInput
        {
            Mesh = mesh,
            Orientation = orientation.Orientation,
            Normal = hierarchy.Finest.Normal,
            Anchor = position.Position,
            Scale = scale,
            Surface = surface,
        });
    }

    /// <summary>
    /// Aligns the triangulation with the integer lattice before extraction. QuadriFlow's order is
    /// subdivide → FixFlip → subdivide; we run a FixFlip FIRST as well. Our position field can carry
    /// parametrization foldovers (negative-area lattice cells, offsets of several cells across one edge)
    /// clustered at orientation singularities — far worse than QuadriFlow's cleaner field. Removing
    /// those foldovers up front (FixFlip shrinks the offending edge rings) stops the subsequent
    /// subdivide from choking on a stretched cell near a cone point, which is what was leaving holes
    /// and inflating the irregular-vertex count on the torus.
    /// </summary>
    internal static void AlignLatticeForExtraction(IntegerGridMesh grid)
    {
        grid.FixFlip();
        grid.SubdivideEdgeDiff(1);
        grid.FixFlip();
        grid.SubdivideEdgeDiff(1);
    }

    /// <summary>
    /// Diagnostic entry point for the foldover/hole investigation. Runs the full PureQuad pipeline up to
    /// the solved <see cref="QuadriFlowSolver"/> (identical to <see cref="Remesh"/>), returning the
    /// solver and surface so a harness can experiment with lattice-alignment orderings and instrument
    /// each stage. Not part of the public API.
    /// </summary>
    internal static (QuadriFlowSolver Solver, Bvh Surface, bool HasFeatures) BuildSolvedPureQuad(
        TriangleMesh input, QuadRemesherOptions options)
    {
        ArgumentNullException.ThrowIfNull(input);
        ArgumentNullException.ThrowIfNull(options);

        double ell = ResolveEdgeLength(input, options);
        double fieldEll = ell * 0.5;

        TriangleMesh iso = IsotropicRemesher.Run(
            input, new IsotropicRemeshOptions
            {
                TargetEdgeLength = fieldEll,
                Iterations = options.RemeshIterations,
            });

        HalfEdgeMesh mesh = HalfEdgeMesh.FromTriangleMesh(iso);
        MultiresHierarchy hierarchy = MultiresHierarchy.Build(mesh);

        FeatureResult? features = options.PreserveSharpFeatures && HasSharpFeatures(mesh, out FeatureResult fr) ? fr : null;
        OrientationConstraints? creaseConstraints = features is not null ? BuildCreaseConstraints(mesh, features) : null;

        OrientationSolveResult orientation = OrientationFieldSolver.Solve(
            hierarchy, new OrientationSolveOptions { SweepsPerLevel = options.FieldSweeps }, creaseConstraints);
        PositionSolveResult position = PositionFieldSolver.Solve(
            hierarchy, orientation.OrientationByLevel, new UniformSizingField(ell),
            new PositionSolveOptions { SweepsPerLevel = options.FieldSweeps });

        var scale = new double[mesh.VertexCount];
        Array.Fill(scale, ell);

        Bvh surface = Bvh.Build(input);
        var solver = new QuadriFlowSolver(mesh, orientation.Orientation, hierarchy.Finest.Normal, position.Position, scale);
        if (features is not null)
        {
            solver.ApplySharpConstraints(features.SharpEdge);
        }

        solver.Solve();
        return (solver, surface, features is not null);
    }

    /// <summary>True when the mesh has no boundary (every half-edge has a twin) — i.e. a closed surface.</summary>
    /// <summary>
    /// Faithful pipeline with budget calibration. QuadriFlow's budget (<c>-f</c>) is a field face count, and
    /// the extraction undershoots it by a mesh-dependent factor (0.69-0.99 on the external corpus). Run once at
    /// the target; if the result is more than 5% short, run once more with the budget scaled by
    /// target / output, and keep that result only if it does not add boundary edges (the budget-to-topology
    /// relation is non-monotonic, so a finer budget can open a hole a coarser one did not).
    /// </summary>
    private static QuadMesh RemeshFaithful(TriangleMesh input, QuadRemesherOptions options, double ell)
    {
        double area = 0.0;
        for (int t = 0; t < input.TriangleCount; t++)
        {
            (int a, int b, int c) = input.Triangle(t);
            area += MathUtils.TriangleArea(input.Positions[a], input.Positions[b], input.Positions[c]);
        }

        int target = options.TargetQuadCount is { } q and > 0 ? q : System.Math.Max(4, (int)System.Math.Round(area / (ell * ell)));
        var settings = new FaithfulRemeshSettings
        {
            PreserveSharp = options.FaithfulPreserveSharp,
            SharpMinChainQuads = options.FaithfulSharpMinChainQuads,
            PreserveBoundary = options.FaithfulPreserveBoundary,
            DetailSizing = options.DetailSizing,
            DetailMaxRatio = options.DetailMaxRatio,
            ResolveThinSheets = options.ResolveThinSheets,
            CutThinSheets = options.CutThinSheets,
            SheetCutMinQuads = options.SheetCutMinQuads,
            CurvatureAlignment = options.CurvatureAlignment,
            FastIntegerSolve = options.FastIntegerSolve,
            HierarchicalFlow = options.HierarchicalFlow,
            MinCostAtTop = options.MinCostAtTop,
            RepairPasses = options.RepairPasses,
        };
        QuadMesh best = FaithfulPipeline.Remesh(input, target, faithfulFlow: true, settings);
        if (best.FaceCount > 0 && best.FaceCount < 0.95 * target)
        {
            int budget = (int)System.Math.Min(2.0 * target, System.Math.Round((double)target * target / best.FaceCount));
            QuadMesh? retry = null;
            try
            {
                retry = FaithfulPipeline.Remesh(input, budget, faithfulFlow: true, settings);
            }
            catch (LatticeBlowupException)
            {
                // keep the first pass
            }

            if (retry is not null && BoundaryEdgeCount(retry) <= BoundaryEdgeCount(best)
                && System.Math.Abs(retry.FaceCount - target) < System.Math.Abs(best.FaceCount - target))
            {
                best = retry;
            }
        }

        return options.RelaxIterations > 0 ? QuadMeshRelaxer.Relax(best, Bvh.Build(input), options.RelaxIterations) : best;
    }

    private static int BoundaryEdgeCount(QuadMesh mesh)
    {
        HalfEdgeMesh he = HalfEdgeMesh.FromQuadMesh(mesh);
        int count = 0;
        for (int e = 0; e < he.EdgeCount; e++)
        {
            if (he.Twin(he.EdgeHalfEdge(e)) < 0)
            {
                count++;
            }
        }

        return count;
    }

    private static bool IsClosed(HalfEdgeMesh mesh)
    {
        for (int h = 0; h < mesh.HalfEdgeCount; h++)
        {
            if (mesh.Twin(h) < 0)
            {
                return false;
            }
        }

        return true;
    }

    /// <summary>Detects features; returns false (and a throwaway result) when the mesh has no sharp edges.</summary>
    private static bool HasSharpFeatures(HalfEdgeMesh mesh, out FeatureResult features)
    {
        features = FeatureDetector.Detect(mesh);
        return features.SharpEdgeCount > 0;
    }

    /// <summary>Builds orientation constraints from the mesh's sharp creases and open boundaries.</summary>
    private static OrientationConstraints BuildCreaseConstraints(HalfEdgeMesh mesh, FeatureResult features)
    {
        var constrained = new bool[mesh.VertexCount];
        var tangent = new Vector3[mesh.VertexCount];
        for (int v = 0; v < mesh.VertexCount; v++)
        {
            // Pin clean creases (a single through-tangent); corners/junctions stay free and are fixed
            // implicitly by the creases meeting there.
            if (features.OnFeature[v] && !features.Corner[v])
            {
                constrained[v] = true;
                tangent[v] = features.CreaseTangent[v];
            }
        }

        return new OrientationConstraints { Constrained = constrained, Tangent = tangent };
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

    private static double ResolveEdgeLength(TriangleMesh input, QuadRemesherOptions options)
    {
        if (options.TargetEdgeLength is { } len and > 0)
        {
            return len;
        }

        if (options.TargetQuadCount is { } quads and > 0)
        {
            double area = 0.0;
            for (int t = 0; t < input.TriangleCount; t++)
            {
                (int a, int b, int c) = input.Triangle(t);
                area += MathUtils.TriangleArea(input.Positions[a], input.Positions[b], input.Positions[c]);
            }

            return System.Math.Sqrt(area / quads);
        }

        throw new ArgumentException("Either TargetEdgeLength or TargetQuadCount must be set.", nameof(options));
    }
}
