using System.Globalization;
using Quadremesh.Core;
using Quadremesh.Core.Mesh;
using Quadremesh.Core.Remeshing;
using Quadremesh.IO;

// Triangle mesh in, quad mesh out. Defaults to QuadRemesherOptions.Recommended(): pure quads from the faithful
// QuadriFlow pipeline with creases, open boundaries and detail-driven sizing; every part can be switched off.
if (args.Length < 2)
{
    Console.Error.WriteLine(
        "usage: quadremesh <in.obj|.fbx> <out.obj|.fbx> [--target <quads> | --edge <length>]\n" +
        "  defaults: pure quads, faithful pipeline, creases, open boundaries, detail sizing 0.75\n" +
        "  --preset character     characters / cloth: max-flow solve, --thin, --sheet-cut, --curv-align 0.7, --no-boundary\n" +
        "                         (applied first; later options override it)\n" +
        "  --detail <0..1>        detail-driven sizing strength (0 = uniform quads)\n" +
        "  --detail-ratio <r>     largest quad-size ratio (default 6)\n" +
        "  --no-sharp             don't keep creases on quad edges\n" +
        "  --qf-sharp-chain <n>   ignore crease chains shorter than n quads (default 10; 0 = all)\n" +
        "  --thin / --no-thin     keep sheets thinner than a quad (cloth flaps): remesh an inflated copy\n" +
        "  --sheet-cut            cut sheets thinner than a quad along their rims, remesh both faces, zip them back\n" +
        "  --sheet-min <quads>    smallest sheet that --sheet-cut cuts, in quad areas (default 60)\n" +
        "  --curv-align <0..1>    align quad edges to curvature directions (0 = off; 0.7 for characters)\n" +
        "  --fast-flow            integer solve by Boykov–Kolmogorov max flow (4x faster, robust on dense meshes) instead of min-cost\n" +
        "  --flow mincost|maxflow|hier|hier-mcf   integer-solve flow (hier-mcf = exact min-cost on the coarse graph)\n" +
        "  --repair <n>           regional repair passes: refine the lattice where surface was missed, re-run\n" +
        "  --no-boundary          don't constrain the fields along open boundaries\n" +
        "  --relax <n>            post-extraction relaxation passes (default 10)\n" +
        "  --quad-dominant        older quad-dominant extraction (shipped pipeline)\n" +
        "  --pipeline shipped     older pure-quad field stack");
    Console.Error.WriteLine($"  quadremesh {BuildInfo.Version}");
    return 1;
}

// Debug: re-run only the sheet cut + zip on a dumped pre-zip mesh (QUADREMESH_DUMPDIR/4c_prezip.obj).
// quadremesh --zip-debug <input.obj> <prezip.obj> <out.obj> <target> <step>
if (args[0] == "--zip-debug" && args.Length >= 6)
{
    TriangleMesh zin = ObjReader.ReadTriangles(args[1]);
    QuadMesh pre = ObjReader.ReadPolygons(args[2]);
    var zcut = Quadremesh.Core.Faithful.FaithfulSheetCut.Cut(zin, int.Parse(args[4], CultureInfo.InvariantCulture));
    if (zcut is null)
    {
        Console.Error.WriteLine("no sheets cut");
        return 1;
    }

    QuadMesh zipped = Quadremesh.Core.Faithful.FaithfulSheetCut.ZipAndClose(pre, zcut, zin, double.Parse(args[5], CultureInfo.InvariantCulture));
    ObjWriter.Write(args[3], zipped);
    Console.WriteLine($"sheets {zcut.Sheets} welded {Quadremesh.Core.Faithful.FaithfulSheetCut.LastWelded} capped {Quadremesh.Core.Faithful.FaithfulSheetCut.LastCapped} triPairs {Quadremesh.Core.Faithful.FaithfulSheetCut.LastTrianglePairsJoined} open {Quadremesh.Core.Faithful.FaithfulSheetCut.OpenEdges(zipped)} faces {zipped.FaceCount} refused(collapse,repeat,sameDir,nonmanifold) {Quadremesh.Core.Faithful.FaithfulSheetCut.LastGuardRejections}");
    return 0;
}

string inputPath = args[0];
string outputPath = args[1];
var options = QuadRemesherOptions.Recommended();
for (int i = 2; i < args.Length - 1; i++)
{
    if (args[i] == "--preset")
    {
        options = args[i + 1].ToLowerInvariant() switch
        {
            "character" => QuadRemesherOptions.Character(),
            "recommended" or "default" => QuadRemesherOptions.Recommended(),
            _ => throw new ArgumentException($"unknown preset '{args[i + 1]}'; use character or recommended"),
        };
    }
}

for (int i = 2; i < args.Length; i++)
{
    switch (args[i])
    {
        case "--target":
            options.TargetQuadCount = int.Parse(args[++i], CultureInfo.InvariantCulture);
            options.TargetEdgeLength = null;
            break;
        case "--edge":
            options.TargetEdgeLength = double.Parse(args[++i], NumberStyles.Float, CultureInfo.InvariantCulture);
            options.TargetQuadCount = null;
            break;
        case "--pure":
            options.Extraction = ExtractionMode.PureQuad; // the default; kept for compatibility
            break;
        case "--quad-dominant":
            options.Extraction = ExtractionMode.QuadDominant;
            options.UseFaithfulPipeline = false;
            break;
        case "--smooth-normals":
            Environment.SetEnvironmentVariable("QUADREMESH_SMOOTH_NORMALS", args[++i]);
            break;
        case "--no-sharp-validate":
            Environment.SetEnvironmentVariable("QUADREMESH_NO_SHARP_VALIDATE", "1");
            break;
        case "--no-sharp":
            options.FaithfulPreserveSharp = false;
            break;
        case "--fast-flow":
            options.FastIntegerSolve = true;   // flat Boykov–Kolmogorov max flow: robust on dense inputs
            options.HierarchicalFlow = false;
            break;
        case "--repair":
            options.RepairPasses = int.Parse(args[++i], CultureInfo.InvariantCulture);
            break;
        case "--flow":
            string fm = args[++i].ToLowerInvariant();
            options.FastIntegerSolve = fm != "mincost";
            options.HierarchicalFlow = fm is "hier" or "hier-mcf";
            options.MinCostAtTop = fm == "hier-mcf";
            break;
        case "--exact-flow":
            options.FastIntegerSolve = false;
            break;
        case "--thin":
            options.ResolveThinSheets = true;
            break;
        case "--no-thin":
            options.ResolveThinSheets = false;
            break;
        case "--sheet-cut":
            options.CutThinSheets = true;
            break;
        case "--no-sheet-cut":
            options.CutThinSheets = false;
            break;
        case "--preset":
            i++; // applied before the other options
            break;
        case "--sheet-min":
            options.SheetCutMinQuads = double.Parse(args[++i], NumberStyles.Float, CultureInfo.InvariantCulture);
            break;
        case "--curv-align":
            options.CurvatureAlignment = double.Parse(args[++i], NumberStyles.Float, CultureInfo.InvariantCulture);
            break;
        case "--no-boundary":
            options.FaithfulPreserveBoundary = false;
            break;
        case "--faithful":
            options.FaithfulExtraction = true;
            break;
        case "--pipeline":
            options.UseFaithfulPipeline = args[++i].ToLowerInvariant() switch
            {
                "faithful" => true,
                "shipped" => false,
                _ => throw new ArgumentException($"unknown pipeline '{args[i]}'; use shipped or faithful"),
            };
            break;
        case "--qf-sharp-chain":
            options.FaithfulSharpMinChainQuads = double.Parse(args[++i], NumberStyles.Float, CultureInfo.InvariantCulture);
            break;
        case "--detail-ratio":
            options.DetailMaxRatio = double.Parse(args[++i], NumberStyles.Float, CultureInfo.InvariantCulture);
            break;
        case "--detail":
            options.DetailSizing = double.Parse(args[++i], NumberStyles.Float, CultureInfo.InvariantCulture);
            break;
        case "--qf-boundary":
            options.FaithfulPreserveBoundary = true;
            break;
        case "--qf-sharp":
            options.FaithfulPreserveSharp = true;
            break;
        case "--relax":
            options.RelaxIterations = int.Parse(args[++i], CultureInfo.InvariantCulture);
            break;
        default:
            Console.Error.WriteLine($"unknown option: {args[i]}");
            return 1;
    }
}

TriangleMesh input = Path.GetExtension(inputPath).Equals(".fbx", StringComparison.OrdinalIgnoreCase)
    ? FbxReader.ReadTriangles(inputPath)
    : ObjReader.ReadTriangles(inputPath);
Console.WriteLine($"loaded {input.VertexCount} verts, {input.TriangleCount} tris from {inputPath}");

QuadMesh output = QuadRemesher.Remesh(input, options);

if (Path.GetExtension(outputPath).Equals(".fbx", StringComparison.OrdinalIgnoreCase))
{
    FbxWriter.Write(outputPath, output);
}
else
{
    ObjWriter.Write(outputPath, output);
}

Console.WriteLine($"wrote {output.VertexCount} verts, {output.FaceCount} faces " +
    $"({output.QuadFraction:P0} quads) to {outputPath}");
return 0;
