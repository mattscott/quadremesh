using Quadremesh.Core.Faithful;
using Quadremesh.Core.Mesh;
using Quadremesh.CorpusGen;
using Xunit;

namespace Quadremesh.Tests;

/// <summary>A second remesh in the same process (calibration rerun, repair pass) must see the same input.</summary>
public class RepeatabilityTests
{
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void Remeshing_twice_leaves_the_input_untouched_and_gives_the_same_mesh(bool thin)
    {
        TriangleMesh input = Primitives.Torus();
        Core.Math.Vector3[] before = input.Positions.ToArray();
        var settings = new FaithfulRemeshSettings
        {
            PreserveSharp = true, SharpMinChainQuads = 10, PreserveBoundary = true, DetailSizing = 0.75, DetailMaxRatio = 6,
            ResolveThinSheets = thin, FastIntegerSolve = true,
        };
        QuadMesh a = FaithfulPipeline.Remesh(input, 300, faithfulFlow: true, settings);
        Assert.Equal(before, input.Positions);
        QuadMesh b = FaithfulPipeline.Remesh(input, 300, faithfulFlow: true, settings);
        Assert.Equal(a.FaceCount, b.FaceCount);
        Assert.Equal(a.Positions, b.Positions);
    }
}
