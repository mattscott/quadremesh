using Quadremesh.Core;
using Quadremesh.Core.Faithful;
using Xunit;

namespace Quadremesh.Tests;

public class PresetTests
{
    [Fact]
    public void Character_preset_is_recommended_plus_the_character_settings()
    {
        QuadRemesherOptions r = QuadRemesherOptions.Recommended(1234);
        QuadRemesherOptions c = QuadRemesherOptions.Character(1234);

        // shared with Recommended
        Assert.Equal(1234, c.TargetQuadCount);
        Assert.Equal(r.Extraction, c.Extraction);
        Assert.True(c.UseFaithfulPipeline);
        Assert.True(c.FaithfulPreserveSharp);
        Assert.Equal(r.FaithfulSharpMinChainQuads, c.FaithfulSharpMinChainQuads);
        Assert.Equal(r.DetailSizing, c.DetailSizing);
        Assert.Equal(r.DetailMaxRatio, c.DetailMaxRatio);

        // character settings: flat max flow, thin sheets inflated and cut, curvature alignment, no boundary constraint
        Assert.True(c.FastIntegerSolve);
        Assert.False(c.HierarchicalFlow);
        Assert.False(c.MinCostAtTop);
        Assert.True(c.ResolveThinSheets);
        Assert.True(c.CutThinSheets);
        Assert.Equal(0.7, c.CurvatureAlignment);
        Assert.False(c.FaithfulPreserveBoundary);
        Assert.Equal(FaithfulSheetCut.DefaultMinSheetQuads, c.SheetCutMinQuads);
    }

    [Fact]
    public void Recommended_defaults_are_unchanged()
    {
        QuadRemesherOptions r = QuadRemesherOptions.Recommended();
        Assert.False(r.CutThinSheets);
        Assert.False(r.ResolveThinSheets);
        Assert.Equal(0.0, r.CurvatureAlignment);
        Assert.True(r.FaithfulPreserveBoundary);
        Assert.False(r.FastIntegerSolve);
    }
}
