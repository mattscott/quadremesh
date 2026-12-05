namespace Quadremesh.Core.Faithful;

/// <summary>
/// Runs one colour phase of the hierarchical field smoothing. A phase's vertices share no edge (the phases are a graph
/// colouring, which is why QuadriFlow updates them with a parallel for): each reads only neighbours in other phases and
/// writes only itself, so the result is identical in any order. Small phases run sequentially (no scheduling overhead).
/// </summary>
internal static class PhaseLoop
{
    private const int ParallelThreshold = 4096;

    public static void Run(int[] group, Action<int> body)
    {
        if (group.Length < ParallelThreshold)
        {
            foreach (int i in group)
            {
                body(i);
            }

            return;
        }

        Parallel.For(0, group.Length, k => body(group[k]));
    }
}
