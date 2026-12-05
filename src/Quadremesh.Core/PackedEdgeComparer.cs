namespace Quadremesh.Core;

/// <summary>
/// Equality comparer for vertex pairs packed into a <see cref="long"/> as <c>((long)a &lt;&lt; 32) | (uint)b</c>.
/// </summary>
/// <remarks>
/// The default <see cref="long.GetHashCode"/> XOR-folds the two halves, so a packed edge hashes to
/// <c>a ^ b</c>. Scanned meshes store vertices in spatial order, so neighbouring ids are close and
/// <c>a ^ b</c> collapses onto a few small values: the horse benchmark's 290,898 directed edges produce
/// only 6,640 distinct hashes (worst bucket 46,244), and every dictionary lookup degrades into a linear
/// scan. This comparer mixes all 64 bits (the splitmix64 finalizer) instead. Dictionary and set
/// enumeration order follows insertion order, not the hash, so swapping comparers never changes output.
/// </remarks>
internal sealed class PackedEdgeComparer : IEqualityComparer<long>
{
    /// <summary>The shared instance.</summary>
    public static readonly PackedEdgeComparer Instance = new();

    private PackedEdgeComparer()
    {
    }

    /// <inheritdoc/>
    public bool Equals(long x, long y) => x == y;

    /// <inheritdoc/>
    public int GetHashCode(long obj)
    {
        ulong x = (ulong)obj;
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9UL;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebUL;
        x ^= x >> 31;
        return (int)x ^ (int)(x >> 32);
    }
}
