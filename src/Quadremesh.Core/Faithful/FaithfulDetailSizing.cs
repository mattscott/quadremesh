using Quadremesh.Core.Math;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// Detail-driven quad sizing for the faithful pipeline (not part of QuadriFlow, whose -adaptive mode only absorbs
/// cross-field divergence and leaves density almost uniform). Produces a per-vertex multiplier of the lattice
/// scale: below 1 on detailed (curved) regions, above 1 on flat ones, the way hand-made topology spends quads on detail.
/// </summary>
/// <remarks>
/// Curvature at a vertex is its normal change per unit length across its one-ring. A floor at a low percentile
/// keeps flat regions from asking for unbounded quads. The size is <c>(κ + κ₀)^(−strength/2)</c> (strength 1 is
/// the classic h ∝ κ^(−1/2) for constant approximation error); it is clamped to <c>maxRatio</c> around the
/// area-weighted geometric mean and then smoothed in log space over roughly two quad lengths, because the integer
/// solve can only change density gradually (each density change needs field singularities). Finally it is
/// rescaled so Σ area / size² is unchanged, which keeps the total quad count on target.
/// </remarks>
public static class FaithfulDetailSizing
{
    /// <summary>Computes the per-vertex scale multiplier on the field mesh.</summary>
    /// <param name="v">Field-mesh positions.</param>
    /// <param name="f">Field-mesh triangles.</param>
    /// <param name="normal">Field-mesh vertex normals.</param>
    /// <param name="area">Field-mesh vertex areas.</param>
    /// <param name="scale">Uniform lattice scale (target quad edge) in the field frame.</param>
    /// <param name="strength">0 = uniform, 1 = full curvature adaptivity.</param>
    /// <param name="maxRatio">Largest allowed ratio between the biggest and smallest quad edge.</param>
    public static double[] Compute(
        Vector3[] v, int[][] f, Vector3[] normal, double[] area, double scale, double strength, double maxRatio = 4.0)
    {
        ArgumentNullException.ThrowIfNull(v);
        ArgumentNullException.ThrowIfNull(f);
        int n = v.Length;
        var result = new double[n];
        Array.Fill(result, 1.0);
        if (strength <= 0.0 || n == 0)
        {
            return result;
        }

        // One-ring adjacency and mean edge length.
        var nbr = new List<int>[n];
        for (int i = 0; i < n; i++)
        {
            nbr[i] = new List<int>(6);
        }

        double edgeSum = 0.0;
        int edgeCount = 0;
        foreach (int[] t in f)
        {
            for (int k = 0; k < 3; k++)
            {
                int a = t[k];
                int b = t[(k + 1) % 3];
                if (!nbr[a].Contains(b))
                {
                    nbr[a].Add(b);
                    nbr[b].Add(a);
                    edgeSum += (v[a] - v[b]).Length;
                    edgeCount++;
                }
            }
        }

        double meanEdge = edgeCount > 0 ? edgeSum / edgeCount : scale;

        // Curvature: mean normal change per unit length across the one-ring.
        var kappa = new double[n];
        for (int i = 0; i < n; i++)
        {
            double sum = 0.0;
            int cnt = 0;
            foreach (int j in nbr[i])
            {
                double len = (v[j] - v[i]).Length;
                if (len > 1e-12)
                {
                    sum += (normal[j] - normal[i]).Length / len;
                    cnt++;
                }
            }

            kappa[i] = cnt > 0 ? sum / cnt : 0.0;
        }

        double[] sorted = kappa.Where(k => k > 0).OrderBy(k => k).ToArray();
        double floor = sorted.Length > 0 ? sorted[(int)(0.4 * (sorted.Length - 1))] : 1.0 / scale;
        floor = System.Math.Max(floor, 1e-6 / scale);

        // Size in log space, clamped around the area-weighted geometric mean.
        var logS = new double[n];
        double wSum = 0.0, lSum = 0.0;
        for (int i = 0; i < n; i++)
        {
            logS[i] = -0.5 * strength * System.Math.Log(kappa[i] + floor);
            lSum += area[i] * logS[i];
            wSum += area[i];
        }

        double centre = wSum > 0 ? lSum / wSum : 0.0;
        double half = 0.5 * System.Math.Log(maxRatio);
        for (int i = 0; i < n; i++)
        {
            logS[i] = System.Math.Clamp(logS[i] - centre, -half, half);
        }

        // Smooth over ~2 quad lengths (Jacobi, area-weighted one-ring average).
        int passes = (int)System.Math.Clamp(System.Math.Round(4.0 * scale / System.Math.Max(meanEdge, 1e-12)), 4, 80);
        var next = new double[n];
        for (int pass = 0; pass < passes; pass++)
        {
            for (int i = 0; i < n; i++)
            {
                double s = logS[i] * area[i];
                double w = area[i];
                foreach (int j in nbr[i])
                {
                    s += logS[j] * area[j];
                    w += area[j];
                }

                next[i] = w > 0 ? s / w : logS[i];
            }

            (logS, next) = (next, logS);
        }

        // Keep the quad budget: Σ area / size² must match the uniform field's Σ area.
        double budget = 0.0;
        for (int i = 0; i < n; i++)
        {
            result[i] = System.Math.Exp(logS[i]);
            budget += area[i] / (result[i] * result[i]);
        }

        double k2 = wSum > 0 ? System.Math.Sqrt(budget / wSum) : 1.0;
        for (int i = 0; i < n; i++)
        {
            result[i] *= k2;
        }

        return result;
    }

    /// <summary>Carries the multiplier up the hierarchy (coarse node = mean of its children).</summary>
    public static double[][] PropagateLevels(double[] fine, int levelCount, int[][,] toUpper, int[] levelSizes)
    {
        ArgumentNullException.ThrowIfNull(fine);
        ArgumentNullException.ThrowIfNull(toUpper);
        ArgumentNullException.ThrowIfNull(levelSizes);
        var levels = new double[levelCount][];
        levels[0] = fine;
        for (int l = 0; l + 1 < levelCount; l++)
        {
            int[,] tu = toUpper[l];
            levels[l + 1] = new double[levelSizes[l + 1]];
            for (int i = 0; i < levelSizes[l + 1]; i++)
            {
                int u0 = tu[0, i];
                int u1 = tu[1, i];
                levels[l + 1][i] = u1 >= 0 ? 0.5 * (levels[l][u0] + levels[l][u1]) : levels[l][u0];
            }
        }

        return levels;
    }
}
