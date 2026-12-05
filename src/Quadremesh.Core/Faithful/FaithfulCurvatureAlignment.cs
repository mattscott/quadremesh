using Quadremesh.Core.Math;

namespace Quadremesh.Core.Faithful;

/// <summary>
/// Soft orientation constraints along principal curvature directions (not part of QuadriFlow, whose orientation field
/// only follows sharp creases and is otherwise as smooth as possible). Hand-made quad loops follow soft features —
/// eye rims, the nose ridge, lips, limb circumferences — so feature edges run along quad edges instead of cutting
/// across them; that, not density, is what made its faces read clean next to ours on the character study.
/// </summary>
/// <remarks>
/// <para>Per vertex, the shape operator is fitted from the (already scale-smoothed) normals over the one-ring
/// (least squares <c>dn ≈ S·e</c> in the tangent plane), lifted to a 3×3 tensor and averaged over about half a lattice
/// step so it describes quad-scale shape, not triangle noise. Its eigenvector of largest |κ| is the alignment
/// direction (the cross field aligns to both principal directions at once). The constraint weight grows with the
/// curvature anisotropy measured in lattice steps, <c>(|κ₁| − |κ₂|)·step</c>: zero on flat or round (umbilic) regions,
/// <c>strength</c> on ridges, valleys and tubes at quad scale. The constraints are carried up the hierarchy like
/// QuadriFlow's boundary constraints (weighted compatible blend), with the mean weight.</para>
/// <para>Cut sheets are excluded (<c>exclude</c>): their rims curve within a fraction of a quad, the constraints there
/// pull hard against the cut-and-zip, and on a test character every aligned run tore the cape edges or lost part of the back
/// flap while every unaligned run kept them.</para>
/// </remarks>
public static class FaithfulCurvatureAlignment
{
    /// <summary>Anisotropy (in 1/lattice-step units) below which no alignment is applied.</summary>
    private const double AnisoLow = 0.15;

    /// <summary>Anisotropy at which the full <c>strength</c> applies.</summary>
    private const double AnisoHigh = 0.6;

    /// <summary>Builds the per-level orientation constraints (direction, weight) for the hierarchy.</summary>
    public static (Vector3[][] Cq, double[][] Cqw) Build(
        Vector3[] v, int[][] f, Vector3[] normal, Vector3[][] nLv, int[][,] toUpper, double scale, double strength, bool[]? exclude = null)
    {
        ArgumentNullException.ThrowIfNull(v);
        ArgumentNullException.ThrowIfNull(f);
        ArgumentNullException.ThrowIfNull(normal);
        ArgumentNullException.ThrowIfNull(nLv);
        ArgumentNullException.ThrowIfNull(toUpper);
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

        // 1. one-ring shape operator, lifted to a symmetric 3x3 tensor (xx, yy, zz, xy, xz, yz)
        var tensor = new double[n][];
        Parallel.For(0, n, i =>
        {
            var tns = new double[6];
            tensor[i] = tns;
            Vector3 ni = normal[i];
            Vector3 t1 = System.Math.Abs(ni.X) < 0.9 ? Vector3.Cross(ni, Vector3.UnitX) : Vector3.Cross(ni, Vector3.UnitY);
            if (!t1.TryNormalize(out t1))
            {
                return;
            }

            Vector3 t2 = Vector3.Cross(ni, t1);
            double ee00 = 0, ee01 = 0, ee11 = 0, de00 = 0, de01 = 0, de10 = 0, de11 = 0;
            foreach (int j in nbr[i])
            {
                Vector3 e = v[j] - v[i], dn = normal[j] - ni;
                double e0 = Vector3.Dot(e, t1), e1 = Vector3.Dot(e, t2), d0 = Vector3.Dot(dn, t1), d1 = Vector3.Dot(dn, t2);
                ee00 += e0 * e0;
                ee01 += e0 * e1;
                ee11 += e1 * e1;
                de00 += d0 * e0;
                de01 += d0 * e1;
                de10 += d1 * e0;
                de11 += d1 * e1;
            }

            double det = (ee00 * ee11) - (ee01 * ee01);
            if (System.Math.Abs(det) < 1e-30)
            {
                return;
            }

            // S = (Σ dn eᵀ)(Σ e eᵀ)⁻¹, symmetrized
            double i00 = ee11 / det, i01 = -ee01 / det, i11 = ee00 / det;
            double s00 = (de00 * i00) + (de01 * i01), s01 = (de00 * i01) + (de01 * i11);
            double s10 = (de10 * i00) + (de11 * i01), s11 = (de10 * i01) + (de11 * i11);
            double a = s00, b = 0.5 * (s01 + s10), c = s11;

            // T = a t1t1ᵀ + b (t1t2ᵀ + t2t1ᵀ) + c t2t2ᵀ
            tns[0] = (a * t1.X * t1.X) + (2 * b * t1.X * t2.X) + (c * t2.X * t2.X);
            tns[1] = (a * t1.Y * t1.Y) + (2 * b * t1.Y * t2.Y) + (c * t2.Y * t2.Y);
            tns[2] = (a * t1.Z * t1.Z) + (2 * b * t1.Z * t2.Z) + (c * t2.Z * t2.Z);
            tns[3] = (a * t1.X * t1.Y) + (b * ((t1.X * t2.Y) + (t2.X * t1.Y))) + (c * t2.X * t2.Y);
            tns[4] = (a * t1.X * t1.Z) + (b * ((t1.X * t2.Z) + (t2.X * t1.Z))) + (c * t2.X * t2.Z);
            tns[5] = (a * t1.Y * t1.Z) + (b * ((t1.Y * t2.Z) + (t2.Y * t1.Z))) + (c * t2.Y * t2.Z);
        });

        // 2. average over ~half a lattice step (Jacobi; diffusion radius ~ sqrt(passes) one-ring hops)
        double hops = 0.5 * scale / System.Math.Max(meanEdge, 1e-12);
        int passes = (int)System.Math.Clamp(System.Math.Round(hops * hops), 1, 80);
        var next = new double[n][];
        for (int i = 0; i < n; i++)
        {
            next[i] = new double[6];
        }

        for (int pass = 0; pass < passes; pass++)
        {
            double[][] cur = tensor, dst = next;
            Parallel.For(0, n, i =>
            {
                double[] o = dst[i];
                double[] s = cur[i];
                for (int k = 0; k < 6; k++)
                {
                    o[k] = s[k];
                }

                foreach (int j in nbr[i])
                {
                    double[] t = cur[j];
                    for (int k = 0; k < 6; k++)
                    {
                        o[k] += t[k];
                    }
                }

                double inv = 1.0 / (nbr[i].Count + 1);
                for (int k = 0; k < 6; k++)
                {
                    o[k] *= inv;
                }
            });
            (tensor, next) = (next, tensor);
        }

        // 3. principal direction + weight at the finest level
        int levels = nLv.Length;
        var cq = new Vector3[levels][];
        var cqw = new double[levels][];
        for (int l = 0; l < levels; l++)
        {
            cq[l] = new Vector3[nLv[l].Length];
            cqw[l] = new double[nLv[l].Length];
        }

        int constrained = 0;
        Parallel.For(0, n, i =>
        {
            (Vector3 dir, double k1, double k2) = TangentEigen(tensor[i], normal[i]);
            double aniso = (System.Math.Abs(k1) - System.Math.Abs(k2)) * scale;
            double w = strength * System.Math.Clamp((aniso - AnisoLow) / (AnisoHigh - AnisoLow), 0.0, 1.0);
            if (w > 0 && dir != Vector3.Zero && (exclude is null || !exclude[i]))
            {
                cq[0][i] = dir;
                cqw[0][i] = w;
                Interlocked.Increment(ref constrained);
            }
        });
        LastConstrainedShare = n > 0 ? (double)constrained / n : 0.0;

        // 4. up the hierarchy: weighted compatible blend, mean weight
        for (int l = 0; l + 1 < levels; l++)
        {
            int[,] tu = toUpper[l];
            for (int i = 0; i < nLv[l + 1].Length; i++)
            {
                int u0 = tu[0, i], u1 = tu[1, i];
                double w0 = cqw[l][u0], w1 = u1 >= 0 ? cqw[l][u1] : 0.0;
                Vector3 c;
                if (w0 > 0 && w1 > 0)
                {
                    (Vector3 a, Vector3 b) = FaithfulOrientation.CompatOrient(cq[l][u0], nLv[l][u0], cq[l][u1], nLv[l][u1]);
                    c = (a * w0) + (b * w1);
                }
                else
                {
                    c = w0 > 0 ? cq[l][u0] : w1 > 0 ? cq[l][u1] : Vector3.Zero;
                }

                Vector3 nn = nLv[l + 1][i];
                c -= Vector3.Dot(nn, c) * nn;
                if (c.TryNormalize(out Vector3 cu))
                {
                    cq[l + 1][i] = cu;
                    cqw[l + 1][i] = u1 >= 0 ? 0.5 * (w0 + w1) : w0;
                }
            }
        }

        return (cq, cqw);
    }

    /// <summary>Share of finest-level vertices that got a constraint in the last <see cref="Build"/> (diagnostics).</summary>
    public static double LastConstrainedShare { get; private set; }

    /// <summary>Eigen-decomposition of the tensor restricted to the tangent plane of <paramref name="n"/>: the direction
    /// of the eigenvalue of largest magnitude, and both eigenvalues (k1 = that one).</summary>
    private static (Vector3 Dir, double K1, double K2) TangentEigen(double[] t, Vector3 n)
    {
        Vector3 t1 = System.Math.Abs(n.X) < 0.9 ? Vector3.Cross(n, Vector3.UnitX) : Vector3.Cross(n, Vector3.UnitY);
        if (!t1.TryNormalize(out t1))
        {
            return (Vector3.Zero, 0, 0);
        }

        Vector3 t2 = Vector3.Cross(n, t1);
        Vector3 M(Vector3 x) => new(
            (t[0] * x.X) + (t[3] * x.Y) + (t[4] * x.Z),
            (t[3] * x.X) + (t[1] * x.Y) + (t[5] * x.Z),
            (t[4] * x.X) + (t[5] * x.Y) + (t[2] * x.Z));
        double a = Vector3.Dot(t1, M(t1)), b = Vector3.Dot(t1, M(t2)), c = Vector3.Dot(t2, M(t2));
        double mean = 0.5 * (a + c), diff = System.Math.Sqrt((0.25 * (a - c) * (a - c)) + (b * b));
        double l1 = mean + diff, l2 = mean - diff;
        double theta = 0.5 * System.Math.Atan2(2 * b, a - c); // direction of l1
        Vector3 d1 = (System.Math.Cos(theta) * t1) + (System.Math.Sin(theta) * t2);
        Vector3 d2 = Vector3.Cross(n, d1);
        return System.Math.Abs(l1) >= System.Math.Abs(l2) ? (d1, l1, l2) : (d2, l2, l1);
    }
}
