namespace Quadremesh.Core.Math;

/// <summary>
/// Sparse symmetric positive (semi-)definite system A·x = b, assembled row by row and solved with
/// Jacobi-preconditioned conjugate gradient. Used by the post-solve position optimisation, where QuadriFlow
/// uses an Eigen sparse solve. Starting from the caller's current x means any null-space component (e.g. a
/// global lattice shift the equations do not pin) keeps its current value instead of drifting.
/// </summary>
internal sealed class SparseSymmetricSolver
{
    private readonly Dictionary<int, double>[] _rows;

    /// <summary>Creates an empty n×n system.</summary>
    public SparseSymmetricSolver(int n)
    {
        _rows = new Dictionary<int, double>[n];
        for (int i = 0; i < n; i++)
        {
            _rows[i] = new Dictionary<int, double>();
        }
    }

    /// <summary>Number of unknowns.</summary>
    public int Size => _rows.Length;

    /// <summary>The (mutable) entries of row <paramref name="i"/>.</summary>
    public Dictionary<int, double> Row(int i) => _rows[i];

    /// <summary>Adds <paramref name="value"/> to A[i, j].</summary>
    public void Add(int i, int j, double value)
    {
        Dictionary<int, double> row = _rows[i];
        row[j] = row.TryGetValue(j, out double v) ? v + value : value;
    }

    /// <summary>Solves in place, starting from <paramref name="x"/>. Returns the iterations used.</summary>
    public int Solve(double[] b, double[] x, double relativeTolerance = 1e-10, int maxIterations = 0)
    {
        ArgumentNullException.ThrowIfNull(b);
        ArgumentNullException.ThrowIfNull(x);
        int n = _rows.Length;
        if (maxIterations <= 0)
        {
            maxIterations = System.Math.Max(100, 4 * n);
        }

        // CSR copy for fast products.
        var start = new int[n + 1];
        for (int i = 0; i < n; i++)
        {
            start[i + 1] = start[i] + _rows[i].Count;
        }

        var col = new int[start[n]];
        var val = new double[start[n]];
        var invDiag = new double[n];
        for (int i = 0; i < n; i++)
        {
            int k = start[i];
            double diag = 0.0;
            foreach ((int j, double v) in _rows[i])
            {
                col[k] = j;
                val[k] = v;
                k++;
                if (j == i)
                {
                    diag = v;
                }
            }

            invDiag[i] = System.Math.Abs(diag) > 1e-300 ? 1.0 / diag : 1.0;
        }

        void Mul(double[] v, double[] result)
        {
            for (int i = 0; i < n; i++)
            {
                double sum = 0.0;
                for (int k = start[i]; k < start[i + 1]; k++)
                {
                    sum += val[k] * v[col[k]];
                }

                result[i] = sum;
            }
        }

        var r = new double[n];
        var z = new double[n];
        var p = new double[n];
        var ap = new double[n];
        Mul(x, ap);
        double bNorm = 0.0;
        for (int i = 0; i < n; i++)
        {
            r[i] = b[i] - ap[i];
            bNorm += b[i] * b[i];
        }

        bNorm = System.Math.Sqrt(bNorm);
        if (bNorm == 0.0)
        {
            bNorm = 1.0;
        }

        double rz = 0.0;
        for (int i = 0; i < n; i++)
        {
            z[i] = r[i] * invDiag[i];
            p[i] = z[i];
            rz += r[i] * z[i];
        }

        int iter = 0;
        for (; iter < maxIterations; iter++)
        {
            double rNorm = 0.0;
            for (int i = 0; i < n; i++)
            {
                rNorm += r[i] * r[i];
            }

            if (System.Math.Sqrt(rNorm) <= relativeTolerance * bNorm)
            {
                break;
            }

            Mul(p, ap);
            double pap = 0.0;
            for (int i = 0; i < n; i++)
            {
                pap += p[i] * ap[i];
            }

            if (!(pap > 0.0))
            {
                break; // semi-definite direction: nothing more to reduce
            }

            double alpha = rz / pap;
            double rzNew = 0.0;
            for (int i = 0; i < n; i++)
            {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
                z[i] = r[i] * invDiag[i];
                rzNew += r[i] * z[i];
            }

            double beta = rzNew / rz;
            rz = rzNew;
            for (int i = 0; i < n; i++)
            {
                p[i] = z[i] + (beta * p[i]);
            }
        }

        return iter;
    }
}
