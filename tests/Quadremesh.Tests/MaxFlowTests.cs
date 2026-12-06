using Quadremesh.Core.Acceleration;
using Xunit;

namespace Quadremesh.Tests;

public class MaxFlowTests
{
    [Fact]
    public void Classic_network_has_the_known_max_flow()
    {
        // CLRS 26.1: max flow 23 from node 0 to node 5.
        var mf = new MaxFlow(6);
        mf.AddEdge(0, 1, 16, 0, -1);
        mf.AddEdge(0, 2, 13, 0, -1);
        mf.AddEdge(1, 3, 12, 0, -1);
        mf.AddEdge(2, 1, 4, 0, -1);
        mf.AddEdge(2, 4, 14, 0, -1);
        mf.AddEdge(3, 2, 9, 0, -1);
        mf.AddEdge(3, 5, 20, 0, -1);
        mf.AddEdge(4, 3, 7, 0, -1);
        mf.AddEdge(4, 5, 4, 0, -1);
        Assert.Equal(23, mf.Compute(0, 5));
    }

    [Fact]
    public void Variables_change_by_minus_the_net_flow_and_reverse_capacity_is_usable()
    {
        // source -> a -> b -> sink, where a->b is a variable whose capacity only exists in the reverse direction.
        var mf = new MaxFlow(4);
        mf.AddEdge(0, 1, 3, 0, -1);
        mf.AddEdge(2, 1, 0, 2, 7);   // forward 2->1 cap 0, reverse 1->2 cap 2: flow 1->2 is a negative net along the edge
        mf.AddEdge(2, 3, 5, 0, -1);
        Assert.Equal(2, mf.Compute(0, 3));
        var delta = new int[8];
        mf.ApplyTo(delta);
        Assert.Equal(2, delta[7]); // net flow along 2->1 is -2, so the variable grows by 2
    }

    [Fact]
    public void Boykov_Kolmogorov_and_Dinic_agree_on_random_networks_and_conserve_flow()
    {
        var rng = new Random(7);
        for (int trial = 0; trial < 200; trial++)
        {
            int n = rng.Next(4, 60), m = rng.Next(n, n * 6);
            var edges = new List<(int X, int Y, int C, int R)>();
            for (int k = 0; k < m; k++)
            {
                int x = rng.Next(n), y = rng.Next(n);
                if (x != y)
                {
                    edges.Add((x, y, rng.Next(0, 5), rng.Next(0, 3)));
                }
            }

            long Run(MaxFlowAlgorithm alg, out int[] delta)
            {
                var mf = new MaxFlow(n) { Algorithm = alg };
                for (int k = 0; k < edges.Count; k++)
                {
                    mf.AddEdge(edges[k].X, edges[k].Y, edges[k].C, edges[k].R, k);
                }

                long f = mf.Compute(0, n - 1);
                delta = new int[edges.Count];
                mf.ApplyTo(delta);
                return f;
            }

            long bk = Run(MaxFlowAlgorithm.BoykovKolmogorov, out int[] dBk);
            long dn = Run(MaxFlowAlgorithm.Dinic, out _);
            Assert.Equal(dn, bk);

            // conservation: net flow out of each inner node is zero; out of the source equals the flow value
            var net = new long[n];
            for (int k = 0; k < edges.Count; k++)
            {
                int f = -dBk[k]; // net flow x -> y
                Assert.InRange(f, -edges[k].R, edges[k].C);
                net[edges[k].X] += f;
                net[edges[k].Y] -= f;
            }

            for (int v = 1; v < n - 1; v++)
            {
                Assert.Equal(0, net[v]);
            }

            Assert.Equal(bk, net[0]);
        }
    }
}
