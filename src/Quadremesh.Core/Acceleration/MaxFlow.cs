namespace Quadremesh.Core.Acceleration;

/// <summary>
/// Max-flow solver for QuadriFlow's default (non <c>-mcf</c>) integer solve, which routes the face-constraint
/// divergence with a plain max flow (the reference uses Boykov–Kolmogorov, or a unit augmenting-path search when the
/// supply is below 20) instead of a min-cost flow. Any maximum flow is a valid integer solution; the min-cost one only
/// changes the fewest edge offsets, at a cost that explodes on dense inputs (millions of constraint nodes).
/// </summary>
/// <remarks>
/// Dinic's algorithm on a CSR residual graph with an explicit stack (no recursion). Each <see cref="AddEdge"/> adds
/// a forward arc with capacity <c>c</c> and its partner with capacity <c>rc</c> (the two directions of one
/// edge-offset variable), exactly as the reference helpers do, so the net flow along an edge is
/// <c>c − residual(forward)</c> and the variable changes by minus that (<see cref="ApplyTo"/>).
/// </remarks>
/// <summary>Max-flow algorithm selection for <see cref="MaxFlow"/>.</summary>
public enum MaxFlowAlgorithm
{
    /// <summary>Boykov–Kolmogorov search trees (QuadriFlow's default helper).</summary>
    BoykovKolmogorov,

    /// <summary>Dinic blocking flows.</summary>
    Dinic,
}

public sealed class MaxFlow
{
    private readonly int _n;
    private readonly List<int> _src = new();
    private readonly List<int> _dst = new();
    private readonly List<int> _cap = new();
    private readonly List<int> _rcap = new();
    private readonly List<int> _var = new();

    private int[]? _fwdArc; // per added edge: its forward arc index in the CSR arrays
    private int[]? _res;     // residual capacities (CSR)

    /// <summary>Creates a network with <paramref name="nodeCount"/> nodes.</summary>
    public MaxFlow(int nodeCount) => _n = nodeCount;

    /// <summary>Algorithm used by <see cref="Compute"/> (default Boykov–Kolmogorov, as QuadriFlow).</summary>
    public MaxFlowAlgorithm Algorithm { get; set; } = MaxFlowAlgorithm.BoykovKolmogorov;

    /// <summary>Adds edge x→y with capacity <paramref name="c"/> and y→x with <paramref name="rc"/>; <paramref name="v"/> is the edge-component variable (or −1).</summary>
    public void AddEdge(int x, int y, int c, int rc, int v)
    {
        _src.Add(x);
        _dst.Add(y);
        _cap.Add(c);
        _rcap.Add(rc);
        _var.Add(v);
    }

    /// <summary>Maximum flow from <paramref name="source"/> to <paramref name="sink"/>.</summary>
    public long Compute(int source, int sink)
    {
        int n = _n, m = _src.Count;
        var start = new int[n + 1];
        for (int k = 0; k < m; k++)
        {
            start[_src[k] + 1]++;
            start[_dst[k] + 1]++;
        }

        for (int i = 0; i < n; i++)
        {
            start[i + 1] += start[i];
        }

        var fill = (int[])start.Clone();
        var to = new int[2 * m];
        var res = new int[2 * m];
        var rev = new int[2 * m];
        var fwd = new int[m];
        for (int k = 0; k < m; k++)
        {
            int u = _src[k], w = _dst[k];
            int a = fill[u]++, b = fill[w]++;
            to[a] = w;
            res[a] = _cap[k];
            rev[a] = b;
            to[b] = u;
            res[b] = _rcap[k];
            rev[b] = a;
            fwd[k] = a;
        }

        if (Algorithm == MaxFlowAlgorithm.BoykovKolmogorov)
        {
            long bk = BoykovKolmogorov(n, source, sink, start, to, res, rev);
            _fwdArc = fwd;
            _res = res;
            return bk;
        }

        var level = new int[n];
        var it = new int[n];
        var queue = new int[n];
        var pathArc = new int[n];
        long flow = 0;
        while (true)
        {
            Array.Fill(level, -1);
            level[source] = 0;
            int qh = 0, qt = 0;
            queue[qt++] = source;
            while (qh < qt && level[sink] < 0)
            {
                int u = queue[qh++];
                for (int a = start[u]; a < start[u + 1]; a++)
                {
                    if (res[a] > 0 && level[to[a]] < 0)
                    {
                        level[to[a]] = level[u] + 1;
                        queue[qt++] = to[a];
                    }
                }
            }

            if (level[sink] < 0)
            {
                break;
            }

            Array.Copy(start, it, n);
            int depth = 0, node = source;
            while (true)
            {
                if (node == sink)
                {
                    int push = int.MaxValue;
                    for (int d = 0; d < depth; d++)
                    {
                        push = System.Math.Min(push, res[pathArc[d]]);
                    }

                    for (int d = 0; d < depth; d++)
                    {
                        res[pathArc[d]] -= push;
                        res[rev[pathArc[d]]] += push;
                    }

                    flow += push;
                    depth = 0;
                    node = source;
                    continue;
                }

                bool advanced = false;
                for (; it[node] < start[node + 1]; it[node]++)
                {
                    int a = it[node];
                    if (res[a] > 0 && level[to[a]] == level[node] + 1)
                    {
                        pathArc[depth++] = a;
                        node = to[a];
                        advanced = true;
                        break;
                    }
                }

                if (advanced)
                {
                    continue;
                }

                if (node == source)
                {
                    break;
                }

                level[node] = -1; // dead end for this phase
                depth--;
                node = to[rev[pathArc[depth]]];
                it[node]++;
            }
        }

        _fwdArc = fwd;
        _res = res;
        return flow;
    }

    // --- Boykov–Kolmogorov (2004): grow a search tree from the source and one from the sink, augment along the path
    //     where they meet, then re-attach the nodes cut off by saturated arcs (orphans) instead of rebuilding the trees.
    //     On graphs whose augmenting paths are long (constraint divergence spread over a dense surface) this avoids the
    //     thousands of full-graph BFS phases Dinic needs. Timestamp/distance heuristics as in Kolmogorov's maxflow.
    private const int Terminal = -2;
    private const int Orphan = -3;
    private const int NoParent = -1;

    private static long BoykovKolmogorov(int n, int s, int t, int[] start, int[] to, int[] res, int[] rev)
    {
        var tree = new byte[n];      // 0 free, 1 source tree, 2 sink tree
        var parent = new int[n];     // S: arc parent->v; T: arc v->parent; Terminal at roots
        var ts = new int[n];
        var dist = new int[n];
        var inQueue = new bool[n];
        var active = new Queue<int>();
        var orphans = new Queue<int>();
        Array.Fill(parent, NoParent);
        tree[s] = 1;
        tree[t] = 2;
        parent[s] = parent[t] = Terminal;
        dist[s] = dist[t] = 1;
        active.Enqueue(s);
        active.Enqueue(t);
        inQueue[s] = inQueue[t] = true;
        int time = 0;
        long flow = 0;

        int From(int a) => to[rev[a]];

        while (active.Count > 0)
        {
            int p = active.Peek();
            if (tree[p] == 0)
            {
                active.Dequeue();
                inQueue[p] = false;
                continue;
            }

            int meet = -1; // arc from an S-tree node to a T-tree node
            for (int a = start[p]; a < start[p + 1] && meet < 0; a++)
            {
                int q = to[a];
                bool residual = tree[p] == 1 ? res[a] > 0 : res[rev[a]] > 0;
                if (!residual)
                {
                    continue;
                }

                if (tree[q] == 0)
                {
                    tree[q] = tree[p];
                    parent[q] = tree[p] == 1 ? a : rev[a];
                    ts[q] = ts[p];
                    dist[q] = dist[p] + 1;
                    if (!inQueue[q])
                    {
                        active.Enqueue(q);
                        inQueue[q] = true;
                    }
                }
                else if (tree[q] != tree[p])
                {
                    meet = tree[p] == 1 ? a : rev[a];
                }
                else if (ts[q] <= ts[p] && dist[q] > dist[p])
                {
                    parent[q] = tree[p] == 1 ? a : rev[a];
                    ts[q] = ts[p];
                    dist[q] = dist[p] + 1;
                }
            }

            if (meet < 0)
            {
                active.Dequeue();
                inQueue[p] = false;
                continue;
            }

            // --- augment along source ... From(meet) -> to[meet] ... sink
            time++;
            int bottleneck = res[meet];
            for (int v = From(meet); parent[v] != Terminal; v = From(parent[v]))
            {
                bottleneck = System.Math.Min(bottleneck, res[parent[v]]);
            }

            for (int v = to[meet]; parent[v] != Terminal; v = to[parent[v]])
            {
                bottleneck = System.Math.Min(bottleneck, res[parent[v]]);
            }

            res[meet] -= bottleneck;
            res[rev[meet]] += bottleneck;
            for (int v = From(meet); parent[v] != Terminal;)
            {
                int a = parent[v];
                int up = From(a);
                res[a] -= bottleneck;
                res[rev[a]] += bottleneck;
                if (res[a] == 0)
                {
                    parent[v] = Orphan;
                    orphans.Enqueue(v);
                }

                v = up;
            }

            for (int v = to[meet]; parent[v] != Terminal;)
            {
                int a = parent[v];
                int up = to[a];
                res[a] -= bottleneck;
                res[rev[a]] += bottleneck;
                if (res[a] == 0)
                {
                    parent[v] = Orphan;
                    orphans.Enqueue(v);
                }

                v = up;
            }

            flow += bottleneck;

            // --- adoption
            while (orphans.Count > 0)
            {
                int v = orphans.Dequeue();
                byte tv = tree[v];
                int bestArc = -1, bestDist = int.MaxValue;
                for (int a = start[v]; a < start[v + 1]; a++)
                {
                    int u = to[a];
                    if (tree[u] != tv)
                    {
                        continue;
                    }

                    bool residual = tv == 1 ? res[rev[a]] > 0 : res[a] > 0; // u->v (S) or v->u (T)
                    if (!residual)
                    {
                        continue;
                    }

                    // does u still reach its terminal?
                    int d = 0, w = u;
                    bool ok = true;
                    while (true)
                    {
                        if (ts[w] == time)
                        {
                            d += dist[w];
                            break;
                        }

                        int pa = parent[w];
                        d++;
                        if (pa == Terminal)
                        {
                            ts[w] = time;
                            dist[w] = 1;
                            break;
                        }

                        if (pa == Orphan || pa == NoParent)
                        {
                            ok = false;
                            break;
                        }

                        w = tv == 1 ? From(pa) : to[pa];
                    }

                    if (!ok)
                    {
                        continue;
                    }

                    if (d < bestDist)
                    {
                        bestDist = d;
                        bestArc = tv == 1 ? rev[a] : a;
                    }

                    // stamp the verified path so later checks stop early
                    for (int x = u, dd = d; ts[x] != time; x = tv == 1 ? From(parent[x]) : to[parent[x]])
                    {
                        ts[x] = time;
                        dist[x] = dd--;
                    }
                }

                if (bestArc >= 0)
                {
                    parent[v] = bestArc;
                    ts[v] = time;
                    dist[v] = bestDist + 1;
                    continue;
                }

                // no parent: free v; its children become orphans, neighbours that could re-grow into it become active
                for (int a = start[v]; a < start[v + 1]; a++)
                {
                    int u = to[a];
                    if (tree[u] != tv)
                    {
                        continue;
                    }

                    bool residual = tv == 1 ? res[rev[a]] > 0 : res[a] > 0;
                    if (residual && !inQueue[u])
                    {
                        active.Enqueue(u);
                        inQueue[u] = true;
                    }

                    int pa = parent[u];
                    if (pa >= 0 && (tv == 1 ? From(pa) : to[pa]) == v)
                    {
                        parent[u] = Orphan;
                        orphans.Enqueue(u);
                    }
                }

                tree[v] = 0;
                parent[v] = NoParent;
            }
        }

        return flow;
    }

    /// <summary>Adds each variable's change (minus the net flow along its edge) to <paramref name="componentDelta"/>.</summary>
    public void ApplyTo(int[] componentDelta)
    {
        ArgumentNullException.ThrowIfNull(componentDelta);
        if (_fwdArc is null || _res is null)
        {
            throw new InvalidOperationException("Compute first.");
        }

        for (int k = 0; k < _src.Count; k++)
        {
            int v = _var[k];
            if (v < 0)
            {
                continue;
            }

            int net = _cap[k] - _res[_fwdArc[k]];
            componentDelta[v] -= net;
        }
    }
}
