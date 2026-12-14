"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Idea: a minimum vertex cover is what remains after removing a maximum
independent set, so the program computes the independence number alpha
and answers N - alpha.  Everything is done with Python integers used as
bitmasks of vertices, which makes neighbourhood operations single
machine-level big-int instructions instead of set manipulations.

Three layers, cheapest first:

1. Kernel reductions that provably keep some optimum: a vertex of
   degree at most one can always be taken into the independent set
   together with removing its only neighbour; a degree-two vertex whose
   neighbours are adjacent can be taken the same way; a degree-two
   vertex with non-adjacent neighbours is *folded* -- the two neighbours
   are replaced by one synthetic vertex joined to everything either of
   them touched, which lowers alpha by exactly one; and a degree-three
   vertex whose neighbours form a triangle can be taken outright.
   These rules are applied until none fires, which already settles
   trees, paths, cycles and much of every sparse graph.

2. Whatever survives is split into connected components, which are
   independent subproblems whose answers add up.

3. Each component is solved as a maximum clique problem on the
   complement graph (an independent set here is a clique there) with a
   Tomita-style branch and bound: the candidate set is greedily
   coloured, the colour number of a vertex bounds how much any clique
   through it can still grow, and vertices are branched on from the
   highest colour down, pruning as soon as the bound cannot beat the
   best clique already found.  Small candidate sets that already form
   a clique are taken whole instead of recursing into them.

Parsing reads the whole input file as bytes and converts the tokens
with a single C-level map, then builds adjacency bitmasks edge by
edge; duplicate or reversed edges simply set the same bits again.
The program is deterministic and uses only the standard library.
"""

import os

BITS = [1 << i for i in range(40)]


def _strip(n, adj):
    """Apply the exact reductions; return (taken, alive_mask, adj).

    ``taken`` vertices are counted into the independent set, ``adj`` is
    a working copy (folding rewrites one vertex's neighbourhood), and
    the alive mask is the kernel that still needs solving.
    """
    adj = list(adj)
    mask = (1 << n) - 1
    taken = 0
    while True:
        action = None
        mm = mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            nb = adj[v] & mask
            d = nb.bit_count()
            if d <= 1:
                action = (0, lsb | nb)
                break
            if d == 2:
                a_lsb = nb & -nb
                a = a_lsb.bit_length() - 1
                b_lsb = nb ^ a_lsb
                b = b_lsb.bit_length() - 1
                if (adj[a] >> b) & 1:
                    action = (0, lsb | nb)
                else:
                    action = (1, v, a, b)
                break
            if d == 3:
                t = nb
                x = (t & -t).bit_length() - 1
                t &= t - 1
                y = (t & -t).bit_length() - 1
                z = (t & (t - 1)).bit_length() - 1
                if (adj[x] >> y) & 1 and (adj[x] >> z) & 1 and (adj[y] >> z) & 1:
                    action = (0, lsb | nb)
                    break
        if action is None:
            return taken, mask, adj
        if action[0] == 0:
            taken += 1
            mask &= ~action[1]
        else:
            # Fold: v becomes a synthetic vertex standing for the pair
            # of its neighbours a and b; alpha drops by exactly one.
            _, v, a, b = action
            new_nb = ((adj[a] | adj[b]) & mask) & ~((1 << a) | (1 << b) | (1 << v))
            adj[v] = new_nb
            t = new_nb
            while t:
                l = t & -t
                adj[l.bit_length() - 1] |= 1 << v
                t ^= l
            taken += 1
            mask &= ~((1 << a) | (1 << b))


def _alpha_component(comp, adj, n):
    """Independence number of one connected component (bitmask ``comp``).

    Maximum-clique branch and bound on the complement graph, restricted
    to the component's vertices.
    """
    cadj = [0] * n
    mm = comp
    while mm:
        lsb = mm & -mm
        v = lsb.bit_length() - 1
        mm ^= lsb
        cadj[v] = comp & ~adj[v] & ~lsb
    best = 0

    def expand(cand, cur):
        nonlocal best
        # Greedy colouring of the complement: each colour class is a
        # clique of the original graph, so a vertex coloured c can add
        # at most c further vertices to the clique being built.
        classes = []
        mm = cand
        while mm:
            avail = mm
            before = mm
            while avail:
                v = avail.bit_length() - 1
                lsb = 1 << v
                mm &= ~lsb
                avail &= ~(lsb | cadj[v])
            classes.append(before ^ mm)
        for ci in range(len(classes) - 1, -1, -1):
            if cur + ci + 1 <= best:
                return
            cm = classes[ci]
            while cm:
                v = cm.bit_length() - 1
                bit = 1 << v
                cm ^= bit
                if cur + ci + 1 <= best:
                    return
                new = cand & cadj[v]
                if new:
                    s = new.bit_count()
                    if s <= 6:
                        # Take a small candidate set whole when it is
                        # already a clique of the complement.
                        ok = True
                        t = new
                        while t:
                            l = t & -t
                            if cadj[l.bit_length() - 1] & new != new ^ l:
                                ok = False
                                break
                            t ^= l
                        if ok:
                            if cur + 1 + s > best:
                                best = cur + 1 + s
                        else:
                            expand(new, cur + 1)
                    else:
                        expand(new, cur + 1)
                elif cur + 1 > best:
                    best = cur + 1
                cand &= ~bit

    expand(comp, 0)
    return best


def solve(n, adj):
    """Size of a minimum vertex cover of the graph given by bitmasks."""
    taken, mask, adj = _strip(n, adj)
    alpha = taken
    m = mask
    while m:
        # Peel off one connected component of the kernel.
        lsb = m & -m
        comp = lsb
        frontier = lsb
        while frontier:
            nb = 0
            f = frontier
            while f:
                l = f & -f
                nb |= adj[l.bit_length() - 1]
                f ^= l
            frontier = nb & m & ~comp
            comp |= frontier
        m &= ~comp
        if comp & (comp - 1):
            alpha += _alpha_component(comp, adj, n)
        else:
            alpha += 1
    return n - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    ints = list(map(int, data.split()))
    pos = 1
    answers = []
    bits = BITS
    for _ in range(ints[0]):
        n = ints[pos]
        m = ints[pos + 1]
        pos += 2
        adj = [0] * n
        seg = ints[pos:pos + 2 * m]
        pos += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(solve(n, adj)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
