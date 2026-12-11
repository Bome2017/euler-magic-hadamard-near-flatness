"""Bounded search for paired-block structure: row and column perfect matchings such that every
(row pair) x (column pair) 2x2 block of H has rank one, i.e. H_ia H_ib H_ja H_jb = 1.
Given a row matching, valid column matchings exist iff every class of columns with equal signature
(p_ij(a) = H_ia H_ja over the chosen row pairs) has even size. DFS over row pairs, pruning odd classes.
Usage: python3 pairing_search.py kind par max_nodes seed"""
import sys, random
from hadlib import paley_skew, sylvester
def search(H, max_nodes, rng):
    n = len(H); nodes = [0]
    def classes_ok(cls): return all(len(c) % 2 == 0 for c in cls)
    def refine(cls, i, j):
        out = []
        for c in cls:
            a = [x for x in c if H[i][x]*H[j][x] == 1]; b = [x for x in c if H[i][x]*H[j][x] == -1]
            out += [g for g in (a, b) if g]
        return out
    def dfs(free, cls, chosen):
        nodes[0] += 1
        if nodes[0] > max_nodes: return None
        if not free: return chosen, cls
        i = free[0]; cand = free[1:]; rng.shuffle(cand)
        for j in cand:
            nc = refine(cls, i, j)
            if classes_ok(nc):
                r = dfs([x for x in free if x not in (i, j)], nc, chosen + [(i, j)])
                if r: return r
        return None
    r = dfs(list(range(n)), [list(range(n))], [])
    return r, nodes[0]
if __name__ == '__main__':
    kind, par, maxn, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    H = paley_skew(par) if kind == 'paley' else sylvester(par)
    r, nodes = search(H, maxn, random.Random(seed))
    if r:
        rp, cls = r; cp = [(c[k], c[k+1]) for c in cls for k in range(0, len(c), 2)]
        assert all(H[i][a]*H[i][b]*H[j][a]*H[j][b] == 1 for i, j in rp for a, b in cp)
        print(f'{kind}{par} n={len(H)}: FOUND after {nodes} nodes; rows {rp}; cols {cp}')
    else:
        if nodes <= maxn:
            print(f'{kind}{par} n={len(H)}: NONE EXIST (search exhausted after {nodes} nodes; complete enumeration of row matchings with exact pruning)')
        else:
            print(f'{kind}{par} n={len(H)}: none within {maxn} nodes (bounded search, not a proof)')
