## _ibd_recent.py -- all-age and recent IBD for listed pairs of genomes, from a run's tree sequence;
## for 03_ibd_recency.R, which loads it through reticulate.
##
## Recent IBD is the share of the genome a pair shares in segments whose common ancestor is at most
## a cutoff older than the older genome of the pair: malariafwd's ibd_pairs(segments = TRUE) gives
## every segment with that `depth`, so it is sum(length[depth <= cutoff]) / sequence length.
##
## Why not ibd_pairs() itself: for listed pairs it runs one tskit ibd_segments() pass per distinct
## first genome, and each pass follows every pair's ancestry back to the founders. On a 50-year
## high-transmission tree that is ~2.4 s a pass and hours for a few thousand genomes; the
## within-host pairs, each with its own first genome, would need one pass each.
##
## Here the tree sequence is simplified to the genomes of each group (a sampling year) and the pairs
## of each unit (between hosts, within host) are passed together, twice: once with max_time = the
## oldest genome of the unit + the longest cutoff, where tskit stops following the ancestry
## (milliseconds), for recent IBD; and once without, for all-age IBD, over the pairs among the
## genomes of the pairs flagged all_age only, as it costs ~1 ms for every pair among the genomes
## passed. Depth is then applied pair by pair as ibd_pairs() defines it, and 03_ibd_recency.R
## checks the two against each other on every run.
##
## The pedigree id -> sample node map repeats malariafwd's own (v0.1.0, R/python.R, _ped_nodes):
## the genomes are the ones ibd_pairs() uses.
import numpy as np, tskit, time


def _ped_nodes(ts):
    """pedigree id -> its first real (not vacant) sample node"""
    nodes = ts.tables.nodes
    md = tskit.unpack_bytes(nodes.metadata, nodes.metadata_offset)
    slim = np.frombuffer(b"".join(m[:8] for m in md), dtype="<i8") if len(md) else np.zeros(0, "<i8")
    vac = np.array([m[8] & 1 for m in md], dtype=bool)
    ped_of_node = slim // 2
    real = np.where(((nodes.flags & tskit.NODE_IS_SAMPLE) > 0) & ~vac & (nodes.individual >= 0))[0]
    p2n = {}
    for n in real:
        p2n.setdefault(int(ped_of_node[n]), int(n))
    return p2n


def pair_ibd(trees, pa, pb, grp, unit, all_age, cutoffs, simplify_each=True):
    """IBD of pairs (pa[i], pb[i]), pedigree ids. The tree sequence is simplified to the genomes of
    each group grp[i] (simplify_each) or once to all of them, and the pairs of one unit[i] are passed
    together: recent IBD for every pair, one column per cutoff (ticks), and all-age IBD for the pairs
    with all_age[i], from a pass over the pairs among their genomes only. Both are shares of the
    sequence length; NaN where not computed, a genome is not in the tree sequence, or the two are
    one genome."""
    pa = np.atleast_1d(np.asarray(pa, dtype=np.int64)); pb = np.atleast_1d(np.asarray(pb, dtype=np.int64))
    grp = np.atleast_1d(np.asarray(grp, dtype=np.int64)); unit = np.atleast_1d(np.asarray(unit, dtype=np.int64))
    all_age = np.atleast_1d(np.asarray(all_age, dtype=bool)); cutoffs = np.atleast_1d(np.asarray(cutoffs, dtype=float))
    ts = tskit.load(trees)
    p2n = _ped_nodes(ts)
    L = float(ts.sequence_length)
    want = np.unique(np.concatenate([pa, pb]))
    missing = np.array([int(p) for p in want if int(p) not in p2n], dtype=np.int64)
    na0 = np.array([p2n.get(int(x), -1) for x in pa]); nb0 = np.array([p2n.get(int(x), -1) for x in pb])
    ok = (na0 >= 0) & (nb0 >= 0) & (na0 != nb0)
    span = np.full(len(pa), np.nan); rec = np.full((len(pa), len(cutoffs)), np.nan)
    secs = []
    groups = np.unique(grp[ok]) if simplify_each else [None]
    for g in groups:
        ing = ok & (grp == g) if g is not None else ok
        t0 = time.time()
        sts, nmap = ts.simplify(samples=np.unique(np.concatenate([na0[ing], nb0[ing]])).tolist(), map_nodes=True)
        nt = sts.nodes_time
        t_simp = time.time() - t0
        for u in np.unique(unit[ing]):
            idx = np.where(ing & (unit == u))[0]
            na = nmap[na0[idx]]; nb = nmap[nb0[idx]]
            t1 = time.time()
            A = np.where(all_age[idx])[0]
            r_all = None
            if len(A):
                r_all = sts.ibd_segments(within=np.unique(np.concatenate([na[A], nb[A]])).tolist(), min_span=0,
                                         store_pairs=True, store_segments=False)
            t2 = time.time()
            S = np.unique(np.concatenate([na, nb]))
            r_rec = sts.ibd_segments(within=S.tolist(), min_span=0, max_time=float(nt[S].max() + cutoffs.max()),
                                     store_pairs=True, store_segments=True)
            t3 = time.time()
            for k, i in enumerate(idx):
                key = (int(na[k]), int(nb[k]))
                if r_all is not None and all_age[i]:
                    span[i] = r_all[key].total_span if key in r_all else 0.0
                rec[i] = 0.0
                if key in r_rec:
                    sl = r_rec[key]
                    depth = nt[np.asarray(sl.node)] - max(nt[key[0]], nt[key[1]])
                    ln = np.asarray(sl.right) - np.asarray(sl.left)
                    rec[i] = [ln[depth <= c].sum() for c in cutoffs]
            secs.append((-1 if g is None else int(g), int(u), t_simp, t2 - t1, t3 - t2, time.time() - t3))
            t_simp = 0.0
        del sts
    secs = np.array(secs, dtype=float).reshape(-1, 6)
    return dict(ibd=span / L, recent=rec / L, sequence_length=L, missing=missing, seconds=secs)
