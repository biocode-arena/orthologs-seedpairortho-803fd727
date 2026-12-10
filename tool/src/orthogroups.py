#!/usr/bin/env python3
"""Root-level orthogroup inference: homology search (C++ engine) + graph partitioning.

Pipeline
  1. read every *.faa member of the flat proteome tar (sorted by member name = genome index)
  2. ortho_search: k-mer prefilter + Smith-Waterman (BLOSUM62) -> directed hit list + self scores
  3. normalise raw scores by sqrt(self_i * self_j) (length/composition aware)
  4. reciprocal best hits between genomes -> seed cores (connected components)
  5. in-paralog attachment within genomes, then gap filling for leftover singletons
  6. write headerless TSV: group_id, protein_id  (every protein exactly once)
"""

import argparse
import math
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def read_proteomes(tar_path):
    """Return (ids, genome_index, sequences) with genome order fixed by sorted member names."""
    ids, genome, seqs = [], [], []
    with tarfile.open(tar_path, mode="r:") as tf:
        members = [m for m in tf if m.isfile() and m.name.endswith(".faa")]
        members.sort(key=lambda m: m.name)
        for g, m in enumerate(members):
            handle = tf.extractfile(m)
            cur_id, buf = None, []
            for raw in handle:
                line = raw.decode("utf-8", "replace").strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if cur_id is not None:
                        ids.append(cur_id)
                        genome.append(g)
                        seqs.append("".join(buf))
                    head = line[1:].split()
                    cur_id = head[0] if head else "unnamed_%d" % len(ids)
                    buf = []
                elif cur_id is not None:
                    buf.append(line)
            if cur_id is not None:
                ids.append(cur_id)
                genome.append(g)
                seqs.append("".join(buf))
    cleaned = [s.replace("*", "").replace(" ", "") for s in seqs]
    return ids, np.asarray(genome, dtype=np.int64), cleaned


def _ensure_binary(src_dir, bin_dir):
    exe = os.path.join(bin_dir, "ortho_search")
    src = os.path.join(src_dir, "ortho_search.cpp")
    if os.path.isfile(exe) and os.path.getmtime(exe) >= os.path.getmtime(src):
        return exe
    os.makedirs(bin_dir, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("c++") or "g++"
    subprocess.run(
        [cxx, "-O3", "-std=c++17", "-pthread", "-o", exe, src], check=True
    )
    return exe


def run_search(exe, ids_n, genome, seqs, workdir, threads, max_cand, kmer_k, min_shared, min_norm=0.09):
    seq_path = os.path.join(workdir, "seqs.tsv")
    with open(seq_path, "w", encoding="ascii", errors="replace") as fh:
        for g, s in zip(genome.tolist(), seqs):
            fh.write("%d\t%s\n" % (g, s))
    edge_path = os.path.join(workdir, "edges.bin")
    self_path = os.path.join(workdir, "self.bin")
    subprocess.run(
        [exe, seq_path, edge_path, self_path, str(threads), str(max_cand), str(kmer_k), str(min_shared),
         repr(min_norm)],
        check=True,
    )
    edges = np.fromfile(edge_path, dtype=np.int32).reshape(-1, 3)
    selfs = np.fromfile(self_path, dtype=np.int32).astype(np.float64)
    return edges[:, 0].astype(np.int64), edges[:, 1].astype(np.int64), edges[:, 2].astype(np.float64), selfs


def normalise(i, j, raw, selfs):
    si = selfs[i]
    sj = selfs[j]
    ok = (si > 0) & (sj > 0) & (i != j)
    norm = np.zeros_like(raw)
    norm[ok] = raw[ok] / np.sqrt(si[ok] * sj[ok])
    return ok, norm


def best_hits(i, j, norm, genome, n_genomes, cross=True):
    """Best hit per (protein, target genome). Returns sorted keys, partner ids, scores."""
    gj = genome[j]
    if cross:
        keep = genome[i] != gj
    else:
        keep = genome[i] == gj
    i, j, norm, gj = i[keep], j[keep], norm[keep], gj[keep]
    key = i * n_genomes + gj
    order = np.lexsort((j, -norm, key))
    key_s = key[order]
    first = np.ones(len(order), dtype=bool)
    first[1:] = key_s[1:] != key_s[:-1]
    sel = order[first]
    return key[sel], j[sel], norm[sel]


def lookup(sorted_keys, values, query_keys):
    pos = np.searchsorted(sorted_keys, query_keys)
    pos_c = np.minimum(pos, len(sorted_keys) - 1)
    found = (pos < len(sorted_keys)) & (sorted_keys[pos_c] == query_keys)
    out = np.full(len(query_keys), -1, dtype=np.int64)
    out[found] = values[pos_c[found]]
    return out


def partition(n, genome, i, j, norm, params):
    """Return integer cluster label per protein (labels not necessarily contiguous)."""
    G = int(genome.max()) + 1 if n else 1
    t_rbh = params["t_rbh"]
    t_para = params["t_para"]
    t_attach = params["t_attach"]

    # ---- cross-genome best hit per (protein, genome) and reciprocal best hits -> cores
    ck, cj, cn = best_hits(i, j, norm, genome, G, cross=True)
    cross_edge = (genome[i] != genome[j]) & (norm >= t_rbh)
    ei, ej = i[cross_edge], j[cross_edge]
    back = lookup(ck, cj, ej * G + genome[ei])
    rbh = back == ei
    ri, rj = ei[rbh], ej[rbh]
    g = coo_matrix((np.ones(len(ri)), (ri, rj)), shape=(n, n))
    _, core = connected_components(g, directed=False)
    core = core.astype(np.int64)
    size = np.bincount(core, minlength=int(core.max()) + 1 if n else 1)
    label = core.copy()

    # ---- in-paralogs: a within-genome best hit that sits in a non-singleton core
    #      pulls a singleton protein into that core
    wk, wj, wn = best_hits(i, j, norm, genome, G, cross=False)
    wself = wk // G
    sel = (wn >= t_para) & (size[core[wself]] == 1) & (size[core[wj]] > 1)
    label[wself[sel]] = core[wj[sel]]

    # ---- gap filling: remaining singletons adopt the cluster of their best cross-genome
    #      hit when that cluster has no member from their own genome
    if len(ck):
        bo = np.lexsort((-cn, ck // G))
        bx = (ck // G)[bo]
        first = np.ones(len(bo), dtype=bool)
        first[1:] = bx[1:] != bx[:-1]
        bsel = bo[first]
        bx_p = (ck // G)[bsel]
        by_p = cj[bsel]
        bn_p = cn[bsel]
        is_single = size[core[bx_p]] == 1
        pos_ok = is_single & (bn_p >= t_attach) & (label[bx_p] == core[bx_p])
        bx_p, by_p = bx_p[pos_ok], by_p[pos_ok]
        lab_gen = np.unique(label * G + genome)
        target = label[by_p]
        present = np.isin(target * G + genome[bx_p], lab_gen)
        label[bx_p[~present]] = target[~present]
    return merge_clusters(label, genome, ck, cj, cn, n, G, params)


def merge_clusters(label, genome, ck, cj, cn, n, G, params):
    """Greedy agglomeration of clusters over cross-genome best-hit links.

    Two clusters merge when a best-hit link between them is strong enough, and the merged
    cluster keeps at most `copy_cap` members per genome, so the merge cannot stack many
    copies from one genome.
    """
    t_merge = params["t_merge"]
    cap = params["copy_cap"]
    if t_merge is None or len(ck) == 0:
        return label
    x = ck // G
    keep = cn >= t_merge
    x, y, w = x[keep], cj[keep], cn[keep]
    # unique cluster-pair links, keep the strongest
    la = label[x]
    lb = label[y]
    lo = np.minimum(la, lb)
    hi = np.maximum(la, lb)
    cross = lo != hi
    lo, hi, w = lo[cross], hi[cross], w[cross]
    if len(w) == 0:
        return label
    order = np.lexsort((-w, hi, lo))
    lo, hi, w = lo[order], hi[order], w[order]
    first = np.ones(len(lo), dtype=bool)
    first[1:] = (lo[1:] != lo[:-1]) | (hi[1:] != hi[:-1])
    lo, hi, w = lo[first], hi[first], w[first]
    order = np.argsort(-w, kind="stable")
    lo, hi, w = lo[order], hi[order], w[order]

    # per-cluster genome copy counts
    uniq_labels = np.unique(label)
    remap = {int(c): k for k, c in enumerate(uniq_labels.tolist())}
    lab_idx = np.searchsorted(uniq_labels, label)
    counts = [dict() for _ in range(len(uniq_labels))]
    for idx, g in zip(lab_idx.tolist(), genome.tolist()):
        d = counts[idx]
        d[g] = d.get(g, 0) + 1
    parent = list(range(len(uniq_labels)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a_lab, b_lab in zip(lo.tolist(), hi.tolist()):
        ra = find(remap[a_lab])
        rb = find(remap[b_lab])
        if ra == rb:
            continue
        ca, cb = counts[ra], counts[rb]
        ok = True
        for g, c in cb.items():
            if ca.get(g, 0) + c > cap:
                ok = False
                break
        if not ok:
            continue
        if len(ca) < len(cb):
            ra, rb = rb, ra
            ca, cb = cb, ca
        for g, c in cb.items():
            ca[g] = ca.get(g, 0) + c
        counts[rb] = {}
        parent[rb] = ra
    roots = np.array([find(k) for k in range(len(uniq_labels))], dtype=np.int64)
    return uniq_labels[roots][lab_idx]


def write_groups(out_path, ids, labels):
    order = np.argsort(labels, kind="stable")
    group_of = {}
    next_id = 0
    lab_list = labels.tolist()
    with open(out_path, "w", encoding="utf-8") as fh:
        first_seen = {}
        for idx, lab in enumerate(lab_list):
            if lab not in first_seen:
                first_seen[lab] = next_id
                next_id += 1
            fh.write("OG%07d\t%s\n" % (first_seen[lab], ids[idx]))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("proteomes")
    ap.add_argument("out")
    ap.add_argument("threads", nargs="?", type=int, default=1)
    ap.add_argument("--max-cand", type=int, default=50)
    ap.add_argument("--kmer", type=int, default=0)
    ap.add_argument("--min-shared", type=int, default=2)
    ap.add_argument("--t-rbh", type=float, default=0.30)
    ap.add_argument("--t-para", type=float, default=0.20)
    ap.add_argument("--t-attach", type=float, default=0.10)
    ap.add_argument("--t-merge", type=float, default=0.10)
    ap.add_argument("--copy-cap", type=int, default=2)
    ap.add_argument("--keep", default="")
    args = ap.parse_args(argv)
    here = os.path.dirname(os.path.abspath(__file__))
    exe = _ensure_binary(here, os.path.join(os.path.dirname(here), "bin"))

    ids, genome, seqs = read_proteomes(args.proteomes)
    n = len(ids)
    if n == 0:
        open(args.out, "w").close()
        return 0
    workdir = args.keep or tempfile.mkdtemp(prefix="orthogroups_")
    os.makedirs(workdir, exist_ok=True)
    i, j, raw, selfs = run_search(
        exe, n, genome, seqs, workdir, args.threads, args.max_cand, args.kmer, args.min_shared
    )
    ok, norm = normalise(i, j, raw, selfs)
    params = dict(t_rbh=args.t_rbh, t_para=args.t_para, t_attach=args.t_attach,
                  t_merge=args.t_merge, copy_cap=args.copy_cap)
    labels = partition(n, genome, i[ok], j[ok], norm[ok], params)
    write_groups(args.out, ids, labels)
    if not args.keep:
        shutil.rmtree(workdir, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
