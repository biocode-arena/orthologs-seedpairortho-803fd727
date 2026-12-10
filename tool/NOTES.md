# SeedPairOrtho 0.1.0

Root-level orthogroup inference for multi-genome protein sets. The pipeline is a
multithreaded k-mer-prefiltered Smith-Waterman homology search (C++), followed by
score normalisation and a graph partition written in Python with numpy/scipy.
Everything is CPU-only. No GPU is used.

## Algorithm

1. **Input.** The flat tar's `*.faa` members are sorted by member name. Each member is a
   genome, so genome index = sorted position. Each FASTA record is a protein; the protein ID
   is the first whitespace-free token of the header. `*` characters are removed.
2. **Candidate generation (k-mer diagonals).** Each protein is cut into k-mers over the 20
   standard residues (k = 4 for small inputs, 5 for inputs with about 600k or more residues;
   chosen automatically). An inverted index with positions is built. For each query, every
   hit of a query k-mer against a target k-mer gives a (target, diagonal) pair; a target's
   score is the largest number of hits on one diagonal. The top 50 targets by this score are
   kept, with at least 2 hits on the diagonal. Very frequent k-mers (more than 20,000
   postings) are ignored.
3. **Alignment.** Each unordered candidate pair is aligned once by local Smith-Waterman
   with Gotoh affine gaps (open 11, extend 1, first gap residue costs 12), BLOSUM62.
   Alignments are distributed over threads by dynamic chunked scheduling.
4. **Normalisation.** `norm(i,j) = S(i,j) / sqrt(S(i,i) * S(j,j))`, where `S(i,i)` is the
   exact self-alignment score (sum of BLOSUM62 diagonal entries). This removes most of the
   length bias. Only directed hits with `norm >= 0.09` are kept. Every threshold used later
   is at least 0.1, so the floor loses nothing downstream and bounds the output size.
5. **Cross-genome reciprocal best hits (cores).** For each protein and each other genome,
   the best hit (by `norm`) is recorded. A cross-genome pair is a reciprocal best hit (RBH)
   when each is the other's best hit in the other's genome, with `norm >= t_rbh = 0.30`.
   Connected components of the RBH graph are the cores.
6. **In-paralogs.** A protein that is still a singleton core and whose best within-genome
   hit (`norm >= t_para = 0.20`) sits in a non-singleton core joins that core.
7. **Gap filling.** A remaining singleton whose best cross-genome hit (`norm >= t_attach =
   0.10`) lies in a cluster with no member from its own genome joins that cluster.
8. **Cluster merging (agglomerative, copy-capped).** Clusters are linked by best cross-genome
   hits with `norm >= t_merge = 0.10`. Links are processed from strongest to weakest. Two
   clusters merge only if the merged cluster keeps at most `copy_cap = 2` members per genome.
   This step is what recovers divergent orthologs that the high RBH threshold leaves out.
9. **Output.** Groups are numbered `OG0000000...` in order of first protein occurrence, so the
   output is deterministic for a fixed input order. Every protein appears once, including
   singletons.

The design goal is to avoid all-vs-all alignment and any genome-pair dense matrix. Memory
scales with the number of candidate pairs, roughly `N * 50`, and the edge list is pruned by
the normalised-score floor.

## Workflow

Inputs: `<proteomes.tar> <out.tsv> <threads>`.

Files:
- `run.sh`: entry point. It resolves paths, rebuilds `bin/ortho_search` through `build.sh`
  when the binary is missing or older than the source, then runs `src/orthogroups.py`.
- `build.sh`: compiles `src/ortho_search.cpp` with `g++ -O3 -std=c++17 -pthread` into
  `bin/ortho_search`.
- `src/ortho_search.cpp`: k-mer index, diagonal prefilter, Smith-Waterman, and writes
  `edges.bin` (int32 triples query, target, raw score) and `self.bin` (int32 self scores).
- `src/orthogroups.py`: reads the tar with `tarfile`, writes `seqs.tsv` (`genome<TAB>sequence`
  per protein), calls the engine, normalises, runs `partition()` (cores, in-paralogs, gap
  filling, `merge_clusters()`), and writes `out.tsv`. Uses numpy and scipy
  (`scipy.sparse.csgraph.connected_components`). Temporary files go to a `mkdtemp` directory,
  which is removed afterwards.
- `tool.json`: name, version, and the single supported profile (cpu, protein).

Intermediate files are created under a temporary directory and removed. Nothing is written
inside the tool directory except `bin/`, which `build.sh` produces.

## References

- Smith TF, Waterman MS (1981). Identification of common molecular subsequences. J Mol Biol.
  (local alignment)
- Gotoh O (1982). An improved algorithm for matching biological sequences. J Mol Biol.
  (affine gap, three-state recurrence)
- Henikoff S, Henikoff JG (1992). Amino acid substitution matrices from protein blocks.
  PNAS. (BLOSUM62)
- Remm M, Storm CE, Sonnhammer EL (2001). Automatic clustering of orthologs and in-paralogs
  from pairwise species comparisons. J Mol Biol. (reciprocal best hits and in-paralog
  attachment, concept only)
- Emms DM, Kelly S (2015). OrthoFinder: solving fundamental biases in whole genome comparisons
  dramatically improves orthogroup inference accuracy. Genome Biology. (score normalisation
  by self-scores and the notion of root-level orthogroups, concept only)

No code was copied from any of these or from the tools named in the rules. The
clustering steps are written from the description above.

## Development results

Development set: `../dev/mini/` (6 genomes, 626 proteins, 100 reference families, mostly
one member per genome, 35 families with in-genome duplicates). Scoring uses the supplied
`../score.py` (`score_run`), in closed-world mode.

Commands (run from the `work/` directory, 8 threads):

```
cd orthologs && ./build.sh
./run.sh ../dev/mini/proteomes.tar ../orthogroups.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("orthogroups.tsv"), dev, None))
PY
```

Measured (final version, default parameters):

| run | weighted pair F1 | precision | recall | predicted groups | exact families | split only | fused only |
|---|---|---|---|---|---|---|---|
| final defaults (k=4, 50 candidates, t_rbh 0.30, t_merge 0.10, cap 2) | 0.9690 | 0.9495 | 0.9894 | 102 | 95 | 3 | 2 |

Wall time for `run.sh` on the dev set: 2.7 s with the binary already built, 8 threads
(15 s user). These numbers come from a fresh copy of `orthologs/` with `build.sh` run first.

Development history, for transparency. These numbers were measured on the same dev set that
was used to choose the thresholds, so they overstate generalisation:
- First version (RBH threshold 0.15, no merge step): F1 0.8635.
- RBH threshold 0.10: F1 0.8762. Threshold 0.30 without the merge step: F1 0.9051.
  Thresholds 0.25–0.35 gave similar results, and 0.30 was chosen from that plateau.
- The merge step with threshold 0.07–0.10 and copy cap 2 gave F1 0.9625–0.9657. Copy cap 3
  gave 0.90–0.92 because it fuses families. Merge threshold 0.2 or higher gave 0.94 or lower.
- k-mer size: k=3 gave F1 0.964, k=4 gave 0.969, k=5 gave 0.9625 (same other settings).
- Candidate count: 200, 50, and 20 gave F1 0.9690, 0.9690, 0.9674, with runtime going
  from 4.2 s to 2.5 s to 1.4 s (search only, 8 threads).
- Bug found during development: the search engine shared one k-mer buffer across threads,
  which gave run-to-run differences in edge count. Fixed. Two runs now match byte for byte.

Scaling check (not scored, because there is no truth for it): a synthetic archive of 120
genomes made from mutated copies of the six dev proteomes (20% of residues substituted),
giving 12,520 proteins. `run.sh` ran in 33.9 s wall time with 8 threads (259 s user). The
output was valid: 12,520 rows, two columns, no duplicate IDs, 113 groups. Peak RAM for this
run was not measured. The first `/usr/bin/time` attempt was killed by me and gave no usable
RAM figure, so I am reporting that peak RAM was not measured.

Not measured: quality on any hidden or real multi-species set, runtime and memory on
inputs above 12.5k proteins, and comparison with any other tool. These were not run because
no suitable benchmark data was available during development, and no competing tool was
run or used.

## Limits

- **Overfitting risk.** Thresholds (`t_rbh`, `t_merge`, `copy_cap`) were chosen on one
  6-genome set of 626 proteins. Real multi-species data with more divergent orthologs may
  need lower RBH thresholds, which would bring back the over-merging seen in development.
- **Copy cap.** `copy_cap = 2` limits merges to two copies per genome. Families that have
  expanded to more than two copies in one genome may split, and their extra copies may stay
  apart.
- **Sensitivity.** Only the top 50 targets per protein by shared diagonal k-mers are
  aligned. Remote homologs that share few k-mers with their relatives may be missed, and the
  choice of 50 was checked only on the dev set.
- **Clustering is heuristic.** Clusters are formed by reciprocal best hits, one round of
  in-paralog attachment, gap filling, and greedy merging. No phylogeny or species tree is
  used. Out-paralog families that are very similar to each other (normalised score around
  0.25 to 0.6) can still be fused.
- **Scaling.** The alignment cost is roughly proportional to N x 50 x L squared, where L is
  the mean protein length. The 12.5k-protein test ran in 34 s, so inputs of hundreds of
  thousands of proteins will take proportionally longer; this was extrapolated, not measured.
  The Python merge and partition steps use dictionaries and Python loops over cluster links,
  and their memory and time were not profiled at large scale.
- **Memory.** The engine holds all sequences in memory, plus the k-mer index (about 16 bytes
  per k-mer occurrence). Peak RAM was not measured.
- **Determinism.** Output is deterministic for a fixed input order and thread count, as checked
  on dev with 8 and 3 threads. Changing the archive member order changes genome indices and
  therefore group numbering. The input order fixes the output.
- **Protein length.** Proteins shorter than the k-mer length are never candidates. They end up
  as singletons unless a non-k-mer route finds them, which the current code does not have.
- **No GPU.** The tool is CPU-only and uses no GPU library.
