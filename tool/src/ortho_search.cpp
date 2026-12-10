// ortho_search: k-mer prefiltered Smith-Waterman homology search for protein sets.
//
// Input  : seqs file, one protein per line: "<genome_index>\t<sequence>" (protein index = line number)
// Output : edges.bin  -- packed records of int32 (query, target, raw_score), candidate pairs only
//          self.bin   -- int32 self-alignment score per protein (sum of BLOSUM62 diagonal)
//
// Usage  : ortho_search <seqs> <edges.bin> <self.bin> <threads> <max_candidates> <kmer_k> <min_shared> <min_norm>
// Hits are kept only when raw / sqrt(self_q * self_t) >= min_norm, which bounds the output size.
//
// Alignment: local Smith-Waterman (Gotoh affine gaps), BLOSUM62, gap open 11 / extend 1
// (first gap residue costs 12, BLAST default). Written from the published algorithm.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

// Residue order: ARNDCQEGHILKMFPSTWYVBZX*
static const char kAlpha[] = "ARNDCQEGHILKMFPSTWYVBZX*";
static const int kB62[24][24] = {
    {4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0, -4},
    {-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1, -4},
    {-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 3, 0, -1, -4},
    {-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, -1, -4},
    {0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4},
    {-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1, -4},
    {-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4},
    {0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1, -4},
    {-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1, -4},
    {-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1, -4},
    {-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1, -4},
    {-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1, -4},
    {-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1, -4},
    {-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1, -4},
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, -2, -4},
    {1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, 0, -4},
    {0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, 0, -4},
    {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -4, -3, -2, -4},
    {-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -3, -2, -1, -4},
    {0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, -1, -4},
    {-2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4, 1, -1, -4},
    {-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4},
    {0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1, -1, -1, -4},
    {-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1}};

static int8_t gCode[256];

static void init_codes() {
  for (int i = 0; i < 256; i++) gCode[i] = 22;  // X
  for (int i = 0; i < 24; i++) {
    gCode[(unsigned char)kAlpha[i]] = (int8_t)i;
    gCode[(unsigned char)tolower(kAlpha[i])] = (int8_t)i;
  }
  gCode[(unsigned char)'U'] = 22;  // selenocysteine -> X
  gCode[(unsigned char)'O'] = 22;
  gCode[(unsigned char)'J'] = 22;
  gCode[(unsigned char)'u'] = 22;
  gCode[(unsigned char)'o'] = 22;
  gCode[(unsigned char)'j'] = 22;
}

struct Seq {
  int genome;
  vector<uint8_t> r;  // residue codes
};

// Local alignment score (Gotoh), query a (rows), target b (columns).
static int smith_waterman(const uint8_t* a, int la, const uint8_t* b, int lb, vector<int>& H,
                          vector<int>& F) {
  const int go = 12, ge = 1;
  H.assign(lb + 1, 0);
  F.assign(lb + 1, 0);
  int best = 0;
  for (int i = 1; i <= la; i++) {
    const int* row = kB62[a[i - 1]];
    int diag = 0, hLeft = 0, E = 0;
    for (int j = 1; j <= lb; j++) {
      int hUp = H[j];
      int f = max(hUp - go, F[j] - ge);
      F[j] = f;
      E = max(hLeft - go, E - ge);
      int h = diag + row[b[j - 1]];
      if (E > h) h = E;
      if (f > h) h = f;
      if (h < 0) h = 0;
      diag = hUp;
      H[j] = h;
      hLeft = h;
      if (h > best) best = h;
    }
  }
  return best;
}

static int self_score(const uint8_t* a, int la) {
  int s = 0;
  for (int i = 0; i < la; i++) s += kB62[a[i]][a[i]];
  return s;
}

int main(int argc, char** argv) {
  if (argc < 9) {
    fprintf(stderr,
            "usage: %s seqs edges.bin self.bin threads max_candidates kmer_k min_diag min_norm\n",
            argv[0]);
    return 2;
  }
  init_codes();
  const char* seqPath = argv[1];
  const char* edgePath = argv[2];
  const char* selfPath = argv[3];
  int threads = max(1, atoi(argv[4]));
  int maxCand = max(1, atoi(argv[5]));
  int k = atoi(argv[6]);
  int minDiag = max(1, atoi(argv[7]));
  double minNorm = atof(argv[8]);

  vector<Seq> seqs;
  {
    ifstream in(seqPath);
    string line;
    while (getline(in, line)) {
      size_t tab = line.find('\t');
      Seq s;
      if (tab == string::npos) {
        s.genome = 0;
      } else {
        s.genome = atoi(line.substr(0, tab).c_str());
        s.r.resize(line.size() - tab - 1);
        for (size_t t = tab + 1; t < line.size(); t++) s.r[t - tab - 1] = (uint8_t)gCode[(unsigned char)line[t]];
      }
      seqs.push_back(std::move(s));
    }
  }
  const int n = (int)seqs.size();
  size_t totalRes = 0;
  for (auto& s : seqs) totalRes += s.r.size();
  if (k <= 0) {
    // k so that random k-mer collisions are rare: 20^k well above the residue count / 4
    k = 3;
    double target = (double)totalRes;
    while (k < 5 && pow(20.0, k) < target / 4.0) k++;
  }
  const uint64_t nKmer = (uint64_t)pow(20.0, k);
  const uint64_t kmerMod = nKmer / 20;

  // Rolling k-mer codes; k-mers containing non-standard residues are skipped.
  // Emits (code, position) for each valid k-mer position.
  auto for_each_kmer = [&](const Seq& s, auto&& fn) {
    if (s.r.size() < (size_t)k) return;
    uint64_t code = 0;
    int valid = 0;
    for (size_t p = 0; p < s.r.size(); p++) {
      int c = s.r[p];
      if (c >= 20) {
        valid = 0;
        code = 0;
        continue;
      }
      code = (code % kmerMod) * 20 + c;
      valid++;
      if (valid >= k) fn(code, (uint32_t)(p + 1 - k));
    }
  };

  // Inverted index with positions (CSR layout): postings per k-mer code.
  vector<uint32_t> kmerStart(nKmer + 1, 0);
  for (int i = 0; i < n; i++) for_each_kmer(seqs[i], [&](uint64_t c, uint32_t) { kmerStart[c + 1]++; });
  for (uint64_t c = 0; c < nKmer; c++) kmerStart[c + 1] += kmerStart[c];
  vector<int32_t> postProt(kmerStart[nKmer]);
  vector<uint32_t> postPos(kmerStart[nKmer]);
  {
    vector<uint32_t> cursor(kmerStart.begin(), kmerStart.end() - 1);
    for (int i = 0; i < n; i++)
      for_each_kmer(seqs[i], [&](uint64_t c, uint32_t pos) {
        uint32_t at = cursor[c]++;
        postProt[at] = i;
        postPos[at] = pos;
      });
  }

  // Self scores.
  vector<int32_t> selfs(n);
  for (int i = 0; i < n; i++) selfs[i] = self_score(seqs[i].r.data(), (int)seqs[i].r.size());
  {
    FILE* f = fopen(selfPath, "wb");
    if (!f) {
      fprintf(stderr, "cannot write %s\n", selfPath);
      return 1;
    }
    fwrite(selfs.data(), sizeof(int32_t), n, f);
    fclose(f);
  }

  // Phase 1 (parallel): per query, rank candidate targets by the best shared diagonal
  // (number of k-mer hits on one diagonal). Keep the top maxCand. Store as pairs (min,max).
  const int kSkipPosting = 20000;  // hyper-frequent k-mers carry little information
  vector<vector<uint64_t>> pairsOf(n);
  atomic<int> nextQ(0);
  auto prefilter = [&]() {
    vector<uint64_t> hits;   // (target << 32) | (diag + offset)
    vector<uint64_t> qk;
    vector<pair<uint32_t, uint32_t>> ranked;  // (diag count, target)
    while (true) {
      int q = nextQ.fetch_add(1);
      if (q >= n) break;
      const Seq& qs = seqs[q];
      if (qs.r.empty()) continue;
      hits.clear();
      // Hits along the query: each (query k-mer position, posting) pair.
      for_each_kmer(qs, [&](uint64_t c, uint32_t qpos) {
        uint32_t s0 = kmerStart[c], s1 = kmerStart[c + 1];
        if (s1 - s0 > (uint32_t)kSkipPosting) return;
        for (uint32_t p = s0; p < s1; p++) {
          int32_t j = postProt[p];
          if (j == q) continue;
          int64_t diag = (int64_t)postPos[p] - (int64_t)qpos + (1LL << 31);
          hits.push_back(((uint64_t)(uint32_t)j << 32) | (uint64_t)diag);
        }
      });
      sort(hits.begin(), hits.end());
      ranked.clear();
      size_t a = 0;
      while (a < hits.size()) {
        uint32_t j = (uint32_t)(hits[a] >> 32);
        uint32_t best = 0;
        size_t b = a;
        // runs of identical (j, diag)
        while (b < hits.size() && (uint32_t)(hits[b] >> 32) == j) {
          size_t e = b;
          while (e < hits.size() && hits[e] == hits[b]) e++;
          best = max(best, (uint32_t)(e - b));
          b = e;
        }
        if ((int)best >= minDiag) ranked.push_back({best, j});
        a = b;
      }
      if ((int)ranked.size() > maxCand) {
        nth_element(ranked.begin(), ranked.begin() + maxCand, ranked.end(),
                    [](const pair<uint32_t, uint32_t>& x, const pair<uint32_t, uint32_t>& y) {
                      return x.first != y.first ? x.first > y.first : x.second < y.second;
                    });
        ranked.resize(maxCand);
      }
      for (auto& r : ranked) {
        uint64_t lo = min<uint64_t>(q, r.second), hi = max<uint64_t>(q, r.second);
        pairsOf[q].push_back((lo << 32) | hi);
      }
    }
  };
  {
    vector<thread> pool;
    for (int t = 0; t < threads; t++) pool.emplace_back(prefilter);
    for (auto& th : pool) th.join();
  }
  vector<uint64_t> pairs;
  for (auto& v : pairsOf) {
    pairs.insert(pairs.end(), v.begin(), v.end());
    vector<uint64_t>().swap(v);
  }
  sort(pairs.begin(), pairs.end());
  pairs.erase(unique(pairs.begin(), pairs.end()), pairs.end());

  // Phase 2 (parallel): Smith-Waterman once per unordered pair, dynamic scheduling.
  // Results are kept only when the normalised score passes minNorm, and emitted in both directions.
  vector<int32_t> rawOut(pairs.size(), 0);
  atomic<size_t> nextP(0);
  auto aligner = [&]() {
    vector<int> H, F;
    const size_t chunk = 64;
    while (true) {
      size_t start = nextP.fetch_add(chunk);
      if (start >= pairs.size()) break;
      size_t stop = min(pairs.size(), start + chunk);
      for (size_t p = start; p < stop; p++) {
        int a = (int)(pairs[p] >> 32), b = (int)(pairs[p] & 0xffffffffu);
        const Seq& sa = seqs[a];
        const Seq& sb = seqs[b];
        if (sa.r.empty() || sb.r.empty()) continue;
        int raw = smith_waterman(sa.r.data(), (int)sa.r.size(), sb.r.data(), (int)sb.r.size(), H, F);
        double norm = raw > 0 ? (double)raw / sqrt((double)selfs[a] * (double)selfs[b]) : 0.0;
        if (raw > 0 && norm >= minNorm) rawOut[p] = raw;
      }
    }
  };
  {
    vector<thread> pool;
    for (int t = 0; t < threads; t++) pool.emplace_back(aligner);
    for (auto& th : pool) th.join();
  }

  FILE* f = fopen(edgePath, "wb");
  if (!f) {
    fprintf(stderr, "cannot write %s\n", edgePath);
    return 1;
  }
  size_t emitted = 0;
  for (size_t p = 0; p < pairs.size(); p++) {
    if (rawOut[p] <= 0) continue;
    int32_t rec[3];
    int a = (int)(pairs[p] >> 32), b = (int)(pairs[p] & 0xffffffffu);
    rec[0] = a; rec[1] = b; rec[2] = rawOut[p];
    fwrite(rec, sizeof(int32_t), 3, f);
    rec[0] = b; rec[1] = a;
    fwrite(rec, sizeof(int32_t), 3, f);
    emitted += 2;
  }
  fclose(f);
  fprintf(stderr, "ortho_search: proteins=%d residues=%zu k=%d pairs=%zu directed_edges=%zu\n", n,
          totalRes, k, pairs.size(), emitted);
  return 0;
}
