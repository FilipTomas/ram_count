// Copyright (c) 2020 Robet Vaser

#ifndef RAM_MINIMIZER_ENGINE_HPP_
#define RAM_MINIMIZER_ENGINE_HPP_

#include <cstdint>
#include <memory>
#include <vector>
#include <unordered_map>
#include <utility>
#include <map>
#include <deque>

#include "biosoup/nucleic_acid.hpp"
#include "biosoup/overlap.hpp"
#include "thread_pool/thread_pool.hpp"
#include "read_rec.hpp"
#include "fastk_shim.h"
#include "kmer_counter.hpp"

namespace ram {

class MinimizerEngine {
 public:
  // chained minimizer matches backing one overlap, as (lhs, rhs) k-mer start
  // positions on the forward strands, in increasing lhs order
  using Anchors = std::vector<std::pair<std::uint32_t, std::uint32_t>>;

  MinimizerEngine(
      std::shared_ptr<thread_pool::ThreadPool> thread_pool = nullptr,
      std::uint32_t k = 21,  // element of [1, 31]
      std::uint32_t w = 21,
      std::uint32_t bandwidth = 500,
      std::uint32_t chain = 4,
      std::uint32_t matches = 150,
      std::uint32_t gap = 10000,
      double fraction = 1,
      std::uint32_t cov = 50,
      float haploid_coverage_ratio = 0.5f,
      std::string fastk_count_path = "",
      bool use_minimizers = false,
      std::uint32_t max_kmer_count = 200,
      std::uint32_t max_rep_hits = 50,
      std::uint32_t repetitive_bandwidth = 500,
      std::uint32_t repetitive_chain = 4,
      std::uint32_t repetitive_matches = 150,
      std::uint32_t repetitive_gap = 10000,
      std::uint32_t repetitive_n_hits = 50);

  MinimizerEngine(const MinimizerEngine&) = delete;
  MinimizerEngine& operator=(const MinimizerEngine&) = delete;

  MinimizerEngine(MinimizerEngine&&) = default;
  MinimizerEngine& operator=(MinimizerEngine&&) = default;

  ~MinimizerEngine() = default;

  // transform set of sequences to minimizer index
  // minhash = pick only the smallest sequence->data.size() / k minimizers
  void Minimize(
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last,
      bool minhash = false);

  void Count(
      std::vector<std::unique_ptr<ReadRec>>::const_iterator first,
      std::vector<std::unique_ptr<ReadRec>>::const_iterator last,
      float fraction,
      bool minhash = false);  // count k-mers in preconstructed minimizer index

  void LoadFastK(void);
  void EstimatePeaksFastK();

  // Use an in-process k-mer counter instead of the FastK table for per-k-mer
  // count lookups. Pass nullptr to revert to FastK. The counter must outlive
  // any Minimize/Map/Sketch call made while it is set.
  void set_internal_counter(const KmerCounter* counter) {
    internal_counter_ = counter;
  }

  // Map/MapRepetitive leave out of the returned anchors every minimizer with
  // more than this many occurrences in the index (repeats, whose matches may
  // pin an alignment to the wrong copy); 0 keeps all.
  void set_anchor_max_occurrence(std::uint32_t n) {
    anchor_max_occurrence_ = n;
  }

  // Key of a minimizer value in a minimizer-count table; drops the top bit,
  // as the index does.
  static std::uint64_t MinimizerKey(std::uint64_t value) { return value << 1; }

  // Add the read's minimizers (stored by SketchAndMinimizeFastK, else
  // recomputed) to `counts`, then free its stored sketch.
  void CountMinimizers(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence,
      KmerCounter* counts);

  // Build the index over the reads [first, last) without holding all their
  // minimizers at once: `counts` (CountMinimizers over the same reads, with
  // singletons dropped) sizes every minimizer's origins exactly, then the
  // reads are minimized once more to fill them, in read order as Minimize()
  // stores them. Minimizers occurring once are left out: they match no other
  // read. Filter() still sees them for a fractional frequency.
  void BuildIndexFromCounts(
      const KmerCounter& counts,
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last);

  // A split index, for less memory than BuildIndexFromCounts: the table of
  // every minimizer seen at least twice keeps its count over all reads (so
  // Filter(), the occurrence cut and the repetitive-position marks see the
  // whole index), and only one range of reads' origins is held at a time.
  // FillIndexPart() takes the ranges in read order; Map() and MapRepetitive()
  // against a part return exactly the overlaps whose target is in it, as the
  // whole index would (origins sorted, repetitive caps counted across parts).
  void BuildIndexTable(const KmerCounter& counts);
  void FillIndexPart(
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last);
  // Frees the current part's origins (the table stays).
  void ClearIndexPart();

  void Hist(
      std::vector<std::unique_ptr<ReadRec>>::const_iterator first,
      std::vector<std::unique_ptr<ReadRec>>::const_iterator last,
      float fraction,
      std::uint64_t total_bases
  );

 void HistFastExact(
    std::vector<std::unique_ptr<ReadRec>>::const_iterator first,
    std::vector<std::unique_ptr<ReadRec>>::const_iterator last);
  // void CountKmersAbove31(
  //     std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
  //     std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last,
  //     float fraction,
  //     bool minhash = false);  // count k-mers in preconstructed minimizer index

  std::vector<std::pair<std::uint64_t, float>> SketchRead(const std::unique_ptr<biosoup::NucleicAcid>& sequence, std::uint32_t step);
  void SketchReadInto(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    std::uint32_t step,
    std::vector<std::uint64_t>& ids_out,
    std::vector<float>& counts_out
  ) const;

void FastKSketchReadInto(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    std::uint32_t step,
    std::vector<std::uint64_t>& ids_out,
    std::vector<float>& counts_out,
    std::vector<std::uint32_t>& avg_qualities,
    std::vector<std::uint32_t> & min_qualities
) const;

  // Single-pass fusion of FastKSketchReadInto + MinimizeFastK.
  // Performs one rolling-hash pass over the read with ONE FastK count lookup
  // per position, feeding both:
  //   (a) the per-position sketch features returned via the out-params
  //       (identical to FastKSketchReadInto), and
  //   (b) the read's minimizer sketch, stored internally in read_minimizers_
  //       (indexed by sequence->id) for later reuse by BuildIndexFromStored()
  //       and Map()/MapRepetitive().
  // InitReadStore() must have been called first with a size > sequence->id.
  void SketchAndMinimizeFastK(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence,
      std::uint32_t step,
      std::vector<std::uint64_t>& ids_out,
      std::vector<float>& counts_out,
      std::vector<std::uint32_t>& avg_qualities,
      std::vector<std::uint32_t>& min_qualities);

  // Allocate the per-read minimizer store (one slot per sequence id).
  void InitReadStore(std::size_t num_sequences);

  // Keep, while sketching (SketchAndMinimizeFastK), every read's count class
  // per k-mer position (2 bits, all minimizer selection takes from a count).
  // MinimizeFastK then uses them instead of count lookups, so the counts can
  // be released after sketching.
  void KeepCountClasses(std::size_t num_sequences);
  void ClearCountClasses();
  // Count classes on disk, for less memory: after KeepCountClasses(),
  // SpillCountClasses(path) creates the file; SpillReadClasses(id) writes a
  // read's classes there and frees them, and minimizing reads them back (into
  // a per-thread buffer). ClearCountClasses() deletes the file.
  void SpillCountClasses(const std::string& path);
  void SpillReadClasses(std::uint32_t id);
  // Release the whole store.
  void ClearReadStore();
  // Release the stored minimizers for a range of reads (frees block memory).
  void FreeReadStoreRange(
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last);

  // Build the minimizer index from sketches previously produced by
  // SketchAndMinimizeFastK (no re-minimizing / no FastK lookups).
  void BuildIndexFromStored(
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
      std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last);

  // Recompute the per-position k-mer ids (set_top2(hash(canonical), 0)) for
  // k-mer positions [first_pos, last_pos] (inclusive) of `read`, appending to
  // `out`. These match the ids FastKSketchReadInto stores, so Jaccard is
  // identical whether ids are stored on the pile or recomputed on demand.
  void KmerIdsInRegion(
      const biosoup::NucleicAcid& read,
      std::uint32_t first_pos,
      std::uint32_t last_pos,
      std::vector<std::uint64_t>& out) const;

  // set occurrence frequency threshold
  void Filter(double frequency);

  // find overlaps in preconstructed minimizer index
  // anchors: if set, receives one Anchors per returned overlap (same order)
  std::vector<biosoup::Overlap> Map(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence,
      bool avoid_equal,  // ignore overlaps in which lhs_id == rhs_id
      bool avoid_symmetric,  // ignore overlaps in which lhs_id > rhs_id
      bool minhash = false,  // only lhs
      std::vector<std::uint32_t>* filtered = nullptr,
      std::vector<Anchors>* anchors = nullptr) const;

  // find overlaps between a pair of sequences
  std::vector<biosoup::Overlap> Map(
      const std::unique_ptr<biosoup::NucleicAcid>& lhs,
      const std::unique_ptr<biosoup::NucleicAcid>& rhs,
      bool minhash = false) const;  // only lhs

  // like Map but treats the read as highly repetitive:
  // all high-frequency k-mers are capped to repetitive_n_hits_ instead of
  // being discarded, then chains with tighter repetitive_* parameters
  std::vector<biosoup::Overlap> MapRepetitive(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence,
      bool avoid_equal,
      bool avoid_symmetric,
      bool minhash = false,
      std::vector<std::uint32_t>* filtered = nullptr,
      std::vector<Anchors>* anchors = nullptr) const;

  std::uint32_t het_peak() const {
    return het_peak_;
  }

  std::uint32_t hom_peak() const {
    return hom_peak_;
  }

  // Heap bytes of the engine's large structures (by capacity), for memory
  // profiling.
  struct MemoryUsage {
    std::uint64_t index_table = 0;    // index hash slots (keys + payloads)
    std::uint64_t index_origins = 0;  // origins of minimizers occurring > once
    std::uint64_t read_minimizers = 0;  // stored per-read sketches
    std::uint64_t count_classes = 0;    // per-position count classes
    std::uint64_t kmer_counts = 0;      // FastK-style count map/vector
  };
  MemoryUsage GetMemoryUsage() const;

private:
  struct Kmer {
   public:
    Kmer() = default;
    Kmer(std::uint64_t value, std::uint64_t origin)
        : value(value),
          origin(origin) {
    }

    std::uint32_t id() const {
      return static_cast<std::uint32_t>(origin >> 32);
    }

    std::uint32_t position() const {
      return static_cast<std::uint32_t>(origin) >> 1;
    }

    bool strand() const {
      return origin & 1;
    }

    static std::uint64_t SortByValue(const Kmer& kmer) {
      return kmer.value;
    }

    static std::uint64_t SortByOrigin(const Kmer& kmer) {
      return kmer.origin;
    }

    std::uint64_t value;
    std::uint64_t origin;
  };

  // inline std::size_t FastKmerCount(std::uint64_t key) const {
  //   const auto it = std::lower_bound(
  //       kmer_counts_vec_.begin(), kmer_counts_vec_.end(), key,
  //       [](const KmerCountKV& a, std::uint64_t k){ return a.key < k; });
  //   return (it != kmer_counts_vec_.end() && it->key == key) ? it->cnt : std::size_t(0);
  // }

  struct GlobalShard {
    std::mutex m;
    std::unordered_map<std::uint64_t, std::uint64_t> counts;   // build phase
    std::vector<std::pair<std::uint64_t, std::size_t>> frozen; // query phase
  };
  std::deque<GlobalShard> shards_;           // size = SHARDS, power-of-two

  // Build-time: set shard count (call once before building)
  void InitShards(std::size_t shard_pow2 = 128);

  // After merge: convert each shard's map -> sorted vector and optionally free maps
  void FreezeShardsToVectors();

  // Fast read-only lookup from frozen shards
  inline float FastKmerCount(std::uint64_t key) const;

  struct Match {
   public:
    Match() = default;
    Match(std::uint64_t group, std::uint64_t positions)
        : group(group),
          positions(positions) {
    }

  // Match(const std::pair<std::uint64_t, std::uint64_t>& p)
  //   : group(p.first), positions(p.second) {}

    std::uint32_t rhs_id() const {
      return static_cast<std::uint32_t>(group >> 33);
    }

    bool strand() const {
      return (group >> 32) & 1;
    }

    std::uint32_t diagonal() const {
      return static_cast<std::uint32_t>(group);
    }

    std::uint32_t lhs_position() const {
      return static_cast<std::uint32_t>(positions >> 32);
    }

    std::uint32_t rhs_position() const {
      return static_cast<std::uint32_t>(positions);
    }

    static std::uint64_t SortByGroup(const Match& match) {
      return match.group;
    }
    static std::uint64_t SortByPositions(const Match& match) {
      return match.positions;
    }

    std::uint64_t group;
    std::uint64_t positions;
  };

  // One shard of the minimizer index: origins grouped by minimizer value and
  // a flat open-addressing locator from value to them. A locator key is
  // value << 1 (the top bit is dropped), with the low bit set when the value
  // occurs once and its payload is that origin; otherwise the payload is
  // offset << 32 | count into origins.
  class Index {
   public:
    Index() = default;

    // Occurrences of `value`, with *dst at the first origin.
    std::uint32_t Find(std::uint64_t value, const std::uint64_t** dst) const;
    // Occurrences of `value` over all reads; of those, *in_part are in the
    // current part of a split index (at *dst) and *before in the parts before
    // it. An unsplit index has them all in its one part.
    std::uint32_t FindPart(std::uint64_t value, const std::uint64_t** dst,
                           std::uint32_t* in_part, std::uint32_t* before) const;

    // Slot holding `value`, or npos.
    std::size_t Slot(std::uint64_t value) const;
    static constexpr std::size_t npos = ~static_cast<std::size_t>(0);

    void Clear();
    void Reserve(std::size_t num_keys);
    // Add a key (value << 1 | once) not yet present; grows the table.
    void Insert(std::uint64_t key, std::uint64_t payload);

    std::size_t capacity() const { return keys_.size(); }
    std::uint64_t table_bytes() const {
      return (keys_.capacity() + payloads_.capacity()) * sizeof(std::uint64_t) +
             (part_n.capacity() + part_before.capacity()) * sizeof(std::uint32_t);
    }
    bool empty_slot(std::size_t i) const { return keys_[i] == kEmpty; }
    std::uint64_t key(std::size_t i) const { return keys_[i]; }
    std::uint64_t& payload(std::size_t i) { return payloads_[i]; }
    std::uint64_t payload(std::size_t i) const { return payloads_[i]; }

    std::vector<std::uint64_t> origins;
    // a split index (BuildIndexTable, FillIndexPart): per slot, the value's
    // origins in the current part and in the parts before it; the payload's
    // low bits keep its count over all reads
    std::vector<std::uint32_t> part_n;
    std::vector<std::uint32_t> part_before;

   private:
    static constexpr std::uint64_t kEmpty = ~0ULL;
    std::size_t Home(std::uint64_t key) const;

    std::vector<std::uint64_t> keys_;
    std::vector<std::uint64_t> payloads_;
    std::size_t size_ = 0;
  };

  std::vector<Kmer> Minimize(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence,
      bool minhash = false) const;

  std::vector<Kmer> Minimize_64(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    bool minhash = false) const;

  std::vector<Kmer> Count(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence) const;

 void CountKmersAbove31(
      const std::unique_ptr<ReadRec>& sequence) const;

  std::vector<Kmer> MinimizeByCount(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence) const;

  std::vector<Kmer> MinimizeFastK(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence) const;

  // Return the read's stored minimizer sketch if present, otherwise recompute
  // it with MinimizeFastK. Used by Map()/MapRepetitive() to skip re-minimizing.
  std::vector<Kmer> StoredSketchOrMinimize(
      const std::unique_ptr<biosoup::NucleicAcid>& sequence) const;

  // Shared tail of index construction: sort each bucket and build the locator.
  // Consumes (empties) the per-bucket minimizer vectors.
  void FinalizeIndex(std::vector<std::vector<Kmer>>& minimizers);

  // std::vector<Kmer> MinimizeRepetitiveByCount(
  //   const std::unique_ptr<biosoup::NucleicAcid>& sequence) const;

  // repetitive: sorted lhs positions of minimizers left out of anchors
  std::vector<biosoup::Overlap> Chain(
      std::uint64_t lhs_id,
      std::vector<Match>&& matches,
      std::vector<Anchors>* anchors = nullptr,
      const std::vector<std::uint32_t>* repetitive = nullptr) const;

  // repetitive: sorted lhs positions of minimizers left out of anchors
  std::vector<biosoup::Overlap> ChainRepetitive(
      std::uint64_t lhs_id,
      std::vector<Match>&& matches,
      std::vector<Anchors>* anchors = nullptr,
      const std::vector<std::uint32_t>* repetitive = nullptr) const;

  template<typename RandomAccessIterator, typename Compare>
  static void RadixSort(
      RandomAccessIterator first,
      RandomAccessIterator last,
      std::uint8_t max_bits,
      Compare comp);  //  unary comparison function

  template<typename Compare>
  static std::vector<std::uint64_t> LongestSubsequence(
      std::vector<Match>::const_iterator first,
      std::vector<Match>::const_iterator last,
      Compare comp);  // binary comparison function



  struct KmerCountKV {
    std::uint64_t key;
    std::size_t   cnt;
  };
  std::vector<KmerCountKV> kmer_counts_vec_; 
  std::uint32_t k_; 
  std::uint32_t w_;
  std::uint32_t bandwidth_;
  std::uint32_t chain_;
  std::uint32_t matches_;
  std::uint64_t gap_;
  std::uint32_t occurrence_;
  std::vector<Index> index_;
  // Per-read minimizer sketches, indexed by sequence->id. Populated by
  // SketchAndMinimizeFastK, consumed by BuildIndexFromStored and Map.
  std::vector<std::vector<Kmer>> read_minimizers_;
  // per read, 2-bit count class of each k-mer position (KeepCountClasses)
  std::vector<std::vector<std::uint8_t>> read_classes_;
  // count classes spilled to classes_path_ (SpillCountClasses): per read, its
  // offset in the file (kNotSpilled if in memory or none) and size
  static constexpr std::uint64_t kNotSpilled = ~0ULL;
  int classes_fd_ = -1;
  std::string classes_path_;
  std::vector<std::uint64_t> class_offsets_;
  std::vector<std::uint32_t> class_sizes_;
  std::uint64_t classes_end_ = 0;  // next free offset (atomic builtins)
  // a read's count classes, from memory or the spill file; nullptr if none
  const std::vector<std::uint8_t>* ReadClasses(std::uint32_t id) const;
  std::shared_ptr<thread_pool::ThreadPool> thread_pool_;
  std::uint32_t het_peak_ = 25;
  std::uint32_t het_std_;  // peak of heterogeneity in the minimizer index
  std::uint32_t hom_peak_;
  std::uint32_t hom_std_ = 25;
  std::uint32_t err_peak_ = 2;
  std::uint32_t cov_ = 0;
  std::unordered_map<std::uint64_t, std::size_t> kmer_counts_;
  double fraction_ = 1;
  bool use_minimizers_ = false;
  Kmer_Table *fastk_kmer_table_ = nullptr;
  Histogram *fastk_histogram_ = nullptr;
  const KmerCounter* internal_counter_ = nullptr;
  std::uint32_t anchor_max_occurrence_ = 0;
  // minimizers occurring once, left out of the index by BuildIndexFromCounts
  std::uint64_t num_singletons_ = 0;
  std::string fastk_counts_;
  float diploid_coverage_;
  float haploid_coverage_ratio_;
  std::uint32_t max_kmer_count_;
  // alongside existing occurrence_ member
  std::uint32_t occurrence_rep_ = std::numeric_limits<std::uint32_t>::max();
  std::uint32_t max_rep_hits_;
  // parameters used by MapRepetitive / ChainRepetitive
  std::uint32_t repetitive_bandwidth_;
  std::uint32_t repetitive_chain_;
  std::uint32_t repetitive_matches_;
  std::uint64_t repetitive_gap_;
  std::uint32_t repetitive_n_hits_;
};

}  // namespace ram

#endif  // RAM_MINIMIZER_ENGINE_HPP_
