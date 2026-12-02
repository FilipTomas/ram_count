// Copyright (c) 2020 Robert Vaser

#include "ram/minimizer_engine.hpp"

#include <atomic>
#include <functional>
#include "ram/gmm.hpp"
#include "ram/fastk_shim.h"
//#include "ram/read_rec.hpp"
#include <algorithm>
#include <deque>
#include <stdexcept>
#include <iostream>
#include <unordered_map>
#include <map>
#include <fstream>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <unistd.h>


namespace ram {

static const std::size_t SHARDS = 128;

struct GlobalShard {
  std::mutex m;
  std::unordered_map<std::uint64_t, std::uint64_t> counts;
  GlobalShard() {
    counts.max_load_factor(0.7f);
    counts.reserve(1u << 18); // tweak based on dataset
  }
};

MinimizerEngine::MinimizerEngine(
    std::shared_ptr<thread_pool::ThreadPool> thread_pool,
    std::uint32_t k,
    std::uint32_t w,
    std::uint32_t bandwidth,
    std::uint32_t chain,
    std::uint32_t matches,
    std::uint32_t gap,
    double fraction,
    std::uint32_t cov,
    float haploid_coverage_ratio,
    std::string fastk_count_path,
    bool use_minimizers,
    std::uint32_t max_kmer_count,
    std::uint32_t max_rep_hits,
    std::uint32_t repetitive_bandwidth,
    std::uint32_t repetitive_chain,
    std::uint32_t repetitive_matches,
    std::uint32_t repetitive_gap,
    std::uint32_t repetitive_n_hits)
  : k_(std::min<std::uint32_t>(std::max(k, 1U), 62U))
  , w_(w)
  , bandwidth_(bandwidth)
  , chain_(chain)
  , matches_(matches)
  , gap_(gap)
  , occurrence_(-1)
  , index_(1U << std::min<std::uint32_t>(14U, 2 * k_))
  , thread_pool_(thread_pool ? thread_pool
                             : std::make_shared<thread_pool::ThreadPool>(1))
  , fraction_(fraction)
  , cov_(cov)
  , haploid_coverage_ratio_(haploid_coverage_ratio)
  , fastk_counts_(fastk_count_path)
  , use_minimizers_(use_minimizers)
  , max_kmer_count_(max_kmer_count)
  , max_rep_hits_(max_rep_hits)
  , repetitive_bandwidth_(repetitive_bandwidth)
  , repetitive_chain_(repetitive_chain)
  , repetitive_matches_(repetitive_matches)
  , repetitive_gap_(repetitive_gap)
  , repetitive_n_hits_(repetitive_n_hits)
{}

std::size_t MinimizerEngine::Index::Home(std::uint64_t key) const {
  // splitmix64 finalizer of the key without its low (once) bit
  std::uint64_t x = key >> 1;
  x ^= x >> 30;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 27;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 31;
  return static_cast<std::size_t>(
      (static_cast<__uint128_t>(x) * keys_.size()) >> 64);
}

std::size_t MinimizerEngine::Index::Slot(std::uint64_t value) const {
  if (keys_.empty()) {
    return npos;
  }
  const std::uint64_t key = value << 1;
  for (std::size_t i = Home(key); keys_[i] != kEmpty;) {
    if ((keys_[i] | 1) == (key | 1)) {
      return i;
    }
    if (++i == keys_.size()) {
      i = 0;
    }
  }
  return npos;
}

std::uint32_t MinimizerEngine::Index::Find(
    std::uint64_t value,
    const std::uint64_t** dst) const {
  const std::size_t i = Slot(value);
  if (i == npos) {
    return 0;
  }
  if (keys_[i] & 1) {
    *dst = &payloads_[i];
    return 1;
  }
  *dst = &(origins[payloads_[i] >> 32]);
  return static_cast<std::uint32_t>(payloads_[i]);
}

std::uint32_t MinimizerEngine::Index::FindPart(
    std::uint64_t value,
    const std::uint64_t** dst,
    std::uint32_t* in_part,
    std::uint32_t* before) const {
  const std::size_t i = Slot(value);
  if (i == npos) {
    *in_part = *before = 0;
    return 0;
  }
  if (keys_[i] & 1) {
    *dst = &payloads_[i];
    *in_part = 1;
    *before = 0;
    return 1;
  }
  const std::uint32_t n = static_cast<std::uint32_t>(payloads_[i]);
  if (part_n.empty()) {
    *dst = &(origins[payloads_[i] >> 32]);
    *in_part = n;
    *before = 0;
    return n;
  }
  *in_part = part_n[i];
  *before = part_before[i];
  *dst = *in_part ? &(origins[payloads_[i] >> 32]) : nullptr;
  return n;
}

void MinimizerEngine::Index::Clear() {
  std::vector<std::uint64_t>().swap(origins);
  std::vector<std::uint64_t>().swap(keys_);
  std::vector<std::uint64_t>().swap(payloads_);
  std::vector<std::uint32_t>().swap(part_n);
  std::vector<std::uint32_t>().swap(part_before);
  size_ = 0;
}

void MinimizerEngine::Index::Reserve(std::size_t num_keys) {
  // at most 3/4 full
  const std::size_t capacity = num_keys * 4 / 3 + 1;
  if (capacity <= keys_.size()) {
    return;
  }
  std::vector<std::uint64_t> keys(capacity, kEmpty);
  std::vector<std::uint64_t> payloads(capacity, 0);
  keys.swap(keys_);
  payloads.swap(payloads_);
  for (std::size_t i = 0; i < keys.size(); ++i) {
    if (keys[i] != kEmpty) {
      std::size_t j = Home(keys[i]);
      while (keys_[j] != kEmpty) {
        if (++j == keys_.size()) {
          j = 0;
        }
      }
      keys_[j] = keys[i];
      payloads_[j] = payloads[i];
    }
  }
}

void MinimizerEngine::Index::Insert(std::uint64_t key, std::uint64_t payload) {
  if (key == kEmpty) {
    return;  // the one key colliding with the free mark (p = 2^-63)
  }
  if ((size_ + 1) * 4 > keys_.size() * 3) {
    Reserve(std::max<std::size_t>(1024, 2 * (size_ + 1)));
  }
  std::size_t i = Home(key);
  while (keys_[i] != kEmpty) {
    if (++i == keys_.size()) {
      i = 0;
    }
  }
  keys_[i] = key;
  payloads_[i] = payload;
  ++size_;
}

void MinimizerEngine::InitShards(std::size_t shard_pow2) {
  // enforce power-of-two; fallback to 128
  if ((shard_pow2 & (shard_pow2 - 1)) != 0) shard_pow2 = 128;

  shards_.clear();
  shards_.resize(shard_pow2);  // OK for deque (won't try to move mutex)

  for (std::size_t i = 0; i < shards_.size(); ++i) {
    shards_[i].counts.max_load_factor(0.7f);
    shards_[i].counts.reserve(1u << 18); // tune to dataset
  }
}

void MinimizerEngine::FreezeShardsToVectors() {
  for (std::size_t i = 0; i < shards_.size(); ++i) {
    GlobalShard& sh = shards_[i];
    sh.frozen.clear();
    sh.frozen.reserve(sh.counts.size());
    for (auto it = sh.counts.begin(); it != sh.counts.end(); ++it) {
      sh.frozen.emplace_back(it->first, static_cast<std::size_t>(it->second));
    }
    std::sort(sh.frozen.begin(), sh.frozen.end(),
              [](const std::pair<std::uint64_t,std::size_t>& a,
                 const std::pair<std::uint64_t,std::size_t>& b){ return a.first < b.first; });
    sh.counts.clear();
    sh.counts.rehash(0);
  }
}

float MinimizerEngine::FastKmerCount(std::uint64_t key) const {
  if (shards_.empty()) return 0u;
  const std::size_t idx = static_cast<std::size_t>(key) & (shards_.size() - 1);
  const auto& vec = shards_[idx].frozen;
  auto it = std::lower_bound(vec.begin(), vec.end(), key,
    [](const std::pair<std::uint64_t,std::size_t>& a, std::uint64_t k){ return a.first < k; });
  return (it != vec.end() && it->first == key) ? it->second : 0.0;
}


void MinimizerEngine::Minimize(
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last,
    bool minhash) {

  for (auto& it : index_) {
    it.Clear();
  }
  num_singletons_ = 0;

  std::cerr << "[ram::MinimizerEngine::Minimize] constructing minimizer index..."
            << std::endl;
  if (first >= last) {
    return;
  }
  std::unordered_map<std::uint64_t, std::size_t> kmer_counts;
  std::vector<std::vector<Kmer>> minimizers(index_.size());
  {
    std::uint64_t mask = index_.size() - 1;
    if(fastk_counts_ != ""){
      std::cerr << "[ram::] minimizing using FastK counts" << std::endl;
      while (first != last) {
        std::size_t batch_size = 0;
        std::vector<std::future<std::vector<Kmer>>> futures;
        for (; first != last && batch_size < 50000000; ++first) {
          batch_size += (*first)->inflated_len;
          futures.emplace_back(thread_pool_->Submit(
              [&] (decltype(first) it) -> std::vector<Kmer> {
                return MinimizeFastK(*it);
              },
              first));
        }
        for (auto& it : futures) {
          for (const auto& jt : it.get()) {
    //        ++kmer_counts[jt.value];
            auto& m = minimizers[jt.value & mask];
            if (m.capacity() == m.size()) {
              m.reserve(m.capacity() * 1.5);
            }
            m.emplace_back(jt);
          }
        }
      }
    } else {
      while (first != last) {
        std::size_t batch_size = 0;
        std::vector<std::future<std::vector<Kmer>>> futures;
        for (; first != last && batch_size < 50000000; ++first) {
          batch_size += (*first)->inflated_len;
          futures.emplace_back(thread_pool_->Submit(
              [&] (decltype(first) it) -> std::vector<Kmer> {
                return MinimizeByCount(*it);
              },
              first));
        }
        for (auto& it : futures) {
          for (const auto& jt : it.get()) {
       //     ++kmer_counts[jt.value];
            auto& m = minimizers[jt.value & mask];
            if (m.capacity() == m.size()) {
              m.reserve(m.capacity() * 1.5);
            }
            m.emplace_back(jt);
          }
        }
      }
    }
  }

  // auto set_top2 = [&] (std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
  //     key &= ~ (3ULL << 62);                  // clear bits 63-62
  //     key |= (std::uint64_t(pattern & 3)      // keep only 2 bits
  //             << 62);                         // move into bit-63/62 slots
  //     return key;
  // };


  //   std::ofstream minimizer_file("minimizer_counts.txt");
  //   for(const auto& it : kmer_counts){
  //       std::uint64_t stored_key = set_top2(it.first,0);
  //       minimizer_file << stored_key << "\t" << it.second << std::endl;
  //     }
  //   minimizer_file.close();
  //   exit(0);

  FinalizeIndex(minimizers);
}

void MinimizerEngine::FinalizeIndex(std::vector<std::vector<Kmer>>& minimizers) {
  {
    std::vector<std::future<std::pair<std::size_t, std::size_t>>> futures;
    for (std::uint32_t i = 0; i < minimizers.size(); ++i) {
      futures.emplace_back(thread_pool_->Submit(
          [&] (std::uint32_t i) -> std::pair<std::size_t, std::size_t> {
            if (minimizers[i].empty()) {
              return std::make_pair(0, 0);
            }

            // all 64 bits: values are hashes with the count class on top, so
            // sorting only the low 2k bits could split a value's run
            RadixSort(
                minimizers[i].begin(),
                minimizers[i].end(),
                64,
                Kmer::SortByValue);

            minimizers[i].emplace_back(-1, -1);  // stop dummy

            std::size_t num_origins = 0;
            std::size_t num_keys = 0;

            for (std::uint64_t j = 1, c = 1; j < minimizers[i].size(); ++j, ++c) {  // NOLINT
              if (minimizers[i][j - 1].value != minimizers[i][j].value) {
                if (c > 1) {
                  num_origins += c;
                }
                ++num_keys;
                c = 0;
              }
            }

            return std::make_pair(num_origins, num_keys);
          },
          i));
    }
    for (std::uint32_t i = 0; i < minimizers.size(); ++i) {
      auto num_entries = futures[i].get();
      if (minimizers[i].empty()) {
        continue;
      }

      index_[i].origins.reserve(num_entries.first);
      index_[i].Reserve(num_entries.second);

      for (std::uint64_t j = 1, c = 1; j < minimizers[i].size(); ++j, ++c) {
        if (minimizers[i][j - 1].value != minimizers[i][j].value) {
          if (c == 1) {
            index_[i].Insert(
                minimizers[i][j - 1].value << 1 | 1,
                minimizers[i][j - 1].origin);
          } else {
            index_[i].Insert(
                minimizers[i][j - 1].value << 1,
                index_[i].origins.size() << 32 | c);
            for (std::uint64_t k = j - c; k < j; ++k) {
              index_[i].origins.emplace_back(minimizers[i][k].origin);
            }
          }
          c = 0;
        }
      }

      std::vector<Kmer>().swap(minimizers[i]);
    }
  }
}

void MinimizerEngine::InitReadStore(std::size_t num_sequences) {
  read_minimizers_.assign(num_sequences, std::vector<Kmer>{});
}

void MinimizerEngine::KeepCountClasses(std::size_t num_sequences) {
  read_classes_.assign(num_sequences, std::vector<std::uint8_t>{});
}

void MinimizerEngine::ClearCountClasses() {
  std::vector<std::vector<std::uint8_t>>().swap(read_classes_);
  if (classes_fd_ >= 0) {
    ::close(classes_fd_);
    ::unlink(classes_path_.c_str());
    classes_fd_ = -1;
  }
  std::vector<std::uint64_t>().swap(class_offsets_);
  std::vector<std::uint32_t>().swap(class_sizes_);
  classes_end_ = 0;
}

void MinimizerEngine::SpillCountClasses(const std::string& path) {
  classes_path_ = path;
  classes_fd_ = ::open(path.c_str(), O_CREAT | O_RDWR | O_TRUNC, 0644);
  if (classes_fd_ < 0) {
    throw std::runtime_error("[ram::] cannot create " + path + ": " + std::strerror(errno));
  }
  class_offsets_.assign(read_classes_.size(), std::uint64_t{kNotSpilled});
  class_sizes_.assign(read_classes_.size(), 0);
  classes_end_ = 0;
}

void MinimizerEngine::SpillReadClasses(std::uint32_t id) {
  if (classes_fd_ < 0 || id >= read_classes_.size() || read_classes_[id].empty()) {
    return;
  }
  auto& c = read_classes_[id];
  const std::uint64_t at = __atomic_fetch_add(&classes_end_, c.size(), __ATOMIC_RELAXED);
  for (std::size_t done = 0; done < c.size();) {
    const ssize_t n = ::pwrite(classes_fd_, c.data() + done, c.size() - done, at + done);
    if (n < 0 && errno == EINTR) {
      continue;
    }
    if (n <= 0) {
      throw std::runtime_error("[ram::] cannot write count classes to " + classes_path_ +
                               ": " + std::strerror(errno));
    }
    done += static_cast<std::size_t>(n);
  }
  class_offsets_[id] = at;
  class_sizes_[id] = static_cast<std::uint32_t>(c.size());
  std::vector<std::uint8_t>().swap(c);
}

const std::vector<std::uint8_t>* MinimizerEngine::ReadClasses(std::uint32_t id) const {
  if (id >= read_classes_.size()) {
    return nullptr;
  }
  if (!read_classes_[id].empty()) {
    return &read_classes_[id];
  }
  if (classes_fd_ < 0 || class_offsets_[id] == kNotSpilled) {
    return nullptr;
  }
  thread_local std::vector<std::uint8_t> buffer;
  buffer.resize(class_sizes_[id]);
  for (std::size_t done = 0; done < buffer.size();) {
    const ssize_t n = ::pread(classes_fd_, buffer.data() + done, buffer.size() - done,
                              class_offsets_[id] + done);
    if (n < 0 && errno == EINTR) {
      continue;
    }
    if (n <= 0) {
      throw std::runtime_error("[ram::] cannot read count classes from " + classes_path_ +
                               ": " + std::strerror(errno));
    }
    done += static_cast<std::size_t>(n);
  }
  return &buffer;
}

MinimizerEngine::MemoryUsage MinimizerEngine::GetMemoryUsage() const {
  MemoryUsage m;
  for (const auto& it : index_) {
    m.index_table += it.table_bytes();
    m.index_origins += it.origins.capacity() * sizeof(std::uint64_t);
  }
  m.read_minimizers = read_minimizers_.capacity() * sizeof(read_minimizers_[0]);
  for (const auto& it : read_minimizers_) {
    m.read_minimizers += it.capacity() * sizeof(Kmer);
  }
  m.count_classes = read_classes_.capacity() * sizeof(read_classes_[0]) +
                    class_offsets_.capacity() * sizeof(std::uint64_t) +
                    class_sizes_.capacity() * sizeof(std::uint32_t);
  for (const auto& it : read_classes_) {
    m.count_classes += it.capacity();
  }
  // unordered_map: one node (pair + next pointer + hash) per entry, plus buckets
  m.kmer_counts = kmer_counts_vec_.capacity() * sizeof(KmerCountKV) +
                  kmer_counts_.size() * (sizeof(std::pair<std::uint64_t, std::size_t>) + 16) +
                  kmer_counts_.bucket_count() * sizeof(void*);
  return m;
}

void MinimizerEngine::ClearReadStore() {
  std::vector<std::vector<Kmer>>().swap(read_minimizers_);
}

void MinimizerEngine::FreeReadStoreRange(
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last) {
  for (auto it = first; it != last; ++it) {
    const std::uint32_t id = (*it)->id;
    if (id < read_minimizers_.size()) {
      std::vector<Kmer>().swap(read_minimizers_[id]);
    }
  }
}

void MinimizerEngine::BuildIndexFromCounts(
    const KmerCounter& counts,
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last) {
  for (auto& it : index_) {
    it.Clear();
  }
  num_singletons_ = 0;

  std::cerr << "[ram::MinimizerEngine::BuildIndexFromCounts] building minimizer "
               "index from counts..."
            << std::endl;
  if (first >= last) {
    return;
  }

  const std::uint64_t mask = index_.size() - 1;
  auto run = [&](std::size_t n, const std::function<void(std::size_t)>& f) {
    if (thread_pool_ == nullptr) {
      for (std::size_t i = 0; i < n; ++i) f(i);
      return;
    }
    std::vector<std::future<void>> futures;
    futures.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
      futures.emplace_back(thread_pool_->Submit(f, i));
    }
    for (const auto& it : futures) it.wait();
  };

  // (key, count) of every minimizer seen at least twice, bucketed by index
  // shard: count the buckets, then fill them through atomic offsets
  std::vector<std::uint64_t> bucket_size(index_.size(), 0);
  run(counts.num_shards(), [&](std::size_t shard) {
    counts.ForEachInShard(shard, [&](std::uint64_t, std::uint64_t key, std::uint32_t) {
      __atomic_fetch_add(&bucket_size[(key >> 1) & mask], 1ULL, __ATOMIC_RELAXED);
    });
  });
  std::vector<std::vector<std::pair<std::uint64_t, std::uint32_t>>> buckets(index_.size());
  for (std::size_t i = 0; i < index_.size(); ++i) {
    buckets[i].resize(bucket_size[i]);
    bucket_size[i] = 0;
  }
  run(counts.num_shards(), [&](std::size_t shard) {
    counts.ForEachInShard(shard, [&](std::uint64_t, std::uint64_t key, std::uint32_t count) {
      const std::size_t b = (key >> 1) & mask;
      const std::uint64_t at =
          __atomic_fetch_add(&bucket_size[b], 1ULL, __ATOMIC_RELAXED);
      buckets[b][at] = std::make_pair(key, count);
    });
  });

  // per shard, in key order (deterministic layout): reserve each value's
  // origins; caps[i][slot] is how many origins value's range holds
  std::vector<std::vector<std::uint32_t>> caps(index_.size());
  run(index_.size(), [&](std::size_t i) {
    auto& bucket = buckets[i];
    std::sort(bucket.begin(), bucket.end());
    Index& index = index_[i];
    index.Reserve(bucket.size());
    std::uint64_t offset = 0;
    for (const auto& it : bucket) {
      index.Insert(it.first, offset << 32);
      offset += it.second;
    }
    index.origins.assign(offset, 0);
    caps[i].assign(index.capacity(), 0);
    for (const auto& it : bucket) {
      caps[i][index.Slot(it.first >> 1)] = it.second;
    }
    std::vector<std::pair<std::uint64_t, std::uint32_t>>().swap(bucket);
  });

  // minimize every read again and drop its origins into their ranges; the
  // low 32 payload bits count them as they arrive
  std::atomic<std::uint64_t> singletons{0};
  std::atomic<std::uint64_t> dropped{0};
  std::vector<std::pair<decltype(first), decltype(first)>> batches;
  for (auto it = first; it != last;) {
    auto begin = it;
    for (std::size_t bases = 0; it != last && bases < 50000000; ++it) {
      bases += (*it)->inflated_len;
    }
    batches.emplace_back(begin, it);
  }
  run(batches.size(), [&](std::size_t b) {
    std::uint64_t local_singletons = 0;
    std::uint64_t local_dropped = 0;
    for (auto it = batches[b].first; it != batches[b].second; ++it) {
      const auto sketch = fastk_counts_ != "" ? MinimizeFastK(*it) : MinimizeByCount(*it);
      for (const auto& kmer : sketch) {
        const std::size_t i = kmer.value & mask;
        Index& index = index_[i];
        const std::size_t slot = index.Slot(kmer.value);
        if (slot == Index::npos) {
          ++local_singletons;
          continue;
        }
        const std::uint64_t old =
            __atomic_fetch_add(&index.payload(slot), 1ULL, __ATOMIC_RELAXED);
        const std::uint32_t at = static_cast<std::uint32_t>(old);
        if (at < caps[i][slot]) {
          index.origins[(old >> 32) + at] = kmer.origin;
        } else {
          ++local_dropped;  // count undercounted by a bloom race
        }
      }
    }
    singletons += local_singletons;
    dropped += local_dropped;
  });

  // final counts, and each range in read order as Minimize() inserts them
  run(index_.size(), [&](std::size_t i) {
    Index& index = index_[i];
    for (std::size_t slot = 0; slot < index.capacity(); ++slot) {
      if (index.empty_slot(slot)) {
        continue;
      }
      std::uint64_t& payload = index.payload(slot);
      const std::uint64_t offset = payload >> 32;
      const std::uint32_t n = std::min<std::uint32_t>(
          static_cast<std::uint32_t>(payload), caps[i][slot]);
      payload = offset << 32 | n;
      std::sort(index.origins.begin() + offset, index.origins.begin() + offset + n);
    }
    std::vector<std::uint32_t>().swap(caps[i]);
  });

  num_singletons_ = singletons;
  std::cerr << "[ram::MinimizerEngine::BuildIndexFromCounts] "
            << num_singletons_ << " minimizers occurring once left out, "
            << dropped << " origins dropped" << std::endl;
}

// Runs f(0..n-1) on the pool (or inline without one) and waits.
static void RunParallel(const std::shared_ptr<thread_pool::ThreadPool>& pool,
                        std::size_t n, const std::function<void(std::size_t)>& f) {
  if (pool == nullptr) {
    for (std::size_t i = 0; i < n; ++i) f(i);
    return;
  }
  std::vector<std::future<void>> futures;
  futures.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    futures.emplace_back(pool->Submit(f, i));
  }
  for (const auto& it : futures) it.wait();
}

void MinimizerEngine::BuildIndexTable(const KmerCounter& counts) {
  for (auto& it : index_) {
    it.Clear();
  }
  num_singletons_ = 0;
  const std::uint64_t mask = index_.size() - 1;
  // (key, count) of every minimizer seen at least twice, bucketed by shard
  std::vector<std::uint64_t> bucket_size(index_.size(), 0);
  RunParallel(thread_pool_, counts.num_shards(), [&](std::size_t shard) {
    counts.ForEachInShard(shard, [&](std::uint64_t, std::uint64_t key, std::uint32_t) {
      __atomic_fetch_add(&bucket_size[(key >> 1) & mask], 1ULL, __ATOMIC_RELAXED);
    });
  });
  std::vector<std::vector<std::pair<std::uint64_t, std::uint32_t>>> buckets(index_.size());
  for (std::size_t i = 0; i < index_.size(); ++i) {
    buckets[i].resize(bucket_size[i]);
    bucket_size[i] = 0;
  }
  RunParallel(thread_pool_, counts.num_shards(), [&](std::size_t shard) {
    counts.ForEachInShard(shard, [&](std::uint64_t, std::uint64_t key, std::uint32_t count) {
      const std::size_t b = (key >> 1) & mask;
      const std::uint64_t at = __atomic_fetch_add(&bucket_size[b], 1ULL, __ATOMIC_RELAXED);
      buckets[b][at] = std::make_pair(key, count);
    });
  });
  // the payload holds the count over all reads; the offset into the current
  // part's origins goes in its high bits once a part is filled
  RunParallel(thread_pool_, index_.size(), [&](std::size_t i) {
    auto& bucket = buckets[i];
    std::sort(bucket.begin(), bucket.end());
    Index& index = index_[i];
    index.Reserve(bucket.size());
    for (const auto& it : bucket) {
      index.Insert(it.first, it.second);
    }
    index.part_n.assign(index.capacity(), 0);
    index.part_before.assign(index.capacity(), 0);
    std::vector<std::pair<std::uint64_t, std::uint32_t>>().swap(bucket);
  });
  std::cerr << "[ram::MinimizerEngine::BuildIndexTable] split index: "
            << counts.num_distinct() << " minimizers occurring more than once"
            << std::endl;
}

void MinimizerEngine::FillIndexPart(
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last) {
  const std::uint64_t mask = index_.size() - 1;
  // the previous part's origins count as before this one
  RunParallel(thread_pool_, index_.size(), [&](std::size_t i) {
    Index& index = index_[i];
    for (std::size_t slot = 0; slot < index.capacity(); ++slot) {
      index.part_before[slot] += index.part_n[slot];
      index.part_n[slot] = 0;
    }
    std::vector<std::uint64_t>().swap(index.origins);
  });
  std::vector<std::pair<decltype(first), decltype(first)>> batches;
  for (auto it = first; it != last;) {
    auto begin = it;
    for (std::size_t bases = 0; it != last && bases < 50000000; ++it) {
      bases += (*it)->inflated_len;
    }
    batches.emplace_back(begin, it);
  }
  auto sketch_of = [&](const std::unique_ptr<biosoup::NucleicAcid>& read) {
    return fastk_counts_ != "" ? MinimizeFastK(read) : MinimizeByCount(read);
  };
  // count this part's origins per value
  std::atomic<std::uint64_t> singletons{0};
  RunParallel(thread_pool_, batches.size(), [&](std::size_t b) {
    std::uint64_t local = 0;
    for (auto it = batches[b].first; it != batches[b].second; ++it) {
      for (const auto& kmer : sketch_of(*it)) {
        Index& index = index_[kmer.value & mask];
        const std::size_t slot = index.Slot(kmer.value);
        if (slot == Index::npos) {
          ++local;
          continue;
        }
        __atomic_fetch_add(&index.part_n[slot], 1U, __ATOMIC_RELAXED);
      }
    }
    singletons += local;
  });
  // offsets, then the counts again as fill cursors
  RunParallel(thread_pool_, index_.size(), [&](std::size_t i) {
    Index& index = index_[i];
    std::uint64_t offset = 0;
    for (std::size_t slot = 0; slot < index.capacity(); ++slot) {
      if (index.empty_slot(slot)) {
        continue;
      }
      std::uint64_t& payload = index.payload(slot);
      payload = offset << 32 | static_cast<std::uint32_t>(payload);
      offset += index.part_n[slot];
      index.part_n[slot] = 0;
    }
    index.origins.assign(offset, 0);
  });
  RunParallel(thread_pool_, batches.size(), [&](std::size_t b) {
    for (auto it = batches[b].first; it != batches[b].second; ++it) {
      for (const auto& kmer : sketch_of(*it)) {
        Index& index = index_[kmer.value & mask];
        const std::size_t slot = index.Slot(kmer.value);
        if (slot == Index::npos) {
          continue;
        }
        const std::uint32_t at =
            __atomic_fetch_add(&index.part_n[slot], 1U, __ATOMIC_RELAXED);
        index.origins[(index.payload(slot) >> 32) + at] = kmer.origin;
      }
    }
  });
  // each value's origins in read order, as the whole index holds them
  RunParallel(thread_pool_, index_.size(), [&](std::size_t i) {
    Index& index = index_[i];
    for (std::size_t slot = 0; slot < index.capacity(); ++slot) {
      if (index.empty_slot(slot) || index.part_n[slot] < 2) {
        continue;
      }
      const std::uint64_t offset = index.payload(slot) >> 32;
      std::sort(index.origins.begin() + offset,
                index.origins.begin() + offset + index.part_n[slot]);
    }
  });
  num_singletons_ += singletons;
}

void MinimizerEngine::ClearIndexPart() {
  for (auto& it : index_) {
    std::vector<std::uint64_t>().swap(it.origins);
  }
}

void MinimizerEngine::CountMinimizers(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    KmerCounter* counts) {
  for (const auto& it : StoredSketchOrMinimize(sequence)) {
    counts->AddKey(MinimizerKey(it.value));
  }
  if (sequence->id < read_minimizers_.size()) {
    std::vector<Kmer>().swap(read_minimizers_[sequence->id]);
  }
}

std::vector<MinimizerEngine::Kmer> MinimizerEngine::StoredSketchOrMinimize(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence) const {
  const std::uint32_t id = sequence->id;
  if (id < read_minimizers_.size() && !read_minimizers_[id].empty()) {
    return read_minimizers_[id];  // copy; caller appends a stop dummy
  }
  return MinimizeFastK(sequence);
}

void MinimizerEngine::BuildIndexFromStored(
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator first,
    std::vector<std::unique_ptr<biosoup::NucleicAcid>>::const_iterator last) {
  for (auto& it : index_) {
    it.Clear();
  }
  num_singletons_ = 0;

  std::cerr << "[ram::MinimizerEngine::BuildIndexFromStored] building minimizer "
               "index from stored sketches..."
            << std::endl;
  if (first >= last) {
    return;
  }

  std::vector<std::vector<Kmer>> minimizers(index_.size());
  const std::uint64_t mask = index_.size() - 1;
  for (auto it = first; it != last; ++it) {
    const std::uint32_t id = (*it)->id;
    if (id >= read_minimizers_.size()) {
      continue;
    }
    for (const auto& jt : read_minimizers_[id]) {
      auto& m = minimizers[jt.value & mask];
      if (m.capacity() == m.size()) {
        m.reserve(m.capacity() * 1.5);
      }
      m.emplace_back(jt);
    }
  }

  FinalizeIndex(minimizers);
}

void MinimizerEngine::KmerIdsInRegion(
    const biosoup::NucleicAcid& read,
    std::uint32_t first_pos,
    std::uint32_t last_pos,
    std::vector<std::uint64_t>& out) const {
  if (read.inflated_len < k_) {
    return;
  }
  const std::uint32_t max_pos = read.inflated_len - k_;  // last valid k-mer pos
  if (first_pos > max_pos) {
    return;
  }
  if (last_pos > max_pos) {
    last_pos = max_pos;
  }

  auto hash2 = [](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };
  auto set_top2 = [](std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
    key &= ~(3ULL << 62);
    key |= (static_cast<std::uint64_t>(pattern & 3) << 62);
    return key;
  };

  if (first_pos > last_pos) {
    return;
  }
  // one id per k-mer position, written in place
  const std::size_t base = out.size();
  out.resize(base + (last_pos - first_pos + 1));
  std::uint64_t* dst = out.data() + base;
  const std::uint32_t last_read_pos = last_pos + k_ - 1;

  if (k_ <= 32) {
    const std::uint64_t mask = (k_ < 32) ? ((1ULL << (2 * k_)) - 1ULL) : ~0ULL;
    const std::uint32_t shift = 2 * (k_ - 1);
    std::uint64_t kmer = 0;
    std::uint64_t rev_kmer = 0;
    for (std::uint32_t i = first_pos; i <= last_read_pos; ++i) {
      const std::uint64_t c = read.Code(i);
      kmer = ((kmer << 2) | c) & mask;
      rev_kmer = ((rev_kmer >> 2) | ((c ^ 3ULL) << shift)) & mask;
      // emit once the first full k-mer (at k-mer position first_pos) is built
      if (i + 1 >= first_pos + k_) {
        *dst++ = set_top2(hash2(0, kmer < rev_kmer ? kmer : rev_kmer), 0);
      }
    }
    return;
  }

  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;
  const std::uint64_t mask_hi = (1ULL << (2 * (k_ - 32))) - 1ULL;
  for (std::uint32_t i = first_pos; i <= last_read_pos; ++i) {
    const std::uint64_t c = read.Code(i);
    kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
    kmer_hi &= mask_hi;
    kmer_lo = ((kmer_lo << 2) | c);
    const std::uint64_t rc = c ^ 3ULL;
    rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3ULL) << 62);
    rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
    rev_kmer_hi &= mask_hi;

    // emit once the first full k-mer (at k-mer position first_pos) is built
    if (i + 1 >= first_pos + k_) {
      bool fwd_is_min = false;
      if (kmer_hi < rev_kmer_hi) {
        fwd_is_min = true;
      } else if (kmer_hi > rev_kmer_hi) {
        fwd_is_min = false;
      } else {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      }
      const std::uint64_t sel_hi = fwd_is_min ? kmer_hi : rev_kmer_hi;
      const std::uint64_t sel_lo = fwd_is_min ? kmer_lo : rev_kmer_lo;
      *dst++ = set_top2(hash2(sel_hi, sel_lo), 0);
    }
  }
}

void MinimizerEngine::Filter(double frequency) {
  if (frequency <= 0) {
    occurrence_ = -1;
    std::cerr << "[ram::] frequency threshold set to " << occurrence_ << '\n';
    return;
  }

  if(frequency >= 1.0){
    occurrence_ = frequency;
    std::cerr << "[ram::] frequency threshold set to " << occurrence_ << '\n';
    return;
  } else {
    // hist[c] = number of distinct minimizers occurring c times (capped)
    const std::size_t cap = 1U << 20;
    std::vector<std::uint64_t> hist(cap + 1, 0);
    hist[1] = num_singletons_;
    for (const auto& it : index_) {
      for (std::size_t i = 0; i < it.capacity(); ++i) {
        if (it.empty_slot(i)) {
          continue;
        }
        const std::uint64_t c = (it.key(i) & 1) ?
            1 : static_cast<std::uint32_t>(it.payload(i));
        ++hist[std::min<std::uint64_t>(c, cap)];
      }
    }
    std::uint64_t total = 0;
    for (const auto c : hist) {
      total += c;
    }
    if (total == 0) {
      occurrence_ = -1;
      std::cerr << "[ram::] frequency threshold set to " << occurrence_ << '\n';
      return;
    }
    // the value at index (1 - frequency) * total of the sorted occurrences
    const std::uint64_t rank = (1 - frequency) * total;
    std::uint64_t seen = 0;
    std::size_t c = 0;
    for (; c < cap; ++c) {
      seen += hist[c];
      if (seen > rank) {
        break;
      }
    }
    occurrence_ = c + 1;
  }
  std::cerr << "[ram::] frequency threshold set to " << occurrence_ << '\n';
}


std::vector<biosoup::Overlap> MinimizerEngine::Map(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    bool avoid_equal,
    bool avoid_symmetric,
    bool minhash,
    std::vector<std::uint32_t>* filtered,
    std::vector<Anchors>* anchors) const {
  auto sketch = StoredSketchOrMinimize(sequence);
  if (sketch.empty()) {
    return std::vector<biosoup::Overlap>{};
  }

  std::vector<Match> matches;
  auto add_match = [&] (const Kmer& kmer, uint64_t origin) -> void {
    auto id = [] (std::uint64_t origin) -> std::uint32_t {
      return static_cast<std::uint32_t>(origin >> 32);
    };
    auto position = [] (std::uint64_t origin) -> std::uint32_t {
      return static_cast<std::uint32_t>(origin) >> 1;
    };
    auto strand = [] (std::uint64_t origin) -> bool {
      return origin & 1;
    };

    if (avoid_equal && sequence->id == id(origin)) {
      return;
    }
    if (avoid_symmetric && sequence->id > id(origin)) {
      return;
    }

    std::uint64_t rhs_id = id(origin);
    std::uint64_t strand_ = kmer.strand() == strand(origin);
    std::uint64_t lhs_pos = kmer.position();
    std::uint64_t rhs_pos = position(origin);
    std::uint64_t diagonal = !strand_ ?
        rhs_pos + lhs_pos :
        rhs_pos - lhs_pos + (3ULL << 30);

    matches.emplace_back(
        (((rhs_id << 1) | strand_) << 32) | diagonal,
        (lhs_pos << 32) | rhs_pos);
  };

  struct Hit {
    const Kmer* kmer;
    std::uint32_t n;
    const uint64_t* origins;

    Hit(const Kmer* kmer, std::uint32_t n, const uint64_t* origins)
        : kmer(kmer),
          n(n),
          origins(origins) {}

    bool operator<(const Hit& other) const {
      return n < other.n;
    }
  };
  std::vector<Hit> filtered_hits;

  std::uint64_t mask = index_.size() - 1;
  std::uint32_t prev = 0;

  sketch.emplace_back(-1, sequence->inflated_len << 1);  // stop dummy

  std::vector<std::uint32_t> repetitive;  // lhs positions kept out of anchors

  for (const auto& kmer : sketch) {
    std::uint32_t i = kmer.value & mask;
    const uint64_t* origins = nullptr;
    std::uint32_t in_part = 0, before = 0;
    auto n = index_[i].FindPart(kmer.value, &origins, &in_part, &before);
    if (anchors && anchor_max_occurrence_ && n > anchor_max_occurrence_) {
      repetitive.emplace_back(kmer.position());
    }

  //  std::uint8_t cls = static_cast<std::uint8_t>(kmer.value >> 62);

    if (n > occurrence_) {
        // if (cls == 2) {
        //     // repetitive minimizer above normal threshold:
        //     // allow through but cap hits to avoid combinatorial explosion
        //     std::uint32_t capped = std::min(n, max_rep_hits_);
        //     for (std::uint32_t j = 0; j < capped; ++j, ++origins) {
        //         add_match(kmer, *origins);
        //     }
        // } else {
            // normal high-frequency minimizer: discard as before
            filtered_hits.emplace_back(&kmer, n, origins);
            if (filtered) {
                filtered->emplace_back(kmer.position());
            }
       // }
        continue;
    }

    filtered_hits.clear();
    prev = kmer.position();

    for (std::uint32_t j = 0; j < in_part; ++j, ++origins) {
        add_match(kmer, *origins);
    }
/*    if (n > occurrence_) {
      filtered_hits.emplace_back(&kmer, n, origins);
      if (filtered) {
        filtered->emplace_back(kmer.position());
      }
      continue;
    }

    // std::size_t rescuees = std::min(
    //     static_cast<std::size_t>(kmer.position() - prev) / bandwidth_,
    //     filtered_hits.size());
    // if (rescuees) {
    //   std::partial_sort(
    //       filtered_hits.begin(),
    //       filtered_hits.begin() + rescuees,
    //       filtered_hits.end());
    //   for (auto it = filtered_hits.begin(); rescuees; rescuees--, ++it) {
    //     for (; it->n; it->n--, ++it->origins) {
    //       add_match(*it->kmer, *it->origins);
    //     }
    //   }
    // }

    filtered_hits.clear();
    prev = kmer.position();

    for (; n; n--, ++origins) {
      add_match(kmer, *origins);
    }*/
  }

  std::sort(repetitive.begin(), repetitive.end());
  return Chain(sequence->id, std::move(matches), anchors, &repetitive);
}

std::vector<biosoup::Overlap> MinimizerEngine::Map(
    const std::unique_ptr<biosoup::NucleicAcid>& lhs,
    const std::unique_ptr<biosoup::NucleicAcid>& rhs,
    bool minhash) const {

  auto lhs_sketch = MinimizeByCount(lhs);
  if (lhs_sketch.empty()) {
    return std::vector<biosoup::Overlap>{};
  }

  auto rhs_sketch = MinimizeByCount(rhs);
  if (rhs_sketch.empty()) {
    return std::vector<biosoup::Overlap>{};
  }

  RadixSort(lhs_sketch.begin(), lhs_sketch.end(), k_ * 2, Kmer::SortByValue);
  RadixSort(rhs_sketch.begin(), rhs_sketch.end(), k_ * 2, Kmer::SortByValue);

  std::uint64_t rhs_id = rhs->id;

  std::vector<Match> matches;
  for (std::uint32_t i = 0, j = 0; i < lhs_sketch.size(); ++i) {
    while (j < rhs_sketch.size()) {
      if (lhs_sketch[i].value < rhs_sketch[j].value) {
        break;
      } else if (lhs_sketch[i].value == rhs_sketch[j].value) {
        for (std::uint32_t k = j; k < rhs_sketch.size(); ++k) {
          if (lhs_sketch[i].value != rhs_sketch[k].value) {
            break;
          }

          std::uint64_t strand =
              (lhs_sketch[i].strand() & 1) == (rhs_sketch[k].strand() & 1);
          std::uint64_t lhs_pos = lhs_sketch[i].position();
          std::uint64_t rhs_pos = rhs_sketch[k].position();
          std::uint64_t diagonal = !strand ?
              rhs_pos + lhs_pos :
              rhs_pos - lhs_pos + (3ULL << 30);

          matches.emplace_back(
              (((rhs_id << 1) | strand) << 32) | diagonal,
              (lhs_pos << 32) | rhs_pos);
        }
        break;
      } else {
        ++j;
      }
    }
  }

  return Chain(lhs->id, std::move(matches));
}

std::vector<biosoup::Overlap> MinimizerEngine::Chain(
    std::uint64_t lhs_id,
    std::vector<Match>&& matches,
    std::vector<Anchors>* anchors,
    const std::vector<std::uint32_t>* repetitive) const {
  RadixSort(matches.begin(), matches.end(), 64, Match::SortByGroup);
  matches.emplace_back(-1, -1);  // stop dummy

  std::vector<std::pair<std::uint64_t, std::uint64_t>> intervals;
  for (std::uint64_t i = 1, j = 0; i < matches.size(); ++i) {  // NOLINT
    if (matches[i].group - matches[j].group > bandwidth_) {
      if (i - j >= 4) {
        if (!intervals.empty() && intervals.back().second > j) {  // extend
          intervals.back().second = i;
        } else {  // new
          intervals.emplace_back(j, i);
        }
      }
      ++j;
      while (j < i && matches[i].group - matches[j].group > bandwidth_) {
        ++j;
      }
    }
  }

  std::vector<biosoup::Overlap> dst;
  for (const auto& it : intervals) {
    std::uint64_t j = it.first;
    std::uint64_t i = it.second;

    if (i - j < chain_) {
      continue;
    }

    RadixSort(
        matches.begin() + j,
        matches.begin() + i,
        64,
        Match::SortByPositions);

    std::uint64_t strand = matches[j].strand();

    std::vector<std::uint64_t> indices;
    if (strand) {  // same strand
      indices = LongestSubsequence(  // increasing
          matches.begin() + j,
          matches.begin() + i,
          std::less<std::uint64_t>());
    } else {  // different strand
      indices = LongestSubsequence(  // decreasing
          matches.begin() + j,
          matches.begin() + i,
          std::greater<std::uint64_t>());
    }

    if (indices.size() < chain_) {
      continue;
    }

    indices.emplace_back(matches.size() - 1 - j);  // stop dummy from above
    for (std::uint64_t k = 1, l = 0; k < indices.size(); ++k) {
      if (matches[j + indices[k]].lhs_position() -
          matches[j + indices[k - 1]].lhs_position() > gap_) {
        if (k - l < chain_) {
          l = k;
          continue;
        }

        std::uint32_t lhs_matches = 0;
        std::uint32_t lhs_begin = 0;
        std::uint32_t lhs_end = 0;
        std::uint32_t rhs_matches = 0;
        std::uint32_t rhs_begin = 0;
        std::uint32_t rhs_end = 0;

        for (std::uint64_t m = l; m < k; ++m) {
          std::uint32_t lhs_pos = matches[j + indices[m]].lhs_position();
          if (lhs_pos > lhs_end) {
            lhs_matches += lhs_end - lhs_begin;
            lhs_begin = lhs_pos;
          }
          lhs_end = lhs_pos + k_;

          std::uint32_t rhs_pos = matches[j + indices[m]].rhs_position();
          rhs_pos = strand ? rhs_pos : (1U << 31) - (rhs_pos + k_ - 1);
          if (rhs_pos > rhs_end) {
            rhs_matches += rhs_end - rhs_begin;
            rhs_begin = rhs_pos;
          }
          rhs_end = rhs_pos + k_;
        }
        lhs_matches += lhs_end - lhs_begin;
        rhs_matches += rhs_end - rhs_begin;
        if (std::min(lhs_matches, rhs_matches) < matches_) {
          l = k;
          continue;
        }

        dst.emplace_back(
            lhs_id,
            matches[j + indices[l]].lhs_position(),
            k_ + matches[j + indices[k - 1]].lhs_position(),
            matches[j].rhs_id(),
            strand ?
                matches[j + indices[l]].rhs_position() :
                matches[j + indices[k - 1]].rhs_position(),
            k_ + (strand ?
                matches[j + indices[k - 1]].rhs_position() :
                matches[j + indices[l]].rhs_position()),
            std::min(lhs_matches, rhs_matches),
            strand);

        if (anchors) {
          anchors->emplace_back();
          anchors->back().reserve(k - l);
          for (std::uint64_t m = l; m < k; ++m) {
            const std::uint32_t lhs_pos = matches[j + indices[m]].lhs_position();
            if (repetitive && std::binary_search(
                    repetitive->begin(), repetitive->end(), lhs_pos)) {
              continue;
            }
            anchors->back().emplace_back(
                lhs_pos, matches[j + indices[m]].rhs_position());
          }
        }

        l = k;
      }
    }
  }
  return dst;
}

std::vector<biosoup::Overlap> MinimizerEngine::MapRepetitive(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    bool avoid_equal,
    bool avoid_symmetric,
    bool minhash,
    std::vector<std::uint32_t>* filtered,
    std::vector<Anchors>* anchors) const {
  auto sketch = StoredSketchOrMinimize(sequence);
  if (sketch.empty()) {
    return std::vector<biosoup::Overlap>{};
  }

  std::vector<Match> matches;
  auto add_match = [&] (const Kmer& kmer, uint64_t origin) -> void {
    auto id = [] (std::uint64_t origin) -> std::uint32_t {
      return static_cast<std::uint32_t>(origin >> 32);
    };
    auto position = [] (std::uint64_t origin) -> std::uint32_t {
      return static_cast<std::uint32_t>(origin) >> 1;
    };
    auto strand = [] (std::uint64_t origin) -> bool {
      return origin & 1;
    };

    if (avoid_equal && sequence->id == id(origin)) {
      return;
    }
    if (avoid_symmetric && sequence->id > id(origin)) {
      return;
    }

    std::uint64_t rhs_id = id(origin);
    std::uint64_t strand_ = kmer.strand() == strand(origin);
    std::uint64_t lhs_pos = kmer.position();
    std::uint64_t rhs_pos = position(origin);
    std::uint64_t diagonal = !strand_ ?
        rhs_pos + lhs_pos :
        rhs_pos - lhs_pos + (3ULL << 30);

    matches.emplace_back(
        (((rhs_id << 1) | strand_) << 32) | diagonal,
        (lhs_pos << 32) | rhs_pos);
  };

  std::uint64_t mask = index_.size() - 1;

  sketch.emplace_back(-1, sequence->inflated_len << 1);  // stop dummy

  std::vector<std::uint32_t> repetitive;  // lhs positions kept out of anchors

  for (const auto& kmer : sketch) {
    std::uint32_t i = kmer.value & mask;
    const uint64_t* origins = nullptr;
    std::uint32_t in_part = 0, before = 0;
    auto n = index_[i].FindPart(kmer.value, &origins, &in_part, &before);
    if (anchors && anchor_max_occurrence_ && n > anchor_max_occurrence_) {
      repetitive.emplace_back(kmer.position());
    }

    if (n > occurrence_) {
      // cap all high-frequency k-mers; don't discard any: the first `capped`
      // origins over all reads, of which this part holds those past `before`
      std::uint32_t capped = std::min(n, repetitive_n_hits_);
      const std::uint32_t take =
          capped > before ? std::min(capped - before, in_part) : 0;
      for (std::uint32_t j = 0; j < take; ++j, ++origins) {
        add_match(kmer, *origins);
      }
      if (filtered) {
        filtered->emplace_back(kmer.position());
      }
      continue;
    }

    for (std::uint32_t j = 0; j < in_part; ++j, ++origins) {
      add_match(kmer, *origins);
    }
  }

  std::sort(repetitive.begin(), repetitive.end());
  return ChainRepetitive(sequence->id, std::move(matches), anchors, &repetitive);
}

std::vector<biosoup::Overlap> MinimizerEngine::ChainRepetitive(
    std::uint64_t lhs_id,
    std::vector<Match>&& matches,
    std::vector<Anchors>* anchors,
    const std::vector<std::uint32_t>* repetitive) const {
  RadixSort(matches.begin(), matches.end(), 64, Match::SortByGroup);
  matches.emplace_back(-1, -1);  // stop dummy

  std::vector<std::pair<std::uint64_t, std::uint64_t>> intervals;
  for (std::uint64_t i = 1, j = 0; i < matches.size(); ++i) {  // NOLINT
    if (matches[i].group - matches[j].group > repetitive_bandwidth_) {
      if (i - j >= 4) {
        if (!intervals.empty() && intervals.back().second > j) {  // extend
          intervals.back().second = i;
        } else {  // new
          intervals.emplace_back(j, i);
        }
      }
      ++j;
      while (j < i && matches[i].group - matches[j].group > repetitive_bandwidth_) {
        ++j;
      }
    }
  }

  std::vector<biosoup::Overlap> dst;
  for (const auto& it : intervals) {
    std::uint64_t j = it.first;
    std::uint64_t i = it.second;

    if (i - j < repetitive_chain_) {
      continue;
    }

    RadixSort(
        matches.begin() + j,
        matches.begin() + i,
        64,
        Match::SortByPositions);

    std::uint64_t strand = matches[j].strand();

    std::vector<std::uint64_t> indices;
    if (strand) {  // same strand
      indices = LongestSubsequence(
          matches.begin() + j,
          matches.begin() + i,
          std::less<std::uint64_t>());
    } else {  // different strand
      indices = LongestSubsequence(
          matches.begin() + j,
          matches.begin() + i,
          std::greater<std::uint64_t>());
    }

    if (indices.size() < repetitive_chain_) {
      continue;
    }

    indices.emplace_back(matches.size() - 1 - j);  // stop dummy from above
    for (std::uint64_t k = 1, l = 0; k < indices.size(); ++k) {
      if (matches[j + indices[k]].lhs_position() -
          matches[j + indices[k - 1]].lhs_position() > repetitive_gap_) {
        if (k - l < repetitive_chain_) {
          l = k;
          continue;
        }

        std::uint32_t lhs_matches = 0;
        std::uint32_t lhs_begin = 0;
        std::uint32_t lhs_end = 0;
        std::uint32_t rhs_matches = 0;
        std::uint32_t rhs_begin = 0;
        std::uint32_t rhs_end = 0;

        for (std::uint64_t m = l; m < k; ++m) {
          std::uint32_t lhs_pos = matches[j + indices[m]].lhs_position();
          if (lhs_pos > lhs_end) {
            lhs_matches += lhs_end - lhs_begin;
            lhs_begin = lhs_pos;
          }
          lhs_end = lhs_pos + k_;

          std::uint32_t rhs_pos = matches[j + indices[m]].rhs_position();
          rhs_pos = strand ? rhs_pos : (1U << 31) - (rhs_pos + k_ - 1);
          if (rhs_pos > rhs_end) {
            rhs_matches += rhs_end - rhs_begin;
            rhs_begin = rhs_pos;
          }
          rhs_end = rhs_pos + k_;
        }
        lhs_matches += lhs_end - lhs_begin;
        rhs_matches += rhs_end - rhs_begin;
        if (std::min(lhs_matches, rhs_matches) < repetitive_matches_) {
          l = k;
          continue;
        }

        dst.emplace_back(
            lhs_id,
            matches[j + indices[l]].lhs_position(),
            k_ + matches[j + indices[k - 1]].lhs_position(),
            matches[j].rhs_id(),
            strand ?
                matches[j + indices[l]].rhs_position() :
                matches[j + indices[k - 1]].rhs_position(),
            k_ + (strand ?
                matches[j + indices[k - 1]].rhs_position() :
                matches[j + indices[l]].rhs_position()),
            std::min(lhs_matches, rhs_matches),
            strand);

        if (anchors) {
          anchors->emplace_back();
          anchors->back().reserve(k - l);
          for (std::uint64_t m = l; m < k; ++m) {
            const std::uint32_t lhs_pos = matches[j + indices[m]].lhs_position();
            if (repetitive && std::binary_search(
                    repetitive->begin(), repetitive->end(), lhs_pos)) {
              continue;
            }
            anchors->back().emplace_back(
                lhs_pos, matches[j + indices[m]].rhs_position());
          }
        }

        l = k;
      }
    }
  }
  return dst;
}

static std::size_t get_nearest_height(const std::map<std::size_t, std::size_t>& hist,
                                      std::size_t key) {
  if (hist.empty()) return 0u;
  std::map<std::size_t, std::size_t>::const_iterator it = hist.lower_bound(key);
  if (it == hist.end()) {
    // nearest is the last element
    return hist.rbegin()->second;
  }
  if (it->first == key) return it->second;
  if (it == hist.begin()) {
    // nearest is the first element
    return it->second;
  }
  // choose nearest between it (first >= key) and prev
  std::map<std::size_t, std::size_t>::const_iterator prev = it; --prev;
  std::size_t d_hi = (it->first  > key) ? (it->first  - key) : (key - it->first);
  std::size_t d_lo = (key > prev->first) ? (key - prev->first) : (prev->first - key);
  return (d_lo <= d_hi) ? prev->second : it->second;
};


std::pair<std::size_t, std::size_t>
find_hist_peak_ignoring_low(const std::map<std::size_t, std::size_t>& hist,
                            std::size_t min_multiplicity /*=5*/,
                            std::size_t max_multiplicity /*=0*/) {
  if (hist.empty()) return std::make_pair(0u, 0u);

  std::map<std::size_t, std::size_t>::const_iterator it  = hist.lower_bound(min_multiplicity);
  std::map<std::size_t, std::size_t>::const_iterator end = hist.end();
  if (max_multiplicity > 0) {
    end = hist.upper_bound(max_multiplicity); // first key > max
  }
  if (it == end) return std::make_pair(0u, 0u);

  // 1) find max height within the allowed range
  std::size_t peak_depth  = 0;
  std::size_t peak_height = 0;
  for (; it != end; ++it) {
    if (it->second > peak_height) {
      peak_height = it->second;
      peak_depth  = it->first;
    }
  }
  return std::make_pair(peak_depth, peak_height);
}
/*
  // 2) probe at 1/2x and 2x depths (nearest existing bins)
  if (peak_depth > 0) {
    const std::size_t half_depth   = peak_depth / 2;              // floor
    const std::size_t double_depth = (peak_depth > (SIZE_MAX/2))  // guard overflow
                                     ? SIZE_MAX
                                     : (peak_depth * 2);

    // Respect provided min/max when comparing
    bool half_ok   = (half_depth   >= min_multiplicity) && ((max_multiplicity == 0) || (half_depth   <= max_multiplicity));
    bool double_ok = (double_depth >= min_multiplicity) && ((max_multiplicity == 0) || (double_depth <= max_multiplicity));

    std::size_t h_half   = half_ok   ? get_nearest_height(hist, half_depth)   : 0u;
    std::size_t h_double = double_ok ? get_nearest_height(hist, double_depth) : 0u;

    // If 2x side looks stronger than 1/2x, move the peak there
    if (double_ok && (h_double > h_half)) {
      // set to the *nearest* existing bin around 2x (already used by get_nearest_height)
      // pick the exact key of that nearest bin:
      // we need its key too; re-derive it with a small helper:

      // find nearest key (not just height)
      std::map<std::size_t, std::size_t>::const_iterator dit = hist.lower_bound(double_depth);
      std::size_t chosen_key = 0;
      if (dit == hist.end()) {
        chosen_key = hist.rbegin()->first;
      } else if (dit->first == double_depth) {
        chosen_key = dit->first;
      } else if (dit == hist.begin()) {
        chosen_key = dit->first;
      } else {
        std::map<std::size_t, std::size_t>::const_iterator prev = dit; --prev;
        std::size_t d_hi = (dit->first  > double_depth) ? (dit->first  - double_depth) : (double_depth - dit->first);
        std::size_t d_lo = (double_depth > prev->first) ? (double_depth - prev->first) : (prev->first - double_depth);
        chosen_key = (d_lo <= d_hi) ? prev->first : dit->first;
      }

      // update peak if chosen_key is still in allowed range
      if (chosen_key >= min_multiplicity && (max_multiplicity == 0 || chosen_key <= max_multiplicity)) {
        peak_depth  = chosen_key;
        peak_height = hist.find(chosen_key)->second;
      }
    }
  }

  return std::make_pair(peak_depth, peak_height);
};
*/

void MinimizerEngine::Count(
      std::vector<std::unique_ptr<ReadRec>>::const_iterator first,
      std::vector<std::unique_ptr<ReadRec>>::const_iterator last,
      float fraction,
      bool minhash) {
  if (first >= last) {
      return;
    }
  std::cerr << "[ram::] Counting k-mers to estimate coverage peaks...\n";

  std::unordered_map<std::uint64_t, std::size_t> kmer_counts;
  std::vector<std::vector<Kmer>> minimizers(index_.size());
  {
    std::uint64_t mask = index_.size() - 1;

    while (first != last) {
      std::size_t batch_size = 0;
      std::vector<std::future<void>> futures;
      for (; first != last && batch_size < 50000000; ++first) {
        batch_size += (*first)->seq->inflated_len;
        futures.emplace_back(thread_pool_->Submit(
            [&] (decltype(first) it) -> void {
              CountKmersAbove31(*it);
            },
            first));
      }
      for (auto& it : futures) {
       it.wait();
      }
    }
  }
  std::cerr << "[ram::] Finished counting k-mers.\n";

  // std::ofstream kmers_file("kmers.txt");
  // for (const auto& kv : kmer_counts){
  //   kmers_file << kv.first << "\t" << kv.second << std::endl;
  // };
  // kmers_file.close();

  // if(cov_ == 0){
  //   for (const auto& kv : kmer_counts) {
  //       ++hist[kv.second];          // kv.second is the multiplicity
  //   }


 // exit(0);
}

void MinimizerEngine::HistFastExact(
    std::vector<std::unique_ptr<ReadRec>>::const_iterator first,
    std::vector<std::unique_ptr<ReadRec>>::const_iterator last)
{
  if (first == last) return;

  std::cerr << "[ram::] Building k-mer histogram to estimate coverage peaks (fast exact)...\n";

  // ---- init shards_ (power-of-two) ----
  const std::size_t SHARD_COUNT = 128; // adjust (256/512) if you have many distinct k-mers
  shards_.clear();
  shards_.resize(SHARD_COUNT);
  for (std::size_t i = 0; i < shards_.size(); ++i) {
    shards_[i].counts.max_load_factor(0.7f);
    shards_[i].counts.reserve(1u << 18);
    shards_[i].frozen.clear();
  }

  using It = std::vector<std::unique_ptr<ReadRec>>::const_iterator;
  const std::ptrdiff_t Nreads = std::distance(first, last);

  // threads to use
  std::size_t T = 1;
  if (thread_pool_) {
    const unsigned hc = std::thread::hardware_concurrency();
    T = hc ? static_cast<std::size_t>(hc) : 1u;
  }
  const std::ptrdiff_t chunk = (Nreads + static_cast<std::ptrdiff_t>(T) - 1) / static_cast<std::ptrdiff_t>(T);

  // ---- parallel merge: per-thread local buffers -> shards_.counts ----
  std::vector<std::future<void>> futs;
  futs.reserve(T);

  for (std::size_t t = 0; t < T; ++t) {
    It b = first; std::advance(b, std::min<std::ptrdiff_t>(Nreads, static_cast<std::ptrdiff_t>(t) * chunk));
    It e = first; std::advance(e, std::min<std::ptrdiff_t>(Nreads, static_cast<std::ptrdiff_t>(t + 1) * chunk));
    if (b == e) break;

    futs.emplace_back(thread_pool_->Submit([this, b, e]() {
      const std::size_t S = this->shards_.size();
      // thread-local buffers: one vector per shard, store (key,val)
      std::vector<std::vector<std::pair<std::uint64_t,std::uint64_t>>> local(S);

      for (It it = b; it != e; ++it) {
        const ReadRec* r = it->get();
        if (!r) continue;
        for (std::unordered_map<std::uint64_t, std::uint64_t>::const_iterator kv = r->kmer_counts.begin();
             kv != r->kmer_counts.end(); ++kv) {
          const std::uint64_t key = kv->first;
          const std::uint64_t val = kv->second;
          const std::size_t idx = static_cast<std::size_t>(key) & (S - 1);
          local[idx].emplace_back(key, val);
        }
      }

      // flush each shard buffer with a single lock
      for (std::size_t idx = 0; idx < S; ++idx) {
        std::vector<std::pair<std::uint64_t,std::uint64_t>>& buf = local[idx];
        if (buf.empty()) continue;

        // combine duplicates in local buffer to reduce map ops
        std::sort(buf.begin(), buf.end(),
                  [](const std::pair<std::uint64_t,std::uint64_t>& a,
                     const std::pair<std::uint64_t,std::uint64_t>& b){ return a.first < b.first; });
        std::size_t w = 0;
        for (std::size_t i = 0; i < buf.size(); ) {
          const std::uint64_t k = buf[i].first;
          std::uint64_t sum = 0;
          do { sum += buf[i].second; ++i; } while (i < buf.size() && buf[i].first == k);
          buf[w++] = std::make_pair(k, sum);
        }
        buf.resize(w);

        GlobalShard& sh = this->shards_[idx];
        std::lock_guard<std::mutex> lk(sh.m);
        if (sh.counts.bucket_count() * sh.counts.max_load_factor() < sh.counts.size() + buf.size()) {
          sh.counts.reserve(sh.counts.size() + buf.size());
        }
        for (std::size_t i = 0; i < buf.size(); ++i) {
          sh.counts[buf[i].first] += buf[i].second;
        }
      }
    }));
  }
  for (std::size_t i = 0; i < futs.size(); ++i) futs[i].wait();

  std::cerr << "[ram::] Merged k-mer counts from all threads.\n";

  // ---- parallel freeze: counts -> frozen (sorted), then free hash ----
  {
    std::vector<std::future<void>> freeze_futs;
    freeze_futs.reserve(shards_.size());
    for (std::size_t i = 0; i < shards_.size(); ++i) {
      freeze_futs.emplace_back(thread_pool_->Submit([this, i]() {
        GlobalShard& sh = this->shards_[i];
        sh.frozen.clear();
        sh.frozen.reserve(sh.counts.size());
        for (std::unordered_map<std::uint64_t, std::uint64_t>::const_iterator it = sh.counts.begin();
             it != sh.counts.end(); ++it) {
          sh.frozen.emplace_back(it->first, static_cast<std::size_t>(it->second));
        }
        std::sort(sh.frozen.begin(), sh.frozen.end(),
                  [](const std::pair<std::uint64_t,std::size_t>& a,
                     const std::pair<std::uint64_t,std::size_t>& b){ return a.first < b.first; });
        sh.counts.clear();
        sh.counts.rehash(0);
      }));
    }
    for (std::size_t i = 0; i < freeze_futs.size(); ++i) freeze_futs[i].wait();
  }

  // ---- build histogram directly from frozen shards ----
  std::unordered_map<std::uint64_t, std::uint64_t> hist_u;
  {
    // rough reserve to reduce rehashing
    std::size_t approx_bins = 0;
    for (std::size_t i = 0; i < shards_.size(); ++i) approx_bins += shards_[i].frozen.size();
    hist_u.max_load_factor(0.7f);
    // bins are multiplicities; number of distinct multiplicities << number of keys,
    // so reserving too much is wasteful—leave default or a small number
    for (std::size_t i = 0; i < shards_.size(); ++i) {
      const std::vector<std::pair<std::uint64_t,std::size_t> >& fv = shards_[i].frozen;
      for (std::size_t j = 0; j < fv.size(); ++j) {
        ++hist_u[static_cast<std::uint64_t>(fv[j].second)];
      }
    }
  }

  // Convert to ordered map and find peaks
  std::map<std::uint64_t, std::uint64_t> final_hist(hist_u.begin(), hist_u.end());

  if (cov_ == 0) {
    std::cerr << "[ram::] Estimating coverage peaks.\n";
    std::pair<std::size_t, std::size_t> ph = find_hist_peak_ignoring_low(final_hist, 3, 100);
    hom_peak_ = ph.first;
    het_peak_ = hom_peak_ / 2;

    std::cerr << "[ram::] "
              << "hom peak ≈ " << hom_peak_
              << ", het peak ≈ " << het_peak_
              << '\n';
  } else {
    std::cerr << "[ram::] Using provided coverage to set peaks.\n";
    hom_peak_ = cov_ * 2;
    het_peak_ = cov_;
    std::cerr << "[ram::] "
              << "hom peak set to " << hom_peak_
              << ", het peak set to " << het_peak_
              << '\n';
  }
};



void MinimizerEngine::Hist(
  std::vector<std::unique_ptr<ReadRec>>::const_iterator first,
  std::vector<std::unique_ptr<ReadRec>>::const_iterator last,
  float fraction,
  std::uint64_t total_bases
){
    std::cerr << "[ram::] Building k-mer histogram to estimate coverage peaks...\n";
    std::unordered_map<std::uint64_t, std::uint64_t> global;
    global.reserve(total_bases);
    for (auto it = first; it != last; ++it) {
      const auto& m = (*it)->kmer_counts;
      for (const auto& kv : m) {
        global[kv.first] += kv.second;
      }
    }
    std::cerr << "[ram::] Merged k-mer counts from all threads.\n";

    // 2) Build histogram: multiplicity -> number of distinct k-mers
    std::map<std::uint64_t, std::uint64_t> hist;  // use 64-bit bins/values
    for (const auto& kv : global) {
      ++hist[kv.second];
    }

    for(auto it = hist.begin(); it != hist.end(); ++it){
      std::cout << it->first << "\t" << it->second << '\n';
    }
    exit(0);
    
    std::pair<std::size_t, std::size_t> ph = find_hist_peak_ignoring_low(hist, 3, 100);
    
    hom_peak_ = ph.first/fraction;
    het_peak_ = hom_peak_/2;

    std::cerr << "[ram::] "
              << "hom peak ≈ " << hom_peak_ 
              << ", het peak ≈ " << het_peak_ 
              << '\n';

}

std::vector<MinimizerEngine::Kmer> MinimizerEngine::Count(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence) const{

    if (sequence->inflated_len < k_) {
    return std::vector<Kmer>{};
  }

  std::uint64_t mask = (1ULL << (k_ * 2)) - 1;

  auto hash = [&] (std::uint64_t key) -> std::uint64_t {
    key = ((~key) + (key << 21)) & mask;
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8)) & mask;
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4)) & mask;
    key = key ^ (key >> 28);
    key = (key + (key << 31)) & mask;
    return key;
  };

  std::deque<Kmer> window;

  auto set_top2 = [&] (std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
      key &= ~ (3ULL << 62);                  // clear bits 63-62
      key |= (std::uint64_t(pattern & 3)      // keep only 2 bits
              << 62);                         // move into bit-63/62 slots
      return key;
  };

  auto quick_mask = [&] (std::uint64_t key) -> std::uint64_t {
    return set_top2(key, 0);  // For now, just return the value as is
  };

  auto window_add = [&] (std::uint64_t value, std::uint64_t location) -> void {
    while (!window.empty() && window.back().value > value) {
      window.pop_back();
    }
    window.emplace_back(value, location);
  };
  auto window_update = [&] (std::uint32_t position) -> void {
    while (!window.empty() && (window.front().position()) < position) {
      window.pop_front();
    }
  };

  std::uint8_t w_ph = 1;
  std::uint64_t shift = (k_ - 1) * 2;
  std::uint64_t minimizer = 0;
  std::uint64_t reverse_minimizer = 0;
  std::uint64_t id = static_cast<std::uint64_t>(sequence->id) << 32;
  std::uint64_t is_stored = 1ULL << 63;

  std::vector<Kmer> dst;

  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    std::uint64_t c = sequence->Code(i);
    minimizer = ((minimizer << 2) | c) & mask;
    reverse_minimizer = (reverse_minimizer >> 2) | ((c ^ 3) << shift);
    if (i >= k_ - 1U) {
      if (minimizer < reverse_minimizer) {
        window_add(quick_mask(hash(minimizer)), (i - (k_ - 1U)) << 1 | 0);
      } else if (minimizer > reverse_minimizer) {
        window_add(quick_mask(hash(reverse_minimizer)), (i - (k_ - 1U)) << 1 | 1);
      }
    }
    if (i >= (k_ - 1U) + (w_ph - 1U)) {
      for (auto it = window.begin(); it != window.end(); ++it) {
        if (it->value != window.front().value) {
          break;
        }
        if (it->origin & is_stored) {
          continue;
        }
        dst.emplace_back(it->value, id | it->origin);
        it->origin |= is_stored;
      }
      window_update(i - (k_ - 1U) - (w_ph - 1U) + 1);
    }
  }

  return dst;
}

std::vector<std::pair<std::uint64_t, float>> MinimizerEngine::SketchRead(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    std::uint32_t step){

  if (sequence->inflated_len < k_) {
    return std::vector<std::pair<std::uint64_t, float>>{};
  }

  //std::uint64_t mask = (1ULL << (k_ * 2)) - 1;

  auto hash2 = [&](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };

  auto set_top2 = [&] (std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
      key &= ~ (3ULL << 62);         
      key |= (std::uint64_t(pattern & 3)      
              << 62);                        
      return key;
  };

  auto return_kmer_count = [&] (std::uint64_t value) -> std::uint16_t {
    const std::uint64_t canon = set_top2(value, 0);
    return FastKmerCount(canon);
  };

  std::uint64_t id = static_cast<std::uint64_t>(sequence->id) << 32;
  std::uint64_t is_stored = 1ULL << 63;
  //std::vector<Kmer> dst;
  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;
  std::uint64_t mask_lo = (k_ <= 32) ? ((1ULL << (2 * k_)) - 1) : ~0ULL;
  std::uint64_t mask_hi = (k_ > 32) ? ((1ULL << (2 * (k_ - 32))) - 1) : 0xFFFFFFFFFFFFFFFFULL;
  

  std::vector<std::pair<std::uint64_t, float>> dst;

  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    std::uint64_t c = sequence->Code(i);

    // Forward k-mer
     if (k_ <= 32) {
      kmer_lo = ((kmer_lo << 2) | c) & mask_lo;
    } else {
      kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
      kmer_hi &= mask_hi;
      kmer_lo = ((kmer_lo << 2) | c);
    }

    std::uint64_t rc = c ^ 3;
    if (k_ <= 32) {
      rev_kmer_lo = (rev_kmer_lo >> 2) | (rc << (2 * (k_ - 1)));
      rev_kmer_lo &= mask_lo;
    } else {
      rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3) << 62);
      rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
      rev_kmer_hi &= mask_hi;
    }

    if (i >= k_ - 1U) {
      bool fwd_is_min = false;
      if (k_ <= 32) {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      } else {
        if (kmer_hi < rev_kmer_hi) fwd_is_min = true;
        else if (kmer_hi > rev_kmer_hi) fwd_is_min = false;
        else fwd_is_min = kmer_lo < rev_kmer_lo;
      }
      if (fwd_is_min) {
        dst.emplace_back(set_top2(hash2(kmer_hi, kmer_lo), 0), return_kmer_count(hash2(kmer_hi, kmer_lo)));
        //window_add(hash2(kmer_hi, kmer_lo), (i - (k_ - 1U)) << 1 | 0);
      } else {
        dst.emplace_back(set_top2(hash2(rev_kmer_hi, rev_kmer_lo), 0), return_kmer_count(hash2(rev_kmer_hi, rev_kmer_lo)));
        //window_add(hash2(rev_kmer_hi, rev_kmer_lo), (i - (k_ - 1U)) << 1 | 1);
      }
    }
  }

  return dst;
};

void MinimizerEngine::SketchReadInto(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    std::uint32_t step,
    std::vector<std::uint64_t>& ids_out,
    std::vector<float>& counts_out
) const {

  ids_out.clear();
  counts_out.clear();

  if (sequence->inflated_len < k_) {
    return;
  }

  if (step == 0) {
    step = 1;  // avoid division by zero / infinite loop
  }

  // Number of valid k-mer end-positions is (inflated_len - k_ + 1).
  // With downsampling "every step", reserve ceil(n/step).
  const std::uint32_t n_valid = sequence->inflated_len - k_ + 1U;
  const std::size_t out_n = (static_cast<std::size_t>(n_valid) + step - 1U) / step;

  ids_out.reserve(out_n);
  counts_out.reserve(out_n);

  auto hash2 = [&](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };

  auto set_top2 = [&] (std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
    key &= ~(3ULL << 62);
    key |= (std::uint64_t(pattern & 3) << 62);
    return key;
  };

  auto return_kmer_count = [&] (std::uint64_t value) -> std::uint16_t {
    const std::uint64_t canon = set_top2(value, 0);
    return FastKmerCount(canon);
  };

  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;

  const std::uint64_t mask_lo = (k_ <= 32) ? ((1ULL << (2 * k_)) - 1) : ~0ULL;
  const std::uint64_t mask_hi = (k_ > 32) ? ((1ULL << (2 * (k_ - 32))) - 1) : 0xFFFFFFFFFFFFFFFFULL;

  // Track the 0-based index among valid k-mers (i >= k_-1)
  std::uint32_t kth = 0;

  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    const std::uint64_t c = sequence->Code(i);

    // Forward k-mer
    if (k_ <= 32) {
      kmer_lo = ((kmer_lo << 2) | c) & mask_lo;
    } else {
      kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
      kmer_hi &= mask_hi;
      kmer_lo = ((kmer_lo << 2) | c);
    }

    // Reverse-complement k-mer
    const std::uint64_t rc = c ^ 3;
    if (k_ <= 32) {
      rev_kmer_lo = (rev_kmer_lo >> 2) | (rc << (2 * (k_ - 1)));
      rev_kmer_lo &= mask_lo;
    } else {
      rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3) << 62);
      rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
      rev_kmer_hi &= mask_hi;
    }

    if (i >= k_ - 1U) {
      // Downsample: keep every `step`-th valid k-mer
      if ((kth % step) != 0) {
        ++kth;
        continue;
      }
      ++kth;

      bool fwd_is_min = false;

      if (k_ <= 32) {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      } else {
        if (kmer_hi < rev_kmer_hi) fwd_is_min = true;
        else if (kmer_hi > rev_kmer_hi) fwd_is_min = false;
        else fwd_is_min = kmer_lo < rev_kmer_lo;
      }

      if (fwd_is_min) {
        const std::uint64_t h = hash2(kmer_hi, kmer_lo);
        ids_out.emplace_back(set_top2(h, 0));
        counts_out.emplace_back(static_cast<float>(return_kmer_count(h)));
      } else {
        const std::uint64_t h = hash2(rev_kmer_hi, rev_kmer_lo);
        ids_out.emplace_back(set_top2(h, 0));
        counts_out.emplace_back(static_cast<float>(return_kmer_count(h)));
      }
    }
  }
}

void MinimizerEngine::FastKSketchReadInto(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    std::uint32_t step,
    std::vector<std::uint64_t>& ids_out,
    std::vector<float>& counts_out,
    std::vector<std::uint32_t>& avg_qualities,
    std::vector<std::uint32_t>& min_qualities
) const {

  ids_out.clear();
  counts_out.clear();
  avg_qualities.clear();
  min_qualities.clear();

  if (sequence->inflated_len < k_) {
    return;
  }

  if (step == 0) {
    step = 1;
  }

  const std::uint32_t n_valid = sequence->inflated_len - k_ + 1U;
  const std::size_t out_n =
      (static_cast<std::size_t>(n_valid) + step - 1U) / step;

  ids_out.reserve(out_n);
  counts_out.reserve(out_n);
  avg_qualities.reserve(out_n);
  min_qualities.reserve(out_n);

  // Prefix sums of per-base numeric Phred qualities.
  std::vector<std::uint32_t> quality_prefix(sequence->inflated_len + 1, 0);
  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    quality_prefix[i + 1] = quality_prefix[i] +
        static_cast<std::uint32_t>(sequence->Score(i));
  }

  auto hash2 = [&](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };

  auto set_top2 = [&](std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
    key &= ~(3ULL << 62);
    key |= (static_cast<std::uint64_t>(pattern & 3) << 62);
    return key;
  };

  auto unpack_kmer_forward = [](
      std::uint64_t hi,
      std::uint64_t lo,
      std::uint32_t k,
      char* out
  ) -> void {
    const std::uint32_t tail = (k > 32 ? 32 : k);
    std::uint64_t cur_lo = lo;
    std::uint64_t cur_hi = hi;

    for (std::int32_t pos = static_cast<std::int32_t>(k) - 1;
         pos >= static_cast<std::int32_t>(k - tail);
         --pos) {
      out[pos] = static_cast<char>(cur_lo & 0x3ULL);
      cur_lo >>= 2;
    }

    for (std::int32_t pos = static_cast<std::int32_t>(k - tail) - 1;
         pos >= 0;
         --pos) {
      out[pos] = static_cast<char>(cur_hi & 0x3ULL);
      cur_hi >>= 2;
    }
  };

  auto map_0123_to_ACGT = [](char* buf, std::uint32_t n) -> void {
    static constexpr char lut[4] = {'a', 'c', 'g', 't'};
    for (std::uint32_t i = 0; i < n; ++i) {
      buf[i] = lut[static_cast<unsigned char>(buf[i]) & 3];
    }
  };

  auto fastk_get_count = [&](std::uint64_t hi,
                             std::uint64_t lo,
                             std::uint32_t k) -> std::uint32_t {
    if (internal_counter_) {
      const std::uint32_t ic = internal_counter_->Lookup(hi, lo);
      return ic ? ic : 1u;  // absent == dropped singleton -> true count is 1
    }
    if (!fastk_kmer_table_) {
      return 0;
    }

    char buf[64];
    unpack_kmer_forward(hi, lo, k, buf);
    map_0123_to_ACGT(buf, k);

    const auto idx = ram_fastk_find_kmer(fastk_kmer_table_, buf);
    if (idx < 0) {
      return 0;
    }

    return static_cast<std::uint32_t>(
        ram_fastk_fetch_count(fastk_kmer_table_, idx));
  };

  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;

  const std::uint64_t mask_lo =
      (k_ < 32) ? ((1ULL << (2 * k_)) - 1ULL) : ~0ULL;

  const std::uint64_t mask_hi =
      (k_ > 32) ? ((1ULL << (2 * (k_ - 32))) - 1ULL)
                : 0xFFFFFFFFFFFFFFFFULL;

  std::uint32_t kth = 0;

  // Monotonic deque for sliding-window minimum over per-base qualities.
  // Stores pairs: (position, quality).
  std::deque<std::pair<std::uint32_t, std::uint32_t>> min_deque;

  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    const std::uint64_t c = sequence->Code(i);
    const std::uint32_t q_base =
        static_cast<std::uint32_t>(sequence->Score(i));

    // Update sliding minimum structure.
    while (!min_deque.empty() && min_deque.back().second >= q_base) {
      min_deque.pop_back();
    }
    min_deque.emplace_back(i, q_base);

    const std::uint32_t window_start_for_min =
        (i >= k_ - 1U) ? (i - k_ + 1U) : 0U;
    while (!min_deque.empty() && min_deque.front().first < window_start_for_min) {
      min_deque.pop_front();
    }

    if (k_ <= 32) {
      kmer_lo = ((kmer_lo << 2) | c) & mask_lo;
    } else {
      kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
      kmer_hi &= mask_hi;
      kmer_lo = ((kmer_lo << 2) | c);
    }

    const std::uint64_t rc = c ^ 3ULL;
    if (k_ <= 32) {
      rev_kmer_lo = (rev_kmer_lo >> 2) | (rc << (2 * (k_ - 1)));
      rev_kmer_lo &= mask_lo;
    } else {
      rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3ULL) << 62);
      rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
      rev_kmer_hi &= mask_hi;
    }

    if (i >= k_ - 1U) {
      if ((kth % step) != 0) {
        ++kth;
        continue;
      }
      ++kth;

      const std::uint32_t start = i - k_ + 1U;
      const std::uint32_t sum_q = quality_prefix[i + 1] - quality_prefix[start];
      const std::uint32_t avg_q = sum_q / k_;
      const std::uint32_t min_q = min_deque.front().second;

      bool fwd_is_min = false;
      if (k_ <= 32) {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      } else {
        if (kmer_hi < rev_kmer_hi) {
          fwd_is_min = true;
        } else if (kmer_hi > rev_kmer_hi) {
          fwd_is_min = false;
        } else {
          fwd_is_min = kmer_lo < rev_kmer_lo;
        }
      }
      if (fwd_is_min) {
        const std::uint64_t h = hash2(kmer_hi, kmer_lo);
        ids_out.emplace_back(set_top2(h, 0));

        const std::uint32_t raw_count = fastk_get_count(kmer_hi, kmer_lo, k_);
        const float clipped_count =
            static_cast<float>(std::min<std::uint32_t>(raw_count, max_kmer_count_));
        counts_out.emplace_back(clipped_count);

        avg_qualities.emplace_back(avg_q);
        min_qualities.emplace_back(min_q);
      } else {
        const std::uint64_t h = hash2(rev_kmer_hi, rev_kmer_lo);
        ids_out.emplace_back(set_top2(h, 0));

        const std::uint32_t raw_count = fastk_get_count(rev_kmer_hi, rev_kmer_lo, k_);
        const float clipped_count =
            static_cast<float>(std::min<std::uint32_t>(raw_count, max_kmer_count_));
        counts_out.emplace_back(clipped_count);

        avg_qualities.emplace_back(avg_q);
        min_qualities.emplace_back(min_q);
      }
    }
  }
}

void MinimizerEngine::SketchAndMinimizeFastK(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    std::uint32_t step,
    std::vector<std::uint64_t>& ids_out,
    std::vector<float>& counts_out,
    std::vector<std::uint32_t>& avg_qualities,
    std::vector<std::uint32_t>& min_qualities) {

  ids_out.clear();
  counts_out.clear();
  avg_qualities.clear();
  min_qualities.clear();

  // Reset this read's minimizer slot up front, so a too-short read leaves it
  // empty (Map() then falls back to recomputation for it).
  if (sequence->id < read_minimizers_.size()) {
    read_minimizers_[sequence->id].clear();
  }

  if (sequence->inflated_len < k_) {
    return;
  }
  std::vector<std::uint8_t>* classes = nullptr;
  if (sequence->id < read_classes_.size()) {
    classes = &read_classes_[sequence->id];
    classes->assign((sequence->inflated_len - k_ + 1 + 3) / 4, 0);
  }
  if (step == 0) {
    step = 1;
  }

  const std::uint32_t n_valid = sequence->inflated_len - k_ + 1U;
  const std::size_t out_n =
      (static_cast<std::size_t>(n_valid) + step - 1U) / step;
  ids_out.reserve(out_n);
  counts_out.reserve(out_n);
  avg_qualities.reserve(out_n);
  min_qualities.reserve(out_n);

  // Prefix sums of per-base numeric Phred qualities.
  std::vector<std::uint32_t> quality_prefix(sequence->inflated_len + 1, 0);
  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    quality_prefix[i + 1] = quality_prefix[i] +
        static_cast<std::uint32_t>(sequence->Score(i));
  }

  auto hash2 = [&](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };

  auto set_top2 = [&](std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
    key &= ~(3ULL << 62);
    key |= (static_cast<std::uint64_t>(pattern & 3) << 62);
    return key;
  };

  auto unpack_kmer_forward = [](
      std::uint64_t hi,
      std::uint64_t lo,
      std::uint32_t k,
      char* out
  ) -> void {
    const std::uint32_t tail = (k > 32 ? 32 : k);
    std::uint64_t cur_lo = lo;
    std::uint64_t cur_hi = hi;

    for (std::int32_t pos = static_cast<std::int32_t>(k) - 1;
         pos >= static_cast<std::int32_t>(k - tail);
         --pos) {
      out[pos] = static_cast<char>(cur_lo & 0x3ULL);
      cur_lo >>= 2;
    }

    for (std::int32_t pos = static_cast<std::int32_t>(k - tail) - 1;
         pos >= 0;
         --pos) {
      out[pos] = static_cast<char>(cur_hi & 0x3ULL);
      cur_hi >>= 2;
    }
  };

  auto map_0123_to_ACGT = [](char* buf, std::uint32_t n) -> void {
    static constexpr char lut[4] = {'a', 'c', 'g', 't'};
    for (std::uint32_t i = 0; i < n; ++i) {
      buf[i] = lut[static_cast<unsigned char>(buf[i]) & 3];
    }
  };

  auto fastk_get_count = [&](std::uint64_t hi,
                             std::uint64_t lo,
                             std::uint32_t k) -> std::uint32_t {
    if (internal_counter_) {
      const std::uint32_t ic = internal_counter_->Lookup(hi, lo);
      return ic ? ic : 1u;  // absent == dropped singleton -> true count is 1
    }
    if (!fastk_kmer_table_) {
      return 0;
    }
    char buf[64];
    unpack_kmer_forward(hi, lo, k, buf);
    map_0123_to_ACGT(buf, k);
    const auto idx = ram_fastk_find_kmer(fastk_kmer_table_, buf);
    if (idx < 0) {
      return 0;
    }
    return static_cast<std::uint32_t>(
        ram_fastk_fetch_count(fastk_kmer_table_, idx));
  };

  // Classification identical to MinimizeFastK::classify_kmer, but operating on
  // the already-fetched count so no second FastK lookup is performed.
  auto class_from_count = [&](std::uint32_t count) -> std::uint8_t {
    if (count == 0) {
      return 0;
    }
    const double c = static_cast<double>(count);
    const double t_low  = ((cov_ * haploid_coverage_ratio_) / 4.0) * fraction_;
    const double t_mid  = ((cov_ * haploid_coverage_ratio_) +
                           (cov_ - (cov_ * haploid_coverage_ratio_)) / 2.0) * fraction_;
    const double t_high = (cov_ + (cov_ * haploid_coverage_ratio_)) * fraction_;
    if (c <= t_low) {
      return 3;
    } else if (c <= t_mid) {
      return 0;
    } else if (c < t_high) {
      return 1;
    } else {
      return 2;
    }
  };

  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;
  const std::uint64_t mask_lo =
      (k_ < 32) ? ((1ULL << (2 * k_)) - 1ULL) : ~0ULL;
  const std::uint64_t mask_hi =
      (k_ > 32) ? ((1ULL << (2 * (k_ - 32))) - 1ULL)
                : 0xFFFFFFFFFFFFFFFFULL;

  std::uint32_t kth = 0;

  // Sliding-window minimum over per-base qualities: (position, quality).
  std::deque<std::pair<std::uint32_t, std::uint32_t>> min_deque;

  // Minimizer selection window (monotonic by value), mirroring MinimizeFastK.
  std::deque<Kmer> window;
  auto window_add = [&](std::uint64_t value, std::uint64_t location) -> void {
    while (!window.empty() && window.back().value > value) {
      window.pop_back();
    }
    window.emplace_back(value, location);
  };
  auto window_update = [&](std::uint32_t position) -> void {
    while (!window.empty() && (window.front().position()) < position) {
      window.pop_front();
    }
  };

  const std::uint64_t id = static_cast<std::uint64_t>(sequence->id) << 32;
  const std::uint64_t is_stored = 1ULL << 63;
  std::vector<Kmer> dst;

  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    const std::uint64_t c = sequence->Code(i);
    const std::uint32_t q_base =
        static_cast<std::uint32_t>(sequence->Score(i));

    while (!min_deque.empty() && min_deque.back().second >= q_base) {
      min_deque.pop_back();
    }
    min_deque.emplace_back(i, q_base);
    const std::uint32_t window_start_for_min =
        (i >= k_ - 1U) ? (i - k_ + 1U) : 0U;
    while (!min_deque.empty() && min_deque.front().first < window_start_for_min) {
      min_deque.pop_front();
    }

    if (k_ <= 32) {
      kmer_lo = ((kmer_lo << 2) | c) & mask_lo;
    } else {
      kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
      kmer_hi &= mask_hi;
      kmer_lo = ((kmer_lo << 2) | c);
    }
    const std::uint64_t rc = c ^ 3ULL;
    if (k_ <= 32) {
      rev_kmer_lo = (rev_kmer_lo >> 2) | (rc << (2 * (k_ - 1)));
      rev_kmer_lo &= mask_lo;
    } else {
      rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3ULL) << 62);
      rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
      rev_kmer_hi &= mask_hi;
    }

    if (i >= k_ - 1U) {
      bool fwd_is_min = false;
      if (k_ <= 32) {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      } else {
        if (kmer_hi < rev_kmer_hi) {
          fwd_is_min = true;
        } else if (kmer_hi > rev_kmer_hi) {
          fwd_is_min = false;
        } else {
          fwd_is_min = kmer_lo < rev_kmer_lo;
        }
      }

      const std::uint64_t sel_hi = fwd_is_min ? kmer_hi : rev_kmer_hi;
      const std::uint64_t sel_lo = fwd_is_min ? kmer_lo : rev_kmer_lo;
      const std::uint64_t h = hash2(sel_hi, sel_lo);
      // The ONE FastK lookup per position, shared by both consumers below.
      const std::uint32_t raw_count = fastk_get_count(sel_hi, sel_lo, k_);

      // ---- minimizer side: runs every position (independent of step) ----
      const std::uint64_t strand_bit = fwd_is_min ? 0ULL : 1ULL;
      const std::uint8_t count_class = class_from_count(raw_count);
      if (classes) {
        const std::uint32_t pos = i - (k_ - 1U);
        (*classes)[pos >> 2] |= count_class << ((pos & 3) << 1);
      }
      window_add(
          set_top2(h, count_class),
          (static_cast<std::uint64_t>(i - (k_ - 1U)) << 1) | strand_bit);

      // ---- feature side: honours `step`, identical to FastKSketchReadInto ----
      if ((kth % step) == 0) {
        const std::uint32_t start = i - k_ + 1U;
        const std::uint32_t sum_q = quality_prefix[i + 1] - quality_prefix[start];
        const std::uint32_t avg_q = sum_q / k_;
        const std::uint32_t min_q = min_deque.front().second;

        ids_out.emplace_back(set_top2(h, 0));
        counts_out.emplace_back(
            static_cast<float>(std::min<std::uint32_t>(raw_count, max_kmer_count_)));
        avg_qualities.emplace_back(avg_q);
        min_qualities.emplace_back(min_q);
      }
      ++kth;
    }

    if (i >= (k_ - 1U) + (w_ - 1U)) {
      for (auto it = window.begin(); it != window.end(); ++it) {
        if (it->value != window.front().value) {
          break;
        }
        if (it->origin & is_stored) {
          continue;
        }
        dst.emplace_back(it->value, id | it->origin);
        it->origin |= is_stored;
      }
      window_update(i - (k_ - 1U) - (w_ - 1U) + 1);
    }
  }

  if (sequence->id < read_minimizers_.size()) {
    read_minimizers_[sequence->id] = std::move(dst);
  }
}

std::vector<MinimizerEngine::Kmer> MinimizerEngine::Minimize_64(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence,
    bool minhash) const {
  if (sequence->inflated_len < k_) {
    return std::vector<Kmer>{};
  }

  // 2k-bit k-mer representation using two 64-bit integers
  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;
  // For k <= 32, only lo is used. For k > 32, hi holds the upper 2*(k-32) bits, lo holds the lower 64 bits.
  std::uint64_t mask_lo = (k_ <= 32) ? ((1ULL << (2 * k_)) - 1) : ~0ULL;
  std::uint64_t mask_hi = (k_ > 32) ? ((1ULL << (2 * (k_ - 32))) - 1) : 0xFFFFFFFFFFFFFFFFULL; // always nonzero for k > 32
  std::uint64_t shift = (k_ > 32) ? 2 * (k_ - 32) : 0;

  // Hashing for two-part k-mer
  auto hash2 = [&](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    // Simple mixing: combine hi and lo, then hash
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };

  std::deque<Kmer> window;
  auto window_add = [&] (std::uint64_t value, std::uint64_t location) -> void {
    while (!window.empty() && window.back().value > value) {
      window.pop_back();
    }
    window.emplace_back(value, location);
  };
  auto window_update = [&] (std::uint32_t position) -> void {
    while (!window.empty() && (window.front().position()) < position) {
      window.pop_front();
    }
  };

  std::uint8_t w_ph = 1;
  std::uint64_t id = static_cast<std::uint64_t>(sequence->id) << 32;
  std::uint64_t is_stored = 1ULL << 63;
  std::vector<Kmer> dst;

  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    std::uint64_t c = sequence->Code(i);

    // Forward k-mer
    if (k_ <= 32) {
      kmer_lo = ((kmer_lo << 2) | c) & mask_lo;
    } else {
      kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
      kmer_hi &= mask_hi;
      kmer_lo = ((kmer_lo << 2) | c);
    }

    // Reverse complement k-mer
    std::uint64_t rc = c ^ 3;
    if (k_ <= 32) {
      rev_kmer_lo = (rev_kmer_lo >> 2) | (rc << (2 * (k_ - 1)));
      rev_kmer_lo &= mask_lo;
    } else {
      rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3) << 62);
      rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
      rev_kmer_hi &= mask_hi;
    }

    if (i >= k_ - 1U) {
      // Lexicographical comparison for (hi, lo) pairs
      bool fwd_is_min = false;
      if (k_ <= 32) {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      } else {
        if (kmer_hi < rev_kmer_hi) fwd_is_min = true;
        else if (kmer_hi > rev_kmer_hi) fwd_is_min = false;
        else fwd_is_min = kmer_lo < rev_kmer_lo;
      }
      if (fwd_is_min) {
        window_add(hash2(kmer_hi, kmer_lo), (i - (k_ - 1U)) << 1 | 0);
      } else if (!fwd_is_min && (k_ <= 32 ? (kmer_lo > rev_kmer_lo) : (kmer_hi > rev_kmer_hi || (kmer_hi == rev_kmer_hi && kmer_lo > rev_kmer_lo)))) {
        window_add(hash2(rev_kmer_hi, rev_kmer_lo), (i - (k_ - 1U)) << 1 | 1);
      }
    }

    if (i >= (k_ - 1U) + (w_ - 1U)) {
      for (auto it = window.begin(); it != window.end(); ++it) {
        if (it->value != window.front().value) {
          break;
        }
        if (it->origin & is_stored) {
          continue;
        }
        dst.emplace_back(it->value, id | it->origin);
        it->origin |= is_stored;
      }
      window_update(i - (k_ - 1U) - (w_ - 1U) + 1);
    }
  }

  return dst;
}
  
void MinimizerEngine::CountKmersAbove31(
    const std::unique_ptr<ReadRec>& sequence) const {
  if (sequence->seq->inflated_len < k_) {
    //return {};
    return;
  }
  std::deque<Kmer> window;

  auto hash2 = [&](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };

  auto window_add = [&] (std::uint64_t value, std::uint64_t location) -> void {
    while (!window.empty() && window.back().value > value) {
      window.pop_back();
    }
    window.emplace_back(value, location);
  };

  auto window_update = [&] (std::uint32_t position) -> void {
    while (!window.empty() && (window.front().position()) < position) {
      window.pop_front();
    }
  };

  auto set_top2 = [&] (std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
    key &= ~ (3ULL << 62);                  // clear bits 63-62
    key |= (std::uint64_t(pattern & 3)      // keep only 2 bits
            << 62);                         // move into bit-63/62 slots
    return key;
  };

  auto quick_mask = [&] (std::uint64_t key) -> std::uint64_t {
    return set_top2(key, 0);  // For now, just return the value as is
  };
  //std::vector<MinimizerEngine::Kmer, std::uint32_t> kmer_counts;
  std::uint64_t id = static_cast<std::uint64_t>(sequence->seq->id) << 32;
  std::uint64_t is_stored = 1ULL << 63;
  std::vector<Kmer> dst;
  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;
  std::uint64_t mask_lo = (k_ <= 32) ? ((1ULL << (2 * k_)) - 1) : ~0ULL;
  std::uint64_t mask_hi = (k_ > 32) ? ((1ULL << (2 * (k_ - 32))) - 1) : 0xFFFFFFFFFFFFFFFFULL;
  std::uint32_t w_ph = 1;

  for (std::uint32_t i = 0; i < sequence->seq->inflated_len; ++i) {
    std::uint64_t c = sequence->seq->Code(i);
    
    // Forward k-mer
     if (k_ <= 32) {
      kmer_lo = ((kmer_lo << 2) | c) & mask_lo;
    } else {
      kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
      kmer_hi &= mask_hi;
      kmer_lo = ((kmer_lo << 2) | c);
    }

    std::uint64_t rc = c ^ 3;
    if (k_ <= 32) {
      rev_kmer_lo = (rev_kmer_lo >> 2) | (rc << (2 * (k_ - 1)));
      rev_kmer_lo &= mask_lo;
    } else {
      rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3) << 62);
      rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
      rev_kmer_hi &= mask_hi;
    }

    if (i >= k_ - 1U) {
      bool fwd_is_min = false;
      if (k_ <= 32) {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      } else {
        if (kmer_hi < rev_kmer_hi) fwd_is_min = true;
        else if (kmer_hi > rev_kmer_hi) fwd_is_min = false;
        else fwd_is_min = kmer_lo < rev_kmer_lo;
      }
      if (fwd_is_min) {
        window_add(quick_mask(hash2(kmer_hi, kmer_lo)), (i - (k_ - 1U)) << 1 | 0);
        //window_add(hash2(kmer_hi, kmer_lo), (i - (k_ - 1U)) << 1 | 0);
      } else {
        window_add(quick_mask(hash2(rev_kmer_hi, rev_kmer_lo)), (i - (k_ - 1U)) << 1 | 1);
        //window_add(hash2(rev_kmer_hi, rev_kmer_lo), (i - (k_ - 1U)) << 1 | 1);
      }
    }

    if (i >= (k_ - 1U) + (w_ph - 1U)) {
      for (auto it = window.begin(); it != window.end(); ++it) {
        if (it->value != window.front().value) {
          break;
        }
        if (it->origin & is_stored) {
          continue;
        }
        dst.emplace_back(it->value, id | it->origin);
        it->origin |= is_stored;
      }
      window_update(i - (k_ - 1U) - (w_ph - 1U) + 1);
    }
  }
  for(auto & it : dst){
    sequence->kmer_counts[it.value] += 1;
  }
}
std::vector<MinimizerEngine::Kmer> MinimizerEngine::MinimizeByCount(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence) const {
  if (sequence->inflated_len < k_) {
    return std::vector<Kmer>{};
  }

  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;
  std::uint64_t mask_lo = (k_ <= 32) ? ((1ULL << (2 * k_)) - 1) : ~0ULL;
  std::uint64_t mask_hi = (k_ > 32) ? ((1ULL << (2 * (k_ - 32))) - 1) : 0xFFFFFFFFFFFFFFFFULL;

  auto hash2 = [&](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };


  auto set_top2 = [&] (std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
      key &= ~ (3ULL << 62);                  // clear bits 63-62
      key |= (std::uint64_t(pattern & 3)      // keep only 2 bits
              << 62);                         // move into bit-63/62 slots
      return key;
  };

  auto classify_kmer = [&](std::uint64_t value) -> std::uint64_t {
    if (use_minimizers_) {
      return set_top2(value, 0);  // treat as medium when using minimizers
    }

    const std::uint64_t canon = set_top2(value, 0);
    const std::size_t count = FastKmerCount(canon);  // <--- shard-frozen lookup

    // thresholds (use double math to avoid truncation)
    const double frac = fraction_;
    const double het  = static_cast<double>(het_peak_);
    const double hom  = static_cast<double>(hom_peak_);

    if (count <= static_cast<std::size_t>((het / 4.0) * frac)) {
      return set_top2(value, 3);  // Low
    } else if (count <= static_cast<std::size_t>((het + ((hom - het) / 2.0)) * frac)) {
      return set_top2(value, 0);  // Medium
    } else if (count <  static_cast<std::size_t>((hom + het) * frac)) {
      return set_top2(value, 1);  // High
      //return set_top2(value, 0);
    } else {
      return set_top2(value, 2);  // Very high
      //return set_top2(value, 0);
    }
  };

  std::uint32_t w_ph = 1;
  std::deque<Kmer> window;

  auto window_add = [&] (std::uint64_t value, std::uint64_t location) -> void {
    while (!window.empty() && window.back().value > value) {
      window.pop_back();
    }
    window.emplace_back(value, location);
  };

  auto window_update = [&] (std::uint32_t position) -> void {
    while (!window.empty() && (window.front().position()) < position) {
      window.pop_front();
    }
  };

  std::uint64_t id = static_cast<std::uint64_t>(sequence->id) << 32;
  std::uint64_t is_stored = 1ULL << 63;
  std::vector<Kmer> dst;

  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    std::uint64_t c = sequence->Code(i);

    if (k_ <= 32) {
      kmer_lo = ((kmer_lo << 2) | c) & mask_lo;
    } else {
      kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
      kmer_hi &= mask_hi;
      kmer_lo = ((kmer_lo << 2) | c);
    }

    std::uint64_t rc = c ^ 3;
    if (k_ <= 32) {
      rev_kmer_lo = (rev_kmer_lo >> 2) | (rc << (2 * (k_ - 1)));
      rev_kmer_lo &= mask_lo;
    } else {
      rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3) << 62);
      rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
      rev_kmer_hi &= mask_hi;
    }

    if (i >= k_ - 1U) {
      bool fwd_is_min = false;
      if (k_ <= 32) {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      } else {
        if (kmer_hi < rev_kmer_hi) fwd_is_min = true;
        else if (kmer_hi > rev_kmer_hi) fwd_is_min = false;
        else fwd_is_min = kmer_lo < rev_kmer_lo;
      }
      if (fwd_is_min) {
        window_add(classify_kmer(hash2(kmer_hi, kmer_lo)), (i - (k_ - 1U)) << 1 | 0);
      } else {
        window_add(classify_kmer(hash2(rev_kmer_hi, rev_kmer_lo)), (i - (k_ - 1U)) << 1 | 1);
      }
    }

    if (i >= (k_ - 1U) + (w_ - 1U)) {
    //if (i >= (k_ - 1U) + (w_ph - 1U)){
      for (auto it = window.begin(); it != window.end(); ++it) {
        if (it->value != window.front().value) {
          break;
        }
        if (it->origin & is_stored) {
          continue;
        }
        dst.emplace_back(it->value, id | it->origin);
        it->origin |= is_stored;
      }
     // window_update(i - (k_ - 1U) - (w_ - 1U) + 1);
      window_update(i - (k_ - 1U) - (w_ph - 1U) + 1);
    }
  }

  return dst;
}

void MinimizerEngine::LoadFastK(){
    std::cerr << "[ram::] loading Fastk tables from: " << fastk_counts_ << std::endl;
    std::string counts = fastk_counts_ + "/counts";
    std::vector<char> counts_buf(counts.begin(), counts.end());
    counts_buf.push_back('\0');
    fastk_kmer_table_ = ram_fastk_load_kmer_table(counts_buf.data(), 1);
    std::cerr << "[ram::] loaded k-mer table" << std::endl;

    std::string hist = fastk_counts_ + "/counts";
    std::vector<char> hist_buf(hist.begin(), hist.end());
    hist_buf.push_back('\0');    
    fastk_histogram_= ram_fastk_load_histogram(hist_buf.data());
    std::cerr << "[ram::] loaded hist" << std::endl;
};

void MinimizerEngine::EstimatePeaksFastK(){
    if (fastk_histogram_ == nullptr) {
        return;
    }

    int low = ram_fastk_hist_low(fastk_histogram_);
    int high = ram_fastk_hist_high(fastk_histogram_);

    int best_peak = -1;
    int64_t best_value = -1;

    for (int i = low; i <= high; ++i) {
        if (i <= 10) continue;

        int64_t val = ram_fastk_hist_value(fastk_histogram_, i);
        if (val > best_value) {
            best_value = val;
            best_peak = i;
        }
    }
    std::cerr << "[ram::] peak estimaed using fastk hist: " << best_peak << std::endl;
    cov_ = best_peak;
    return;
}

std::vector<MinimizerEngine::Kmer> MinimizerEngine::MinimizeFastK(
    const std::unique_ptr<biosoup::NucleicAcid>& sequence) const {
  if (sequence->inflated_len < k_) {
    return std::vector<Kmer>{};
  }

  std::uint64_t kmer_lo = 0, kmer_hi = 0;
  std::uint64_t rev_kmer_lo = 0, rev_kmer_hi = 0;
  std::uint64_t mask_lo = (k_ <= 32) ? ((1ULL << (2 * k_)) - 1) : ~0ULL;
  std::uint64_t mask_hi = (k_ > 32) ? ((1ULL << (2 * (k_ - 32))) - 1) : 0xFFFFFFFFFFFFFFFFULL;

  auto hash2 = [&](std::uint64_t hi, std::uint64_t lo) -> std::uint64_t {
    std::uint64_t key = hi ^ (lo * 0x9e3779b97f4a7c15ULL);
    key = ((~key) + (key << 21));
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8));
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4));
    key = key ^ (key >> 28);
    key = (key + (key << 31));
    return key;
  };


  auto set_top2 = [&] (std::uint64_t key, std::uint8_t pattern) -> std::uint64_t {
      key &= ~ (3ULL << 62);                  // clear bits 63-62
      key |= (std::uint64_t(pattern & 3)      // keep only 2 bits
              << 62);                         // move into bit-63/62 slots
      return key;
  };

auto unpack_kmer_forward = [](std::uint64_t hi,
                                std::uint64_t lo,
                                int k,
                                char* out) -> void {
  int tail = (k > 32 ? 32 : k);     // last up to 32 bases are in lo
  std::uint64_t cur_lo = lo;
  std::uint64_t cur_hi = hi;

  // Tail: last 'tail' bases from lo → positions [k-tail .. k-1]
  for (int pos = k - 1; pos >= k - tail; --pos) {
    out[pos] = static_cast<char>(cur_lo & 0x3);  // 0..3
    cur_lo >>= 2;
  }

  // Head: remaining bases from hi → positions [0 .. k-tail-1]
  for (int pos = k - tail - 1; pos >= 0; --pos) {
    out[pos] = static_cast<char>(cur_hi & 0x3);  // 0..3
    cur_hi >>= 2;
  }
};

  auto fastk_get_count = [&](std::uint64_t hi,
                            std::uint64_t lo,
                            int k) -> std::uint32_t {
    if (internal_counter_) {
      const std::uint32_t ic = internal_counter_->Lookup(hi, lo);
      return ic ? ic : 1u;  // absent == dropped singleton -> true count is 1
    }
    if (!fastk_kmer_table_) return 0;
    auto map_0123_to_ACGT =[](char* buf, size_t n) -> void {
      static constexpr char lut[4] = {'a','c','g','t'};
      for (size_t i = 0; i < n; ++i) {
          buf[i] = lut[static_cast<unsigned char>(buf[i]) & 3];
      }
    };
    char buf[64];  // k <= 64 is fine
    unpack_kmer_forward(hi, lo, k, buf);
    map_0123_to_ACGT(buf, k);
    std::uint64_t idx = ram_fastk_find_kmer(fastk_kmer_table_, buf);
    int count = ram_fastk_fetch_count(fastk_kmer_table_, idx);
    if (idx < 0) {
      return 0;
    }  // not present in table
    return static_cast<std::uint32_t>(ram_fastk_fetch_count(fastk_kmer_table_, idx));
  };

  // NEW: classify using FastK counts
  auto classify_kmer = [&](std::uint64_t hash_no_class,
                           std::uint64_t kmer_hi_bits,
                           std::uint64_t kmer_lo_bits) -> std::uint64_t {
    // FastK table or internal counter; 0 when neither is loaded
    const std::uint32_t count = fastk_get_count(kmer_hi_bits, kmer_lo_bits, k_);

    // If it's not in the table, treat as "low" by default (class 3)
    if (count == 0) {
      return set_top2(hash_no_class, 0);
      //return set_bits_56_55(hash_no_class, 0);
    }

    // Your original thresholds
    double c = static_cast<double>(count);
    double t_low  = ((cov_*haploid_coverage_ratio_) / 4.0) * fraction_;
    double t_mid  = ((cov_*haploid_coverage_ratio_) + (cov_ - (cov_*haploid_coverage_ratio_)) / 2.0) * fraction_;
    double t_high = (cov_ + (cov_*haploid_coverage_ratio_)) * fraction_;

    if (c <= t_low) {
   //   return set_bits_56_55(hash_no_class, 3); // low frequency
      return set_top2(hash_no_class, 3); // low frequency
    } else if (c > t_low && c <= t_mid) {
      return set_top2(hash_no_class, 0); // medium 0
    } else if (c > t_mid && c < t_high) {
    //  return set_bits_56_55(hash_no_class, 1); // high
      return set_top2(hash_no_class, 1); // low frequency 1 
    } else { // c >= t_high
     //return set_bits_56_55(hash_no_class, 2); // very high
      return set_top2(hash_no_class, 2); // low frequency 2 
    }
  };

  // the read's stored count classes (KeepCountClasses), else count lookups
  const std::vector<std::uint8_t>* classes =
      ReadClasses(sequence->id);
  auto value_of = [&](std::uint64_t hash_no_class, std::uint64_t kmer_hi_bits,
                      std::uint64_t kmer_lo_bits, std::uint32_t pos) -> std::uint64_t {
    if (classes) {
      return set_top2(hash_no_class, ((*classes)[pos >> 2] >> ((pos & 3) << 1)) & 3);
    }
    return classify_kmer(hash_no_class, kmer_hi_bits, kmer_lo_bits);
  };

  std::uint32_t w_ph = 1;
  std::deque<Kmer> window;

  auto window_add = [&] (std::uint64_t value, std::uint64_t location) -> void {
    while (!window.empty() && window.back().value > value) {
      window.pop_back();
    }
    window.emplace_back(value, location);
  };

  auto window_update = [&] (std::uint32_t position) -> void {
    while (!window.empty() && (window.front().position()) < position) {
      window.pop_front();
    }
  };

  std::uint64_t id = static_cast<std::uint64_t>(sequence->id) << 32;
  std::uint64_t is_stored = 1ULL << 63;
  std::vector<Kmer> dst;

  for (std::uint32_t i = 0; i < sequence->inflated_len; ++i) {
    std::uint64_t c = sequence->Code(i);

    if (k_ <= 32) {
      kmer_lo = ((kmer_lo << 2) | c) & mask_lo;
    } else {
      kmer_hi = ((kmer_hi << 2) | (kmer_lo >> 62));
      kmer_hi &= mask_hi;
      kmer_lo = ((kmer_lo << 2) | c);
    }

    std::uint64_t rc = c ^ 3;
    if (k_ <= 32) {
      rev_kmer_lo = (rev_kmer_lo >> 2) | (rc << (2 * (k_ - 1)));
      rev_kmer_lo &= mask_lo;
    } else {
      rev_kmer_lo = (rev_kmer_lo >> 2) | ((rev_kmer_hi & 3) << 62);
      rev_kmer_hi = (rev_kmer_hi >> 2) | (rc << (2 * (k_ - 33)));
      rev_kmer_hi &= mask_hi;
    }

    if (i >= k_ - 1U) {
      bool fwd_is_min = false;
      if (k_ <= 32) {
        fwd_is_min = kmer_lo < rev_kmer_lo;
      } else {
        if (kmer_hi < rev_kmer_hi) fwd_is_min = true;
        else if (kmer_hi > rev_kmer_hi) fwd_is_min = false;
        else fwd_is_min = kmer_lo < rev_kmer_lo;
      }
      const std::uint32_t pos = i - (k_ - 1U);
      if (fwd_is_min) {
        window_add(value_of(hash2(kmer_hi, kmer_lo), kmer_hi, kmer_lo, pos), pos << 1 | 0);
      } else {
        window_add(value_of(hash2(rev_kmer_hi, rev_kmer_lo), rev_kmer_hi, rev_kmer_lo, pos), pos << 1 | 1);
      }
    }

    if (i >= (k_ - 1U) + (w_ - 1U)) {
 //   if (i >= (k_ - 1U) + (w_ph - 1U)){
      for (auto it = window.begin(); it != window.end(); ++it) {
        if (it->value != window.front().value) {
          break;
        }
        if (it->origin & is_stored) {
          continue;
        }
        dst.emplace_back(it->value, id | it->origin);
        it->origin |= is_stored;
      }
      window_update(i - (k_ - 1U) - (w_ - 1U) + 1);
      //window_update(i - (k_ - 1U) - (w_ph - 1U) + 1);
    }
  }

  return dst;
}

template<typename RandomAccessIterator, typename Compare>
void MinimizerEngine::RadixSort(
    RandomAccessIterator first,
    RandomAccessIterator last,
    std::uint8_t max_bits,
    Compare comp) {  //  unary comparison function
  if (first >= last) {
    return;
  }

  std::vector<typename std::iterator_traits<RandomAccessIterator>::value_type> tmp(last - first);  // NOLINT
  auto begin = tmp.begin();
  auto end = tmp.end();

  std::uint64_t buckets[0x100]{};  // 256 b
  std::uint8_t shift = 0;
  for (; shift < max_bits; shift += 8) {
    std::uint64_t counts[0x100]{};
    for (auto it = first; it != last; ++it) {
      ++counts[comp(*it) >> shift & 0xFF];
    }
    for (std::uint64_t i = 0, j = 0; i < 0x100; j += counts[i++]) {
      buckets[i] = j;
    }
    for (auto it = first; it != last; ++it) {
      *(begin + buckets[comp(*it) >> shift & 0xFF]++) = *it;
    }
    std::swap(begin, first);
    std::swap(end, last);
  }

  if (shift / 8 & 1) {  // copy the sorted array for odd cases
    for (; first != last; ++first, ++begin) {
      *begin = *first;
    }
  }
}

template<typename Compare>
std::vector<std::uint64_t> MinimizerEngine::LongestSubsequence(
    std::vector<Match>::const_iterator first,
    std::vector<Match>::const_iterator last,
    Compare comp) {  // binary comparison function
  if (first >= last) {
    return std::vector<std::uint64_t>{};
  }

  std::vector<std::uint64_t> minimal(last - first + 1, 0);
  std::vector<std::uint64_t> predecessor(last - first, 0);

  std::uint64_t longest = 0;
  for (auto it = first; it != last; ++it) {
    std::uint64_t lo = 1, hi = longest;
    while (lo <= hi) {
      std::uint64_t mid = lo + (hi - lo) / 2;
      if ((first + minimal[mid])->lhs_position() < it->lhs_position() &&
          comp((first + minimal[mid])->rhs_position(), it->rhs_position())) {
        lo = mid + 1;
      } else {
        hi = mid - 1;
      }
    }

    predecessor[it - first] = minimal[lo - 1];
    minimal[lo] = it - first;
    longest = std::max(longest, lo);
  }

  std::vector<std::uint64_t> dst;
  for (std::uint64_t i = 0, j = minimal[longest]; i < longest; ++i) {
    dst.emplace_back(j);
    j = predecessor[j];
  }
  std::reverse(dst.begin(), dst.end());

  return dst;
}
}  // namespace ram
