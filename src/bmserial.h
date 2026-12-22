#ifndef BMSERIAL__H__INCLUDED__
#define BMSERIAL__H__INCLUDED__
/*
Copyright(c) 2002-2026 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

For more information please visit:  http://bitmagic.io
*/

/*! \file bmserial.h
    \brief Serialization / compression of bvector<>.
    Set theoretical operations on compressed BLOBs.
*/

/*! 
    \defgroup bvserial bvector<> serialization
    Serialization for bvector<> container
 
    \ingroup bvector
*/

#ifndef BM__H__INCLUDED__
// BitMagic utility headers do not include main "bm.h" declaration 
// #include "bm.h" or "bm64.h" explicitly 
# error missing include (bm.h or bm64.h)
#endif


#ifdef _MSC_VER
#pragma warning( push )
#pragma warning( disable : 4311 4312 4127)
#endif



#include "bmdef.h"
#include "encoding.h"
#include "bmfunc.h"
#include "bmtrans.h"
#include "bmalgo.h"
#include "bmutil.h"
#include "bmbuffer.h"
#include "bmxor.h"
#include "bmbwt.h"
#include "bmarithmetic.h"
#include "bmgaparithmetic.h"
#include "bmblockselection.h"
#include "bmperiodic.h"
#include "bmgaproute.h"
#include "bmgapxor.h"
#include "bmsblockwave.h"
#include "bmsblockhier.h"
#include "bmadaptivedelta.h"
#include <cmath>

// Development-only histories and timing. Define consistently in all translation
// units before including BM headers; applies to bvector and every sparse-vector
// serializer built on it. Aggregate counters used by codec policy remain available.
#ifndef BM_SERIALIZATION_DIAGNOSTICS
# define BM_SERIALIZATION_DIAGNOSTICS 0
#endif
#if BM_SERIALIZATION_DIAGNOSTICS
# include <chrono>
#endif


namespace bm
{

const unsigned set_compression_max = 10;     ///< Maximum supported compression level
const unsigned set_compression_default = 6; ///< Default compression level
const unsigned sparse_max_l5 = 48;  ///< Level 5 sparse block cutoff.
const unsigned sparse_max_l6 = 256; ///< Default sparse block cutoff.

/** One ordered fragment of a bvector serialization, with absolute coordinates.
    @ingroup bvserial
    The descriptor owns no memory. Keep the planned vector unchanged until all
    fragments have been serialized. The current deserializer cannot read an
    individual chunk from a multi-chunk plan. Concatenate all chunks in plan
    order before deserialization.
*/
struct bv_serialization_chunk
{
    /// A run of entire homogeneous groups or one allocated second-level array.
    enum class chunk_type : unsigned char { zero_run, full_run, superblock };

    /// Capacity for the largest header, a finite run and a terminator.
    static constexpr unsigned run_capacity = 32;

    unsigned sb_from;           ///< First top-level index.
    unsigned sb_count;          ///< Number of groups, zero for an inactive descriptor.
    unsigned max_serialize_mem; ///< Output capacity in bytes, excluding codec scratch.
    chunk_type type;            ///< Kind of fragment.
    bool last;                  ///< Owns the terminator, independent of batch size.

    /// Return true if this fragment owns the vector header.
    bool is_first() const BMNOEXCEPT { return sb_from == 0; }
};

/** Incremental plan for serializing a bvector in superblock order.
    @ingroup bvserial
    @tparam BV Source bvector type.
    Inspects pointers only. The planner borrows the immutable source and holds
    no output iterators or buffers. All enumeration methods share one cursor.
*/
template<class BV>
class bv_serialization_planner
{
public:
    typedef BV bvector_type;
    typedef bm::bv_serialization_chunk chunk_type;

    /// Create an exhausted cursor for an absent plane.
    bv_serialization_planner() BMNOEXCEPT = default;

    /// Start at group zero. The source @p bv must outlive the planner.
    explicit bv_serialization_planner(const BV& bv) BMNOEXCEPT
        : bv_(&bv) { reset(); }

    /// Return the borrowed source or null for an unbound cursor.
    const BV* source() const BMNOEXCEPT { return bv_; }

    /// Return the exclusive end in the same units as chunk.sb_from.
    unsigned group_count() const BMNOEXCEPT { return end_; }

    /// Restart enumeration and locate the last allocated group.
    void reset() BMNOEXCEPT;

    /// Advance and fill @p chunk, or return false at the end of the plan.
    bool next(chunk_type& chunk) BMNOEXCEPT;

    /// Append all remaining chunks to @p out and return the number emitted.
    template<class OutputIt>
    size_t build_plan(OutputIt out)
    { return build_plan(out, bm::set_top_array_size); }

    /** Append up to @p max_chunks descriptors starting at output iterator
        @p out. Return the number written. Resume with the next call.
    */
    template<class OutputIt>
    size_t build_plan(OutputIt out, size_t max_chunks);

private:
    const BV* bv_ = nullptr; ///< Borrowed source.
    unsigned next_ = 0; ///< First group still to emit.
    unsigned end_ = 0;  ///< Exclusive end, at least one even for an empty vector.
};

template<class BV>
void bv_serialization_planner<BV>::reset() BMNOEXCEPT
{
    if (!bv_)
    {
        return;
    }
    const auto& blocks = bv_->get_blocks_manager();
    next_ = 0;
    end_ = blocks.top_block_size();
    while (end_ && !blocks.get_topblock(end_ - 1))
    {
        --end_;
    } // while end_
    if (!end_)
    {
        end_ = 1;
    }
}

template<class BV>
bool bv_serialization_planner<BV>::next(chunk_type& chunk) BMNOEXCEPT
{
    if (next_ == end_)
    {
        return false;
    }
    using kind = chunk_type::chunk_type;
    const auto& blocks = bv_->get_blocks_manager();
    chunk.sb_from = next_;
    const auto* root = blocks.get_topblock(next_++);
    if (!root || IS_FULL_BLOCK(reinterpret_cast<const bm::word_t*>(root)))
    {
        chunk.type = root ? kind::full_run : kind::zero_run;
        while (next_ < end_ && blocks.get_topblock(next_) == root)
        {
            ++next_;
        } // while next_
        chunk.max_serialize_mem = chunk_type::run_capacity;
    }
    else
    {
        chunk.type = kind::superblock;
        unsigned real_blocks = 0;
        for (unsigned j = 0; j < bm::set_sub_array_size; ++j)
        {
            real_blocks += IS_VALID_ADDR(root[j]);
        } // for j
        // At most 256 block prefixes, finite runs, bookmarks and framing.
        chunk.max_serialize_mem = (real_blocks + 1) * bm::set_block_alloc_size;
    }
    chunk.sb_count = next_ - chunk.sb_from;
    chunk.last = next_ == end_;
    return true;
}

template<class BV>
template<class OutputIt>
size_t bv_serialization_planner<BV>::build_plan(OutputIt out, size_t max_chunks)
{
    chunk_type chunk;
    size_t count = 0;
    while (count < max_chunks && next(chunk))
    {
        *out = chunk;
        ++out;
        ++count;
    } // while count
    return count;
}

/** Codec settings replaced by a compression preset.
    @internal
    @ingroup bvserial
    A sparse writer can temporarily replace this part of its bvector serializer.
    Bookmarks, references, statistics, observers and scratch storage stay with
    the serializer. Options independent of the preset also remain in effect.
*/
struct serializer_compression_settings
{
    /** Reset all preset options, including previous customizations.
        @param level Valid compression level in [0, 10].
    */
    void init(unsigned level) BMNOEXCEPT;

    /// Enable composed BWT and periodic trials with steps one and two.
    void enable_block_selection() BMNOEXCEPT;

    unsigned compression_level_ = bm::set_compression_default; ///< Active preset.
    unsigned sparse_cutoff_ = bm::sparse_max_l6; ///< Sparse block cutoff.
    bool block_endpoint_selection_ = false; ///< Compare BIT array endpoints.
    bool gap_xor_enabled_ = false; ///< Try GAP exception coding.
    bool arithmetic_enabled_ = false; ///< Try arithmetic coding.
    bm::arithmetic_coding_mode arithmetic_coding_mode_ =
        bm::arithmetic_coding_mode::all; ///< Eligible arithmetic alphabets.

    bool sblock_correction_selection_ = false; ///< Compare correction encodings.
    bool sblock_adaptive_enabled_ = false; ///< Try adaptive superblocks.
    bool sblock_wave_enabled_ = false; ///< Try wave superblocks.
    unsigned wave_experiment_ = 0; ///< Wave selection mode.
    unsigned sblock_gap_tolerance_ = 100; ///< GAP grouping tolerance in percent.
    bool sblock_large_enabled_ = false; ///< Try large superblocks.
    bool sblock_selective_enabled_ = false; ///< Try per-block polarity.
    unsigned sblock_large_inverse_limit_ = 196607; ///< Inverse group cutoff.

    bool xor_candidate_trials_ = false; ///< Retain alternatives in new XOR models.
    bool xor_ref8_h64_ = false; ///< Permit compact masks for 8-bit references.
    bool joint_wire_ = false; ///< Share reference and residual bit packing.
    unsigned single_delta_trials_ = 0; ///< Single-reference polarity trial count.
    bool xor_gather_ = false; ///< Try parallel wave gather.
    bool gather_deltas_ = false; ///< Allow positive plane distances in gathers.
    bool gather_runner_up_ = false; ///< Try one additional gather recipe.

    bool selection_enabled_ = false; ///< Compare whole-block transforms.
    bool selection_compose_enabled_ = false; ///< Try periodic coding after BWT.
    bool selection_step2_enabled_ = false; ///< Include step-two chains.
    unsigned selection_bwt_min_gain_ = 0; ///< Required BWT saving in bytes.
    bool bwt_enabled_ = false; ///< Enable BWT trials.
    bool bwt_shared_enabled_ = false; ///< Reuse the whole-block transform.
    bm::bwt_options bwt_options_; ///< Transform sampling and diagnostics.
    bool periodic_enabled_ = false; ///< Enable periodic trials.
    bool periodic_step1_start_reduction_ = false; ///< Reduce chain starts.
    bool periodic_step1_first_start_ = false; ///< Encode first start separately.
    unsigned periodic_step1_interleaved_ = 0; ///< Start/end interleaving mode.
    bm::periodic_options periodic_options_; ///< Primary periodic search.
    bm::periodic_options step2_options_; ///< Step-two periodic search.
};

/** @internal Bvector options copied between independently owned serializers.
    @ingroup bvserial
    Applying a compression preset or switching to the NULL preset replaces
    only the compression member. The remaining options apply to every preset.
*/
struct serializer_settings
{
    bm::serializer_compression_settings compression; ///< Active preset and overrides.
    bool gap_serial_ = false; ///< Write GAP levels in the header.
    bool byte_order_serial_ = true; ///< Write byte order in the header.
    bool sb_bookmarks_ = false; ///< Enable bookmarks.
    unsigned sb_range_ = 0; ///< Requested bookmark spacing in blocks.
    bool bic_drange_ = true; ///< Reduce BIC dynamic range when possible.
    float bie_bits_per_int_ = 2.2f; ///< Estimated BIC bits per integer.
    bm::id64_t bwt_vector_index_ = 0; ///< Input ordinal for BWT observations.
    bm::id64_t periodic_vector_index_ = 0; ///< Input ordinal for periodic sampling.
    bool gap_route_diagnostics_ = false; ///< Collect GAP routing statistics.
    bool allow_stat_reset_ = true; ///< Reset compression counters on each call.
};

/// Internal lazily constructed large-superblock selection storage.
template<class BV> struct large_sblock_workspace;

/// Optional diagnostic for BIC sparse-superblock records during decoding.
struct sblock_bic_record
{
    unsigned length; ///< Number of set-bit positions in the BIC array.
    unsigned bytes;  ///< Complete encoded record, including its opcode.
};

/**
    Bit-vector serialization class.
    
    Class designed to convert sparse bit-vectors into a single block of memory
    ready for file or database storage or network transfer.
    
    Reuse of this class for multiple serializations (but not across threads).
    Scratch retains its peak capacity across calls; it does not accumulate
    encoded vectors. Large-vector scratch is released with the serializer.
    Codec storage is allocated lazily. For workloads known to use a codec on
    most blocks, speculative reservation (for example 64K positions) can avoid
    initial growth; the ordinary block-position buffer already follows this rule.

    BM_SERIALIZATION_DIAGNOSTICS defaults to 0 for all serializers, including
    sparse-vector wrappers. Set it to 1 consistently before including BM headers
    to collect development histories and timings. Such histories accumulate
    intentionally; aggregate counters required by codec selection remain enabled.
    
    @ingroup bvserial 
*/
template<class BV>
class serializer
{
    template<class SVect> friend class sparse_vector_serializer;
public:
    typedef BV                                              bvector_type;
    typedef typename bvector_type::allocator_type           allocator_type;
    typedef typename bvector_type::blocks_manager_type      blocks_manager_type;
    typedef typename bvector_type::statistics               statistics_type;
    typedef typename bvector_type::block_idx_type           block_idx_type;
    typedef typename bvector_type::size_type                size_type;

    typedef bm::bwt_statistics<allocator_type> bwt_statistics_type; ///< BWT observations using the application allocator.
    typedef bm::periodic_statistics<allocator_type> periodic_statistics_type; ///< Periodic observations using the application allocator.
    typedef bm::periodic_candidate<allocator_type> periodic_candidate_type; ///< Owned periodic chain description.
    typedef bm::heap_vector<periodic_candidate_type, allocator_type, false> periodic_candidates_type; ///< Candidate groups with owned chain storage.
    typedef bm::block_selection_statistics<BV> block_selection_statistics_type; ///< Selection diagnostics using the application allocator.
    typedef byte_buffer<allocator_type>                buffer;
    typedef bm::bv_serialization_chunk                chunk_type;
    typedef bm::bv_ref_vector<BV>                      bv_ref_vector_type;
    typedef bm::xor_sim_model<BV>                      xor_sim_model_type;

    typedef
    typename xor_sim_model_type::block_match_chain_type block_match_chain_type;
public:
    /**
        Constructor
        
        \param alloc - memory allocator
        \param temp_block - temporary block for various operations
               (if NULL it will be allocated and managed by serializer class)
        Temp block is used as a scratch memory during serialization,
        use of external temp block allows to avoid unnecessary re-allocations.
     
        Temp block attached is not owned by the class and NOT deallocated on
        destruction.
    */
    serializer(const allocator_type&   alloc  = allocator_type(),
              bm::word_t*  temp_block = 0);
    
    serializer(bm::word_t*  temp_block);

    ~serializer();

    /** Copy the effective encoding options from a configured serializer.
        @param src Idle source. Multiple workers may read it concurrently.
        External XOR references and the similarity model remain borrowed and
        must stay immutable and alive during use. Attaching references may
        allocate local XOR scratch. Select the target reference index and
        chunk after copying. Both reset to their defaults on a new copy.
        The destination keeps its allocator, buffers, counters and observers.
        Copying from self has no effect.
    */
    void copy_settings_from(const serializer& src);

    /*! @name Compression level settings                               */
    //@{

    // --------------------------------------------------------------------
    /**
        Set the compression preset (0 through 10). Default is 6.

        Level | Policy
        ----- | ------
        0 | Store without compression.
        1-2 | Lightweight RLE/GAP, hierarchical and interval encodings.
        3 | Lightweight encodings with different cutoffs.
        4 | Legacy delta transforms and Elias gamma coding.
        5 | Binary interpolative coding (BIC), light settings.
        6 | Balanced BIC settings; released wire formats only.
        7 | Endpoint/correction selection and four-reference XOR with H64, polarity and shared metadata; nibble arithmetic fallbacks for raw and 0runs blocks.
        8 | Level 7 plus parallel-wave gather XOR, adaptive nibble arithmetic, GAP-XOR, adaptive superblocks and per-block polarity.
        9 | Level 8 plus byte/nibble arithmetic competition and shared whole-block BWT and retained chain competition; minimum BWT saving 16 bytes.
        10 | Compare original and cleaned GAP arithmetic before BWT. Accept any positive BWT saving (one byte).

        Savings include complete record framing, metadata and padding. Whole
        BIT arithmetic competes after BWT. Ties favor the existing encoding.
        Chains are part of the BWT selection at levels 9 and 10.
        Levels 5-7 skip sparse grouping at 40% occupancy of nonempty blocks.
        Levels 5-10 keep a sparse record only when it is smaller than the
        plain BIT records for the occupied blocks, including opcode bytes.
        Without bookmarks, reference XOR or destructive serialization,
        levels 8-10 also try opcode 111 (bm::set_sblock_bienc_selective) for groups with
        dense blocks and up to 196607 exceptions across both polarities.
        Levels 7-10 may emit formats unsupported by older library readers.
        Higher levels increase search effort; decoding time is data dependent.

        Calling this function resets codec selectors and their preset parameters,
        including previous explicit overrides. Call individual option setters
        afterwards to customize a preset (for example the BWT minimum gain).
        Invalid levels are ignored. Level 6 remains the default.
        Reference-XOR supports the block codecs at every level.
        Superblock selection is disabled while references are attached.
        Large-count selection falls back to ordinary routing when bookmarks
        or destructive serialization are enabled.

        @param clevel Compression level in [0, 10].
        @sa get_compression_level, set_block_selection_bwt_min_gain
    */
    void set_compression_level(unsigned clevel) BMNOEXCEPT;

    /// GAP-XOR decomposition, enabled by presets 8..10. Ordinary records
    /// remain the complete-size fallback, including with reference XOR.
    void set_gap_xor_options(bool enabled)
    {
        settings_.compression.gap_xor_enabled_ = enabled;
    }

    /** Enable opcode 107 (bm::set_block_bit_0runs_arithmetic) for 0runs winners at levels 7 and higher.
        Opcode 110 (bm::set_block_gap_arithmetic) competes at Level-7 through Level-10.
        L7 requires 606 GAP words and 24 bytes saved. L8/L9/L10 require 606/234/234
        GAP words and a strictly smaller complete record.
        The level-7 and level-8 presets select pooled nibbles.
        Opcode 106 (bm::set_block_arithmetic) competes at levels 8 and higher,
        with a raw-block fallback at 7.
        @param enabled False restores the native block-codec policy.
        Apply after set_compression_level(), which installs the level default.
    */
    void set_arithmetic_coding(bool enabled) BMNOEXCEPT
        { settings_.compression.arithmetic_enabled_ = enabled; }

    /// Return the configured arithmetic option.
    bool get_arithmetic_coding() const BMNOEXCEPT
        { return settings_.compression.arithmetic_enabled_; }

    /** Select eligible arithmetic alphabets for original and residual blocks.
        @param mode Nibble-only, byte-only, or both complete candidates.
        Applies to opcodes 106 (bm::set_block_arithmetic) and 107
        (bm::set_block_bit_0runs_arithmetic). Call after set_compression_level(),
        which installs nibble at L7/L8 and all at other levels. Arithmetic
        eligibility and the enable switch are controlled separately.
    */
    void set_arithmetic_coding_mode(bm::arithmetic_coding_mode mode)
    {
        bm::serialization_require(mode == bm::arithmetic_coding_mode::nibble ||
            mode == bm::arithmetic_coding_mode::byte ||
            mode == bm::arithmetic_coding_mode::all);
        settings_.compression.arithmetic_coding_mode_ = mode;
    }

    /// Return the eligible arithmetic alphabets configured for selection.
    bm::arithmetic_coding_mode get_arithmetic_coding_mode() const BMNOEXCEPT
        { return settings_.compression.arithmetic_coding_mode_; }

    void set_gap_route_diagnostics(bool enabled) BMNOEXCEPT
        { settings_.gap_route_diagnostics_ = enabled; }
    const bm::gap_route_statistics& get_gap_route_statistics() const BMNOEXCEPT
        { return gap_route_stats_; }

    void set_sblock_correction_selection(bool enabled) BMNOEXCEPT
        { settings_.compression.sblock_correction_selection_ = enabled; }
    /// Large-count and selective inverse groups, enabled by presets 8..10. Ordinary routing
    /// is used with bookmarks, reference XOR or destructive serialization.
    void set_sblock_large_options(bool enabled) BMNOEXCEPT
        { settings_.compression.sblock_large_enabled_ = enabled; }

    /** Enable or suppress opcode 111 (bm::set_sblock_bienc_selective).
        @param enabled Allow the extra candidate in large-group selection at
        levels 8..10. Setting the compression level restores the preset.
    */
    void set_sblock_selective_options(bool enabled) BMNOEXCEPT
        { settings_.compression.sblock_selective_enabled_ = enabled; }

    void set_sblock_large_inverse_limit(unsigned limit)
    {
        bm::serialization_require(limit < bm::set_sub_total_bits / 2);
        settings_.compression.sblock_large_inverse_limit_ = limit;
    }
    void set_sblock_adaptive_options(bool enabled) BMNOEXCEPT
        { settings_.compression.sblock_adaptive_enabled_ = enabled; }
    /// Exactly score both opcode-65 layouts; ties keep the heuristic.
    void set_block_endpoint_selection(bool enabled) BMNOEXCEPT
        { settings_.compression.block_endpoint_selection_ = enabled; }

    /// Reuse original-polarity whole-block BWT for 72/96 selection.
    /// Requires whole-block composed selection; the caller retains its policy.
    void set_bwt_shared_options(bool enabled=true) BMNOEXCEPT
    {
        BM_ASSERT(!enabled || settings_.compression.selection_compose_enabled_);
        settings_.compression.bwt_shared_enabled_ = enabled;
    }


    /** Set optional exact wave-score observations.
        @param observer Synchronous borrowed callback, null disables diagnostics.
        @param context Borrowed state valid throughout serialization.
    */
    void set_wave_score_observer(
        void (*observer)(void*, const bm::sblock_wave_score_observation&), void* context)
    {
        wave_score_observer_ = observer;
        wave_score_context_ = context;
    }

    /** @brief Override the wave-superblock selection preset.
        Opcode 108 (bm::set_sblock_bienc_wave_runs) uses a flat wave map;
        opcode 109 (bm::set_sblock_bienc_wave_hierarchical) uses a hierarchy.
        @param mode 0=108 only, 1=exact 108/109, 2=109 only,
        3=occupied-block gate, 4=source-metadata tree.
    */
    void set_sblock_wave_experiment(unsigned mode)
    {
        bm::serialization_require(mode <= 4);
        settings_.compression.wave_experiment_ = mode;
    }

    /// Enable wave-superblock candidates and compare them with the ordinary record.
    void set_sblock_wave_options(bool enabled) BMNOEXCEPT
        { settings_.compression.sblock_wave_enabled_ = enabled; }

    // GAP-length tolerance for sparse-superblock grouping; 14 restores legacy routing.
    void set_sblock_gap_tolerance(unsigned percent) BMNOEXCEPT
    {
        BM_ASSERT(percent >= 14 && percent <= 100);
        settings_.compression.sblock_gap_tolerance_ = percent;
    }


    /// Enable composed step-one and step-two trials before enabling other transforms.
    void set_block_selection_step2_options();
    /// Override the complete-record BWT saving threshold after selecting
    /// level 9/10 or enabling block selection. Zero still requires a strict win.
    void set_block_selection_bwt_min_gain(unsigned bytes)
    {
        bm::serialization_require(settings_.compression.selection_enabled_ && bytes <= 65535);
        settings_.compression.selection_bwt_min_gain_ = bytes;
        selection_stats_.bwt_min_gain = bytes;
    }
    /// Step-1 formula start reduction for retained chain records.
    void set_periodic_step1_start_reduction(bool enabled) BMNOEXCEPT
        { settings_.compression.periodic_step1_start_reduction_ = enabled; }
    /// First-start metadata and bounded BIC for the remainder.
    void set_periodic_step1_first_start(bool enabled) BMNOEXCEPT
    {
        settings_.compression.periodic_step1_first_start_ = enabled;
        if (enabled)
        {
            settings_.compression.periodic_step1_start_reduction_ = true;
        }
    }
    /// BIC of interleaved step-1 starts and ends.
    /// 1=fixed interleaving, 4=choose gamma or fixed per formula.
    void set_periodic_step1_interleaved(unsigned mode)
    {
        bm::serialization_require(mode == 0 || mode == 1 || mode == 4);
        settings_.compression.periodic_step1_interleaved_ = mode;
        if (mode) set_periodic_step1_first_start(true);
    }
    const block_selection_statistics_type& get_block_selection_statistics() const BMNOEXCEPT
        { return selection_stats_; }

    void set_bwt_vector_index(bm::id64_t index) BMNOEXCEPT
        { settings_.bwt_vector_index_ = index; }
    const bwt_statistics_type& get_bwt_statistics() const BMNOEXCEPT
        { return bwt_stats_; }

    /// Independent periodic-chain predictor; ordinary block wins ties.
    void set_periodic_options(const bm::periodic_options& options)
    {
        bm::serialization_require(!settings_.compression.bwt_enabled_ &&
              options.min_step >= 1 &&
              options.min_step <= options.max_step &&
              options.max_step <= 128u && options.min_length >= 4 &&
              options.max_chains >= 1 && options.max_chains <= 256 &&
              options.max_holes <= 1 && options.sample >= 1 &&
              options.order == 1 && options.trial_budget >= 1 &&
              options.trial_budget <= 65535 && options.formula_chains >= 1 &&
              options.formula_chains <= 256);
        settings_.compression.periodic_options_ = options;
        settings_.compression.periodic_enabled_ = true;
    }
    void set_periodic_vector_index(bm::id64_t index) BMNOEXCEPT
        { settings_.periodic_vector_index_ = index; }
    const periodic_statistics_type& get_periodic_statistics() const BMNOEXCEPT
        { return periodic_stats_; }

    /**
        Get current compression level.
    */
    unsigned get_compression_level() const BMNOEXCEPT
        { return settings_.compression.compression_level_; }


    /**
        @brief enable/disable dynamic range reduction for BIC compression where possible.
        Default setting for high (> 5) compression levels is true. Using DR reduce is in many cases
        improves compression (at some cost).
     */
    void set_bic_dynamic_range_reduce(bool flag) BMNOEXCEPT
        { settings_.bic_drange_ = flag; }

    /**
        @brief Coeffcicient to help choose if bit-block should be encoded using binary interpolative coder
        @param bie_bits_per_int - should be between [2.2 ... 3.8] where 2.2 represents better (slower)
                 compression and 3.8 - lower compression rate, but faster.
        Going from 2.2 to 2.5 is often makes compression substantially faster (without big loss of size)
        Default setting uses maximum comression settings.
    */
    void set_bic_coeff(float bie_bits_per_int) BMNOEXCEPT
        { settings_.bie_bits_per_int_ = bie_bits_per_int; }

    //@}

    
    // --------------------------------------------------------------------
    /*! @name Serialization Methods                                      */
    //@{

    /** Select a copy of @p chunk from a bv_serialization_planner.
        Every subsequent serialize() writes this fragment until replaced or
        unset. Use the same immutable source, compatible settings and reference
        bindings for all fragments. Each concurrent caller needs its own
        serializer and output. Concatenate in plan order without separators.
        Destructive serialization is unavailable while a chunk is selected.
    */
    void set_chunk(const chunk_type& chunk);

    /// Resume whole-vector serialization, retaining settings and scratch.
    void unset_chunk() BMNOEXCEPT { chunk_.sb_count = 0; }

    /**
        Bitvector serialization into memory block
        
        @param bv - input bitvector
        @param buf - out buffer (pre-allocated)
           No range checking is done in this method. 
           It is responsibility of caller to allocate sufficient 
           amount of memory using information from calc_stat() function.        
        
        @param buf_size - size of the output buffer. For a selected chunk
                          provide at least its max_serialize_mem bytes.
        
       @return Size of serialization block.
       @sa calc_stat     
    */
    size_type serialize(const BV& bv,
                        unsigned char* buf, size_t buf_size);
    
    /**
        Bitvector serialization into buffer object (resized automatically)
     
        @param bv       - input bitvector
        @param buf      - output buffer object
        @param bv_stat  - input (optional) bit-vector statistics object
                          if NULL, serialize will compute the statistics.
                          A selected chunk supplies its own estimate instead.
    */
    void serialize(const BV& bv,
                   typename serializer<BV>::buffer& buf,
                   const statistics_type* bv_stat = 0);
    
    /**
        bvector serialization into buffer object (resized automatically)
        Input bit-vector gets optimized and then destroyed, content is
        NOT guaranteed after this operation.
        Effectively it moves data into the buffer.

        The reason this operation exsists is because it is faster to do
        all three operations in one single pass.
        This is a destructive serialization!

        @param bv       - input/output bitvector
        @param buf      - output buffer object
    */
    void optimize_serialize_destroy(BV& bv,
                                    typename serializer<BV>::buffer& buf);

    //@}
    // --------------------------------------------------------------------

    /**
        Return serialization counter vector
        @internal
    */
    const size_type* get_compression_stat() const BMNOEXCEPT
                                    { return compression_stat_; }

    /**
        Enable/disable statistics reset on each serilaization
     */
    void allow_stat_reset(bool allow) BMNOEXCEPT
        { settings_.allow_stat_reset_ = allow; }

    /// Reset all accumulated compression statistics
    void reset_compression_stats() BMNOEXCEPT;

    /**
        Set GAP length serialization (serializes GAP levels of the original vector)
                
        @param value - when TRUE serialized vector includes GAP levels parameters
    */
    void gap_length_serialization(bool value) BMNOEXCEPT;
    
    /**
        Set byte-order serialization (for cross platform compatibility)
        @param value - TRUE serialization format includes byte-order marker
    */
    void byte_order_serialization(bool value) BMNOEXCEPT;

    /**
        Add skip-markers to serialization BLOB for faster range decode
        at the expense of some BLOB size increase

        @param enable - TRUE searilization will add bookmark codes
        @param bm_interval - bookmark interval in (number of blocks)
        suggested values between 4 and 512 (block size is 64K bits)
        smaller interval means more bookmarks added to the skip list 
        allows faster range deserialization at the expense of  
        somewhat increased BLOB size.
    */
    void set_bookmarks(bool enable, unsigned bm_interval = 256) BMNOEXCEPT;

    /**
        Fine tuning for Binary Interpolative Compression (levels 5+)
        The parameter sets average population count per block (64Kbits) 
        below which block is considered very sparse. 
        If super block (group of 256 blocks) is very sparse it applies 
        block size expansion (for the compression purposes) to 
        improve compression rates.
        Zero disables count-based sparse grouping while retaining the block
        statistics survey (independent large-superblock selection is unchanged).
    */
    void set_sparse_cutoff(unsigned cutoff) BMNOEXCEPT;

    /**
        Attach collection of reference vectors for XOR serialization
        (no transfer of ownership for the pointers)
        @internal
    */
    void set_ref_vectors(const bv_ref_vector_type* ref_vect);

    /**
        Calculate XOR similarity model for ref_vector
        refernece vector must be associated before

        @param sim_model - [out] similarity model to compute
        @param ref_vect - [in] reference vectors
        @param params - parameters to regulate search depth
        @return true - if similarity model created successfully

        @sa set_ref_vectors
        @internal
     */
    bool compute_sim_model(xor_sim_model_type&       sim_model,
                           const bv_ref_vector_type& ref_vect,
                           const bm::xor_sim_params& params);

    /** Apply serializer search policy to a new model build.
        @param model Destination whose four-candidate flag is updated.
        @param params Input/output search bounds; an explicit admission ceiling is preserved.
    */
    void configure_xor_search(xor_sim_model_type& model, bm::xor_sim_params& params) const;
    /// Return whether this serializer requests wave gather.
    bool gather_enabled() const BMNOEXCEPT
        { return settings_.compression.xor_gather_; }
    /// Return whether this serializer requests the optional runner-up search.
    bool gather_runner_enabled() const BMNOEXCEPT
        { return settings_.compression.gather_runner_up_; }

    /**
        Atach XOR similarity model (must be computed by the same ref vector)
        @internal
     */
    void set_sim_model(const xor_sim_model_type* sim_model) BMNOEXCEPT;

    /** Enable four-recipe reference-XOR trials for models built by this serializer.
        Call before compute_sim_model(). Enabled by the level 7 and higher presets.
        @param enabled Preserve incumbent plus up to three estimated alternatives.
        Existing codecs, estimator, search bounds and wire format are unchanged.
    */
    void set_xor_candidate_trials(bool enabled) BMNOEXCEPT
        { settings_.compression.xor_candidate_trials_ = enabled; }

    /** Enable opcode 99 (bm::set_block_xor_ref8_h64) for single masked references.
        @param enabled Allow the H64 mask when strictly smaller than eight bytes.
    */
    void set_xor_ref8_h64(bool enabled) BMNOEXCEPT
        { settings_.compression.xor_ref8_h64_ = enabled; }

    /** Enable parallel-wave gather XOR trials, enabled at levels 8 and higher.
        Parallel gather records use opcode 102 (bm::set_block_xor_parallel_gather).
        Reference metadata and the residual share one bit accumulator.
        Reference waves retain the target wave position; no permutation is used.
        The legacy layout uses opcode 100 (bm::set_block_xor_gather).
        @param enabled Search sixteen subsequent reference rows for each parallel wave.
        @param positive_deltas Permit relative IDs when the reader knows the target row.
        Trials current, sparse and dense polarity against the existing block winner.
        Requires attached references and a similarity model.
    */
    void set_xor_gather(bool enabled, bool positive_deltas = false) BMNOEXCEPT
    {
        settings_.compression.xor_gather_ = enabled;
        settings_.compression.gather_deltas_ = positive_deltas;
    }

    /** Enable the experimental pooled-score runner-up trial for parallel gather.
        @param enabled Try one wave substitution on winning opcode 102 records.
        Apply after setting the compression level and enabling reference XOR.
    */
    void set_xor_gather_runner_up(bool enabled) BMNOEXCEPT
        { settings_.compression.gather_runner_up_ = enabled; }

    /** @internal Borrowed view of one completed XOR trial.
        @ingroup bvserial
        Residual storage is valid only during the observer call; null for EQ.
    */
    struct xor_trial_observation
    {
        const bm::word_t* residual; ///< Borrowed residual BIT block, or null for EQ.
        size_type plane; ///< Original source plane number.
        block_idx_type block; ///< Block number within the source plane.
        unsigned candidate; ///< Zero denotes incumbent, 1..3 alternatives.
        unsigned chain_size; ///< Number of references in this recipe.
        size_t overhead; ///< Complete reference/mask/chain header bytes.
        size_t bytes; ///< Complete trial record bytes.
        size_t plain_bytes; ///< Ordinary block encoding bytes.
        unsigned opcode; ///< First residual opcode; zero for EQ.
        unsigned reference_opcode; ///< Reference token before the residual.
        bm::id64_t single_mask; ///< Single-reference wave mask, zero for chains and equality.
    };

    /** Set an optional development observer; null disables diagnostics.
        @param observer Callback invoked after each completed trial, before selection.
        @param context Borrowed state passed to observer, valid through serialization.
        The callback must not mutate the serializer or borrowed residual. Timing
        measurements should disable it. Observer exceptions propagate to the caller.
    */
    void set_xor_trial_observer(void (*observer)(void*, const xor_trial_observation&),
                                void* context = nullptr) BMNOEXCEPT
    {
        xor_trial_observer_ = observer;
        xor_trial_context_ = context;
    }

    /** @internal Borrowed view of a completed arithmetic mode trial.
        @ingroup bvserial
        The block remains valid only during the observer call.
    */
    struct arithmetic_trial_observation
    {
        const bm::word_t* block; ///< Original or XOR residual BIT block.
        block_idx_type block_index; ///< Block number within its plane.
        unsigned mode; ///< Zero for pooled nibbles, one for bytes.
        unsigned payload_bits; ///< Actual coded bits including lookahead.
        size_t record_bytes; ///< Candidate size including known shared coordinates.
        size_t incumbent_bytes; ///< Best size before this mode trial.
    };

    /** Observe completed arithmetic trials for development diagnostics.
        @param observer Borrowed callback, or null to disable observations.
        @param context Borrowed callback state valid during serialization.
    */
    void set_arithmetic_trial_observer(
        void (*observer)(void*, const arithmetic_trial_observation&),
        void* context = nullptr) BMNOEXCEPT
    {
        arithmetic_trial_observer_ = observer;
        arithmetic_trial_context_ = context;
    }

    /** @internal Reference-XOR selection counters.
        @ingroup bvserial
    */
    struct xor_trial_statistics
    {
        bm::id64_t blocks = 0; ///< Blocks with an incumbent XOR recipe.
        bm::id64_t alternatives = 0; ///< Additional recipes actually encoded.
        bm::id64_t changed = 0; ///< Blocks improved by an alternative.
        bm::id64_t saved_bytes = 0; ///< Complete bytes saved versus incumbent selection.
    };

    /** Return counters since reset_compression_stats(); borrowed until reset.
        @return Read-only selection counters, accumulated across planes.
    */
    const xor_trial_statistics& get_xor_trial_statistics() const BMNOEXCEPT
        { return xor_trial_stats_; }



    /**
        Set current index in rer.vector collection
        (not a row idx or plain idx)
    */
    void set_curr_ref_idx(size_type ref_idx) BMNOEXCEPT;


    /** Serialize to a buffered output channel. Success means accepted, not
        completed: the caller must call out.finish() to observe deferred errors.
        The channel borrows working memory only for this call. flush(), patch()
        and unbind_buffer() must retain no references to borrowed bytes, even
        on failure. Storage exceptions propagate outside the RAM coding helpers.

        Use bm::null_encoder to measure the exact size without storing the BLOB.
        OUT protocol (see bm::streams_encoder in bmfio.h):
        - bind_buffer(ptr, capacity), unbind_buffer(): non-throwing borrow/release.
        - get_encoder(): stable bm::encoder& throughout this call, including
          after flush/reserve; all ordinary coding takes place in this RAM area.
        - size(): logical byte offset, including currently buffered bytes.
        - flush(): accept bytes and make the working buffer immediately reusable.
        - patch(offset, ptr, count): accept a replacement at a logical offset,
          retaining no caller memory and preserving append position/write order.
        - reserve(buffer, capacity): at a safe boundary, flush before growing the
          serializer-owned BM buffer and rebind the RAM encoder if necessary.
        - is_good(): no observed channel failure; false/exception stops emission.
        - finish(): caller-owned completion barrier, never called by serialize().
        flush, patch and reserve return bool. The serializer does not retry a
        failed operation. On failure, the destination may contain a partial BLOB.
    */
    template<class OUT> bool serialize(const BV& bv, OUT& out);
    template<class OUT> bool serialize_and_finish(const BV& bv, OUT& out)
        { return serialize(bv, out) && out.finish(); }

protected:
    template<class OUT> bool serialize_to(const BV& bv, OUT& out);

    /** Encode absolute blocks in [@p from, @p to) of @p bv into @p out.
        Populate @p survey for the last visited group. Return false on I/O failure.
    */
    template<class OUT>
    bool serialize_blocks(const BV& bv, OUT& out, block_idx_type from,
                          block_idx_type to, bm::bv_sub_survey& survey);

    /** Encode the selected fragment of @p bv in retained storage, including
        its own framing. Return bytes to append from chunk_buffer_.
    */
    size_t serialize_chunk(const BV& bv);

    /// Append a finite run of @p n blocks to @p enc, FULL if @p ones, ZERO otherwise.
    static void write_run(bm::encoder& enc, block_idx_type n, bool ones);

    /// Return whether the current settings allow large group replacement.
    bool use_large_sblocks() const BMNOEXCEPT
    {
        return settings_.compression.sblock_large_enabled_ && !ref_vect_ &&
               !settings_.sb_bookmarks_ && !free_;
    }

    /// Upper bound on the ordinary sparse BIC trial with metadata and padding.
    static constexpr size_t sparse_trial_capacity =
        size_t(bm::gap_max_bits) * sizeof(unsigned) + 1024;

    /// Allocate serialization temp buffers
    void alloc_temp_buffers();

    /**
        Encode serialization header information
    */
    void encode_header(const BV& bv, bm::encoder& enc) BMNOEXCEPT;
    
    /*! Encode GAP block */
    void encode_gap_block(const bm::gap_word_t* gap_block, bm::encoder& enc);
    void encode_gap_xor_block(const bm::gap_word_t* gap_block, bm::encoder& enc);
    /// Encode blk at nb using sub_stat into enc. try_gap also compares the GAP
    /// representation of BIT residuals. defer_transforms leaves the ordinary
    /// record in enc for level 10 GAP trials. Return a zero/full sentinel or zero.
    unsigned char encode_native_block(const bm::word_t* blk,
        const bm::bv_sub_survey& sub_stat, block_idx_type nb, bm::encoder& enc,
        bool try_gap, bool defer_transforms = false);

    /** @internal Alternate metadata layout for the same residual candidates.
        @ingroup bvserial
    */
    struct residual_layout
    {
        unsigned char* begin; ///< Borrowed start of winner storage.
        bm::encoder* encoder; ///< Borrowed retained winner storage.
        unsigned metadata_bits; ///< Following shared metadata, or ~0u.
        size_t best_size; ///< Complete incumbent score.
        size_type stats[256]; ///< Incumbent compression counters.
    };

    /** Compare opcode 110 (bm::set_block_gap_arithmetic) with a GAP record.
        Level 10 also scores the original chain when cleanup produced exceptions.

        @param blk Original or residual block, before GAP cleanup.
        @param enc Writable record channel.
        @param begin Incumbent opcode position, borrowed until replacement.
        @param before Compression counters before this record.
        @param shared_meta_bits Following shared metadata extent, or ~0u.
        @param alternate Optional alternate layout, with its own gain cutoff.
    */
    void try_gap_arithmetic(const bm::word_t* blk, bm::encoder& enc,
        unsigned char* begin, const size_type* before, unsigned shared_meta_bits,
        residual_layout* alternate);

    /** Parse the incumbent's frozen GAP base and borrowed exception bit views.
        @param data Borrowed complete record; remains valid until trial encoding finishes.
        @param size Complete record byte count.
        @return True for supported 61/62/94 records, false for other incumbents.
        Populates retained gap_arithmetic_workspace_; changes no source bytes.
    */
    bool parse_gap_arithmetic(const unsigned char* data, size_t size);

    /** Retain a candidate if it improves the alternate layout.
        @param layout Optional borrowed alternate winner.
        @param data Borrowed record bytes.
        @param size Record byte length.
        @param padding Retained accumulator padding.
        @param stats Candidate compression counters.
    */
    static void score_residual_layout(residual_layout* layout,
        const unsigned char* data, size_t size, unsigned padding,
        const size_type* stats);

    /** Compare the native winner with complete arithmetic trials.
        @param blk Borrowed original or residual block.
        @param sub_stat Existing block survey.
        @param nb Logical block coordinate.
        @param enc Borrowed writable candidate encoder.
        @param try_gap Also compare a GAP representation of BIT residuals.
        @param shared_meta_bits Known following metadata bits, or ~0u for
            standalone scoring. Shared scores include final joint-word padding.
        @param allow_raw_fallback Permit whole-block arithmetic at L7.
        @param alternate Optional alternate metadata layout, scored independently.
        @return Caller-owned zero/full sentinel, or zero for an encoded block.
    */
    unsigned char encode_selected_block(const bm::word_t* blk,
        const bm::bv_sub_survey& sub_stat, block_idx_type nb, bm::encoder& enc,
        bool try_gap = false, unsigned shared_meta_bits = ~0u,
        bool allow_raw_fallback = true, residual_layout* alternate = nullptr);

    /** Score a residual record including any following shared metadata.
        @param data Borrowed encoded record of size bytes.
        @param size Standalone record size.
        @param padding Unused bits in the last accumulator word.
        @param shared_meta_bits Following metadata bits, or ~0u for standalone.
        @return Complete size for comparing candidates in this context.
    */
    static size_t arithmetic_record_size(const unsigned char* data, size_t size,
                                         unsigned padding, unsigned shared_meta_bits);

    /** Compare both whole-block arithmetic modes with an existing winner.
        @param blk Borrowed BIT block.
        @param nb Block coordinate for trial observers.
        @param enc Destination containing the incumbent record.
        @param begin Start of that record in enc.
        @param best_size Incumbent score, updated on a strict improvement.
        @param before Compression counters immediately before the record.
        @param shared_meta_bits Following metadata bits, or ~0u for standalone.
        @param alternate Optional alternate layout for these same trial bytes.
        Requires initialized arithmetic candidate storage and incumbent counters.
    */
    void try_block_arithmetic(const bm::word_t* blk, block_idx_type nb,
        bm::encoder& enc, unsigned char* begin, size_t& best_size,
        const size_type (&before)[256], unsigned shared_meta_bits,
        residual_layout* alternate = nullptr);

    /*! Encode GAP block with Elias Gamma coder */
    void gamma_gap_block(const bm::gap_word_t* gap_block,
                         bm::encoder&          enc) BMNOEXCEPT;

    /**
        Encode GAP block as delta-array with Elias Gamma coder
    */
    void gamma_gap_array(const bm::gap_word_t* gap_block, 
                         unsigned              arr_len, 
                         bm::encoder&          enc,
                         bool                  inverted = false) BMNOEXCEPT;
    
    /// Encode bit-block as an array of bits
    void encode_bit_array(const bm::word_t* block,
                          bm::encoder& enc, bool inverted) BMNOEXCEPT;
    
    void gamma_gap_bit_block(const bm::word_t* block,
                             bm::encoder&      enc) BMNOEXCEPT;
    
    void gamma_arr_bit_block(const bm::word_t* block,
                          bm::encoder& enc, bool inverted) BMNOEXCEPT;

    void bienc_arr_bit_block(const bm::word_t* block,
                             bm::encoder& enc, bool inverted) BMNOEXCEPT;

    void bienc_arr_sblock(const BV& bv, unsigned sb,
                          bm::encoder& enc, int correction_mode = -1);
    bool try_sblock_wave(const BV& bv, unsigned sb, unsigned len, bm::encoder& enc,
                         unsigned char* begin, size_t rival_bytes);
    void bienc_arr_sblock_select(const BV& bv, unsigned sb,
                                 bm::encoder& enc);

    void bienc_gaps_sblock(const BV& bv, unsigned sb,
                           const bm::bv_sub_survey& sub_stat,
                           bm::encoder& enc) BMNOEXCEPT;

    /// encode bit-block as interpolated bit block of gaps
    void bienc_gap_bit_block(const bm::word_t* block,
                             bm::encoder& enc) BMNOEXCEPT;

    /// encode bit-block as interpolated bit block of gaps
    bool bienc_gap_bit_block_enc(unsigned len,
                             bm::encoder& enc) BMNOEXCEPT;


    void interpolated_arr_bit_block(const bm::word_t* block,
                            bm::encoder& enc, bool inverted);

    bool interpolated_arr_bit_block_v3(bm::encoder& enc,
                                       const bm::word_t* block,
                                       bool inverted);

    bool interpolated_arr_bit_block_v3s(bm::encoder& enc,
                                        const bm::word_t* block,
                                        bool inverted);

    /// encode bit-block as interpolated gap block
    void interpolated_gap_bit_block(const bm::word_t* block,
                                    bm::encoder&      enc) BMNOEXCEPT;

    /**
        Encode GAP block as an array with binary interpolated coder
    */
    void interpolated_gap_array(const bm::gap_word_t* gap_block,
                                unsigned              arr_len,
                                bm::encoder&          enc,
                                bool                  inverted) BMNOEXCEPT;
    void interpolated_gap_array_v0(const bm::gap_word_t* gap_block,
                                   unsigned              arr_len,
                                   bm::encoder&          enc,
                                   bool                  inverted) BMNOEXCEPT;


    /*! Encode GAP block with using binary interpolated encoder */
    void interpolated_encode_gap_block(const bm::gap_word_t* gap_block,
                                       bm::encoder& enc, unsigned len);

    /*! Encode GAP block with using binary interpolated encoder v3 */
    bool interpolated_encode_gap_block_v3(const bm::gap_word_t* gap_block,
                                          bm::encoder& enc, unsigned len);

    void interpolated_encode_gap_block_v3s(const bm::gap_word_t* gap_block,
                                           bm::encoder& enc, unsigned len);

    /**
        Encode BIT block with repeatable runs of zeroes
    */
    void encode_bit_interval(const bm::word_t* blk, 
                             bm::encoder&      enc,
                             unsigned          size_control) BMNOEXCEPT;
    /**
        Encode bit-block using digest (hierarchical compression)
    */
    void encode_bit_digest(const bm::word_t*  blk,
                           bm::encoder&       enc,
                           bm::id64_t         d0) BMNOEXCEPT;
    /**
        Encode XOR match chain
     */
    void encode_xor_match_chain(bm::encoder& enc,
                            const block_match_chain_type& mchain) BMNOEXCEPT;

    /**
        Determine best representation for GAP block based
        on current set compression level
     
        @return  set_block_bit, set_block_bit_1bit, set_block_arrgap
                 set_block_arrgap_egamma, set_block_arrgap_bienc
                 set_block_arrgap_inv, set_block_arrgap_egamma_inv
                 set_block_arrgap_bienc_inv, set_block_gap_egamma
                 set_block_gap_bienc
     
        @internal
    */
    unsigned char
    find_gap_best_encoding(const bm::gap_word_t* gap_block) BMNOEXCEPT;
    
    /// Encode one block; return zero/full sentinels for caller-owned run coding.
    unsigned char encode_block(const bm::word_t* blk,
                               const bm::bv_sub_survey& sub_stat,
                               block_idx_type nb, bm::encoder& enc);
    /** @internal Pack a residual and reference metadata using one final accumulator flush.
        @param trial Borrowed candidate encoder, updated in place.
        @param meta Start of the padded reference bit stream.
        @param meta_bits Number of meaningful reference bits.
        @param residual Start of the encoded residual opcode.
        @param record Start of the complete XOR record.
        @return True if the supported residual was repacked; false preserves it.
    */
    /** Count supported residual body bits for final shared-record scoring.
        @param residual Borrowed record including its opcode.
        @param size Complete standalone residual bytes.
        @param padding Retained final padding, ignored by byte-oriented codecs.
        @param count Receives meaningful body bits, excluding the opcode.
        @return True when shared packing supports this opcode.
    */
    static bool xor_residual_bits(const unsigned char* residual, size_t size,
                                  unsigned padding, unsigned& count);

    bool pack_shared_xor_residual(bm::encoder& trial, unsigned char* meta,
        unsigned meta_bits, unsigned char* residual, unsigned char* record);

    /** Compare gather records with the already encoded block, preserving stats on rejection.
        @param blk Original BIT block, borrowed.
        @param sub_stat Existing block survey.
        @param nb Block index.
        @param rank One-based digest rank, or zero if the block is unindexed.
        @param begin Start of the existing winner in enc.
        @param before Compression counters before the baseline block.
        @param enc Writable output, positioned after the winner.
    */
    void encode_gather_block(const bm::word_t* blk, const bm::bv_sub_survey& sub_stat,
                            block_idx_type nb, size_type rank, unsigned char* begin,
                            const size_type* before, bm::encoder& enc);

    void encode_xor_block(const bm::word_t* blk,
                         const bm::bv_sub_survey& sub_stat, block_idx_type nb,
                         const block_match_chain_type& mchain, bm::encoder& enc);

    /** @internal Native record shared by periodic and BWT selection.
        @ingroup bvserial
    */
    struct native_block_record
    {
        unsigned char* data; ///< Borrowed retained byte storage.
        size_t size; ///< Encoded record bytes.
        unsigned padding; ///< Retained accumulator padding.
        size_type stats[256]; ///< Counters after native encoding.
    };

    /** Compare BWT with a native record.
        @param blk Borrowed BIT block.
        @param sub_stat Existing survey.
        @param nb Block coordinate.
        @param enc Borrowed candidate destination.
        @param transformed_out Optional transformed-block output.
        @param primary_out Primary index paired with transformed_out.
        @param baseline Optional native record for this same block.
        @param transformed_baseline Optional output snapshot with caller-owned
            writable storage for the transformed block's native record.
        @return Caller-owned zero/full sentinel, or zero.
    */
    unsigned char encode_bwt_block(const bm::word_t* blk,
                         const bm::bv_sub_survey& sub_stat, block_idx_type nb,
                         bm::encoder& enc, bm::word_t* transformed_out = 0,
                         unsigned short* primary_out = 0,
                         const native_block_record* baseline = nullptr,
                         native_block_record* transformed_baseline = nullptr);
    /** Compare periodic transforms with native encoding.
        @param blk Borrowed BIT block.
        @param sub_stat Existing survey.
        @param nb Block coordinate.
        @param enc Borrowed candidate destination.
        @param override_options Optional search policy.
        @param baseline_out Optional native snapshot with caller-owned writable
            data storage large enough for one complete native record.
        @param baseline Optional native input record for the same BIT block.
        @return Caller-owned zero/full sentinel, or zero.
    */
    unsigned char encode_periodic_block(const bm::word_t* blk,
                         const bm::bv_sub_survey& sub_stat, block_idx_type nb,
                         bm::encoder& enc,
                         const bm::periodic_options* override_options = nullptr,
                         native_block_record* baseline_out = nullptr,
                         const native_block_record* baseline = nullptr);

    /** Compare periodic and BWT candidates for BIT block blk at nb using
        sub_stat. Replace the pending record in enc only on improvement.
        @param blk Borrowed source block, unchanged by candidate trials.
        @param sub_stat Input block survey.
        @param nb Block index.
        @param enc Pending output channel, before any flush.
        @param prepared Optional start of a completed level-10 baseline in enc.
        @param prior Counters before that baseline, required with prepared.
        @param shared_meta_bits Following shared bits or ~0u for standalone.
        @param alternate Optional independent layout for shared XOR coordinates.
        @return Zero for a record or the caller-owned zero/full sentinel.
    */
    unsigned char encode_selection_block(const bm::word_t* blk,
                         const bm::bv_sub_survey& sub_stat, block_idx_type nb,
                         bm::encoder& enc, unsigned char* prepared = nullptr,
                         const size_type* prior = nullptr, unsigned shared_meta_bits = ~0u,
                         residual_layout* alternate = nullptr);
    size_t encode_bwt_shared_candidate(const bm::word_t* transformed, unsigned short primary,
                         bm::encoder& enc, size_t comparison_size, size_t nonbwt_size);
    /// Determine best representation for a bit-block
    unsigned char find_bit_best_encoding(
                            const bm::word_t* block,
                            const bm::bv_sub_survey& sub_stat,
                            block_idx_type           nb) BMNOEXCEPT;

    /// Determine best representation for a bit-block (level 5)
    unsigned char find_bit_best_encoding_l5(
                            const bm::word_t*        block,
                            const bm::bv_sub_survey& sub_stat,
                            block_idx_type           nb) BMNOEXCEPT;

    void reset_models() BMNOEXCEPT { mod_size_ = 0; }
    void add_model(unsigned char mod, unsigned score) BMNOEXCEPT;
protected:

    /// Bookmark state structure
    struct bookmark_state
    {
        bookmark_state(block_idx_type nb_range) BMNOEXCEPT
            : ptr_(0), nb_(0),
              nb_range_(nb_range), bm_type_(0)
        {
            min_bytes_range_ = nb_range * 8;
            if (min_bytes_range_ < 512)
                min_bytes_range_ = 512;

            if (nb_range < 15)
                bm_type_ = 2;  // 16-bit offset
            else
            if (nb_range < 255)
                bm_type_ = 1; // 24-bit offset
        }

        size_t          ptr_; ///< absolute channel offset (zero means inactive)
        block_idx_type  nb_;  ///< bookmark block idx
        block_idx_type  nb_range_; ///< target bookmark range in blocks
        unsigned        bm_type_;  ///< 0:32-bit, 1: 24-bit, 2: 16-bit
        size_t          min_bytes_range_; ///< minumal distance (bytes) between marks
    };

    /**
       Check if bookmark needs to be placed and if so, encode it 
       into serialization BLOB

       @param nb - block idx
       @param bookm - bookmark state structure
       @param out - buffered output channel
    */
    template<class OUT>
    static bool process_bookmark(block_idx_type nb, bookmark_state& bookm, OUT& out);

    /**
        Compute digest based XOR product, place into tmp XOR block
    */
    void xor_tmp_product(
                    const bm::word_t* s_block,
                    const block_match_chain_type& mchain,
                    unsigned i, unsigned j) BMNOEXCEPT;

private:
    bm::serializer_settings settings_; ///< Copyable encoding options.

    /// Update the selection policy recorded with the local counters.
    void sync_selection_settings() BMNOEXCEPT;

    /** Copy options from @p src and clear the destination's task selection.
        Sparse serializers bind their own XOR references separately.
    */
    void copy_options_from(const serializer& src) BMNOEXCEPT;

    buffer large_sblock_storage_; ///< Allocator-owned storage for the lazy selection workspace.
    bm::large_sblock_workspace<BV>* large_sblock_workspace_ = nullptr; ///< Constructed workspace, or null.
    /// Lazily construct and return exclusive large-superblock selection scratch.
    bm::large_sblock_workspace<BV>& large_sblock_scratch();
    void select_large_sblocks(const BV& bv, buffer& baseline, buffer& selected);
    /** Try the large encodings of absolute group @p sb in @p bv with @p count
        set bits. Return the best record in retained scratch and set @p bytes
        to its length, or return null if no candidate qualifies.
    */
    const unsigned char* large_sblock_candidate(const BV& bv, unsigned sb,
                                                unsigned count, size_t& bytes);
    bm::heap_vector<unsigned char, allocator_type, true> sblock_correction_record_;
    void (*wave_score_observer_)(void*, const bm::sblock_wave_score_observation&) = nullptr; ///< Optional search observer.
    void* wave_score_context_ = nullptr; ///< Borrowed observer state.
    bm::sblock_hier_model<allocator_type> hier_model_; ///< Retained hierarchical wave workspace.
    bm::sblock_wave_adaptive_model<allocator_type> sblock_wave_model_; ///< Reused opcode 108 workspace.
    bm::heap_vector<unsigned, allocator_type, true> sblock_original_values_;
    buffer sblock_adaptive_buffer_;
    buffer sblock_adaptive_best_buffer_;
    bm::heap_vector<unsigned, allocator_type, true> sblock_adaptive_values_;
    bm::heap_vector<unsigned, allocator_type, true> sblock_adaptive_corrections_;
    bm::heap_vector<unsigned char, allocator_type, true> residual_layout_buffer_; ///< Retained alternate-layout winner.
    bm::heap_vector<unsigned char, allocator_type, true> arithmetic_candidate_; ///< Retained trial bytes.
    bm::heap_vector<bm::word_t, allocator_type, true> arithmetic_words_; ///< Retained copied-word workspace for opcode 107.
    bm::heap_vector<bm::gap_word_t, allocator_type, true> arithmetic_runs_; ///< Retained run lengths for opcode 107.
    bm::gap_arithmetic_encoder_workspace<allocator_type> gap_arithmetic_workspace_; ///< Retained opcode-110 trials.
    void (*arithmetic_trial_observer_)(void*, const arithmetic_trial_observation&) = nullptr; ///< Optional completed-trial callback.
    void* arithmetic_trial_context_ = nullptr; ///< Borrowed callback state.
    bm::gap_route_statistics gap_route_stats_;
    // Fixed block bounds permit an optional speculative reservation at startup.
    // Lazy allocation keeps unused codecs cheap; subsequent calls retain capacity.
    bm::heap_vector<bm::gap_word_t, allocator_type, true> gap_xor_cleaned_; ///< Cleaned GAP scratch.
    bm::heap_vector<bm::gap_word_t, allocator_type, true> gap_xor_positions_; ///< Exception positions.
    bm::heap_vector<bm::gap_word_t, allocator_type, true> gap_xor_corrected_; ///< Delta-corrected positions.
    buffer gap_xor_best_buffer_;
    serializer(const serializer&);
    serializer& operator=(const serializer&);
    
private:
    typedef bm::bit_out<bm::encoder>                        bit_out_type;
    typedef bm::gamma_encoder<bm::gap_word_t, bit_out_type> gamma_encoder_func;
    typedef bm::heap_vector<bm::gap_word_t, allocator_type, true> block_arridx_type;
    typedef bm::heap_vector<unsigned, allocator_type, true> sblock_arridx_type;
    typedef typename allocator_type::allocator_pool_type    allocator_pool_type;

private:
    bm::id64_t bwt_full_transforms_ = 0;
    buffer bwt_unpacked_trial_buffer_;
    block_selection_statistics_type selection_stats_;
    bm::bwt_block_observation last_bwt_observation_; ///< Current candidate metadata, not a history.
    bm::periodic_order_block last_periodic_observation_; ///< Current periodic candidate metadata.
    buffer             selection_transformed_buffer_; ///< Retained native BWT output for both composed searches.
    buffer             selection_native_buffer_; ///< Retained native baseline for transform comparison.
    buffer             selection_best_buffer_;
    buffer             selection_nonbwt_buffer_;
    periodic_statistics_type periodic_stats_;
    bm::periodic_search_workspace<allocator_type> periodic_workspace_; ///< Retained bounded search scratch.
    bwt_statistics_type bwt_stats_;
    bm::bwt_full_workspace<allocator_type> bwt_full_workspace_;
    buffer             transform_best_buffer_; ///< Retained best periodic/transform candidate.
    buffer             xor_trial_buffer_; ///< inner codec trial storage
    buffer             ref_xor_trial_buffer_; ///< outer reference prefix and residual
    buffer             gap_candidate_buffer_; ///< BIT-to-GAP candidate output
    buffer             output_buffer_; ///< retained allocator-typed output memory storage
    chunk_type         chunk_{}; ///< Selected fragment, inactive by default.
    buffer             chunk_buffer_; ///< Retained bounded trial and framing storage.
    block_arridx_type  block_positions_; ///< Shared block positions / GAP endpoints; exclusive codec scratch.
    sblock_arridx_type sb_bit_idx_arr_;
    unsigned           scores_[bm::block_waves];
    unsigned char      models_[bm::block_waves];
    unsigned           mod_size_;
    
    allocator_type  alloc_;
    size_type*      compression_stat_;

    bm::word_t*     temp_block_;
    bool            own_temp_block_;
    
    bool            optimize_; ///< flag to optimize the input vector
    bool            free_;     ///< flag to free the input vector
    allocator_pool_type pool_;


    unsigned char header_flag_;     ///< set of masks used to save

    // XOR compression
    //
    void (*xor_trial_observer_)(void*, const xor_trial_observation&) = nullptr; ///< Optional trial observer.
    void* xor_trial_context_ = nullptr; ///< Borrowed observer state.
    xor_trial_statistics xor_trial_stats_; ///< Optional-mode counters; no dynamic storage.
    bm::gather_window<BV> gather_window_; ///< Borrowed reference blocks and retained GAP expansions.
    bm::word_t* gather_workspace_ = nullptr; ///< Base residual and polarity trial block.
    const bv_ref_vector_type* ref_vect_; ///< ref.vector for XOR compression
    const xor_sim_model_type* sim_model_; ///< similarity model matrix
    bm::xor_scanner<BV>       xor_scan_; ///< scanner for XOR similarity
    size_type                 ref_idx_;  ///< current reference index
    bm::word_t*               xor_tmp_block_; ///< tmp area for xor product
    bm::word_t*               xor_tmp1_;
    bm::word_t*               xor_tmp2_;


    bm::word_t*     gap_recalc_tmp_block0_ = 0; ///< tmp area for GAP reduction
    bm::word_t*     gap_recalc_tmp_block1_ = 0; ///< tmp area for GAP reduction
    bm::word_t*     gap_ex0_tmp_block_ = 0; ///< tmp area for GAP reduction
    bm::word_t*     gap_ex1_tmp_block_ = 0; ///< tmp area for GAP reduction
    bm::word_t*     tb_wflags_ = 0; ///< temp flags for sub-block DR compression
    bm::word_t*     idx_arr_ = 0; ///< temp space for bit-block decode into idxs

    bm::word_t*     try_buf_ = 0; ///< temp space for trying alternative compressors

    struct
    {
        bm::id64_t  d0;                   ///< digest0
        unsigned    bit_model_d0_size_;   ///< memory (bytes) by d0 method (bytes)
        unsigned    bit_model_0run_size_; ///< memory (bytes) by run-0 method (bytes)

        unsigned gc;  ///< GAP count
        unsigned bc;  ///< bit-count
        unsigned ibc; ///< inverse bit-count
    } bit_stat_; ///< saved bit-block statistics (mostly for debugging)

};

// -----------------------------------------------------------------------------
// Begin internal superblock BIC codecs
//
// Opcode 98 (bm::set_sblock_bienc_large) encodes set positions or holes.
// Opcode 111 (bm::set_sblock_bienc_selective) prefixes a literal-count list
// of exceptions with a per-block polarity map. The serializer selects the
// record and the deserializer applies its polarity when merging the result.
// -----------------------------------------------------------------------------

/** @brief Polarity of each of the 256 blocks in opcode 111
    (bm::set_sblock_bienc_selective). Set bits select lists of holes.
    @internal @ingroup bvserial
    The descriptor stores an index count (0..31), raw bitmap (32), or four
    H64 words (33). Bit 7 complements the transmitted map and bit 6 is reserved.
    The map is byte-aligned and independent of the following BIC accumulator.
*/
struct sblock_polarity_map
{
    bm::id64_t words[4] = {}; ///< Low word and low bit first.

    /// Reset all blocks to positive polarity.
    void init() BMNOEXCEPT { ::memset(words, 0, sizeof(words)); }

    /// Mark block @p j (0..255) as inverted.
    void set(unsigned j) BMNOEXCEPT { words[j >> 6] |= bm::id64_t(1) << (j & 63); }

    /// Return true for an inverted block @p j (0..255).
    bool test(unsigned j) const BMNOEXCEPT
    { return bool((words[j >> 6] >> (j & 63)) & 1); }

    /// Return the number of inverted blocks.
    unsigned count() const BMNOEXCEPT;

    /** Select the shortest map, preferring raw, then indexes on ties.
        @param bytes Receives the exact byte count including the descriptor.
        @return Descriptor for the selected layout.
    */
    unsigned descriptor(unsigned& bytes) const BMNOEXCEPT;

    /// Append the descriptor and selected map to @p enc with room for 33 bytes.
    void encode(bm::encoder& enc) const BMNOEXCEPT;

    /// Replace this map from @p dec, consuming its descriptor and map bytes.
    template<class DEC> void decode(DEC& dec);
};

inline
unsigned sblock_polarity_map::count() const BMNOEXCEPT
{
    return bm::word_bitcount64(words[0]) + bm::word_bitcount64(words[1]) +
           bm::word_bitcount64(words[2]) + bm::word_bitcount64(words[3]);
}

inline
unsigned sblock_polarity_map::descriptor(unsigned& bytes) const BMNOEXCEPT
{
    const unsigned n = count();
    const unsigned indexes = bm::min_value(n, 256u - n);
    unsigned mode = indexes < 32 ? indexes | (n > 128 ? 128u : 0u) : 32u;
    bytes = 1 + bm::min_value(indexes, 32u);
    // Four H64 presence bytes plus at least one nonzero octet for a
    // nonempty index list. Empty and singleton maps are frequent.
    if (indexes > 5)
    {
        for (unsigned inv = 0; inv < 2; ++inv)
        {
            unsigned cost = 1 + 4;
            for (unsigned i = 0; i < 4; ++i)
            {
                const auto w = inv ? ~words[i] : words[i];
                cost += bm::word_bitcount(bm::compute_h64_mask(w));
            } // for i
            if (cost < bytes)
            {
                bytes = cost;
                mode = 33u | (inv << 7);
            }
        } // for inv
    }
    return mode;
}

inline
void sblock_polarity_map::encode(bm::encoder& enc) const BMNOEXCEPT
{
    unsigned bytes;
    const unsigned mode = descriptor(bytes);
    const auto start = enc.get_pos();
    (void)start;
    enc.put_8(static_cast<unsigned char>(mode));
    for (unsigned i = 0; i < 4; ++i)
    {
        auto w = mode & 128u ? ~words[i] : words[i];
        if (mode == 32)
        {
            for (unsigned j = 0; j < 8; ++j, w >>= 8)
            {
                enc.put_8(static_cast<unsigned char>(w));
            } // for j
        }
        else if ((mode & 127u) == 33)
        {
            enc.put_h64(w);
        }
        else
        {
            while (w)
            {
                const unsigned bit = bm::word_bitcount64(bm::bmi_blsi_u64(w) - 1);
                enc.put_8(static_cast<unsigned char>(64 * i + bit));
                w = bm::bmi_bslr_u64(w);
            } // while w
        }
    } // for i
    BM_ASSERT(unsigned(enc.get_pos() - start) == bytes);
}

template<class DEC>
void sblock_polarity_map::decode(DEC& dec)
{
    init();
    const unsigned descriptor_byte = dec.get_8();
    const unsigned mode = descriptor_byte & 127u;
    bm::serialization_require(mode <= 33 && (mode != 32 || !(descriptor_byte & 128u)));
    if (mode < 32)
    {
        unsigned previous = 0;
        for (unsigned k = 0; k < mode; ++k)
        {
            const unsigned j = dec.get_8();
            bm::serialization_require(!k || j > previous);
            set(j);
            previous = j;
        } // for k
    }
    else
    {
        for (unsigned i = 0; i < 4; ++i)
        {
            if (mode == 33)
            {
                words[i] = dec.get_h64();
            }
            else
            {
                for (unsigned j = 0; j < 8; ++j)
                {
                    words[i] |= bm::id64_t(dec.get_8()) << (8 * j);
                } // for j
            }
        } // for i
    }
    if (descriptor_byte & 128u)
    {
        for (auto& word : words)
        {
            word = ~word;
        } // for word
    }
}

// -----------------------------------------------------------------------------

/** \brief Internal wire-format constants for high-count superblocks.
    \ingroup bvserial
    @internal
*/
struct sblock_large_format
{
    static constexpr unsigned minimum = 65536; ///< Minimum positive-list cardinality.
    static constexpr unsigned maximum = 196607; ///< Maximum positive-list cardinality.

    /** \brief Internal flags following the leading polarity bit.
        \ingroup bvserial
        @internal
        The low two bits select the superblock-index representation. Endpoint
        flags select the first position and a second endpoint field. Opcode
        98 (bm::set_sblock_bienc_large) stores the distance to the group end.
        Opcode 111 (bm::set_sblock_bienc_selective) stores the corrected
        inclusive span minus the exception count, zero for an empty list.
        Positive lists use range3 to select one of two
        16-bit cardinality residual ranges; inverse lists use it to select a
        16-bit or 24-bit literal cardinality.
    */
    enum
    {
        sb16 = 1,       ///< Superblock index occupies 16 bits.
        sb32 = 2,       ///< Superblock index occupies 32 bits.
        sbgamma = 3,    ///< Superblock index plus one is gamma-coded.
        min16 = 4,      ///< First corrected position occupies 16 bits.
        min24 = 8,      ///< First position uses gamma high bits and 16 low bits.
        range3 = 16,    ///< Upper positive count range or 24-bit inverse count.
        max16 = 32,     ///< Corrected last-position tail occupies 16 bits.
        max24 = 64,     ///< Corrected last-position tail occupies 24 bits.
        corrected = 128 ///< Positions have a uniform minimum-gap correction.
    };
};

/** \brief Internal high-count superblock BIC payload encoder.
    \ingroup bvserial
    @internal
    \tparam OUT Bit-output type supporting gamma, BIC and fixed-width fields.
*/
template<class OUT>
struct sblock_large_encoder
{
    /** \brief Encode one positive or inverse high-count superblock payload.
        \ingroup bvserial
        @internal
        \tparam ValuesVect Resizable unsigned-position scratch container, using
            the caller's application allocator.
        \param out Destination bit accumulator; the caller owns its final flush.
        \param original Strictly increasing superblock-relative positions.
        \param n Number of positions; positive lists require minimum through
            maximum, while inverse lists may be empty but cannot fill a superblock.
        \param sb Absolute superblock index.
        \param correction Uniform gap reduction: corrected position i equals
            original[i] minus i times correction. The result must remain strictly
            increasing; correction must fit in 16 bits and be zero for n below two.
        \param values Reusable scratch receiving corrected positions. Its logical
            size becomes n; retained capacity avoids allocations on subsequent calls.
        \param inverse Encode clear-bit positions when true, set-bit positions otherwise.
        \param selective Use literal count and excess span for opcode 111
            (bm::set_sblock_bienc_selective). Requires inverse to be true.
        \note The first and last corrected positions are explicit; BIC encodes only
            the interior positions. Inverse empty lists retain endpoint placeholders.
    */
    template<class ValuesVect>
    static void encode(OUT& out, const unsigned* original, unsigned n,
                       unsigned sb, unsigned correction, ValuesVect& values,
                       bool inverse = false, bool selective = false);
};

/** \brief Internal high-count superblock BIC payload decoder.
    \ingroup bvserial
    @internal
    \tparam IN Bit-input type supporting gamma, BIC and fixed-width fields.
*/
template<class IN>
struct sblock_large_decoder
{
    /** \brief Decode positions and metadata from one high-count superblock payload.
        \ingroup bvserial
        @internal
        \tparam ValuesVect Resizable unsigned-position container using the caller's
            application allocator.
        \param in Source bit accumulator positioned after the opcode.
        \param values Reusable output scratch. The first returned-count elements
            contain strictly increasing, restored superblock-relative positions.
            Its logical size is at least 65,536 because subsequent legacy records
            may reuse the same storage; capacity is retained across calls.
        \param sb Receives the absolute superblock index.
        \param inverse Receives true for clear-bit positions, false for set-bit positions.
        \param selective Require a literal exception count and exclude the reserved
            sentinel for opcode 111 (bm::set_sblock_bienc_selective).
        \return Number of valid positions in values, which may be zero.
        \note Format checks use bm::serialization_require(). BIC recursion has
            logarithmic depth; the position array is stored in the supplied container.
    */
    template<class ValuesVect>
    static unsigned decode(IN& in, ValuesVect& values, unsigned& sb, bool& inverse,
                           bool selective = false);
};

// -----------------------------------------------------------------------------

template<class OUT>
template<class ValuesVect>
inline
void sblock_large_encoder<OUT>::encode(OUT& out, const unsigned* original,
                                     unsigned n, unsigned sb, unsigned correction,
                                     ValuesVect& values, bool inverse, bool selective)
{
    BM_ASSERT(!selective || (inverse && n <= bm::set_sub_total_bits / 2));
    bm::serialization_require(inverse ? n < bm::set_sub_total_bits :
        n >= bm::sblock_large_format::minimum && n <= bm::sblock_large_format::maximum);
    values.resize(n);
    if (n)
    {
        ::memcpy(values.data(), original, size_t(n) * sizeof(unsigned));
    }
    for (unsigned i = 0; i < n; ++i)
    {
        values[i] -= i * correction;
    } // for i

    unsigned lo = n ? values[0] : 0;
    unsigned tail = n ? bm::set_sub_total_bits - values[n - 1] : 1;
    if (selective)
    {
        // Count the unused positions between the corrected endpoints.
        // This fits 24 bits even for a singleton at position zero.
        tail = n > 1 ? values[n - 1] - lo - (n - 1) : 0;
    }
    unsigned flags = ((inverse ? n >= bm::sblock_large_format::minimum :
                      n >= 2 * bm::sblock_large_format::minimum) ?
                      bm::sblock_large_format::range3 : 0) |
                     (correction ? bm::sblock_large_format::corrected : 0);
    flags |= sb < 8 ? bm::sblock_large_format::sbgamma :
             sb > 65535 ? bm::sblock_large_format::sb32 :
             sb > 255 ? bm::sblock_large_format::sb16 : 0;
    flags |= lo > 65535 ? bm::sblock_large_format::min24 :
             lo > 255 ? bm::sblock_large_format::min16 : 0;
    flags |= tail > 65535 ? bm::sblock_large_format::max24 :
             tail > 255 ? bm::sblock_large_format::max16 : 0;

    out.put_bits(inverse ? 1u : 0u, 1);
    out.put_bits(flags, 8);
    if (inverse)
    {
        if (flags & bm::sblock_large_format::range3)
        {
            out.put_24_no(n);
        }
        else
        {
            out.put_16_no(static_cast<unsigned short>(n));
        }
    }
    else
    {
        out.put_16_no(static_cast<unsigned short>(n -
            (n >= 2 * bm::sblock_large_format::minimum ?
             2 * bm::sblock_large_format::minimum : bm::sblock_large_format::minimum)));
    }
    if (flags & bm::sblock_large_format::min24)
    {
        out.gamma(lo >> 16);
        out.put_16_no(static_cast<unsigned short>(lo & 65535));
    }
    else if (flags & bm::sblock_large_format::min16)
    {
        out.put_16_no(static_cast<unsigned short>(lo));
    }
    else
    {
        out.put_bits(lo, 8);
    }

    if (flags & bm::sblock_large_format::max24)
    {
        out.put_24_no(tail);
    }
    else if (flags & bm::sblock_large_format::max16)
    {
        out.put_16_no(static_cast<unsigned short>(tail));
    }
    else
    {
        out.put_bits(tail, 8);
    }

    if (correction)
    {
        unsigned code = correction < 16 ? 1 : correction < 256 ? 2 : 3;
        out.gamma(code);
        if (code == 1)
        {
            out.gamma(correction);
        }
        else if (code == 2)
        {
            out.put_bits(correction, 8);
        }
        else
        {
            out.put_16_no(static_cast<unsigned short>(correction));
        }
    }
    if ((flags & 3) == bm::sblock_large_format::sbgamma)
    {
        out.gamma(sb + 1);
    }
    else if (flags & bm::sblock_large_format::sb32)
    {
        out.put_32_no(sb);
    }
    else if (flags & bm::sblock_large_format::sb16)
    {
        out.put_16_no(static_cast<unsigned short>(sb));
    }
    else
    {
        out.put_bits(sb, 8);
    }

    if (n > 2)
    {
        out.bic_encode_u32_cm(values.data() + 1, n - 2, lo + 1, values[n - 1] - 1);
    }
}

template<class IN>
template<class ValuesVect>
inline
unsigned sblock_large_decoder<IN>::decode(IN& in, ValuesVect& values,
                                         unsigned& sb, bool& inverse, bool selective)
{
    inverse = bool(in.get_bits(1));
    unsigned flags = in.get_bits(8);
    unsigned n = inverse ? ((flags & bm::sblock_large_format::range3) ?
                           in.get_24_no() : in.get_16_no()) :
        bm::sblock_large_format::minimum + ((flags & bm::sblock_large_format::range3) ?
                                    bm::sblock_large_format::minimum : 0) + in.get_16_no();
    bm::serialization_require(!selective || (inverse && n <= bm::set_sub_total_bits / 2));
    bm::serialization_require(
        (flags & (bm::sblock_large_format::min16 | bm::sblock_large_format::min24)) !=
                 (bm::sblock_large_format::min16 | bm::sblock_large_format::min24) &&
        (flags & (bm::sblock_large_format::max16 | bm::sblock_large_format::max24)) !=
                 (bm::sblock_large_format::max16 | bm::sblock_large_format::max24));
    unsigned lo;
    if (flags & bm::sblock_large_format::min24)
    {
        unsigned block = in.gamma();
        bm::serialization_require(block < 256);
        lo = (block << 16) + in.get_16_no();
    }
    else
    {
        lo = (flags & bm::sblock_large_format::min16) ? in.get_16_no() : in.get_bits(8);
    }

    unsigned tail = (flags & bm::sblock_large_format::max24) ? in.get_24_no() :
                   (flags & bm::sblock_large_format::max16) ? in.get_16_no() : in.get_bits(8);
    unsigned hi;
    if (selective)
    {
        bm::serialization_require((n || !lo) && (n > 1 || !tail));
        hi = lo + (n ? n - 1 : 0) + tail;
    }
    else
    {
        bm::serialization_require(tail && tail <= bm::set_sub_total_bits);
        hi = bm::set_sub_total_bits - tail;
    }
    unsigned c = 0;
    if (flags & bm::sblock_large_format::corrected)
    {
        unsigned code = in.gamma();
        bm::serialization_require(code >= 1 && code <= 3);
        c = code == 1 ? in.gamma() : code == 2 ? in.get_bits(8) : in.get_16_no();
        bm::serialization_require(c && c <= 65535);
    }
    if ((flags & 3) == bm::sblock_large_format::sbgamma)
    {
        unsigned v = in.gamma();
        bm::serialization_require(v);
        sb = v - 1;
    }
    else
    {
        sb = (flags & bm::sblock_large_format::sb32) ? in.get_32_no() :
             (flags & bm::sblock_large_format::sb16) ? in.get_16_no() : in.get_bits(8);
    }

    bm::serialization_require((n == 0 || (lo <= hi && hi - lo >= n - 1)) &&
        (n >= 2 || !c) &&
        bm::id64_t(hi) + bm::id64_t(n ? n - 1 : 0) * c < bm::set_sub_total_bits &&
        bm::id64_t(sb) <= bm::id64_t(bm::id_max) / bm::set_sub_total_bits);

    // Retain space for subsequent legacy records which reuse this pointer.
    // BIC recursion is log2(n); scratch storage stays on the heap.
    values.resize(n > 65536u ? n : 65536u);
    if (n)
    {
        values[0] = lo;
        values[n - 1] = hi;
    }
    if (n == 1)
    {
        bm::serialization_require(lo == hi);
    }
    if (n > 2)
    {
        in.bic_decode_u32_cm(values.data() + 1, n - 2, lo + 1, hi - 1);
    }

    for (unsigned i = 0; i < n; ++i)
    {
        values[i] += i * c;
        bm::serialization_require(values[i] < bm::set_sub_total_bits &&
                                  (!i || values[i] > values[i - 1]));
    } // for i
    if (selective && n && sb == bm::id_max / bm::set_sub_total_bits)
    {
        bm::serialization_require(values[n - 1] < bm::set_sub_total_bits - 1);
    }
    return n;
}

// -----------------------------------------------------------------------------
// End internal superblock BIC codecs
// -----------------------------------------------------------------------------

/**
    Base deserialization class
    \tparam DEC Decoder type.
    \tparam BLOCK_IDX Block index type.
    \tparam Alloc Application bvector allocator for owned scratch storage.
        BV-based deserializers pass BV::allocator_type explicitly.
    \ingroup bvserial
    @internal
*/
template<typename DEC, typename BLOCK_IDX, class Alloc = bm::standard_allocator>
class deseriaizer_base
{
protected:
    typedef DEC       decoder_type;
    typedef BLOCK_IDX block_idx_type;
    typedef bm::bit_in<DEC> bit_in_type;

protected:

    deseriaizer_base() {}
    
    /** Read a GAP block from the stream.
        @param decoder Borrowed byte decoder.
        @param block_type GAP codec opcode.
        @param dst_block Writable GAP workspace.
        @param gap_head Incoming legacy header, updated with the decoded header.
        @param shared Optional borrowed bit accumulator for following metadata.
    */
    void read_gap_block(decoder_type&   decoder, 
                        unsigned        block_type, 
                        bm::gap_word_t* dst_block,
                        bm::gap_word_t& gap_head, bit_in_type* shared = nullptr);

	/// Read list of bit ids
	///
	/// @return number of ids
	unsigned read_id_list(decoder_type&   decoder, 
                          unsigned        block_type, 
                          bm::gap_word_t* dst_arr);
    
    /** Read a binary interpolated list into a bit-set.
        @param decoder Borrowed byte decoder.
        @param blk Output block, or null to traverse without storing bits.
        @param block_type Position-list opcode.
        @param shared Optional borrowed bit accumulator for following metadata.
    */
    void read_bic_arr(decoder_type&   decoder, 
                      bm::word_t* blk, unsigned block_type, bit_in_type* shared = nullptr);

	/// Read list of bit ids for super-blocks
	///
	/// @return number of ids
    unsigned read_bic_sb_arr(decoder_type&   decoder,
                             unsigned  block_type,
                             unsigned*  dst_arr,
                             unsigned*  sb_idx);

    /// Read binary interpolated gap blocks into a bitset
    void read_bic_gap(decoder_type&   decoder, bm::word_t* blk) BMDECNOEXCEPT(DEC);

    /// Read inverted binary interpolated list into a bit-set
    void read_bic_arr_inv(decoder_type& decoder,
                          bm::word_t* blk, unsigned block_type) BMDECNOEXCEPT(DEC);
    
    /// Read digest0-type bit-block
    void read_digest0_block(decoder_type& decoder, bm::word_t* blk) BMDECNOEXCEPT(DEC);
    
    
    /// Read a framed BWT/periodic residual and restore it before merging.
    void read_bwt_block(decoder_type& decoder, bm::word_t* blk);
    /** Decode opcode 106, or skip its bounded payload when blk is null.
        @param decoder Borrowed byte channel.
        @param blk Exclusive restored BIT block, or null for traversal.
    */
    void read_arithmetic_block(decoder_type& decoder, bm::word_t* blk)
        { bm::arithmetic_block_decoder::decode(decoder, blk); }
    /** Dispatch framed BIT payloads (72, 96, 106, 107, 110).
        @param decoder Borrowed byte channel positioned after the opcode.
        @param type One of the supported BIT payload opcodes.
        @param blk Exclusive output, or null for traversal.
    */
    void read_transform_block(decoder_type& decoder, unsigned type, bm::word_t* blk);
    void read_bwt_unpacked_block(decoder_type& decoder, bm::word_t* blk)
        { bm::bwt_bic_decoder<Alloc>::decode(decoder, blk, *bwt_decode_workspace_); }

    /// read bit-block encoded as runs
    static
    void read_0runs_block(decoder_type& decoder, bm::word_t* blk) BMDECNOEXCEPT(DEC);
    
    static
    const char* err_msg() BMNOEXCEPT { return "BM::Invalid serialization format"; }

    /// Try to skip if skip bookmark is available within reach
    /// @return new block idx if skip went well
    ///
    block_idx_type try_skip(decoder_type&  decoder,
                            block_idx_type nb,
                            block_idx_type expect_nb) BMNOEXCEPT;

protected:
    BM_DECLARE_TEMP_BLOCK(tb_wflags_) ///< temp flags for sub-block DR compression

    bm::bwt_full_workspace<Alloc> bwt_decode_storage_; ///< Lazy inverse scratch for owned decoding.
    bm::bwt_full_workspace<Alloc>* bwt_decode_workspace_ = &bwt_decode_storage_; ///< Owned or borrowed inverse scratch.
    bm::heap_vector<unsigned, Alloc, true> wave_map_; ///< Reusable encoded wave map.
    bm::heap_vector<unsigned, Alloc, true> wave_occupied_; ///< Reusable expanded occupied waves.
    bm::heap_vector<unsigned, Alloc, true> wave_full_; ///< Opcode-109 FULL-block positions.
    bm::sblock_polarity_map sb_polarity_; ///< Last opcode 111 (bm::set_sblock_bienc_selective) polarity map.
    bm::heap_vector<unsigned, Alloc, true> arithmetic_word_positions_; ///< Copied-word scatter positions for opcode 107.
    bm::gap_arithmetic_decoder_workspace<Alloc> gap_arithmetic_workspace_; ///< Opcode-110 allocator-owned scratch.
    bm::gap_word_t*   id_array_ = 0; ///< ptr to idx array for temp decode use
    unsigned*         sb_id_array_=0; ///< ptr to super-block idx array (temp)
    bool large_sb_inverse_=false;
    bm::heap_vector<unsigned, Alloc, true> large_sb_ids_; ///< dynamically sized high-count scratch
    /// Lazily reserved opcode-92 scratch, reused across superblocks.
    bm::heap_vector<unsigned, Alloc, true> sblock_adaptive_corrections_;
    bm::heap_vector<unsigned char, Alloc, true> sblock_adaptive_flags_;

    block_idx_type       bookmark_idx_=0;///< last bookmark block index
    unsigned             skip_offset_=0; ///< bookmark to skip 256 encoded blocks
    const unsigned char* skip_pos_=0;    ///< decoder skip position
    bm::word_t*          ex0_arr_=0;     ///< array for exceptions
    bm::word_t*          ex1_arr_=0;     ///< array for exceptions
};

template<class BV>
class deserialization_index;


/**
    Deserializer for bit-vector
    \ingroup bvserial 
*/
template<class BV, class DEC>
class deserializer :
            protected deseriaizer_base<DEC, typename BV::block_idx_type, typename BV::allocator_type>
{
public:
    typedef BV                                             bvector_type;
    typedef typename bvector_type::allocator_type          allocator_type;
    typedef typename BV::size_type                         size_type;
    typedef typename bvector_type::block_idx_type          block_idx_type;
    typedef bm::heap_vector<block_idx_type, allocator_type, true> block_starts_vect_type; ///< Observed record start blocks.
    typedef bm::heap_vector<bm::sblock_bic_record, allocator_type, true> sblock_records_vect_type; ///< Observed superblock records.
    typedef deseriaizer_base<DEC, block_idx_type, allocator_type> parent_type;
    typedef typename parent_type::decoder_type             decoder_type;
    typedef bm::bv_ref_vector<BV>                          bv_ref_vector_type;
    typedef bm::deserialization_index<BV>                  deserialization_index_type;

public:
    deserializer();
    ~deserializer();

protected:
    /** @internal Decode a residual while retaining its final word for XOR coordinates.
        @param op Residual opcode.
        @param dec Borrowed decoder positioned after the opcode.
        @param bits Borrowed accumulator shared with the reference metadata.
        @param dst Output block, or null for traversal without reconstruction.
    */
    void joint_residual(unsigned op, DEC& dec, bm::bit_in<DEC>& bits,
                        bm::word_t* dst);
public:

    /// Optional in-memory logical block starts for top-level record profiling.
    /// Cleared on each traversal; not part of the serialized index or wire format.
    void set_record_block_starts(block_starts_vect_type* starts) BMNOEXCEPT
        { record_block_starts_ = starts; }

    /// Collect sparse-superblock BIC lengths and record sizes when requested.
    void set_sblock_bic_records(sblock_records_vect_type* records) BMNOEXCEPT
        { sblock_bic_records_ = records; }

    /*!  Deserialize bit-vector (equivalent to logical OR)
        An initially empty destination is normalized to GAP/solid blocks where
        possible after restoration. Nonempty destinations keep their merge policy.
        @param bv - target bit-vector
        @param buf - BLOB memory pointer
        @param temp_block - temporary buffer [block size] (not used)

        @return number of consumed bytes
    */
    size_t deserialize(bvector_type&        bv,
                       const unsigned char* buf,
                       bm::word_t*          temp_block = 0);

    /*!
        Attach an optional external deserialization index to collect useful
        marker byte offsets during deserialize().

        Index construction mode consumes the serialized stream to build the
        index, but does not materialize decoded blocks into the target bit-vector.
        The target vector contents are unspecified after this mode.

        The caller must explicitly unset index use mode before enabling
        construction mode.

        @param dindex - mutable output index, or NULL to disable collection
        @sa unset_deserialization_index()
    */
    void set_deserialization_index_construct(deserialization_index_type* dindex);

    /*!
        Attach an optional read-only deserialization index for optimized
        selective deserialization.

        The caller must explicitly unset index construction mode before
        enabling use mode.

        @param dindex - const input index, or NULL to disable index use
        @sa unset_deserialization_index()
    */
    void set_deserialization_index_use(const deserialization_index_type* dindex);

    /*! Disable deserialization index collection and index-assisted use. */
    void unset_deserialization_index() BMNOEXCEPT
    {
        deserialization_index_out_ = 0;
        deserialization_index_in_ = 0;
    }

    /*! Attach optional block digest for marker-map based selective decoding. */
    void set_block_digest_vector_use(const bvector_type* block_digest) BMNOEXCEPT
        { block_digest_in_ = block_digest; }

    /*! Disable block-digest selective decoding. */
    void unset_block_digest_vector() BMNOEXCEPT { block_digest_in_ = 0; }

    // ----------------------------------------------------------------
    /**
        Attach collection of reference vectors for XOR de-serialization
        (no transfer of ownership for the pointer)
        @internal
    */
    void set_ref_vectors(const bv_ref_vector_type* ref_vect);

    /** Supply the target row when decoding a delta gather into a separate vector.
        @param id Global reference row ID, or not_found() for lookup by destination.
    */
    void set_gather_target_id(size_type id) BMNOEXCEPT { gather_target_id_ = id; }



    /**
        set deserialization range [from, to]
        This is NOT exact, approximate range, content outside range
        is not guaranteed to be absent
        @sa unset_range()
    */
    void set_range(size_type from, size_type to) BMNOEXCEPT
    {
        is_range_set_ = 1; idx_from_ = from; idx_to_ = to;
    }

    /**
        Disable range deserialization
        @sa set_range()
    */
    void unset_range() BMNOEXCEPT { is_range_set_ = 0; }

    /** reset range deserialization and reference vectors
        @sa set_range()
    */
    void reset() BMNOEXCEPT { unset_range(); set_ref_vectors(0); }

protected:
   typedef typename BV::blocks_manager_type blocks_manager_type;

protected:
    void normalize_decoded_blocks(blocks_manager_type& bman,
                                  block_idx_type first, block_idx_type last);

    // IN supplies a RAM decoder and explicit, fallible window/seek operations.
    // All byte offsets in this traversal are relative to the current BLOB.
    // An enclosing sparse-vector directory can position the next plane
    // independently, allowing a bounded reader to stop at the range end.
    template<class IN> size_t deserialize_from(bvector_type& bv, IN& in,
                                               bool stop_at_range = false);

   static bool is_skip_marker(unsigned char btype) BMNOEXCEPT;
   static bool is_bookmark_marker(unsigned char btype) BMNOEXCEPT;
   static bool is_single_block_payload_marker(unsigned char btype) BMNOEXCEPT;

   /** @internal Check whether a marker describes a reference for this block.
       @param btype Opcode already read from the stream.
       @return True for a reference copy or an XOR modifier preceding a residual.
   */
   static bool is_reference_marker(unsigned char btype) BMNOEXCEPT;

   bool is_block_requested(block_idx_type nb) const;
   bool has_requested_blocks(block_idx_type nb_from, block_idx_type nb_to) const;

   void xor_decode(blocks_manager_type& bman);
   void xor_decode_chain(bm::word_t* BMRESTRICT blk) BMNOEXCEPT;
   void xor_reset() BMNOEXCEPT;

   void deserialize_gap(unsigned char btype, decoder_type& dec, 
                        bvector_type&  bv, blocks_manager_type& bman,
                        block_idx_type nb,
                        bm::word_t* blk);
   void decode_bit_block(unsigned char btype, decoder_type& dec,
                         blocks_manager_type& bman,
                         block_idx_type nb,
                         bm::word_t* blk);

   void decode_block_bit(decoder_type& dec,
                         bvector_type&  bv,
                         block_idx_type nb,
                         bm::word_t* blk);

   void decode_block_bit_interval(decoder_type& dec,
                                  bvector_type&  bv,
                                  block_idx_type nb,
                                  bm::word_t* blk);

   void decode_arrbit(decoder_type& dec,
                      bvector_type&  bv,
                      block_idx_type nb,
                      bm::word_t* blk);

   /** Decode one superblock and OR its contents into the destination.
       @internal
       @param btype Superblock opcode already consumed by the caller.
       @param dec Decoder positioned at the payload, advanced past the record.
       @param bv Destination vector retaining its existing bits.
       @param expected_sb Group containing the current stream position.
   */
   void decode_arr_sblock(unsigned char btype, decoder_type& dec,
                          bvector_type& bv, unsigned expected_sb);

   /** Apply the decoded polarity map and its sorted exceptions.
       @internal
       Uses the aligned temporary block for dense blocks containing holes.
       @param bv Destination vector updated by bitwise OR within the requested range.
       @param sb Absolute superblock index.
       @param len Number of exceptions in the retained large list.
       @return Source popcount before optional range clipping.
   */
   unsigned merge_selective_sblock(bvector_type& bv, unsigned sb, unsigned len);

   void decode_gaps_sblock(unsigned char btype, decoder_type& dec,
                           bvector_type&  bv);


protected:
    typedef bm::heap_vector<bm::gap_word_t, allocator_type, true> block_arridx_type;
    typedef bm::heap_vector<bm::word_t, allocator_type, true> sblock_arridx_type;
    typedef typename allocator_type::allocator_pool_type allocator_pool_type;

protected:
    block_arridx_type    block_positions_;
    sblock_arridx_type   sb_bit_idx_arr_;
    block_arridx_type    gap_temp_block_;
    bm::word_t*          temp_block_;

    allocator_pool_type  pool_;
    allocator_type       alloc_;

    // XOR compression memory
    //
    const bv_ref_vector_type* ref_vect_;  ///< ref.vector for XOR compression
    bm::word_t*               xor_block_; ///< xor product
    bm::word_t*               or_block_;
    size_type                 or_block_idx_;

    // XOR decode FSM
    //
    size_type                 x_ref_idx_;
    bm::id64_t                x_ref_d64_;
    block_idx_type            x_nb_;
    unsigned                  xor_chain_size_;
    bm::match_pair            xor_chain_[64];
    size_type gather_target_id_ = bv_ref_vector_type::not_found(); ///< Explicit target for standalone reads.
    bool gather_pending_ = false; ///< Delayed gather reconstruction.
    bm::id64_t gather_polarity_ = 0; ///< Waves whose XOR product is inverted.

    // Range deserialization settings
    //
    bool                      normalize_gap_ = false; ///< Empty destination at decode entry.
    unsigned                  is_range_set_;
    size_type                 idx_from_;
    size_type                 idx_to_;

    // Optional deserialization index wiring. Output and input modes are exclusive.
    deserialization_index_type*       deserialization_index_out_;
    const deserialization_index_type* deserialization_index_in_;
    const bvector_type*               block_digest_in_;
    sblock_records_vect_type* sblock_bic_records_ = 0;
    block_starts_vect_type* record_block_starts_ = 0;
};


/**
    Acceleration index for selective bit-vector deserialization.

    The index is constructed from a serialized bit-vector BLOB and can be reused
    with the same BLOB to skip unrequested block payloads during masked
    deserialization. It owns all blob-side lookup structures needed by the
    deserializer.

    \ingroup bvserial
*/
template<class BV> class deserialization_index_serializer;
template<class BV> class deserialization_index_deserializer;

/*!
    Deserialization-index serialized format descriptor.

    The "di" prefix is short for deserialization index. This internal helper
    keeps wire-format constants shared by the serializer and deserializer.
*/
struct di_format
{
    enum
    {
        magic0                 = 'B',
        magic1                 = 'i',
        version                = 1,
        section_count          = 6,
        standalone_header_size = 26,
        compact_header_size    = 9,
        section_header_size    = 20
    };

    enum section_field
    {
        field_marker_offsets = 1,
        field_bookmark_blocks,
        field_bookmark_offsets,
        field_bookmark_target_source_blocks,
        field_bookmark_target_blocks,
        field_bookmark_target_offsets
    };

    enum codec
    {
        codec_empty    = 0,
        codec_single32 = 1,
        codec_single48 = 2,
        codec_single64 = 3,
        codec_plain32  = 4,
        codec_plain48  = 5,
        codec_plain64  = 6,
        codec_bic32    = 7
    };

    static const unsigned flag_64addr = 1u;
    static const unsigned flag_little_endian = 2u;
    static const unsigned flags_mask = flag_64addr | flag_little_endian;
};

template<class BV>
class deserialization_index
{
public:
    typedef BV                                             bvector_type;
    typedef typename bvector_type::allocator_type          allocator_type;
#ifdef BM64ADDR
    typedef bm::id64_t                                     marker_offset_type;
#else
    typedef unsigned                                       marker_offset_type;
#endif
    typedef bm::heap_vector<marker_offset_type,
                            allocator_type, true>          marker_offset_vector_type;
    typedef bm::heap_vector<typename bvector_type::block_idx_type,
                            allocator_type, true>          bookmark_block_vector_type;

public:
    deserialization_index() BMNOEXCEPT : serialized_size_(0) {}

    /*! Clear all collected index data. */
    void clear() BMNOEXCEPT;

    /*! True if the index has no collected marker offsets. */
    bool empty() const BMNOEXCEPT
        { return marker_offsets_.empty() && bookmark_offsets_.empty(); }

    /*! Number of marker-offset entries in the index. */
    size_t size() const BMNOEXCEPT { return marker_offsets_.size(); }

    /*! Number of collected bookmark entries. */
    size_t bookmark_size() const BMNOEXCEPT { return bookmark_offsets_.size(); }

    /*! Set full serialized bit-vector size for contract-size return. */
    void set_serialized_size(size_t serialized_size) BMNOEXCEPT
        { serialized_size_ = serialized_size; }

    /*! Full serialized bit-vector size collected during index construction. */
    size_t serialized_size() const BMNOEXCEPT { return serialized_size_; }

    /*! True if the index contains usable serialized stream bookmarks. */
    bool has_bookmarks() const BMNOEXCEPT
        { return !bookmark_offsets_.empty(); }

    /*! Release unused capacity after construction. */
    void optimize();

    /*! Approximate index memory footprint in bytes. */
    size_t memory_used() const BMNOEXCEPT;

    /*! True if another index contains the same logical index data. */
    bool equal(const deserialization_index& dindex) const BMNOEXCEPT;

    /*! Swap two deserialization indexes. */
    void swap(deserialization_index& dindex) BMNOEXCEPT;

    /*! Add serialized marker byte offset. */
    void add_marker_offset(size_t marker_pos);

    /*! Add serialized bookmark block index and byte offset. */
    void add_bookmark(typename bvector_type::block_idx_type nb, size_t marker_pos);

    /*! Add decoded bookmark target block index and byte offset. */
    void add_bookmark_target(typename bvector_type::block_idx_type bookmark_nb,
                             typename bvector_type::block_idx_type target_nb,
                             size_t target_pos);

    /*! Find the nearest bookmark marker not greater than target block index. */
    bool find_bookmark(typename bvector_type::block_idx_type target_nb,
                       typename bvector_type::block_idx_type& bookmark_nb,
                       size_t& bookmark_pos) const BMNOEXCEPT;

    /*! Find the nearest bookmark target not greater than target block index. */
    bool find_bookmark_target(typename bvector_type::block_idx_type target_nb,
                              typename bvector_type::block_idx_type& bookmark_nb,
                              typename bvector_type::block_idx_type& bookmark_target_nb,
                              size_t& bookmark_target_pos) const BMNOEXCEPT;

    /*! Find the next serialized marker offset after marker_pos. */
    bool find_next_marker_offset(size_t marker_pos,
                                 size_t& marker_idx,
                                 size_t& next_marker_pos) const BMNOEXCEPT;

protected:
    friend class deserialization_index_serializer<BV>;
    friend class deserialization_index_deserializer<BV>;

    marker_offset_vector_type  marker_offsets_; ///< Stream byte offsets of regular block/content markers.
    bookmark_block_vector_type bookmark_blocks_; ///< Logical block numbers (nb) of encoded bookmark markers.
    marker_offset_vector_type  bookmark_offsets_; ///< Stream byte offsets of encoded bookmark markers.
    bookmark_block_vector_type bookmark_target_source_blocks_; ///< Logical bookmark block numbers (nb) for decoded jump targets.
    bookmark_block_vector_type bookmark_target_blocks_; ///< Logical target block numbers (nb) reached by bookmark jumps.
    marker_offset_vector_type  bookmark_target_offsets_; ///< Stream byte offsets reached by bookmark jumps.
    size_t                     serialized_size_; ///< Full serialized BLOB size for consumed-size contract returns.
};


/*!
    Deserialization index serializer.

    Owns the persisted format for bm::deserialization_index, leaving the index
    class focused on lookup data and lookup operations.

    \ingroup bvserial
*/
template<class BV>
class deserialization_index_serializer
{
public:
    enum serialization_format
    {
        format_standalone = 0,
        format_compact = 1
    };

    typedef BV                                             bvector_type;
    typedef bm::deserialization_index<BV>                  index_type;
    typedef typename bvector_type::allocator_type          allocator_type;
    typedef byte_buffer<allocator_type>                    buffer;

public:
    deserialization_index_serializer() BMNOEXCEPT
        : compression_level_(2),
          format_(format_standalone)
    {}

    /*!
        Set compression level. Level 0 uses fixed-width section coding.
        Level 2 enables adaptive BIC coding for eligible 32-bit sections.

        @param clevel - compression level (0-6)
        @sa get_compression_level
    */
    void set_compression_level(unsigned clevel) BMNOEXCEPT;

    /*! Get current compression level. */
    unsigned get_compression_level() const BMNOEXCEPT
        { return compression_level_; }

    /*! Set serialization format. */
    void set_format(serialization_format format) BMNOEXCEPT
        { format_ = format; }

    /*! Get current serialization format. */
    serialization_format get_format() const BMNOEXCEPT
        { return format_; }

    /*! Conservative serialization memory estimate in bytes. */
    size_t max_serialize_mem(const index_type& dindex) const;

    /*! Serialize index into caller-provided memory. */
    size_t serialize(const index_type& dindex,
                     unsigned char* buf,
                     size_t capacity) const;

    /*! Serialize index into a managed BM byte buffer. */
    size_t serialize(const index_type& dindex, buffer& buf) const;

protected:
    static size_t serialize_size(const index_type& dindex,
                                 serialization_format format);

    static bool size_add(size_t a, size_t b, size_t& r) BMNOEXCEPT;
    static bool size_mul(size_t a, size_t b, size_t& r) BMNOEXCEPT;

    template<class V>
    static bool validate_vector_order(const V& v) BMNOEXCEPT;

    template<class V>
    static bool can_bic_encode_vector(const V& v,
                                      bool is_block_vector,
                                      size_t serialized_size) BMNOEXCEPT;

    template<class V>
    static unsigned calc_bic_delta(const V& v) BMNOEXCEPT;

    template<class V>
    static size_t vector_payload_size(const V& v, bool is_block_vector);

    template<class V>
    static unsigned vector_codec(const V& v, bool is_block_vector) BMNOEXCEPT;

    template<class V>
    void validate_and_encode_vector(bm::encoder& enc,
                                           unsigned field_id,
                                           const V& v,
                                           bool is_block_vector,
                                           size_t serialized_size,
                                           unsigned compression_level) const;

    static void throw_bad_index();
    static void require(bool condition);

protected:
    // Const encoding calls require exclusive access to this reusable workspace.
    mutable bm::heap_vector<bm::word_t, allocator_type, true> index_values_; ///< Corrected index values.
    unsigned        compression_level_;
    serialization_format format_;
};


/*!
    Deserialization index deserializer.

    Restores bm::deserialization_index from a bounded memory buffer.

    \ingroup bvserial
*/
template<class BV>
class deserialization_index_deserializer
{
public:
    enum serialization_format
    {
        format_standalone =
            deserialization_index_serializer<BV>::format_standalone,
        format_compact =
            deserialization_index_serializer<BV>::format_compact
    };

    typedef BV                                             bvector_type;
    typedef bm::deserialization_index<BV>                  index_type;

public:
    deserialization_index_deserializer() BMNOEXCEPT
        : format_(format_standalone)
    {}

    /*! Set expected serialization format. */
    void set_format(serialization_format format) BMNOEXCEPT
        { format_ = format; }

    /*! Get expected serialization format. */
    serialization_format get_format() const BMNOEXCEPT
        { return format_; }

    /*! Deserialize index from a bounded memory buffer. */
    size_t deserialize(index_type& dindex,
                       const unsigned char* buf,
                       size_t available_size) const;

protected:
    static bool size_mul(size_t a, size_t b, size_t& r) BMNOEXCEPT;

    template<class V>
    static bool validate_vector_order(const V& v) BMNOEXCEPT;

    template<class V, class DEC>
    void decode_vector(V& v,
                              DEC& dec,
                              const unsigned char* section_end,
                              unsigned codec,
                              bm::id64_t count,
                              bool is_block_vector,
                              size_t serialized_size) const;

    template<class DEC>
    size_t deserialize_impl(index_type& dindex,
                            const unsigned char* buf,
                            size_t available_size,
                            serialization_format format) const;

    static void throw_bad_index();
    static void require(bool condition);

protected:
    // Const decoding calls require exclusive access to retained scratch.
    mutable bm::heap_vector<bm::word_t, typename BV::allocator_type, true> index_values_; ///< Decoded corrected values.
    mutable index_type pending_index_; ///< Transactional index, reused after swap.
    serialization_format format_;
};


template<class BV>
void deserialization_index<BV>::clear() BMNOEXCEPT
{
    marker_offsets_.reset();
    bookmark_blocks_.reset();
    bookmark_offsets_.reset();
    bookmark_target_source_blocks_.reset();
    bookmark_target_blocks_.reset();
    bookmark_target_offsets_.reset();
    serialized_size_ = 0;
}


template<class BV>
void deserialization_index<BV>::optimize()
{
    if (marker_offsets_.capacity() > marker_offsets_.size())
    {
        marker_offset_vector_type tmp(marker_offsets_);
        marker_offsets_.swap(tmp);
    }
    if (bookmark_offsets_.capacity() > bookmark_offsets_.size())
    {
        marker_offset_vector_type tmp(bookmark_offsets_);
        bookmark_offsets_.swap(tmp);
    }
    if (bookmark_blocks_.capacity() > bookmark_blocks_.size())
    {
        bookmark_block_vector_type tmp(bookmark_blocks_);
        bookmark_blocks_.swap(tmp);
    }
    if (bookmark_target_source_blocks_.capacity() > bookmark_target_source_blocks_.size())
    {
        bookmark_block_vector_type tmp(bookmark_target_source_blocks_);
        bookmark_target_source_blocks_.swap(tmp);
    }
    if (bookmark_target_blocks_.capacity() > bookmark_target_blocks_.size())
    {
        bookmark_block_vector_type tmp(bookmark_target_blocks_);
        bookmark_target_blocks_.swap(tmp);
    }
    if (bookmark_target_offsets_.capacity() > bookmark_target_offsets_.size())
    {
        marker_offset_vector_type tmp(bookmark_target_offsets_);
        bookmark_target_offsets_.swap(tmp);
    }
}


template<class BV>
size_t deserialization_index<BV>::memory_used() const BMNOEXCEPT
{
    return sizeof(*this) +
        marker_offsets_.capacity() * sizeof(marker_offset_type) +
        bookmark_offsets_.capacity() * sizeof(marker_offset_type) +
        bookmark_blocks_.capacity() * sizeof(typename bvector_type::block_idx_type) +
        bookmark_target_source_blocks_.capacity() *
            sizeof(typename bvector_type::block_idx_type) +
        bookmark_target_blocks_.capacity() *
            sizeof(typename bvector_type::block_idx_type) +
        bookmark_target_offsets_.capacity() * sizeof(marker_offset_type);
}


template<class BV>
bool deserialization_index<BV>::equal(
                            const deserialization_index<BV>& dindex) const BMNOEXCEPT
{
    return
        serialized_size_ == dindex.serialized_size_ &&
        marker_offsets_.equal(dindex.marker_offsets_) &&
        bookmark_blocks_.equal(dindex.bookmark_blocks_) &&
        bookmark_offsets_.equal(dindex.bookmark_offsets_) &&
        bookmark_target_source_blocks_.equal(
            dindex.bookmark_target_source_blocks_) &&
        bookmark_target_blocks_.equal(dindex.bookmark_target_blocks_) &&
        bookmark_target_offsets_.equal(dindex.bookmark_target_offsets_);
}


template<class BV>
void deserialization_index_serializer<BV>::set_compression_level(
                                                    unsigned clevel) BMNOEXCEPT
{
    if (clevel <= 6)
        compression_level_ = clevel;
}


template<class BV>
bool deserialization_index_serializer<BV>::size_add(size_t a,
                                                    size_t b,
                                                    size_t& r) BMNOEXCEPT
{
    if (a > size_t(-1) - b)
        return false;
    r = a + b;
    return true;
}


template<class BV>
bool deserialization_index_serializer<BV>::size_mul(size_t a,
                                                    size_t b,
                                                    size_t& r) BMNOEXCEPT
{
    if (a && b > size_t(-1) / a)
        return false;
    r = a * b;
    return true;
}


template<class BV>
template<class V>
bool deserialization_index_serializer<BV>::validate_vector_order(
                                                        const V& v) BMNOEXCEPT
{
    const size_t sz = v.size();
    if (sz < 2)
        return true;
    for (size_t i = 1; i < sz; ++i)
    {
        if (v[i] < v[i-1])
            return false;
    }
    return true;
}


template<class BV>
template<class V>
bool deserialization_index_serializer<BV>::can_bic_encode_vector(
                                        const V& v,
                                        bool is_block_vector,
                                        size_t serialized_size) BMNOEXCEPT
{
    const size_t sz = v.size();
    if (sz < 2 || sz > size_t(~0u))
        return false;

    bm::word_t prev = 0;
    for (size_t i = 0; i < sz; ++i)
    {
        bm::id64_t v64 = bm::id64_t(v[i]);
        if (is_block_vector)
        {
            if (v64 > bm::id64_t(~0u))
                return false;
        }
        else
        {
            if (v64 > bm::id64_t(serialized_size) ||
                v64 > bm::id64_t(~0u))
                return false;
        }

        bm::word_t value = bm::word_t(v64);
        if (i && value <= prev)
            return false;
        prev = value;
    }
    return true;
}


template<class BV>
template<class V>
unsigned deserialization_index_serializer<BV>::calc_bic_delta(
                                                    const V& v) BMNOEXCEPT
{
    const size_t sz = v.size();
    if (sz < 2)
        return 0;

    bm::id64_t min_delta = bm::id64_t(v[1]) - bm::id64_t(v[0]);
    for (size_t i = 2; i < sz; ++i)
    {
        bm::id64_t delta = bm::id64_t(v[i]) - bm::id64_t(v[i-1]);
        if (delta < min_delta)
            min_delta = delta;
    }

    if (min_delta <= 1)
        return 0;

    bm::id64_t d1 = min_delta - 1;
    return d1 > 65535 ? 65535u : unsigned(d1);
}


template<class BV>
void deserialization_index_serializer<BV>::throw_bad_index()
{
    BM_ASSERT(0);
#ifndef BM_NO_STL
    throw std::logic_error("BM: deserialization index serialization format");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
}


template<class BV>
void deserialization_index_serializer<BV>::require(bool condition)
{
    if (!condition)
        throw_bad_index();
}


template<class BV>
template<class V>
unsigned deserialization_index_serializer<BV>::vector_codec(
                                                const V& v,
                                                bool is_block_vector) BMNOEXCEPT
{
    const size_t sz = v.size();
    if (!sz)
        return bm::di_format::codec_empty;

    bm::id64_t max_v = 0;
    for (size_t i = 0; i < sz; ++i)
    {
        bm::id64_t v64 = bm::id64_t(v[i]);
        if (v64 > max_v)
            max_v = v64;
    }

    if (is_block_vector || max_v <= bm::id64_t(~0u))
        return sz == 1 ?
            bm::di_format::codec_single32 :
            bm::di_format::codec_plain32;
    if (max_v <= bm::id64_t(0xFFFFFFFFFFFFull))
        return sz == 1 ?
            bm::di_format::codec_single48 :
            bm::di_format::codec_plain48;
    return sz == 1 ?
        bm::di_format::codec_single64 :
        bm::di_format::codec_plain64;
}


template<class BV>
template<class V>
size_t deserialization_index_serializer<BV>::vector_payload_size(
                                                const V& v,
                                                bool is_block_vector)
{
    unsigned codec = vector_codec(v, is_block_vector);
    switch (codec)
    {
    case bm::di_format::codec_empty:    return 0;
    case bm::di_format::codec_single32: return 4;
    case bm::di_format::codec_single48: return 6;
    case bm::di_format::codec_single64: return 8;
    case bm::di_format::codec_plain32:
    {
        size_t r;
        require(size_mul(v.size(), size_t(4), r));
        return r;
    }
    case bm::di_format::codec_plain48:
    {
        size_t r;
        require(size_mul(v.size(), size_t(6), r));
        return r;
    }
    case bm::di_format::codec_plain64:
    {
        size_t r;
        require(size_mul(v.size(), size_t(8), r));
        return r;
    }
    default:
        throw_bad_index();
    }
    return 0;
}


template<class BV>
template<class V>
void deserialization_index_serializer<BV>::validate_and_encode_vector(
                                           bm::encoder& enc,
                                           unsigned field_id,
                                           const V& v,
                                           bool is_block_vector,
                                           size_t serialized_size,
                                           unsigned compression_level) const
{
    require(validate_vector_order(v));

    const size_t sz = v.size();
    for (size_t i = 0; i < sz; ++i)
    {
        bm::id64_t v64 = bm::id64_t(v[i]);
        if (is_block_vector)
            require(v64 <= bm::id64_t(~0u));
        else
            require(v64 <= bm::id64_t(serialized_size));
    }

    unsigned codec = vector_codec(v, is_block_vector);
    if (compression_level >= 2 &&
        can_bic_encode_vector(v, is_block_vector, serialized_size))
    {
        codec = bm::di_format::codec_bic32;
    }

    enc.put_8((unsigned char)field_id);
    enc.put_8((unsigned char)codec);
    enc.put_16(0);
    enc.put_64(bm::id64_t(sz));
    unsigned char* payload_size_pos = enc.get_pos();
    enc.put_64(0);

    if (!sz)
        return;

    unsigned char* payload_pos = enc.get_pos();
    switch (codec)
    {
    case bm::di_format::codec_single32:
        enc.put_32(bm::word_t(v[0]));
        break;
    case bm::di_format::codec_single48:
        enc.put_48(bm::id64_t(v[0]));
        break;
    case bm::di_format::codec_single64:
        enc.put_64(bm::id64_t(v[0]));
        break;
    case bm::di_format::codec_plain32:
        if ((sizeof(typename V::value_type) == sizeof(bm::word_t)) &&
            (sz <= size_t(~0u)))
        {
            enc.put_32(reinterpret_cast<const bm::word_t*>(v.data()),
                       unsigned(sz));
        }
        else
        {
            for (size_t i = 0; i < sz; ++i)
                enc.put_32(bm::word_t(v[i]));
        }
        break;
    case bm::di_format::codec_plain48:
        for (size_t i = 0; i < sz; ++i)
            enc.put_48(bm::id64_t(v[i]));
        break;
    case bm::di_format::codec_plain64:
        for (size_t i = 0; i < sz; ++i)
            enc.put_64(bm::id64_t(v[i]));
        break;
    case bm::di_format::codec_bic32:
    {
        bm::word_t min_v = bm::word_t(v[0]);
        unsigned delta = calc_bic_delta(v);
        bm::id64_t max_adj64 =
            bm::id64_t(v[sz-1]) - bm::id64_t(delta) * bm::id64_t(sz - 1);
        require(max_adj64 <= bm::id64_t(~0u));
        bm::word_t max_v = bm::word_t(max_adj64);
        require(min_v < max_v);

        enc.put_32(min_v);
        enc.put_32(max_v);
        enc.put_16((unsigned short)delta);

        auto& wv = index_values_;
        bm::word_t* wv_ptr = wv.resize_no_copy(sz);
        wv_ptr[0] = min_v;
        for (size_t i = 1; i < sz; ++i)
        {
            bm::id64_t v64 =
                bm::id64_t(v[i]) - bm::id64_t(delta) * bm::id64_t(i);
            require(v64 <= bm::id64_t(~0u));
            wv_ptr[i] = bm::word_t(v64);
            require(wv_ptr[i] > wv_ptr[i-1]);
        }

        bm::bit_out<bm::encoder> bo(enc);
        if (sz > 2)
            bo.bic_encode_u32_cm(wv_ptr + 1,
                                 unsigned(sz - 2), min_v, max_v);
        bo.flush();
        break;
    }
    default:
        throw_bad_index();
    }

    unsigned char* section_end = enc.get_pos();
    enc.set_pos(payload_size_pos);
    enc.put_64(bm::id64_t(section_end - payload_pos));
    enc.set_pos(section_end);
}


template<class BV>
bool deserialization_index_deserializer<BV>::size_mul(size_t a,
                                                      size_t b,
                                                      size_t& r) BMNOEXCEPT
{
    if (a && b > size_t(-1) / a)
        return false;
    r = a * b;
    return true;
}


template<class BV>
template<class V>
bool deserialization_index_deserializer<BV>::validate_vector_order(
                                                        const V& v) BMNOEXCEPT
{
    const size_t sz = v.size();
    if (sz < 2)
        return true;
    for (size_t i = 1; i < sz; ++i)
    {
        if (v[i] < v[i-1])
            return false;
    }
    return true;
}


template<class BV>
void deserialization_index_deserializer<BV>::throw_bad_index()
{
    BM_ASSERT(0);
#ifndef BM_NO_STL
    throw std::logic_error("BM: deserialization index serialization format");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
}


template<class BV>
void deserialization_index_deserializer<BV>::require(bool condition)
{
    if (!condition)
        throw_bad_index();
}


template<class BV>
template<class V, class DEC>
void deserialization_index_deserializer<BV>::decode_vector(
                              V& v,
                              DEC& dec,
                              const unsigned char* section_end,
                              unsigned codec,
                              bm::id64_t count,
                              bool is_block_vector,
                              size_t serialized_size) const
{
    require(count <= bm::id64_t(size_t(-1)));
    const size_t sz = size_t(count);
    v.resize(sz);

    if (!sz)
    {
        require(codec == bm::di_format::codec_empty);
        return;
    }

    unsigned width = 0;
    switch (codec)
    {
    case bm::di_format::codec_single32:
        require(sz == 1);
        width = 4;
        break;
    case bm::di_format::codec_single48:
        require(sz == 1);
        width = 6;
        break;
    case bm::di_format::codec_single64:
        require(sz == 1);
        width = 8;
        break;
    case bm::di_format::codec_plain32:
        width = 4;
        break;
    case bm::di_format::codec_plain48:
        width = 6;
        break;
    case bm::di_format::codec_plain64:
        width = 8;
        break;
    case bm::di_format::codec_bic32:
    {
        require(sz >= 2);
        require(size_t(section_end - dec.get_pos()) >= 10);
        bm::word_t min_v = dec.get_32();
        bm::word_t max_v = dec.get_32();
        unsigned delta = dec.get_16();
        require(min_v < max_v);

        bm::id64_t min64 = bm::id64_t(min_v);
        bm::id64_t max64 =
            bm::id64_t(max_v) + bm::id64_t(delta) * bm::id64_t(sz - 1);
        if (!is_block_vector)
        {
            require(min64 <= bm::id64_t(serialized_size));
            require(max64 <= bm::id64_t(serialized_size));
        }

        v[0] = typename V::value_type(min_v);
        require(max64 <= bm::id64_t(~0u));
        typename V::value_type max_value =
            static_cast<typename V::value_type>(max64);
        require(max64 == bm::id64_t(max_value));
        v[sz-1] = max_value;
        if (sz > 2)
        {
            auto& wv = index_values_;
            bm::word_t* wv_ptr = wv.resize_no_copy(sz - 2);
            bm::bit_in<DEC> bi(dec);
            bi.bic_decode_u32_cm(wv_ptr, unsigned(sz - 2), min_v, max_v);
            for (size_t i = 0; i < sz - 2; ++i)
            {
                size_t target_idx = i + 1;
                bm::id64_t v64 = bm::id64_t(wv_ptr[i]) +
                    bm::id64_t(delta) * bm::id64_t(target_idx);
                if (is_block_vector)
                    require(v64 <= bm::id64_t(~0u));
                else
                    require(v64 <= bm::id64_t(serialized_size));
                typename V::value_type value =
                    static_cast<typename V::value_type>(v64);
                require(v64 == bm::id64_t(value));
                v[target_idx] = value;
            }
        }
        require(validate_vector_order(v));
        return;
    }
    default:
        throw_bad_index();
    }

    for (size_t i = 0; i < sz; ++i)
    {
        bm::id64_t v64 = 0;
        require(size_t(section_end - dec.get_pos()) >= width);
        switch (width)
        {
        case 4: v64 = dec.get_32(); break;
        case 6: v64 = dec.get_48(); break;
        case 8: v64 = dec.get_64(); break;
        default: throw_bad_index();
        }

        if (is_block_vector)
            require(v64 <= bm::id64_t(~0u));
        else
            require(v64 <= bm::id64_t(serialized_size));
        typename V::value_type value = static_cast<typename V::value_type>(v64);
        require(v64 == bm::id64_t(value));
        v[i] = value;
    }

    require(validate_vector_order(v));
}


template<class BV>
void deserialization_index<BV>::swap(deserialization_index<BV>& dindex) BMNOEXCEPT
{
    marker_offsets_.swap(dindex.marker_offsets_);
    bookmark_blocks_.swap(dindex.bookmark_blocks_);
    bookmark_offsets_.swap(dindex.bookmark_offsets_);
    bookmark_target_source_blocks_.swap(dindex.bookmark_target_source_blocks_);
    bookmark_target_blocks_.swap(dindex.bookmark_target_blocks_);
    bookmark_target_offsets_.swap(dindex.bookmark_target_offsets_);
    size_t serialized_size = serialized_size_;
    serialized_size_ = dindex.serialized_size_;
    dindex.serialized_size_ = serialized_size;
}


template<class BV>
size_t deserialization_index_serializer<BV>::serialize_size(
                                                const index_type& dindex,
                                                serialization_format format)
{
    require(dindex.bookmark_blocks_.size() ==
            dindex.bookmark_offsets_.size());
    require(dindex.bookmark_target_source_blocks_.size() ==
            dindex.bookmark_target_blocks_.size());
    require(dindex.bookmark_target_blocks_.size() ==
            dindex.bookmark_target_offsets_.size());

    size_t total = 0;
    switch (format)
    {
    case format_standalone:
        require(size_add(total,
                size_t(bm::di_format::standalone_header_size),
                total));
        break;
    case format_compact:
        require(size_add(total,
                size_t(bm::di_format::compact_header_size),
                total));
        break;
    default:
        throw_bad_index();
    }

    const size_t payloads[] =
    {
        vector_payload_size(dindex.marker_offsets_, false),
        vector_payload_size(dindex.bookmark_blocks_, true),
        vector_payload_size(dindex.bookmark_offsets_, false),
        vector_payload_size(dindex.bookmark_target_source_blocks_, true),
        vector_payload_size(dindex.bookmark_target_blocks_, true),
        vector_payload_size(dindex.bookmark_target_offsets_, false)
    };

    for (unsigned i = 0; i < bm::di_format::section_count; ++i)
    {
        require(size_add(total,
                size_t(bm::di_format::section_header_size),
                total));
        require(size_add(total, payloads[i], total));
    }
    return total;
}


template<class BV>
size_t deserialization_index_serializer<BV>::max_serialize_mem(
                                                const index_type& dindex) const
{
    size_t size = serialize_size(dindex, format_);
    size_t headroom = size / 5;
    require(size_add(size, headroom, size));
    return size;
}


template<class BV>
size_t deserialization_index_serializer<BV>::serialize(
                                            const index_type& dindex,
                                            unsigned char* buf,
                                            size_t capacity) const
{
    const size_t max_record_size = max_serialize_mem(dindex);
    require(buf);
    require(capacity >= max_record_size);

    bm::encoder enc(buf, capacity);
    unsigned flags = 0;
#ifdef BM64ADDR
    flags |= bm::di_format::flag_64addr;
#endif
    if (globals<true>::byte_order() == LittleEndian)
        flags |= bm::di_format::flag_little_endian;
    unsigned char* record_size_pos = 0;
    if (format_ == format_standalone)
    {
        enc.put_8((unsigned char)bm::di_format::magic0);
        enc.put_8((unsigned char)bm::di_format::magic1);
        enc.put_8((unsigned char)bm::di_format::version);
        enc.put_8((unsigned char)flags);
        enc.put_16(0);
        record_size_pos = enc.get_pos();
        enc.put_64(0);
        enc.put_64(bm::id64_t(dindex.serialized_size_));
        enc.put_32(bm::di_format::section_count);
    }
    else
    {
        enc.put_8((unsigned char)flags);
        enc.put_64(bm::id64_t(dindex.serialized_size_));
    }

    validate_and_encode_vector(enc,
            bm::di_format::field_marker_offsets,
            dindex.marker_offsets_, false, dindex.serialized_size_,
            compression_level_);
    validate_and_encode_vector(enc,
            bm::di_format::field_bookmark_blocks,
            dindex.bookmark_blocks_, true, dindex.serialized_size_,
            compression_level_);
    validate_and_encode_vector(enc,
            bm::di_format::field_bookmark_offsets,
            dindex.bookmark_offsets_, false, dindex.serialized_size_,
            compression_level_);
    validate_and_encode_vector(enc,
            bm::di_format::field_bookmark_target_source_blocks,
                               dindex.bookmark_target_source_blocks_, true,
                               dindex.serialized_size_, compression_level_);
    validate_and_encode_vector(enc,
            bm::di_format::field_bookmark_target_blocks,
            dindex.bookmark_target_blocks_, true, dindex.serialized_size_,
            compression_level_);
    validate_and_encode_vector(enc,
            bm::di_format::field_bookmark_target_offsets,
            dindex.bookmark_target_offsets_, false, dindex.serialized_size_,
            compression_level_);

    const size_t actual_size = enc.size();
    require(actual_size <= capacity);

    if (record_size_pos)
    {
        unsigned char* end_pos = enc.get_pos();
        enc.set_pos(record_size_pos);
        enc.put_64(bm::id64_t(actual_size));
        enc.set_pos(end_pos);
    }

    return actual_size;
}


template<class BV>
size_t deserialization_index_serializer<BV>::serialize(
                                            const index_type& dindex,
                                            buffer& buf) const
{
    size_t capacity = max_serialize_mem(dindex);

    buf.resize(capacity, false);
    size_t actual_size = serialize(dindex, buf.data(), buf.size());
    buf.resize(actual_size, false);
    return actual_size;
}


template<class BV>
size_t deserialization_index_deserializer<BV>::deserialize(
                                              index_type& dindex,
                                              const unsigned char* buf,
                                              size_t available_size) const
{
    require(buf);
    require(available_size >= (format_ == format_standalone ?
            bm::di_format::standalone_header_size :
            bm::di_format::compact_header_size));

    unsigned flags;
    if (format_ == format_standalone)
    {
        require(buf[0] == bm::di_format::magic0);
        require(buf[1] == bm::di_format::magic1);
        require(buf[2] == bm::di_format::version);
        flags = buf[3];
    }
    else
    {
        flags = buf[0];
    }
    require((flags & ~bm::di_format::flags_mask) == 0);

    ByteOrder bo_current = globals<true>::byte_order();
    ByteOrder bo_serial =
        (flags & bm::di_format::flag_little_endian) ?
            LittleEndian : BigEndian;

    if (bo_current == bo_serial)
        return deserialize_impl<bm::decoder>(dindex, buf, available_size,
                                             format_);

    switch (bo_current)
    {
    case BigEndian:
        return deserialize_impl<bm::decoder_big_endian>(dindex, buf,
                                                        available_size,
                                                        format_);
    case LittleEndian:
        return deserialize_impl<bm::decoder_little_endian>(dindex, buf,
                                                           available_size,
                                                           format_);
    default:
        BM_ASSERT(0);
    }
    return 0;
}


template<class BV>
template<class DEC>
size_t deserialization_index_deserializer<BV>::deserialize_impl(
                                              index_type& dindex,
                                              const unsigned char* buf,
                                              size_t available_size,
                                              serialization_format format) const
{
    require(buf);
    require(available_size >= (format == format_standalone ?
            bm::di_format::standalone_header_size :
            bm::di_format::compact_header_size));

    DEC dec(buf);
    bm::id64_t record_size64 = bm::id64_t(available_size);
    bm::id64_t serialized_size64 = 0;

    if (format == format_standalone)
    {
        require(dec.get_8() == bm::di_format::magic0);
        require(dec.get_8() == bm::di_format::magic1);
        require(dec.get_8() == bm::di_format::version);
        unsigned flags = dec.get_8();
        require((flags & ~bm::di_format::flags_mask) == 0);
        require(dec.get_16() == 0);
        record_size64 = dec.get_64();
        serialized_size64 = dec.get_64();
        bm::word_t section_count = dec.get_32();

        require(record_size64 <= bm::id64_t(available_size));
        require(record_size64 <= bm::id64_t(size_t(-1)));
        require(section_count ==
                bm::di_format::section_count);
    }
    else
    {
        unsigned flags = dec.get_8();
        require((flags & ~bm::di_format::flags_mask) == 0);
        serialized_size64 = dec.get_64();
    }

    require(serialized_size64 <= bm::id64_t(size_t(-1)));

    const size_t record_size = size_t(record_size64);
    const size_t source_size = size_t(serialized_size64);
    const unsigned char* record_end = buf + record_size;

    auto& tmp = pending_index_;
    tmp.clear();
    tmp.serialized_size_ = source_size;

    bool seen[bm::di_format::section_count] = { false };
    for (unsigned section = 0;
         section < bm::di_format::section_count; ++section)
    {
        require(size_t(record_end - dec.get_pos()) >=
                bm::di_format::section_header_size);
        unsigned field_id = dec.get_8();
        unsigned codec = dec.get_8();
        require(dec.get_16() == 0);
        bm::id64_t count = dec.get_64();
        bm::id64_t payload_size64 = dec.get_64();
        require(field_id >= 1 &&
                field_id <= bm::di_format::section_count);
        require(!seen[field_id - 1]);
        seen[field_id - 1] = true;
        require(payload_size64 <= bm::id64_t(record_end - dec.get_pos()));
        require(payload_size64 <= bm::id64_t(size_t(-1)));

        const unsigned char* section_end = dec.get_pos() + size_t(payload_size64);
        switch (field_id)
        {
        case bm::di_format::field_marker_offsets:
            decode_vector(tmp.marker_offsets_, dec, section_end, codec, count,
                          false, source_size);
            break;
        case bm::di_format::field_bookmark_blocks:
            decode_vector(tmp.bookmark_blocks_, dec, section_end, codec, count,
                          true, source_size);
            break;
        case bm::di_format::field_bookmark_offsets:
            decode_vector(tmp.bookmark_offsets_, dec, section_end, codec, count,
                          false, source_size);
            break;
        case bm::di_format::
                field_bookmark_target_source_blocks:
            decode_vector(tmp.bookmark_target_source_blocks_, dec, section_end,
                          codec, count, true, source_size);
            break;
        case bm::di_format::field_bookmark_target_blocks:
            decode_vector(tmp.bookmark_target_blocks_, dec, section_end, codec,
                          count, true, source_size);
            break;
        case bm::di_format::field_bookmark_target_offsets:
            decode_vector(tmp.bookmark_target_offsets_, dec, section_end, codec,
                          count, false, source_size);
            break;
        default:
            throw_bad_index();
        }
        require(dec.get_pos() == section_end);
    }

    require(dec.get_pos() == record_end);
    require(tmp.bookmark_blocks_.size() == tmp.bookmark_offsets_.size());
    require(tmp.bookmark_target_source_blocks_.size() ==
            tmp.bookmark_target_blocks_.size());
    require(tmp.bookmark_target_blocks_.size() ==
            tmp.bookmark_target_offsets_.size());

    dindex.swap(tmp);
    return record_size;
}


template<class BV>
void deserialization_index<BV>::add_marker_offset(size_t marker_pos)
{
    if (marker_pos != size_t(marker_offset_type(marker_pos)))
    {
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error("BM: marker offset overflow");
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    }
    marker_offsets_.push_back(marker_offset_type(marker_pos));
}


template<class BV>
void deserialization_index<BV>::add_bookmark(typename BV::block_idx_type nb,
                                             size_t marker_pos)
{
    if (marker_pos != size_t(marker_offset_type(marker_pos)))
    {
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error("BM: bookmark offset overflow");
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    }
    bookmark_blocks_.push_back(nb);
    bookmark_offsets_.push_back(marker_offset_type(marker_pos));
}


template<class BV>
void deserialization_index<BV>::add_bookmark_target(
        typename BV::block_idx_type bookmark_nb,
        typename BV::block_idx_type target_nb,
        size_t target_pos)
{
    if (target_pos != size_t(marker_offset_type(target_pos)))
    {
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error("BM: bookmark target offset overflow");
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    }
    bookmark_target_source_blocks_.push_back(bookmark_nb);
    bookmark_target_blocks_.push_back(target_nb);
    bookmark_target_offsets_.push_back(marker_offset_type(target_pos));
}


template<class BV>
bool deserialization_index<BV>::find_bookmark(
        typename BV::block_idx_type target_nb,
        typename BV::block_idx_type& bookmark_nb,
        size_t& bookmark_pos) const BMNOEXCEPT
{
    const size_t sz = bookmark_blocks_.size();
    if (!sz)
        return false;

    const size_t linear_cutoff = 8;
    size_t left = 0, right = sz;
    while (right - left > linear_cutoff)
    {
        size_t mid = left + ((right - left) >> 1);
        if (bookmark_blocks_[mid] <= target_nb)
            left = mid + 1;
        else
            right = mid;
    }
    while (left < right && bookmark_blocks_[left] <= target_nb)
        ++left;
    if (!left)
        return false;

    --left;
    bookmark_nb = bookmark_blocks_[left];
    bookmark_pos = size_t(bookmark_offsets_[left]);
    return true;
}


template<class BV>
bool deserialization_index<BV>::find_bookmark_target(
        typename BV::block_idx_type target_nb,
        typename BV::block_idx_type& bookmark_nb,
        typename BV::block_idx_type& bookmark_target_nb,
        size_t& bookmark_target_pos) const BMNOEXCEPT
{
    const size_t sz = bookmark_target_blocks_.size();
    if (!sz)
        return false;

    const size_t linear_cutoff = 8;
    size_t left = 0, right = sz;
    while (right - left > linear_cutoff)
    {
        size_t mid = left + ((right - left) >> 1);
        if (bookmark_target_blocks_[mid] <= target_nb)
            left = mid + 1;
        else
            right = mid;
    }
    while (left < right && bookmark_target_blocks_[left] <= target_nb)
        ++left;
    if (!left)
        return false;

    --left;
    bookmark_nb = bookmark_target_source_blocks_[left];
    bookmark_target_nb = bookmark_target_blocks_[left];
    bookmark_target_pos = size_t(bookmark_target_offsets_[left]);
    return true;
}


template<class BV>
bool deserialization_index<BV>::find_next_marker_offset(
        size_t marker_pos, size_t& marker_idx, size_t& next_marker_pos) const BMNOEXCEPT
{
    const size_t sz = marker_offsets_.size();
    if (marker_idx < sz && size_t(marker_offsets_[marker_idx]) <= marker_pos)
    {
        const size_t linear_cutoff = 8;
        size_t left = marker_idx, right = sz;
        while (right - left > linear_cutoff)
        {
            size_t mid = left + ((right - left) >> 1);
            if (size_t(marker_offsets_[mid]) <= marker_pos)
                left = mid + 1;
            else
                right = mid;
        }
        while (left < right && size_t(marker_offsets_[left]) <= marker_pos)
            ++left;
        marker_idx = left;
    }
    if (marker_idx >= sz)
        return false;

    next_marker_pos = size_t(marker_offsets_[marker_idx]);
    return next_marker_pos > marker_pos;
}


/**
    Iterator to walk forward the serialized stream.

    \internal
    \ingroup bvserial 
*/
template<class BV, class SerialIterator>
class iterator_deserializer
{
public:
    typedef BV                               bvector_type;
    typedef typename bvector_type::size_type size_type;
    typedef SerialIterator                   serial_iterator_type;
public:

    /// set deserialization range [from, to]
    void set_range(size_type from, size_type to);

    /// disable range filtration
    void unset_range() BMNOEXCEPT { is_range_set_ = false; }

    size_type deserialize(bvector_type&         bv,
                          serial_iterator_type& sit,
                          bm::word_t*           temp_block,
                          set_operation         op = bm::set_OR,
                          bool                  exit_on_one = false);

private:
    typedef typename BV::blocks_manager_type            blocks_manager_type;
    typedef typename bvector_type::block_idx_type       block_idx_type;

    /// load data from the iterator of type "id list"
    static
    void load_id_list(bvector_type&         bv, 
                      serial_iterator_type& sit,
                      unsigned              id_count,
                      bool                  set_clear);

    /// Finalize the deserialization (zero target vector tail or bit-count tail)
    static
    size_type finalize_target_vector(blocks_manager_type& bman,
                                     set_operation        op,
                                     size_type            bv_block_idx);

    /// Process (obsolete) id-list serialization format
    static
    size_type process_id_list(bvector_type&         bv,
                              serial_iterator_type& sit,
                              set_operation         op);
    static
    const char* err_msg() BMNOEXCEPT
                { return "BM::de-serialization format error"; }
private:
    bool                       is_range_set_ = false;
    size_type                  nb_range_from_ = 0;
    size_type                  nb_range_to_ = 0;
};

/** \brief Retained block scratch lent to short-lived stream iterators.
    \ingroup bvserial
    \internal
    \tparam Alloc Application allocator. One workspace serves one active iterator.
*/
template<class Alloc>
struct serial_iterator_workspace
{
    bm::heap_vector<bm::gap_word_t, Alloc, true> positions; ///< Block positions.
    bm::heap_vector<bm::word_t, Alloc, true> exceptions0; ///< First exception scratch.
    bm::heap_vector<bm::word_t, Alloc, true> exceptions1; ///< Second exception scratch.
    bm::bwt_full_workspace<Alloc> inverse; ///< Lazy BWT inverse scratch.
};

/*!
    @brief Serialization stream iterator

    Iterates blocks and control tokens of serialized bit-stream
    \tparam DEC Decoder type.
    \tparam BLOCK_IDX Block index type.
    \tparam Alloc Application bvector allocator, forwarded to decoder scratch.
    \ingroup bvserial
    @internal
*/
template<class DEC, typename BLOCK_IDX, class Alloc = bm::standard_allocator>
class serial_stream_iterator : protected deseriaizer_base<DEC, BLOCK_IDX, Alloc>
{
public:
    typedef typename deseriaizer_base<DEC, BLOCK_IDX, Alloc>::decoder_type decoder_type;
    typedef BLOCK_IDX   block_idx_type;
    typedef deseriaizer_base<DEC, block_idx_type, Alloc> parent_type;

public:
    /** \brief Construct a stream cursor, optionally borrowing retained scratch.
        \param buf Serialized bvector source.
        \param workspace Exclusive scratch surviving the iterator, or null
            to use locally owned storage.
    */
    serial_stream_iterator(const unsigned char* buf,
                           bm::serial_iterator_workspace<Alloc>* workspace = nullptr);
    ~serial_stream_iterator();


    /// serialized bitvector size
    block_idx_type bv_size() const { return bv_size_; }

    /// Returns true if end of bit-stream reached 
    bool is_eof() const { return end_of_stream_; }

    /// get next block
    void next();

	/// skip all zero or all-one blocks
	block_idx_type skip_mono_blocks() BMNOEXCEPT;

    /// read bit block, using logical operation
    unsigned get_bit_block(bm::word_t*       dst_block, 
                           bm::word_t*       tmp_block,
                           set_operation     op);


    /// Read gap block data (with head)
    void get_gap_block(bm::gap_word_t* dst_block);

    /// Return current decoder size
    unsigned dec_size() const { return decoder_.size(); }

    /// Get low level access to the decoder (use carefully)
    decoder_type& decoder() { return decoder_; }

    /// iterator is a state machine, this enum encodes 
    /// its key value
    ///
    enum iterator_state 
    {
        e_unknown = 0,
        e_list_ids,     ///< plain int array
        e_blocks,       ///< stream of blocks
        e_zero_blocks,  ///< one or more zero bit blocks
        e_one_blocks,   ///< one or more all-1 bit blocks
        e_bit_block,    ///< one bit block
        e_gap_block     ///< one gap block

    };

    /// Returns iterator internal state
    iterator_state state() const BMNOEXCEPT { return this->state_; }

    iterator_state get_state() const BMNOEXCEPT { return this->state_; }
    /// Number of ids in the inverted list (valid for e_list_ids)
    unsigned get_id_count() const BMNOEXCEPT { return this->id_cnt_; }

    /// Get last id from the id list
    bm::id_t get_id() const BMNOEXCEPT { return this->last_id_; }

    /// Get current block index 
    block_idx_type block_idx() const BMNOEXCEPT { return this->block_idx_; }

public:
    /// member function pointer for bitset-bitset get operations
    /// 
    typedef 
        unsigned (serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::*get_bit_func_type)
                                                (bm::word_t*,bm::word_t*);

    unsigned 
    get_bit_block_ASSIGN(bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_OR    (bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_AND   (bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_SUB   (bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_XOR   (bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_COUNT (bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_COUNT_AND(bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_COUNT_OR(bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_COUNT_XOR(bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_COUNT_SUB_AB(bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_COUNT_SUB_BA(bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_COUNT_A(bm::word_t* dst_block, bm::word_t* tmp_block);
    unsigned 
    get_bit_block_COUNT_B(bm::word_t* dst_block, bm::word_t* tmp_block)
    {
        return get_bit_block_COUNT(dst_block, tmp_block);
    }

    /// Get array of bits out of the decoder into bit block
    /// (Converts inverted list into bits)
    /// Returns number of words (bits) being read
    unsigned get_arr_bit(bm::word_t* dst_block, 
                         bool clear_target=true) BMNOEXCEPT;

	/// Get current block type
	unsigned get_block_type() const BMNOEXCEPT { return block_type_; }

	unsigned get_bit() BMNOEXCEPT;
 
    void get_inv_arr(bm::word_t* block) BMNOEXCEPT;

    /// Try to skip if skip bookmark is available within reach
    /// @return true if skip went well
    ///
    bool try_skip(block_idx_type nb, block_idx_type expect_nb) BMNOEXCEPT
    {
        block_idx_type new_nb = parent_type::try_skip(decoder_, nb, expect_nb);
        if (new_nb)
        {
            block_idx_ = new_nb; state_ = e_blocks;
        }
        return new_nb;
    }

protected:
    get_bit_func_type  bit_func_table_[bm::set_END];

    unsigned char header_flag_;

    decoder_type       decoder_;
    bool               end_of_stream_;
    block_idx_type     bv_size_;
    iterator_state     state_;
    unsigned           id_cnt_;  ///< Id counter for id list
    bm::id_t           last_id_; ///< Last id from the id list
    gap_word_t         glevels_[bm::gap_levels]; ///< GAP levels

    unsigned           block_type_;     ///< current block type
    block_idx_type     block_idx_;      ///< current block index
    block_idx_type     mono_block_cnt_; ///< number of 0 or 1 blocks

    gap_word_t         gap_head_;
    gap_word_t*        block_idx_arr_;
    bm::serial_iterator_workspace<Alloc> owned_workspace_; ///< Fallback scratch for standalone iteration.
};

/**
    Deserializer, performs logical operations between bit-vector and
    serialized bit-vector. This utility class potentially provides faster
    and/or more memory efficient operation than more conventional deserialization
    into memory bvector and then logical operation

    \ingroup bvserial 
*/
template<typename BV>
class operation_deserializer
{
public:
    typedef BV                                      bvector_type;
    typedef typename BV::allocator_type             allocator_type;
    typedef typename bvector_type::size_type        size_type;
    typedef bm::bv_ref_vector<BV>                   bv_ref_vector_type;

public:
    operation_deserializer();
    ~operation_deserializer();

    /*!
    \brief Deserialize bvector using buffer as set operation argument

    \param bv - target bvector
    \param buf - serialized buffer used as as a logical operation argument
    \param op - set algebra operation (default: OR)
    \param exit_on_one - quick exit if set operation found some result

    \return bitcount (for COUNT_* operations)
    */
    size_type deserialize(bvector_type&       bv,
                         const unsigned char* buf,
                         set_operation        op,
                         bool                 exit_on_one = false);

    /*!
        Deserialize range using mask vector (AND)
        \param bv - target bvector (should be set ranged)
        \param buf - serialized buffer pointer
        \param idx_from - range of bits set for deserialization [from..to]
        \param idx_to - range of bits [from..to]
    */
    void deserialize_range(bvector_type&       bv,
                           const unsigned char* buf,
                           size_type            idx_from,
                           size_type            idx_to);




    // -----------------------------------------------------------------
    // obsolete methods (switch to new ones, without team_block)
    //

    /*!
    \brief Obsolete! Deserialize bvector using buffer as set operation argument
    
    \param bv - target bvector
    \param buf - serialized buffer as a logical argument
    \param op - set algebra operation (default: OR)
    \param exit_on_one - quick exit if set operation found some result
    
    \return bitcount (for COUNT_* operations)
    */
    size_type deserialize(bvector_type&       bv,
                         const unsigned char* buf, 
                         bm::word_t*,          /*temp_block,*/
                         set_operation        op = bm::set_OR,
                         bool                 exit_on_one = false)
        { return deserialize(bv, buf, op, exit_on_one); }

    /*!
        Deserialize range using mask vector (AND)
        \param bv - target bvector (should be set ranged)
        \param buf - serialized buffer pointer
        \param idx_from - range of bits set for deserialization [from..to]
        \param idx_to - range of bits [from..to]
    */
    void deserialize_range(bvector_type&       bv,
                           const unsigned char* buf,
                           bm::word_t*,         /* temp_block, */
                           size_type            idx_from,
                           size_type            idx_to)
        { deserialize_range(bv, buf, idx_from, idx_to); }
    // -----------------------------------------------------------------

    /**
        Attach collection of reference vectors for XOR serialization
        (no transfer of ownership for the pointer)
        @internal
    */
    void set_ref_vectors(const bv_ref_vector_type* ref_vect)
        { ref_vect_ = ref_vect; }

private:
    size_type deserialize_xor(bvector_type&       bv,
                              const unsigned char* buf,
                              set_operation        op,
                              bool                 exit_on_one);
    static
    size_type deserialize_xor(bvector_type&       bv,
                              bvector_type&       bv_tmp,
                              set_operation       op);

    void deserialize_xor_range(bvector_type&       bv,
                                    const unsigned char* buf,
                                    size_type            idx_from,
                                    size_type            idx_to);

private:
    typedef typename bvector_type::block_idx_type         block_idx_type;
    typedef
        typename BV::blocks_manager_type               blocks_manager_type;
    typedef
        serial_stream_iterator<bm::decoder, block_idx_type, allocator_type> serial_stream_current;
    typedef
        serial_stream_iterator<bm::decoder_big_endian, block_idx_type, allocator_type> serial_stream_be;
    typedef 
        serial_stream_iterator<bm::decoder_little_endian, block_idx_type, allocator_type> serial_stream_le;
    typedef
        bm::deserializer<BV, bm::decoder_little_endian> deserializer_le;
    typedef
        bm::deserializer<BV, bm::decoder_big_endian> deserializer_be;

private:
    allocator_type       alloc_;
    bm::word_t*          temp_block_;

    /// default stream iterator (same endian)
    bm::iterator_deserializer<BV, serial_stream_current> it_d_;
    /// big-endian stream iterator
    bm::iterator_deserializer<BV, serial_stream_be> it_d_be_;
    /// little-endian stream iterator
    bm::iterator_deserializer<BV, serial_stream_le> it_d_le_;

    deserializer<BV, bm::decoder> de_;
    bm::serial_iterator_workspace<allocator_type> iterator_workspace_; ///< Retained scratch across operation calls.
    deserializer_le de_le_;
    deserializer_be de_be_;

    bvector_type bv_tmp_;


    // XOR compression related fields
    //
    const bv_ref_vector_type* ref_vect_; ///< xor ref.vector


};




//----------------------------------------------------------------------------
//
//----------------------------------------------------------------------------


/// \internal
/// \ingroup bvserial
enum serialization_header_mask {
    BM_HM_DEFAULT = 1,
    BM_HM_RESIZE  = (1 << 1),  ///< resized vector
    BM_HM_ID_LIST = (1 << 2),  ///< id list stored
    BM_HM_NO_BO   = (1 << 3),  ///< no byte-order
    BM_HM_NO_GAPL = (1 << 4),  ///< no GAP levels
    BM_HM_64_BIT  = (1 << 5),  ///< 64-bit vector
    BM_HM_HXOR    = (1 << 6),  ///< reference-XOR compression turned ON
    BM_HM_SPARSE  = (1 << 7)   ///< Stream may contain grouped superblock records.
};


// --------------------------------------------------------------------
// Serialization stream encoding constants
//

const unsigned char set_block_end               = 0;  //!< End of serialization
const unsigned char set_block_1zero             = 1;  //!< One all-zero block
const unsigned char set_block_1one              = 2;  //!< One block all-set (1111...)
const unsigned char set_block_8zero             = 3;  //!< Up to 256 zero blocks
const unsigned char set_block_8one              = 4;  //!< Up to 256 all-set blocks
const unsigned char set_block_16zero            = 5;  //!< Up to 65536 zero blocks
const unsigned char set_block_16one             = 6;  //!< UP to 65536 all-set blocks
const unsigned char set_block_32zero            = 7;  //!< Up to 4G zero blocks
const unsigned char set_block_32one             = 8;  //!< UP to 4G all-set blocks
const unsigned char set_block_azero             = 9;  //!< All other blocks zero
const unsigned char set_block_aone              = 10; //!< All other blocks one
const unsigned char set_block_bit               = 11; //!< Plain bit block
const unsigned char set_block_sgapbit           = 12; //!< SGAP compressed bitblock
const unsigned char set_block_sgapgap           = 13; //!< SGAP compressed GAP block
const unsigned char set_block_gap               = 14; //!< Plain GAP block
const unsigned char set_block_gapbit            = 15; //!< GAP compressed bitblock
const unsigned char set_block_arrbit            = 16; //!< List of bits ON
const unsigned char set_block_bit_interval      = 17; //!< Interval block
const unsigned char set_block_arrgap            = 18; //!< List of bits ON (GAP block)
const unsigned char set_block_bit_1bit          = 19; //!< Bit block with 1 bit ON
const unsigned char set_block_gap_egamma        = 20; //!< Gamma compressed GAP block
const unsigned char set_block_arrgap_egamma     = 21; //!< Gamma compressed delta GAP array
const unsigned char set_block_bit_0runs         = 22; //!< Bit block with encoded zero intervals
const unsigned char set_block_arrgap_egamma_inv = 23; //!< Gamma compressed inverted delta GAP array
const unsigned char set_block_arrgap_inv        = 24; //!< List of bits OFF (GAP block)
const unsigned char set_block_64zero            = 25; //!< lots of zero blocks
const unsigned char set_block_64one             = 26; //!< lots of all-set blocks

const unsigned char set_block_gap_bienc         = 27; //!< Interpolated GAP block (legacy)
const unsigned char set_block_arrgap_bienc      = 28; //!< Interpolated GAP array
const unsigned char set_block_arrgap_bienc_inv  = 29; //!< Interpolated GAP array (inverted)
const unsigned char set_block_arrbit_inv        = 30; //!< List of bits OFF
const unsigned char set_block_arr_bienc         = 31; //!< Interpolated block as int array
const unsigned char set_block_arr_bienc_inv     = 32; //!< Interpolated inverted block int array
const unsigned char set_block_bitgap_bienc      = 33; //!< Interpolated bit-block as GAPs
const unsigned char set_block_bit_digest0       = 34; //!< H-compression with digest mask

const unsigned char set_block_ref_eq            = 35; //!< block is a copy of a reference block
const unsigned char set_block_xor_ref8          = 36; //!< block is masked XOR of a reference block (8-bit)
const unsigned char set_block_xor_ref16         = 37; //!< block is masked XOR of a reference block (16-bit)
const unsigned char set_block_xor_ref32         = 38; //!< ..... 32-bit (should never happen)
const unsigned char set_block_xor_gap_ref8      = 39; //!< ..... 8-bit
const unsigned char set_block_xor_gap_ref16     = 40; //!< ..... 16-bit
const unsigned char set_block_xor_gap_ref32     = 41; //!< ..... 32-bit (should never happen)
const unsigned char set_block_xor_chain         = 42; //!< XOR chain (composit of sub-blocks)

const unsigned char set_block_gap_bienc_v2        = 43; //!< Interpolated GAP block (v2)
const unsigned char set_block_arrgap_bienc_v2     = 44; //!< //!< Interpolated GAP array (v2)
const unsigned char set_block_arrgap_bienc_inv_v2 = 45; //!< Interpolated GAP array (inverted)
const unsigned char set_block_bitgap_bienc_v2     = 46; //!< Interpolated bit-block as GAPs (v2 - reseved)

const unsigned char set_nb_bookmark16           = 47; //!< jump ahead mark (16-bit)
const unsigned char set_nb_bookmark24           = 48; //!< jump ahead mark (24-bit)
const unsigned char set_nb_bookmark32           = 49; //!< jump ahead mark (32-bit)
const unsigned char set_nb_sync_mark8           = 50; //!< bookmark sync point (8-bits)
const unsigned char set_nb_sync_mark16          = 51;
const unsigned char set_nb_sync_mark24          = 52;
const unsigned char set_nb_sync_mark32          = 53;
const unsigned char set_nb_sync_mark48          = 54;
const unsigned char set_nb_sync_mark64          = 55; //!< ..... 64-bit (should never happen)

const unsigned char set_sblock_bienc            = 56; //!< super-block interpolated list
const unsigned char set_block_arr_bienc_8bh     = 57; //!< BIC block 8bit header 

const unsigned char set_block_xor_ref8_um       = 58; //!< block is un-masked XOR of a reference block (8-bit)
const unsigned char set_block_xor_ref16_um      = 59; //!< block is un-masked XOR of a reference block (16-bit)
const unsigned char set_block_xor_ref32_um      = 60; //!< ..... 32-bit (should never happen)

const unsigned char set_block_gap_bienc_v3      = 61; //!< Interpolated GAP array (v3)
const unsigned char set_block_gap_bienc_v3s     = 62; //!< Interpolated GAP array (v3)
const unsigned char set_block_arr_bienc_v3      = 63; //!< Interpolated array (v3)
const unsigned char set_block_arr_bienc_inv_v3  = 64; //!< Interpolated array (v3)
const unsigned char set_block_arr_bienc_v3s     = 65; //!< Interpolated array (v3)
const unsigned char set_block_arr_bienc_inv_v3s = 66; //!< Interpolated array (v3)
const unsigned char set_block_gap_egamma_v3     = 67; //!< Gamma compressed GAP block (v3)
const unsigned char set_sblock_bienc_v3         = 68; //!< super-block interpolated list v3
const unsigned char set_sblock_bienc_gaps_v3    = 69; //!< Reserved sparse GAP superblock (69), no wire payload defined.

// Released opcode IDs 0..69 above are permanent, including reserved entries.
// New retained top-level records and inner frame markers share this registry.
// 70..71 VACANT: retired unreleased horizontal residual/formula formats.
const unsigned char set_block_bwt              = 72; //!< framed BWT and/or periodic residual
// 73 VACANT: frozen unreleased wave-BWT format.
const unsigned char set_block_bwt_full_post    = 74; //!< whole-block BWT primary index
// 75 VACANT: frozen unreleased single-chain periodic format.
const unsigned char set_block_periodic_groups  = 76; //!< grouped periodic formula
const unsigned char set_block_bwt_periodic_post = 77; //!< grouped formula then full BWT inverse
const unsigned char set_block_periodic_groups_reduced = 78; //!< min-length reduced step-1 starts
const unsigned char set_block_bwt_periodic_reduced = 79; //!< reduced formula then BWT inverse
const unsigned char set_block_periodic_groups_first = 80; //!< explicit first step-1 start
const unsigned char set_block_bwt_periodic_first = 81; //!< explicit first start then BWT inverse
// 82..83 VACANT: retired unreleased BIC-ends formats.
const unsigned char set_block_periodic_interleaved_fixed = 84; //!< fixed start/end interleaving
const unsigned char set_block_bwt_interleaved_fixed = 85; //!< fixed interleaving then BWT inverse
// 86..89 VACANT: retired unreleased formula variants.
// 90 VACANT: retired unreleased fixed-wave superblock format.
// 91 VACANT: retired unreleased interleaved correction flags.
const unsigned char set_sblock_bienc_adaptive = 92; //!< adaptive steps and grouped flags
// 93 VACANT: retired unreleased adaptive GAP-XOR.
const unsigned char set_block_gap_xor_framed = 94; //!< GAP base plus global BIC XOR residual
// 95 VACANT: retired unreleased packed-wave BWT.
const unsigned char set_block_bwt_unpacked = 96; //!< whole-block BWT with direct BIC payload
// 97 VACANT: retired unreleased BIC-only adaptive-wave superblock format.
const unsigned char set_sblock_bienc_large = 98; //!< positive/inverse high-count superblock BIC
const unsigned char set_block_xor_ref8_h64 = 99; //!< Opcode 99 (bm::set_block_xor_ref8_h64): 8-bit row ID and H64 wave mask.
const unsigned char set_block_xor_gather = 100; //!< Opcode 100 (bm::set_block_xor_gather): flags, H64 wave mask, gamma row IDs, optional polarity bits, residual.
const unsigned char set_block_xor_ref_delta = 101; //!< Opcode 101 (bm::set_block_xor_ref_delta): H64, gamma distance, one polarity bit.
/// Opcode 102 (bm::set_block_xor_parallel_gather): same-position reference waves.
/// Residual and reference metadata share a bit accumulator.
const unsigned char set_block_xor_parallel_gather = 102;
const unsigned char set_block_xor_ref_shared = 103; //!< opcode 103 (bm::set_block_xor_ref_shared): shared residual followed by one positive plane delta and polarity.
// 104..105 VACANT: archived standalone byte-BWT prototypes.
const unsigned char set_block_arithmetic = 106; //!< Opcode 106 (bm::set_block_arithmetic): bounded byte/nibble adaptive arithmetic.
const unsigned char set_block_bit_0runs_arithmetic = 107; //!< Opcode 107 (bm::set_block_bit_0runs_arithmetic): copied 0runs words with bounded virtual-zero arithmetic.
const unsigned char set_sblock_bienc_wave_runs = 108; //!< Opcode 108 (bm::set_sblock_bienc_wave_runs): experimental adaptive BIC/gamma map and paired-run payload; zero extension bit after width.
const unsigned char set_sblock_bienc_wave_hierarchical = 109; //!< Opcode 109 (bm::set_sblock_bienc_wave_hierarchical): two-level wave maps, optional FULL-block map and up to eight run/gap dictionary entries.
const unsigned char set_block_gap_arithmetic = 110; //!< Opcode 110 (bm::set_block_gap_arithmetic): two-context magnitude GAP base with unchanged BIC exceptions.
/// Opcode 111 (bm::set_sblock_bienc_selective) stores block polarities and BIC exceptions.
const unsigned char set_sblock_bienc_selective = 111;
// 112..127 VACANT: unassigned.
// 128..255 are packed zero-run framing, NOT available for ordinary opcodes.
// Retired experimental streams require their original decoder. In particular,
// earlier experiments using 90 or 97 require their original decoder.

/// Compile-time guard for new assignments; do not include vacant IDs here.
constexpr unsigned char serialization_new_opcodes[] = {
    bm::set_sblock_bienc_selective,
    set_block_bwt,
    set_block_bwt_full_post,
    set_block_periodic_groups, set_block_bwt_periodic_post,
    set_block_periodic_groups_reduced, set_block_bwt_periodic_reduced,
    set_block_periodic_groups_first, set_block_bwt_periodic_first,
    set_block_periodic_interleaved_fixed, set_block_bwt_interleaved_fixed,
    set_sblock_bienc_adaptive,
    set_block_gap_xor_framed, set_block_bwt_unpacked, bm::set_block_arithmetic, bm::set_block_bit_0runs_arithmetic,
    set_sblock_bienc_wave_runs, set_sblock_bienc_wave_hierarchical, set_sblock_bienc_large, bm::set_block_xor_ref8_h64, bm::set_block_xor_gather, bm::set_block_xor_ref_delta, bm::set_block_xor_parallel_gather, bm::set_block_xor_ref_shared, bm::set_block_gap_arithmetic
};
constexpr bool serialization_new_opcode_numbers_valid()
{
    bool used[128] = {};
    for (unsigned code : serialization_new_opcodes)
    {
        if (code <= 69 || code >= 128 || used[code]) return false;
        used[code] = true;
    }
    return true;
}
static_assert(serialization_new_opcode_numbers_valid(),
              "New serialization opcodes must be unique and within 70..127");

/// Internal bounds for the retained opcode-92 layout and its scratch buffers.
constexpr unsigned sblock_adaptive_min_step = 16;
constexpr unsigned sblock_adaptive_max_entries = bm::gap_max_bits - 1;
constexpr unsigned sblock_adaptive_max_windows =
    1 + (sblock_adaptive_max_entries - 1) / sblock_adaptive_min_step;

inline bool bwt_is_bic_marker(unsigned char marker) BMNOEXCEPT
{
    switch (marker)
    {
    case set_block_arrgap_bienc:
    case set_block_arrgap_bienc_inv:
    case set_block_arrgap_bienc_v2:
    case set_block_arrgap_bienc_inv_v2:
    case set_block_arr_bienc:
    case set_block_arr_bienc_inv:
    case set_block_arr_bienc_8bh:
    case set_block_arr_bienc_v3:
    case set_block_arr_bienc_inv_v3:
    case set_block_arr_bienc_v3s:
    case set_block_arr_bienc_inv_v3s:
    case set_block_gap_bienc:
    case set_block_gap_bienc_v2:
    case set_block_gap_bienc_v3:
    case set_block_gap_bienc_v3s:
    case set_block_bitgap_bienc:
        return true;
    default: return false;
    }
}

// -------------------------------------
// aux flags for header v2-v3 masks

///  bit 0 is reserved (used for head start bit)
const unsigned short h2f_min_v_8bit = (1 << 1); /// min_v is 1 char, 8-bit (0 - 16-bit)
const unsigned short h2f_max_v_8bit = (1 << 2); /// max_v is 1 char, 8-bit (0 - 16-bit)

// bits 0:2 - reserved for part of the tail value
const unsigned short h3f_min0_skip = (1 << 3); /// min0 is not applied
const unsigned short h3f_min0_8bit = (1 << 4); /// min0 is 1 char, 8-bit (0 - 16-bit)
const unsigned short h3f_min1_8bit = (1 << 5); /// min1 is 1 char, 8-bit (0 - 16-bit)
const unsigned short h3f_min1_skip = (1 << 6); /// min0 is not applied
const unsigned short h3f_exceptions = (1 << 7); ///< there are exceptopn lists

const unsigned tmp_buff_alloc_factor = 8; ///< multiplier for alloc_bit_block()


/** \brief Retained storage for whole-vector large-superblock selection.
    \ingroup bvserial
    \internal
    \tparam BV Application bvector type supplying the allocator.
    Buffers retain peak input size, never cumulative history. Codec arrays are
    bounded by superblock geometry; index and blobs scale with the largest vector.
*/
template<class BV>
struct large_sblock_workspace
{
    typedef typename BV::allocator_type allocator_type; ///< Application allocator.
    bm::byte_buffer<allocator_type> baseline; ///< Ordinary serialized vector.
    bm::byte_buffer<allocator_type> selected; ///< Selected serialized vector.
    bm::deserialization_index<BV> index; ///< Reusable baseline record index.
    typename bm::deserializer<BV, bm::decoder>::block_starts_vect_type starts; ///< Record start blocks.
    bm::deserializer<BV, bm::decoder> reader; ///< Retained index decoder.
    BV scratch; ///< Decoder target.
    bm::heap_vector<size_t, allocator_type, true> offsets; ///< Baseline record offsets.
    bm::heap_vector<unsigned, allocator_type, true> values; ///< Original positions.
    bm::heap_vector<unsigned, allocator_type, true> transformed; ///< Corrected positions.
    bm::heap_vector<unsigned char, allocator_type, true> trial; ///< Trial record bytes.
    bm::heap_vector<unsigned, allocator_type, true> full_blocks; ///< FULL indexes for opcode-109 trial.
    bm::heap_vector<unsigned char, allocator_type, true> wave_trial; ///< FULL-aware opcode-109 record.
    bm::heap_vector<unsigned char, allocator_type, true> selective_trial; ///< Encoded polarity map and exceptions.

    /** Encode the sorted positions in values, reusing correction scratch.
        @param enc Destination following the opcode and optional polarity map.
        @param sb Absolute superblock index.
        @param literal Use the literal count layout for holes or mixed polarities.
        @param selective Store excess span for a mixed-polarity record.
    */
    void encode_positions(bm::encoder& enc, unsigned sb, bool literal, bool selective);

    /** Collect @p n relative positions in group @p sb of @p bv into values.
        Use @p inverse for the whole group or @p polarity for per-block inversion.
        A null polarity map selects uniform polarity.
    */
    void collect_positions(const BV& bv, unsigned sb, unsigned n, bool inverse,
                           const bm::sblock_polarity_map* polarity);

    /** Try opcode 111 (bm::set_sblock_bienc_selective) for one source group.
        @param bv Borrowed input vector, unchanged.
        @param sb Absolute superblock index.
        @return Complete bytes in selective_trial, or zero for an ineligible group.
        Reuses values and transformed before the other high-count trials.
    */
    size_t encode_selective(const BV& bv, unsigned sb);
};

template<class BV>
void large_sblock_workspace<BV>::encode_positions(bm::encoder& enc, unsigned sb,
                                                  bool literal, bool selective)
{
    const unsigned n = unsigned(values.size());
    unsigned gap = ~0u;
    for (unsigned k = 1; k < n && gap > 1; ++k)
    {
        gap = bm::min_value(gap, values[k] - values[k - 1]);
    } // for k
    const unsigned correction = n < 2 ? 0 : bm::min_value(gap - 1, 65535u);
    bm::bit_out<bm::encoder> bits(enc);
    bm::sblock_large_encoder<decltype(bits)>::encode(
        bits, values.data(), n, sb, correction, transformed, literal, selective);
}

template<class BV>
void large_sblock_workspace<BV>::collect_positions(
    const BV& bv, unsigned sb, unsigned n, bool inverse,
    const bm::sblock_polarity_map* polarity)
{
    const auto& blocks = bv.get_blocks_manager();
    const bool final_sb = sb == bm::set_top_array_size - 1;
    // One spare entry for a complemented id_max sentinel and one for the
    // strict GAP conversion bound. Never enumerate the dense original.
    values.resize(n + 2);
    unsigned used = 0;
    for (unsigned j = 0; j < bm::set_sub_array_size; ++j)
    {
        const auto* block = blocks.get_block_ptr(sb, j);
        const bool inv = polarity ? polarity->test(j) : inverse;
        if (!IS_VALID_ADDR(block))
        {
            if (bool(block) != inv)
            {
                const unsigned width = bm::gap_max_bits -
                    unsigned(final_sb && j == bm::set_sub_array_size - 1);
                BM_ASSERT(used + width <= n);
                for (unsigned k = 0; k < width; ++k)
                {
                    values[used++] = (j << bm::set_block_shift) + k;
                } // for k
            }
            continue;
        }
        unsigned* dst = values.data() + used;
        unsigned len = BM_IS_GAP(block) ?
            bm::gap_convert_to_arr(dst, BMGAP_PTR(block), unsigned(values.size()) - used, inv) :
            bm::bit_block_convert_to_arr(dst, block, inv);
        if (inv && final_sb && j == bm::set_sub_array_size - 1)
        {
            bm::serialization_require(len && dst[len - 1] == bm::set_block_mask);
            --len;
        }
        for (unsigned k = 0; k < len; ++k)
        {
            dst[k] += j << bm::set_block_shift;
        } // for k
        used += len;
    } // for j
    bm::serialization_require(used == n);
    values.resize(n);
}

template<class BV>
size_t large_sblock_workspace<BV>::encode_selective(const BV& bv, unsigned sb)
{
    const auto& blocks = bv.get_blocks_manager();
    bm::sblock_polarity_map polarity;
    unsigned n = 0;
    const bool final_sb = sb == bm::id_max / bm::set_sub_total_bits;
    for (unsigned j = 0; j < bm::set_sub_array_size; ++j)
    {
        const auto* block = blocks.get_block_ptr(sb, j);
        if (!block)
        {
            continue;
        }
        const unsigned width = bm::gap_max_bits -
            unsigned(final_sb && j == bm::set_sub_array_size - 1);
        const unsigned bc = IS_FULL_BLOCK(block) ? width : blocks.block_bitcount(block);
        BM_ASSERT(bc <= width);
        if (bc > width / 2)
        {
            polarity.set(j);
        }
        n += bm::min_value(bc, width - bc);
        if (n > bm::sblock_large_format::maximum)
        {
            return 0;
        }
    } // for j
    if (!polarity.count())
    {
        return 0;
    }

    collect_positions(bv, sb, n, false, &polarity);
    selective_trial.resize(size_t(n) * sizeof(unsigned) + 1024);
    bm::encoder enc(selective_trial.data(), selective_trial.size());
    enc.put_8(bm::set_sblock_bienc_selective);
    polarity.encode(enc);
    encode_positions(enc, sb, true, true);
    return enc.size();
}

template<class BV>
inline
bm::large_sblock_workspace<BV>& serializer<BV>::large_sblock_scratch()
{
    if (!large_sblock_workspace_)
    {
        large_sblock_storage_.resize(sizeof(bm::large_sblock_workspace<BV>), false);
        large_sblock_workspace_ = new(large_sblock_storage_.data()) bm::large_sblock_workspace<BV>();
    }
    return *large_sblock_workspace_;
}

template<class BV>
serializer<BV>::serializer(const allocator_type&   alloc,
                           bm::word_t*             temp_block)
: alloc_(alloc),
  compression_stat_(0),
  header_flag_(0),
  ref_vect_(0),
  sim_model_(0),
  ref_idx_(0),
  xor_tmp_block_(0)
{
    block_positions_.resize(bm::gap_max_bits);
    if (temp_block == 0)
    {
        temp_block_ = alloc_.alloc_bit_block();
        own_temp_block_ = true;
    }
    else
    {
        temp_block_ = temp_block;
        own_temp_block_ = false;
    }
    compression_stat_ = (size_type*) alloc_.alloc_bit_block();
    optimize_ = free_ = false;
    xor_tmp1_ = xor_tmp2_ = 0;

    alloc_temp_buffers();
}

template<class BV>
serializer<BV>::serializer(bm::word_t*    temp_block)
: alloc_(allocator_type()),
  compression_stat_(0),
  header_flag_(0),
  ref_vect_(0),
  sim_model_(0),
  ref_idx_(0),
  xor_tmp_block_(0)
{
    block_positions_.resize(bm::gap_max_bits);
    if (temp_block == 0)
    {
        temp_block_ = alloc_.alloc_bit_block();
        own_temp_block_ = true;
    }
    else
    {
        temp_block_ = temp_block;
        own_temp_block_ = false;
    }
    compression_stat_ = (size_type*) alloc_.alloc_bit_block();
    optimize_ = free_ = false;
    xor_tmp1_ = xor_tmp2_ = 0;

    alloc_temp_buffers();
}

template<class BV>
void serializer<BV>::alloc_temp_buffers()
{
    // A worker can inherit accumulation mode before its first serialization.
    reset_compression_stats();
    gap_recalc_tmp_block0_ = alloc_.alloc_bit_block(tmp_buff_alloc_factor);
    gap_recalc_tmp_block1_ = alloc_.alloc_bit_block(tmp_buff_alloc_factor);
    // TODO: merge two extra allocs with gap_recalc_tmp_block_
    gap_ex0_tmp_block_ = alloc_.alloc_bit_block(tmp_buff_alloc_factor);
    gap_ex1_tmp_block_ = alloc_.alloc_bit_block(tmp_buff_alloc_factor);
    tb_wflags_ = alloc_.alloc_bit_block(1);
    idx_arr_ = alloc_.alloc_bit_block(1);
    try_buf_ = alloc_.alloc_bit_block(tmp_buff_alloc_factor);
}

template<class BV>
serializer<BV>::~serializer()
{
    if (large_sblock_workspace_)
        large_sblock_workspace_->~large_sblock_workspace<BV>();
    if (own_temp_block_)
        alloc_.free_bit_block(temp_block_);
    if (compression_stat_)
        alloc_.free_bit_block((bm::word_t*)compression_stat_);
    if (xor_tmp_block_)
        alloc_.free_bit_block(xor_tmp_block_, 3);
    if (gap_recalc_tmp_block0_)
        alloc_.free_bit_block(gap_recalc_tmp_block0_, tmp_buff_alloc_factor);
    if (gap_recalc_tmp_block1_)
        alloc_.free_bit_block(gap_recalc_tmp_block1_, tmp_buff_alloc_factor);
    // TODO: remove extra blocks, merge with gap_recalc_tmp_block_
    if (gap_ex0_tmp_block_)
        alloc_.free_bit_block(gap_ex0_tmp_block_, tmp_buff_alloc_factor);
    if (gap_ex1_tmp_block_)
        alloc_.free_bit_block(gap_ex1_tmp_block_, tmp_buff_alloc_factor);
    if (tb_wflags_)
        alloc_.free_bit_block(tb_wflags_, 1);
    if (idx_arr_)
        alloc_.free_bit_block(idx_arr_, 1);
    if (try_buf_)
        alloc_.free_bit_block(try_buf_, tmp_buff_alloc_factor);

    if (gather_workspace_)
    {
        alloc_.free_bit_block(gather_workspace_, 2);
    }
}


template<class BV>
void serializer<BV>::reset_compression_stats() BMNOEXCEPT
{
    xor_trial_stats_ = xor_trial_statistics();
    for (unsigned i = 0; i < 256; ++i)
        compression_stat_[i] = 0;
}

inline
void serializer_compression_settings::enable_block_selection() BMNOEXCEPT
{
    BM_ASSERT(!bwt_enabled_ && !periodic_enabled_);
    periodic_options_ = bm::periodic_options();
    periodic_options_.min_step = periodic_options_.max_step = 1;
    step2_options_ = periodic_options_;
    step2_options_.min_step = step2_options_.max_step = 2;
    bwt_options_ = bm::bwt_options();
    bwt_options_.diagnostics = true;
    selection_enabled_ = periodic_enabled_ = bwt_enabled_ = true;
    selection_compose_enabled_ = selection_step2_enabled_ = true;
    selection_bwt_min_gain_ = 16;
}

inline
void serializer_compression_settings::init(unsigned clevel) BMNOEXCEPT
{
    BM_ASSERT(clevel <= bm::set_compression_max);
    *this = bm::serializer_compression_settings();
    compression_level_ = clevel;
    arithmetic_enabled_ = clevel >= 7;
    arithmetic_coding_mode_ = (clevel == 7 || clevel == 8) ?
        bm::arithmetic_coding_mode::nibble : bm::arithmetic_coding_mode::all;
    xor_candidate_trials_ = xor_ref8_h64_ = joint_wire_ = clevel >= 7;
    single_delta_trials_ = clevel >= 7 ? 2u : 0u;
    xor_gather_ = clevel >= 8;
    gather_deltas_ = clevel >= 8;
    sparse_cutoff_ = clevel == 5 ? bm::sparse_max_l5 : bm::sparse_max_l6;
    block_endpoint_selection_ = sblock_correction_selection_ = clevel >= 7;
    gap_xor_enabled_ = sblock_adaptive_enabled_ = clevel >= 8;
    sblock_wave_enabled_ = clevel >= 8;
    // Levels 8/9 route by source metadata; level 10 scores both complete
    // padded records before choosing the wave format.
    wave_experiment_ = clevel == 10 ? 1u : clevel >= 8 ? 4u : 0u;
    sblock_large_enabled_ = clevel >= 8;
    sblock_selective_enabled_ = clevel >= 8;
    if (clevel >= 9)
    {
        enable_block_selection();
        periodic_step1_start_reduction_ = periodic_step1_first_start_ = true;
        periodic_step1_interleaved_ = 4;
        bwt_shared_enabled_ = true;
        selection_bwt_min_gain_ = clevel == 9 ? 16 : 1;
    }
}

template<class BV>
void serializer<BV>::set_block_selection_step2_options()
{
    auto& codec = settings_.compression;
    bm::serialization_require(!codec.bwt_enabled_ && !codec.periodic_enabled_);
    codec.enable_block_selection();
    sync_selection_settings();
}

template<class BV>
void serializer<BV>::sync_selection_settings() BMNOEXCEPT
{
    selection_stats_.bwt_min_gain = settings_.compression.selection_bwt_min_gain_;
    selection_stats_.composed = settings_.compression.selection_compose_enabled_;
    selection_stats_.step2 = settings_.compression.selection_step2_enabled_;
}

template<class BV>
void serializer<BV>::copy_options_from(const serializer& src) BMNOEXCEPT
{
    settings_ = src.settings_;
    sync_selection_settings();
    unset_chunk();
    ref_idx_ = 0;
}

template<class BV>
void serializer<BV>::copy_settings_from(const serializer& src)
{
    if (this == &src)
    {
        return;
    }
    set_ref_vectors(src.ref_vect_);
    set_sim_model(src.sim_model_);
    copy_options_from(src);
}

template<class BV>
void serializer<BV>::set_compression_level(unsigned clevel) BMNOEXCEPT
{
    if (clevel > bm::set_compression_max)
    {
        return;
    }
    settings_.compression.init(clevel);
    selection_stats_ = block_selection_statistics_type();
    sync_selection_settings();
}

template<class DEC, class BLOCK_IDX, class Alloc>
void deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_transform_block(
    decoder_type& decoder, unsigned type, bm::word_t* blk)
{
    switch (type)
    {
    case bm::set_block_arithmetic:
        read_arithmetic_block(decoder, blk);
        break;
    case bm::set_block_bit_0runs_arithmetic:
        bm::arithmetic_0runs_decoder::decode(decoder, blk, arithmetic_word_positions_);
        break;
    case bm::set_block_gap_arithmetic:
        bm::gap_arithmetic_decoder::decode(decoder, blk, gap_arithmetic_workspace_, tb_wflags_);
        break;
    case bm::set_block_bwt_unpacked:
        read_bwt_unpacked_block(decoder, blk);
        break;
    case bm::set_block_bwt:
        read_bwt_block(decoder, blk);
        break;
    default:
        bm::serialization_require(false);
        break;
    } // switch type
}

template<class BV>
void serializer<BV>::set_sparse_cutoff(unsigned cutoff) BMNOEXCEPT
{
    BM_ASSERT(cutoff <= sparse_max_l6);
    if (cutoff <= sparse_max_l6)
        settings_.compression.sparse_cutoff_ = cutoff;
    else
        settings_.compression.sparse_cutoff_ = sparse_max_l6;
}

template<class BV>
void serializer<BV>::gap_length_serialization(bool value) BMNOEXCEPT
{
    settings_.gap_serial_ = value;
}

template<class BV>
void serializer<BV>::byte_order_serialization(bool value) BMNOEXCEPT
{
    settings_.byte_order_serial_ = value;
}

template<class BV>
void serializer<BV>::set_bookmarks(bool enable, unsigned bm_interval) BMNOEXCEPT
{
    settings_.sb_bookmarks_ = enable;
    if (enable)
    {
        if (bm_interval > 512)
            bm_interval = 512;
        else
            if (bm_interval < 4)
                bm_interval = 4;
    }
    settings_.sb_range_ = bm_interval;
}

template<class BV>
void serializer<BV>::set_ref_vectors(const bv_ref_vector_type* ref_vect)
{
    ref_vect_ = ref_vect;
    sim_model_ = 0;
    xor_scan_.set_ref_vector(ref_vect);
    if (!xor_tmp_block_ && ref_vect)
    {
        xor_tmp_block_ = alloc_.alloc_bit_block(3);
        xor_tmp1_ = &xor_tmp_block_[bm::set_block_size];
        xor_tmp2_ = &xor_tmp_block_[bm::set_block_size*2];
    }
}

template<class BV>
bool serializer<BV>::compute_sim_model(xor_sim_model_type&       sim_model,
                                       const bv_ref_vector_type& ref_vect,
                                       const bm::xor_sim_params& params)
{
    bm::xor_sim_params effective_params = params;
    configure_xor_search(sim_model, effective_params);
    return xor_scan_.compute_sim_model(sim_model, ref_vect, effective_params);
}

template<class BV>
void serializer<BV>::configure_xor_search(xor_sim_model_type& sim_model,
                                          bm::xor_sim_params& effective_params) const
{
    sim_model.four_candidates = settings_.compression.xor_candidate_trials_;
    if (!effective_params.admission_max_metric)
    {
        // Level 7 admits medium-density residuals for the real codec trial.
        // The gain estimate and final complete-record comparison still apply.
        effective_params.admission_max_metric = get_compression_level() >= 7 ?
            unsigned(float(bm::gap_max_bits) / 2.2f) : bm::gap_max_bits / 3;
    }
}

template<class BV>
void serializer<BV>::set_sim_model(const xor_sim_model_type* sim_model) BMNOEXCEPT
{
    sim_model_ = sim_model;
}

template<class BV>
void serializer<BV>::set_curr_ref_idx(size_type ref_idx) BMNOEXCEPT
{
    ref_idx_ = ref_idx;
}

template<class BV>
void serializer<BV>::set_chunk(const chunk_type& chunk)
{
    using kind = chunk_type::chunk_type;
    bm::serialization_require(chunk.sb_from < bm::set_top_array_size &&
        chunk.sb_count && chunk.sb_count <= bm::set_top_array_size - chunk.sb_from);
    if (chunk.type == kind::superblock)
    {
        bm::serialization_require(chunk.sb_count == 1 &&
            chunk.max_serialize_mem >= bm::set_block_alloc_size &&
            chunk.max_serialize_mem <= (bm::set_sub_array_size + 1) * bm::set_block_alloc_size);
    }
    else
    {
        bm::serialization_require((chunk.type == kind::zero_run || chunk.type == kind::full_run) &&
                                  chunk.max_serialize_mem == chunk_type::run_capacity);
    }
    chunk_ = chunk;
}

template<class BV>
void serializer<BV>::encode_header(const BV& bv, bm::encoder& enc) BMNOEXCEPT
{
    const blocks_manager_type& bman = bv.get_blocks_manager();

    header_flag_ = 0;
    if (bv.size() == bm::id_max) // no dynamic resize
        header_flag_ |= BM_HM_DEFAULT;
    else 
        header_flag_ |= BM_HM_RESIZE;

    if (!settings_.byte_order_serial_)
        header_flag_ |= BM_HM_NO_BO;

    if (!settings_.gap_serial_)
        header_flag_ |= BM_HM_NO_GAPL;

    #ifdef BM64ADDR
        header_flag_ |= BM_HM_64_BIT;
    #endif

    if (ref_vect_)
    {
        // TODO: check if XOR search found anything at all
        header_flag_ |= BM_HM_HXOR; // XOR compression turned ON
    }

    if (chunk_.sb_count)
    {
        // Later fragments can choose grouped records after this header is sent.
        header_flag_ |= bm::BM_HM_SPARSE;
    }
    enc.put_8(header_flag_);

    if (settings_.byte_order_serial_)
    {
        ByteOrder bo = globals<true>::byte_order();
        enc.put_8((unsigned char)bo);
    }
    // keep GAP levels information
    if (settings_.gap_serial_)
    {
        enc.put_16(bman.glen(), bm::gap_levels);
    }

    // save size (only if bvector has been down-sized)
    if (header_flag_ & BM_HM_RESIZE)
    {
    #ifdef BM64ADDR
        enc.put_64(bv.size());
    #else
        enc.put_32(bv.size());
    #endif
    }
}



/**
    @brief compute bienc_v3 serialization flags
    @internal
 */
inline
unsigned char compute_min_flags(bm::gap_word_t min0, bm::gap_word_t min1,
                                unsigned char head_v3) BMNOEXCEPT
{
    if (min0)
    {
        if (min0 < 256)
            head_v3 |= bm::h3f_min0_8bit; // (1 << 1);
    }
    else
    {
        head_v3 |= bm::h3f_min0_skip;
    }
    if (min1)
    {
        if (min1 < 256)
            head_v3 |= bm::h3f_min1_8bit; // (1 << 2);
    }
    else
    {
        head_v3 |= bm::h3f_min1_skip;
    }
    return head_v3;
}

/// save drange compression info
/// @internal
template<class BOUT>
void encode_mins(BOUT& bout, unsigned head_v3,
                  bm::gap_word_t min0, bm::gap_word_t min1) BMNOEXCEPT
{
    (void)head_v3; // to silence unsed variable warning
    if (min0)
        (min0 < 256) ?
              bout.gamma8(min0)
            : bout.delta16(min0);
    else
        { BM_ASSERT(head_v3 & h3f_min0_skip); }

    if (min1)
        (min1 < 256) ?
            bout.gamma8(min1)
            : bout.delta16(min1);
    else
        { BM_ASSERT(head_v3 & h3f_min1_skip); }
}




/// save range compression info [min_v..max_v]
/// @internal

template<class BOUT>
void encode_min_max(BOUT& bout,
                    bm::gap_word_t min_v, bm::gap_word_t tail_delta) BMNOEXCEPT
{
    (min_v < 256) ?
          bout.put_bits(min_v, 8)
        : bout.put_16_no(min_v);
    (tail_delta < 256) ?
        bout.put_bits(tail_delta, 8)
        :bout.put_16_no(tail_delta);
}

/// recalculate tail_delta for VBR compression: if tail_delta < 2048 then part of it (3 bits) is stored
/// in the head_v3 to save space, rest 8-bits become encoded as byte
///
/// @internal
inline
bm::gap_word_t recalc_tail_delta(bm::gap_word_t   tail_delta,
                                 bm::gap_word_t&  head,
                                 unsigned char&   head_v3) BMNOEXCEPT
{
    if ( tail_delta <= ((0xFF << 3) + 0b111) ) // 2047
    {
        BM_ASSERT((head_v3 & 0b111) == 0); // first 3 bits are not used
        head |= bm::h2f_max_v_8bit;
        head_v3 |= (tail_delta & 0b111); // first 3 bits => mix-in to head_v3
        tail_delta >>= 3;
        BM_ASSERT(tail_delta < 256);
    }
    return tail_delta;
}

/// @internal
const unsigned gap_len_cut_off_v3 = 4; // 4


template<class BV>
bool serializer<BV>::interpolated_encode_gap_block_v3(
   const bm::gap_word_t* gap_block, bm::encoder& enc, unsigned len)
{
    const unsigned drange_gain_cutoff = 200;
    if (!settings_.bic_drange_)
        return false;
    encoder::position_type enc_pos0 = enc.get_pos();

    const unsigned h_limit = 3;
    const unsigned ex_limit = (len / 4);
    unsigned hist0[h_limit] = {0,}; // histogram for small (unset, 0s) values
    unsigned hist1[h_limit] = {0,}; // histogram for small (set, 1s) values

    bm::gap_calc_hist(gap_block, len, hist0, hist1, h_limit); // TODO: use reduced length

    unsigned ex_sum;

    //unsigned ex_limit_eff =
        bm::calc_hist_limit(hist0, hist1, 2/*h_limit*/, ex_limit, &ex_sum);

    if (ex_sum) // there are GAP exeptions
    {
        gap_word_t* gap_recalc_block = (gap_word_t*) gap_recalc_tmp_block0_;
        gap_word_t* ex0_arr = (gap_word_t*) gap_ex0_tmp_block_;
        gap_word_t* ex1_arr = (gap_word_t*) gap_ex1_tmp_block_;

        unsigned ex0_cnt, ex1_cnt;
        bool ex0_first =
            bm::gap_split(gap_block, len, 2/*h_limit*/, &hist0[0], &hist1[0],
                        gap_recalc_block, ex0_arr, ex1_arr, ex0_cnt, ex1_cnt);
        {
            if (ex0_cnt + ex1_cnt < 5)
                goto encode_GAP;
            unsigned gl1 = bm::gap_length(gap_block);
            unsigned gl2 = bm::gap_length(gap_recalc_block);
            if (gl1 < (gl2 + ex0_cnt + ex1_cnt))
                goto encode_GAP;
        }

        bm::gap_word_t min0, min1;
        bm::gap_calc_mins(gap_recalc_block, min0, min1);
        {
            if (min0) --min0; // not to collapse minimal gaps completely
            if (min1) --min1;
            len = bm::gap_length(gap_recalc_block)-1;
            //unsigned delta_acc = 0;
            if (len < bm::gap_len_cut_off_v3)
            {}
            else // do not DR small blocks
            {
                //delta_acc =
                    bm::gap_recalc_mins(gap_recalc_block, gap_recalc_block,
                                        min0, min1);
            }

            if (1/*(delta_acc > drange_gain_cutoff) && (len > 5)*/) // drange gain cut-off
            {
                BM_ASSERT(gap_recalc_block[len] == 65535);
                unsigned char head_v3 = 0;

                bm::gap_word_t head = gap_recalc_block[0];
                head &= bm::gap_word_t(~(3 << 1)); // clear the level flags
                bm::gap_word_t min_v{0}, max_v{0}, tail_delta{0};

                if (len > 1)
                {
                    min_v = gap_recalc_block[1];
                    max_v = gap_recalc_block[len-1]-1;
                    tail_delta = bm::gap_word_t(65535 - max_v);
                }

                if (len < bm::gap_len_cut_off_v3)
                {}
                else
                {
                    if (min_v < 256)
                        head |= bm::h2f_min_v_8bit; // (1 << 1);
                    tail_delta =
                        bm::recalc_tail_delta(tail_delta, head, head_v3);
                }
                head_v3 |= bm::h3f_exceptions; // exceptions lists

                enc.put_8(bm::set_block_gap_bienc_v3);

                bit_out_type bout(enc);

                if (len < bm::gap_len_cut_off_v3)
                {
                    bout.put_bits(head_v3, 8);
                    bout.delta16s(head);

                    if (len > 1)
                    {
                        bout.delta16s(gap_recalc_block[1]);
                        for (unsigned k = 2; k < len; ++k)
                        {
                            BM_ASSERT(gap_recalc_block[k] < 65535);
                            bm::gap_word_t delta =
                                gap_recalc_block[k] - gap_recalc_block[k-1];
                            bout.delta16s(delta);
                        } // for k
                    }
                }
                else
                {
                    head_v3 = bm::compute_min_flags(min0, min1, head_v3);
                    head_v3 |= bm::h3f_exceptions; // exceptions lists

                    bout.put_bits(head_v3, 8);
                    bout.delta16s(head);

                    bm::encode_min_max(bout, min_v, tail_delta);
                    bm::encode_mins(bout, head_v3, min0, min1);
                    bout.bic_encode_u16(
                            &gap_recalc_block[2], len-3, min_v+1, max_v);
                }
                if (ex0_first)
                {
                    if (ex0_cnt)
                    {
                        bool end_fl = (ex1_cnt == 0);
                        bout.encode_array(&ex0_arr[0], &gap_recalc_block[0],
                                          tb_wflags_, (bm::gap_word_t*)idx_arr_,
                                          ex0_cnt, false, end_fl);
                        if (ex1_cnt)
                            bout.encode_array(&ex1_arr[0], &gap_recalc_block[0],
                                              tb_wflags_, (bm::gap_word_t*)idx_arr_,
                                              ex1_cnt, true, true);
                    }
                }
                else // ex1 first
                {
                    bool end_fl = (ex0_cnt == 0);
                    bout.encode_array(&ex1_arr[0], &gap_recalc_block[0],
                                      tb_wflags_, (bm::gap_word_t*)idx_arr_,
                                      ex1_cnt, true, end_fl);
                    if (ex0_cnt)
                        bout.encode_array(&ex0_arr[0], &gap_recalc_block[0],
                                          tb_wflags_, (bm::gap_word_t*)idx_arr_,
                                          ex0_cnt, false, true);
                }
                bout.flush();
#ifdef BM_DBG_SERIAL
                auto cnt = bm::gap_bit_count(gap_block);
                enc.put_8((unsigned char)0xFF);
                enc.put_16(bm::gap_word_t(cnt));
#endif
                compression_stat_[bm::set_block_gap_bienc_v3]++;
                return true;
            } // if (delta_acc > drange_gain_cutoff)
            else
                return false;
        }

    }
encode_GAP:
    bm::gap_word_t min0, min1;
    bm::gap_calc_mins(gap_block, min0, min1);

    if ( (min0 > 1 || min1 > 1))
    {
        bm::gap_word_t* gap_recalc_block = (bm::gap_word_t*) gap_recalc_tmp_block0_;
        if (min0) --min0; // not to collapse minimal gaps completely
        if (min1) --min1;
        auto delta_acc =
            bm::gap_recalc_mins(gap_recalc_block, gap_block, min0, min1);
        if (delta_acc > drange_gain_cutoff) // drange gain cut-off
        {
            BM_ASSERT(gap_recalc_block[len] == 65535);
            bm::gap_word_t head = gap_recalc_block[0];
            head &= bm::gap_word_t(~(3 << 1)); // clear the level flags
            bm::gap_word_t min_v = gap_recalc_block[1];
            bm::gap_word_t max_v = gap_recalc_block[len-1]-1;
            bm::gap_word_t tail_delta = bm::gap_word_t(65535 - max_v);

            unsigned char head_v3 = bm::compute_min_flags(min0, min1, 0);

            if (min_v < 256)
                head |= bm::h2f_min_v_8bit; // (1 << 1);
            tail_delta = bm::recalc_tail_delta(tail_delta, head, head_v3);

            enc.put_8(bm::set_block_gap_bienc_v3);

            bit_out_type bout(enc);

            bout.put_bits(head_v3, 8);
            bout.delta16s(head);

            bm::encode_min_max(bout, min_v, tail_delta);
            bm::encode_mins(bout, head_v3, min0, min1);
            bout.bic_encode_u16(&gap_recalc_block[2], len-3, min_v+1, max_v);
            bout.flush();

            // re-evaluate coding efficiency
            //
            encoder::position_type enc_pos1 = enc.get_pos();
            unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0);

            if (enc_size > (len-1)*sizeof(gap_word_t))
            {
                enc.set_pos(enc_pos0); // rollback the encoding stream
                gamma_gap_block(gap_block, enc);
            }
            else
            {
#ifdef BM_DBG_SERIAL
                auto cnt = bm::gap_bit_count(gap_block);
                enc.put_8((unsigned char)0xFF);
                enc.put_16(bm::gap_word_t(cnt));
#endif
                compression_stat_[bm::set_block_gap_bienc_v3]++;
            }
            return true;
        }
    } // dynamic range BIC

    return false;
}

template<class BV>
void serializer<BV>::interpolated_encode_gap_block_v3s(
            const bm::gap_word_t* gap_block, bm::encoder& enc, unsigned len)
{
    unsigned h_len = bm::gap_length(gap_block)-1;
    if (len == h_len) // length can be encoded using header
    {
        // v2 encoding
        encoder::position_type enc_pos0 = enc.get_pos();

        bm::gap_word_t head = gap_block[0];
        head &= bm::gap_word_t(~(3 << 1)); // clear the level flags
        bm::gap_word_t min_v = gap_block[1];
        bm::gap_word_t max_v = gap_block[len-1];
        bm::gap_word_t tail_delta = bm::gap_word_t(65535 - max_v);

        if (min_v < 256)
            head |= bm::h2f_min_v_8bit; // (1 << 1);
        if (tail_delta < 256)
            head |= bm::h2f_max_v_8bit; // (1 << 2);

        enc.put_8(bm::set_block_gap_bienc_v3s);
        bit_out_type bout(enc);

        bout.delta16s(head);

        if (min_v < 256)
            bout.gamma8(min_v);
        else
            bout.put_16_no(min_v);

        if (tail_delta < 256)
            bout.gamma8(tail_delta);
        else
            bout.put_16_no(tail_delta);

        bout.flush_if_full();
        bout.bic_encode_u16(&gap_block[2], len-3, min_v, max_v);
        bout.flush();

        // re-evaluate coding efficiency
        //
        encoder::position_type enc_pos1 = enc.get_pos();
        unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0);
        unsigned plain_size = (len-1)*sizeof(gap_word_t);
        if (enc_size > plain_size)
        {
            enc.set_pos(enc_pos0);
        }
        else
        {
            compression_stat_[bm::set_block_gap_bienc]++;
            return;
        }
    }
    else
    {
        BM_ASSERT(0);
    }

    gamma_gap_block(gap_block, enc);
}


template<class BV>
void serializer<BV>::interpolated_encode_gap_block(
            const bm::gap_word_t* gap_block, bm::encoder& enc, unsigned len)
{
    if (!len)
        len = bm::gap_length(gap_block)-1;
    BM_ASSERT(len);
    BM_ASSERT(gap_block[len] == 65535);


    if (len >= 4) // fit for BIC encoding
    {
        bm::encoder enc_try((unsigned char*)try_buf_, 65536);
        size_t s_size;
        {
            encoder::position_type enc_try_pos0 = enc_try.get_pos();

            interpolated_encode_gap_block_v3s(gap_block, enc_try, len);

            encoder::position_type enc_try_pos1 = enc_try.get_pos();
            s_size = size_t(enc_try_pos1 - enc_try_pos0);
            BM_ASSERT(s_size);
        }

        encoder::position_type enc_pos0 = enc.get_pos();

        bool v3_ok = interpolated_encode_gap_block_v3(gap_block, enc, len);
        if (v3_ok)
        {
            encoder::position_type enc_pos1 = enc.get_pos();
            size_t dr_size = size_t(enc_pos1 - enc_pos0);
            if (s_size && (s_size < dr_size)) // re-evaluluate DR-BIC efficiency
            {
                enc.set_pos(enc_pos0); // rollback the bit stream
                enc.move_from(enc_try);
            }
            else
            {
            }
            return;
        }
        else // DR BIC did not produce results
        {
            BM_ASSERT(s_size);
            enc.move_from(enc_try);
            return;
        }
    }
    else
    {
        gamma_gap_block(gap_block, enc);
    }

    compression_stat_[bm::set_block_gap]++;
}


template<class BV>
void serializer<BV>::gamma_gap_block(const bm::gap_word_t* gap_block,
                                     bm::encoder& enc) BMNOEXCEPT
{
    unsigned len = (*gap_block >> 3);
    BM_ASSERT(gap_block[len]==65535);

    unsigned gamma_size_bits, size_16_bits = bm::gamma_size(len-1) + 2 + (len-1) * 16;
    bool use_gamma =  false;
    if (get_compression_level() > 3)
    {
        bm::gap_survey(gap_block, gamma_size_bits);
        use_gamma = (gamma_size_bits < size_16_bits);
    }

    enc.put_8(bm::set_block_gap_egamma_v3);

    encoder::position_type enc_pos0 = enc.get_pos(); // bookmark

    if (use_gamma)
    {
        BM_ASSERT(len > 1);
        bit_out_type bout(enc);

        bout.gamma(len-1);
        bout.put_bits(*gap_block & 1, 1);
        bout.put_bits(use_gamma, 1);

        const bm::gap_word_t* pcurr = &gap_block[1];
        bout.gamma8(*pcurr); // gamma8 supports 0 (+1 is not needed)
        for (bm::gap_word_t prev = *pcurr++; 1;)
        {
            if (*pcurr == 65535)
                break;
            unsigned delta = unsigned(*pcurr - prev);
            bout.gamma8(delta);
            prev = *pcurr++;
        } // for
        bout.flush();

        encoder::position_type enc_pos1 = enc.get_pos();

        unsigned gamma_size = (unsigned)(enc_pos1 - enc_pos0);
        if (gamma_size > ((len-1) * sizeof(gap_word_t)))
        {
            enc.set_pos(enc_pos0);
            use_gamma = false;
        }
        else
        {
            compression_stat_[bm::set_block_gap_egamma_v3]++;
            return;
        }
    }
    // gamma coding was not compact - use plain 16-bit code
    {
        BM_ASSERT(!use_gamma);

        bit_out_type bout(enc);

        bout.gamma(len-1);
        bout.put_bits(*gap_block & 1, 1);
        bout.put_bits(use_gamma, 1);
        for (unsigned i = 1; i < len; ++i)
        {
            BM_ASSERT(gap_block[i] < 65535);
            bout.put_16_no(gap_block[i]);
        } // for
        bout.flush();

        encoder::position_type enc_pos1 = enc.get_pos();
        unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0); (void) enc_size;
    }
    encoder::position_type enc_pos1 = enc.get_pos();
    unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0); (void) enc_size;
    compression_stat_[bm::set_block_gap]++;
}

template<class BV>
void serializer<BV>::gamma_gap_array(const bm::gap_word_t* gap_array, 
                                     unsigned              arr_len, 
                                     bm::encoder&          enc,
                                     bool                  inverted) BMNOEXCEPT
{
    unsigned char scode = inverted ? bm::set_block_arrgap_egamma_inv
                                   : bm::set_block_arrgap_egamma;
    if (get_compression_level() > 3 && arr_len > 1)
    {        
        encoder::position_type enc_pos0 = enc.get_pos();
        {
            bit_out_type bout(enc);
            enc.put_8(scode);
            bout.gamma(arr_len);
            gap_word_t prev = gap_array[0];
            bout.gamma(prev + 1);

            for (unsigned i = 1; i < arr_len; ++i)
            {
                gap_word_t curr = gap_array[i];
                bout.gamma(curr - prev);
                prev = curr;
            }
        }
        encoder::position_type enc_pos1 = enc.get_pos();
        unsigned gamma_size = (unsigned)(enc_pos1 - enc_pos0);
        unsigned plain_size = (unsigned)(sizeof(gap_word_t)+arr_len*sizeof(gap_word_t));
        if (gamma_size >= plain_size)
            enc.set_pos(enc_pos0); // rollback the bit stream
        else
        {
            compression_stat_[scode]++;
            return;
        }
    }
    // save as a plain array
    scode = inverted ? bm::set_block_arrgap_inv : bm::set_block_arrgap;
    enc.put_prefixed_array_16(scode, gap_array, arr_len, true);
    compression_stat_[scode]++;
}


template<class BV>
void serializer<BV>::interpolated_gap_array_v0(
                                const bm::gap_word_t* gap_block,
                                unsigned              arr_len,
                                bm::encoder&          enc,
                                bool                  inverted) BMNOEXCEPT
{
    BM_ASSERT(arr_len <= 65535);
    unsigned char scode = inverted ? bm::set_block_arrgap_bienc_inv
                                   : bm::set_block_arrgap_bienc;
    if (arr_len > 4)
    {
        encoder::position_type enc_pos0 = enc.get_pos();
        {
            bit_out_type bout(enc);
            
            bm::gap_word_t min_v = gap_block[0];
            bm::gap_word_t max_v = gap_block[arr_len-1];
            BM_ASSERT(max_v > min_v);

            enc.put_8(scode);
            enc.put_16(min_v);
            enc.put_16(max_v);

            bout.gamma(arr_len-4);
            bout.bic_encode_u16(&gap_block[1], arr_len-2, min_v, max_v);
            bout.flush();
        }
        encoder::position_type enc_pos1 = enc.get_pos();
        unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0);
        unsigned raw_size = (unsigned)(sizeof(gap_word_t)+arr_len*sizeof(gap_word_t));
        if (enc_size >= raw_size)
            enc.set_pos(enc_pos0); // rollback the bit stream
        else
        {
            compression_stat_[scode]++;
            return;
        }
    }
    // save as a plain array
    scode = inverted ? bm::set_block_arrgap_inv : bm::set_block_arrgap;
    enc.put_prefixed_array_16(scode, gap_block, arr_len, true);
    compression_stat_[scode]++;
}




template<class BV>
void serializer<BV>::interpolated_gap_array(const bm::gap_word_t* gap_block,
                                            unsigned              arr_len,
                                            bm::encoder&          enc,
                                            bool                  inverted)
                                                                    BMNOEXCEPT
{
    BM_ASSERT(arr_len <= 65535);

    if (arr_len > 4)
    {
        bm::gap_word_t min_v = gap_block[0];
        bm::gap_word_t max_v = gap_block[arr_len-1];
        bm::gap_word_t tail = bm::gap_word_t(max_v - min_v);

        if (min_v >= 256 && tail >= 256)
        {
            interpolated_gap_array_v0(gap_block, arr_len, enc, inverted);
            return;
        }

        // -----------------------------------------
        // v2 serialization scheme
        //
        const unsigned char scode = inverted ? bm::set_block_arrgap_bienc_inv_v2
                                             : bm::set_block_arrgap_bienc_v2;
        BM_ASSERT(arr_len < 16383);
        encoder::position_type enc_pos0 = enc.get_pos();
        {
            BM_ASSERT(max_v > min_v);
            BM_ASSERT((arr_len & (3 << 14)) == 0);

            bit_out_type bout(enc);
            enc.put_8(scode);
            arr_len <<= 2;
            if (min_v < 256)
                arr_len |= 1;
            if (tail < 256)
                arr_len |= (1 << 1);

            enc.put_16(bm::gap_word_t(arr_len));
            if (min_v < 256)
                enc.put_8((unsigned char)min_v);
            else
                enc.put_16(min_v);

            if (tail < 256)
                enc.put_8((unsigned char)tail);
            else
                enc.put_16(tail);

            arr_len >>= 2;

            bout.bic_encode_u16(&gap_block[1], arr_len-2, min_v, max_v);
            bout.flush();
        }
        encoder::position_type enc_pos1 = enc.get_pos();
        unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0);
        unsigned raw_size = (unsigned)(sizeof(gap_word_t)+arr_len*sizeof(gap_word_t));
        if (enc_size >= raw_size)
        {
            enc.set_pos(enc_pos0); // rollback the bit stream
        }
        else
        {
            compression_stat_[scode]++;
            return;
        }
    }
    // save as a plain array
    unsigned char scode =
                inverted ? bm::set_block_arrgap_inv : bm::set_block_arrgap;
    enc.put_prefixed_array_16(scode, gap_block, arr_len, true);
    compression_stat_[scode]++;
}



template<class BV>
void serializer<BV>::add_model(unsigned char mod, unsigned score) BMNOEXCEPT
{
    BM_ASSERT(mod_size_ < 64); // too many models (memory corruption?)
    scores_[mod_size_] = score; models_[mod_size_] = mod;
    ++mod_size_;
}

// -------------------------------------------------------------------------
// Best encoding detection methods
// -------------------------------------------------------------------------

template<class BV>
unsigned char
serializer<BV>::find_bit_best_encoding_l5(
                            const bm::word_t*        block,
                            const bm::bv_sub_survey& sub_stat,
                            block_idx_type           nb) BMNOEXCEPT
{
    const float bie_bits_per_int =
        get_compression_level() < 6 ? 3.75f : settings_.bie_bits_per_int_;
    const unsigned bie_limit = unsigned(float(bm::gap_max_bits) / bie_bits_per_int);
    unsigned bc, ibc, gc;

    unsigned i0, j0;
    bm::get_block_coord(nb, i0, j0);
    BM_ASSERT(sub_stat.top_level_idx == i0);

    add_model(bm::set_block_bit, bm::gap_max_bits); // default model (bit-block)

    bit_stat_.bit_model_0run_size_ =
        bm::bit_count_nonzero_size(block, bm::set_block_size);
    add_model(bm::set_block_bit_0runs, bit_stat_.bit_model_0run_size_ * 8);

    bm::id64_t d0 = bit_stat_.d0 = bm::calc_block_digest0(block);
    if (!d0)
        return bm::set_block_azero;

    unsigned d0_bc = word_bitcount64(d0);
    bit_stat_.bit_model_d0_size_ = unsigned(8 + (32 * d0_bc * sizeof(bm::word_t)));
    if (d0 != ~0ull)
        add_model(bm::set_block_bit_digest0, bit_stat_.bit_model_d0_size_ * 8);

    // if blocks matches (not a XOR product)
    // use precalculated BC from the sub stat cache
    if (sub_stat.top_level_idx == i0 && (block == sub_stat.blocks[j0]))
    {
        gc = sub_stat.gc_arr[j0]; bc = sub_stat.bc_arr[j0];
    }
    else
        bm::bit_block_change_bc(block, &gc, &bc); // compute in place
    bit_stat_.gc = gc; bit_stat_.bc = bc;
    bit_stat_.ibc = ibc = bm::gap_max_bits - bc;

    if (bc == 1)
        return bm::set_block_bit_1bit;
    if (!ibc)
        return bm::set_block_aone;

    // TODO: consider retiring this code, but if removed it asserts in BIE code
    // not supporting corner case of very small arrays (1-sized)
    {
        unsigned arr_size =
            unsigned(sizeof(gap_word_t) + (bc * sizeof(gap_word_t)));
        unsigned arr_size_inv =
            unsigned(sizeof(gap_word_t) + (ibc * sizeof(gap_word_t)));

        add_model(bm::set_block_arrbit, arr_size * 8); // in bits
        add_model(bm::set_block_arrbit_inv, arr_size_inv * 8);
    }

    float gcf=float(gc);
    if (gc > 3 && gc < bm::gap_max_buff_len)
        add_model(bm::set_block_gap_bienc,
                  32 + unsigned((gcf-1) * bie_bits_per_int));
    if (float bcf=float(bc), ibcf=float(ibc); bc < bie_limit)
        add_model(bm::set_block_arr_bienc,
                  16 * 3 + unsigned(bcf * bie_bits_per_int));
    else
        if (ibc < bie_limit)
            add_model(bm::set_block_arr_bienc_inv,
                      16 * 3 + unsigned(ibcf * bie_bits_per_int));

    gc -= gc > 2 ? 2 : 0;
    gcf = float(gc);
    if (gc < bm::gap_max_buff_len) // GAP block
        add_model(bm::set_block_bitgap_bienc,
                  16 * 4 + unsigned(gcf * bie_bits_per_int));
    else
        if (gc < bie_limit)
            add_model(bm::set_block_bitgap_bienc,
                      16 * 4 + unsigned(gcf * bie_bits_per_int));

    // find the best representation based on computed approx.models
    //
    unsigned min_score = bm::gap_max_bits;
    unsigned char model = bm::set_block_bit;
    for (unsigned i = 0; i < mod_size_; ++i)
    {
        if (scores_[i] < min_score)
        {
            min_score = scores_[i]; model = models_[i];
        }
    } // for i

    // -------------------------------------------------------------------
    // Note on 8189 - 8191 is max we can fit into 16-bit gap head word
    // (minus 3 bits for level and start value)
    // we take less for safety, because of possible +-1 error in gap-counting
    //

    if ((get_compression_level() >= 6) && settings_.bic_drange_) // DRange applicable tweaks
    {
        switch (model)
        {
        case bm::set_block_bit_0runs:
            if ((bit_stat_.gc < bm::gap_max_safe_len) &&
                (bit_stat_.gc <= bit_stat_.bc || bit_stat_.gc <= bit_stat_.ibc))
                model = bm::set_block_gap_bienc;
            break;
        case bm::set_block_bitgap_bienc:
            if (bit_stat_.gc > bm::gap_max_safe_len)
            {
                model = (bit_stat_.bc <= bit_stat_.ibc) ?
                        bm::set_block_arr_bienc : bm::set_block_arr_bienc_inv;
            }
            break;
        default:
            break;
        } // switch
    }
    return model;
}


template<class BV>
unsigned char
serializer<BV>::find_bit_best_encoding(
                            const bm::word_t* block,
                            const bm::bv_sub_survey& sub_stat,
                            block_idx_type nb
                            ) BMNOEXCEPT
{
    reset_models();
    
    if (get_compression_level() >= 5)
        return find_bit_best_encoding_l5(block, sub_stat, nb);
    
    // heuristics and hard-coded rules to determine
    // the best representation for bit-block
    //
    add_model(bm::set_block_bit, bm::gap_max_bits); // default model (bit-block)
    
    if (get_compression_level() <= 1)
        return bm::set_block_bit;

    // check if it is a very sparse block with some areas of dense areas
    bit_stat_.bit_model_0run_size_ = bm::bit_count_nonzero_size(block, bm::set_block_size);
    if (get_compression_level() <= 5)
        add_model(bm::set_block_bit_0runs, bit_stat_.bit_model_0run_size_ * 8);
    
    if (get_compression_level() >= 2)
    {
        bm::id64_t d0 = bit_stat_.d0 = bm::calc_block_digest0(block);
        if (!d0)
        {
            add_model(bm::set_block_azero, 0);
            return bm::set_block_azero;
        }
        unsigned d0_bc = word_bitcount64(d0);
        bit_stat_.bit_model_d0_size_ = unsigned(8 + (32 * d0_bc * sizeof(bm::word_t)));
        if (d0 != ~0ull)
            add_model(bm::set_block_bit_digest0, bit_stat_.bit_model_d0_size_ * 8);

        if (get_compression_level() >= 4)
        {
            bm::bit_block_change_bc(block, &bit_stat_.gc, &bit_stat_.bc);
        }
        else
        {
            bit_stat_.bc = bm::bit_block_count(block);
            bit_stat_.gc = 65535;
        }
        BM_ASSERT(bit_stat_.bc);

        if (bit_stat_.bc == 1)
        {
            add_model(bm::set_block_bit_1bit, 16);
            return bm::set_block_bit_1bit;
        }
        bit_stat_.ibc = bm::gap_max_bits - bit_stat_.bc;
        if (!bit_stat_.ibc)
        {
            add_model(bm::set_block_aone, 0);
            return bm::set_block_aone;
        }
        
        if (get_compression_level() >= 3)
        {
            unsigned arr_size =
                unsigned(sizeof(gap_word_t) + (bit_stat_.bc * sizeof(gap_word_t)));
            unsigned arr_size_inv =
                unsigned(sizeof(gap_word_t) + (bit_stat_.ibc * sizeof(gap_word_t)));
            
            add_model(bm::set_block_arrbit, arr_size*8); // in bits
            add_model(bm::set_block_arrbit_inv, arr_size_inv*8);
            
            if (get_compression_level() >= 4)
            {
                const unsigned gamma_bits_per_int = 6;
                if (get_compression_level() == 4)
                {
                    if (bit_stat_.gc > 3 && bit_stat_.gc < bm::gap_max_buff_len)
                        add_model(bm::set_block_gap_egamma,
                                  16 + (bit_stat_.gc-1) * gamma_bits_per_int);
                    if (bit_stat_.bc < bit_stat_.gc &&
                        bit_stat_.bc < bm::gap_equiv_len)
                        add_model(bm::set_block_arrgap_egamma,
                                  16 + bit_stat_.bc * gamma_bits_per_int);
                    if (bit_stat_.ibc > 3 &&
                        bit_stat_.ibc < bit_stat_.gc &&
                        bit_stat_.ibc < bm::gap_equiv_len)
                        add_model(bm::set_block_arrgap_egamma_inv,
                                  16 + bit_stat_.ibc * gamma_bits_per_int);
                }
            } // level >= 3
        } // level >= 3
    } // level >= 2
    
    // find the best representation based on computed approx.models
    //
    unsigned min_score = bm::gap_max_bits;
    unsigned char model = bm::set_block_bit;
    for (unsigned i = 0; i < mod_size_; ++i)
    {
        if (scores_[i] < min_score)
        {
            min_score = scores_[i]; model = models_[i];
        }
    }
    return model;
}

template<class BV>
unsigned char
serializer<BV>::find_gap_best_encoding(const bm::gap_word_t* gap_block) BMNOEXCEPT
{
    // heuristics and hard-coded rules to determi the best cmrz for GAP block

    if (get_compression_level() <= 2)
        return bm::set_block_gap;
    unsigned len = bm::gap_length(gap_block);
    if (len == 2)
        return bm::set_block_gap;
    if (1 == bm::gap_bit_count_unr(gap_block))
        return bm::set_block_bit_1bit;

    if (get_compression_level() == 4)
        return bm::set_block_gap_egamma;
    return bm::set_block_gap_bienc;
}

// -------------------------------------------------------------------------

template<class BV>
void serializer<BV>::encode_gap_block(
                        const bm::gap_word_t* gap_block, bm::encoder& enc)
{
    gap_word_t*  gap_temp_block = (gap_word_t*) temp_block_;
    
    gap_word_t arr_len;
    bool invert = false;

    unsigned char enc_choice = find_gap_best_encoding(gap_block);
    switch (enc_choice)
    {
    case bm::set_block_gap:
        gamma_gap_block(gap_block, enc); // TODO: use plain encode (non-gamma)
        break;
        
    case bm::set_block_bit_1bit:
        arr_len = bm::gap_convert_to_arr(gap_temp_block,
                                         gap_block,
                                         bm::gap_equiv_len-10);
        BM_ASSERT(arr_len == 1);
        enc.put_8(bm::set_block_bit_1bit);
        enc.put_16(gap_temp_block[0]);
        compression_stat_[bm::set_block_bit_1bit]++;
        break;
    case bm::set_block_arrgap_inv:
    case bm::set_block_arrgap_egamma_inv:
        invert = true;
        BM_FALLTHROUGH;
        // fall through
    case bm::set_block_arrgap:
        BM_FALLTHROUGH;
        // fall through
    case bm::set_block_arrgap_egamma:
        arr_len = gap_convert_to_arr(gap_temp_block,
                                     gap_block,
                                     bm::gap_equiv_len-10,
                                     invert);
        BM_ASSERT(arr_len);
        gamma_gap_array(gap_temp_block, arr_len, enc, invert);
        break;
    case bm::set_block_gap_bienc:
        interpolated_encode_gap_block(gap_block, enc, 0);
        break;
    default:
        gamma_gap_block(gap_block, enc);
    } // switch
}

template<class BV>
void serializer<BV>::encode_gap_xor_block(
                        const bm::gap_word_t* gap_block, bm::encoder& enc)
{
    const auto begin = enc.get_pos();
    size_type stats_before[256], stats_plain[256];
    ::memcpy(stats_before, compression_stat_, sizeof(stats_before));
    encode_gap_block(gap_block, enc);
    ::memcpy(stats_plain, compression_stat_, sizeof(stats_plain));
    const size_t plain_size = size_t(enc.get_pos() - begin);
    size_t best_size = plain_size;

    const unsigned len = bm::gap_length(gap_block) - 1;
    if (len < 4) return;
    const size_t capacity = size_t(bm::set_block_size) * sizeof(bm::word_t) * 8 + 1024;
    if (xor_trial_buffer_.size() < capacity)
        xor_trial_buffer_.resize(capacity, false);
    if (gap_xor_best_buffer_.size() < capacity)
        gap_xor_best_buffer_.resize(capacity, false);

    auto& cleaned = gap_xor_cleaned_;
    auto& positions = gap_xor_positions_;
    auto& corrected = gap_xor_corrected_;
    cleaned.reserve(len + 1);
    positions.reserve(len);
    corrected.reserve(len);

    for (unsigned split = 0; split < 4; ++split)
    {
        bm::gap_xor_prepare_candidate(gap_block, split,
            (bm::gap_word_t*)gap_recalc_tmp_block0_,
            (bm::gap_word_t*)gap_ex0_tmp_block_,
            (bm::gap_word_t*)gap_ex1_tmp_block_, cleaned, positions);
        // The nested GAP encoder cannot represent a uniform cleaned base.
        if (cleaned.size() < 3 || positions.empty() ||
            2u * positions.size() + 2u > 8192u)
            continue;
        const unsigned n = unsigned(positions.size());
        if (n < 2) continue;
        corrected.resize(n);
        const unsigned correction = bm::gap_xor_correct(positions.data(), n,
                                                         corrected.data());
        const unsigned min_delta = correction + 1;
        bm::encoder trial(xor_trial_buffer_.data(), xor_trial_buffer_.size());
        trial.put_8(bm::set_block_gap_xor_framed);
        encode_gap_block(cleaned.data(), trial);
        {
            bit_out_type bout(trial);
            bout.gamma(n);
            bout.gamma(min_delta);
            const unsigned upper = 65535u - (n - 1u) * correction;
            bout.bic_encode_u16(corrected.data(), n, 0,
                                bm::gap_word_t(upper));
            bout.flush();
        }
        if (trial.size() < best_size)
        {
            best_size = trial.size();
            ::memcpy(gap_xor_best_buffer_.data(), xor_trial_buffer_.data(),
                     best_size);
        }
        ::memcpy(compression_stat_, stats_before, sizeof(stats_before));
    }
    if (best_size < plain_size)
    {
        enc.set_pos(begin);
        enc.memcpy(gap_xor_best_buffer_.data(), best_size);
        ::memcpy(compression_stat_, stats_before, sizeof(stats_before));
        ++compression_stat_[bm::set_block_gap_xor_framed];
    }
    else
        ::memcpy(compression_stat_, stats_plain, sizeof(stats_plain));
}

template<class BV>
void serializer<BV>::encode_bit_interval(const bm::word_t* blk, 
                                         bm::encoder&      enc,
                                         unsigned          //size_control
                                         ) BMNOEXCEPT
{
    enc.put_8(bm::set_block_bit_0runs);
    enc.put_8((blk[0]==0) ? 0 : 1); // encode start
    
    unsigned i, j;
    for (i = 0; i < bm::set_block_size; ++i)
    {
        if (blk[i] == 0)
        {
            // scan fwd to find 0 island length
            for (j = i+1; j < bm::set_block_size; ++j)
            {
                if (blk[j] != 0)
                    break;
            } // for j
            BM_ASSERT(j-i);
            enc.put_16((gap_word_t)(j-i)); 
            i = j - 1;
        }
        else
        {
            // scan fwd to find non-0 island length
            for (j = i+1; j < bm::set_block_size; ++j)
            {
                if (blk[j] == 0)
                {
                    // look ahead to identify and ignore short 0-run
                    if (((j+1 < bm::set_block_size) && blk[j+1]) ||
                        ((j+2 < bm::set_block_size) && blk[j+2]))
                    {
                        ++j; // skip zero word
                        continue;
                    }
                    break;
                }
            } // for j
            BM_ASSERT(j-i);
            enc.put_16((gap_word_t)(j-i));
            enc.put_32(blk + i, j - i); // stream all bit-words now

            i = j - 1;
        }
    } // for i
    compression_stat_[bm::set_block_bit_0runs]++;
}


template<class BV>
void serializer<BV>::encode_bit_digest(const bm::word_t* block,
                                       bm::encoder&     enc,
                                       bm::id64_t       d0) BMNOEXCEPT
{
    // evaluate a few "sure" models here and pick the best
    //
    if (d0 != ~0ull)
    {
        if (bit_stat_.bit_model_0run_size_ < bit_stat_.bit_model_d0_size_)
        {
            encode_bit_interval(block, enc, 0); // TODO: get rid of param 3 (0)
            return;
        }
        
        // encode using digest0 method
        //
        enc.put_8(bm::set_block_bit_digest0);
        enc.put_64(d0);
        while (d0)
        {
            bm::id64_t t = bm::bmi_blsi_u64(d0); // d & -d;
            
            unsigned wave = bm::word_bitcount64(t - 1);
            unsigned off = wave * bm::set_block_digest_wave_size;
            unsigned j = 0;
            do
            {
                enc.put_32(block[off+j+0]);
                enc.put_32(block[off+j+1]);
                enc.put_32(block[off+j+2]);
                enc.put_32(block[off+j+3]);
                j += 4;
            } while (j < bm::set_block_digest_wave_size);
            
            d0 = bm::bmi_bslr_u64(d0); // d &= d - 1;
        } // while
        
        compression_stat_[bm::set_block_bit_digest0]++;
    }
    else
    {
        if (bit_stat_.bit_model_0run_size_ < unsigned(bm::set_block_size*sizeof(bm::word_t)))
        {
            encode_bit_interval(block, enc, 0); // TODO: get rid of param 3 (0)
            return;
        }

        enc.put_prefixed_array_32(bm::set_block_bit, block, bm::set_block_size);
        compression_stat_[bm::set_block_bit]++;
    }
}

template<class BV>
void serializer<BV>::encode_xor_match_chain(bm::encoder& enc,
                            const block_match_chain_type& mchain) BMNOEXCEPT
{
    size_type chain_size = (size_type)mchain.chain_size;
    BM_ASSERT(chain_size);

    unsigned char vbr_flag = bm::check_pair_vect_vbr(mchain, *ref_vect_);

    enc.put_8(bm::set_block_xor_chain);
    enc.put_8(vbr_flag); // flag (reserved)

    size_type ridx = mchain.ref_idx[0];
    bm::id64_t d64 = mchain.xor_d64[0];
    ridx = ref_vect_->get_row_idx(ridx);

    switch(vbr_flag)
    {
    case 1: enc.put_8((unsigned char)ridx); break;
    case 2: enc.put_16((unsigned short)ridx); break;
    case 0: enc.put_32((unsigned)ridx); break;
    default: BM_ASSERT(0); break;
    } // switch
    enc.put_h64(d64);
    enc.put_8((unsigned char) (chain_size-1));

    for (unsigned ci = 1; ci < chain_size; ++ci)
    {
        ridx = mchain.ref_idx[ci];
        d64 = mchain.xor_d64[ci];
        ridx = ref_vect_->get_row_idx(ridx);
        switch(vbr_flag)
        {
        case 1: enc.put_8((unsigned char)ridx); break;
        case 2: enc.put_16((unsigned short)ridx); break;
        case 0: enc.put_32((unsigned)ridx); break;
        default: BM_ASSERT(0); break;
        } // switch
        enc.put_h64(d64);
    } // for ci
    compression_stat_[bm::set_block_xor_chain]++;
}



template<class BV>
void serializer<BV>::xor_tmp_product(
                    const bm::word_t* s_block,
                    const block_match_chain_type& mchain,
                    unsigned i, unsigned j) BMNOEXCEPT
{
    if (BM_IS_GAP(s_block))
    {
        bm::gap_convert_to_bitset(xor_tmp1_, BMGAP_PTR(s_block));
        s_block = xor_tmp1_;
    }
    size_type ridx = mchain.ref_idx[0];
    const bm::word_t* ref_block = xor_scan_.get_ref_block(ridx, i, j);
    if (BM_IS_GAP(ref_block))
    {
        bm::gap_convert_to_bitset(xor_tmp2_, BMGAP_PTR(ref_block));
        ref_block = xor_tmp2_;
    }
    bm::id64_t d64 = mchain.xor_d64[0];
    bm::bit_block_xor(xor_tmp_block_, s_block, ref_block, d64);
    for (unsigned k = 1; k < mchain.chain_size; ++k)
    {
        ridx = mchain.ref_idx[k];
        ref_block = xor_scan_.get_ref_block(ridx, i, j);
        if (BM_IS_GAP(ref_block))
        {
            bm::gap_convert_to_bitset(xor_tmp2_, BMGAP_PTR(ref_block));
            ref_block = xor_tmp2_;
        }
        d64 = mchain.xor_d64[k];
        bm::bit_block_xor(xor_tmp_block_, ref_block, d64);
    } // for i
}


template<class BV>
void serializer<BV>::serialize(const BV& bv,
                               typename serializer<BV>::buffer& buf,
                               const statistics_type* bv_stat)
{
    statistics_type stat;
    if (!chunk_.sb_count && !bv_stat)
    {
        bv.calc_stat(&stat);
        bv_stat = &stat;
    }
    
    buf.resize(chunk_.sb_count ? chunk_.max_serialize_mem : bv_stat->max_serialize_mem, false);
    optimize_ = free_ = false;

    unsigned char* data_buf = buf.data();
    size_t buf_size = buf.size();
    size_type slen = this->serialize(bv, data_buf, buf_size);
    BM_ASSERT(slen <= buf.size()); // or we have a BIG problem with prediction
    BM_ASSERT(slen);
    
    buf.resize(slen);
}

template<class BV>
void serializer<BV>::optimize_serialize_destroy(BV& bv,
                                        typename serializer<BV>::buffer& buf)
{
    bm::serialization_require(!chunk_.sb_count);
    statistics_type st;
    optimize_ = true;
    if (!ref_vect_) // do not use block-free if XOR compression is setup
        free_ = true; // set the destructive mode

    typename bvector_type::mem_pool_guard mp_g_z;
    mp_g_z.assign_if_not_set(pool_, bv);

    bv.optimize(temp_block_, BV::opt_compress, &st);
    serialize(bv, buf, &st);
    
    optimize_ = free_ = false; // restore the default mode
}

template<class BV>
void serializer<BV>::encode_bit_array(const bm::word_t* block,
                                      bm::encoder&      enc,
                                      bool              inverted) BMNOEXCEPT
{
    unsigned arr_len =
        bm::bit_block_convert_to_arr(block_positions_.data(), block, inverted);

    if (arr_len)
    {
        unsigned char scode =
                    inverted ? bm::set_block_arrbit_inv : bm::set_block_arrbit;
        enc.put_prefixed_array_16(scode, block_positions_.data(), arr_len, true);
        compression_stat_[scode]++;
        return;
    }
    encode_bit_digest(block, enc, bit_stat_.d0);
}

template<class BV>
void serializer<BV>::gamma_gap_bit_block(const bm::word_t* block,
                                         bm::encoder&      enc) BMNOEXCEPT
{
    unsigned len = bm::bit_to_gap(block_positions_.data(), block, bm::gap_equiv_len);
    BM_ASSERT(len); (void)len;
    gamma_gap_block(block_positions_.data(), enc);
}

template<class BV>
void serializer<BV>::gamma_arr_bit_block(const bm::word_t* block,
                                         bm::encoder&      enc,
                                         bool              inverted) BMNOEXCEPT
{
    unsigned arr_len = 
        bm::bit_block_convert_to_arr(block_positions_.data(), block, inverted);
    if (arr_len)
    {
        gamma_gap_array(block_positions_.data(), arr_len, enc, inverted);
        return;
    }
    enc.put_prefixed_array_32(bm::set_block_bit, block, bm::set_block_size);
    compression_stat_[bm::set_block_bit]++;
}

template<class BV>
void serializer<BV>::bienc_arr_bit_block(const bm::word_t* block,
                                        bm::encoder&       enc,
                                        bool               inverted) BMNOEXCEPT
{
    unsigned arr_len = 
        bm::bit_block_convert_to_arr(block_positions_.data(), block, inverted);
    if (arr_len)
    {
        interpolated_gap_array(block_positions_.data(), arr_len, enc, inverted);
        return;
    }
    encode_bit_digest(block, enc, bit_stat_.d0);
}

template<class BV>
void serializer<BV>::interpolated_gap_bit_block(const bm::word_t* block,
                                                bm::encoder&      enc) BMNOEXCEPT
{
    bm::gap_word_t* gap_block = block_positions_.data();
    unsigned len = bm::bit_to_gap(gap_block, block, bm::gap_max_bits);
    if (len > bm::gap_max_safe_len) // TODO: we need a better way for this
    {
        bool r = bienc_gap_bit_block_enc(len, enc);
        if (r)
            return;
        encode_bit_digest(block, enc, bit_stat_.d0);
        return;
    }

    BM_ASSERT(gap_block[len] == 65535);

    unsigned l2 = bm::gap_length(gap_block);
    BM_ASSERT(len+1 == l2); (void)l2;
    BM_ASSERT(len); (void)len;

    encoder::position_type enc_pos0 = enc.get_pos();

    interpolated_encode_gap_block(block_positions_.data(), enc, len);

    encoder::position_type enc_pos1 = enc.get_pos();
    unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0);
    if (enc_size > sizeof(bm::word_t) * bm::set_block_size)
    {
        enc.set_pos(enc_pos0); // rollback the encoding stream
        enc.put_prefixed_array_32(bm::set_block_bit, block, bm::set_block_size);
        compression_stat_[bm::set_block_bit]++;
    }
}


template<class BV>
void serializer<BV>::bienc_gap_bit_block(const bm::word_t* block,
                                         bm::encoder& enc) BMNOEXCEPT
{
    unsigned len = bm::bit_to_gap(block_positions_.data(), block, bm::gap_max_bits);
    BM_ASSERT(len); (void)len;

    bool r = bienc_gap_bit_block_enc(len, enc);
    if (r)
        return;
    encode_bit_digest(block, enc, bit_stat_.digest0_);
}

template<class BV>
bool serializer<BV>::bienc_gap_bit_block_enc(unsigned len,
                                             bm::encoder& enc) BMNOEXCEPT
{
    BM_ASSERT(len);
    const unsigned char scode = bm::set_block_bitgap_bienc;

    encoder::position_type enc_pos0 = enc.get_pos();
    {
        bit_out_type bout(enc);

        bm::gap_word_t head = (block_positions_[0] & 1); // isolate start flag
        bm::gap_word_t min_v = block_positions_[1];

        BM_ASSERT(block_positions_[len] == 65535);
        BM_ASSERT(block_positions_[len] > min_v);

        enc.put_8(scode);

        enc.put_8((unsigned char)head);
        enc.put_16(bm::gap_word_t(len));
        enc.put_16(min_v);
        bout.bic_encode_u16(&block_positions_[2], len-2, min_v, 65535);
        bout.flush();
    }
    encoder::position_type enc_pos1 = enc.get_pos();
    unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0);
    unsigned raw_size = sizeof(word_t) * bm::set_block_size;
    if (enc_size >= raw_size)
    {
        enc.set_pos(enc_pos0); // rollback the bit stream
    }
    else
    {
        compression_stat_[scode]++;
        return true;
    }
    // if we got to this point it means coding was not efficient
    // and we rolled back to simpler method
    //
    return false;
}


//--------------------------------------------------------------------
//
const unsigned sblock_flag_sb16  = (1u << 0); ///< 16-bit SB index (8-bit by default) 
const unsigned sblock_flag_sb32  = (1u << 1); ///< 32-bit SB index 
const unsigned sblock_flag_sbgamma  = sblock_flag_sb16 | sblock_flag_sb32; // gamma

const unsigned sblock_flag_min16 = (1u << 2); ///< 16-bit minv
const unsigned sblock_flag_min24 = (1u << 3); ///< 24-bit minv
//const unsigned sblock_flag_min32 = bm::sblock_flag_min16 | bm::sblock_flag_min24;

const unsigned sblock_flag_len16 = (1u << 4); ///< 16-bit len (8-bit by default)
const unsigned sblock_flag_max16 = (1u << 5); 
const unsigned sblock_flag_max24 = (1u << 6);
//const unsigned sblock_flag_max32 = bm::sblock_flag_max16 | bm::sblock_flag_max24;
const unsigned sblock_flag_dr_min  = (1u << 7); // DR compression of ints


template<class BV>
void serializer<BV>::bienc_arr_sblock(const BV& bv, unsigned sb,
                                      bm::encoder& enc, int correction_mode)
{
    const auto& codec = settings_.compression;
    if (codec.sblock_correction_selection_ && correction_mode == -1)
    {
        // Mode 2 preserves the historical gate. Trial only its opposite;
        // both use the existing opcode-68 writer and decoder contract.
        unsigned char* begin = enc.get_pos();
        bienc_arr_sblock(bv, sb, enc, 2);
        unsigned gap = 0;
        bm::arr_calc_delta_min(sblock_original_values_.data(),
                              unsigned(sblock_original_values_.size()), gap);
        const unsigned correction = bm::min_value(gap > 1 ? gap-1 : 0u, 65535u);
        if (!correction) return;
        const bool applied = (sblock_original_values_.size()-1)*correction > 250;
        const size_t old_size = size_t(enc.get_pos()-begin);
        sblock_correction_record_.resize(old_size);
        ::memcpy(sblock_correction_record_.data(), begin, old_size);
        enc.set_pos(begin);
        bienc_arr_sblock(bv, sb, enc, applied ? 0 : 1);
        --compression_stat_[bm::set_sblock_bienc_v3]; // one emitted candidate
        const size_t new_size = size_t(enc.get_pos()-begin);
        if (new_size >= old_size) {
            enc.set_pos(begin);
            enc.memcpy(sblock_correction_record_.data(), old_size);
        }
        return;
    }
    unsigned sb_flag = 0;
    unsigned char scode = bm::set_sblock_bienc_v3;

    bm::convert_sub_to_arr(bv, sb, sb_bit_idx_arr_);
    unsigned len = (unsigned)sb_bit_idx_arr_.size();
    BM_ASSERT(len);
    if (codec.sblock_wave_enabled_ || codec.sblock_adaptive_enabled_ ||
        codec.sblock_correction_selection_)
    {

        if (sblock_original_values_.capacity() < bm::gap_max_bits)
            sblock_original_values_.reserve(bm::gap_max_bits);
        sblock_original_values_.resize(len);
        ::memcpy(sblock_original_values_.data(), sb_bit_idx_arr_.data(),
                 size_t(len) * sizeof(unsigned));
    }

    unsigned min0 = 0; unsigned delta_acc = 0; (void) delta_acc;

    unsigned* sb_arr = sb_bit_idx_arr_.data();
    bm::arr_calc_delta_min(sb_arr, len, min0);
    min0 = (min0 > 1) ? (min0-1) : 0;
    if (min0 > 65535) // check if we need to clip the value to 16-bits
        min0 = 65535;

    unsigned projected_delta_acc = (len - 1) * min0;
    if (min0 && correction_mode != 0 &&
        (correction_mode == 1 || projected_delta_acc > 250))
    {
        const bm::word_t max_v0 = sb_arr[len - 1]; (void)max_v0;
        delta_acc = bm::arr_recalc_min(sb_arr, sb_arr, len, min0);
        const bm::word_t max_v1 = sb_arr[len - 1]; (void)max_v1;
        BM_ASSERT((max_v1 + delta_acc) == max_v0);
        sb_flag |= bm::sblock_flag_dr_min;
    }
    else
    {
    }


    // ---------------------------------------------------

    bm::word_t min_v = sb_arr[0];
    bm::word_t max_v = sb_arr[len - 1];
    BM_ASSERT(max_v <= bm::set_sub_total_bits);
    bm::word_t max_v_delta = bm::set_sub_total_bits - max_v;

    // build decoding flags
    if (sb < 8)
        sb_flag |= bm::sblock_flag_sbgamma;
    else if (sb > 65535)
        sb_flag |= bm::sblock_flag_sb32;
    else if (sb > 255)
        sb_flag |= bm::sblock_flag_sb16;

    if (len > 255)
        sb_flag |= bm::sblock_flag_len16;

    if (min_v > 65535)
        if (min_v <= 0xFFFFFF)
            sb_flag |= bm::sblock_flag_min24;
        else
        {
            BM_ASSERT(0); // 32-bit value?!
            //sb_flag |= bm::sblock_flag_min32; // 24 and 16
        }
    else if (min_v > 255)
        sb_flag |= bm::sblock_flag_min16;

    if (max_v_delta > 65535)
        if (max_v_delta <= 0xFFFFFF)
            sb_flag |= bm::sblock_flag_max24;
        else
        {
            BM_ASSERT(0); // 32-bit value?!
        }
    else if (max_v_delta > 255)
        sb_flag |= bm::sblock_flag_max16;

    // encoding header
    //
    enc.put_8(scode);
    {
        bit_out_type bout(enc);


        bout.put_bits(sb_flag, 8);

        if (sb_flag & bm::sblock_flag_len16)
            bout.delta16(len);
        else
            bout.put_bits(len, 8);

        if (min_v > 65535)
        {
            if (min_v <= 0xFFFFFF)
            {
                unsigned nb = unsigned(min_v >> bm::set_block_shift);
                unsigned i, j;
                bm::get_block_coord(nb, i, j);
                BM_ASSERT(i == 0 && j > 0);
                unsigned nbit = unsigned(min_v & bm::set_block_mask);
                // save as a two component (delta encoding)
                // j-coordinate in sub (of 256) plus bit-idx in the block
                bout.gamma(j); // j != 0, otherwise it would be 16-bit
                bout.put_16_no(nbit);
            }
        }
        else if (min_v > 255)
        {
            bout.put_16_no((unsigned short)min_v);
        }
        else
            bout.put_bits((unsigned char)min_v, 8);

        if (max_v_delta > 65535)
        {
            if (max_v_delta <= 0xFFFFFF)
            {
                bout.put_24_no(max_v_delta); // 24
            }
        }
        else if (max_v_delta > 255)
            bout.put_16_no((unsigned short)max_v_delta);
        else
            bout.put_bits(max_v_delta, 8);


        if (sb_flag & sblock_flag_dr_min)
        {
            BM_ASSERT(min0);
            unsigned min0_code;
            if (min0 < 16)
                min0_code = 1;
            else
            {
                if (min0 < 256)
                    min0_code = 2; // 8-bit
                else
                    min0_code = 3; // 16
            }

            bout.gamma(min0_code);
            switch (min0_code)
            {
            case 1:
                bout.gamma(min0);
                break;
            case 2:
                bout.put_bits(min0, 8);
                break;
            case 3:
                bout.put_16_no(min0);
                break;
            default:
                BM_ASSERT(0); break;
            } // switch
        }

        // encode sb
        if ((sb_flag & bm::sblock_flag_sbgamma) == bm::sblock_flag_sbgamma)
            bout.gamma(sb+1);
        else if (sb_flag & bm::sblock_flag_sb32)
            bout.put_32_no(sb);
        else if (sb_flag & bm::sblock_flag_sb16)
            bout.put_16_no((unsigned short)sb);
        else
            bout.put_bits(sb, 8);

        bout.flush_if_full();
        bout.bic_encode_u32_cm(sb_bit_idx_arr_.data()+1,
                               (unsigned)sb_bit_idx_arr_.size()-2,
                               min_v+1, max_v-1);
    }


    compression_stat_[scode]++;
}

template<class BV>
bool serializer<BV>::try_sblock_wave(const BV& bv, unsigned sb, unsigned len, bm::encoder& enc,
                                    unsigned char* begin, size_t rival_bytes)
{
    const auto& codec = settings_.compression;
    bool hierarchical = false;
    bm::sblock_wave_tree_features features;
    const bm::sblock_wave_tree_features* feature_ptr = nullptr;
    // The metadata tree and observer need source-block features in addition to
    // the positions used by the wave models.
    if (codec.wave_experiment_ == 4 || wave_score_observer_)
    {
        bm::bv_sub_survey survey;
        survey.init(nullptr, sb);
        bv.get_blocks_manager().is_sparse_sblock(sb, 0, survey);
        features.gap_words = unsigned(survey.gap_len_sum);
        unsigned first = 256, last = 0;
        for (unsigned j = 0; j < 256; ++j)
        {
            if (survey.blocks[j] && survey.blocks[j] != FULL_BLOCK_FAKE_ADDR &&
                BM_IS_GAP(survey.blocks[j]) &&
                bm::gap_level(BMGAP_PTR(survey.blocks[j])) == 0)
            {
                ++features.gap_level0;
            }
            if (survey.bc_arr[j])
            {
                first = bm::min_value(first, j);
                last = j;
                features.occupied_runs += !j || !survey.bc_arr[j-1];
            }
        } // for j
        features.occupied_span = last - first + 1;
        feature_ptr = &features;
    }
    // Score complete records against the already encoded ordinary superblock.
    auto choice = codec.wave_experiment_ ?
        bm::sblock_wave_shared_select(sblock_wave_model_, hier_model_,
            sblock_original_values_.data(), len, sb, rival_bytes,
            codec.wave_experiment_, hierarchical, wave_score_observer_, wave_score_context_,
            feature_ptr) :
        bm::sblock_wave_adaptive_select(sblock_wave_model_,
            sblock_original_values_.data(), len, sb, rival_bytes);
    if (codec.wave_experiment_)
    {
        auto& h = hier_model_;
        if(hierarchical)
        {
            h.wave.wave_size=128u<<choice.width;
            h.wave.wave_count=unsigned(h.blocks.size())*(65536/h.wave.wave_size);
            bm::sblock_wave_record r;h.wave.prepare(h.source.data(),len,r,true);h.pairs();
            enc.set_pos(begin);enc.put_8(bm::set_sblock_bienc_wave_hierarchical);
            {bit_out_type out(enc);h.encode(out,sb,choice.width,choice.mode);}
            bm::serialization_require(size_t(enc.get_pos()-begin)==choice.bytes);
            --compression_stat_[bm::set_sblock_bienc_v3];
            ++compression_stat_[bm::set_sblock_bienc_wave_hierarchical];
            return true;
        }
    }
    // Keep the ordinary record on ties; rebuild only the selected wave layout.
    if (choice.bytes >= rival_bytes)
    {
        return false;
    }
    auto& model = sblock_wave_model_;
    model.wave_size = 128u << choice.width;
    model.wave_count = (1u << 24) / model.wave_size;
    bm::sblock_wave_record selected;
    const bool ok = model.prepare(sblock_original_values_.data(), len, selected);
    BM_ASSERT(ok);
    (void)ok;
    enc.set_pos(begin);
    enc.put_8(bm::set_sblock_bienc_wave_runs);
    bm::sblock_wave_cost cost;
    {
        bit_out_type out(enc);
        out.put_bits(choice.width, 3);
        auto position = [&]()
        {
            return bm::id64_t(enc.get_pos() - begin) * 8 + out.pending_bits();
        };
        model.encode(out, position, sb, choice.mode, cost);
    }
    bm::serialization_require(size_t(enc.get_pos() - begin) == choice.bytes);
    --compression_stat_[bm::set_sblock_bienc_v3];
    ++compression_stat_[bm::set_sblock_bienc_wave_runs];
    return true;
}

template<class BV>
void serializer<BV>::bienc_arr_sblock_select(const BV& bv, unsigned sb,
                                             bm::encoder& enc)
{
    const auto& codec = settings_.compression;
    unsigned char* begin = enc.get_pos();
    bienc_arr_sblock(bv, sb, enc);
    const size_t ordinary_bytes = size_t(enc.get_pos() - begin);
    const unsigned len = unsigned(sb_bit_idx_arr_.size());
    if (!codec.sblock_adaptive_enabled_ ||
        len < bm::superblock_delta_model::minimum_entries)
    {
        if (codec.sblock_wave_enabled_ && try_sblock_wave(bv, sb, len, enc, begin,
                                                      ordinary_bytes))
            return;
        return;
    }
    BM_ASSERT(len <= bm::sblock_adaptive_max_entries);
    // Reserve once on first adaptive use; later lengths and step trials reuse it.
    if (sblock_adaptive_corrections_.capacity() < bm::sblock_adaptive_max_windows)
        sblock_adaptive_corrections_.reserve(bm::sblock_adaptive_max_windows);
    const unsigned* values = sblock_original_values_.data();
    unsigned global_gap = ~0u;
    for (unsigned i = 1; i < len; ++i)
    {
        global_gap = bm::min_value(global_gap, values[i] - values[i-1]);
    } // for i
    const unsigned g = global_gap - 1;
    const size_t capacity = size_t(65536) * 8 + 1024;
    size_t best_bytes = ordinary_bytes;
    for (unsigned si = 0; si < 4; ++si)
    {
        const unsigned step = bm::sblock_adaptive_min_step << si;
        if (!bm::superblock_delta_model::eligible(len, step)) continue;
        auto& corrections = sblock_adaptive_corrections_;
        bm::id64_t scores[3] = {};
        const unsigned changes = bm::superblock_delta_model::prepare(
            values, len, step, g, corrections, scores);
        if (!changes) continue;
        const unsigned mode = scores[2] < scores[0] ? 2 : 0;
        if (sblock_adaptive_values_.capacity() < bm::sblock_adaptive_max_entries)
            sblock_adaptive_values_.reserve(bm::sblock_adaptive_max_entries);
        BM_ASSERT(sblock_adaptive_values_.capacity() >= len);
        sblock_adaptive_values_.resize(len);
        bm::superblock_delta_model::transform(values, len, step, corrections,
                                              sblock_adaptive_values_.data());
        if (sblock_adaptive_buffer_.size() < capacity)
            sblock_adaptive_buffer_.resize(capacity, false);
        bm::encoder trial(sblock_adaptive_buffer_.data(), sblock_adaptive_buffer_.size());
        trial.put_8(bm::set_sblock_bienc_adaptive);
        {
            bit_out_type bout(trial);
            bout.put_32_no(sb);
            // Retained adaptive step/coder descriptor (marker 1 is mandatory).
            bout.gamma(1);
            bout.put_bits(si, 2);
            bout.put_bits(mode, 2);
            bout.gamma(len);
            bout.put_24_no(sblock_adaptive_values_[0]);
            bout.put_24_no(sblock_adaptive_values_[len-1]);
            bout.gamma(g + 1);
            bm::adaptive_delta_encoder::encode_flags(bout, corrections);
            const auto before_values = bm::id64_t(trial.size())*8+bout.pending_bits();
            bm::adaptive_delta_encoder::encode_values(bout, corrections, mode);
            BM_ASSERT(bm::id64_t(trial.size())*8+bout.pending_bits()-before_values == scores[mode]);
            (void)before_values;
            bout.flush_if_full();
            bout.bic_encode_u32_cm(sblock_adaptive_values_.data()+1, len-2,
                                   sblock_adaptive_values_[0]+1,
                                   sblock_adaptive_values_[len-1]-1);
            bout.flush();
        }
        if (trial.size() < best_bytes)
        {
            if (sblock_adaptive_best_buffer_.size() < capacity)
                sblock_adaptive_best_buffer_.resize(capacity, false);
            ::memcpy(sblock_adaptive_best_buffer_.data(), sblock_adaptive_buffer_.data(), trial.size());
            best_bytes = trial.size();
        }
    } // for si
    if (codec.sblock_wave_enabled_ && try_sblock_wave(bv, sb, len, enc, begin,
                          best_bytes))
        return;
    if (best_bytes < ordinary_bytes)
    {
        enc.set_pos(begin);
        enc.memcpy(sblock_adaptive_best_buffer_.data(), best_bytes);
        BM_ASSERT(compression_stat_[bm::set_sblock_bienc_v3]);
        --compression_stat_[bm::set_sblock_bienc_v3];
        ++compression_stat_[bm::set_sblock_bienc_adaptive];
    }
}



template<class BV>
bool
serializer<BV>::interpolated_arr_bit_block_v3(bm::encoder& enc,
                                              const bm::word_t* block,
                                              bool inverted)
{
    BM_ASSERT(settings_.bic_drange_);

    bm::gap_word_t* arr_tmp = (bm::gap_word_t*) gap_recalc_tmp_block0_;
    bm::gap_word_t* arr_s = (bm::gap_word_t*) gap_recalc_tmp_block1_;
    bm::gap_word_t* arr_r = (bm::gap_word_t*) gap_ex0_tmp_block_;
    bm::gap_word_t* arr_rl = (bm::gap_word_t*) gap_ex1_tmp_block_;

    unsigned s_cnt, r_cnt;
    // split the original block just to gather metrics (TODO: optimization)
    bm::bit_block_rle_split(arr_s, arr_r, arr_rl, s_cnt, r_cnt, block, inverted);
    BM_ASSERT(s_cnt + r_cnt);
    auto split_cnt = s_cnt + (r_cnt * 2); // total number of ints to compress
    if (split_cnt > bit_stat_.bc)
        return false;

    // TODO: ADD CHECK if SPLIT is correct (arr_s non sequential)
    unsigned char scode =
        inverted ? bm::set_block_arr_bienc_inv_v3 : bm::set_block_arr_bienc_v3;

    encoder::position_type enc_pos0 = enc.get_pos();
    enc.put_8(scode);

    {
        bit_out_type bout(enc);
        bool no_gap_EOC = (r_cnt == 0);

        bout.encode_array(arr_s, arr_tmp, tb_wflags_,
                   (bm::gap_word_t*)idx_arr_, s_cnt, !inverted, no_gap_EOC);
        encoder::position_type enc_pos1_s = enc.get_pos();
        unsigned s_g_size = unsigned(enc_pos1_s - enc_pos0);
        (void) s_g_size;

        if (r_cnt)
        {
            auto p1 = enc.get_pos();
            // use arr_s as a recalc buf (not to damage arr_r)

            bout.encode_array(arr_r, arr_tmp, tb_wflags_,
                (bm::gap_word_t*)idx_arr_, r_cnt, !inverted, false);
            auto p2 = enc.get_pos();
            unsigned enc_size2 = (unsigned)(p2 - p1);
            unsigned g_size = (r_cnt == 1) ? 0
                              : bm::gamma_size(arr_rl, r_cnt) + 8;
            bool use_gamma = (g_size <= enc_size2);
            if (r_cnt < 3)
                use_gamma = true;
            if (use_gamma)
            {
                auto p3_rl0 = enc.get_pos();
                bout.encode_array(arr_rl, arr_tmp, tb_wflags_,
                                  (bm::gap_word_t*)idx_arr_, r_cnt,
                                  !inverted, true, use_gamma, false/*no-size*/);
                auto p3_rl1 = enc.get_pos();
                unsigned rl_g_size = unsigned(p3_rl1 - p3_rl0); // actual encode size
                (void) rl_g_size;
            }
            else // use BIC-DR
            {
                // transfrom to BIC-ready form
                for (unsigned i = 0; i < r_cnt; ++i)
                {
                    BM_ASSERT(!i || (arr_r[i-1] < arr_r[i]));
                    BM_ASSERT(unsigned(arr_rl[i]) + arr_r[i] <= 65535);

                    arr_rl[i] += arr_r[i];

                    BM_ASSERT(!i || (arr_rl[i-1] < arr_rl[i]));
                } // for i
                bout.encode_array(arr_rl, arr_tmp, tb_wflags_,
                                  (bm::gap_word_t*)idx_arr_, r_cnt,
                                  !inverted, true, use_gamma, false/*no-size*/);
                auto p3 = enc.get_pos();
                unsigned enc_size3 = (unsigned)(p3 - p2);
                if (enc_size3 > g_size)
                {
                    (void) enc_size3; // interesting...
                }
            } // BIC-DR
        }
        bout.flush();
    }
    encoder::position_type enc_pos1 = enc.get_pos();
    unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0);
    unsigned raw_size = sizeof(word_t) * bm::set_block_size;
    if ((enc_size >= raw_size) || (enc_size >= bit_stat_.bit_model_d0_size_))
    {
        enc.set_pos(enc_pos0);
        return false; // rollback to BIC v2
    }
#ifdef BM_DBG_SERIAL
    enc.put_8((unsigned char)0xFF); // add control magic number
#endif
    compression_stat_[scode]++;
    return true;
}

template<class BV>
bool
serializer<BV>::interpolated_arr_bit_block_v3s(bm::encoder& enc,
                                               const bm::word_t* block,
                                               bool inverted)
{
    const unsigned arr_len = bm::bit_block_convert_to_arr(
                            block_positions_.data(), block, inverted);
    BM_ASSERT(arr_len);
    {
        const unsigned char scode =
            inverted ? bm::set_block_arr_bienc_inv_v3s : bm::set_block_arr_bienc_v3s;

        encoder::position_type enc_pos0 = enc.get_pos();
        const bm::gap_word_t first = block_positions_[0];
        const bm::gap_word_t last = block_positions_[arr_len-1];
        BM_ASSERT(last > first);
        const bm::gap_word_t tail_delta = bm::gap_word_t(65536 - last);
        const bm::gap_word_t dr_reduct = first + tail_delta;
        const bool heuristic = first && (dr_reduct > (3 * 256) || arr_len < 4);

        auto write_layout = [&](bm::encoder& target, bool explicit_bounds)
        {
            bit_out_type bout(target);
            const bm::gap_word_t* arr;
            unsigned count = arr_len;
            bm::gap_word_t min_v = first, max_v = last;
            target.put_8(scode);
            bout.delta16s(arr_len);
            bout.put_bits(explicit_bounds, 1);
            if (explicit_bounds)
            {
                bout.delta16s(min_v);
                bout.delta16s(tail_delta);
                count -= 2; min_v++; max_v--;
                arr = &block_positions_[1];
            }
            else
            {
                arr = &block_positions_[0];
                min_v = 0; max_v = 65535;
            }

            bout.flush_if_full();
            bout.bic_encode_u16(arr, count, min_v, max_v);
            bout.flush();
        };
        write_layout(enc, heuristic);
        encoder::position_type enc_pos1 = enc.get_pos();
        unsigned enc_size = (unsigned)(enc_pos1 - enc_pos0);
        if (settings_.compression.block_endpoint_selection_)
        {
            // A strict byte win needs one fewer 32-bit accumulator word.
            // The opcode is outside the accumulator; ties keep the heuristic.
            const bool explicit_bounds = !heuristic;
            unsigned header_bits = bm::delta16s_bits(arr_len) + 1;
            if (explicit_bounds)
                header_bits += bm::delta16s_bits(first) +
                               bm::delta16s_bits(tail_delta);
            bm::bic_u16_bit_counter counter{header_bits, ((enc_size - 2) / 4) * 32};
            const bm::gap_word_t* arr = block_positions_.data() + (explicit_bounds ? 1 : 0);
            const unsigned count = arr_len - (explicit_bounds ? 2 : 0);
            const bm::gap_word_t lo = explicit_bounds ? bm::gap_word_t(first + 1) : 0;
            const bm::gap_word_t hi = explicit_bounds ? bm::gap_word_t(last - 1) : 65535;
            if (header_bits <= counter.limit &&
                bm::bic_encode_u16_cm_sink(counter, arr, count, lo, hi))
            {
                enc.set_pos(enc_pos0);
                write_layout(enc, explicit_bounds);
                enc_size = unsigned(enc.get_pos() - enc_pos0);
                BM_ASSERT(enc_size == 1 + ((counter.bits + 31) / 32) * 4);
            }
        }
        unsigned raw_size = sizeof(word_t) * bm::set_block_size;
        if (enc_size >= raw_size)
        {
            enc.set_pos(enc_pos0); // rollback
            return false;
        }
        else
        {
            if (bit_stat_.d0 != ~0ull && enc_size > bit_stat_.bit_model_d0_size_)
            {
                enc.set_pos(enc_pos0); // rollback
                return false;
            }
            else
            {
                compression_stat_[scode]++;
            }
        }
    }
    return true;
}


template<class BV>
void
serializer<BV>::interpolated_arr_bit_block(const bm::word_t* block,
                                           bm::encoder&      enc,
                                           bool              inverted)
{
    bm::encoder enc_try((unsigned char*)try_buf_, 65536);

    size_t s_size = 0;
    {
        encoder::position_type enc_try_pos0 = enc_try.get_pos();
        bool r = interpolated_arr_bit_block_v3s(enc_try, block, inverted);
        if (r)
        {
            encoder::position_type enc_try_pos1 = enc_try.get_pos();
            s_size = size_t(enc_try_pos1 - enc_try_pos0);
        }
    }

    encoder::position_type enc_pos0 = enc.get_pos();
    if (settings_.bic_drange_)
    {
        bool r = interpolated_arr_bit_block_v3(enc, block, inverted);
        if (r)
        {
            encoder::position_type enc_pos1 = enc.get_pos();
            size_t dr_size = size_t(enc_pos1 - enc_pos0);
            if (s_size && (s_size < dr_size))
            {
                enc.set_pos(enc_pos0); // rollback the bit stream
                enc.move_from(enc_try);
            }
            else
            {
            }
            return;
        }
    }
    if (s_size)
    {
        enc.move_from(enc_try);
        return;
    }

    // all orther methods failed
    enc.set_pos(enc_pos0); // rollback (just in case);
    encode_bit_digest(block, enc, bit_stat_.d0);
    return;

}



template<class BV>
void serializer<BV>::write_run(bm::encoder& enc, block_idx_type n, bool ones)
{
    if (!n)
    {
        return;
    }
    if (n == 1)
    {
        enc.put_8(ones ? bm::set_block_1one : bm::set_block_1zero);
        return;
    }
    if (!ones && n < 128)
    {
        enc.put_8(static_cast<unsigned char>(128 + n));
        return;
    }
    if (n < 256)
    {
        enc.put_8(ones ? bm::set_block_8one : bm::set_block_8zero);
        enc.put_8(static_cast<unsigned char>(n));
    }
    else if (n < 65536)
    {
        enc.put_8(ones ? bm::set_block_16one : bm::set_block_16zero);
        enc.put_16(static_cast<unsigned short>(n));
    }
    else if (n < bm::id_max32)
    {
        enc.put_8(ones ? bm::set_block_32one : bm::set_block_32zero);
        enc.put_32(unsigned(n));
    }
    else
    {
        enc.put_8(ones ? bm::set_block_64one : bm::set_block_64zero);
        enc.put_64(n);
    }
}

template<class BV>
template<class OUT>
bool serializer<BV>::process_bookmark(block_idx_type   nb,
                                      bookmark_state&  bookm,
                                      OUT&             out)
{
    bm::encoder& enc = out.get_encoder();
    BM_ASSERT(bookm.nb_range_);

    block_idx_type nb_delta = nb - bookm.nb_;
    if (bookm.ptr_ && nb_delta >= bookm.nb_range_)
    {
        size_t curr = out.size();
        size_t bytes_delta = size_t(curr - bookm.ptr_);
        if (bytes_delta > bookm.min_bytes_range_)
        {
            unsigned char patch_buf[8];
            bm::encoder patch_enc(patch_buf, sizeof(patch_buf));
            switch (bookm.bm_type_)
            {
            case 0: // 32-bit mark
                bytes_delta -= sizeof(unsigned);
                if (bytes_delta < 0xFFFFFFFF) // range overflow check
                    patch_enc.put_32(unsigned(bytes_delta));
                // if range is somehow off, bookmark remains 0 (NULL)
                break;
            case 1: // 24-bit mark
                bytes_delta -= (sizeof(unsigned)-1);
                if (bytes_delta < 0xFFFFFF)
                    patch_enc.put_24(unsigned(bytes_delta));
                break;
            case 2: // 16-bit mark
                bytes_delta -= sizeof(unsigned short);
                if (bytes_delta < 0xFFFF)
                    patch_enc.put_16((unsigned short)bytes_delta);
                break;
            default:
                BM_ASSERT(0);
                break;
            } // switch

            if (patch_enc.size() &&
                !out.patch(bookm.ptr_, patch_buf, patch_enc.size()))
                return false;

            if (nb_delta < 0xFF)
            {
                enc.put_8(set_nb_sync_mark8);
                enc.put_8((unsigned char) nb_delta);
            }
            else
            if (nb_delta < 0xFFFF)
            {
                enc.put_8(set_nb_sync_mark16);
                enc.put_16((unsigned short) nb_delta);
            }
            else
            if (nb_delta < 0xFFFFFF)
            {
                enc.put_8(set_nb_sync_mark24);
                enc.put_24(unsigned(nb_delta));
            }
            else
            if (nb_delta < ~0U)
            {
                enc.put_8(set_nb_sync_mark32);
                enc.put_32(unsigned(nb_delta));
            }
            else
            {
            #ifdef BM64ADDR
                if (nb_delta < 0xFFFFFFFFFFFFUL)
                {
                    enc.put_8(set_nb_sync_mark48);
                    enc.put_48(nb_delta);
                }
                else
                {
                    enc.put_8(set_nb_sync_mark64);
                    enc.put_64(nb_delta);
                }
            #endif
            }
            bookm.ptr_ = 0;
        }
    }

    if (!bookm.ptr_) // start new bookmark
    {
        // bookmarks use VBR to save offset
        bookm.nb_ = nb;
        bookm.ptr_ = out.size() + 1;
        switch (bookm.bm_type_)
        {
        case 0: // 32-bit mark
            enc.put_8(bm::set_nb_bookmark32);
            enc.put_32(0); // put NULL mark at first 
            break;
        case 1: // 24-bit mark
            enc.put_8(bm::set_nb_bookmark24);
            enc.put_24(0);
            break;
        case 2: // 16-bit mark
            enc.put_8(bm::set_nb_bookmark16);
            enc.put_16(0);
            break;
        default:
            BM_ASSERT(0);
            break;
        } // switch
    }
    return true;
}


template<class BV>
typename serializer<BV>::size_type
serializer<BV>::serialize(const BV& bv, unsigned char* buf, size_t buf_size)
{
    bm::serialization_require(!chunk_.sb_count || buf_size >= chunk_.max_serialize_mem);
    bm::memory_serialization_encoder out(buf, buf_size);
    serialize_to(bv, out);
    return size_type(out.size());
}

template<class BV>
template<class OUT>
bool serializer<BV>::serialize(const BV& bv, OUT& out)
{
    if (!out.is_good())
        return false;
    // Eight blocks also cover speculative encodings (the existing trial
    // encoder uses this capacity), plus marker/XOR metadata headroom.
    // Retained across calls; not BLOB-sized.
    const size_t capacity = size_t(bm::set_block_size) * sizeof(bm::word_t) * 8 + 1024;
    if (output_buffer_.size() < capacity)
        output_buffer_.resize(capacity, false);
    out.bind_buffer(output_buffer_.data(), output_buffer_.size());
    struct binding_guard
    {
        OUT& out;
        ~binding_guard() { out.unbind_buffer(); }
    } guard = { out };
    return serialize_to(bv, out);
}

template<class BV>
unsigned char serializer<BV>::encode_block(const bm::word_t* blk,
                       const bm::bv_sub_survey& sub_stat,
                       block_idx_type nb, bm::encoder& enc)
{
    if (BM_IS_GAP(blk))
    {
        if (settings_.compression.gap_xor_enabled_)
            encode_gap_xor_block(BMGAP_PTR(blk), enc);
        else
            encode_gap_block(BMGAP_PTR(blk), enc);
    }
    else // bit-block
    {
        // ----------------------------------------------
        // BIT BLOCK serialization
        //
        BM_ASSERT(sub_stat.top_level_idx == (nb >> bm::set_array_shift));

        unsigned char model = find_bit_best_encoding(blk, sub_stat, nb);
        switch (model)
        {
        case bm::set_block_bit:
            enc.put_prefixed_array_32(bm::set_block_bit, blk, bm::set_block_size);
            compression_stat_[bm::set_block_bit]++;
            break;
        case bm::set_block_bit_1bit:
        {
            unsigned bit_idx = 0;
            bm::bit_block_find(blk, bit_idx, &bit_idx);
            BM_ASSERT(bit_idx < 65536);
            enc.put_8(bm::set_block_bit_1bit); enc.put_16(bm::short_t(bit_idx));
            compression_stat_[bm::set_block_bit_1bit]++;
            return 0;
        }
        break;
        case bm::set_block_azero: // empty block all of the sudden ?
            return bm::set_block_azero;
        case bm::set_block_aone:
            return bm::set_block_aone;
        case bm::set_block_arrbit:
            encode_bit_array(blk, enc, false);
            break;
        case bm::set_block_arrbit_inv:
            encode_bit_array(blk, enc, true);
            break;
        case bm::set_block_gap_egamma:
            gamma_gap_bit_block(blk, enc);
            break;
        case bm::set_block_bit_0runs:
            encode_bit_interval(blk, enc, 0); // TODO: get rid of param 3 (0)
            break;
        case bm::set_block_arrgap_egamma:
            gamma_arr_bit_block(blk, enc, false);
            break;
        case bm::set_block_arrgap_egamma_inv:
            gamma_arr_bit_block(blk, enc, true);
            break;
        case bm::set_block_arrgap_bienc:
            bienc_arr_bit_block(blk, enc, false);
            break;
        case bm::set_block_arrgap_bienc_inv:
            bienc_arr_bit_block(blk, enc, true);
            break;
        case bm::set_block_arr_bienc:
            interpolated_arr_bit_block(blk, enc, false);
            break;
        case bm::set_block_arr_bienc_inv:
            interpolated_arr_bit_block(blk, enc, true); // inverted
            break;
        case bm::set_block_gap_bienc:
            interpolated_gap_bit_block(blk, enc);
            break;
        case bm::set_block_bitgap_bienc:
            interpolated_gap_bit_block(blk, enc);
            break;
        case bm::set_block_bit_digest0:
            encode_bit_digest(blk, enc, bit_stat_.d0);
            break;
        default:
            BM_ASSERT(0); // predictor returned an unknown model
            enc.put_prefixed_array_32(set_block_bit, blk, bm::set_block_size);
        }
    } // bit-block processing

    return 0;
}

template<class BV>
unsigned char serializer<BV>::encode_bwt_block(const bm::word_t* blk,
                const bm::bv_sub_survey& sub_stat, block_idx_type nb, bm::encoder& enc,
                bm::word_t* transformed_out, unsigned short* primary_out,
                const native_block_record* baseline, native_block_record* transformed_baseline)
{
    const auto& codec = settings_.compression;
    BM_ASSERT(!BM_IS_GAP(blk));
    const auto begin = enc.get_pos();
    size_type stats_before[256], stats_plain[256];
    ::memcpy(stats_before, compression_stat_, sizeof(stats_before));
    unsigned char type = 0;
    if (baseline)
    {
        enc.memcpy(baseline->data, baseline->size);
        enc.retain_padding(baseline->padding);
        ::memcpy(compression_stat_, baseline->stats, sizeof(baseline->stats));
    }
    else
    {
        type = encode_block(blk, sub_stat, nb, enc);
    }
    if (type) return type;
    ::memcpy(stats_plain, compression_stat_, sizeof(stats_plain));
    ++bwt_stats_.eligible;
    if ((bwt_stats_.eligible - 1) % codec.bwt_options_.sample)
    {
        return 0;
    }

    const size_t plain_size = size_t(enc.get_pos() - begin);
    ++bwt_stats_.evaluated;
    bwt_stats_.baseline_bytes += plain_size;
    const bool baseline_bic = bm::bwt_is_bic_marker(*begin);
    bwt_stats_.bic_baseline += baseline_bic;
    const size_t capacity = size_t(bm::set_block_size) * sizeof(bm::word_t) * 8 + 1024;
    if (xor_trial_buffer_.size() < capacity) xor_trial_buffer_.resize(capacity, false);
    BM_DECLARE_TEMP_BLOCK(transformed)
    unsigned short full_primary = 0;
    const bool diagnostics = BM_SERIALIZATION_DIAGNOSTICS &&
                             codec.bwt_options_.diagnostics;
#if BM_SERIALIZATION_DIAGNOSTICS
    typedef std::chrono::steady_clock bwt_clock;
    bwt_clock::time_point transform_start;
    if (diagnostics)
    {
        transform_start = bwt_clock::now();
    }
#endif
    // Binary BWT sorts rotations of the complete bit block. Its last column
    // is encoded as a block; the primary index permits the inverse transform.
    full_primary = bm::bwt_transform_full(blk, transformed, bwt_full_workspace_);
    ++bwt_full_transforms_;
    if (transformed_out)
    {
        BM_ASSERT(primary_out);
        bm::bit_block_copy(transformed_out, transformed);
        *primary_out = full_primary;
    }

#if BM_SERIALIZATION_DIAGNOSTICS
    if (diagnostics)
    {
        bwt_stats_.transform_ns += bm::id64_t(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                bwt_clock::now() - transform_start).count());
    }
#endif
    const unsigned before_gap = bm::bit_block_change32(blk, bm::set_block_size);
    const unsigned after_gap = bm::bit_block_change32(transformed, bm::set_block_size);
    bwt_stats_.gap_before += before_gap;
    bwt_stats_.gap_after += after_gap;
    if (after_gap < before_gap)
    {
        ++bwt_stats_.gap_improved;
        bwt_stats_.gap_reduction += before_gap - after_gap;
    }
    else if (after_gap > before_gap)
    {
        ++bwt_stats_.gap_regressed;
        bwt_stats_.gap_increase += after_gap - before_gap;
    }
    else ++bwt_stats_.gap_equal;

    ::memcpy(compression_stat_, stats_before, sizeof(stats_before));
    bm::encoder trial(xor_trial_buffer_.data(), xor_trial_buffer_.size());
    trial.put_8(bm::set_block_bwt);
    trial.put_16(0); // transformed-block record length
    const auto payload = trial.get_pos();

#if BM_SERIALIZATION_DIAGNOSTICS
    bwt_clock::time_point payload_start;
    if (diagnostics)
    {
        payload_start = bwt_clock::now();
    }
#endif
    type = encode_block(transformed, sub_stat, nb, trial);
#if BM_SERIALIZATION_DIAGNOSTICS
    if (diagnostics)
    {
        bwt_stats_.payload_ns += bm::id64_t(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                bwt_clock::now() - payload_start).count());
    }
#endif
    if (type == bm::set_block_azero) trial.put_8(bm::set_block_1zero);
    if (type == bm::set_block_aone) trial.put_8(bm::set_block_1one);
    const size_t payload_size = size_t(trial.get_pos() - payload);
    // Composition can reuse this native encoding of the BWT last column.
    if (transformed_baseline)
    {
        BM_ASSERT(!type); // Composition receives a nonuniform BWT last column.
        BM_ASSERT(payload_size <= selection_transformed_buffer_.size());
        transformed_baseline->size = payload_size;
        transformed_baseline->padding = trial.retained_padding();
        ::memcpy(transformed_baseline->data, payload, payload_size);
        ::memcpy(transformed_baseline->stats, compression_stat_,
                 sizeof(transformed_baseline->stats));
    }

    BM_ASSERT(payload_size && payload_size <= 65535);
    const bool transformed_bic = bm::bwt_is_bic_marker(*payload);
    bwt_stats_.bic_transformed += transformed_bic;
    const auto tail = trial.get_pos();
    trial.set_pos(xor_trial_buffer_.data() + 1);
    trial.put_16((bm::short_t)payload_size);
    trial.set_pos(tail);
    trial.put_8(bm::set_block_bwt_full_post);
    trial.put_16(full_primary);
    if (diagnostics || codec.selection_enabled_)
    {
        bm::bwt_block_observation b;
        b.vector = settings_.bwt_vector_index_;
        b.block = nb;
        b.baseline = unsigned(plain_size); b.payload = unsigned(payload_size);
        b.candidate = unsigned(trial.size());
        b.selected = unsigned(bm::min_value(plain_size, trial.size()));
        b.popcount = bm::bit_block_count(blk);
        b.gaps_before = before_gap; b.gaps_after = after_gap; b.primary = full_primary;
        b.baseline_codec = *begin; b.payload_codec = *payload;
        b.baseline_bic = baseline_bic; b.payload_bic = transformed_bic;
        last_bwt_observation_ = b;
#if BM_SERIALIZATION_DIAGNOSTICS
        if (bwt_stats_.blocks.size() == bwt_stats_.blocks.capacity())
            bwt_stats_.blocks.reserve(bwt_stats_.blocks.capacity() ? bwt_stats_.blocks.capacity() * 2 : 64);
        bwt_stats_.blocks.push_back(b);
#endif
    }
    bwt_stats_.transformed_payload_bytes += payload_size;
    if (payload_size < plain_size)
    {
        ++bwt_stats_.payload_improved;
        bwt_stats_.payload_saved_bytes += plain_size - payload_size;
    }
    if (trial.size() < plain_size)
    {
        enc.set_pos(begin);
        enc.memcpy(xor_trial_buffer_.data(), trial.size());
        ++bwt_stats_.accepted;
        if (trial.size() < plain_size)
            bwt_stats_.saved_bytes += plain_size - trial.size();
        bwt_stats_.bic_to_bic_accepted += baseline_bic && transformed_bic;
        if (baseline_bic && transformed_bic)
            bwt_stats_.bic_to_bic_saved_bytes += plain_size - trial.size();
        ++compression_stat_[bm::set_block_bwt];
    }
    else
        ::memcpy(compression_stat_, stats_plain, sizeof(stats_plain));
    return 0;
}

template<class BV>
unsigned char serializer<BV>::encode_selection_block(
    const bm::word_t* blk, const bm::bv_sub_survey& sub_stat,
    block_idx_type nb, bm::encoder& enc, unsigned char* prepared,
    const size_type* prior, unsigned shared_meta_bits, residual_layout* alternate)
{
    const auto& codec = settings_.compression;
    BM_ASSERT(!BM_IS_GAP(blk));
    BM_ASSERT(!prepared || prior);
    const bm::id64_t transforms_before = bwt_full_transforms_;
    const auto begin = prepared ? prepared : enc.get_pos();
    size_type before[256], periodic_counters[256];
    ::memcpy(before, prepared ? prior : compression_stat_, sizeof(before));
#if BM_SERIALIZATION_DIAGNOSTICS
    typedef std::chrono::steady_clock clock_type;
    auto start = clock_type::now();
#endif
    const size_t native_capacity =
        size_t(bm::set_block_size) * sizeof(bm::word_t) * 8 + 1024;
    if (selection_native_buffer_.size() < native_capacity)
    {
        selection_native_buffer_.resize(native_capacity, false);
    }
    native_block_record baseline = {};
    baseline.data = selection_native_buffer_.data();
    if (prepared)
    {
        // Freeze the original block's winner before any transform reuses enc.
        baseline.size = size_t(enc.get_pos() - begin);
        BM_ASSERT(baseline.size && baseline.size <= native_capacity);
        baseline.padding = enc.retained_padding();
        ::memcpy(baseline.data, begin, baseline.size);
        ::memcpy(baseline.stats, compression_stat_, sizeof(baseline.stats));
        enc.set_pos(begin);
        ::memcpy(compression_stat_, before, sizeof(before));
    }
    unsigned char type = encode_periodic_block(blk, sub_stat, nb, enc, nullptr,
        prepared ? nullptr : &baseline, prepared ? &baseline : nullptr);
#if BM_SERIALIZATION_DIAGNOSTICS
    selection_stats_.periodic_ns += bm::id64_t(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            clock_type::now() - start).count());
#endif
    if (type) return type; // preserve the ordinary zero/full-block control path
    const auto& periodic = last_periodic_observation_;
    bm::block_selection_observation b;
    b.vector = periodic.vector; b.block = nb; b.baseline = periodic.baseline;
    b.periodic = unsigned(enc.get_pos() - begin); b.trials = periodic.trials;
    if (selection_best_buffer_.size() < b.periodic)
        selection_best_buffer_.resize(b.periodic, false);
    unsigned best_padding = enc.retained_padding();
    const unsigned periodic_padding = best_padding;
    ::memcpy(selection_best_buffer_.data(), begin, b.periodic);
    if (codec.selection_bwt_min_gain_)
    {
        if (selection_nonbwt_buffer_.size() < b.periodic)
            selection_nonbwt_buffer_.resize(b.periodic, false);
        ::memcpy(selection_nonbwt_buffer_.data(), begin, b.periodic);
    }
    ::memcpy(periodic_counters, compression_stat_, sizeof(periodic_counters));

    // Both searches see the original block and original codec statistics.
    enc.set_pos(begin);
    ::memcpy(compression_stat_, before, sizeof(before));
#if BM_SERIALIZATION_DIAGNOSTICS
    start = clock_type::now();
#endif
    BM_DECLARE_TEMP_BLOCK(transformed)
    unsigned short primary = 0;
    native_block_record transformed_baseline = {};
    if (codec.selection_compose_enabled_)
    {
        if (selection_transformed_buffer_.size() < native_capacity)
        {
            selection_transformed_buffer_.resize(native_capacity, false);
        }
        transformed_baseline.data = selection_transformed_buffer_.data();
    }
    type = encode_bwt_block(blk, sub_stat, nb, enc,
                 codec.selection_compose_enabled_ ? transformed.begin() : nullptr,
                 codec.selection_compose_enabled_ ? &primary : 0, &baseline,
                 codec.selection_compose_enabled_ ? &transformed_baseline : nullptr);
#if BM_SERIALIZATION_DIAGNOSTICS
    selection_stats_.bwt_ns += bm::id64_t(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            clock_type::now() - start).count());
#endif
    bm::serialization_require(!type);
    const auto& bwt = last_bwt_observation_;
    bm::serialization_require(bwt.baseline == b.baseline);
    b.bwt = unsigned(enc.get_pos() - begin);
    b.bwt_payload = bwt.payload; b.bwt_candidate = bwt.candidate;
    b.selected = b.bwt;
    b.kind = 2;
    if (b.periodic <= b.bwt)
    {
        b.selected = b.periodic;
        b.kind = b.periodic < b.baseline ? 1u : 0u;
        enc.set_pos(begin);
        enc.memcpy(selection_best_buffer_.data(), b.periodic);
            enc.retain_padding(best_padding);
        ::memcpy(compression_stat_, periodic_counters, sizeof(periodic_counters));
    }
    // Also search chains in the BWT last column, then append the BWT primary
    // index so decoding reverses the chain prediction before inverse BWT.
    if (codec.selection_compose_enabled_)
    {
        b.previous = b.selected;
        b.composed = b.baseline;
        // Retain the three-way winner while periodic search overwrites enc.
        if (b.kind == 2)
        {
            if (selection_best_buffer_.size() < b.selected)
                selection_best_buffer_.resize(b.selected, false);
            best_padding = enc.retained_padding();
            ::memcpy(selection_best_buffer_.data(), begin, b.selected);
        }
        size_type winner_counters[256];
        ::memcpy(winner_counters, compression_stat_, sizeof(winner_counters));
        enc.set_pos(begin);
        ::memcpy(compression_stat_, before, sizeof(before));
#if BM_SERIALIZATION_DIAGNOSTICS
        start = clock_type::now();
#endif
        type = encode_periodic_block(transformed, sub_stat, nb, enc,
                                     nullptr, nullptr, &transformed_baseline);
#if BM_SERIALIZATION_DIAGNOSTICS
        selection_stats_.compose_ns += bm::id64_t(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                clock_type::now() - start).count());
#endif
        if (!type)
            b.compose_trials = last_periodic_observation_.trials;
        if (!type && last_periodic_observation_.groups)
        {
            bm::decoder frame(begin);
            bm::serialization_require(frame.get_8() == bm::set_block_bwt);
            unsigned payload_size = frame.get_16();
            unsigned char* post = begin + 3 + payload_size;
            bm::serialization_require(post < enc.get_pos() &&
                         (*post == bm::set_block_periodic_groups ||
                          *post == bm::set_block_periodic_groups_reduced ||
                          *post == bm::set_block_periodic_groups_first ||
                          *post == bm::set_block_periodic_interleaved_fixed));
            *post = *post == bm::set_block_periodic_interleaved_fixed ?
                static_cast<unsigned char>(*post + 1) :
                (*post == bm::set_block_periodic_groups_first ?
                bm::set_block_bwt_periodic_first :
                (*post == bm::set_block_periodic_groups_reduced ?
                 bm::set_block_bwt_periodic_reduced : bm::set_block_bwt_periodic_post));
            enc.put_16(primary);
            b.composed = unsigned(enc.get_pos() - begin);
        }
        b.composed = bm::min_value(b.composed, b.baseline);
        if (b.composed < b.previous)
        {
            b.selected = b.composed; b.kind = 3;
        }
        else
        {
            enc.set_pos(begin);
            enc.memcpy(selection_best_buffer_.data(), b.previous);
            enc.retain_padding(best_padding);
            ::memcpy(compression_stat_, winner_counters, sizeof(winner_counters));
        }
        selection_stats_.compose_trials += b.compose_trials;
        selection_stats_.previous_bytes += b.previous;
    }
    // An additional composed trial restricts chain spacing to two bits.
    if (codec.selection_step2_enabled_)
    {
        b.fourway = b.selected;
        unsigned& candidate_size = b.step2;
        candidate_size = b.baseline;
        if (selection_best_buffer_.size() < b.fourway)
            selection_best_buffer_.resize(b.fourway, false);
        best_padding = enc.retained_padding();
        ::memcpy(selection_best_buffer_.data(), begin, b.fourway);
        size_type winner_counters[256];
        ::memcpy(winner_counters, compression_stat_, sizeof(winner_counters));
        enc.set_pos(begin);
        ::memcpy(compression_stat_, before, sizeof(before));
#if BM_SERIALIZATION_DIAGNOSTICS
        start = clock_type::now();
#endif
        type = encode_periodic_block(transformed, sub_stat, nb, enc,
                                     &codec.step2_options_,
                                     nullptr, &transformed_baseline);
#if BM_SERIALIZATION_DIAGNOSTICS
        const bm::id64_t elapsed_ns = bm::id64_t(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                clock_type::now() - start).count());

        selection_stats_.step2_ns += elapsed_ns;

#endif
        bm::serialization_require(!type);
        const auto& trial = last_periodic_observation_;
        b.step2_trials = trial.trials;
        b.step2_chains = trial.chains;
        b.step2_formula = trial.formula_bytes;
        b.step2_residual = trial.residual_bytes;
        bm::serialization_require(trial.groups <= 1 &&
                               (!trial.groups || trial.step_mask == 2));

        if (trial.groups)
        {
            bm::decoder frame(begin);
            bm::serialization_require(frame.get_8() == bm::set_block_bwt);
            unsigned payload_size = frame.get_16();
            unsigned char* post = begin + 3 + payload_size;
            bm::serialization_require(post < enc.get_pos() &&
                         (*post == bm::set_block_periodic_groups ||
                          *post == bm::set_block_periodic_groups_reduced ||
                          *post == bm::set_block_periodic_groups_first ||
                          *post == bm::set_block_periodic_interleaved_fixed));
            *post = *post == bm::set_block_periodic_interleaved_fixed ?
                static_cast<unsigned char>(*post + 1) :
                (*post == bm::set_block_periodic_groups_first ?
                bm::set_block_bwt_periodic_first :
                (*post == bm::set_block_periodic_groups_reduced ?
                 bm::set_block_bwt_periodic_reduced : bm::set_block_bwt_periodic_post));
            enc.put_16(primary);
            candidate_size = unsigned(enc.get_pos() - begin);
        }
        if (candidate_size < b.fourway)
        { b.selected = candidate_size; b.kind = 4; }
        else
        {
            enc.set_pos(begin);
            enc.memcpy(selection_best_buffer_.data(), b.fourway);
            enc.retain_padding(best_padding);
            ::memcpy(compression_stat_, winner_counters, sizeof(winner_counters));
        }
        selection_stats_.step2_trials += b.step2_trials;
        selection_stats_.fourway_bytes += b.fourway;
    }
    // A BWT-based winner must clear the configured gain over the best
    // non-BWT record; otherwise restore its bytes, padding and statistics.
    if (codec.selection_bwt_min_gain_)
    {
        b.prethreshold_selected = b.selected;
        b.prethreshold_kind = b.kind;
        if (b.kind >= 2 && b.periodic - b.selected < codec.selection_bwt_min_gain_)
        {
            enc.set_pos(begin);
            enc.memcpy(selection_nonbwt_buffer_.data(), b.periodic);
            enc.retain_padding(periodic_padding);
            ::memcpy(compression_stat_, periodic_counters, sizeof(periodic_counters));
            b.selected = b.periodic;
            b.kind = b.periodic < b.baseline ? 1u : 0u;
            ++selection_stats_.threshold_rejected;
            selection_stats_.threshold_lost_bytes += b.selected - b.prethreshold_selected;
        }
    }
    if (codec.bwt_shared_enabled_)
    {
        const size_t shared_size = encode_bwt_shared_candidate(
                              transformed, primary, enc, b.selected, b.periodic);
        if (shared_size < b.selected)
        {
            b.selected = unsigned(shared_size); b.kind = 5;
            ::memcpy(compression_stat_, before, sizeof(before));
            ++compression_stat_[*begin];
        }
        bm::serialization_require(bwt_full_transforms_ - transforms_before == 1);
    }
    if (prepared && shared_meta_bits != ~0u && b.kind &&
        arithmetic_record_size(baseline.data, baseline.size, baseline.padding, shared_meta_bits) <=
        arithmetic_record_size(begin, b.selected, enc.retained_padding(), shared_meta_bits))
    {
        // Reference coordinates can consume the last word's unused bits.
        // A transform rejected here can still win with other metadata.
        score_residual_layout(alternate, begin, b.selected,
                              enc.retained_padding(), compression_stat_);
        enc.set_pos(begin);
        enc.memcpy(baseline.data, baseline.size);
        enc.retain_padding(baseline.padding);
        ::memcpy(compression_stat_, baseline.stats, sizeof(baseline.stats));
        b.selected = b.baseline;
        b.kind = 0;
    }
    ++selection_stats_.chosen[b.kind];
    selection_stats_.baseline_bytes += b.baseline;
    selection_stats_.selected_bytes += b.selected;
    selection_stats_.saved += b.baseline - b.selected;
    selection_stats_.trials += b.trials;
    for (unsigned i = 0; i < 4; ++i)
    {
        selection_stats_.formula_trial_bits[i] =
            periodic_stats_.order_stats.trial_bits[i];
        selection_stats_.formula_candidate_bits[i] =
            periodic_stats_.order_stats.selected_bits[i];
    }
    for (unsigned i = 0; i < 2; ++i)
    {
        selection_stats_.formula_trial_modes[i] =
            periodic_stats_.order_stats.trial_formula_modes[i];
        selection_stats_.formula_candidate_modes[i] =
            periodic_stats_.order_stats.selected_formula_modes[i];
    }
#if BM_SERIALIZATION_DIAGNOSTICS
    selection_stats_.add_block(b);
#endif
    return 0;
}

template<class BV>
size_t serializer<BV>::encode_bwt_shared_candidate(
    const bm::word_t* transformed, unsigned short primary,
    bm::encoder& enc, size_t comparison_size, size_t nonbwt_size)
{
    // The selection owner has already computed the original-polarity BWT.
    // Read it directly: no normalization, wave scan or block copy for opcode 96.
    const auto begin = enc.get_pos() - comparison_size;
    const size_t capacity = 65536;
    if (bwt_unpacked_trial_buffer_.size() < capacity)
        bwt_unpacked_trial_buffer_.resize(capacity, false);
    bm::encoder trial(bwt_unpacked_trial_buffer_.data(), capacity);
    trial.put_8(bm::set_block_bwt_unpacked);
    bm::bwt_bic_encoder<allocator_type>::encode(trial, transformed, primary, block_positions_);
    size_t selected = comparison_size;
    if (trial.size() < selected &&
        nonbwt_size >= trial.size() + settings_.compression.selection_bwt_min_gain_)
    {
        selected = trial.size();
        enc.set_pos(begin); enc.memcpy(bwt_unpacked_trial_buffer_.data(), selected);
        enc.retain_padding(trial.retained_padding());
    }
    return selected;
}

template<class BV>
unsigned char serializer<BV>::encode_periodic_block(
    const bm::word_t* blk, const bm::bv_sub_survey& sub_stat,
    block_idx_type nb, bm::encoder& enc,
    const bm::periodic_options* override_options, native_block_record* baseline_out,
    const native_block_record* baseline)
{
    const auto& codec = settings_.compression;
    BM_ASSERT(!BM_IS_GAP(blk));
    const bm::periodic_options& options =
        override_options ? *override_options : codec.periodic_options_;
    const auto begin = enc.get_pos();
    size_type stats_before[256], stats_plain[256];
    ::memcpy(stats_before, compression_stat_, sizeof(stats_before));
    unsigned char type = 0;
    if (baseline)
    {
        BM_ASSERT(baseline->size && baseline->data);
        enc.memcpy(baseline->data, baseline->size);
        enc.retain_padding(baseline->padding);
        ::memcpy(compression_stat_, baseline->stats, sizeof(baseline->stats));
    }
    else
    {
        type = encode_block(blk, sub_stat, nb, enc);
    }
    if (type) return type;
    if (baseline_out)
    {
        baseline_out->size = size_t(enc.get_pos() - begin);
        baseline_out->padding = enc.retained_padding();
        ::memcpy(baseline_out->data, begin, baseline_out->size);
        ::memcpy(baseline_out->stats, compression_stat_, sizeof(baseline_out->stats));
    }
    ::memcpy(stats_plain, compression_stat_, sizeof(stats_plain));
    ++periodic_stats_.eligible;
    const size_t plain_size = size_t(enc.get_pos() - begin);
    periodic_stats_.baseline_bytes += plain_size;

    if (!bm::periodic_take_sample(settings_.periodic_vector_index_, unsigned(nb),
                                   options.sample))
        return 0;
    ++periodic_stats_.sampled;
    periodic_stats_.sampled_baseline_bytes += plain_size;

    // Search the sparser polarity; the formula records whether to invert back.
    const unsigned pop = bm::bit_block_count(blk);
    const bool inverted = pop > 32768;
    const unsigned density = bm::periodic_density_bucket(
                                 inverted ? 65536 - pop : pop);
    ++periodic_stats_.sampled_density[density];
    BM_ASSERT(options.order == 1);
    const size_t capacity = size_t(bm::set_block_size) * sizeof(bm::word_t) * 8 + 1024;
    if (xor_trial_buffer_.size() < capacity)
        xor_trial_buffer_.resize(capacity, false);
    if (transform_best_buffer_.size() < capacity)
        transform_best_buffer_.resize(capacity, false);

    size_t payload_size = 0, best_payload = 0, best_size = plain_size;
    bm::periodic_formula_bits bits, best_bits;
    unsigned formula_choice = 0, best_formula_choice = 0;
    bool formula_has_step1 = false, best_has_step1 = false;
    // Each trial encodes the XOR residual and its chain formula as one framed
    // record. The search compares these complete sizes with the native record.
    auto evaluate = [&](const bm::word_t* residual,
                        const auto& groups)
    {
        ::memcpy(compression_stat_, stats_before, sizeof(stats_before));
        bm::encoder trial(xor_trial_buffer_.data(), xor_trial_buffer_.size());
        trial.put_8(bm::set_block_bwt); trial.put_16(0);
        const auto payload = trial.get_pos();
        unsigned char residual_type = encode_block(residual, sub_stat, nb, trial);
        if (residual_type == bm::set_block_azero) trial.put_8(bm::set_block_1zero);
        if (residual_type == bm::set_block_aone) trial.put_8(bm::set_block_1one);
        payload_size = size_t(trial.get_pos() - payload);
        bm::serialization_require(payload_size && payload_size <= 65535);
        const auto tail = trial.get_pos();
        trial.set_pos(xor_trial_buffer_.data() + 1);
        trial.put_16(bm::short_t(payload_size)); trial.set_pos(tail);
        formula_has_step1 = false;
        for (unsigned i = 0; i < groups.size(); ++i)
        {
            if (groups[i].step == 1)
            {
                formula_has_step1 = true;
                break;
            }
        } // for i
        const bool reduced = codec.periodic_step1_start_reduction_ && formula_has_step1;
        const bool first = reduced && codec.periodic_step1_first_start_;
        const bool auto_formula = reduced && codec.periodic_step1_interleaved_ == 4;
        auto emit_formula = [&](unsigned mode)
        {
            trial.set_pos(tail);
            const unsigned char post = mode ?
                bm::set_block_periodic_interleaved_fixed :
                (first ? bm::set_block_periodic_groups_first :
                  (reduced ? bm::set_block_periodic_groups_reduced :
                             bm::set_block_periodic_groups));
            trial.put_8(post);
            auto formula_bits = bm::periodic_write_groups(trial, groups, inverted,
                                    reduced, first, mode);
            BM_ASSERT(trial.size() - payload_size == 4 +
                (formula_bits.header + formula_bits.starts +
                 formula_bits.lengths + formula_bits.padding) / 8);
            return formula_bits;
        };
        // For step-1 chains compare gamma lengths with interleaved endpoints,
        // including word padding; ties retain the first layout.
        if (auto_formula)
        {
            unsigned best_mode = 0, best_words = unsigned(-1);
            bm::periodic_formula_bits best_score;
            for (unsigned mode = 0; mode <= 1; ++mode)
            {
                const auto score = bm::periodic_score_explicit_groups(groups, mode);
                const unsigned words = (score.header + score.starts +
                                        score.lengths + score.padding) / 32;
                if (words < best_words)
                {
                    best_words = words;
                    best_mode = mode;
                    best_score = score;
                }
            }
            bits = emit_formula(best_mode);
            BM_ASSERT(bits.header == best_score.header &&
                      bits.starts == best_score.starts &&
                      bits.lengths == best_score.lengths &&
                      bits.padding == best_score.padding &&
                      trial.size() == payload_size + 4 + 4 * best_words);
            formula_choice = best_mode;
        }
        else
        {
            const unsigned mode = reduced ? codec.periodic_step1_interleaved_ : 0;
            bits = emit_formula(mode);
            formula_choice = mode;
        }
        if (formula_has_step1)
            ++periodic_stats_.order_stats.trial_formula_modes[formula_choice];
        bm::periodic_accumulate_bits(periodic_stats_.order_stats.trial_bits, bits);
        return trial.size();
    };
    auto save = [&](size_t size)
    {
        best_size = size; best_payload = payload_size; best_bits = bits;
        best_formula_choice = formula_choice;
        best_has_step1 = formula_has_step1;
        ::memcpy(transform_best_buffer_.data(), xor_trial_buffer_.data(), size);
    };
    const auto trials_before = periodic_stats_.trials;
    const auto candidates_before = periodic_stats_.raw_candidates;
    const auto positive_before = periodic_stats_.positive_candidates;
    bm::periodic_search_trace trace;
    const auto& groups = bm::periodic_search_order(blk, inverted, plain_size,
                              options, periodic_stats_, evaluate, save, periodic_workspace_, &trace);
    const bool candidates_found = periodic_stats_.raw_candidates != candidates_before;
    periodic_stats_.candidate_blocks += candidates_found;
    periodic_stats_.candidate_density[density] += candidates_found;
    periodic_stats_.positive_blocks += periodic_stats_.positive_candidates != positive_before;
    periodic_stats_.no_candidates += !candidates_found;
    bm::periodic_order_block observation;
    observation.vector = settings_.periodic_vector_index_;
    observation.block = unsigned(nb);
    observation.baseline = unsigned(plain_size); observation.encoded = unsigned(best_size);
    observation.trials = unsigned(periodic_stats_.trials - trials_before);
    observation.groups = unsigned(groups.size());
    observation.popcount = inverted ? 65536 - pop : pop;
    observation.gaps = bm::bit_block_calc_change(blk);
    observation.last_step = trace.last_step;
    observation.stop_reason = trace.stop_reason;
    if (!groups.empty())
    {
        observation.formula_bytes = unsigned(best_size - best_payload);
        observation.residual_bytes = unsigned(best_payload);
    }
    for (const auto& g : groups)
    {
        observation.chains += unsigned(g.chains.size());
        if (g.step <= 64) observation.step_mask |= bm::id64_t(1) << (g.step - 1);
    }
    last_periodic_observation_ = observation;
#if BM_SERIALIZATION_DIAGNOSTICS
    if (periodic_stats_.order_stats.blocks.size() == periodic_stats_.order_stats.blocks.capacity())
        periodic_stats_.order_stats.blocks.reserve(periodic_stats_.order_stats.blocks.capacity() ? periodic_stats_.order_stats.blocks.capacity() * 2 : 64);
    periodic_stats_.order_stats.blocks.push_back(observation);
#endif
    if (!groups.empty())
    {
        enc.set_pos(begin); enc.memcpy(transform_best_buffer_.data(), best_size);
        ++periodic_stats_.accepted;
        periodic_stats_.saved_bytes += plain_size - best_size;
        periodic_stats_.residual_bytes += best_payload;
        periodic_stats_.formula_bytes += best_size - best_payload;
        periodic_stats_.inverted_accepted += inverted;
        auto& ds = periodic_stats_.order_stats;
        bm::periodic_accumulate_bits(ds.selected_bits, best_bits);
        if (best_has_step1)
            ++ds.selected_formula_modes[best_formula_choice];
        ++ds.group_counts[groups.size()]; ds.multi_group += groups.size() > 1;
        unsigned total = 0; bool approximate = false;
        for (const auto& g : groups)
        {
            total += unsigned(g.chains.size());
            periodic_stats_.exceptions_accepted += g.exceptions;
            approximate |= g.max_holes != 0;
            for (const auto& c : g.chains)
                ++ds.selected[bm::periodic_length_bucket(c.length)];
        }
        ++ds.selected_counts[total];
        periodic_stats_.chains_accepted += total;
        periodic_stats_.approximate_accepted += approximate;
        ++periodic_stats_.accepted_density[density];
        ::memcpy(compression_stat_, stats_before, sizeof(stats_before));
        ++compression_stat_[bm::set_block_bwt];
    }
    else // if groups.empty()
    {
        ::memcpy(compression_stat_, stats_plain, sizeof(stats_plain));
    }
    return 0;
   }

template<class BV>
unsigned char serializer<BV>::encode_selected_block(const bm::word_t* blk,
    const bm::bv_sub_survey& sub_stat, block_idx_type nb, bm::encoder& enc,
    bool try_gap, unsigned shared_meta_bits, bool allow_raw_fallback,
    residual_layout* alternate)
{
    const auto& codec = settings_.compression;
    if (!codec.arithmetic_enabled_ || get_compression_level() < 7 || BM_IS_GAP(blk))
    {
        const auto begin = enc.get_pos();
        size_type before[256];
        if (codec.arithmetic_enabled_ && bm::gap_arithmetic_policy::gate(get_compression_level()))
        {
            ::memcpy(before, compression_stat_, sizeof(before));
        }
        const auto type = encode_native_block(blk, sub_stat, nb, enc, try_gap);
        if (!type)
        {
            score_residual_layout(alternate, begin, size_t(enc.get_pos() - begin),
                                  enc.retained_padding(), compression_stat_);
            try_gap_arithmetic(blk, enc, begin, before, shared_meta_bits, alternate);
        }
        return type;
    }
    size_type before[256];
    ::memcpy(before, compression_stat_, sizeof(before));
    const auto begin = enc.get_pos();
    const bool gap_first = get_compression_level() == 10 && codec.selection_enabled_;
    const unsigned char type = encode_native_block(blk, sub_stat, nb, enc, try_gap, gap_first);
    if (type)
    {
        return type;
    }
    if (gap_first)
    {
        // Only the source block gets these trials. Transformed payloads and
        // periodic residuals still use encode_block() without recursion.
        score_residual_layout(alternate, begin, size_t(enc.get_pos() - begin),
                              enc.retained_padding(), compression_stat_);
        try_gap_arithmetic(blk, enc, begin, before, shared_meta_bits, alternate);
        encode_selection_block(blk, sub_stat, nb, enc, begin, before,
                               shared_meta_bits, alternate);
    }
    if (arithmetic_candidate_.size() < 32768)
    {
        arithmetic_candidate_.resize(32768);
    }
    score_residual_layout(alternate, begin, size_t(enc.get_pos() - begin),
                          enc.retained_padding(), compression_stat_);
    size_t best_size = arithmetic_record_size(begin, size_t(enc.get_pos() - begin), enc.retained_padding(), shared_meta_bits);
    // Opcode 107 (bm::set_block_bit_0runs_arithmetic) keeps the native run
    // lengths and arithmetic-codes only the copied words from literal runs.
    if (*begin == bm::set_block_bit_0runs)
    {
        bm::decoder source(begin + 1);
        const unsigned start = source.get_8();
        BM_ASSERT(start <= 1);
        arithmetic_words_.resize(bm::set_block_size);
        arithmetic_runs_.resize(0);
        unsigned word = 0, copied = 0, kind = start;
        // Recover alternating zero and copied-word runs from the native record.
        while (word < bm::set_block_size)
        {
            const unsigned length = source.get_16();
            BM_ASSERT(length && length <= bm::set_block_size - word);
            arithmetic_runs_.push_back(bm::gap_word_t(length));
            if (kind)
            {
                source.get_32(arithmetic_words_.data() + copied, length);
                copied += length;
            }
            word += length;
            kind ^= 1;
        } // while word
        BM_ASSERT(source.get_pos() == enc.get_pos());
        unsigned byte_counts[256] = {};
        for (unsigned i = 0; i < copied; ++i)
        {
            const unsigned value = arithmetic_words_[i];
            for (unsigned shift = 0; shift < 32; shift += 8)
            {
                ++byte_counts[(value >> shift) & 255u];
            } // for shift
        } // for i
        unsigned nibble_counts[16] = {};
        for (unsigned i = 0; i < 256; ++i)
        {
            nibble_counts[i & 15u] += byte_counts[i];
            nibble_counts[i >> 4] += byte_counts[i];
        } // for i
        const unsigned run_bytes = 2 + unsigned(arithmetic_runs_.size()) * 2;
        const auto coding = codec.arithmetic_coding_mode_;
        const unsigned first_mode = coding == bm::arithmetic_coding_mode::byte ? 1u : 0u;
        const unsigned end_mode = coding == bm::arithmetic_coding_mode::nibble ? 1u : 2u;
        // Estimate each allowed alphabet before paying for an actual encode.
        // Both the primary and any alternate shared-metadata layout can admit it.
        for (unsigned mode = first_mode; mode < end_mode; ++mode)
        {
            const unsigned alphabet = mode ? 256 : 16;
            const unsigned symbols = copied * (mode ? 4 : 8);
            const unsigned* histogram = mode ? byte_counts : nibble_counts;
            double ideal = std::lgamma(double(symbols + alphabet)) -
                           std::lgamma(double(alphabet));
            for (unsigned i = 0; i < alphabet; ++i)
            {
                ideal -= std::lgamma(double(histogram[i] + 1));
            } // for i
            ideal /= std::log(2.0);
            // One word of favorable slack keeps near-tie trials eligible.
            const double payload = 19.0 + ideal - 32.0;
            const double estimated_bits = payload > 0.0 ? payload : 0.0;
            const size_t metadata_bits = size_t(run_bytes - 1) * 8;
            const size_t predicted = shared_meta_bits == ~0u ?
                size_t(run_bytes + 4 * std::ceil(estimated_bits / 32.0)) :
                size_t(1 + 4 * std::ceil((double(metadata_bits) + estimated_bits + shared_meta_bits) / 32.0));
            const size_t alternate_prediction = !alternate ? 0 :
                alternate->metadata_bits == ~0u ? predicted :
                size_t(1 + 4 * std::ceil((double(metadata_bits) + estimated_bits +
                    alternate->metadata_bits) / 32.0));
            const bool primary_admitted = predicted < best_size;
            const bool alternate_admitted = alternate &&
                alternate_prediction < alternate->best_size;
            if (!primary_admitted && !alternate_admitted)
            {
                continue;
            }
            bm::encoder candidate(arithmetic_candidate_.data(), arithmetic_candidate_.size());
            candidate.put_8(bm::set_block_bit_0runs_arithmetic);
            candidate.put_8(static_cast<unsigned char>(start));
            for (unsigned i = 0; i < arithmetic_runs_.size(); ++i)
            {
                candidate.put_16(arithmetic_runs_[i]);
            } // for i
            bm::arithmetic_words_encoder::encode(candidate, arithmetic_words_.data(),
                                                  copied, bool(mode), false);
            const size_t candidate_size = arithmetic_record_size(arithmetic_candidate_.data(),
                candidate.size(), candidate.retained_padding(), shared_meta_bits);
            if (alternate_admitted)
            {
                size_type candidate_stats[256];
                ::memcpy(candidate_stats, before, sizeof(candidate_stats));
                ++candidate_stats[bm::set_block_bit_0runs_arithmetic];
                score_residual_layout(alternate, arithmetic_candidate_.data(),
                    candidate.size(), candidate.retained_padding(), candidate_stats);
            }
            if (primary_admitted && candidate_size < best_size)
            {
                best_size = candidate_size;
                enc.set_pos(begin);
                enc.memcpy(arithmetic_candidate_.data(), candidate.size());
                enc.retain_padding(candidate.retained_padding());
                ::memcpy(compression_stat_, before, sizeof(before));
                ++compression_stat_[bm::set_block_bit_0runs_arithmetic];
            }
        } // for mode
    }
    // Level 7 limits opcode 106 to raw fallback, independently of opcode 110.
    if (get_compression_level() != 7 || (allow_raw_fallback && *begin == bm::set_block_bit))
    {
        try_block_arithmetic(blk, nb, enc, begin, best_size, before, shared_meta_bits, alternate);
    }
    if (!gap_first)
    {
        try_gap_arithmetic(blk, enc, begin, before, shared_meta_bits, alternate);
    }
    return 0;
}

template<class BV>
void serializer<BV>::score_residual_layout(residual_layout* layout,
    const unsigned char* data, size_t size, unsigned padding,
    const size_type* stats)
{
    if (!layout)
    {
        return;
    }
    const size_t score = arithmetic_record_size(data, size, padding, layout->metadata_bits);
    if (score < layout->best_size)
    {
        layout->best_size = score;
        auto& enc = *layout->encoder;
        enc.set_pos(layout->begin);
        enc.memcpy(data, size);
        enc.retain_padding(padding);
        ::memcpy(layout->stats, stats, sizeof(layout->stats));
    }
}

template<class BV>
size_t serializer<BV>::arithmetic_record_size(const unsigned char* data,
    size_t size, unsigned padding, unsigned shared_meta_bits)
{
    if (shared_meta_bits == ~0u)
    {
        return size;
    }
    unsigned body_bits;
    // Compatible residual bits share a final word with reference metadata;
    // other encodings require a separately padded metadata stream.
    if (xor_residual_bits(data, size, padding, body_bits))
    {
        return size_t(1 + ((body_bits + shared_meta_bits + 31) / 32) * 4);
    }
    return size + ((shared_meta_bits + 31) / 32) * 4;
}

template<class BV>
void serializer<BV>::try_block_arithmetic(const bm::word_t* blk, block_idx_type nb,
    bm::encoder& enc, unsigned char* begin, size_t& best_size,
    const size_type (&before)[256], unsigned shared_meta_bits, residual_layout* alternate)
{
    const auto coding = settings_.compression.arithmetic_coding_mode_;
    const unsigned first_mode = coding == bm::arithmetic_coding_mode::byte ? 1u : 0u;
    const unsigned end_mode = coding == bm::arithmetic_coding_mode::nibble ? 1u : 2u;
    // Opcode 106 (bm::set_block_arithmetic) encodes the complete BIT block.
    // Compare actual sizes for the allowed nibble and/or byte alphabets.
    for (unsigned mode = first_mode; mode < end_mode; ++mode)
    {
        bm::encoder candidate(arithmetic_candidate_.data(), arithmetic_candidate_.size());
        candidate.put_8(bm::set_block_arithmetic);
        const unsigned payload_bits = bm::arithmetic_block_encoder::encode(candidate, blk, bool(mode));
        const size_t candidate_size = arithmetic_record_size(arithmetic_candidate_.data(), candidate.size(), candidate.retained_padding(), shared_meta_bits);
        if (arithmetic_trial_observer_)
        {
            const arithmetic_trial_observation observation = {
                blk, nb, mode, payload_bits, candidate_size, best_size};
            arithmetic_trial_observer_(arithmetic_trial_context_, observation);
        }
        if (alternate)
        {
            size_type candidate_stats[256];
            ::memcpy(candidate_stats, before, sizeof(candidate_stats));
            ++candidate_stats[bm::set_block_arithmetic];
            score_residual_layout(alternate, arithmetic_candidate_.data(),
                candidate.size(), candidate.retained_padding(), candidate_stats);
        }
        if (candidate_size < best_size)
        {
            best_size = candidate_size;
            enc.set_pos(begin);
            enc.memcpy(arithmetic_candidate_.data(), candidate.size());
            enc.retain_padding(candidate.retained_padding());
            ::memcpy(compression_stat_, before, sizeof(before));
            ++compression_stat_[bm::set_block_arithmetic];
        }
    } // for mode
}

template<class BV>
unsigned char serializer<BV>::encode_native_block(const bm::word_t* blk,
    const bm::bv_sub_survey& sub_stat, block_idx_type nb, bm::encoder& enc,
    bool try_gap, bool defer_transforms)
{
    const auto& codec = settings_.compression;
    const auto begin = enc.get_pos();
    size_type before[256];
    if (try_gap && codec.gap_xor_enabled_ && !BM_IS_GAP(blk))
        ::memcpy(before, compression_stat_, sizeof(before));
    unsigned char type;
    if (defer_transforms || BM_IS_GAP(blk))
    {
        type = encode_block(blk, sub_stat, nb, enc);
    }
    else if (codec.selection_enabled_)
    {
        type = encode_selection_block(blk, sub_stat, nb, enc);
    }
    else if (codec.periodic_enabled_)
    {
        type = encode_periodic_block(blk, sub_stat, nb, enc);
    }
    else if (codec.bwt_enabled_)
    {
        type = encode_bwt_block(blk, sub_stat, nb, enc);
    }
    else
    {
        type = encode_block(blk, sub_stat, nb, enc);
    }
    
    if (type || BM_IS_GAP(blk) || !codec.gap_xor_enabled_ || !try_gap)
        return type;
    
    // XOR products are BIT blocks even when a compact GAP representation is
    // available. Compare that complete candidate for originals and residuals.
    //
    unsigned gc, bc;
    bm::bit_block_change_bc(blk, &gc, &bc);
    if (gc >= bm::gap_max_safe_len)
        return 0;
    bm::gap_word_t gap[8192];
    if (bm::bit_to_gap(gap, blk, 8192))
    {
        size_type chosen[256];
        ::memcpy(chosen, compression_stat_, sizeof(chosen));
        const size_t capacity = size_t(bm::set_block_size)*sizeof(bm::word_t)*8+1024;
        if (gap_candidate_buffer_.size() < capacity)
            gap_candidate_buffer_.resize(capacity, false);
        bm::encoder candidate(gap_candidate_buffer_.data(), capacity);
        ::memcpy(compression_stat_, before, sizeof(before));
        encode_gap_xor_block(gap, candidate);
        if (candidate.size() < size_t(enc.get_pos()-begin))
        {
            enc.set_pos(begin);
            enc.memcpy(gap_candidate_buffer_.data(), candidate.size());
            enc.retain_padding(candidate.retained_padding());
        }
        else ::memcpy(compression_stat_, chosen, sizeof(chosen));
    }
    return 0;
}

template<class BV, class DEC>
void deserializer<BV, DEC>::joint_residual(unsigned op, DEC& dec, bm::bit_in<DEC>& bits,
                        bm::word_t* dst)
{
    // Decode the residual first so the same bit reader can continue into the
    // reference coordinates. A null destination consumes without storing it.
    if (op == bm::set_block_gap_arithmetic)
    {
        bm::gap_arithmetic_decoder::decode(dec, dst, this->gap_arithmetic_workspace_, this->tb_wflags_, &bits);
        return;
    }
    if (op == bm::set_block_arithmetic)
    {
        bm::arithmetic_block_decoder::decode(dec, dst, &bits);
        return;
    }
    if (op == bm::set_block_bit_0runs_arithmetic)
    {
        bm::arithmetic_0runs_decoder::decode(dec, dst, this->arithmetic_word_positions_, &bits);
        return;
    }
    const auto start = dec.get_pos();
    if (dst)
    {
        bm::bit_block_set(dst, 0);
    }
    if (op == bm::set_block_bwt_unpacked)
    {
        bm::bwt_bic_decoder<allocator_type>::decode(dec, dst, *this->bwt_decode_workspace_, &bits);
        return;
    }
    if (op >= bm::set_block_arr_bienc_v3 && op <= bm::set_block_arr_bienc_inv_v3s)
    {
        this->read_bic_arr(dec, dst, op, &bits);
        if (dst && (op == bm::set_block_arr_bienc_inv_v3 ||
                    op == bm::set_block_arr_bienc_inv_v3s))
        {
            bm::bit_invert(dst);
        }
        return;
    }
    if (op == bm::set_block_gap_bienc_v3 || op == bm::set_block_gap_bienc_v3s || op == bm::set_block_gap_egamma_v3)
    {
        bm::gap_word_t head = 0;
        this->read_gap_block(dec, op, gap_temp_block_.data(), head, &bits);
        if (dst)
        {
            bm::gap_convert_to_bitset(dst, gap_temp_block_.data());
        }
        return;
    }
    auto block = dst ? dst : temp_block_;
    switch (op)
    {
    case bm::set_block_bwt:
        this->read_bwt_block(dec, dst);
        break;
    case bm::set_block_gap_xor_framed:
    {
        bm::gap_word_t head = 0;
        this->read_gap_block(dec, op, gap_temp_block_.data(), head);
        bm::gap_convert_to_bitset(block, gap_temp_block_.data());
        break;
    }
    case bm::set_block_1zero:
        break;
    case bm::set_block_1one:
        bm::bit_block_set(block, ~0u);
        break;
    case bm::set_block_bit:
        dec.get_32(block, bm::set_block_size);
        break;
    case bm::set_block_bit_1bit:
        bm::set_bit(block, dec.get_16());
        break;
    case bm::set_block_bit_0runs:
        this->read_0runs_block(dec, block);
        break;
    case bm::set_block_bit_interval:
    {
        unsigned lo = dec.get_16(), hi = dec.get_16();
        bm::serialization_require(lo <= hi && hi < bm::set_block_size);
        dec.get_32(block + lo, hi - lo + 1);
        break;
    }
    case bm::set_block_arrbit:
    case bm::set_block_arrbit_inv:
    {
        unsigned count = dec.get_16();
        for (unsigned i = 0; i < count; ++i)
        {
            bm::set_bit(block, dec.get_16());
        } // for i
        if (op == bm::set_block_arrbit_inv)
        {
            bm::bit_invert(block);
        }
        break;
    }
    default:
        bm::serialization_require(false);
        break;
    } // switch op
    // Byte-oriented decoders may have consumed part of the shared final word;
    // return that tail to the bit reader before reading reference metadata.
    const unsigned tail = unsigned(dec.get_pos() - start) % 4;
    if (tail)
    {
        dec.seek(-int(tail));
        bits.get_bits(8 * tail);
    }
}


template<class BV>
bool serializer<BV>::xor_residual_bits(const unsigned char* residual, size_t size,
                                      unsigned padding, unsigned& count)
{
    BM_ASSERT(size && padding < 32);
    const unsigned op = *residual;
    switch (op)
    {
    case bm::set_block_1zero:
    case bm::set_block_1one:
    case bm::set_block_bit:
    case bm::set_block_bit_1bit:
    case bm::set_block_bit_0runs:
    case bm::set_block_bit_interval:
    case bm::set_block_arrbit:
    case bm::set_block_arrbit_inv:
    case bm::set_block_gap_bienc_v3:
    case bm::set_block_gap_bienc_v3s:
    case bm::set_block_gap_egamma_v3:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_v3s:
    case bm::set_block_arr_bienc_inv_v3s:
    case bm::set_block_bwt:
    case bm::set_block_gap_xor_framed:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        break;
    default:
        return false;
    } // switch op
    count = unsigned(size - 1) * 8;
    if ((op >= bm::set_block_gap_bienc_v3 && op <= bm::set_block_gap_egamma_v3) || op == bm::set_block_bwt_unpacked || op == bm::set_block_arithmetic || op == bm::set_block_bit_0runs_arithmetic || op == bm::set_block_gap_arithmetic)
    {
        count -= padding;
    }
    return true;
}

/// Repack one selected residual and its original metadata into a single bit stream.
/// Whole residual words copy directly. Resume the partial word for gamma and flags.
template<class BV>
bool serializer<BV>::pack_shared_xor_residual(bm::encoder& trial, unsigned char* meta, unsigned meta_bits,
                unsigned char* residual, unsigned char* record)
{
    const unsigned op = *residual;
    unsigned count;
    if (!xor_residual_bits(residual, size_t(trial.get_pos() - residual), trial.retained_padding(), count))
    {
        return false;
    }
    const unsigned meta_bytes = unsigned(residual - meta);
    unsigned char coords[1024];
    bm::serialization_require(meta_bytes <= sizeof(coords));
    ::memcpy(coords, meta, meta_bytes);
    const auto payload = residual + 1;
    const unsigned whole = count / 32 * 4;
    const unsigned tail = count % 32;
    unsigned last = 0;
    if (tail)
    {
        ::memcpy(&last, payload + whole, (tail + 7) / 8);
    }
    // Opcode 103 (bm::set_block_xor_ref_shared) carries one reference;
    // opcode 102 (bm::set_block_xor_parallel_gather) carries one per wave.
    *record = *record == bm::set_block_xor_ref_delta ? bm::set_block_xor_ref_shared : bm::set_block_xor_parallel_gather;
    *meta = static_cast<unsigned char>(op);
    ::memmove(meta + 1, payload, whole);
    trial.set_pos(meta + 1 + whole);
    bm::bit_out<bm::encoder> joint(trial);
    if (tail)
    {
        joint.put_bits(last, tail);
    }
    for (unsigned offset = 0; offset < meta_bits; offset += 32)
    {
        unsigned word;
        ::memcpy(&word, coords + offset / 8, sizeof(word));
        const unsigned n = meta_bits - offset;
        joint.put_bits(word, n < 32 ? n : 32);
    } // for offset
    return true;
}

template<class BV>
void serializer<BV>::encode_gather_block(const bm::word_t* blk,
    const bm::bv_sub_survey& sub_stat, block_idx_type nb, size_type rank,
    unsigned char* begin, const size_type* before, bm::encoder& enc)
{
    const auto& codec = settings_.compression;
    bm::gather_recipe recipe;
    bm::gather_shortlist shortlist;
    shortlist.size = 0;
    const bool cached = rank && sim_model_->gather.is_init() &&
                        (!codec.gather_runner_up_ || sim_model_->runners.is_init());
    if (cached)
    {
        const auto col = rank - 1;
        recipe = sim_model_->gather.get(ref_idx_, col);
        if (!recipe.mask)
        {
            return;
        }
        if (codec.gather_runner_up_)
        {
            shortlist = sim_model_->runners.get(ref_idx_, col);
        }
    }
    gather_window_.init(*ref_vect_, ref_idx_, nb);
    if (!cached)
    {
        bm::search_gather_waves(blk, gather_window_, recipe,
                                codec.gather_runner_up_ ? &shortlist : nullptr);
        if (!recipe.mask)
        {
            return;
        }
    }
    const auto mask = recipe.mask;
    bm::id64_t polarity_masks[3] = {0, recipe.dense, mask ^ recipe.dense};
    auto row_id = [&](unsigned slot) { return ref_vect_->get_row_idx(ref_idx_ + slot + 1); };
    if (!gather_workspace_)
    {
        gather_workspace_ = alloc_.alloc_bit_block(2);
    }
    bm::word_t* residual = gather_workspace_;
    ::memcpy(residual, blk, bm::set_block_size * sizeof(bm::word_t));
    for (unsigned wave = 0; wave < 64; ++wave)
    {
        if ((mask >> wave) & 1)
        {
            const auto* source = gather_window_.block(recipe.slot(wave));
            BM_ASSERT(source);
            const unsigned offset = wave * 32;
            for (unsigned word = offset; word < offset + 32; ++word)
            {
                residual[word] ^= source[word];
            } // for word
        }
    } // for wave
    const auto target_row = ref_vect_->get_row_idx(ref_idx_);
    // Relative row IDs are usable only when every selected row follows the
    // target and each encoded positive distance fits the gamma writer.
    bool relative = codec.gather_deltas_;
    for (unsigned wave = 0; relative && wave < 64; ++wave)
    {
        if (((mask >> wave) & 1) && row_id(recipe.slot(wave)) <= target_row)
            relative = false;
    } // for wave
    // The gamma writer accepts a positive 32-bit value. Wider external row
    // IDs can still participate when their relative distances fit.
    for (unsigned wave = 0; wave < 64; ++wave)
    {
        if (!((mask >> wave) & 1)) continue;
        const size_type row = row_id(recipe.slot(wave));
        if (relative ? row - target_row > ~0u : row >= ~0u)
            return;
    } // for wave
    const size_t capacity = size_t(bm::set_block_size) * sizeof(bm::word_t) * 8 + 1024;
    if (ref_xor_trial_buffer_.size() < capacity)
        ref_xor_trial_buffer_.resize(capacity, false);
    size_type winner_stats[256];
    ::memcpy(winner_stats, compression_stat_, sizeof(winner_stats));
    size_t best_size = size_t(enc.get_pos() - begin);
    // Both polarity rules partition the selected waves. An empty partition
    // leaves the original residual intact, with one extra flag per wave.
    const bool reuse_unmodified = !polarity_masks[1] || !polarity_masks[2];
    if (reuse_unmodified && residual_layout_buffer_.size() < capacity)
    {
        residual_layout_buffer_.resize(capacity);
    }
    unsigned char* alternate_begin = reuse_unmodified ?
        residual_layout_buffer_.data() : ref_xor_trial_buffer_.data();
    bm::encoder alternate_encoder(alternate_begin, capacity);
    residual_layout alternate = {};
    alternate.begin = alternate_begin;
    alternate.encoder = &alternate_encoder;
    alternate.best_size = size_t(-1);
    // Three complete records compete. Current polarity has priority on ties.
    unsigned winning_polarity = 0;
    for (unsigned attempt = 0; attempt < (shortlist.size ? 4u : 3u); ++attempt)
    {
        bm::word_t* trial_block = residual + bm::set_block_size;
        ::memcpy(trial_block, residual, bm::set_block_size * sizeof(bm::word_t));
        const bool substitute = attempt == 3;
        const unsigned polarity = substitute ? winning_polarity : attempt;
        // Optionally test one runner-up wave in the winning gather recipe;
        // its estimated gain includes both residual and row-ID coding costs.
        if (substitute)
        {
            if (*begin != bm::set_block_xor_parallel_gather)
                break;
            unsigned pick = shortlist.size;
            double best_estimate = 0;
            for (unsigned j = 0; j < shortlist.size; ++j)
            {
                const auto& alt = shortlist.entries[j];
                const size_type row = row_id(alt.row);
                if (relative ? (row <= target_row || row - target_row > ~0u) : row >= ~0u)
                    continue;
                const size_type old = row_id(recipe.slot(alt.wave));
                const unsigned old_code = unsigned(relative ? old - target_row : old + 1);
                const unsigned new_code = unsigned(relative ? row - target_row : row + 1);
                const int gamma_delta = 2 * (int(bm::bit_scan_reverse(new_code)) -
                                             int(bm::bit_scan_reverse(old_code)));
                const double estimate = alt.residual_delta + gamma_delta;
                if (pick == shortlist.size || estimate < best_estimate)
                {
                    pick = j;
                    best_estimate = estimate;
                }
            } // for j
            if (pick == shortlist.size)
                break;
            const auto& alt = shortlist.entries[pick];
            recipe.set_slot(alt.wave, alt.row);
            const unsigned offset = alt.wave * 32;
            const bm::word_t* source = gather_window_.block(alt.row);
            for (unsigned word = offset; word < offset + 32; ++word)
            {
                trial_block[word] = blk[word] ^ source[word];
            } // for word
        }
        const bm::id64_t inverted = polarity_masks[polarity];
        for (unsigned wave = 0; wave < 64; ++wave)
        {
            if (!((inverted >> wave) & 1))
            {
                continue;
            }
            for (unsigned word = 0; word < 32; ++word)
            {
                trial_block[wave * 32 + word] = ~trial_block[wave * 32 + word];
            } // for word
        } // for wave
        bm::encoder trial(ref_xor_trial_buffer_.data(), capacity);
        trial.put_8(bm::set_block_xor_gather);
        trial.put_8(static_cast<unsigned char>((polarity != 0) | (relative ? 2 : 0)));
        trial.put_h64(mask);
        auto meta = trial.get_pos();
        unsigned meta_bits;
        {
            bm::bit_out<bm::encoder> bits(trial);
            for (unsigned wave = 0; wave < 64; ++wave)
            {
                if (!((mask >> wave) & 1)) continue;
                const size_type row = row_id(recipe.slot(wave));
                bits.gamma(relative ? unsigned(row - target_row) : unsigned(row + 1));
                if (polarity) bits.put_bit(unsigned((inverted >> wave) & 1));
            } // for wave
            meta_bits = unsigned(trial.get_pos() - meta) * 8 + bits.pending_bits();
        }
        auto residual_start = trial.get_pos();
        ::memcpy(compression_stat_, before, sizeof(winner_stats));
        ++compression_stat_[bm::set_block_xor_gather];
        if (!substitute && polarity && !inverted)
        {
            BM_ASSERT(reuse_unmodified && alternate_encoder.size());
            BM_ASSERT(alternate.metadata_bits == (codec.joint_wire_ ? meta_bits : ~0u));
            trial.memcpy(alternate_begin, alternate_encoder.size());
            trial.retain_padding(alternate_encoder.retained_padding());
            ::memcpy(compression_stat_, alternate.stats, sizeof(alternate.stats));
        }
        else
        {
            residual_layout* alternate_layout = !substitute && !polarity && reuse_unmodified ?
                &alternate : nullptr;
            if (alternate_layout)
            {
                alternate.metadata_bits = codec.joint_wire_ ?
                    meta_bits + bm::word_bitcount64(mask) : ~0u;
            }
            const auto type = encode_selected_block(trial_block, sub_stat, nb,
                trial, true, codec.joint_wire_ ? meta_bits : ~0u, true, alternate_layout);
            if (type == bm::set_block_azero || type == bm::set_block_aone)
            {
                trial.put_8(type == bm::set_block_azero ?
                    bm::set_block_1zero : bm::set_block_1one);
                score_residual_layout(alternate_layout, residual_start,
                    size_t(trial.get_pos() - residual_start),
                    trial.retained_padding(), compression_stat_);
            }
        }
        // If supported by the residual codec, share its final word with the
        // row IDs and polarity flags before comparing complete record sizes.
        if (codec.joint_wire_ && pack_shared_xor_residual(trial, meta, meta_bits,
                                            residual_start, ref_xor_trial_buffer_.data()))
        {
            --compression_stat_[bm::set_block_xor_gather];
            ++compression_stat_[bm::set_block_xor_parallel_gather];
        }
        if (trial.size() < best_size)
        {

            winning_polarity = polarity;
            enc.set_pos(begin);
            enc.memcpy(ref_xor_trial_buffer_.data(), trial.size());
            best_size = trial.size();
            ::memcpy(winner_stats, compression_stat_, sizeof(winner_stats));
        }
    } // for attempt
    ::memcpy(compression_stat_, winner_stats, sizeof(winner_stats));
}

template<class BV>
void serializer<BV>::encode_xor_block(const bm::word_t* blk,
                        const bm::bv_sub_survey& sub_stat, block_idx_type nb,
                        const block_match_chain_type& mchain, bm::encoder& enc)
{
    const auto& codec = settings_.compression;
    // The ordinary encoding is the safe baseline. Never write an expanded
    // XOR trial into the caller's calc_stat()-sized destination buffer.
    const size_t trial_capacity =
        size_t(bm::set_block_size) * sizeof(bm::word_t) * 8 + 1024;
    if (ref_xor_trial_buffer_.size() < trial_capacity)
        ref_xor_trial_buffer_.resize(trial_capacity, false);
    size_type stats_before[256], stats_plain[256];
    ::memcpy(stats_before, compression_stat_, sizeof(stats_before));
    const auto plain_begin = enc.get_pos();
    auto encode_single = [this, &sub_stat, nb](const bm::word_t* block,
                                              bm::encoder& dst, unsigned meta_bits = ~0u,
                                              residual_layout* alternate = nullptr)
    {
        const auto begin = dst.get_pos();
        const unsigned char type = encode_selected_block(block, sub_stat, nb, dst, true, meta_bits, false, alternate);
        // A residual is exactly one block, never a run of source blocks.
        if (type == bm::set_block_azero)
            dst.put_8(bm::set_block_1zero);
        else if (type == bm::set_block_aone)
            dst.put_8(bm::set_block_1one);
        if (type)
        {
            score_residual_layout(alternate, begin, size_t(dst.get_pos() - begin),
                                  dst.retained_padding(), compression_stat_);
        }
    };
    encode_single(blk, enc);
    const size_t plain_size = size_t(enc.get_pos() - plain_begin);
    ::memcpy(stats_plain, compression_stat_, sizeof(stats_plain));
    ::memcpy(compression_stat_, stats_before, sizeof(stats_before));

    size_t best_size = plain_size;
    const size_type model_rank = sim_model_->four_candidates ?
        sim_model_->bv_blocks.count_range(0, nb) - 1 : 0;
    size_t incumbent_size = plain_size;
    const unsigned trials = sim_model_->four_candidates ? 4 : 1;
    // Try the similarity model's incumbent first, followed by its optional
    // alternatives. Each recipe includes reference metadata and a residual.
    for (unsigned candidate_idx = 0; candidate_idx < trials; ++candidate_idx)
    {
        const block_match_chain_type& recipe = candidate_idx ?
            sim_model_->alternatives[candidate_idx - 1].get(ref_idx_, model_rank) : mchain;
        if (!recipe.chain_size)
        {
            continue;
        }
        if (candidate_idx)
        {
            ++xor_trial_stats_.alternatives;
        }
        ::memcpy(compression_stat_, stats_before, sizeof(stats_before));
        bm::encoder trial(ref_xor_trial_buffer_.data(), ref_xor_trial_buffer_.size());
        BM_ASSERT(recipe.chain_size);
        if (residual_layout_buffer_.size() < trial_capacity)
            residual_layout_buffer_.resize(trial_capacity);
        bm::encoder alternate_encoder(residual_layout_buffer_.data(), trial_capacity);
        residual_layout alternate = {};
        alternate.begin = residual_layout_buffer_.data();
        alternate.encoder = &alternate_encoder;
        alternate.best_size = size_t(-1);
        const auto source_plane = ref_vect_->get_row_idx(recipe.ref_idx[0]);
        const auto target_plane = ref_vect_->get_row_idx(ref_idx_);
        const bool reuse_residual = codec.single_delta_trials_ && recipe.chain_size == 1 &&
            recipe.match != bm::e_xor_match_EQ && source_plane > target_plane &&
            source_plane - target_plane <= ~0u && recipe.xor_d64[0];
        alternate.metadata_bits = codec.joint_wire_ && reuse_residual ?
            2 * bm::bit_scan_reverse(unsigned(source_plane - target_plane)) + 2 : ~0u;
        unsigned legacy_parent = 0;
        size_t reference_bytes = 5;
        if (recipe.match == e_xor_match_EQ)
        {
            BM_ASSERT(recipe.chain_size == 1);
            const size_type ridx = ref_vect_->get_row_idx(recipe.ref_idx[0]);
            trial.put_8(bm::set_block_ref_eq);
            trial.put_32(unsigned(ridx));
            compression_stat_[bm::set_block_ref_eq]++;
        }
        else
        {
            BM_ASSERT(recipe.match == e_xor_match_GC ||
                      recipe.match == e_xor_match_BC ||
                      recipe.match == e_xor_match_iBC);
            unsigned i0, j0;
            bm::get_block_coord(nb, i0, j0);
            xor_tmp_product(blk, recipe, i0, j0);
            if (recipe.chain_size == 1)
            {
                const size_type ridx = ref_vect_->get_row_idx(recipe.ref_idx[0]);
                const bm::id64_t d64 = recipe.xor_d64[0];
                if (d64 == ~0ull)
                    trial.put_8_16_32(unsigned(ridx), bm::set_block_xor_ref8_um,
                                     bm::set_block_xor_ref16_um,
                                     bm::set_block_xor_ref32_um);
                else if (codec.xor_ref8_h64_ && ridx < 256 &&
                         bm::word_bitcount(bm::compute_h64_mask(d64)) < 7)
                {
                    trial.put_8(bm::set_block_xor_ref8_h64);
                    trial.put_8(static_cast<unsigned char>(ridx));
                    trial.put_h64(d64);
                }
                else
                {
                    trial.put_8_16_32(unsigned(ridx), bm::set_block_xor_ref8,
                                     bm::set_block_xor_ref16,
                                     bm::set_block_xor_ref32);
                    trial.put_64(d64);
                }
                compression_stat_[ref_xor_trial_buffer_.data()[0]]++;
            }
            else
                encode_xor_match_chain(trial, recipe);
            legacy_parent = ref_xor_trial_buffer_.data()[0];
            reference_bytes = trial.size();
            encode_single(xor_tmp_block_, trial, ~0u, reuse_residual ? &alternate : nullptr);
        }
        if (xor_trial_observer_)
        {
            const xor_trial_observation observation = {
                recipe.match == bm::e_xor_match_EQ ? nullptr : xor_tmp_block_,
                ref_vect_->get_row_idx(ref_idx_), nb, candidate_idx,
                recipe.chain_size, reference_bytes, trial.size(), plain_size,
                recipe.match == bm::e_xor_match_EQ ? 0u :
                    unsigned(ref_xor_trial_buffer_.data()[reference_bytes]),
                unsigned(ref_xor_trial_buffer_.data()[0]),
                recipe.chain_size == 1 && recipe.match != bm::e_xor_match_EQ
                    ? recipe.xor_d64[0] : 0};
            xor_trial_observer_(xor_trial_context_, observation);
        }
        // Include all reference/mask/chain bytes. Ties preserve the ordinary
        // block or the previously selected recipe (incumbent first).
        if (trial.size() < best_size)
        {

            enc.set_pos(plain_begin);
            enc.memcpy(ref_xor_trial_buffer_.data(), trial.size());
            best_size = trial.size();
            ::memcpy(stats_plain, compression_stat_, sizeof(stats_plain));
        }
        else
        {
            ::memcpy(compression_stat_, stats_plain, sizeof(stats_plain));
        }
        // For one later reference, also try positive row-distance metadata and
        // the configured polarity variants against the current complete winner.
        if (codec.single_delta_trials_ && recipe.chain_size == 1 &&
            recipe.match != bm::e_xor_match_EQ)
        {
            const auto source = ref_vect_->get_row_idx(recipe.ref_idx[0]);
            const auto target = ref_vect_->get_row_idx(ref_idx_);
            const auto mask = recipe.xor_d64[0];
            if (source > target && source - target <= ~0u && mask)
            {
                for (unsigned inverse = 0; inverse < codec.single_delta_trials_; ++inverse)
                {
                    trial.set_pos(ref_xor_trial_buffer_.data());
                    trial.put_8(bm::set_block_xor_ref_delta);
                    trial.put_h64(mask);
                    auto meta = trial.get_pos();
                    unsigned meta_bits;
                    {
                        bm::bit_out<bm::encoder> bits(trial);
                        bits.gamma(unsigned(source - target));
                        bits.put_bit(inverse);
                        meta_bits = unsigned(trial.get_pos() - meta) * 8 + bits.pending_bits();
                    }
                    auto residual_start = trial.get_pos();
                    if (inverse)
                    {
                        for (unsigned wave = 0; wave < 64; ++wave)
                        {
                            if ((mask >> wave) & 1)
                            {
                                for (unsigned word = 0; word < 32; ++word)
                                {
                                    xor_tmp_block_[wave * 32 + word] ^= ~0u;
                                } // for word
                            }
                        } // for wave
                    }
                    ::memcpy(compression_stat_, stats_before, sizeof(stats_before));
                    ++compression_stat_[bm::set_block_xor_ref_delta];
                    if (!inverse && reuse_residual && alternate_encoder.size())
                    {
                        BM_ASSERT(alternate.metadata_bits == (codec.joint_wire_ ? meta_bits : ~0u));
                        ::memcpy(compression_stat_, alternate.stats, sizeof(alternate.stats));
                        --compression_stat_[legacy_parent];
                        // Replace the legacy parent counter with the delta parent.
                        ++compression_stat_[bm::set_block_xor_ref_delta];
                        trial.memcpy(residual_layout_buffer_.data(), alternate_encoder.size());
                        trial.retain_padding(alternate_encoder.retained_padding());
                    }
                    else
                    {
                        encode_single(xor_tmp_block_, trial, codec.joint_wire_ ? meta_bits : ~0u);
                    }
                    if (codec.joint_wire_ && pack_shared_xor_residual(trial, meta, meta_bits,
                                                        residual_start, ref_xor_trial_buffer_.data()))
                    {
                        --compression_stat_[bm::set_block_xor_ref_delta];
                        ++compression_stat_[bm::set_block_xor_ref_shared];
                    }
                    if (trial.size() < best_size)
                    {

                        enc.set_pos(plain_begin);
                        enc.memcpy(ref_xor_trial_buffer_.data(), trial.size());
                        best_size = trial.size();
                        ::memcpy(stats_plain, compression_stat_, sizeof(stats_plain));
                    }
                } // for inverse
            }
        }
        if (!candidate_idx)
        {
            incumbent_size = best_size;
        }
    } // for candidate_idx
    if (get_compression_level() == 7 && codec.arithmetic_enabled_ &&
        *plain_begin == bm::set_block_bit)
    {
        ::memcpy(compression_stat_, stats_plain, sizeof(stats_plain));
        try_block_arithmetic(blk, nb, enc, plain_begin, best_size, stats_before, ~0u);
        ::memcpy(stats_plain, compression_stat_, sizeof(stats_plain));
    }
    if (sim_model_->four_candidates)
    {
        ++xor_trial_stats_.blocks;
        if (best_size < incumbent_size)
        {
            ++xor_trial_stats_.changed;
            xor_trial_stats_.saved_bytes += incumbent_size - best_size;
        }
    }
    ::memcpy(compression_stat_, stats_plain, sizeof(stats_plain));
}

template<class BV>
const unsigned char* serializer<BV>::large_sblock_candidate(
    const BV& bv, unsigned sb, unsigned count, size_t& bytes)
{
    const auto& codec = settings_.compression;
    const unsigned span = bm::set_sub_total_bits - unsigned(sb == bm::set_top_array_size - 1);
    const unsigned zeros = span - count;
    const bool inverse = count > span / 2 && zeros <= codec.sblock_large_inverse_limit_;
    const bool large = inverse || (count >= bm::sblock_large_format::minimum &&
                                   count <= bm::sblock_large_format::maximum);
    const bool selective = get_compression_level() >= 8 && codec.sblock_selective_enabled_ &&
                           count > bm::gap_max_bits / 2 && count < span;
    if (!large && !selective)
    {
        return nullptr;
    }
    auto& workspace = large_sblock_scratch();
    const size_t selective_bytes = selective ? workspace.encode_selective(bv, sb) : 0;
    const unsigned listed = inverse ? zeros : count;
    if (large)
    {
        workspace.collect_positions(bv, sb, listed, inverse, nullptr);
    }
    auto& values = workspace.values;
    auto& transformed = workspace.transformed;
    auto& trial = workspace.trial;
    bytes = size_t(-1);
    const unsigned char* best_record = nullptr;
    // The legacy inverse tail cannot represent distance 2^24
    // from position zero and reserves the 24-bit all-ones value.
    const bool tail_overflow = inverse &&
        ((listed == 1 && values[0] <= 1) ||
         (listed == 2 && !values[0] && values[1] <= 65536));
    if (large && !tail_overflow)
    {
        trial.resize(size_t(listed) * sizeof(unsigned) + 1024);
        bm::encoder encoded(trial.data(), trial.size());
        encoded.put_8(bm::set_sblock_bienc_large);
        workspace.encode_positions(encoded, sb, inverse, false);
        bytes = encoded.size();
        best_record = trial.data();
    }

    // The FULL map is part of opcode 109 (bm::set_sblock_bienc_wave_hierarchical) when
    // wave selection is enabled by the active policy.
    if (large && codec.sblock_wave_enabled_ && codec.wave_experiment_ && !inverse)
    {
        auto& full = workspace.full_blocks;
        full.clear();
        const auto& blocks = bv.get_blocks_manager();
        for (unsigned block = 0; block < bm::set_sub_array_size; ++block)
        {
            if (IS_FULL_BLOCK(blocks.get_block_ptr(sb, block)))
            {
                full.push_back(block);
            }
        } // for block
        if (!full.empty())
        {
            transformed.clear();
            unsigned full_index = 0;
            for (unsigned position : values)
            {
                const unsigned block = position >> bm::set_block_shift;
                while (full_index < full.size() && full[full_index] < block)
                {
                    ++full_index;
                }
                if (full_index == full.size() || full[full_index] != block)
                {
                    transformed.push_back(position);
                }
            } // for position
            const unsigned residual_count = unsigned(transformed.size());
            bm::serialization_require(
                listed == residual_count + unsigned(full.size()) * bm::gap_max_bits);
            if (residual_count >= 2 && residual_count <= 131071)
            {
                auto& model = hier_model_;
                model.build(transformed.data(), residual_count);
                for (unsigned block : full)
                {
                    model.full_blocks.push_back(block);
                } // for block
                unsigned best_width = 0, best_mode = 0;
                size_t best_wave_bytes = bytes;
                for (unsigned width = 0; width < 6; ++width)
                {
                    model.wave.wave_size = 128u << width;
                    model.wave.wave_count = unsigned(model.blocks.size()) *
                        bm::gap_max_bits / model.wave.wave_size;
                    bm::sblock_wave_record wave_record;
                    model.wave.prepare(model.source.data(), residual_count,
                                       wave_record, true);
                    model.pairs();
                    for (unsigned mode = 0; mode < 4; ++mode)
                    {
                        if (mode == 3 && !model.entries)
                        {
                            continue;
                        }
                        bm::sblock_wave_bit_counter counter;
                        model.encode(counter, sb, width, mode);
                        const size_t candidate = 1 +
                            size_t(4 * ((counter.bits + 31) / 32));
                        if (candidate < best_wave_bytes)
                        {
                            best_wave_bytes = candidate;
                            best_width = width;
                            best_mode = mode;
                        }
                    } // for mode
                } // for width
                if (best_wave_bytes < bytes)
                {
                    auto& wave_trial = workspace.wave_trial;
                    wave_trial.resize(best_wave_bytes + 1);
                    bm::encoder wave_encoded(wave_trial.data(), wave_trial.size());
                    wave_encoded.put_8(bm::set_sblock_bienc_wave_hierarchical);
                    model.wave.wave_size = 128u << best_width;
                    model.wave.wave_count = unsigned(model.blocks.size()) *
                        bm::gap_max_bits / model.wave.wave_size;
                    bm::sblock_wave_record wave_record;
                    model.wave.prepare(model.source.data(), residual_count,
                                       wave_record, true);
                    model.pairs();
                    {
                        bit_out_type bits(wave_encoded);
                        model.encode(bits, sb, best_width, best_mode);
                    }
                    bm::serialization_require(wave_encoded.size() == best_wave_bytes);
                    bytes = best_wave_bytes;
                    best_record = wave_trial.data();
                }
            }
        }
    }
    if (selective_bytes && selective_bytes < bytes)
    {
        bytes = selective_bytes;
        best_record = workspace.selective_trial.data();
    }
    return best_record;
}

/** \brief Replace an eligible span only when the complete records save bytes.
    \ingroup bvserial
    @internal
    Compares high-count BIC (98, bm::set_sblock_bienc_large), hierarchical
    waves (109, bm::set_sblock_bienc_wave_hierarchical) and selective BIC
    (111, bm::set_sblock_bienc_selective) with the existing span.
    \tparam BV Application bvector type, including its allocator.
    \param bv Source bvector used to enumerate candidate positions.
    \param baseline Ordinary serialized stream, retained as the exact fallback.
    \param selected Receives the selected stream, no larger than baseline.
    \note Uses the serializer's retained workspace. The caller excludes
        reference XOR, bookmarks and destructive serialization.
*/
template<class BV>
inline
void serializer<BV>::select_large_sblocks(const BV& bv, buffer& baseline,
                                          buffer& selected)
{
    const auto& codec = settings_.compression;
    // encoder::memcpy requires a spare byte even when the unchanged baseline
    // exactly fills the output. Trim the workspace to the actual record below.
    selected.resize(baseline.size() + 1, false);
    const bool selective = get_compression_level() >= 8 && codec.sblock_selective_enabled_;
    const unsigned minimum = selective ? bm::gap_max_bits / 2 + 1 :
                                         bm::sblock_large_format::minimum;
    if (bv.count() < minimum ||
        (baseline.data()[0] & bm::BM_HM_ID_LIST))
    {
        ::memcpy(selected.data(), baseline.data(), baseline.size());
        selected.resize(baseline.size());
        return;
    }
    auto& workspace = large_sblock_scratch();
    auto& index = workspace.index;
    auto& starts = workspace.starts;
    auto& reader = workspace.reader;
    auto& scratch = workspace.scratch;
    index.clear();
    starts.clear();
    reader.reset();
    scratch.clear();
    reader.set_deserialization_index_construct(&index);
    reader.set_record_block_starts(&starts);
    const size_t consumed = reader.deserialize(scratch, baseline.data());
    // Legacy memory traversal stops at the address-space end before END.
    if (consumed + 1 == baseline.size() && baseline.data()[consumed] == bm::set_block_end)
    {
        index.add_marker_offset(consumed);
        starts.push_back(bm::set_total_blocks);
    }
    else
    {
        bm::serialization_require(consumed == baseline.size());
    }
    bm::serialization_require(index.size() == starts.size());
    auto& offsets = workspace.offsets;
    offsets.clear();
    offsets.reserve(starts.size() + 1);
    size_t cursor = 0, idx = 0, next;
    while (index.find_next_marker_offset(cursor, idx, next))
    {
        offsets.push_back(next);
        cursor = next;
    }
    bm::serialization_require(offsets.size() == starts.size() && !offsets.empty());
    offsets.push_back(baseline.size());
    bm::encoder output(selected.data(), selected.size());
    output.memcpy(baseline.data(), offsets[0]);
    unsigned char tail[16];
    block_idx_type previous_sb = block_idx_type(-1);
    bool changed = false;
    for (size_t i = 0; i < starts.size();)
    {
        unsigned code = baseline.data()[offsets[i]];
        if (code == bm::set_block_end || code == bm::set_block_azero || code == bm::set_block_aone)
        {
            output.memcpy(baseline.data() + offsets[i], baseline.size() - offsets[i]);
            break;
        }
        block_idx_type sb = starts[i] / bm::set_sub_array_size;
        const block_idx_type end = (sb + 1) * bm::set_sub_array_size;
        const typename BV::size_type first =
            typename BV::size_type(sb) * bm::set_sub_total_bits;
        // The final superblock includes the reserved id_max sentinel in its
        // geometric extent. Use only valid bit positions for counting too.
        const auto last = bm::min_value(
            typename BV::size_type(first + bm::set_sub_total_bits - 1),
            typename BV::size_type(bm::id_max - 1));
        unsigned count = 0;
        if (sb != previous_sb)
        {
            previous_sb = sb;
            count = unsigned(bv.count_range(first, last));
        }
        size_t best_record_bytes = 0;
        const auto* best_record =
            large_sblock_candidate(bv, unsigned(sb), count, best_record_bytes);
        if (best_record)
        {
            // A preceding full run may already own leading set bits in this
            // group. Leave such shared records intact in this first experiment.
            if (bm::id64_t(*bv.get_enumerator(first)) >=
                bm::id64_t(starts[i]) * bm::gap_max_bits)
            {
                size_t j = i;
                while (j < starts.size() && starts[j] < end)
                {
                    unsigned c = baseline.data()[offsets[j]];
                    if (c == bm::set_block_end || c == bm::set_block_azero || c == bm::set_block_aone)
                    {
                        break;
                    }
                    ++j;
                }
                if (j > i)
                {
                    bm::encoder tail_enc(tail, sizeof(tail));
                    if (j < starts.size() && starts[j] > end)
                    {
                        unsigned c = baseline.data()[offsets[j - 1]];
                        bool ones = c == bm::set_block_1one || c == bm::set_block_8one ||
                                    c == bm::set_block_16one || c == bm::set_block_32one ||
                                    c == bm::set_block_64one;
                        bool zero_run = c >= 128 || c == bm::set_block_1zero ||
                                        c == bm::set_block_8zero || c == bm::set_block_16zero ||
                                        c == bm::set_block_32zero || c == bm::set_block_64zero;
                        bm::serialization_require(ones || zero_run);
                        write_run(tail_enc, starts[j] - end, ones);
                    }
                    const size_t old_bytes = offsets[j] - offsets[i];
                    const size_t new_bytes = best_record_bytes + tail_enc.size();
                    if (new_bytes < old_bytes)
                    {
                        output.memcpy(best_record, best_record_bytes);
                        output.memcpy(tail, tail_enc.size());
                        changed = true;
                        for (size_t k = i; k < j; ++k)
                        {
                            unsigned c = baseline.data()[offsets[k]];
                            if (compression_stat_[c])
                            {
                                --compression_stat_[c];
                            }
                        } // for k
                        ++compression_stat_[*best_record];
                        if (end == bm::set_total_blocks && j < starts.size() &&
                            (baseline.data()[offsets[j]] == bm::set_block_azero ||
                             baseline.data()[offsets[j]] == bm::set_block_end))
                        {
                            output.put_8(bm::set_block_end);
                            i = starts.size();
                            continue;
                        }
                        i = j;
                        continue;
                    }
                }
            }
        }
        output.memcpy(baseline.data() + offsets[i], offsets[i + 1] - offsets[i]);
        ++i;
    } // for i
    selected.resize(output.size());
    if (changed)
    {
        selected.data()[0] |= bm::BM_HM_SPARSE;
    }
    bm::serialization_require(selected.size() <= baseline.size());
}

template<class BV>
size_t serializer<BV>::serialize_chunk(const BV& bv)
{
    using kind = chunk_type::chunk_type;
    const bool data = chunk_.type == kind::superblock;
    // Ordinary codecs may temporarily exceed the final record size. Allow
    // the entire sparse BIC trial plus padding before committing any bytes.
    const size_t extra = data ? sparse_trial_capacity : 0;
    chunk_buffer_.resize(chunk_.max_serialize_mem + extra, false);
    bm::memory_serialization_encoder out(chunk_buffer_.data(), chunk_buffer_.size());
    auto& enc = out.get_encoder();
    if (chunk_.is_first())
    {
        encode_header(bv, enc);
    }
    const block_idx_type length = block_idx_type(chunk_.sb_count) * bm::set_sub_array_size;
    if (!data)
    {
        if (chunk_.last && chunk_.type == kind::zero_run)
        {
            enc.put_8(bm::set_block_azero);
        }
        else
        {
            write_run(enc, length, chunk_.type == kind::full_run);
            if (chunk_.last)
            {
                enc.put_8(bm::set_block_end);
            }
        }
        return enc.size();
    }

    const auto* root = bv.get_blocks_manager().get_topblock(chunk_.sb_from);
    bm::serialization_require(IS_VALID_ADDR(reinterpret_cast<const bm::word_t*>(root)));
    const block_idx_type from = block_idx_type(chunk_.sb_from) * bm::set_sub_array_size;
    const bool select = use_large_sblocks();
    size_type stats_before[256];
    if (select)
    {
        ::memcpy(stats_before, compression_stat_, sizeof(stats_before));
    }
    bm::bv_sub_survey survey;
    unsigned char* body = enc.get_pos();
    bm::serialization_require(serialize_blocks(bv, out, from, from + length, survey));
    if (select)
    {
        // The entire group is ours. No index or reconstruction of crossing
        // runs is needed. The final terminator costs one byte on either path.
        size_t bytes = 0;
        const auto* record =
            large_sblock_candidate(bv, chunk_.sb_from, unsigned(survey.bv_count), bytes);
        if (record && bytes + unsigned(chunk_.last) < size_t(enc.get_pos() - body))
        {
            enc.set_pos(body);
            enc.memcpy(record, bytes);
            if (chunk_.last)
            {
                enc.put_8(bm::set_block_end);
            }
            ::memcpy(compression_stat_, stats_before, sizeof(stats_before));
            ++compression_stat_[*record];
        }
    }
    return enc.size();
}

template<class BV>
template<class OUT>
bool serializer<BV>::serialize_to(const BV& bv, OUT& out)
{
    BM_ASSERT(temp_block_);
    if (use_large_sblocks())
    {
        bm::serialization_require(get_compression_level() >= 5);
    }
    if (chunk_.sb_count)
    {
        bm::serialization_require(!free_ && !optimize_);
        if (settings_.allow_stat_reset_)
        {
            reset_compression_stats();
        }
        const size_t bytes = serialize_chunk(bv);
        bm::serialization_require(bytes && bytes < chunk_.max_serialize_mem);
        if (!out.reserve(output_buffer_, bytes + 1))
        {
            return false;
        }
        out.get_encoder().memcpy(chunk_buffer_.data(), bytes);
        return out.flush();
    }
    if (use_large_sblocks())
    {
        auto& scratch = large_sblock_scratch();
        auto& baseline = scratch.baseline;
        auto& selected = scratch.selected;
        /** @internal Restore large-group selection after the baseline trial. */
        struct restore_flag
        {
            bool& flag; ///< Enabled option temporarily disabled for recursion.
            /// Re-enable selection even when the baseline encoder throws.
            ~restore_flag() { flag = true; }
        } guard{settings_.compression.sblock_large_enabled_};
        settings_.compression.sblock_large_enabled_ = false;
        serialize(bv,baseline);
        select_large_sblocks(bv,baseline,selected);
        // encoder::memcpy requires a spare byte. In particular, a stream
        // workspace grown to exactly selected.size() cannot accept this copy.
        if (!out.reserve(output_buffer_,selected.size()+1)) return false;
        out.get_encoder().memcpy(selected.data(),selected.size());
        return out.flush();
    }
    if (settings_.allow_stat_reset_)
    {
        reset_compression_stats();
    }
    const size_t header_offset = out.size();
    encode_header(bv, out.get_encoder());
    bm::bv_sub_survey survey;
    return serialize_blocks(bv, out, 0, bm::set_total_blocks, survey) &&
           out.flush() && out.patch(header_offset, &header_flag_, 1);
}

template<class BV>
template<class OUT>
bool serializer<BV>::serialize_blocks(const BV& bv, OUT& out, block_idx_type from,
                                      block_idx_type to, bm::bv_sub_survey& sub_stat)
{
    const auto& codec = settings_.compression;
    const blocks_manager_type& bman = bv.get_blocks_manager();
    bm::encoder& enc = out.get_encoder();
    bookmark_state sb_bookmark(settings_.sb_range_);
    unsigned i_last = ~0u;
    block_idx_type i, j;
    for (i = from; i < to; ++i)
    {
        if (!out.flush())
            return false;
        unsigned i0, j0;
        bm::get_block_coord(i, i0, j0);

        if (i0 < bman.top_block_size())
        {
            // ----------------------------------------------------
            // bookmark the stream to allow fast skip on decode
            //
            if (settings_.sb_bookmarks_)
            {
                if (!process_bookmark(i, sb_bookmark, out))
                    return false;
            }

            // ---------------------------------------------------
            // check if top level block is embarassingly sparse
            // and can be encoded as one
            //
            if (i0 != i_last)
            {
                i_last = i0;
                sub_stat.init((void*)&bv, i0);

                bool is_sparse_sub = bman.is_sparse_sblock(
                    i0, codec.sparse_cutoff_, sub_stat, codec.sblock_gap_tolerance_);

                if (chunk_.sb_count)
                {
                    const unsigned real_blocks = sub_stat.bit_blocks + sub_stat.gap_blocks;
                    bm::serialization_require(chunk_.max_serialize_mem >=
                        (real_blocks + 1) * bm::set_block_alloc_size);
                }
                // Low levels avoid BIC trials at or above 40% occupancy.
                // The survey includes all 256 slots, many of which may be empty.
                const unsigned occupied = sub_stat.effective_blocks;
                if (is_sparse_sub && get_compression_level() <= 7 &&
                    5 * sub_stat.bv_count >= 2 * occupied * bm::gap_max_bits)
                {
                    is_sparse_sub = false;
                }
                // XOR reference compression disables the sparse SUB serial.
                if ((get_compression_level() >= 5) && (ref_vect_ == 0))
                {
                    if (is_sparse_sub && sub_stat.bv_count < 65536)
                    {
                        // At most 65535 integers, each using at most 32 bits
                        // in BIC, plus scalar metadata and word padding.
                        if (!out.reserve(output_buffer_, sparse_trial_capacity))
                        {
                            return false;
                        }
                        unsigned char* route_begin = enc.get_pos();
                        if (codec.sblock_adaptive_enabled_ || codec.sblock_wave_enabled_)
                            bienc_arr_sblock_select(bv, i0, enc);
                        else
                        {
                            bienc_arr_sblock(bv, i0, enc);
                        }
                        // Compare the best complete superblock against plain BIT
                        // records. Omitted zero runs make this a conservative gate.
                        const size_t raw_bytes = occupied * (bm::set_block_alloc_size + 1u);
                        if (size_t(enc.get_pos() - route_begin) >= raw_bytes)
                        {
                            --compression_stat_[*route_begin];
                            enc.set_pos(route_begin);
                            goto ordinary_block;
                        }
                        header_flag_ |= bm::BM_HM_SPARSE;
                        if (settings_.gap_route_diagnostics_)
                        {
                            ++gap_route_stats_.superblocks;
                            gap_route_stats_.superblock_bytes +=
                                bm::id64_t(enc.get_pos() - route_begin);
                            gap_route_stats_.grouped_bit += sub_stat.bit_blocks;
                            gap_route_stats_.grouped_full += sub_stat.full_blocks;
                            gap_route_stats_.grouped_empty += sub_stat.empty_blocks;
                            for (unsigned k = 0; k < bm::set_sub_array_size; ++k)
                            {
                                const bm::word_t* p = sub_stat.blocks[k];
                                if (p && p != FULL_BLOCK_FAKE_ADDR && BM_IS_GAP(p))
                                {
                                    const bm::gap_word_t* gp = BMGAP_PTR(p);
                                    const unsigned level = bm::gap_level(gp);
                                    const unsigned len = bm::gap_length(gp);
                                    BM_ASSERT(level < 4);
                                    ++gap_route_stats_.grouped[level].blocks;
                                    gap_route_stats_.grouped[level].words += len;
                                    if (!level)
                                    {
                                        const unsigned b = bm::gap_route_length_bucket(len);
                                        ++gap_route_stats_.grouped_l0[b].blocks;
                                        gap_route_stats_.grouped_l0[b].words += len;
                                    }
                                }
                            }
                        }
                        i += (bm::set_sub_array_size - j0) - 1;
                        continue;
                    }

                } // level >= 5

            } // if first block in this sub
        }
        else
        {
            break;
        }

    ordinary_block:
        const bm::word_t* blk = bman.get_block(i0, j0);

        // ----------------------------------------------------
        // Empty or ONE block serialization
        //
        // TODO: make a function to check this in ONE pass
        //
        bool flag;
        flag = bm::check_block_zero(blk, false/*shallow check*/);
        if (flag)
        {
        zero_block:
            if (settings_.gap_route_diagnostics_ && blk && BM_IS_GAP(blk))
                ++gap_route_stats_.folded_gap;
            block_idx_type next_nb = i + 1;
            if (chunk_.sb_count)
            {
                // The survey covers exactly this chunk. A global search could
                // traverse a very long zero run owned by the next task.
                while (next_nb < to && !sub_stat.bc_arr[next_nb - from])
                {
                    ++next_nb;
                } // while next_nb
            }
            else
            {
                next_nb = bman.find_next_nz_block(next_nb, false);
            }
            if (next_nb == to && (!chunk_.sb_count || chunk_.last))
            {
                enc.put_8(bm::set_block_azero);
                return true;
            }
            write_run(enc, next_nb - i, false);
            i = next_nb - 1;
            continue;
        }
        else
        {
            flag = bm::check_block_one(blk, false); // shallow scan
            if (flag)
            {
            full_block:
                if (settings_.gap_route_diagnostics_ && blk && BM_IS_GAP(blk))
                    ++gap_route_stats_.folded_gap;
                flag = 1;
                // Look ahead for similar blocks
                for (j = i + 1; j < to; ++j)
                {
                    bm::get_block_coord(j, i0, j0);
                    if (i0 >= bman.top_block_size())
                        break; // the unallocated suffix contains zero blocks
                    if (!j0) // look ahead if the whole superblock is 0xFF
                    {
                        bm::word_t*** blk_root = bman.top_blocks_root();
                        if ((bm::word_t*)blk_root[i0] == FULL_BLOCK_FAKE_ADDR)
                        {
                            j += 255;
                            continue;
                        }
                    }
                    const bm::word_t* blk_next = bman.get_block(i0, j0);
                    if (flag != bm::check_block_one(blk_next, true)) // deep scan
                       break;
                } // for j

                // TODO: improve this condition, because last block is always
                // has 0 at the end, thus this never happen in practice
                if (!chunk_.sb_count && j == bm::set_total_blocks)
                {
                    enc.put_8(bm::set_block_aone);
                    break;
                }
                write_run(enc, j - i, true);
                i = j - 1;
                continue;
            }
        }

        size_type gather_stats[256];
        if (codec.xor_gather_ && ref_vect_ && !BM_IS_GAP(blk))
            ::memcpy(gather_stats, compression_stat_, sizeof(gather_stats));
        unsigned char* gather_begin = enc.get_pos();

        size_type rank = 0;
        if (ref_vect_) // XOR candidates are accepted independently per block
        {
            BM_ASSERT(sim_model_);
            bool nb_indexed = sim_model_->bv_blocks.test(i);
            BM_ASSERT(nb_indexed);
            if (nb_indexed)
            {
                rank = sim_model_->bv_blocks.count_range(0, i);
                BM_ASSERT(rank);
                const block_match_chain_type mchain =
                    sim_model_->matr.get(ref_idx_, rank - 1);
                BM_ASSERT(mchain.nb == i);
                if (mchain.match != e_no_xor_match)
                {
                    encode_xor_block(blk, sub_stat, i, mchain, enc);
                    if (codec.xor_gather_ && !BM_IS_GAP(blk))
                        encode_gather_block(blk, sub_stat, i, rank, gather_begin, gather_stats, enc);
                    if (free_)
                        const_cast<blocks_manager_type&>(bman).zero_block(i);
                    continue;
                }
            }
        }

        // Use the same block-codec policy as reference-XOR candidates.
        const unsigned char* route_begin = settings_.gap_route_diagnostics_ ? enc.get_pos() : 0;
        const unsigned char block_type = encode_selected_block(blk, sub_stat, i, enc);
        if (block_type == bm::set_block_azero)
            goto zero_block;
        if (block_type == bm::set_block_aone)
            goto full_block;

        if (codec.xor_gather_ && ref_vect_ && !BM_IS_GAP(blk))
            encode_gather_block(blk, sub_stat, i, rank, gather_begin, gather_stats, enc);
        if (settings_.gap_route_diagnostics_)
        {
            const bm::id64_t bytes = bm::id64_t(enc.get_pos() - route_begin);
            if (BM_IS_GAP(blk))
            {
                const bm::gap_word_t* gp = BMGAP_PTR(blk);
                const unsigned level = bm::gap_level(gp);
                const unsigned len = bm::gap_length(gp);
                BM_ASSERT(level < 4);
                ++gap_route_stats_.direct[level].blocks;
                gap_route_stats_.direct[level].words += len;
                gap_route_stats_.direct[level].bytes += bytes;
                if (!level)
                {
                    const unsigned b = bm::gap_route_length_bucket(len);
                    ++gap_route_stats_.direct_l0[b].blocks;
                    gap_route_stats_.direct_l0[b].words += len;
                    gap_route_stats_.direct_l0[b].bytes += bytes;
                }
            }
            else
            {
                ++gap_route_stats_.direct_bit;
                gap_route_stats_.direct_bit_bytes += bytes;
            }
        }

        // destructive serialization mode
        //
        if (free_)
        {
            // const cast is ok, because it is a requested mode
            const_cast<blocks_manager_type&>(bman).zero_block(i);
        }
 
    } // for i

    if (!chunk_.sb_count || chunk_.last)
    {
        enc.put_8(bm::set_block_end);
    }
    return true;
}



/// Bit mask flags for serialization algorithm
/// \ingroup bvserial 
enum serialization_flags {
    BM_NO_BYTE_ORDER = 1,       ///< save no byte-order info (save some space)
    BM_NO_GAP_LENGTH = (1 << 1) ///< save no GAP info (save some space)
};

/*!
   \brief Saves bitvector into memory.

   Function serializes content of the bitvector into memory.
   Serialization adaptively uses compression(variation of GAP encoding) 
   when it is benefitial. 
   
   \param bv - source bvecor
   \param buf - pointer on target memory area. No range checking in the
   function. It is responsibility of programmer to allocate sufficient 
   amount of memory using information from calc_stat function.

   \param temp_block - pointer on temporary memory block. Cannot be 0; 
   If you want to save memory across multiple bvectors
   allocate temporary block using allocate_tempblock and pass it to 
   serialize.
   (Serialize does not deallocate temp_block.)

   \param serialization_flags
   Flags controlling serilization (bit-mask) 
   (use OR-ed serialization flags)

   \ingroup bvserial 

   \return Size of serialization block.
   \sa calc_stat, serialization_flags

*/
/*!
 Serialization format:
 <pre>

 | HEADER | BLOCKS |

 Header structure:
   BYTE : Serialization header (bit mask of BM_HM_*)
   BYTE : Byte order ( 0 - Big Endian, 1 - Little Endian)
   INT16: Reserved (0)
   INT16: Reserved Flags (0)

 </pre>
*/
template<class BV>
size_t serialize(const BV& bv,
                   unsigned char* buf, 
                   bm::word_t*    temp_block = 0,
                   unsigned       serialization_flags = 0)
{
    bm::serializer<BV> bv_serial(bv.get_allocator(), temp_block);
    
    if (serialization_flags & BM_NO_BYTE_ORDER) 
        bv_serial.byte_order_serialization(false);
        
    if (serialization_flags & BM_NO_GAP_LENGTH) 
        bv_serial.gap_length_serialization(false);
    else
        bv_serial.gap_length_serialization(true);

    return (size_t) bv_serial.serialize(bv, buf, 0);
}

/*!
   @brief Saves bitvector into memory.
   Allocates temporary memory block for bvector.
 
   \param bv - source bvecor
   \param buf - pointer on target memory area. No range checking in the
   function. It is responsibility of programmer to allocate sufficient 
   amount of memory using information from calc_stat function.

   \param serialization_flags
   Flags controlling serilization (bit-mask) 
   (use OR-ed serialization flags)
 
   \ingroup bvserial
*/
template<class BV>
size_t serialize(BV& bv,
                 unsigned char* buf,
                 unsigned  serialization_flags=0)
{
    return bm::serialize(bv, buf, 0, serialization_flags);
}



/*!
    @brief Bitvector deserialization from a memory BLOB

    @param bv - target bvector
    @param buf - pointer on memory which keeps serialized bvector
    @param temp_block - pointer on temporary block, 
            if NULL bvector allocates own.
    @param ref_vect - [in] optional pointer to a list of 
                      reference vectors used for
                      XOR compression.

    @return Number of bytes consumed by deserializer.

    Function deserializes bitvector from memory block containig results
    of previous serialization. Function does not remove bits 
    which are currently set. Effectively it is OR logical operation
    between the target bit-vector and serialized one.

    @sa deserialize_range

    @ingroup bvserial
*/
template<class BV>
size_t deserialize(BV& bv,
                   const unsigned char* buf,
                   bm::word_t* temp_block = 0,
                   const bm::bv_ref_vector<BV>* ref_vect = 0)
{
    ByteOrder bo_current = globals<true>::byte_order();

    bm::decoder dec(buf);
    unsigned char header_flag = dec.get_8();
    ByteOrder bo = bo_current;
    if (!(header_flag & BM_HM_NO_BO))
    {
        bo = (bm::ByteOrder) dec.get_8();
    }

    if (bo_current == bo)
    {
        deserializer<BV, bm::decoder> deserial;
        deserial.set_ref_vectors(ref_vect);
        return deserial.deserialize(bv, buf, temp_block);
    }
    switch (bo_current) 
    {
    case BigEndian:
        {
        deserializer<BV, bm::decoder_big_endian> deserial;
        deserial.set_ref_vectors(ref_vect);
        return deserial.deserialize(bv, buf, temp_block);
        }
    case LittleEndian:
        {
        deserializer<BV, bm::decoder_little_endian> deserial;
        deserial.set_ref_vectors(ref_vect);
        return deserial.deserialize(bv, buf, temp_block);
        }
    default:
        BM_ASSERT(0);
    };
    return 0;
}


/*!
    @brief Bitvector range deserialization from a memory BLOB

    @param bv - target bvector
    @param buf - pointer on memory which keeps serialized bvector
    @param from - bit-vector index to deserialize from
    @param to   - bit-vector index to deserialize to
    @param ref_vect - [in] optional pointer to a list of
                      reference vectors used for
                      XOR compression.

    Function deserializes bitvector from memory block containig results
    of previous serialization. Function does not remove bits
    which are currently set. Effectively it is OR logical operation
    between the target bit-vector and serialized one.

    @sa deserialize

    @ingroup bvserial
*/
template<class BV>
void deserialize_range(BV& bv,
                   const unsigned char* buf,
                   typename BV::size_type from,
                   typename BV::size_type to,
                   const bm::bv_ref_vector<BV>* ref_vect = 0)
{
    ByteOrder bo_current = globals<true>::byte_order();

    bm::decoder dec(buf);
    unsigned char header_flag = dec.get_8();
    ByteOrder bo = bo_current;
    if (!(header_flag & BM_HM_NO_BO))
    {
        bo = (bm::ByteOrder) dec.get_8();
    }

    if (bo_current == bo)
    {
        deserializer<BV, bm::decoder> deserial;
        deserial.set_ref_vectors(ref_vect);
        deserial.set_range(from, to);
        deserial.deserialize(bv, buf);
    }
    else
    {
        switch (bo_current)
        {
        case BigEndian:
            {
            deserializer<BV, bm::decoder_big_endian> deserial;
            deserial.set_ref_vectors(ref_vect);
            deserial.set_range(from, to);
            deserial.deserialize(bv, buf);
            }
            break;
        case LittleEndian:
            {
            deserializer<BV, bm::decoder_little_endian> deserial;
            deserial.set_ref_vectors(ref_vect);
            deserial.set_range(from, to);
            deserial.deserialize(bv, buf);
            }
            break;;
        default:
            BM_ASSERT(0);
        };
    }
    bv.keep_range(from, to);
}


template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_id_list(
                                            decoder_type&   decoder,
		    							    unsigned        block_type,
				   					        bm::gap_word_t* dst_arr)
{
	bm::gap_word_t len {0}, min_v, max_v;


    switch (block_type)
    {
    case set_block_bit_1bit:
        dst_arr[0] = decoder.get_16();
		len = 1;
		break;
    case set_block_arrgap:
    case set_block_arrgap_inv:
        len = decoder.get_16();
        decoder.get_16(dst_arr, len);
		break;
    case set_block_arrgap_egamma:
    case set_block_arrgap_egamma_inv:
        {
            bit_in_type bin(decoder);
            len = (gap_word_t)bin.gamma();
            gap_word_t prev = 0;
            for (gap_word_t k = 0; k < len; ++k)
            {
                gap_word_t bit_idx = (gap_word_t)bin.gamma();
                if (k == 0) --bit_idx; // TODO: optimization
                bit_idx = (gap_word_t)(bit_idx + prev);
                prev = bit_idx;
				dst_arr[k] = bit_idx;
            } // for
        }
        break;
    case set_block_arrgap_bienc:
    case set_block_arrgap_bienc_inv:
        {
        min_v = decoder.get_16();
        max_v = decoder.get_16();

        bit_in_type bin(decoder);
        len = bm::gap_word_t(bin.gamma() + 4);
        dst_arr[0] = min_v;
        dst_arr[len-1] = max_v;
        bin.bic_decode_u16(&dst_arr[1], len-2, min_v, max_v);
        break;
        }
    case set_block_arrgap_bienc_v2:
    case set_block_arrgap_bienc_inv_v2:
        {
        len = decoder.get_16();
        min_v = (len & 1) ?
              decoder.get_8()
            : decoder.get_16();
        max_v = (len & (1<<1)) ?
              decoder.get_8()
            : decoder.get_16();
        max_v = bm::gap_word_t(min_v + max_v);

        len = bm::gap_word_t(len >> 2);

        bit_in_type bin(decoder);
        dst_arr[0] = min_v;
        dst_arr[len-1] = max_v;
        bin.bic_decode_u16(&dst_arr[1], len-2, min_v, max_v);
        break;
        }
    default: // TODO: get rid of exception here to classify as "noexept"
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    }
	return len;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
void deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_bwt_block(
                                      decoder_type& dec, bm::word_t* blk)
{
    unsigned length = dec.get_16();
    bm::serialization_require(length && length <= 65535);
    const unsigned char* start = dec.get_pos();
    if (!IS_VALID_ADDR(blk))
        dec.seek(int(length));
    else
    {
        bm::bit_block_set(blk, 0);
        unsigned type = dec.get_8();
        switch (type)
        {
        case bm::set_block_1zero: break;
        case bm::set_block_1one: bm::bit_block_set(blk, ~0u); break;
        case bm::set_block_bit: dec.get_32(blk, bm::set_block_size); break;
        case bm::set_block_bit_1bit: bm::set_bit(blk, dec.get_16()); break;
        case bm::set_block_bit_0runs: this->read_0runs_block(dec, blk); break;
        case bm::set_block_bit_interval:
        {
            unsigned first = dec.get_16(), last = dec.get_16();
            bm::serialization_require(first <= last && last < bm::set_block_size);
            dec.get_32(blk + first, last - first + 1);
            break;
        }
        case bm::set_block_arrgap:
        case bm::set_block_arrgap_inv:
        case bm::set_block_arrbit:
        case bm::set_block_arrbit_inv:
        {
            bool inv = type == bm::set_block_arrbit_inv || type == bm::set_block_arrgap_inv;
            if (inv) bm::bit_block_set(blk, ~0u);
            unsigned count = dec.get_16();
            for (unsigned i = 0; i < count; ++i)
            {
                unsigned bit = dec.get_16();
                if (inv) bm::clear_bit(blk, bit); else bm::set_bit(blk, bit);
            }
            break;
        }
        case bm::set_block_arr_bienc:
        case bm::set_block_arr_bienc_8bh:
        case bm::set_block_arr_bienc_v3:
        case bm::set_block_arr_bienc_v3s:
            this->read_bic_arr(dec, blk, type); break;
        case bm::set_block_arr_bienc_inv:
        case bm::set_block_arr_bienc_inv_v3:
        case bm::set_block_arr_bienc_inv_v3s:
            this->read_bic_arr_inv(dec, blk, type); break;
        case bm::set_block_bitgap_bienc:
            this->read_bic_gap(dec, blk); break;
        case bm::set_block_bit_digest0:
            this->read_digest0_block(dec, blk); break;
        case bm::set_block_arrgap_egamma:
        case bm::set_block_arrgap_egamma_inv:
        case bm::set_block_arrgap_bienc:
        case bm::set_block_arrgap_bienc_inv:
        case bm::set_block_arrgap_bienc_v2:
        case bm::set_block_arrgap_bienc_inv_v2:
        {
            unsigned count = this->read_id_list(dec, type, id_array_);
            bool inv = type == bm::set_block_arrgap_egamma_inv ||
                       type == bm::set_block_arrgap_bienc_inv ||
                       type == bm::set_block_arrgap_bienc_inv_v2;
            if (inv) bm::bit_block_set(blk, ~0u);
            for (unsigned i = 0; i < count; ++i)
            {
                if (inv) bm::clear_bit(blk, id_array_[i]);
                else bm::set_bit(blk, id_array_[i]);
            }
            break;
        }
        case bm::set_block_gap:
        case bm::set_block_gap_egamma:
        case bm::set_block_gap_bienc:
        case bm::set_block_gap_bienc_v2:
        case bm::set_block_gap_bienc_v3:
        case bm::set_block_gap_bienc_v3s:
        case bm::set_block_gap_egamma_v3:
        case bm::set_block_gap_xor_framed:
        {
            // GAP header carries at most 13 bits of length. This scratch
            // also covers bit-origin GAP residuals without changing input type.
            bm::gap_word_t gap[8192 + 8];
            bm::gap_word_t head = 0;
            if (type == bm::set_block_gap || type == bm::set_block_gap_egamma ||
                type == bm::set_block_gap_bienc || type == bm::set_block_gap_bienc_v2)
                head = dec.get_16();
            this->read_gap_block(dec, type, gap, head);
            bm::gap_convert_to_bitset(blk, gap);
            break;
        }
        default: bm::serialization_require(false);
        } // switch
        bm::serialization_require(size_t(dec.get_pos() - start) == length);
    }

    unsigned post = dec.get_8();
    if (post == bm::set_block_periodic_groups ||
        post == bm::set_block_periodic_groups_reduced ||
        post == bm::set_block_periodic_groups_first ||
        post == bm::set_block_periodic_interleaved_fixed)
        bm::periodic_read_groups(dec, blk,
            post != bm::set_block_periodic_groups,
            post == bm::set_block_periodic_groups_first ||
            post == bm::set_block_periodic_interleaved_fixed,
            post == bm::set_block_periodic_interleaved_fixed);
    else if (post == bm::set_block_bwt_full_post)
    {
        unsigned short primary = dec.get_16();
        if (IS_VALID_ADDR(blk))
        {
            bm::bwt_inverse_full(blk, primary, *bwt_decode_workspace_);
        }
    }
    else if (post == bm::set_block_bwt_periodic_post ||
             post == bm::set_block_bwt_periodic_reduced ||
             post == bm::set_block_bwt_periodic_first ||
             post == bm::set_block_bwt_interleaved_fixed)
    {
        bm::periodic_read_groups(dec, blk,
            post != bm::set_block_bwt_periodic_post,
            post == bm::set_block_bwt_periodic_first ||
            post == bm::set_block_bwt_interleaved_fixed,
            post == bm::set_block_bwt_interleaved_fixed);
        unsigned short primary = dec.get_16();
        if (IS_VALID_ADDR(blk))
        {
            bm::bwt_inverse_full(blk, primary, *bwt_decode_workspace_);
        }
    }
    else
    {
        bm::serialization_require(false);
    }

}

template<typename DEC, typename BLOCK_IDX, class Alloc>
void
deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_bic_arr(decoder_type& dec,
                                               bm::word_t*   blk,
                                               unsigned block_type, bit_in_type* shared)
{
    BM_ASSERT(!BM_IS_GAP(blk));
    bm::gap_word_t min_v, max_v, max_delta, arr_len;

    switch (block_type)
    {
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_inv:
        min_v = dec.get_16();
        max_v = dec.get_16();
        break;
    case bm::set_block_arr_bienc_8bh:
        min_v = dec.get_8();
        max_delta = dec.get_8();
        max_v = bm::gap_word_t(65536 - max_delta);
        break;
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_inv_v3:
        {
            bm::gap_word_t* arr_s = (bm::gap_word_t*) ex0_arr_;
            unsigned s_cnt, r_cnt;

            bit_in_type local(dec);
            bit_in_type& bin = shared ? *shared : local;
            // TODO: add proper _dry() function

            unsigned h3f =
                bin.decode_array(arr_s, this->tb_wflags_, &s_cnt);
            if (IS_VALID_ADDR(blk))
                bm::bit_block_rle_set(blk, arr_s,
                        (bm::gap_word_t*)0, (bm::gap_word_t*)0, s_cnt, 0u);
            if (bool no_gap_EOC = !(h3f & bm::h3f_ex_arr_ex_EOC); no_gap_EOC)
            {
                bm::gap_word_t* arr_r = (bm::gap_word_t*) ex0_arr_;
                bm::gap_word_t* arr_rl = (bm::gap_word_t*) ex1_arr_;

                h3f =
                    bin.decode_array(arr_r, this->tb_wflags_, &r_cnt);
                BM_ASSERT((h3f & bm::h3f_ex_arr_1) ||
                          (block_type == bm::set_block_arr_bienc_inv_v3));

                h3f =
                    bin.decode_array(arr_rl, this->tb_wflags_, &s_cnt, r_cnt);
                BM_ASSERT(r_cnt == s_cnt);
                BM_ASSERT(h3f & bm::h3f_ex_arr_ex_EOC);
                BM_ASSERT((h3f & bm::h3f_ex_arr_1) ||
                          (block_type == bm::set_block_arr_bienc_inv_v3));

                if (IS_VALID_ADDR(blk))
                {
                    if ((h3f & bm::h3f_ex_upper2) == 1u) // BIC coder used
                    {
                        BM_ASSERT(r_cnt > 1);
                        for (unsigned i = 0; i < r_cnt; ++i)
                        {
                            BM_ASSERT(!i || (arr_rl[i-1] < arr_rl[i]));
                            arr_rl[i] -= arr_r[i];
                        } // for i
                    }
                    bm::bit_block_rle_set(
                        blk, (bm::gap_word_t*)0, arr_r, arr_rl, 0, r_cnt);
                } // if VALID(blk)
            }
            #ifdef BM_DBG_SERIAL
                unsigned char control = dec.get_8();
                if (control != 0xFF)
                {
                std::cerr << "SERIALIZATION INTEGRITY 2!" << std::endl;
                #ifndef BM_NO_STL
                    throw std::logic_error(err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
                }
                BM_ASSERT(control == 0xFF);
            #endif
        }
        return;

    case bm::set_block_arr_bienc_v3s:
    case bm::set_block_arr_bienc_inv_v3s:
        {
            bm::word_t* tblk = blk;

            bit_in_type local(dec);
            bit_in_type& bin = shared ? *shared : local;

            arr_len = (bm::gap_word_t) bin.delta16s();
            bool need_min_max = bin.get_bits(1);
            if (need_min_max)
            {
                min_v = (bm::gap_word_t) bin.delta16s();
                arr_len -= 2;
                max_delta = (bm::gap_word_t) bin.delta16s();
                max_v = bm::gap_word_t(65536 - max_delta);

                if (IS_VALID_ADDR(blk))
                {
                    bm::set_bit(tblk, min_v); bm::set_bit(tblk, max_v);
                }
                min_v++; max_v--;
            }
            else
            {
                min_v = 0; max_v = 65535;
            }

            if (IS_VALID_ADDR(blk))
            {
                bin.bic_decode_u16_bitset(tblk, arr_len, min_v, max_v);
            }
            else
            {
                bin.bic_decode_u16_dry(arr_len, min_v, max_v);
            }
        }
        return;

    default:
        BM_ASSERT(0);
        return;
    }

    arr_len = dec.get_16();
    
    bit_in_type local(dec);
    bit_in_type& bin = shared ? *shared : local;

    if (!IS_VALID_ADDR(blk))
    {
        bin.bic_decode_u16_dry(arr_len-2, min_v, max_v);
        return;
    }
    bm::set_bit(blk, min_v);
    bm::set_bit(blk, max_v);
    bin.bic_decode_u16_bitset(blk, arr_len-2, min_v, max_v);
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_bic_sb_arr(
                         decoder_type&   dec,
                         unsigned  block_type,
                         unsigned*  dst_arr,
                         unsigned*  sb_idx)
{
	unsigned len(0), sb_flag(0);

    bit_in_type bin(dec);

    switch (block_type)
    {
    case bm::set_sblock_bienc_selective:
        sb_polarity_.decode(dec);
        bm::serialization_require(sb_polarity_.count() != 0);
        len = bm::sblock_large_decoder<decltype(bin)>::decode(
            bin, large_sb_ids_, *sb_idx, large_sb_inverse_, true);
        sb_id_array_ = large_sb_ids_.data();
        return len;
    case bm::set_sblock_bienc_large:
        len=bm::sblock_large_decoder<decltype(bin)>::decode(bin,large_sb_ids_,*sb_idx,large_sb_inverse_);
        sb_id_array_=large_sb_ids_.data();
        return len;
    case bm::set_sblock_bienc:
        {
            sb_flag = dec.get_8();

            if (sb_flag & bm::sblock_flag_sb32)
                *sb_idx = dec.get_32();
            else if (sb_flag & bm::sblock_flag_sb16)
                *sb_idx = dec.get_16();
            else
                *sb_idx = dec.get_8();

            if (sb_flag & bm::sblock_flag_len16)
                len = dec.get_16();
            else
                len = dec.get_8();
            if (len < 2) // there is a known issue in older version which could produce this
            {
                BM_ASSERT(0);
                #ifndef BM_NO_STL
                    throw std::logic_error(err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
            }
            bm::word_t min_v;
            if (sb_flag & bm::sblock_flag_min24)
                if (sb_flag & bm::sblock_flag_min16) // 24 and 16
                    min_v = dec.get_32();
                else
                    min_v = dec.get_24(); // 24 but not 16
            else if (sb_flag & bm::sblock_flag_min16)
                min_v = dec.get_16();
            else
                min_v = dec.get_8();
            
            bm::word_t max_v;
            if (sb_flag & bm::sblock_flag_max24)
                if (sb_flag & bm::sblock_flag_max16)
                    max_v = dec.get_32(); // 24 and 16
                else
                    max_v = dec.get_24(); // 24 but not 16
            else if (sb_flag & bm::sblock_flag_max16)
                max_v = dec.get_16();
            else
                max_v = dec.get_8();
            max_v = bm::set_sub_total_bits - max_v;

            unsigned min0 = 0;
            if (sb_flag & bm::sblock_flag_dr_min)
            {
                bool use_gamma = bin.get_bit();
                if (use_gamma)
                    min0 = bin.gamma();
                else
                    min0 = bin.get_16_no();
            }
            dst_arr[0] = min_v;
            dst_arr[len-1] = max_v;
            if (len > 2)
            {
                bin.bic_decode_u32_cm(&dst_arr[1], len - 2, min_v, max_v);
            }

            if (min0)
            {
                bm::arr_restore_min(&dst_arr[0], len, min0);
                BM_ASSERT(dst_arr[0] == min_v);
            }

        }
        break;

    case bm::set_sblock_bienc_v3:
        {
            sb_flag = bin.get_bits(8);

            len = (sb_flag & bm::sblock_flag_len16) ?
                            bin.delta16():
                            bin.get_bits(8);
            // BIC sparse super-blocks store first and last bit positions
            // explicitly, then decode the interior values. Shorter records
            // cannot be decoded as this format.
            if (len < 2)
            {
                BM_ASSERT(0);
                #ifndef BM_NO_STL
                    throw std::logic_error(err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
            }
            bm::word_t min_v;
            if (sb_flag & bm::sblock_flag_min24)
                if (sb_flag & bm::sblock_flag_min16) // 24 and 16
                {
                    BM_ASSERT(0); min_v = 0;
                }
                else
                {
                    unsigned j = bin.gamma();
                    unsigned nbit = bin.get_16_no();
                    min_v = (j * 65536) + nbit;
                }
            else if (sb_flag & bm::sblock_flag_min16)
                min_v = bin.get_16_no();
            else
                min_v = bin.get_bits(8);


            bm::word_t max_v;
            if (sb_flag & bm::sblock_flag_max24)
                if (sb_flag & bm::sblock_flag_max16)
                {
                    BM_ASSERT(0);
                    max_v = 0;
                }
                else
                    max_v = bin.get_24_no(); // 24
            else if (sb_flag & bm::sblock_flag_max16)
                max_v = bin.get_16_no();
            else
                max_v = bin.get_bits(8);
            max_v = bm::set_sub_total_bits - max_v;


            unsigned min0 = 0;
            if (sb_flag & bm::sblock_flag_dr_min)
            {
                auto min0_code = bin.gamma();
                switch (min0_code)
                {
                case 1:
                    min0 = bin.gamma();
                    break;
                case 2:
                    min0 = bin.get_bits(8);
                    break;
                case 3:
                    min0 = bin.get_16_no();
                    break;
                default:
                    BM_ASSERT(0);
                }
            }

            if ((sb_flag & bm::sblock_flag_sbgamma) == bm::sblock_flag_sbgamma)
                *sb_idx = bin.gamma()-1;
            else if (sb_flag & bm::sblock_flag_sb32)
                *sb_idx = bin.get_32_no();
            else if (sb_flag & bm::sblock_flag_sb16)
                *sb_idx = bin.get_16_no();
            else
                *sb_idx = bin.get_bits(8);

            dst_arr[0] = min_v;
            dst_arr[len-1] = max_v;
            if (len > 2)
            {
                bin.bic_decode_u32_cm(&dst_arr[1], len - 2, min_v + 1, max_v - 1);
            }

            if (min0)
            {
                bm::arr_restore_min(&dst_arr[0], len, min0);
                BM_ASSERT(dst_arr[0] == min_v);
            }
        }
        break;

    case bm::set_sblock_bienc_wave_hierarchical:
    {
        // Opcode 109 (bm::set_sblock_bienc_wave_hierarchical) can describe
        // FULL blocks separately, requiring a larger decoded-position buffer.
        decoder_type probe = dec;
        bit_in_type prefix(probe);
        prefix.get_bits(8); // Width, extension, index mode and payload mode.
        const bool has_full = bool(prefix.get_bits(1));
        if (has_full)
        {
            large_sb_ids_.resize(131071);
            len = bm::sblock_hier_model<Alloc>::decode(bin, large_sb_ids_.data(),
                *sb_idx, wave_map_, wave_occupied_, wave_full_);
            sb_id_array_ = large_sb_ids_.data();
            return len;
        }
        return bm::sblock_hier_model<Alloc>::decode(bin, dst_arr, *sb_idx,
            wave_map_, wave_occupied_, wave_full_);
    }
    case bm::set_sblock_bienc_wave_runs:
        return bm::sblock_wave_adaptive_model<Alloc>::decode(bin, dst_arr, *sb_idx, wave_map_, wave_occupied_);
    case bm::set_sblock_bienc_adaptive:
        {
            *sb_idx = bin.get_32_no();
            // Only the retained adaptive-step/grouped-flags layout is valid.
            // Earlier fixed-step headers and global-relative mode were unreleased.
            bm::serialization_require(bin.gamma() == 1);
            const unsigned step = bm::sblock_adaptive_min_step << bin.get_bits(2);
            const unsigned mode = bin.get_bits(2);
            bm::serialization_require(mode == 0 || mode == 2);
            len = bin.gamma();
            bm::serialization_require(len >= 2 * step &&
                len >= bm::superblock_delta_model::minimum_entries &&
                len <= bm::sblock_adaptive_max_entries);
            const unsigned min_v = bin.get_24_no();
            const unsigned max_v = bin.get_24_no();
            const unsigned global_code = bin.gamma();
            bm::serialization_require(global_code && global_code <= bm::set_sub_total_bits && min_v < max_v &&
                                        max_v < bm::set_sub_total_bits);
            const unsigned windows = (len + step - 1) / step;
            auto& corrections = sblock_adaptive_corrections_;
            auto& flags = sblock_adaptive_flags_;
            if (corrections.capacity() < bm::sblock_adaptive_max_windows)
                corrections.reserve(bm::sblock_adaptive_max_windows);
            if (flags.capacity() < bm::sblock_adaptive_max_windows)
                flags.reserve(bm::sblock_adaptive_max_windows);
            BM_ASSERT(windows <= bm::sblock_adaptive_max_windows);
            corrections.resize(windows);
            corrections[0] = global_code - 1;
            flags.resize(windows);
            flags[0] = 0; // remaining flags are overwritten below
            unsigned base = 1;
            for (; base + 7 < windows; base += 8)
            {
                if (bin.get_bit())
                {
                    for (unsigned j = 0; j < 8; ++j)
                    {
                        flags[base+j] = 1;
                    } // for j
                }
                else
                {
                    for (unsigned j = 0; j < 8; ++j)
                    {
                        flags[base+j] = static_cast<unsigned char>(bin.get_bit());
                    } // for j
                }
            } // for base
            for (; base < windows; ++base)
            {
                flags[base] = static_cast<unsigned char>(bin.get_bit());
            } // for base
            for (unsigned w = 1; w < windows; ++w)
            {
                unsigned correction = corrections[w-1];
                if (flags[w])
                {
                    const bool negative = mode == 2 ? bin.get_bit() != 0 : false;
                    const unsigned code = bin.gamma();
                    bm::serialization_require(code != 0);
                    if (mode == 2)
                    {
                        bm::serialization_require(negative ? code <= correction :
                            code < bm::set_sub_total_bits - correction);
                        correction = negative ? correction - code : correction + code;
                    }
                    else correction = code - 1;
                }
                bm::serialization_require(correction >= corrections[0] &&
                                            correction < bm::set_sub_total_bits);
                corrections[w] = correction;
            } // for w
            dst_arr[0] = min_v;
            dst_arr[len-1] = max_v;
            bin.bic_decode_u32_cm(&dst_arr[1], len-2, min_v+1, max_v-1);
            unsigned correction_sum = 0;
            for (unsigned i = 1; i < len; ++i)
            {
                bm::serialization_require(corrections[i / step] < bm::set_sub_total_bits - correction_sum);
                correction_sum += corrections[i / step];
                bm::serialization_require(
                    correction_sum < bm::set_sub_total_bits &&
                    dst_arr[i] <= bm::set_sub_total_bits - 1 - correction_sum);
                dst_arr[i] += correction_sum;
                bm::serialization_require(dst_arr[i] > dst_arr[i-1]);
            } // for i
        }
        break;

    default: // TODO: get rid of exception here to classify as "noexept"
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
    return len;
}


template<typename DEC, typename BLOCK_IDX, class Alloc>
void
deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_bic_arr_inv(decoder_type&   decoder,
                                                   bm::word_t* blk,
                                                   unsigned block_type) BMDECNOEXCEPT(DEC)
{
    // TODO: optimization
    bm::bit_block_set(blk, 0);
    this->read_bic_arr(decoder, blk, block_type);
    bm::bit_invert(blk);
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
void deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_bic_gap(decoder_type& dec,
                                                    bm::word_t*   blk) BMDECNOEXCEPT(DEC)
{
    BM_ASSERT(!BM_IS_GAP(blk));
    
    bm::gap_word_t head = dec.get_8();
    unsigned arr_len = dec.get_16();
    bm::gap_word_t min_v = dec.get_16();
    
    
    id_array_[0] = head;
    id_array_[1] = min_v;
    id_array_[arr_len] = 65535;
    
    bit_in_type bin(dec);
    bin.bic_decode_u16(&id_array_[2], arr_len-2, min_v, 65535);

    if (!IS_VALID_ADDR(blk))
        return;
    bm::gap_add_to_bitset(blk, id_array_, arr_len);
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
void deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_digest0_block(
                                                decoder_type& dec,
                                                bm::word_t*   block) BMDECNOEXCEPT(DEC)
{
    bm::id64_t d0 = dec.get_64();
    while (d0)
    {
        bm::id64_t t = bm::bmi_blsi_u64(d0); // d & -d;
        
        unsigned wave = bm::word_bitcount64(t - 1);
        unsigned off = wave * bm::set_block_digest_wave_size;
        unsigned j = 0;
        if (!IS_VALID_ADDR(block))
        {
            do
            {
                dec.get_32();
                dec.get_32();
                dec.get_32();
                dec.get_32();
                j += 4;
            } while (j < bm::set_block_digest_wave_size);
        }
        else
        {
            do
            {
                block[off+j+0] |= dec.get_32();
                block[off+j+1] |= dec.get_32();
                block[off+j+2] |= dec.get_32();
                block[off+j+3] |= dec.get_32();
                j += 4;
            } while (j < bm::set_block_digest_wave_size);
        }
        
        d0 = bm::bmi_bslr_u64(d0); // d &= d - 1;
    } // while
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
void deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_0runs_block(
                                            decoder_type& dec,
                                            bm::word_t* blk) BMDECNOEXCEPT(DEC)
{
    //TODO: optimization if block exists and it is OR-ed read
    bm::bit_block_set(blk, 0);

    unsigned char run_type = dec.get_8();
    for (unsigned j = 0; j < bm::set_block_size; run_type = !run_type)
    {
        unsigned run_length = dec.get_16();
        if (run_type)
        {
            unsigned run_end = j + run_length;
            BM_ASSERT(run_end <= bm::set_block_size);
            for (;j < run_end; ++j)
            {
                unsigned w = dec.get_32();
                blk[j] = w;
            }
        }
        else
        {
            j += run_length;
        }
    } // for j
}


/// @internal
template<typename BIN>
void decode_mins(BIN& bin, unsigned head_v3,
                 bm::gap_word_t& min0, bm::gap_word_t& min1) BMDECNOEXCEPT(BIN)
{
    BM_ASSERT(!min0 && !min1); // pre-init with 0s
    if (head_v3 & bm::h3f_min0_skip)
    {}
    else
        min0 = (bm::gap_word_t) ((head_v3 & bm::h3f_min0_8bit) ?
                      bin.gamma8()
                    : bin.delta16());
    if (head_v3 & bm::h3f_min1_skip)
    {}
    else
        min1 = (bm::gap_word_t) ((head_v3 & bm::h3f_min1_8bit) ?
              bin.gamma8()
            : bin.delta16());
}

/// @internal
template<typename BIN>
void decode_min_max(BIN& bin, bm::gap_word_t gap_head, unsigned head_v3,
                 bm::gap_word_t& min_v, bm::gap_word_t& max_v) BMDECNOEXCEPT(BIN)
{
    auto min8 = gap_head & bm::h2f_min_v_8bit;
    min_v = (bm::gap_word_t) ((min8) ?
                  bin.get_bits(8)
                : bin.get_16_no());
    auto tail8 = gap_head & bm::h2f_max_v_8bit;
    if (tail8)
    {
        max_v = (bm::gap_word_t) bin.get_bits(8);
        max_v <<= 3; max_v |= (head_v3 & 0b111);
    }
    else
        max_v = (bm::gap_word_t) bin.get_16_no();
    max_v = bm::gap_word_t(65535 - max_v); // tail correction
}




/** Freeze the completed BIC winner's decomposition for opcode 110 trials. */
template<class BV>
bool serializer<BV>::parse_gap_arithmetic(const unsigned char* data, size_t size)
{
    auto& ws = gap_arithmetic_workspace_;
    bm::decoder source(data);
    unsigned code = source.get_8();
    const bool outer = code == bm::set_block_gap_xor_framed;
    if (outer)
    {
        code = source.get_8();
    }
    auto* gap = ws.base.data();
    if (code == bm::set_block_bit_1bit)
    {
        bm::gap_set_all(gap, bm::gap_max_bits, 0);
        bm::gap_add_value(gap, source.get_16());
    }
    else
    {
        if (code != bm::set_block_gap_bienc_v3 && code != bm::set_block_gap_bienc_v3s &&
            code != bm::set_block_gap_egamma_v3)
        {
            return false;
        }
        const auto origin = source.get_pos();
        bm::bit_in<bm::decoder> bits(source);
        auto position = [&]()
        {
            return unsigned(source.get_pos() - origin) * 8 - bits.pending_bits();
        };
        if (code == bm::set_block_gap_egamma_v3)
        {
            const unsigned runs = bits.gamma() + 1;
            bm::serialization_require(runs && runs < 8192);
            const unsigned start = bits.get_bit(), gamma = bits.get_bit();
            gap[0] = bm::gap_word_t((runs << 3) | start);
            unsigned previous = 0;
            for (unsigned i = 1; i < runs; ++i)
            {
                const unsigned value = gamma ? bits.gamma8() : bits.get_16_no();
                previous = gamma && i > 1 ? previous + value : value;
                gap[i] = bm::gap_word_t(previous);
            } // for i
            gap[runs] = 65535;
        }
        else
        {
            const unsigned control = code == bm::set_block_gap_bienc_v3 ? bits.get_bits(8) : 0;
            const bm::gap_word_t head = bm::gap_word_t(bits.delta16s());
            const unsigned runs = head >> 3;
            bm::serialization_require(runs && runs < 8192);
            gap[0] = head & bm::gap_word_t(~6u);
            gap[runs] = 65535;
            if (code == bm::set_block_gap_bienc_v3s)
            {
                bm::serialization_require(runs >= 3);
                const unsigned first = (head & bm::h2f_min_v_8bit) ? bits.gamma8() : bits.get_16_no();
                const unsigned tail = (head & bm::h2f_max_v_8bit) ? bits.gamma8() : bits.get_16_no();
                gap[1] = bm::gap_word_t(first);
                gap[runs - 1] = bm::gap_word_t(65535 - tail);
                bits.bic_decode_u16(gap + 2, runs - 3, bm::gap_word_t(first), gap[runs - 1]);
            }
            else
            {
                if ((control & bm::h3f_exceptions) && runs < bm::gap_len_cut_off_v3)
                {
                    for (unsigned i = 1; i < runs; ++i)
                    {
                        const unsigned delta = bits.delta16s();
                        gap[i] = bm::gap_word_t(delta + (i > 1 ? gap[i - 1] : 0));
                    } // for i
                }
                else
                {
                    bm::serialization_require(runs >= 3);
                    bm::gap_word_t first = 0, maximum = 0, c0 = 0, c1 = 0;
                    bm::decode_min_max(bits, head, control, first, maximum);
                    bm::decode_mins(bits, control, c0, c1);
                    gap[1] = first;
                    gap[runs - 1] = bm::gap_word_t(maximum + 1);
                    bits.bic_decode_u16(gap + 2, runs - 3, bm::gap_word_t(first + 1), maximum);
                    ws.correction0 = c0;
                    ws.correction1 = c1;
                    bm::gap_restore_mins(gap, c0, c1);
                }
                if (control & bm::h3f_exceptions)
                {
                    ws.inner.data = origin;
                    ws.inner.offset = position();
                    for (unsigned chain = 0; chain < 2; ++chain)
                    {
                        unsigned n = 0;
                        const unsigned header = bits.decode_array(ws.positions.data(), tb_wflags_, &n);
                        if (header & bm::h3f_ex_arr_ex_EOC)
                        {
                            break;
                        }
                        bm::serialization_require(!chain);
                    } // for chain
                    ws.inner.count = position() - ws.inner.offset;
                }
            }
        }
#ifdef BM_DBG_SERIAL
        if (code == bm::set_block_gap_bienc_v3)
        {
            source.seek(3); // Existing opcode-61 diagnostic footer, outside its bit frame.
        }
#endif
    }
    if (outer)
    {
        ws.outer.data = source.get_pos();
        bm::bit_in<bm::decoder> bits(source);
        const unsigned n = bits.gamma(), minimum = bits.gamma();
        bm::serialization_require(n && n <= 4095 && minimum && minimum <= 65536);
        const unsigned correction = minimum - 1;
        bm::serialization_require(bm::id64_t(n - 1) * correction <= 65535);
        bits.bic_decode_u16(ws.positions.data(), n, 0,
                           bm::gap_word_t(65535 - (n - 1) * correction));
        ws.outer.count = unsigned(source.get_pos() - ws.outer.data) * 8 - bits.pending_bits();
    }
    bm::serialization_require(source.get_pos() == data + size);
    return true;
}

/** Select only after preserving the completed incumbent and its BIC exceptions. */
template<class BV>
void serializer<BV>::try_gap_arithmetic(const bm::word_t* blk, bm::encoder& enc,
    unsigned char* begin, const size_type* before, unsigned shared_meta_bits,
    residual_layout* alternate)
{
    const unsigned gate = bm::gap_arithmetic_policy::gate(get_compression_level());
    if (!settings_.compression.arithmetic_enabled_ || !gate ||
        (*begin != bm::set_block_gap_bienc_v3 && *begin != bm::set_block_gap_bienc_v3s &&
         *begin != bm::set_block_gap_xor_framed))
    {
        return;
    }
    // Keep the source chain separate from the parsed base. The latter can
    // omit short runs represented by either set/clear or XOR exceptions.
    const bm::gap_word_t* original = BMGAP_PTR(blk);
    if (!BM_IS_GAP(blk))
    {
        if (!bm::bit_to_gap(block_positions_.data(), blk, 8192))
        {
            return;
        }
        original = block_positions_.data();
    }
    const unsigned original_words = bm::gap_length(original);
    if (original_words < gate)
    {
        return;
    }
    auto& ws = gap_arithmetic_workspace_;
    ws.init();
    const size_t original_size = size_t(enc.get_pos() - begin);
    if (!parse_gap_arithmetic(begin, original_size))
    {
        return;
    }
    const size_t original_score = arithmetic_record_size(begin, original_size,
                                    enc.retained_padding(), shared_meta_bits);
    const size_t alternate_score = alternate ? alternate->best_size : 0;
    size_t best_score = original_score, best_size = 0;
    unsigned best_padding = 0;
    size_type stats[256];
    ::memcpy(stats, before, sizeof(stats));
    ++stats[bm::set_block_gap_arithmetic];
    // Score both minimum-correction modes without changing the borrowed
    // exception bits in the pending record. Commit only the final winner.
    auto score_chain = [&](const bm::gap_word_t* gap, unsigned correction0,
                           unsigned correction1, bm::gap_arithmetic_bits inner,
                           bm::gap_arithmetic_bits outer)
    {
        if (!correction0 && !correction1 && (gap[0] >> 3) >= 4)
        {
            bm::gap_word_t c0 = 0, c1 = 0;
            bm::gap_calc_mins(gap, c0, c1);
            correction0 = c0 ? c0 - 1u : 0;
            correction1 = c1 ? c1 - 1u : 0;
        }
        for (unsigned reduced = 0; reduced < 2; ++reduced)
        {
            if (reduced && !(correction0 || correction1))
            {
                continue;
            }
            bm::encoder candidate(ws.trial.data(), ws.trial.size());
            candidate.put_8(bm::set_block_gap_arithmetic);
            bm::gap_arithmetic_encoder::encode(candidate, gap,
                reduced ? correction0 : 0, reduced ? correction1 : 0, inner, outer);
            const size_t score = arithmetic_record_size(ws.trial.data(), candidate.size(),
                                                       candidate.retained_padding(), shared_meta_bits);
            if (score < best_score && bm::gap_arithmetic_policy::accepts(
                    get_compression_level(), original_words, original_score, score))
            {
                best_score = score;
                best_size = candidate.size();
                best_padding = candidate.retained_padding();
                ::memcpy(ws.best.data(), ws.trial.data(), best_size);
            }
            if (alternate)
            {
                const size_t score_alt = arithmetic_record_size(ws.trial.data(), candidate.size(),
                    candidate.retained_padding(), alternate->metadata_bits);
                if (bm::gap_arithmetic_policy::accepts(
                        get_compression_level(), original_words, alternate_score, score_alt))
                {
                    score_residual_layout(alternate, ws.trial.data(), candidate.size(),
                                          candidate.retained_padding(), stats);
                }
            }
        } // for reduced
    };
    score_chain(ws.base.data(), ws.correction0, ws.correction1, ws.inner, ws.outer);
    if (get_compression_level() == 10 && (ws.inner.count || ws.outer.count))
    {
        score_chain(original, 0, 0, {}, {});
    }
    if (best_size)
    {
        enc.set_pos(begin);
        enc.memcpy(ws.best.data(), best_size);
        enc.retain_padding(best_padding);
        ::memcpy(compression_stat_, stats, sizeof(stats));
    }
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
void
deseriaizer_base<DEC, BLOCK_IDX, Alloc>::read_gap_block(decoder_type&   decoder,
                                           unsigned        block_type, 
                                           bm::gap_word_t* dst_block,
                                           bm::gap_word_t& gap_head, bit_in_type* shared)
{
    switch (block_type)
    {
    case set_block_gap_xor_framed:
        {
            auto read_component = [&](bm::gap_word_t* dst)
            {
                const unsigned type = decoder.get_8();
                bm::serialization_require(
                    type == set_block_bit_1bit || type == set_block_gap ||
                    type == set_block_gap_egamma || type == set_block_gap_bienc ||
                    type == set_block_gap_bienc_v2 ||
                    type == set_block_gap_bienc_v3 ||
                    type == set_block_gap_bienc_v3s ||
                    type == set_block_gap_egamma_v3);
                bm::gap_word_t head = 0;
                if (type == set_block_gap || type == set_block_gap_egamma ||
                    type == set_block_gap_bienc || type == set_block_gap_bienc_v2)
                    head = decoder.get_16();
                read_gap_block(decoder, type, dst, head);
            };
            read_component(dst_block);
            gap_head = dst_block[0];
            bit_in_type local(decoder);
        bit_in_type& bin = shared ? *shared : local;
            const unsigned n = bin.gamma();
            const unsigned min_delta = bin.gamma();
            bm::serialization_require(n && n <= 4095u &&
                                   min_delta && min_delta <= bm::gap_max_bits);
            const unsigned correction = min_delta - 1;
            bm::serialization_require((n - 1u) * correction <= 65535u);
            const unsigned upper = 65535u - (n - 1u) * correction;
            bin.bic_decode_u16(id_array_, n, 0, bm::gap_word_t(upper));
            unsigned prev = bm::gap_max_bits;
            for (unsigned i = 0; i < n; ++i)
            {
                const unsigned pos = unsigned(id_array_[i]) + i * correction;
                bm::serialization_require(pos < bm::gap_max_bits &&
                                       (i == 0 || pos > prev));
                id_array_[i] = bm::gap_word_t(pos);
                prev = pos;
            }
            bm::gap_word_t* exception_gap = (bm::gap_word_t*)ex1_arr_;
            bm::gap_word_t* result_gap = (bm::gap_word_t*)ex0_arr_;
            bm::gap_set_array(exception_gap, id_array_, n);
            unsigned result_len = 0;
            bm::gap_operation_xor(dst_block, exception_gap, result_gap, result_len);
            ::memcpy(dst_block, result_gap,
                     (result_len + 1u) * sizeof(bm::gap_word_t));
            gap_head = dst_block[0];
        }
        break;
    case set_block_gap:
        {
            unsigned len = gap_length(&gap_head);
            --len;
            *dst_block = gap_head;
            decoder.get_16(dst_block+1, len - 1);
            dst_block[len] = gap_max_bits - 1;
        }
        break;
    case set_block_bit_1bit:
        {
			bm::gap_set_all(dst_block, bm::gap_max_bits, 0);
            gap_word_t bit_idx = decoder.get_16();
			bm::gap_add_value(dst_block, bit_idx);
        }
        break;
    case set_block_arrgap:
    case set_block_arrgap_inv:
        {
            bm::gap_set_all(dst_block, bm::gap_max_bits, 0);
            gap_word_t len = decoder.get_16();
            for (gap_word_t k = 0; k < len; ++k)
            {
                gap_word_t bit_idx = decoder.get_16();
				bm::gap_add_value(dst_block, bit_idx);
            } // for
        }
        break;
    case set_block_arrgap_egamma_inv:
    case set_block_arrgap_bienc_inv:
    case set_block_arrgap_bienc_inv_v2:
    case set_block_arrgap_egamma:
    case set_block_arrgap_bienc:
    case set_block_arrgap_bienc_v2:
        {
        	unsigned arr_len = read_id_list(decoder, block_type, id_array_);
            dst_block[0] = 0;
            unsigned gap_len =
                gap_set_array(dst_block, id_array_, arr_len);
            BM_ASSERT(gap_len == bm::gap_length(dst_block));
            (void)(gap_len);
        }
        break;
    case set_block_gap_egamma:
        {
            unsigned len = (gap_head >> 3);
            --len;
            // read gamma GAP block into a dest block
            *dst_block = gap_head;
            gap_word_t* gap_data_ptr = dst_block + 1;

            bit_in_type local(decoder);
        bit_in_type& bin = shared ? *shared : local;
            gap_word_t v = (gap_word_t)bin.gamma();
            gap_word_t gap_sum = *gap_data_ptr = (gap_word_t)(v - 1);
            for (unsigned i = 1; i < len; ++i)
            {
                v = (gap_word_t)bin.gamma();
                gap_sum = (gap_word_t)(gap_sum + v);
                *(++gap_data_ptr) = gap_sum;
            }
            dst_block[len+1] = bm::gap_max_bits - 1;
        }
        break;
    case set_block_gap_bienc:
        {
            unsigned len = (gap_head >> 3);
            *dst_block = gap_head;
            bm::gap_word_t min_v = decoder.get_16();
            dst_block[1] = min_v;
            bit_in_type local(decoder);
        bit_in_type& bin = shared ? *shared : local;
            bin.bic_decode_u16(&dst_block[2], len-2, min_v, 65535);
            dst_block[len] = bm::gap_max_bits - 1;
        }
        break;
    case set_block_gap_bienc_v2:
        {
            bm::gap_word_t min_v, max_v;
            unsigned len = (gap_head >> 3);
            bm::gap_word_t min8 = gap_head & bm::h2f_min_v_8bit;
            bm::gap_word_t tail8 = gap_head & bm::h2f_max_v_8bit;
            gap_head &= bm::gap_word_t(~(3 << 1)); // clear the flags
            if (min8)
                min_v = decoder.get_8();
            else
                min_v = decoder.get_16();
            if (tail8)
                max_v = decoder.get_8();
            else
                max_v = decoder.get_16();
            max_v = bm::gap_word_t(65535 - max_v); // tail correction

            dst_block[0] = gap_head;
            dst_block[1] = min_v;
            bit_in_type local(decoder);
        bit_in_type& bin = shared ? *shared : local;
            bin.bic_decode_u16(&dst_block[2], len-3, min_v, max_v);
            dst_block[len-1] = max_v;
            dst_block[len] = bm::gap_max_bits - 1;
        }
        break;
    case set_block_gap_bienc_v3s:
        {
            bm::gap_word_t min_v, max_v;
            BM_ASSERT(!gap_head);

            bit_in_type local(decoder);
        bit_in_type& bin = shared ? *shared : local;

            gap_head = (bm::gap_word_t) bin.delta16s();

            unsigned len = (gap_head >> 3);
            bm::gap_word_t min8 = gap_head & bm::h2f_min_v_8bit;
            bm::gap_word_t tail8 = gap_head & bm::h2f_max_v_8bit;
            gap_head &= bm::gap_word_t(~(3 << 1)); // clear the flags

            min_v = (bm::gap_word_t) ((min8) ? bin.gamma8() : bin.get_16_no());
            max_v = (bm::gap_word_t) ((tail8) ? bin.gamma8() :  bin.get_16_no());
            max_v = bm::gap_word_t(65535 - max_v); // tail correction

            dst_block[0] = gap_head;
            dst_block[1] = min_v;
            bin.bic_decode_u16(&dst_block[2], len-3, min_v, max_v);
            dst_block[len-1] = max_v;
            dst_block[len] = bm::gap_max_bits - 1;
        }
        break;
    case set_block_gap_bienc_v3:
        {
            bm::gap_word_t* ex0_arr = (bm::gap_word_t*) this->ex0_arr_;
            bm::gap_word_t min_v{0}, max_v{0}, min0{0}, min1{0};

            BM_ASSERT(gap_head == 0);

            bit_in_type local(decoder);
        bit_in_type& bin = shared ? *shared : local;

            unsigned char head_v3 = (unsigned char) bin.get_bits(8);
            gap_head = (bm::gap_word_t) bin.delta16s();
            unsigned len = (gap_head >> 3);
            dst_block[0] = gap_head & bm::gap_word_t(~(3 << 1)); // clear the flags

            unsigned ex0_cnt{0};
            if (head_v3 & bm::h3f_exceptions)
            {
                if (len < bm::gap_len_cut_off_v3)
                {
                    if (len > 1)
                    {
                        dst_block[1] = (bm::gap_word_t) bin.delta16s();
                        for (unsigned k = 2; k < len; ++k)
                        {
                            auto delta = bin.delta16s();
                            dst_block[k] = bm::gap_word_t(dst_block[k-1] + delta);
                            BM_ASSERT(dst_block[k] > dst_block[k-1]);
                            BM_ASSERT(dst_block[k] < 65535);
                        } // for k
                    }
                    dst_block[len] = bm::gap_max_bits - 1;
                }
                else
                {
                    bm::decode_min_max(bin, gap_head, head_v3, min_v, max_v);
                    dst_block[1] = min_v;
                    bm::decode_mins(bin, head_v3, min0, min1);
                    bin.bic_decode_u16(&dst_block[2], len-3, min_v+1, max_v);
                    dst_block[len-1] = max_v+1;
                    dst_block[len] = bm::gap_max_bits - 1;
                    bm::gap_restore_mins(dst_block, min0, min1);
                }

                unsigned h3f =
                    bin.decode_array(&ex0_arr[0], this->tb_wflags_, &ex0_cnt);
                bool restore_v = (h3f & bm::h3f_ex_arr_1);

                for (unsigned k = 0; k < ex0_cnt; ++k)
                    bm::gap_set_value(restore_v, dst_block, ex0_arr[k]);
                if (h3f & bm::h3f_ex_arr_ex_EOC) // end-of-chain
                {}
                else
                {
                    h3f =
                        bin.decode_array(&ex0_arr[0], this->tb_wflags_, &ex0_cnt);
                    BM_ASSERT(!restore_v == bool(h3f & bm::h3f_ex_arr_1));
                    restore_v = (h3f & bm::h3f_ex_arr_1);
                    for (unsigned k = 0; k < ex0_cnt; ++k)
                        bm::gap_set_value(restore_v, dst_block, ex0_arr[k]);
                    BM_ASSERT(h3f & bm::h3f_ex_arr_ex_EOC);
                }
            } // exceptions
            else
            {
                // no-exeptions decode
                {
                    bm::decode_min_max(bin, gap_head, head_v3, min_v, max_v);
                    dst_block[1] = min_v;
                    bm::decode_mins(bin, head_v3, min0,min1);
                    bin.bic_decode_u16(&dst_block[2], len-3, min_v+1, max_v);
                    dst_block[len-1] = max_v+1;
                    dst_block[len] = bm::gap_max_bits - 1;
                }
                if (min0 || min1)
                    bm::gap_restore_mins(dst_block, min0, min1);
            }

#ifdef BM_DBG_SERIAL
            unsigned char control = decoder.get_8();
            if (control != 0xFF)
            {
                std::cerr << "SERIALIZATION INTEGRITY!" << std::endl;
                #ifndef BM_NO_STL
                    throw std::logic_error(err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
            }
            BM_ASSERT(control == 0xFF);
            unsigned cnt_saved = decoder.get_16();

            auto cnt = bm::gap_bit_count(dst_block);
            BM_ASSERT(cnt == cnt_saved);
            if(cnt != cnt_saved)
            {
                std::cerr << "SERIALIZATION INTEGRITY!" << std::endl;
                #ifndef BM_NO_STL
                    throw std::logic_error(err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
                exit(1);
            }
#endif
        }
        break;

    case bm::set_block_gap_egamma_v3:
        {
        BM_ASSERT(gap_head == 0);

        bit_in_type local(decoder);
        bit_in_type& bin = shared ? *shared : local;
        unsigned len = bin.gamma() + 1;
        unsigned start_flag = bin.get_bit();
        unsigned use_gamma = bin.get_bit();

        dst_block[0] = gap_head = bm::gap_word_t((len << 3) | start_flag);
        if (use_gamma)
        {
            dst_block[1] = (bm::gap_word_t) bin.gamma8();
            BM_ASSERT(dst_block[1] < 65535);
            bm::gap_word_t prev = dst_block[1];
            for( unsigned i = 2; i < len; ++i)
            {
                unsigned delta = bin.gamma8();
                dst_block[i] = (bm::gap_word_t)(prev + delta);
                BM_ASSERT(dst_block[i] > dst_block[i-1]);
                prev = dst_block[i];
            } // for i
        }
        else
        {
            for(unsigned i = 1; i < len; ++i)
            {
                dst_block[i] = (bm::gap_word_t) bin.get_16_no();
                BM_ASSERT(i==1 || (dst_block[i-1] < dst_block[i]));
            } // for i
        }
        dst_block[len] = bm::gap_max_bits - 1;
        }
        break;

    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    }

    if (block_type == set_block_arrgap_egamma_inv || 
        block_type == set_block_arrgap_inv ||
        block_type == set_block_arrgap_bienc_inv)
    {
        bm::gap_invert(dst_block);
    }
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
typename deseriaizer_base<DEC, BLOCK_IDX, Alloc>::block_idx_type
deseriaizer_base<DEC, BLOCK_IDX, Alloc>::try_skip(
                                        decoder_type&   decoder,
                                        block_idx_type nb,
                                        block_idx_type expect_nb) BMNOEXCEPT
{
    if (skip_offset_) // skip bookmark is available
    {
        const unsigned char* save_pos = decoder.get_pos(); // save position

        if (save_pos > skip_pos_) // checkpoint passed
        {
            skip_offset_ = 0;
            return false;
        }
        decoder.set_pos(skip_pos_);

        unsigned char sync_mark = decoder.get_8();
        block_idx_type nb_sync;
        switch (sync_mark)
        {
        case set_nb_sync_mark8:
            nb_sync = decoder.get_8();
            break;
        case set_nb_sync_mark16:
            nb_sync = decoder.get_16();
            break;
        case set_nb_sync_mark24:
            nb_sync = decoder.get_24();
            break;
        case set_nb_sync_mark32:
            nb_sync = decoder.get_32();
            break;
        case set_nb_sync_mark48:
            nb_sync = block_idx_type(decoder.get_48());
            #ifndef BM64ADDR
                BM_ASSERT(0);
                decoder.set_pos(save_pos);
                skip_offset_ = 0;
                return 0; // invalid bookmark from 64-bit serialization
            #endif
            break;
        case set_nb_sync_mark64:
            nb_sync = block_idx_type(decoder.get_64());
            #ifndef BM64ADDR
                BM_ASSERT(0);
                decoder.set_pos(save_pos);
                skip_offset_ = 0;
                return 0; // invalid bookmark from 64-bit serialization
            #endif
            break;
        default:
            BM_ASSERT(0);
            decoder.set_pos(save_pos);
            skip_offset_ = 0;
            return 0;
        } // switch

        nb_sync += nb;
        if (nb_sync <= expect_nb) // within reach
        {
            skip_offset_ = 0;
            return nb_sync;
        }
        skip_offset_ = 0;
        decoder.set_pos(save_pos);
    }
    return 0;
}


// -------------------------------------------------------------------------

template<class BV, class DEC>
deserializer<BV, DEC>::deserializer()
: ref_vect_(0),
  xor_block_(0),
  or_block_(0),
  or_block_idx_(0),
  is_range_set_(0),
  deserialization_index_out_(0),
  deserialization_index_in_(0),
  block_digest_in_(0)
{
    temp_block_ = alloc_.alloc_bit_block();
    this->ex0_arr_ = alloc_.alloc_bit_block(tmp_buff_alloc_factor);
    this->ex1_arr_ = alloc_.alloc_bit_block(tmp_buff_alloc_factor);

    block_positions_.resize(bm::gap_max_bits);
    this->id_array_ = block_positions_.data();

    sb_bit_idx_arr_.resize(bm::gap_max_bits);
    this->sb_id_array_ = sb_bit_idx_arr_.data();

    gap_temp_block_.resize(bm::gap_max_bits);

    alloc_.set_pool(&pool_);
}

template<class BV, class DEC>
deserializer<BV, DEC>::~deserializer()
{
     alloc_.free_bit_block(temp_block_);
     if (xor_block_)
        alloc_.free_bit_block(xor_block_, 2);
    if (this->ex0_arr_)
        alloc_.free_bit_block(this->ex0_arr_, tmp_buff_alloc_factor);
    if (this->ex1_arr_)
        alloc_.free_bit_block(this->ex1_arr_, tmp_buff_alloc_factor);
    BM_ASSERT(!or_block_);
}

template<class BV, class DEC>
void deserializer<BV, DEC>::set_ref_vectors(const bv_ref_vector_type* ref_vect)
{
    ref_vect_ = ref_vect;
    if (ref_vect_ && !xor_block_)
        xor_block_ = alloc_.alloc_bit_block(2);
}

template<class BV, class DEC>
void 
deserializer<BV, DEC>::deserialize_gap(unsigned char btype,
                                       decoder_type&  dec,
                                       bvector_type&  bv,
                                       blocks_manager_type& bman,
                                       block_idx_type nb,
                                       bm::word_t*    blk)
{
    gap_word_t gap_head; 
    bm::gap_word_t* gap_temp_block = gap_temp_block_.data();

    bool inv_flag = false;
    unsigned i0, j0;
    bm::get_block_coord(nb, i0, j0);
    bman.reserve_top_blocks(i0+1);
    bman.check_alloc_top_subblock(i0);

    switch (btype)
    {
    case set_block_gap: 
        BM_FALLTHROUGH;
    case set_block_gapbit:
    {
        gap_head = (gap_word_t)
            (sizeof(gap_word_t) == 2 ? dec.get_16() : dec.get_32());

        unsigned len = gap_length(&gap_head);
        int level = gap_calc_level(len, bman.glen());
        --len;
        if (level == -1)  // Too big to be GAP: convert to BIT block
        {
            *gap_temp_block = gap_head;
            dec.get_16(gap_temp_block+1, len - 1);
            gap_temp_block[len] = gap_max_bits - 1;

            if (blk == 0)  // block does not exist yet
            {
                blk = bman.get_allocator().alloc_bit_block();
                bman.set_block(nb, blk);
                gap_convert_to_bitset(blk, gap_temp_block);
            }
            else  // We have some data already here. Apply OR operation.
            {
                gap_convert_to_bitset(temp_block_, 
                                      gap_temp_block);
                bv.combine_operation_block_or(i0, j0, blk, temp_block_);
            }
            return;
        } // level == -1

        set_gap_level(&gap_head, level);

        if (blk == 0)
        {
            BM_ASSERT(level >= 0);
            gap_word_t* gap_blk = 
              bman.get_allocator().alloc_gap_block(unsigned(level), bman.glen());
            gap_word_t* gap_blk_ptr = BMGAP_PTR(gap_blk);
            *gap_blk_ptr = gap_head;
            bm::set_gap_level(gap_blk_ptr, level);
            blk = bman.set_block(nb, (bm::word_t*)BMPTR_SETBIT0(gap_blk));
            BM_ASSERT(blk == 0);
            
            if (len > 1)
                dec.get_16(gap_blk + 1, len - 1);
            gap_blk[len] = bm::gap_max_bits - 1;
        }
        else // target block exists
        {
            // read GAP block into a temp memory and perform OR
            *gap_temp_block = gap_head;
            dec.get_16(gap_temp_block + 1, len - 1);
            gap_temp_block[len] = bm::gap_max_bits - 1;
            break;
        }
        return;
    }
    case set_block_arrgap_bienc_inv_v2:
        inv_flag = true;
        BM_FALLTHROUGH;
    case set_block_arrgap: 
        BM_FALLTHROUGH;
    case set_block_arrgap_egamma:
        BM_FALLTHROUGH;
    case set_block_arrgap_bienc:
        BM_FALLTHROUGH;
    case set_block_arrgap_bienc_v2:
        {
        	unsigned arr_len = this->read_id_list(dec, btype, this->id_array_);
            gap_temp_block[0] = 0; // reset unused bits in gap header
            unsigned gap_len =
              bm::gap_set_array(gap_temp_block, this->id_array_, arr_len);
            if (inv_flag)
                bm::gap_invert(gap_temp_block);
            
            BM_ASSERT(gap_len == bm::gap_length(gap_temp_block));
            int level = bm::gap_calc_level(gap_len, bman.glen());
            if (level == -1)  // Too big to be GAP: convert to BIT block
            {
                bm::gap_convert_to_bitset(temp_block_, gap_temp_block);
                bv.combine_operation_block_or(i0, j0, blk, temp_block_);
                return;
            }
            break;
        }
    case set_block_gap_egamma:            
        gap_head = dec.get_16();
        BM_FALLTHROUGH;
    case set_block_arrgap_egamma_inv:
        BM_FALLTHROUGH;
    case set_block_arrgap_inv:
        BM_FALLTHROUGH;
    case set_block_arrgap_bienc_inv:
        this->read_gap_block(dec, btype, gap_temp_block, gap_head);
        break;
    case bm::set_block_gap_bienc:
        BM_FALLTHROUGH;
    case bm::set_block_gap_bienc_v2:
        gap_head = dec.get_16();
        this->read_gap_block(dec, btype, gap_temp_block, gap_head);
        break;
    case bm::set_block_gap_bienc_v3:
        gap_head = 0; // dec.get_16();
        this->read_gap_block(dec, btype, gap_temp_block, gap_head);
        break;
    case bm::set_block_gap_bienc_v3s:
        gap_head = 0; // dec.get_16();
        this->read_gap_block(dec, btype, gap_temp_block, gap_head);
        break;
    case bm::set_block_gap_egamma_v3:
        gap_head = 0;
        this->read_gap_block(dec, btype, gap_temp_block, gap_head);
        break;
    case bm::set_block_gap_xor_framed:
        gap_head = 0;
        this->read_gap_block(dec, btype, gap_temp_block, gap_head);
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    }

    if (x_ref_d64_) // this is a delayed bit-XOR to be played here
    {   // deoptimize the operation it will turn to bit block anyways
        if (!blk)
        {
            blk = bman.get_allocator().alloc_bit_block();
            bm::gap_convert_to_bitset(blk, gap_temp_block);
            bman.set_block_ptr(i0, j0, blk);
        }
        else
        {
            bm::gap_convert_to_bitset(temp_block_, gap_temp_block);
            bv.combine_operation_block_or(i0, j0, blk, temp_block_);
        }
    }
    else
    {
        bm::word_t* tmp_blk = (bm::word_t*)gap_temp_block;
        BMSET_PTRGAP(tmp_blk);
        bv.combine_operation_block_or(i0, j0, blk, tmp_blk);
    }
}

template<class BV, class DEC>
void deserializer<BV, DEC>::decode_bit_block(unsigned char btype,
                              decoder_type&        dec,
                              blocks_manager_type& bman,
                              block_idx_type       nb,
                              bm::word_t*          blk)
{
    if (!blk)
    {
        blk = bman.get_allocator().alloc_bit_block();
        bman.set_block(nb, blk);
        bm::bit_block_set(blk, 0);
    }
    else
    if (BM_IS_GAP(blk))
        blk = bman.deoptimize_block(nb);
    
    BM_ASSERT(blk != temp_block_);
    
    switch (btype)
    {
    case set_block_arrbit_inv:
        if (IS_FULL_BLOCK(blk))
            blk = bman.deoptimize_block(nb);
        bm::bit_block_set(temp_block_, ~0u);
        {
            gap_word_t len = dec.get_16();
            for (unsigned k = 0; k < len; ++k)
            {
                gap_word_t bit_idx = dec.get_16();
                bm::clear_bit(temp_block_, bit_idx);
            } // for
        }
        bm::bit_block_or(blk, temp_block_);
        break;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        this->read_bic_arr(dec, blk, btype);
        break;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        BM_ASSERT(blk != temp_block_);
        if (IS_FULL_BLOCK(blk))
            blk = bman.deoptimize_block(nb);
        // TODO: optimization
        bm::bit_block_set(temp_block_, 0);
        this->read_bic_arr(dec, temp_block_, btype);
        bm::bit_invert(temp_block_);
        bm::bit_block_or(blk, temp_block_);
        break;
    case bm::set_block_bitgap_bienc:
        this->read_bic_gap(dec, blk);
        break;
    case bm::set_block_bit_digest0:
        this->read_digest0_block(dec, blk);
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
}

// Normalize completed blocks only: pending reference XOR still owns its residual.
template<class BV, class DEC>
void deserializer<BV, DEC>::normalize_decoded_blocks(
    blocks_manager_type& bman, block_idx_type first, block_idx_type last)
{
    if (!normalize_gap_) return;
    if (is_range_set_)
    {
        const block_idx_type range_first = idx_from_ >> bm::set_block_shift;
        first = first < range_first ? range_first : first;
        last = bm::min_value(last, block_idx_type(idx_to_ >> bm::set_block_shift));
    }
    for (block_idx_type nb = first; nb <= last; ++nb)
    {
        if (x_ref_d64_ && nb == x_nb_) continue;
        unsigned i, j;
        bm::get_block_coord(nb, i, j);
        bman.optimize_block(i, j, bman.get_block_ptr(i, j), temp_block_,
                            bvector_type::opt_compress, 0);
    }
}

template<class BV, class DEC>
unsigned deserializer<BV, DEC>::merge_selective_sblock(
    bvector_type& bv, unsigned sb, unsigned len)
{
    const unsigned* arr = this->large_sb_ids_.data();
    const block_idx_type base = block_idx_type(sb) * bm::set_sub_array_size;
    unsigned pos = 0;
    unsigned count = 0;
    for (unsigned j = 0; j < bm::set_sub_array_size; ++j)
    {
        const unsigned begin = pos;
        while (pos < len && (arr[pos] >> bm::set_block_shift) == j)
        {
            ++pos;
        } // while pos
        const bool inv = this->sb_polarity_.test(j);
        if (!inv && begin == pos)
        {
            continue;
        }
        const block_idx_type nb = base + j;
        const size_type first = size_type(nb) << bm::set_block_shift;
        const size_type last = bm::min_value(size_type(first + bm::set_block_mask),
                                             size_type(bm::id_max - 1));
        count += inv ? unsigned(last - first + 1) - (pos - begin) : pos - begin;
        if (is_range_set_ && (idx_to_ < first || idx_from_ > last))
        {
            continue;
        }
        const auto left = is_range_set_ && idx_from_ > first ? idx_from_ : first;
        const auto right = is_range_set_ && idx_to_ < last ? idx_to_ : last;
        if (!inv)
        {
            for (unsigned k = begin; k < pos; ++k)
            {
                const size_type id = first + (arr[k] & bm::set_block_mask);
                if (id >= left && id <= right)
                {
                    bv.set_bit_no_check(id);
                }
            } // for k
        }
        else if (begin == pos)
        {
            bv.set_range(left, right);
        }
        else
        {
            // A hole must never clear a bit already present in the OR target.
            bm::bit_block_set(temp_block_, 0);
            bm::or_bit_block(temp_block_, unsigned(left - first), unsigned(right - left + 1));
            for (unsigned k = begin; k < pos; ++k)
            {
                bm::clear_bit(temp_block_, arr[k] & bm::set_block_mask);
            } // for k
            bv.combine_operation_with_block(nb, temp_block_, 0, bm::BM_OR);
        }
    } // for j
    normalize_decoded_blocks(bv.get_blocks_manager(), base, base + bm::set_sub_array_size - 1);
    return count;
}

template<class BV, class DEC>
void deserializer<BV, DEC>::decode_arr_sblock(unsigned char  btype,
                                              decoder_type&  dec,
                                              bvector_type&  bv,
                                              unsigned expected_sb)
{
    unsigned sb;
    unsigned* arr = this->sb_id_array_;

    const unsigned char* rec_begin = sblock_bic_records_ ? dec.get_pos() : 0;
    unsigned len = this->read_bic_sb_arr(dec, btype, arr, &sb);
    if (btype == bm::set_sblock_bienc_selective)
    {
        bm::serialization_require(sb == expected_sb);
        const unsigned count = merge_selective_sblock(bv, sb, len);
        if (sblock_bic_records_)
        {
            sblock_bic_records_->push_back({count, unsigned(dec.get_pos() - rec_begin) + 1});
        }
        return;
    }
    if (btype==bm::set_sblock_bienc_large ||
        btype==bm::set_sblock_bienc_wave_hierarchical)
    {
        arr=this->sb_id_array_;
    }
    if(btype==bm::set_sblock_bienc_large && this->large_sb_inverse_)
    {
        // Opcode 98 (bm::set_sblock_bienc_large) may list zero positions.
        // Reconstruct the intervening one ranges, clipped to the request.
        const size_type first=size_type(sb)*bm::set_sub_total_bits;
        const size_type last=bm::min_value(size_type(first+bm::set_sub_total_bits-1),size_type(bm::id_max-1));
        size_type next=first;
        auto set_ones = [&](size_type a, size_type b)
        {
            if (is_range_set_)
            {
                a = a < idx_from_ ? idx_from_ : a;
                b = bm::min_value(b, idx_to_);
            }
            if (a <= b)
            {
                bv.set_range(a, b);
            }
        };
        for (unsigned k = 0; k < len; ++k)
        {
            const size_type zero = first + arr[k];
            bm::serialization_require(zero <= last);
            if (next < zero)
            {
                set_ones(next, zero - 1);
            }
            next = zero + 1;
        } // for k
        if(next<=last)set_ones(next,last);
        normalize_decoded_blocks(bv.get_blocks_manager(),
            block_idx_type(sb) * bm::set_sub_array_size,
            (block_idx_type(sb) + 1) * bm::set_sub_array_size - 1);
        if(sblock_bic_records_)sblock_bic_records_->push_back(
            {unsigned(last-first+1)-len,unsigned(dec.get_pos()-rec_begin)+1});
        return;
    }
    if (btype == bm::set_sblock_bienc_wave_hierarchical &&
        !this->wave_full_.empty())
    {
        // Restore FULL blocks separately from the decoded individual positions.
        const size_type first = size_type(sb) * bm::set_sub_total_bits;
        for (unsigned block : this->wave_full_)
        {
            size_type lo = first + size_type(block) * bm::gap_max_bits;
            size_type hi = lo + bm::gap_max_bits - 1;
            if (is_range_set_)
            {
                lo = lo < idx_from_ ? idx_from_ : lo;
                hi = bm::min_value(hi, idx_to_);
            }
            if (lo <= hi)
            {
                bv.set_range(lo, hi);
            }
        } // for block
    }
    if (sblock_bic_records_)
        sblock_bic_records_->push_back(
            {len + (btype == bm::set_sblock_bienc_wave_hierarchical ?
                    unsigned(this->wave_full_.size()) * bm::gap_max_bits : 0u),
             unsigned(dec.get_pos() - rec_begin) + 1});

    const typename BV::size_type sb_max_bc = bm::set_sub_array_size * bm::gap_max_bits;
    typename BV::size_type from = sb * sb_max_bc;
    if (is_range_set_)
    {
        for (typename BV::size_type i = 0; i < len; ++i)
        {
            typename BV::size_type idx = from + arr[i];
            if (idx > idx_to_)
                break;
            if (idx < idx_from_)
                continue;
            bv.set_bit_no_check(idx);
        } // for
    }
    else // range restriction is not set
    {
        for (typename BV::size_type i = 0; i < len; ++i)
        {
            typename BV::size_type idx = from + arr[i];
            bv.set_bit_no_check(idx);
        } // for
    }
    normalize_decoded_blocks(bv.get_blocks_manager(),
        block_idx_type(sb) * bm::set_sub_array_size,
        (block_idx_type(sb) + 1) * bm::set_sub_array_size - 1);
}


template<class BV, class DEC>
void deserializer<BV, DEC>::decode_block_bit(decoder_type& dec,
                                             bvector_type&  bv,
                                             block_idx_type nb,
                                             bm::word_t* blk)
{
    if (!blk)
    {
        blocks_manager_type& bman = bv.get_blocks_manager();
        blk = bman.get_allocator().alloc_bit_block();
        bman.set_block(nb, blk);
        dec.get_32(blk, bm::set_block_size);
    }
    else
    {
        dec.get_32(temp_block_, bm::set_block_size);
        bv.combine_operation_with_block(nb, temp_block_, 0, BM_OR);
    }
}

template<class BV, class DEC>
void deserializer<BV, DEC>::decode_block_bit_interval(decoder_type& dec,
                                                      bvector_type&  bv,
                                                      block_idx_type nb,
                                                      bm::word_t* blk)
{
    unsigned head_idx = dec.get_16();
    unsigned tail_idx = dec.get_16();
    if (!blk)
    {
        blocks_manager_type& bman = bv.get_blocks_manager();
        blk = bman.get_allocator().alloc_bit_block();
        bman.set_block(nb, blk);
        for (unsigned k = 0; k < head_idx; ++k)
            blk[k] = 0;
        dec.get_32(blk + head_idx, tail_idx - head_idx + 1);
        for (unsigned j = tail_idx + 1; j < bm::set_block_size; ++j)
            blk[j] = 0;
    }
    else
    {
        bm::bit_block_set(temp_block_, 0);
        dec.get_32(temp_block_ + head_idx, tail_idx - head_idx + 1);
        bv.combine_operation_with_block(nb, temp_block_, 0, BM_OR);
    }
}

template<class BV, class DEC>
void deserializer<BV, DEC>::decode_arrbit(decoder_type& dec,
                                          bvector_type&  bv,
                                          block_idx_type nb,
                                          bm::word_t* blk)
{
    blocks_manager_type& bman = bv.get_blocks_manager();
    bm::gap_word_t len = dec.get_16();
    if (BM_IS_GAP(blk))
    {
        blk = bman.deoptimize_block(nb);
    }
    else
    {
        if (!blk)  // block does not exists yet
        {
            blk = bman.get_allocator().alloc_bit_block();
            bm::bit_block_set(blk, 0);
            bman.set_block(nb, blk);
        }
        else
            if (IS_FULL_BLOCK(blk)) // nothing to do
            {
                for (unsigned k = 0; k < len; ++k) // dry read
                    dec.get_16();
                return;
            }
    }
    // Get the array one by one and set the bits.
    for (unsigned k = 0; k < len; ++k)
    {
        gap_word_t bit_idx = dec.get_16();
        bm::set_bit(blk, bit_idx);
    }
}



// RAM adapter keeps the historical pointer API and consumed-size semantics.
template<class DEC> class memory_deserialization_source
{
public:
    enum { streaming = false };
    explicit memory_deserialization_source(const unsigned char* data)
        : data_(data), dec_(data) {}
    DEC& get_decoder() BMNOEXCEPT { return dec_; }
    bool prepare(size_t) BMNOEXCEPT { return true; }
    size_t tell() const BMNOEXCEPT { return dec_.size(); }
    bool seek(size_t pos) BMNOEXCEPT { dec_.set_pos(data_ + pos); return true; }
private:
    const unsigned char* data_;
    DEC dec_;
};

template<class BV, class DEC>
size_t deserializer<BV, DEC>::deserialize(bvector_type&        bv,
                                          const unsigned char* buf,
                                          bm::word_t*          /*temp_block*/)
{
    memory_deserialization_source<DEC> in(buf);
    return deserialize_from(bv, in);
}

template<class BV, class DEC>
template<class IN>
size_t deserializer<BV, DEC>::deserialize_from(bvector_type& bv, IN& in,
                                               bool stop_at_range)
{
    const deserialization_index_type* dindex_in = deserialization_index_in_;
    const bool digest_skip = dindex_in && block_digest_in_;
    const block_idx_type first_block =
        is_range_set_ ? idx_from_ >> bm::set_block_shift : 0;
    if (digest_skip && bv.is_ro())
        bv.clear(true);

    normalize_gap_ = bv.empty();
    blocks_manager_type& bman = bv.get_blocks_manager();
    if (!bman.is_init())
    {
        auto bc = bman.compute_top_block_size(bm::id_max-1);
        bman.init_tree(bc);
    }
    bm::word_t* temp_block = temp_block_;
    bm::strategy  strat = bv.get_new_blocks_strat();
    //bv.set_new_blocks_strat(BM_GAP);
    typename bvector_type::mem_pool_guard mp_guard_bv;
    mp_guard_bv.assign_if_not_set(pool_, bv);


    decoder_type& dec = in.get_decoder();
    if (!in.prepare(64)) return size_t(-1);
    bool scan_tail = false;
    size_t skip_position = 0;
    this->skip_offset_ = 0;
    this->bookmark_idx_ = 0;
    if (deserialization_index_out_)
        deserialization_index_out_->clear();
    size_t marker_idx = 0;
    if (record_block_starts_) record_block_starts_->clear();

    // Reading the serialization header
    //
    unsigned char header_flag =  dec.get_8();
    if (!(header_flag & BM_HM_NO_BO))
    {
        /*ByteOrder bo = (bm::ByteOrder)*/dec.get_8();
    }
    if (header_flag & BM_HM_64_BIT)
    {
    #ifndef BM64ADDR
        BM_ASSERT(0); // 64-bit address vector cannot read on 32
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    #endif
    }

    if (header_flag & BM_HM_ID_LIST)
    {
        // special case: the next comes plain list of integers
        if (header_flag & BM_HM_RESIZE)
        {
            block_idx_type bv_size;
            if (header_flag & BM_HM_64_BIT)
            {
                BM_ASSERT(sizeof(block_idx_type)==8);
                bv_size = (block_idx_type)dec.get_64();
            }
            else
                bv_size = dec.get_32();
            if (bv_size > bv.size())
                bv.resize(bv_size);
        }
        for (unsigned cnt = dec.get_32(); cnt; --cnt)
        {
            if (!in.prepare(4)) return size_t(-1);
            bm::id_t idx = dec.get_32();
            if (!deserialization_index_out_ &&
                (idx >> bm::set_block_shift) >= first_block)
            {
                bv.set(idx);
            }
        } // for
        if (normalize_gap_ && !deserialization_index_out_)
            bv.optimize(temp_block_, bvector_type::opt_compress);
        // -1 for compatibility with other deserialization branches
        size_t read_size = in.tell() - (IN::streaming ? 0 : 1);
        if (deserialization_index_out_)
            deserialization_index_out_->set_serialized_size(read_size);
        return read_size;
    }

    if (!(header_flag & BM_HM_NO_GAPL))
    {
        for (unsigned k = 0; k < bm::gap_levels; ++k) // read GAP levels
        {
            /*glevels[i] =*/ dec.get_16();
        }
    }
    if (header_flag & BM_HM_RESIZE)
    {
        block_idx_type bv_size;
        if (header_flag & BM_HM_64_BIT)
        {
            // 64-bit vector cannot be deserialized into 32-bit
            BM_ASSERT(sizeof(block_idx_type)==8);
            bv_size = (block_idx_type)dec.get_64();
            #ifndef BM64ADDR
                #ifndef BM_NO_STL
                    throw std::logic_error(this->err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
            #endif
        }
        else
            bv_size = dec.get_32();
        if (bv_size > bv.size())
            bv.resize(bv_size);
    }

    if (header_flag & BM_HM_HXOR) // XOR compression mode
    {
        // Header-driven/index-only decoding can reach this without set_ref_vectors().
        // Match its two-block workspace and the destructor's deallocation size;
        // allocating one block here made XOR opcode profiling fail in -svser
        // when the debug allocator checked the size supplied at destruction.
        if (!xor_block_)
            xor_block_ = alloc_.alloc_bit_block(2);
    }

    bv.set_new_blocks_strat(bm::BM_GAP); // minimize deserialization footprint

    size_type full_blocks = 0;

    // reference XOR compression FSM fields
    //
    xor_reset();

    unsigned row_idx(0);

    block_idx_type nb_sync;

    unsigned char btype = bm::set_block_end;
    block_idx_type nb;
    unsigned i0, j0;
#ifdef BM_TRACE_DES
size_t dec_last_size = in.tell();
std::cout << "size=" << dec_last_size;
#endif
    block_idx_type nb_i = 0;
    bool early_deserialization_exit = false;
    if (digest_skip)
    {
        block_idx_type target_nb = 0;
        bool have_target = false;
        if (is_range_set_)
        {
            target_nb = first_block;
            have_target = true;
        }
        else
        {
            size_type first_nb;
            if (block_digest_in_->find(first_nb))
            {
                target_nb = block_idx_type(first_nb);
                have_target = true;
            }
        }

        if (have_target)
        {
            block_idx_type bookmark_nb;
            block_idx_type bookmark_target_nb;
            size_t bookmark_pos;
            if (dindex_in->find_bookmark_target(target_nb,
                                                bookmark_nb,
                                                bookmark_target_nb,
                                                bookmark_pos))
            {
                this->bookmark_idx_ = bookmark_nb;
                if (!in.seek(bookmark_pos)) return size_t(-1);
                nb_i = bookmark_target_nb;
            }
            else
            if (dindex_in->find_bookmark(target_nb, bookmark_nb, bookmark_pos))
            {
                if (!in.seek(bookmark_pos)) return size_t(-1);
                nb_i = bookmark_nb;
            }
        }
    }

    do
    {
        if (is_range_set_ && !scan_tail)
        {
            block_idx_type nb_to = (idx_to_ >> bm::set_block_shift);
            if (nb_i > nb_to)
            {
                early_deserialization_exit = true;
                if (!IN::streaming || stop_at_range)
                {
                    break;
                }
                if (x_ref_d64_) xor_decode(bman);
                scan_tail = true; // parse to the physical end without storing bits
            }
        }
        size_t marker_pos = in.tell();
        if (!in.prepare(1)) return size_t(-1);
        btype = dec.get_8();
        // Conservative format bounds, including legacy gamma/array encodings.
        // A superblock contains at most 65536 unsigned indices; other records
        // contain at most 65536 16-bit values, with coding and header overhead.
        size_t record_bound = 8 * bm::set_block_size * sizeof(bm::word_t) + 1024;
        if (btype == bm::set_sblock_bienc || btype == bm::set_sblock_bienc_v3 ||
            btype == bm::set_sblock_bienc_adaptive ||
            btype == bm::set_sblock_bienc_wave_hierarchical ||
            btype == bm::set_sblock_bienc_wave_runs ||
            btype == set_block_arrbit || btype == bm::set_block_arrbit_inv ||
            btype == set_block_arrgap || btype == set_block_arrgap_inv ||
            btype == set_block_arrgap_egamma || btype == set_block_arrgap_egamma_inv)
            record_bound = size_t(65536) * sizeof(unsigned) + 1024;
        if (btype == bm::set_sblock_bienc_wave_hierarchical)
        {
            if (!in.prepare(8)) return size_t(-1);
            decoder_type probe = dec;
            bm::bit_in<decoder_type> prefix(probe);
            prefix.get_bits(8);
            if (prefix.get_bits(1))
            {
                record_bound = size_t(131071) * sizeof(unsigned) + 1024;
            }
        }
        if (btype == bm::set_sblock_bienc_selective && IN::streaming)
        {
            // Descriptor, up to four H64 words and the literal-count prefix.
            if (!in.prepare(48))
            {
                return size_t(-1);
            }
            decoder_type probe = dec;
            bm::sblock_polarity_map polarity;
            polarity.decode(probe);
            bm::bit_in<decoder_type> prefix(probe);
            bm::serialization_require(prefix.get_bits(1) == 1);
            const unsigned flags = prefix.get_bits(8);
            const unsigned count = flags & bm::sblock_large_format::range3 ?
                prefix.get_24_no() : prefix.get_16_no();
            bm::serialization_require(count <= bm::set_sub_total_bits / 2);
            record_bound = size_t(count) * sizeof(unsigned) + 1024;
        }
        if (btype==bm::set_sblock_bienc_large)
        {
            // Peek only the fixed prefix to size the bounded stream window to
            // the actual list, rather than reserving the 24-bit maximum.
            if(!in.prepare(8))return size_t(-1);
            decoder_type probe=dec;bm::bit_in<decoder_type> prefix(probe);
            bool inverse=bool(prefix.get_bits(1));unsigned flags=prefix.get_bits(8);
            unsigned count=inverse?((flags&bm::sblock_large_format::range3)?prefix.get_24_no():prefix.get_16_no()):bm::sblock_large_format::minimum+
                ((flags&bm::sblock_large_format::range3)?bm::sblock_large_format::minimum:0)+prefix.get_16_no();
            record_bound=size_t(count)*sizeof(unsigned)+1024;
        }
        if (!in.prepare(record_bound)) return size_t(-1);
        
        // --------------------------------------------------------------
        // marker index build up here
        if (record_block_starts_) record_block_starts_->push_back(nb_i);
        if (deserialization_index_out_)
        {
            if (is_skip_marker(btype))
                deserialization_index_out_->add_marker_offset(marker_pos);
            if (is_bookmark_marker(btype))
                deserialization_index_out_->add_bookmark(nb_i, marker_pos);
        }
        
        // XOR dependencies stay at the same block coordinate across planes.
        // Consume the entire prefix record without setting up delayed XOR or
        // borrowing an existing OR target. Keep the first partial block intact.
        const bool scan_prefix = nb_i < first_block;
        BM_ASSERT(!scan_prefix || !x_ref_d64_);
        if (btype == bm::set_block_xor_parallel_gather || btype == bm::set_block_xor_ref_shared)
        {
            // Shared layouts put the residual before gamma-coded reference
            // coordinates in one bit stream. Decode even when only scanning.
            if (x_ref_d64_)
            {
                xor_decode(bman);
            }
            const bool single = btype == bm::set_block_xor_ref_shared;
            const unsigned flags = single ? 3u : dec.get_8();
            const auto mask = dec.get_h64();
            bm::serialization_require(flags <= 3 && mask);
            const unsigned residual_op = dec.get_8();
            bm::bit_in<decoder_type> bits(dec);
            const bool restore = !deserialization_index_out_ && !scan_tail &&
                                 !scan_prefix && is_block_requested(nb_i);
            joint_residual(residual_op, dec, bits, restore ? temp_block_ : nullptr);
            auto base = gather_target_id_;
            if (restore && (flags & 2) && base == bv_ref_vector_type::not_found())
            {
                bm::serialization_require(ref_vect_ != nullptr);
                auto index = ref_vect_->find_bv(&bv);
                bm::serialization_require(index != ref_vect_->not_found());
                base = ref_vect_->get_row_idx(index);
            }
            bm::id64_t inversions = 0;
            // The mask selects same-position waves; a single-reference record
            // assigns its one row and polarity to the entire mask.
            for (unsigned wave = 0; wave < 64; ++wave)
            {
                const auto bit = bm::id64_t(1) << wave;
                if (!(mask & bit)) continue;
                const unsigned delta = bits.gamma();
                bm::serialization_require(delta != 0);
                const auto selected = single ? mask : bit;
                if ((flags & 1) && bits.get_bit())
                {
                    inversions |= selected;
                }
                if (restore)
                {
                    bm::serialization_require(delta && (!(flags & 2) || base <= ~size_type(0) - delta));
                    const auto id = (flags & 2) ? base + delta : delta - 1;
                    bm::serialization_require(ref_vect_ && ref_vect_->find(id) != ref_vect_->not_found());
                    auto& entry = xor_chain_[xor_chain_size_++];
                    entry.ref_idx = id;
                    entry.xor_d64 = selected;
                }
                if (single)
                {
                    break;
                }
            } // for wave
            // Rebuild the source before OR-ing it into an existing destination.
            if (restore)
            {
                x_nb_ = nb_i;
                xor_decode_chain(temp_block_);
                for (unsigned wave = 0; wave < 64; ++wave)
                {
                    if ((inversions >> wave) & 1)
                    {
                        for (unsigned j = 0; j < 32; ++j)
                        {
                            temp_block_[wave * 32 + j] ^= ~0u;
                        } // for j
                    }
                } // for wave
                bv.combine_operation_with_block(nb_i, temp_block_, 0, BM_OR);
                normalize_decoded_blocks(bman, nb_i, nb_i);
                xor_reset();
            }
            ++nb_i;
            continue;
        }

        if (btype & (1 << 7)) // check if short zero-run packed here
        {
            nb = btype & ~(1 << 7);
            BM_ASSERT(nb);
            nb_i += nb;
            continue;
        }
        bm::get_block_coord(nb_i, i0, j0);
        bm::word_t* blk = bman.get_block_ptr(i0, j0);
        
        // here we evaluate if we can skip forward (gather deserialization)
        //
        bool skip_payload = !scan_tail && digest_skip && !is_block_requested(nb_i);
        if (skip_payload && is_single_block_payload_marker(btype))
        {
            size_type next_requested_nb;
            if (block_digest_in_->find(size_type(nb_i + 1), next_requested_nb))
            {
                block_idx_type bookmark_nb;
                block_idx_type bookmark_target_nb;
                size_t bookmark_pos;
                if (dindex_in->find_bookmark_target(block_idx_type(next_requested_nb),
                                                    bookmark_nb,
                                                    bookmark_target_nb,
                                                    bookmark_pos) &&
                                        bookmark_target_nb > nb_i)
                {
                    if (x_ref_d64_) // flush delayed XOR before seeking forward
                        xor_decode(bman);
                    this->bookmark_idx_ = bookmark_nb;
                    if (!in.seek(bookmark_pos)) return size_t(-1);
                    nb_i = bookmark_target_nb;
                    continue;
                }
                if (dindex_in->find_bookmark(block_idx_type(next_requested_nb),
                                             bookmark_nb, bookmark_pos) &&
                                        bookmark_nb > nb_i)
                {
                    if (x_ref_d64_) // flush delayed XOR before seeking forward
                        xor_decode(bman);
                    if (!in.seek(bookmark_pos)) return size_t(-1);
                    nb_i = bookmark_nb;
                    continue;
                }
            }
            else
            {
                early_deserialization_exit = true;
                if (!IN::streaming) break;
                if (x_ref_d64_) xor_decode(bman);
                scan_tail = true;
            }

            size_t next_marker_pos;
            bool found = dindex_in->find_next_marker_offset(marker_pos,
                                                 marker_idx, next_marker_pos);
            if (found && !scan_tail)
            {
                if (!in.seek(next_marker_pos)) return size_t(-1);
                ++nb_i;
                continue;
            }
        }
#ifdef BM_TRACE_DES
auto dec_size = in.tell();
std::cout << "_sz=" << (dec_size - dec_last_size);
std::cout << "  [" << unsigned(btype) << ", " << nb_i << "]" << std::flush;
dec_last_size = dec_size;
#endif
        // FULL runs and superblocks can straddle the lower bound. Leave them
        // and bookmark jumps on the normal range path during a prefix scan.
        if (deserialization_index_out_ || scan_tail ||
            (scan_prefix && (is_single_block_payload_marker(btype) ||
                             is_reference_marker(btype))))
        {
            switch (btype)
            {
            case set_block_azero:
            case set_block_end:
                nb_i = bm::set_total_blocks;
                break;
            case set_block_1zero:
                break;
            case set_block_8zero:
                nb = dec.get_8();
                BM_ASSERT(nb);
                nb_i += nb;
                continue; // bypass ++nb_i;
            case set_block_16zero:
                nb = dec.get_16();
                BM_ASSERT(nb);
                nb_i += nb;
                continue; // bypass ++nb_i;
            case set_block_32zero:
                nb = dec.get_32();
                BM_ASSERT(nb);
                nb_i += nb;
                continue; // bypass ++nb_i;
            case set_block_64zero:
            #ifdef BM64ADDR
                nb = dec.get_64();
                BM_ASSERT(nb);
                nb_i += nb;
                continue; // bypass ++nb_i;
            #else
                BM_ASSERT(0);
                dec.get_64();
                #ifndef BM_NO_STL
                    throw std::logic_error(this->err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
            #endif
            case set_block_aone:
                nb_i = bm::set_total_blocks;
                break;
            case set_block_1one:
                break;
            case set_block_8one:
                full_blocks = dec.get_8();
                goto process_full_blocks_index_only;
            case set_block_16one:
                full_blocks = dec.get_16();
                goto process_full_blocks_index_only;
            case set_block_32one:
                full_blocks = dec.get_32();
                goto process_full_blocks_index_only;
            case set_block_64one:
            #ifdef BM64ADDR
                full_blocks = dec.get_64();
                goto process_full_blocks_index_only;
            #else
                BM_ASSERT(0);
                dec.get_64();
                #ifndef BM_NO_STL
                    throw std::logic_error(this->err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
            #endif
            process_full_blocks_index_only:
                BM_ASSERT(full_blocks);
                nb_i += full_blocks - 1;
                break;
            case set_block_bit:
                dec.get_32(temp_block, bm::set_block_size);
                break;
            case set_block_bit_1bit:
                dec.get_16();
                break;
            case set_block_bit_0runs:
                this->read_0runs_block(dec, temp_block);
                break;
            case set_block_bit_interval:
            {
                unsigned head_idx = dec.get_16();
                unsigned tail_idx = dec.get_16();
                dec.get_32(temp_block + head_idx, tail_idx - head_idx + 1);
                break;
            }
            case set_block_gap:
            case set_block_gapbit:
            {
                gap_word_t gap_head = (gap_word_t)
                    (sizeof(gap_word_t) == 2 ? dec.get_16() : dec.get_32());
                unsigned len = gap_length(&gap_head);
                --len;
                if (len > 1)
                    dec.get_16(this->id_array_, len - 1);
                break;
            }
            case set_block_arrgap:
            case set_block_arrgap_inv:
            case set_block_arrgap_egamma:
            case set_block_arrgap_egamma_inv:
            case set_block_arrgap_bienc:
            case set_block_arrgap_bienc_inv:
            case set_block_arrgap_bienc_v2:
            case set_block_arrgap_bienc_inv_v2:
                this->read_id_list(dec, btype, this->id_array_);
                break;
            case set_block_gap_egamma:
            {
                gap_word_t gap_head = dec.get_16();
                this->read_gap_block(dec, btype,
                                     gap_temp_block_.data(), gap_head);
                break;
            }
            case bm::set_block_gap_bienc:
            case bm::set_block_gap_bienc_v2:
            {
                gap_word_t gap_head = dec.get_16();
                this->read_gap_block(dec, btype,
                                     gap_temp_block_.data(), gap_head);
                break;
            }
            case bm::set_block_gap_bienc_v3:
            case bm::set_block_gap_bienc_v3s:
            case bm::set_block_gap_egamma_v3:
            case bm::set_block_gap_xor_framed:
            {
                gap_word_t gap_head = 0;
                this->read_gap_block(dec, btype,
                                     gap_temp_block_.data(), gap_head);
                break;
            }
            case set_block_arrbit:
            {
                gap_word_t len = dec.get_16();
                for (unsigned k = 0; k < len; ++k)
                    dec.get_16();
                break;
            }
            case bm::set_block_arrbit_inv:
            {
                gap_word_t len = dec.get_16();
                for (unsigned k = 0; k < len; ++k)
                    dec.get_16();
                break;
            }
            case bm::set_block_arr_bienc:
            case bm::set_block_arr_bienc_8bh:
            case bm::set_block_arr_bienc_v3:
            case bm::set_block_arr_bienc_v3s:
                this->read_bic_arr(dec, 0, btype);
                break;
            case bm::set_block_arr_bienc_inv:
            case bm::set_block_arr_bienc_inv_v3:
            case bm::set_block_arr_bienc_inv_v3s:
                this->read_bic_arr(dec, 0, btype);
                break;
            case bm::set_block_bitgap_bienc:
                this->read_bic_gap(dec, 0);
                break;
            case bm::set_block_bwt:
            case bm::set_block_bwt_unpacked:
            case bm::set_block_arithmetic:
            case bm::set_block_bit_0runs_arithmetic:
            case bm::set_block_gap_arithmetic:
                this->read_transform_block(dec, btype, nullptr);
                break;
            case bm::set_block_bit_digest0:
                this->read_digest0_block(dec, 0);
                break;
            case bm::set_sblock_bienc:
            case bm::set_sblock_bienc_v3:
            case bm::set_sblock_bienc_adaptive:
            case bm::set_sblock_bienc_wave_hierarchical:
            case bm::set_sblock_bienc_wave_runs:
            case bm::set_sblock_bienc_selective:
            case bm::set_sblock_bienc_large:
            {
                unsigned sb = 0;
                this->read_bic_sb_arr(dec, btype, this->sb_id_array_, &sb);
                bm::serialization_require(btype != bm::set_sblock_bienc_selective || sb == i0);
                nb_i += (bm::set_sub_array_size - j0);
                continue; // bypass ++i;
            }
            case bm::set_sblock_bienc_gaps_v3:
                bm::serialization_require(false); // reserved opcode 69
                break;
            case set_nb_bookmark32:
                this->bookmark_idx_ = nb_i;
                this->skip_offset_ = dec.get_32();
                goto process_bookmark;
            case set_nb_bookmark24:
                this->bookmark_idx_ = nb_i;
                this->skip_offset_ = dec.get_24();
                goto process_bookmark;
            case set_nb_bookmark16:
                this->bookmark_idx_ = nb_i;
                this->skip_offset_ = dec.get_16();
                goto process_bookmark;
            case set_nb_sync_mark8:
                nb_sync = dec.get_8();
                goto process_nb_sync;
            case set_nb_sync_mark16:
                nb_sync = dec.get_16();
                goto process_nb_sync;
            case set_nb_sync_mark24:
                nb_sync = dec.get_24();
                goto process_nb_sync;
            case set_nb_sync_mark32:
                nb_sync = dec.get_32();
                goto process_nb_sync;
            case set_nb_sync_mark48:
                nb_sync = block_idx_type(dec.get_48());
                goto process_nb_sync;
            case set_nb_sync_mark64:
                nb_sync = block_idx_type(dec.get_64());
                goto process_nb_sync;
            case bm::set_block_ref_eq:
                dec.get_32();
                break;
            case bm::set_block_xor_ref_delta:
            {
                if (!dec.get_h64()) goto throw_err;
                bm::bit_in<decoder_type> bits(dec);
                bits.gamma();
                bits.get_bit();
                continue;
            }
            case bm::set_block_xor_gather:
            {
                const unsigned flags = dec.get_8();
                if (flags > 3) goto throw_err;
                bm::id64_t mask = dec.get_h64();
                if (!mask) goto throw_err;
                bm::bit_in<decoder_type> bits(dec);
                for (unsigned wave = 0; wave < 64; ++wave)
                {
                    if (!((mask >> wave) & 1)) continue;
                    bits.gamma();
                    if (flags & 1) bits.get_bit();
                } // for wave
                continue;
            }
            case bm::set_block_xor_ref8_h64:
                dec.get_8();
                dec.get_h64();
                continue; // XOR marker does not advance nb_i
            case bm::set_block_xor_ref8:
            case bm::set_block_xor_ref8_um:
                dec.get_8();
                if (btype <= bm::set_block_xor_ref32)
                    dec.get_64();
                continue; // XOR marker does not advance nb_i
            case bm::set_block_xor_ref16:
            case bm::set_block_xor_ref16_um:
            case bm::set_block_xor_gap_ref16:
                dec.get_16();
                if (btype <= bm::set_block_xor_ref32)
                    dec.get_64();
                continue; // XOR marker does not advance nb_i
            case bm::set_block_xor_ref32:
            case bm::set_block_xor_ref32_um:
            case bm::set_block_xor_gap_ref32:
                dec.get_32();
                if (btype <= bm::set_block_xor_ref32)
                    dec.get_64();
                continue; // XOR marker does not advance nb_i
            case bm::set_block_xor_gap_ref8:
                dec.get_8();
                continue; // XOR marker does not advance nb_i
            case bm::set_block_xor_chain:
            {
                unsigned char vbr_flag = dec.get_8();
                switch (vbr_flag)
                {
                case 1: dec.get_8(); break;
                case 2: dec.get_16(); break;
                case 0: dec.get_32(); break;
                default: BM_ASSERT(0); break;
                }
                dec.get_h64();
                unsigned xchain_size = dec.get_8();
                BM_ASSERT(xchain_size);
                for (unsigned ci = 0; ci < xchain_size; ++ci)
                {
                    switch (vbr_flag)
                    {
                    case 1: dec.get_8(); break;
                    case 2: dec.get_16(); break;
                    case 0: dec.get_32(); break;
                    default: BM_ASSERT(0); break;
                    }
                    dec.get_h64();
                }
                continue; // XOR marker does not advance nb_i
            }
            default:
                BM_ASSERT(0);
                #ifndef BM_NO_STL
                    throw std::logic_error(this->err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
            }
            ++nb_i;
            continue;
        }

        switch (btype)
        {
        case set_block_azero: 
        case set_block_end:
            nb_i = bm::set_total_blocks;
            break;
        case set_block_1zero:
            break;
        case set_block_8zero:
            nb = dec.get_8();
            BM_ASSERT(nb);
            nb_i += nb;
            continue; // bypass ++nb_i;
        case set_block_16zero:
            nb = dec.get_16();
            BM_ASSERT(nb);
            nb_i += nb;
            continue; // bypass ++nb_i;
        case set_block_32zero:
            nb = dec.get_32();
            BM_ASSERT(nb);
            nb_i += nb;
            continue; // bypass ++nb_i;
        case set_block_64zero:
            #ifdef BM64ADDR
                nb = dec.get_64();
                BM_ASSERT(nb);
                nb_i += nb;
                continue; // bypass ++nb_i;
            #else
                BM_ASSERT(0); // attempt to read 64-bit vector in 32-bit mode
                #ifndef BM_NO_STL
                    throw std::logic_error(this->err_msg());
                #else
                    BM_THROW(BM_ERR_SERIALFORMAT);
                #endif
            #endif
            break;
        case set_block_aone:
            if (has_requested_blocks(nb_i, bm::set_total_blocks-1))
                bman.set_all_set(nb_i, bm::set_total_blocks-1);
            nb_i = bm::set_total_blocks;
            break;
        case set_block_1one:
            if (!skip_payload)
                bman.set_block_all_set(nb_i);
            break;
        case set_block_8one:
            full_blocks = dec.get_8();
            goto process_full_blocks;
            break;
        case set_block_16one:
            full_blocks = dec.get_16();
            goto process_full_blocks;
            break;
        case set_block_32one:
            full_blocks = dec.get_32();
            goto process_full_blocks;
            break;
        case set_block_64one:
    #ifdef BM64ADDR
            full_blocks = dec.get_64();
            goto process_full_blocks;
    #else
            BM_ASSERT(0); // 32-bit vector cannot read 64-bit
            dec.get_64();
            #ifndef BM_NO_STL
                throw std::logic_error(this->err_msg());
            #else
                BM_THROW(BM_ERR_SERIALFORMAT);
            #endif
    #endif
            process_full_blocks:
            {
                BM_ASSERT(full_blocks);
                block_idx_type nb_to = nb_i + block_idx_type(full_blocks) - 1;
                if (has_requested_blocks(nb_i, nb_to))
                {
                    size_type from = nb_i * bm::gap_max_bits;
                    size_type to = from + full_blocks * bm::gap_max_bits;
                    bv.set_range(from, to-1);
                }
                nb_i += full_blocks-1;
            }
            break;
        case set_block_bit:
            decode_block_bit(dec, bv, nb_i, blk);
            break;
        case set_block_bit_1bit:
        {
            size_type bit_idx = dec.get_16();
            bit_idx += nb_i * bm::bits_in_block;
            bv.set_bit_no_check(bit_idx);
            break;
        }
        case set_block_bit_0runs:
        {
            //TODO: optimization if block exists
            this->read_0runs_block(dec, temp_block);
            bv.combine_operation_with_block(nb_i, temp_block, 0, BM_OR);
            break;
        }
        case set_block_bit_interval: 
            decode_block_bit_interval(dec, bv, nb_i, blk);
            break;
        case set_block_gap:
        case set_block_gapbit:
        case set_block_arrgap:
        case set_block_gap_egamma:
        case set_block_arrgap_egamma:
        case set_block_arrgap_egamma_inv:
        case set_block_arrgap_inv:
        case set_block_gap_bienc:
        case set_block_gap_bienc_v2:
        case set_block_arrgap_bienc:
        case set_block_arrgap_bienc_inv:
        case set_block_arrgap_bienc_v2:
        case set_block_arrgap_bienc_inv_v2:
        case set_block_gap_bienc_v3:
        case set_block_gap_bienc_v3s:
        case set_block_gap_egamma_v3:
        case set_block_gap_xor_framed:
            deserialize_gap(btype, dec, bv, bman, nb_i, blk);
            break;
        case set_block_arrbit:
            decode_arrbit(dec, bv, nb_i, blk);
            break;
        case bm::set_block_arr_bienc:
        case bm::set_block_arrbit_inv:
        case bm::set_block_arr_bienc_inv:
        case bm::set_block_bitgap_bienc:
        case bm::set_block_arr_bienc_8bh:
        case bm::set_block_arr_bienc_v3:
        case bm::set_block_arr_bienc_inv_v3:
        case bm::set_block_arr_bienc_v3s:
        case bm::set_block_arr_bienc_inv_v3s:
            decode_bit_block(btype, dec, bman, nb_i, blk);
            break;
        case bm::set_block_bwt:
        case bm::set_block_bwt_unpacked:
        case bm::set_block_arithmetic:
        case bm::set_block_bit_0runs_arithmetic:
        case bm::set_block_gap_arithmetic:
        {
            if (btype == bm::set_block_bwt_unpacked && !blk &&
                !skip_payload && !x_ref_d64_)
            {
                // No existing bits to merge: restore directly into an owned,
                // initialized target block. The reader validates before writing.
                blk = bman.make_bit_block(nb_i);
                this->read_bwt_unpacked_block(dec, blk);
                break;
            }
            // FULL OR source is unchanged. Pending reference-XOR must first
            // reconstruct its residual, so only ordinary OR can take this path.
            const bool dry_payload = skip_payload || (IS_FULL_BLOCK(blk) && !x_ref_d64_);
            this->read_transform_block(dec, btype, dry_payload ? nullptr : temp_block);
            if (!dry_payload)
                bv.combine_operation_with_block(nb_i, temp_block, 0, BM_OR);
            break;
        }
        case bm::set_block_bit_digest0:
            decode_bit_block(btype, dec, bman, nb_i, blk);
            break;

        // --------------------------------------- super-block encodings
        case bm::set_sblock_bienc:
        case bm::set_sblock_bienc_v3:
        case bm::set_sblock_bienc_adaptive:
        case bm::set_sblock_bienc_wave_hierarchical:
        case bm::set_sblock_bienc_wave_runs:
        case bm::set_sblock_bienc_selective:
        case bm::set_sblock_bienc_large:
            decode_arr_sblock(btype, dec, bv, i0);
            nb_i += (bm::set_sub_array_size - j0);
            continue; // bypass ++i;
        case bm::set_sblock_bienc_gaps_v3:
            bm::serialization_require(false); // reserved opcode 69
            break;

        // --------------------------------------- bookmarks and skip jumps
        //
        case set_nb_bookmark32:
            this->bookmark_idx_ = nb_i;
            this->skip_offset_ = dec.get_32();
            goto process_bookmark;
        case set_nb_bookmark24:
            this->bookmark_idx_ = nb_i;
            this->skip_offset_ = dec.get_24();
            goto process_bookmark;
        case set_nb_bookmark16:
            this->bookmark_idx_ = nb_i;
            this->skip_offset_ = dec.get_16();
        process_bookmark:
            if (this->skip_offset_ > size_t(-1) - in.tell()) return size_t(-1);
            skip_position = in.tell() + this->skip_offset_;
            if (deserialization_index_out_ && this->skip_offset_)
            {
                const size_t save_pos = in.tell();
                const size_t target_pos = skip_position;
                block_idx_type bookmark_sync = 0;
                bool target_found = true;
                if (!in.seek(target_pos) || !in.prepare(9)) return size_t(-1);
                unsigned char sync_mark = dec.get_8();
                switch (sync_mark)
                {
                case set_nb_sync_mark8:
                    bookmark_sync = dec.get_8();
                    break;
                case set_nb_sync_mark16:
                    bookmark_sync = dec.get_16();
                    break;
                case set_nb_sync_mark24:
                    bookmark_sync = dec.get_24();
                    break;
                case set_nb_sync_mark32:
                    bookmark_sync = dec.get_32();
                    break;
                case set_nb_sync_mark48:
                #ifdef BM64ADDR
                    bookmark_sync = block_idx_type(dec.get_48());
                    break;
                #else
                    target_found = false;
                    break;
                #endif
                case set_nb_sync_mark64:
                #ifdef BM64ADDR
                    bookmark_sync = block_idx_type(dec.get_64());
                    break;
                #else
                    target_found = false;
                    break;
                #endif
                default:
                    target_found = false;
                    break;
                } // switch
                if (!in.seek(save_pos)) return size_t(-1);
                if (target_found)
                {
                    deserialization_index_out_->add_bookmark_target(
                                        nb_i, nb_i + bookmark_sync,
                                        target_pos);
                }
            }
            if (!IN::streaming && is_range_set_)
            {
                // Retain the historical RAM skip behavior and exception contract.
                this->skip_pos_ = dec.get_pos() + this->skip_offset_;
                const block_idx_type next = this->try_skip(dec, nb_i, first_block);
                if (next)
                {
                    nb_i = next;
                }
            }
            // A forward jump can only help before the first requested block.
            // Probing a later sync marker can discard the stream buffer twice.
            if (IN::streaming && scan_prefix && !scan_tail && this->skip_offset_)
            {
                const size_t save_pos = in.tell();
                if (!in.seek(skip_position) || !in.prepare(9)) return size_t(-1);
                block_idx_type delta = 0;
                switch (dec.get_8())
                {
                case set_nb_sync_mark8: delta = dec.get_8(); break;
                case set_nb_sync_mark16: delta = dec.get_16(); break;
                case set_nb_sync_mark24: delta = dec.get_24(); break;
                case set_nb_sync_mark32: delta = dec.get_32(); break;
#ifdef BM64ADDR
                case set_nb_sync_mark48: delta = dec.get_48(); break;
                case set_nb_sync_mark64: delta = dec.get_64(); break;
#endif
                default: break;
                }
                if (delta && delta <= first_block - nb_i)
                {
                    if (x_ref_d64_) xor_decode(bman);
                    nb_i += delta;
                }
                else if (!in.seek(save_pos)) return size_t(-1);
                this->skip_offset_ = 0;
            }
            continue; // bypass ++i;

        case set_nb_sync_mark8:
            nb_sync = dec.get_8();
            goto process_nb_sync;
        case set_nb_sync_mark16:
            nb_sync = dec.get_16();
            goto process_nb_sync;
        case set_nb_sync_mark24:
            nb_sync = dec.get_24();
            goto process_nb_sync;
        case set_nb_sync_mark32:
            nb_sync = dec.get_32();
            goto process_nb_sync;
        case set_nb_sync_mark48:
            nb_sync = block_idx_type(dec.get_48());
            goto process_nb_sync;
        case set_nb_sync_mark64:
            nb_sync = block_idx_type(dec.get_64());
        process_nb_sync:                
                BM_ASSERT(nb_i == this->bookmark_idx_ + nb_sync);
                if (nb_i != this->bookmark_idx_ + nb_sync)
                {
                    #ifndef BM_NO_STL
                        throw std::logic_error(this->err_msg());
                    #else
                        BM_THROW(BM_ERR_SERIALFORMAT);
                    #endif
                }
                
            continue; // bypass ++i;

        // ------------------------------------  XOR compression markers
        case bm::set_block_ref_eq:
            {
                BM_ASSERT(ref_vect_); // reference vector has to be attached
                if (x_ref_d64_) // previous delayed XOR post proc.
                    xor_decode(bman);

                row_idx = dec.get_32();
                size_type idx = ref_vect_->find(row_idx);
                if (idx == ref_vect_->not_found())
                {
                    BM_ASSERT(0);
                    goto throw_err;
                }
                const bvector_type* ref_bv = ref_vect_->get_bv(idx);
                BM_ASSERT(ref_bv); // some incorrect work with the ref.vector
                BM_ASSERT(ref_bv != &bv);
                const blocks_manager_type& ref_bman = ref_bv->get_blocks_manager();
                const bm::word_t* ref_blk = ref_bman.get_block_ptr(i0, j0);
                if (ref_blk)
                    bv.combine_operation_with_block(nb_i, ref_blk,
                                                    BM_IS_GAP(ref_blk), BM_OR);
                break;
            }
        case bm::set_block_xor_ref_delta:
        case bm::set_block_xor_gather:
        {
            // Legacy layouts precede the residual with reference metadata;
            // defer XOR reconstruction until that residual has been read.
            if (x_ref_d64_) xor_decode(bman);
            const bool single = btype == bm::set_block_xor_ref_delta;
            const unsigned flags = single ? 3u : dec.get_8();
            if (flags > 3) goto throw_err;
            x_ref_d64_ = dec.get_h64();
            if (!x_ref_d64_) goto throw_err;
            if (!ref_vect_) goto throw_err;
            auto base = gather_target_id_;
            if ((flags & 2) && base == bv_ref_vector_type::not_found())
            {
                const auto idx = ref_vect_->find_bv(&bv);
                if (idx == ref_vect_->not_found()) goto throw_err;
                base = ref_vect_->get_row_idx(idx);
            }
            gather_pending_ = true;
            x_nb_ = nb_i;
            bm::bit_in<decoder_type> bits(dec);
            for (unsigned wave = 0; wave < 64; ++wave)
            {
                if (!((x_ref_d64_ >> wave) & 1)) continue;
                auto& entry = xor_chain_[xor_chain_size_++];
                const unsigned code = bits.gamma();
                if (!code || ((flags & 2) && base > ~size_type(0) - code))
                    goto throw_err;
                entry.ref_idx = (flags & 2) ? base + code : code - 1;
                if (!ref_vect_ || ref_vect_->find(entry.ref_idx) == ref_vect_->not_found()) goto throw_err;
                entry.xor_d64 = single ? x_ref_d64_ : bm::id64_t(1) << wave;
                if ((flags & 1) && bits.get_bit()) gather_polarity_ |= entry.xor_d64;
                if (single)
                {
                    break;
                }
            } // for wave
            if (blk)
            {
                or_block_ = bman.deoptimize_block(nb_i);
                bman.set_block_ptr(nb_i, 0);
                or_block_idx_ = nb_i;
            }
            continue;
        }
        case bm::set_block_xor_ref8_h64:
        case bm::set_block_xor_ref8:
        case bm::set_block_xor_ref8_um:
                if (x_ref_d64_) // previous delayed XOR post proc.
                    xor_decode(bman);
                row_idx = dec.get_8();
                goto process_xor;
        case bm::set_block_xor_ref16:
        case bm::set_block_xor_ref16_um:
                if (x_ref_d64_) // previous delayed XOR post proc.
                    xor_decode(bman);
                row_idx = dec.get_16();
                goto process_xor;
        case bm::set_block_xor_ref32:
        case bm::set_block_xor_ref32_um:
            {
                if (x_ref_d64_) // previous delayed XOR post proc.
                    xor_decode(bman);
                row_idx = dec.get_32();
            process_xor:
                if (btype == bm::set_block_xor_ref8_h64)
                {
                    x_ref_d64_ = dec.get_h64();
                }
                else if (btype <= bm::set_block_xor_ref32)
                    x_ref_d64_ = dec.get_64();
                else
                    x_ref_d64_ = ~0ull;
            process_xor_ref:
                BM_ASSERT(ref_vect_); // reference vector has to be attached
                x_ref_idx_ = ref_vect_->find(row_idx);
                x_nb_ = nb_i;
                if (x_ref_idx_ == ref_vect_->not_found())
                {
                    BM_ASSERT(0); // XOR de-filter setup issue cannot find ref vector
                    goto throw_err;
                }
                if (blk)
                {
                    BM_ASSERT(!or_block_);
                    or_block_ = bman.deoptimize_block(nb_i);
                    bman.set_block_ptr(nb_i, 0); // borrow OR target before XOR
                    or_block_idx_ = nb_i;
                }
            }
            continue; // important! cont to avoid inc(i)
        case bm::set_block_xor_gap_ref8:
            if (x_ref_d64_) // previous delayed XOR post proc.
                xor_decode(bman);
            row_idx = dec.get_8();
            x_ref_d64_ = ~0ULL;
            goto process_xor_ref;
        case bm::set_block_xor_gap_ref16:
            if (x_ref_d64_) // previous delayed XOR post proc.
                xor_decode(bman);
            row_idx = dec.get_16();
            x_ref_d64_ = ~0ULL;
            goto process_xor_ref;
        case bm::set_block_xor_gap_ref32:
            if (x_ref_d64_) // previous delayed XOR post proc.
                xor_decode(bman);
            row_idx = dec.get_32();
            x_ref_d64_ = ~0ULL;
            goto process_xor_ref;
        case bm::set_block_xor_chain:
            if (x_ref_d64_) // previous delayed XOR post proc.
                xor_decode(bman);
            {
                unsigned char vbr_flag = dec.get_8(); // reserved
                switch (vbr_flag)
                {
                case 1: row_idx = dec.get_8(); break;
                case 2: row_idx = dec.get_16(); break;
                case 0: row_idx = dec.get_32(); break;
                default: BM_ASSERT(0); break;
                } // switch
                bm::id64_t acc64 = x_ref_d64_ = dec.get_h64(); (void) acc64;
                BM_ASSERT(!xor_chain_size_);
                xor_chain_size_ = dec.get_8();
                BM_ASSERT(xor_chain_size_);
                for (unsigned ci = 0; ci < xor_chain_size_; ++ci)
                {
                    switch (vbr_flag)
                    {
                    case 1: xor_chain_[ci].ref_idx = dec.get_8(); break;
                    case 2: xor_chain_[ci].ref_idx = dec.get_16(); break;
                    case 0: xor_chain_[ci].ref_idx = dec.get_32(); break;
                    default: BM_ASSERT(0); break;
                    } // switch
                    xor_chain_[ci].xor_d64 = dec.get_h64();

                    BM_ASSERT((xor_chain_[ci].xor_d64 & acc64) == 0);
                    acc64 |= xor_chain_[ci].xor_d64; // control
                } // for
            }
            goto process_xor_ref;

        default:
            BM_ASSERT(0); // unknown block type
            throw_err:
            #ifndef BM_NO_STL
                throw std::logic_error(this->err_msg());
            #else
                BM_THROW(BM_ERR_SERIALFORMAT);
            #endif
        } // switch

        if (!skip_payload && is_single_block_payload_marker(btype))
            normalize_decoded_blocks(bman, nb_i, nb_i);
        ++nb_i;
    } while (nb_i < bm::set_total_blocks);

    // process the last delayed XOR ref here
    //
    if (x_ref_d64_) // XOR post proc.
        xor_decode(bman);

    bv.set_new_blocks_strat(strat);

    bman.shrink_top_blocks(); // reduce top blocks to necessary size

    // A sparse-capable stream may finish the address space with an ordinary
    // block too. Consume and index opcode 0 (bm::set_block_end) in both readers.
    // Keep legacy unflagged ordinary RAM traversal unchanged.
    if (nb_i == bm::set_total_blocks &&
        ((header_flag & bm::BM_HM_SPARSE) ||
         btype == set_sblock_bienc || btype == set_sblock_bienc_v3 ||
         btype == set_sblock_bienc_adaptive ||
         btype == set_sblock_bienc_wave_hierarchical ||
         btype == set_sblock_bienc_wave_runs ||
         btype == bm::set_sblock_bienc_selective ||
         btype == set_sblock_bienc_large))
    {
        const size_t end_pos = in.tell();
        if (!in.prepare(1) || dec.get_8() != bm::set_block_end)
        {
            return size_t(-1);
        }
        if (deserialization_index_out_)
        {
            deserialization_index_out_->add_marker_offset(end_pos);
        }
        if (record_block_starts_)
        {
            record_block_starts_->push_back(nb_i);
        }
        btype = bm::set_block_end;
    }
    // The writer appends END after exhausting the logical block domain.
    // AZERO already terminates the writer; END is itself the final byte.
    if (IN::streaming && !(stop_at_range && early_deserialization_exit) &&
        btype != set_block_azero && btype != set_block_end)
    {
        if (!in.prepare(1)) return size_t(-1);
        if (dec.get_8() != set_block_end) return size_t(-1);
    }
    size_t read_size = in.tell();
    if (deserialization_index_out_)
        deserialization_index_out_->set_serialized_size(read_size);
    if (!IN::streaming && early_deserialization_exit && dindex_in && dindex_in->serialized_size())
        return dindex_in->serialized_size();
    return read_size;
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
void deserializer<BV, DEC>::set_deserialization_index_construct(
                                        deserialization_index_type* dindex)
{
    if (dindex && deserialization_index_in_)
    {
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error("BM: deserialization index mode conflict");
        #else
            BM_THROW(BM_ERR_RANGE);
        #endif
    }
    deserialization_index_out_ = dindex;
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
void deserializer<BV, DEC>::set_deserialization_index_use(
                                const deserialization_index_type* dindex)
{
    if (dindex && deserialization_index_out_)
    {
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error("BM: deserialization index mode conflict");
        #else
            BM_THROW(BM_ERR_RANGE);
        #endif
    }
    deserialization_index_in_ = dindex;
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
bool deserializer<BV, DEC>::is_skip_marker(unsigned char btype) BMNOEXCEPT
{
    if (btype & (1u << 7u))
        return true; // packed zero-run marker

    switch (btype)
    {
    // Bookmarks and sync marks are block-index boundaries. Keep them in
    // the marker map so skipped payloads resume through normal state updates.
    case bm::set_nb_bookmark16:
    case bm::set_nb_bookmark24:
    case bm::set_nb_bookmark32:
    case bm::set_nb_sync_mark8:
    case bm::set_nb_sync_mark16:
    case bm::set_nb_sync_mark24:
    case bm::set_nb_sync_mark32:
    case bm::set_nb_sync_mark48:
    case bm::set_nb_sync_mark64:
        return true;

    default:
        return true;
    }
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
bool deserializer<BV, DEC>::is_bookmark_marker(unsigned char btype) BMNOEXCEPT
{
    switch (btype)
    {
    case bm::set_nb_bookmark16:
    case bm::set_nb_bookmark24:
    case bm::set_nb_bookmark32:
        return true;
    default:
        return false;
    }
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
bool deserializer<BV, DEC>::is_reference_marker(unsigned char btype) BMNOEXCEPT
{
    switch (btype)
    {
    case bm::set_block_ref_eq:
    case bm::set_block_xor_ref8:
    case bm::set_block_xor_ref16:
    case bm::set_block_xor_ref32:
    case bm::set_block_xor_gap_ref8:
    case bm::set_block_xor_gap_ref16:
    case bm::set_block_xor_gap_ref32:
    case bm::set_block_xor_chain:
    case bm::set_block_xor_ref8_um:
    case bm::set_block_xor_ref16_um:
    case bm::set_block_xor_ref32_um:
    case bm::set_block_xor_ref8_h64:
    case bm::set_block_xor_gather:
    case bm::set_block_xor_ref_delta:
        return true;
    default:
        return false;
    } // switch btype
}

// -----------------------------------------------------------------------------

template<class BV, class DEC>
bool deserializer<BV, DEC>::is_single_block_payload_marker(
                                        unsigned char btype) BMNOEXCEPT
{
    switch (btype)
    {
    case bm::set_block_xor_parallel_gather:
    case bm::set_block_xor_ref_shared:
    case bm::set_block_bit:
    case bm::set_block_bit_1bit:
    case bm::set_block_bit_0runs:
    case bm::set_block_bit_interval:
    case bm::set_block_gap:
    case bm::set_block_gapbit:
    case bm::set_block_arrgap:
    case bm::set_block_gap_egamma:
    case bm::set_block_arrgap_egamma:
    case bm::set_block_arrgap_egamma_inv:
    case bm::set_block_arrgap_inv:
    case bm::set_block_gap_bienc:
    case bm::set_block_gap_bienc_v2:
    case bm::set_block_arrgap_bienc:
    case bm::set_block_arrgap_bienc_inv:
    case bm::set_block_arrgap_bienc_v2:
    case bm::set_block_arrgap_bienc_inv_v2:
    case bm::set_block_gap_bienc_v3:
    case bm::set_block_gap_bienc_v3s:
    case bm::set_block_gap_egamma_v3:
    case bm::set_block_gap_xor_framed:
    case bm::set_block_arrbit:
    case bm::set_block_arr_bienc:
    case bm::set_block_arrbit_inv:
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_bitgap_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_v3s:
    case bm::set_block_arr_bienc_inv_v3s:
    case bm::set_block_bit_digest0:
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        return true;
    default:
        return false;
    }
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
bool deserializer<BV, DEC>::is_block_requested(block_idx_type nb) const
{
    return (!block_digest_in_ || block_digest_in_->test(nb));
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
bool deserializer<BV, DEC>::has_requested_blocks(block_idx_type nb_from,
                                                 block_idx_type nb_to) const
{
    if (!block_digest_in_)
        return true;
    if (nb_from > nb_to)
        return false;
    return block_digest_in_->count_range(nb_from, nb_to) != 0;
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
void deserializer<BV, DEC>::xor_decode_chain(bm::word_t* BMRESTRICT blk) BMNOEXCEPT
{
    BM_ASSERT(xor_chain_size_);

    unsigned i0, j0;
    bm::get_block_coord(x_nb_, i0, j0);
    for (unsigned ci = 0; ci < xor_chain_size_; ++ci)
    {
        unsigned ref_idx = (unsigned)ref_vect_->find(xor_chain_[ci].ref_idx);
        const bvector_type* BMRESTRICT ref_bv = ref_vect_->get_bv(ref_idx);
        const blocks_manager_type& ref_bman = ref_bv->get_blocks_manager();
        BM_ASSERT(ref_bv);

        const bm::word_t* BMRESTRICT ref_blk = ref_bman.get_block_ptr(i0, j0);
        if (BM_IS_GAP(ref_blk))
        {
            bm::gap_word_t* BMRESTRICT gap_block = BMGAP_PTR(ref_blk);
            bm::gap_convert_to_bitset(xor_block_, gap_block);
            ref_blk = xor_block_;
        }
        else
            if (IS_FULL_BLOCK(ref_blk))
                ref_blk = FULL_BLOCK_REAL_ADDR;
        if (ref_blk)
            bm::bit_block_xor(blk, ref_blk, xor_chain_[ci].xor_d64);
    } // for ci
}

// ---------------------------------------------------------------------------

template<class BV, class DEC>
void deserializer<BV, DEC>::xor_decode(blocks_manager_type& bman)
{
    BM_ASSERT(ref_vect_);

    unsigned i0, j0;
    const bm::word_t* ref_blk;

    if (gather_pending_)
    {
        // Undo the selected reference waves and polarity, then merge any
        // pre-existing target block to preserve deserialization OR semantics.
        bm::get_block_coord(x_nb_, i0, j0);
        bm::word_t* target = bman.deoptimize_block(i0, j0, true);
        xor_decode_chain(target);
        for (unsigned wave = 0; wave < 64; ++wave)
        {
            if (!((gather_polarity_ >> wave) & 1)) continue;
            for (unsigned word = 0; word < 32; ++word)
                target[wave * 32 + word] = ~target[wave * 32 + word];
        } // for wave
        if (or_block_)
        {
            bm::bit_block_or(target, or_block_);
            alloc_.free_bit_block(or_block_);
            or_block_ = 0;
            or_block_idx_ = 0;
        }
        xor_reset();
        bman.optimize_block(i0, j0, target, temp_block_,
                            bvector_type::opt_compress, 0);
        return;
    }

    {
        const bvector_type* ref_bv = ref_vect_->get_bv(x_ref_idx_);
        const blocks_manager_type& ref_bman = ref_bv->get_blocks_manager();
        BM_ASSERT(ref_bv);
        BM_ASSERT(&ref_bman != &bman); // some incorrect work with the ref.vect
        bm::get_block_coord(x_nb_, i0, j0);
        ref_blk = ref_bman.get_block_ptr(i0, j0);
    }
    BM_ASSERT(!or_block_ || or_block_idx_ == x_nb_);

    if (!ref_blk)
    {
        if (or_block_)
        {
            bm::word_t* blk = bman.deoptimize_block(i0, j0, true); // true to alloc
            if (blk)
            {
                bm::bit_block_or(blk, or_block_);
                alloc_.free_bit_block(or_block_);
            }
            else
            {
                bman.set_block_ptr(x_nb_, or_block_); // return OR block
            }
            or_block_ = 0; or_block_idx_ = 0;
        }

        if (xor_chain_size_)
        {
            bm::word_t* blk = bman.deoptimize_block(i0, j0, true);
            xor_decode_chain(blk);
        }
        if (normalize_gap_)
            bman.optimize_block(i0, j0, bman.get_block_ptr(i0, j0), temp_block_,
                                bvector_type::opt_compress, 0);
        xor_reset();
        return;
    }
    if (IS_FULL_BLOCK(ref_blk))
        ref_blk = FULL_BLOCK_REAL_ADDR;
    else
    {
        if (BM_IS_GAP(ref_blk))
        {
            bm::word_t* blk = bman.get_block_ptr(i0, j0);
            bm::gap_word_t* gap_block = BMGAP_PTR(ref_blk);
            if (BM_IS_GAP(blk) && (x_ref_d64_==~0ULL) && !or_block_) // two GAPs no FULL digest
            {
                BM_ASSERT(!xor_chain_size_); // since x_ref_d64_ == 0xFF...FF
                bm::gap_word_t* tmp_buf = (bm::gap_word_t*)xor_block_;
                const bm::gap_word_t* res;
                unsigned res_len;
                res = bm::gap_operation_xor(BMGAP_PTR(blk),
                                            gap_block,
                                            tmp_buf,
                                            res_len);
                BM_ASSERT(res == tmp_buf);
                // res_len already indexes the terminal GAP boundary.
                BM_ASSERT(res[res_len] == 65535);
                bman.assign_gap_check(i0, j0, res, res_len, blk, tmp_buf);

                xor_reset();
                return;
            }

            bm::gap_convert_to_bitset(xor_block_, gap_block);
            ref_blk = xor_block_;
        }
        else
        {
            if (IS_FULL_BLOCK(ref_blk))
                ref_blk = FULL_BLOCK_REAL_ADDR;
        }
    }
    bm::word_t* blk = bman.deoptimize_block(i0, j0, true); // true to alloc

    if (x_ref_d64_)
    {
        bm::bit_block_xor(blk, blk, ref_blk, x_ref_d64_);
        if (xor_chain_size_)
            xor_decode_chain(blk);
    }
    else
    {
        BM_ASSERT(xor_chain_size_ == 0);
        bm::bit_block_xor(blk, ref_blk);
    }
    xor_reset();

    if (or_block_)
    {
        bm::bit_block_or(blk, or_block_);
        alloc_.free_bit_block(or_block_);
        or_block_ = 0;
        or_block_idx_ = 0;
    }

    // target BLOCK post-processing
    //
    // check if we range setting overrides the need for block optimization
    //
    if (normalize_gap_)
    {
        bman.optimize_block(i0, j0, bman.get_block_ptr(i0, j0), temp_block_,
                            bvector_type::opt_compress, 0);
        return;
    }
    if (is_range_set_)
    {
        block_idx_type nb_from = (idx_from_ >> bm::set_block_shift);
        block_idx_type nb_to = (idx_to_ >> bm::set_block_shift);
        if (nb_from == x_nb_ || nb_to == x_nb_)
            return;
    }
    bman.optimize_bit_block_nocheck(i0, j0);

}
// ---------------------------------------------------------------------------

template<class BV, class DEC>
void deserializer<BV, DEC>::xor_reset() BMNOEXCEPT
{
    x_ref_idx_ = 0; x_ref_d64_ = 0; xor_chain_size_ = 0;
    x_nb_ = 0;
    gather_pending_ = false;
    gather_polarity_ = 0;
}

// ---------------------------------------------------------------------------

template<typename DEC, typename BLOCK_IDX, class Alloc>
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::serial_stream_iterator(
    const unsigned char* buf, bm::serial_iterator_workspace<Alloc>* workspace)
  : header_flag_(0),
    decoder_(buf),
    end_of_stream_(false),
    bv_size_(0),
    state_(e_unknown),
    id_cnt_(0),
    block_idx_(0),
    mono_block_cnt_(0),
    block_idx_arr_(0)
{
    ::memset(bit_func_table_, 0, sizeof(bit_func_table_));

    bit_func_table_[bm::set_AND] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_AND;

    bit_func_table_[bm::set_ASSIGN] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_ASSIGN;
    bit_func_table_[bm::set_OR]     = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_OR;
    bit_func_table_[bm::set_SUB] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_SUB;
    bit_func_table_[bm::set_XOR] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_XOR;
    bit_func_table_[bm::set_COUNT] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT;
    bit_func_table_[bm::set_COUNT_AND] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_AND;
    bit_func_table_[bm::set_COUNT_XOR] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_XOR;
    bit_func_table_[bm::set_COUNT_OR] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_OR;
    bit_func_table_[bm::set_COUNT_SUB_AB] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_SUB_AB;
    bit_func_table_[bm::set_COUNT_SUB_BA] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_SUB_BA;
    bit_func_table_[bm::set_COUNT_A] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_A;
    bit_func_table_[bm::set_COUNT_B] = 
        &serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT;


    // reading stream header
    header_flag_ =  decoder_.get_8();
    if (!(header_flag_ & BM_HM_NO_BO))
    {
        /*ByteOrder bo = (bm::ByteOrder)*/decoder_.get_8();
    }

    // check if bitvector comes as an inverted, sorted list of ints
    //
    if (header_flag_ & BM_HM_ID_LIST)
    {
        // special case: the next comes plain list of unsigned integers
        if (header_flag_ & BM_HM_RESIZE)
        {
            if (header_flag_ & BM_HM_64_BIT)
            {
                BM_ASSERT(sizeof(block_idx_type)==8);
                bv_size_ = (block_idx_type)decoder_.get_64();
            }
            else
                bv_size_ = decoder_.get_32();
        }

        state_ = e_list_ids;
        id_cnt_ = decoder_.get_32();
        next(); // read first id
    }
    else
    {
        if (!(header_flag_ & BM_HM_NO_GAPL))
        {
            for (unsigned i = 0; i < bm::gap_levels; ++i) // load the GAP levels
                glevels_[i] = decoder_.get_16();
        }
        if (header_flag_ & BM_HM_RESIZE)
        {
            if (header_flag_ & BM_HM_64_BIT)
            {
                BM_ASSERT(sizeof(block_idx_type)==8);
                bv_size_ = (block_idx_type)decoder_.get_64();
            }
            else
                bv_size_ = decoder_.get_32();
        }
        state_ = e_blocks;
    }
    if (!workspace) workspace = &owned_workspace_;
    workspace->positions.resize(bm::gap_max_bits);
    workspace->exceptions0.resize(bm::set_block_size * 8);
    workspace->exceptions1.resize(bm::set_block_size * 4);
    block_idx_arr_ = workspace->positions.data();
    this->ex0_arr_ = workspace->exceptions0.data();
    this->ex1_arr_ = workspace->exceptions1.data();
    this->bwt_decode_workspace_ = &workspace->inverse;

    this->id_array_ = block_idx_arr_;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::~serial_stream_iterator()
{
}


template<typename DEC, typename BLOCK_IDX, class Alloc>
void serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::next()
{
    if (is_eof())
    {
        ++block_idx_;
        return;
    }
    block_idx_type nb_sync;

    switch (state_) 
    {
    case e_list_ids:
        // read inverted ids one by one
        if (id_cnt_ == 0)
        {
            end_of_stream_ = true;
            state_ = e_unknown;
            break;
        }
        last_id_ = decoder_.get_32();
        --id_cnt_;
        break;

    case e_blocks:
        if (block_idx_ == bm::set_total_blocks)
        {
            end_of_stream_ = true;
            state_ = e_unknown;
            break;
        }

        block_type_ = decoder_.get_8();

        // pre-check for 7-bit zero block
        //
        if (block_type_ & (1u << 7u))
        {
            mono_block_cnt_ = (block_type_ & ~(1u << 7u)) - 1;
            state_ = e_zero_blocks;
            break;
        }

        switch (block_type_)
        {
        case set_block_azero:
        case set_block_end:
            end_of_stream_ = true; state_ = e_unknown;
            break;
        case set_block_1zero:
            state_ = e_zero_blocks;
            mono_block_cnt_ = 0;
            break;
        case set_block_8zero:
            state_ = e_zero_blocks;
            mono_block_cnt_ = decoder_.get_8()-1;
            break;
        case set_block_16zero:
            state_ = e_zero_blocks;
            mono_block_cnt_ = decoder_.get_16()-1;
            break;
        case set_block_32zero:
            state_ = e_zero_blocks;
            mono_block_cnt_ = decoder_.get_32()-1;
            break;
        case set_block_aone:
            state_ = e_one_blocks;
            mono_block_cnt_ = bm::set_total_blocks - block_idx_;
            break;
        case set_block_1one:
            state_ = e_one_blocks;
            mono_block_cnt_ = 0;
            break;
        case set_block_8one:
            state_ = e_one_blocks;
            mono_block_cnt_ = decoder_.get_8()-1;
            break;
        case set_block_16one:
            state_ = e_one_blocks;
            mono_block_cnt_ = decoder_.get_16()-1;
            break;
        case set_block_32one:
            state_ = e_one_blocks;
            mono_block_cnt_ = decoder_.get_32()-1;
            break;
        case set_block_64one:
            state_ = e_one_blocks;
            mono_block_cnt_ = block_idx_type(decoder_.get_64()-1);
            break;

        case bm::set_block_bit:
        case bm::set_block_bit_interval:
        case bm::set_block_bit_0runs:
        case bm::set_block_arrbit:
        case bm::set_block_arrbit_inv:
        case bm::set_block_arr_bienc:
        case bm::set_block_arr_bienc_inv:
        case bm::set_block_arr_bienc_8bh:
        case bm::set_block_arr_bienc_v3:
        case bm::set_block_arr_bienc_inv_v3:
        case bm::set_block_arr_bienc_v3s:
        case bm::set_block_arr_bienc_inv_v3s:
        case bm::set_block_bitgap_bienc:
        case bm::set_block_bit_digest0:
        case bm::set_block_bwt:
        case bm::set_block_bwt_unpacked:
        case bm::set_block_arithmetic:
        case bm::set_block_bit_0runs_arithmetic:
        case bm::set_block_gap_arithmetic:
            state_ = e_bit_block;
            break;
        case set_block_gap:
            BM_FALLTHROUGH;
        case set_block_gap_egamma:
            BM_FALLTHROUGH;
        case set_block_gap_bienc:
            BM_FALLTHROUGH;
        case set_block_gap_bienc_v2:
            gap_head_ = decoder_.get_16();
            BM_FALLTHROUGH;
        case set_block_arrgap:
            BM_FALLTHROUGH;
        case set_block_arrgap_egamma:
            BM_FALLTHROUGH;
        case set_block_arrgap_egamma_inv:
            BM_FALLTHROUGH;
        case set_block_arrgap_inv:
            BM_FALLTHROUGH;
		case set_block_bit_1bit:
            BM_FALLTHROUGH;
        case set_block_arrgap_bienc:
            BM_FALLTHROUGH;
        case set_block_arrgap_bienc_v2:
            BM_FALLTHROUGH;
        case set_block_arrgap_bienc_inv_v2:
            BM_FALLTHROUGH;
        case set_block_arrgap_bienc_inv:
            state_ = e_gap_block;
            break;

        case set_block_gap_bienc_v3s:
            BM_FALLTHROUGH;
        case set_block_gap_bienc_v3:
            BM_FALLTHROUGH;
        case set_block_gap_egamma_v3:
            BM_FALLTHROUGH;
        case set_block_gap_xor_framed:
            gap_head_ = 0;
            state_ = e_gap_block;
            break;
        case set_block_gapbit:
            state_ = e_gap_block; //e_bit_block; // TODO: make a better decision here
            break;

        // --------------------------------------------- bookmarks and syncs
        //
        case set_nb_bookmark32:
            this->bookmark_idx_ = block_idx_;
            this->skip_offset_ = decoder_.get_32();
            this->skip_pos_ = decoder_.get_pos() + this->skip_offset_;
            break;
        case set_nb_bookmark24:
            this->bookmark_idx_ = block_idx_;
            this->skip_offset_ = decoder_.get_24();
            this->skip_pos_ = decoder_.get_pos() + this->skip_offset_;
            break;
        case set_nb_bookmark16:
            this->bookmark_idx_ = block_idx_;
            this->skip_offset_ = decoder_.get_16();
            this->skip_pos_ = decoder_.get_pos() + this->skip_offset_;
            break;

        case set_nb_sync_mark8:
            nb_sync = decoder_.get_8();
            goto process_nb_sync;
        case set_nb_sync_mark16:
            nb_sync = decoder_.get_16();
            goto process_nb_sync;
        case set_nb_sync_mark24:
            nb_sync = decoder_.get_24();
            goto process_nb_sync;
        case set_nb_sync_mark32:
            nb_sync = decoder_.get_32();
            goto process_nb_sync;
        case set_nb_sync_mark48:
            nb_sync = block_idx_type(decoder_.get_48());
            goto process_nb_sync;
        case set_nb_sync_mark64:
            nb_sync = block_idx_type(decoder_.get_64());
            process_nb_sync:
                BM_ASSERT(block_idx_ == this->bookmark_idx_ + nb_sync);
                if (block_idx_ != this->bookmark_idx_ + nb_sync)
                {
                    #ifndef BM_NO_STL
                        throw std::logic_error(this->err_msg());
                    #else
                        BM_THROW(BM_ERR_SERIALFORMAT);
                    #endif
                }
            break;



        // --------------------------------------------------------------
        // XOR deserials are incompatible with the operation deserialial
        // throw or assert here
        //
        case set_block_ref_eq:
        case bm::set_block_xor_parallel_gather:
        case bm::set_block_xor_ref_shared:
        case bm::set_block_xor_ref_delta:
        case bm::set_block_xor_gather:
        case bm::set_block_xor_ref8_h64:
        case set_block_xor_ref8:
        case set_block_xor_ref16:
        case set_block_xor_ref32:
        case set_block_xor_ref8_um:
        case set_block_xor_ref16_um:
        case set_block_xor_ref32_um:
            BM_FALLTHROUGH;
            // fall through
        case set_sblock_bienc:
        case set_sblock_bienc_v3:
        case set_sblock_bienc_adaptive:
        case set_sblock_bienc_wave_hierarchical:
        case set_sblock_bienc_wave_runs:
        case bm::set_sblock_bienc_selective:
        case set_sblock_bienc_large:
            BM_ASSERT(0); 
            BM_FALLTHROUGH;
            // fall through
        default:
            BM_ASSERT(0);
            #ifndef BM_NO_STL
                throw std::logic_error(this->err_msg());
            #else
                BM_THROW(BM_ERR_SERIALFORMAT);
            #endif
        } // switch

        break;

    case e_zero_blocks:
    case e_one_blocks:
        ++block_idx_;
        if (!mono_block_cnt_)
        {
            state_ = e_blocks; // get new block token
            break;
        }
        --mono_block_cnt_;
        break;

    case e_unknown:
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
typename serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::block_idx_type
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::skip_mono_blocks() BMNOEXCEPT
{
	BM_ASSERT(state_ == e_zero_blocks || state_ == e_one_blocks);
    if (!mono_block_cnt_)
		++block_idx_;
	else
	{
		block_idx_ += mono_block_cnt_+1;
		mono_block_cnt_ = 0;
	}
    state_ = e_blocks;
    return block_idx_;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
void
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_inv_arr(bm::word_t* block) BMNOEXCEPT
{
    gap_word_t len = decoder_.get_16();
    if (block)
    {
        bm::bit_block_set(block, ~0u);
        for (unsigned k = 0; k < len; ++k)
        {
            bm::gap_word_t bit_idx = decoder_.get_16();
            bm::clear_bit(block, bit_idx);
        }
    }
    else // dry read
    {
        for (unsigned k = 0; k < len; ++k)
            decoder_.get_16();
    }
}


template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_ASSIGN(
                                            bm::word_t*  dst_block,
                                            bm::word_t*  tmp_block)
{
    //  ASSIGN should be ready for dry read (dst_block can be NULL)
    //
    BM_ASSERT(this->state_ == e_bit_block);
    unsigned count = 0;

    switch (this->block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, dst_block);
        break;
    case set_block_bit:
        decoder_.get_32(dst_block, bm::set_block_size);
        break;
    case set_block_bit_0runs: 
        {
        if (IS_VALID_ADDR(dst_block))
            bm::bit_block_set(dst_block, 0);
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            if (run_type)
            {
				decoder_.get_32(dst_block ? dst_block + j : dst_block, run_length);
			}
			j += run_length;
        } // for
        }
        break;
    case set_block_bit_interval:
        {
            unsigned head_idx = decoder_.get_16();
            unsigned tail_idx = decoder_.get_16();
            if (dst_block) 
            {
                for (unsigned i = 0; i < head_idx; ++i)
                    dst_block[i] = 0;
                decoder_.get_32(dst_block + head_idx, 
                                tail_idx - head_idx + 1);
                for (unsigned j = tail_idx + 1; j < bm::set_block_size; ++j)
                    dst_block[j] = 0;
            }
            else
            {
                int pos = int(tail_idx - head_idx) + 1;
                pos *= 4u;
                decoder_.seek(pos);
            }
        }
        break;
    case set_block_arrbit:
    case set_block_bit_1bit:
        get_arr_bit(dst_block, true /*clear target*/);
        break;
    case set_block_gapbit:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
        break;
    case set_block_arrbit_inv:
        get_inv_arr(dst_block);
        break;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        if (IS_VALID_ADDR(dst_block))
            bm::bit_block_set(dst_block, 0);
        this->read_bic_arr(decoder_, dst_block, this->block_type_);
        break;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        if (IS_VALID_ADDR(dst_block))
            bm::bit_block_copy(dst_block, tmp_block);
        break;
    case bm::set_block_bitgap_bienc:
        if (IS_VALID_ADDR(dst_block))
            bm::bit_block_set(dst_block, 0);
        this->read_bic_gap(decoder_, dst_block);
        break;
    case bm::set_block_bit_digest0:
        if (IS_VALID_ADDR(dst_block))
            bm::bit_block_set(dst_block, 0);
        this->read_digest0_block(decoder_, dst_block);
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
    return count;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_OR(
                                                bm::word_t*  dst_block,
                                                bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    unsigned count = 0;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        bm::bit_block_or(dst_block, tmp_block);
        break;

    case set_block_bit:
        decoder_.get_32_OR(dst_block, bm::set_block_size);
        break;
    case set_block_bit_interval:
        {
        unsigned head_idx = decoder_.get_16();
        unsigned tail_idx = decoder_.get_16();
        for (unsigned i = head_idx; i <= tail_idx; ++i)
            dst_block[i] |= decoder_.get_32();
        }
        break;
    case set_block_bit_0runs:
        {
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            if (run_type)
            {
                unsigned run_end = j + run_length;
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    dst_block[j] |= decoder_.get_32();
                }
            }
            else
            {
                j += run_length;
            }
        } // for
        }
        break;
    case set_block_bit_1bit:
    case set_block_arrbit:
        get_arr_bit(dst_block, false /*don't clear target*/);
        break;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        bm::bit_block_or(dst_block, tmp_block);
        break;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        this->read_bic_arr(decoder_, dst_block, this->block_type_);
        break;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, this->block_type_);
        bm::bit_block_or(dst_block, tmp_block);
        break;
    case bm::set_block_bitgap_bienc:
        this->read_bic_gap(decoder_, dst_block);
        break;
    case bm::set_block_bit_digest0:
        this->read_digest0_block(decoder_, dst_block);
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
    return count;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_AND(
                                        bm::word_t* BMRESTRICT dst_block,
                                        bm::word_t* BMRESTRICT tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    BM_ASSERT(dst_block != tmp_block);
    unsigned count = 0;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, dst_block ? tmp_block : 0);
        if (dst_block) bm::bit_block_and(dst_block, tmp_block);
        break;
    case set_block_bit:
        decoder_.get_32_AND(dst_block, bm::set_block_size);
        break;
    case set_block_bit_0runs:
        {
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();

            unsigned run_end = j + run_length;
            if (run_type)
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    dst_block[j] &= decoder_.get_32();
                }
            }
            else
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    dst_block[j] = 0;
                }
            }
        } // for
        }
        break;
    case set_block_bit_interval:
        {
            unsigned head_idx = decoder_.get_16();
            unsigned tail_idx = decoder_.get_16();
            unsigned i;
            for ( i = 0; i < head_idx; ++i)
                dst_block[i] = 0;
            for ( i = head_idx; i <= tail_idx; ++i)
                dst_block[i] &= decoder_.get_32();
            for ( i = tail_idx + 1; i < bm::set_block_size; ++i)
                dst_block[i] = 0;
        }
        break;
    case set_block_bit_1bit:
    case set_block_arrbit:
        get_arr_bit(tmp_block, true /*clear target*/);
        if (dst_block)
            bm::bit_block_and(dst_block, tmp_block);
        break;		
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        if (dst_block)
            bm::bit_block_and(dst_block, tmp_block);
        break;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        if (dst_block)
        {
            bm::bit_block_set(tmp_block, 0);
            this->read_bic_arr(decoder_, tmp_block, block_type_);
            bm::bit_block_and(dst_block, tmp_block);
        }
        else
            this->read_bic_arr(decoder_, 0, block_type_); // dry read
        break;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        if (dst_block)
            bm::bit_block_and(dst_block, tmp_block);
        break;
    case bm::set_block_bitgap_bienc:
        if (dst_block)
        {
            BM_ASSERT(IS_VALID_ADDR(dst_block));
            bm::bit_block_set(tmp_block, 0);
            this->read_bic_gap(decoder_, tmp_block);
            bm::bit_block_and(dst_block, tmp_block);
        }
        else
            this->read_bic_gap(decoder_, 0); // dry read
        break;
    case bm::set_block_bit_digest0:
        if (dst_block)
        {
            BM_ASSERT(IS_VALID_ADDR(dst_block));
            bm::bit_block_set(tmp_block, 0);
            this->read_digest0_block(decoder_, tmp_block);
            bm::bit_block_and(dst_block, tmp_block);
        }
        else
            this->read_digest0_block(decoder_, 0); // dry read
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
    return count;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_XOR(
                                                bm::word_t*  dst_block,
                                                bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    BM_ASSERT(dst_block != tmp_block);

    unsigned count = 0;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        bm::bit_block_xor(dst_block, tmp_block);
        break;
    case set_block_bit:
        for (unsigned i = 0; i < bm::set_block_size; ++i)
            dst_block[i] ^= decoder_.get_32();
        break;
    case set_block_bit_0runs:
        {
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            if (run_type)
            {
                unsigned run_end = j + run_length;
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    dst_block[j] ^= decoder_.get_32();
                }
            }
            else
            {
                j += run_length;
            }
        } // for
        }
        break;
    case set_block_bit_interval:
        {
            unsigned head_idx = decoder_.get_16();
            unsigned tail_idx = decoder_.get_16();
            for (unsigned i = head_idx; i <= tail_idx; ++i)
                dst_block[i] ^= decoder_.get_32();
        }
        break;
    case set_block_bit_1bit:
        // TODO: optimization
    case set_block_arrbit:
        get_arr_bit(tmp_block, true /*clear target*/);
        if (dst_block)
            bm::bit_block_xor(dst_block, tmp_block);
        break;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        if (dst_block)
            bm::bit_block_xor(dst_block, tmp_block);
        break;
    case set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case set_block_arr_bienc_v3:
    case set_block_arr_bienc_v3s:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_arr(decoder_, tmp_block, block_type_);
        if (dst_block)
            bm::bit_block_xor(dst_block, tmp_block);
        break;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        if (dst_block)
        {
            BM_ASSERT(IS_VALID_ADDR(dst_block));
            bm::bit_block_xor(dst_block, tmp_block);
        }
        break;
    case bm::set_block_bitgap_bienc:
        if (dst_block)
        {
            BM_ASSERT(IS_VALID_ADDR(dst_block));
            bm::bit_block_set(tmp_block, 0);
            this->read_bic_gap(decoder_, tmp_block);
            bm::bit_block_xor(dst_block, tmp_block);
        }
        else
            this->read_bic_gap(decoder_, 0); // dry read
        break;
    case bm::set_block_bit_digest0:
        if (dst_block)
        {
            BM_ASSERT(IS_VALID_ADDR(dst_block));
            bm::bit_block_set(tmp_block, 0);
            this->read_digest0_block(decoder_, tmp_block);
            bm::bit_block_xor(dst_block, tmp_block);
        }
        else
            this->read_digest0_block(decoder_, 0); // dry read
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
    return count;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_SUB(
                                                bm::word_t*  dst_block,
                                                bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    BM_ASSERT(dst_block != tmp_block);

    unsigned count = 0;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        bm::bit_block_sub(dst_block, tmp_block);
        break;
    case set_block_bit:
        for (unsigned i = 0; i < bm::set_block_size; ++i)
            dst_block[i] &= ~decoder_.get_32();
        break;
    case set_block_bit_0runs:
        {
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            if (run_type)
            {
                unsigned run_end = j + run_length;
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    dst_block[j] &= ~decoder_.get_32();
                }
            }
            else
            {
                j += run_length;
            }
        } // for
        }
        break;
    case set_block_bit_interval:
        {
            unsigned head_idx = decoder_.get_16();
            unsigned tail_idx = decoder_.get_16();
            for (unsigned i = head_idx; i <= tail_idx; ++i)
                dst_block[i] &= ~decoder_.get_32();
        }
        break;
    case set_block_bit_1bit:
        // TODO: optimization
    case set_block_arrbit:
        get_arr_bit(tmp_block, true /*clear target*/);
        if (dst_block)
            bm::bit_block_sub(dst_block, tmp_block);
        break;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        if (dst_block)
            bm::bit_block_sub(dst_block, tmp_block);
        break;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_arr(decoder_, tmp_block, block_type_);
        if (dst_block)
            bm::bit_block_sub(dst_block, tmp_block);
        break;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        if (dst_block)
            bm::bit_block_sub(dst_block, tmp_block);
        break;
    case bm::set_block_bitgap_bienc:
        if (dst_block)
        {
            BM_ASSERT(IS_VALID_ADDR(dst_block));
            bm::bit_block_set(tmp_block, 0);
            this->read_bic_gap(decoder_, tmp_block);
            bm::bit_block_sub(dst_block, tmp_block);
        }
        else
            this->read_bic_gap(decoder_, 0); // dry read
        break;
    case bm::set_block_bit_digest0:
        if (dst_block)
        {
            BM_ASSERT(IS_VALID_ADDR(dst_block));
            bm::bit_block_set(tmp_block, 0);
            this->read_digest0_block(decoder_, tmp_block);
            bm::bit_block_sub(dst_block, tmp_block);
        }
        else
            this->read_digest0_block(decoder_, 0); // dry read
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
    return count;
}


template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT(
                                                 bm::word_t*  /*dst_block*/,
                                                 bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);

    unsigned count = 0;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        goto count_tmp;
    case set_block_bit:
        for (unsigned i = 0; i < bm::set_block_size; ++i)
            count += bm::word_bitcount(decoder_.get_32());
        break;
    case set_block_bit_0runs:
        {
        //count = 0;
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            if (run_type)
            {
                unsigned run_end = j + run_length;
                for (;j < run_end; ++j)
                {
                    count += word_bitcount(decoder_.get_32());
                }
            }
            else
            {
                j += run_length;
            }
        } // for
        return count;
        }
    case set_block_bit_interval:
        {
            unsigned head_idx = decoder_.get_16();
            unsigned tail_idx = decoder_.get_16();
            for (unsigned i = head_idx; i <= tail_idx; ++i)
                count += bm::word_bitcount(decoder_.get_32());
        }
        break;
    case set_block_arrbit:
        count += get_arr_bit(0);
        break;
    case set_block_bit_1bit:
        ++count;
        decoder_.get_16();
        break;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        goto count_tmp;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        bm::bit_block_set(tmp_block, 0); // TODO: just add a counted read
        this->read_bic_arr(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_bit_digest0:
        bm::bit_block_set(tmp_block, 0);
        this->read_digest0_block(decoder_, tmp_block);
        goto count_tmp;
    case bm::set_block_bitgap_bienc:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_gap(decoder_, tmp_block);
    count_tmp:
        count += bm::bit_block_count(tmp_block);
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif

    } // switch
    return count;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_A(
                                                    bm::word_t*  dst_block,
                                                    bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    unsigned count = 0;
    if (dst_block)
    {
        // count the block bitcount
        count = bm::bit_block_count(dst_block);
    }

    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, 0);
        break;
    case set_block_bit:
        decoder_.get_32(0, bm::set_block_size);
        break;
    case set_block_bit_0runs:
        {
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            if (run_type)
            {
                unsigned run_end = j + run_length;
                for (;j < run_end; ++j)
                {
                    decoder_.get_32();
                }
            }
            else
            {
                j += run_length;
            }
        } // for
        }
        break;

    case set_block_bit_interval:
        {
            unsigned head_idx = decoder_.get_16();
            unsigned tail_idx = decoder_.get_16();
            for (unsigned i = head_idx; i <= tail_idx; ++i)
                decoder_.get_32();
        }
        break;
    case set_block_arrbit:
        get_arr_bit(0);
        break;
    case set_block_bit_1bit:
        decoder_.get_16();
        break;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        break;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        this->read_bic_arr(decoder_, tmp_block, block_type_); // TODO: add dry read
        break;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_); // TODO: add dry read
        break;
    case bm::set_block_bitgap_bienc:
        this->read_bic_gap(decoder_, tmp_block);
        break;
    case bm::set_block_bit_digest0:
        this->read_digest0_block(decoder_, 0); // dry read
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif

    } // switch
    return count;
}


template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_AND(
                                                    bm::word_t*  dst_block,
                                                    bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    BM_ASSERT(dst_block);

    unsigned count = 0;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        goto count_tmp;
    case set_block_bit:
        for (unsigned i = 0; i < bm::set_block_size; ++i)
            count += word_bitcount(dst_block[i] & decoder_.get_32());
        break;
    case set_block_bit_0runs:
        {
        //count = 0;
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            if (run_type)
            {
                unsigned run_end = j + run_length;
                for (;j < run_end; ++j)
                {
                    count += word_bitcount(dst_block[j] & decoder_.get_32());
                }
            }
            else
            {
                j += run_length;
            }
        } // for
        return count;
        }
    case set_block_bit_interval:
        {
        unsigned head_idx = decoder_.get_16();
        unsigned tail_idx = decoder_.get_16();
        for (unsigned i = head_idx; i <= tail_idx; ++i)
            count += word_bitcount(dst_block[i] & decoder_.get_32());
        }
        break;
    case set_block_bit_1bit:
        // TODO: optimization
    case set_block_arrbit:
        get_arr_bit(tmp_block, true /*clear target*/);
        goto count_tmp;
        break;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        goto count_tmp;
        break;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_arr(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_bit_digest0:
        bm::bit_block_set(tmp_block, 0);
        this->read_digest0_block(decoder_, tmp_block);
        goto count_tmp;
    case bm::set_block_bitgap_bienc:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_gap(decoder_, tmp_block);
    count_tmp:
        count += bm::bit_operation_and_count(dst_block, tmp_block);
        break;
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif

    } // switch
    return count;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_OR(
                                                    bm::word_t*  dst_block,
                                                    bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    BM_ASSERT(dst_block);

    bitblock_sum_adapter count_adapter;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        goto count_tmp;
    case set_block_bit:
        {
        bitblock_get_adapter ga(dst_block);
        bit_COUNT_OR<bm::word_t> func;
        
        bit_recomb(ga,
                   decoder_,
                   func,
                   count_adapter
                  );
        }
        break;
    case set_block_bit_0runs: 
        {
        unsigned count = 0;
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            unsigned run_end = j + run_length;
            if (run_type)
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    count += word_bitcount(dst_block[j] | decoder_.get_32());
                }
            }
            else
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    count += word_bitcount(dst_block[j]);
                }
            }
        } // for
        return count;
        }
    case set_block_bit_interval:
        {
        unsigned head_idx = decoder_.get_16();
        unsigned tail_idx = decoder_.get_16();
        unsigned count = 0;
        unsigned i;
        for (i = 0; i < head_idx; ++i)
            count += bm::word_bitcount(dst_block[i]);
        for (i = head_idx; i <= tail_idx; ++i)
            count += bm::word_bitcount(dst_block[i] | decoder_.get_32());
        for (i = tail_idx + 1; i < bm::set_block_size; ++i)
            count += bm::word_bitcount(dst_block[i]);
        return count;
        }
    case set_block_bit_1bit:
        // TODO: optimization
    case set_block_arrbit:
        get_arr_bit(tmp_block, true /* clear target*/);
        return bit_operation_or_count(dst_block, tmp_block);
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        goto count_tmp;
    case set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case set_block_arr_bienc_v3:
    case set_block_arr_bienc_v3s:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_arr(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_bit_digest0:
        bm::bit_block_set(tmp_block, 0);
        this->read_digest0_block(decoder_, tmp_block);
        goto count_tmp;
    case bm::set_block_bitgap_bienc:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_gap(decoder_, tmp_block);
    count_tmp:
        return bm::bit_operation_or_count(dst_block, tmp_block);
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif

    } // switch
    return count_adapter.sum();
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_XOR(
                                                    bm::word_t*  dst_block,
                                                    bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    BM_ASSERT(dst_block);

    bitblock_sum_adapter count_adapter;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        goto count_tmp;
    case set_block_bit:
        {
        bitblock_get_adapter ga(dst_block);
        bit_COUNT_XOR<bm::word_t> func;
        
        bit_recomb(ga,
                   decoder_,
                   func,
                   count_adapter
                  );
        }
        break;
    case set_block_bit_0runs: 
        {
        unsigned count = 0;
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            unsigned run_end = j + run_length;
            if (run_type)
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    count += bm::word_bitcount(dst_block[j] ^ decoder_.get_32());
                } // for
            }
            else
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    count += bm::word_bitcount(dst_block[j]);
                } // for
            }
        } // for j
        return count;
        }
    case set_block_bit_interval:
        {
        unsigned head_idx = decoder_.get_16();
        unsigned tail_idx = decoder_.get_16();
        unsigned count = 0;
        unsigned i;
        for (i = 0; i < head_idx; ++i)
            count += bm::word_bitcount(dst_block[i]);
        for (i = head_idx; i <= tail_idx; ++i)
            count += bm::word_bitcount(dst_block[i] ^ decoder_.get_32());
        for (i = tail_idx + 1; i < bm::set_block_size; ++i)
            count += bm::word_bitcount(dst_block[i]);
        return count;
        }
    case set_block_bit_1bit:
        // TODO: optimization
    case set_block_arrbit:
        get_arr_bit(tmp_block, true /* clear target*/);
        goto count_tmp;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        goto count_tmp;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_arr(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        goto count_tmp;
        break;
    case bm::set_block_bit_digest0:
        bm::bit_block_set(tmp_block, 0);
        this->read_digest0_block(decoder_, tmp_block);
        goto count_tmp;
    case bm::set_block_bitgap_bienc:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_gap(decoder_, tmp_block);
    count_tmp:
        return bm::bit_operation_xor_count(dst_block, tmp_block);
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif

    } // switch
    return count_adapter.sum();
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_SUB_AB(
                                                    bm::word_t*  dst_block,
                                                    bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    BM_ASSERT(dst_block);

    bitblock_sum_adapter count_adapter;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        goto count_tmp;
    case set_block_bit:
        {
        bitblock_get_adapter ga(dst_block);
        bit_COUNT_SUB_AB<bm::word_t> func;
        
        bit_recomb(ga, 
                   decoder_,
                   func,
                   count_adapter
                  );
        }
        break;
    case set_block_bit_0runs: 
        {
        unsigned count = 0;
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            unsigned run_end = j + run_length;
            if (run_type)
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    count += word_bitcount(dst_block[j] & ~decoder_.get_32());
                }
            }
            else
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    count += bm::word_bitcount(dst_block[j]);
                }
            }
        } // for
        return count;
        }
    case set_block_bit_interval:
        {
        unsigned head_idx = decoder_.get_16();
        unsigned tail_idx = decoder_.get_16();
        unsigned count = 0;
        unsigned i;
        for (i = 0; i < head_idx; ++i)
            count += bm::word_bitcount(dst_block[i]);
        for (i = head_idx; i <= tail_idx; ++i)
            count += bm::word_bitcount(dst_block[i] & (~decoder_.get_32()));
        for (i = tail_idx + 1; i < bm::set_block_size; ++i)
            count += bm::word_bitcount(dst_block[i]);
        return count;
        }
        break;
    case set_block_bit_1bit:
        //TODO: optimization
    case set_block_arrbit:
        get_arr_bit(tmp_block, true /* clear target*/);
        goto count_tmp;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        goto count_tmp;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_arr(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_bit_digest0:
        bm::bit_block_set(tmp_block, 0);
        this->read_digest0_block(decoder_, tmp_block);
        goto count_tmp;
    case bm::set_block_bitgap_bienc:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_gap(decoder_, tmp_block);
    count_tmp:
        return bm::bit_operation_sub_count(dst_block, tmp_block);
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif

    } // switch
    return count_adapter.sum();
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block_COUNT_SUB_BA(
                                                        bm::word_t*  dst_block,
                                                        bm::word_t*  tmp_block)
{
    BM_ASSERT(this->state_ == e_bit_block);
    BM_ASSERT(dst_block);

    bitblock_sum_adapter count_adapter;
    switch (block_type_)
    {
    case bm::set_block_bwt:
    case bm::set_block_bwt_unpacked:
    case bm::set_block_arithmetic:
    case bm::set_block_bit_0runs_arithmetic:
    case bm::set_block_gap_arithmetic:
        this->read_transform_block(decoder_, block_type_, tmp_block);
        goto count_tmp;
    case set_block_bit:
        {
        bitblock_get_adapter ga(dst_block);
        bit_COUNT_SUB_BA<bm::word_t> func;

        bit_recomb(ga,
                   decoder_,
                   func,
                   count_adapter
                  );
        }
        break;
    case set_block_bit_0runs: 
        {
        unsigned count = 0;
        unsigned char run_type = decoder_.get_8();
        for (unsigned j = 0; j < bm::set_block_size;run_type = !run_type)
        {
            unsigned run_length = decoder_.get_16();
            unsigned run_end = j + run_length;
            if (run_type)
            {
                for (;j < run_end; ++j)
                {
                    BM_ASSERT(j < bm::set_block_size);
                    count += word_bitcount(decoder_.get_32() & (~dst_block[j]));
                }
            }
            else
            {
                j += run_length;
            }
        } // for
        return count;
        }
    case set_block_bit_interval:
        {
        unsigned head_idx = decoder_.get_16();
        unsigned tail_idx = decoder_.get_16();
        unsigned count = 0;
        unsigned i;
        for (i = head_idx; i <= tail_idx; ++i)
            count += bm::word_bitcount(decoder_.get_32() & (~dst_block[i]));
        return count;
        }
        break;
    case set_block_bit_1bit:
        // TODO: optimization
    case set_block_arrbit:
        get_arr_bit(tmp_block, true /* clear target*/);
        goto count_tmp;
    case set_block_arrbit_inv:
        get_inv_arr(tmp_block);
        goto count_tmp;
    case bm::set_block_arr_bienc:
    case bm::set_block_arr_bienc_8bh:
    case bm::set_block_arr_bienc_v3:
    case bm::set_block_arr_bienc_v3s:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_arr(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_arr_bienc_inv:
    case bm::set_block_arr_bienc_inv_v3:
    case bm::set_block_arr_bienc_inv_v3s:
        this->read_bic_arr_inv(decoder_, tmp_block, block_type_);
        goto count_tmp;
    case bm::set_block_bit_digest0:
        bm::bit_block_set(tmp_block, 0);
        this->read_digest0_block(decoder_, tmp_block);
        goto count_tmp;
    case bm::set_block_bitgap_bienc:
        bm::bit_block_set(tmp_block, 0);
        this->read_bic_gap(decoder_, tmp_block);
    count_tmp:
        return bm::bit_operation_sub_count(tmp_block, dst_block);
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(this->err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch
    return count_adapter.sum();
}



template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_arr_bit(
                                          bm::word_t* dst_block,
                                          bool        clear_target) BMNOEXCEPT
{
    BM_ASSERT(this->block_type_ == set_block_arrbit || 
              this->block_type_ == set_block_bit_1bit);
    
    gap_word_t len = decoder_.get_16(); // array length / 1bit_idx
    if (dst_block)
    {
        if (clear_target)
            bm::bit_block_set(dst_block, 0);

        if (this->block_type_ == set_block_bit_1bit)
        {
            // len contains idx of 1 bit set
            set_bit(dst_block, len);
            return 1;
        }

        for (unsigned k = 0; k < len; ++k)
        {
            gap_word_t bit_idx = decoder_.get_16();
            bm::set_bit(dst_block, bit_idx);
        }
    }
    else
    {
        if (this->block_type_ == set_block_bit_1bit)
            return 1; // nothing to do: len var already consumed 16 bits

        // fwd the decode stream
        decoder_.seek(len * 2);
    }
    return len;
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit() BMNOEXCEPT
{
    BM_ASSERT(this->block_type_ == set_block_bit_1bit);
    ++(this->block_idx_);
    this->state_ = e_blocks;

	return decoder_.get_16(); // 1bit_idx	
}

template<typename DEC, typename BLOCK_IDX, class Alloc>
void 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_gap_block(bm::gap_word_t* dst_block)
{
    BM_ASSERT(this->state_ == e_gap_block || 
              this->block_type_ == set_block_bit_1bit);
    BM_ASSERT(dst_block);

    this->read_gap_block(decoder_, block_type_, dst_block, gap_head_);

    ++(this->block_idx_);
    this->state_ = e_blocks;
}


template<typename DEC, typename BLOCK_IDX, class Alloc>
unsigned 
serial_stream_iterator<DEC, BLOCK_IDX, Alloc>::get_bit_block(
                                            bm::word_t*    dst_block,
                                            bm::word_t*    tmp_block,
                                            set_operation  op)
{
    BM_ASSERT(this->state_ == e_bit_block);
    
    get_bit_func_type bit_func = bit_func_table_[op];
    BM_ASSERT(bit_func);
    unsigned cnt = ((*this).*(bit_func))(dst_block, tmp_block);
    this->state_ = e_blocks;
    ++(this->block_idx_);
    return cnt;
}

// ----------------------------------------------------------------------
//
// ----------------------------------------------------------------------


template<class BV>
operation_deserializer<BV>::operation_deserializer()
: temp_block_(0), ref_vect_(0)
{
    temp_block_ = alloc_.alloc_bit_block();
}

template<class BV>
operation_deserializer<BV>::~operation_deserializer()
{
    if (temp_block_)
        alloc_.free_bit_block(temp_block_);
}

/**
    Utility function to process operation using temp vector
    @internal
 */
template<class BV>
typename BV::size_type process_operation(BV& bv,
                                         BV& bv_tmp,
                                         bm::set_operation op)
{
    typename BV::size_type count = 0;
    switch (op)
    {
    case set_AND:
        bv.bit_and(bv_tmp, BV::opt_compress);
        break;
    case set_ASSIGN:
        bv.swap(bv_tmp);
        break;
    case set_OR:
        bv.bit_or(bv_tmp);
        break;
    case set_SUB:
        bv.bit_sub(bv_tmp);
        break;
    case set_XOR:
        bv.bit_xor(bv_tmp);
        break;
    case set_COUNT: case set_COUNT_B:
        count = bv_tmp.count();
        break;
    case set_COUNT_A:
        count = bv.count();
        break;
    case set_COUNT_AND:
        count = bm::count_and(bv, bv_tmp);
        break;
    case set_COUNT_XOR:
        count = bm::count_xor(bv, bv_tmp);
        break;
    case set_COUNT_OR:
        count = bm::count_or(bv, bv_tmp);
        break;
    case set_COUNT_SUB_AB:
        count = bm::count_sub(bv, bv_tmp);
        break;
    case set_COUNT_SUB_BA:
        count = bm::count_sub(bv_tmp, bv);
        break;
    case set_END:
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            //throw std::logic_error(err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch

    return count;
}


template<class BV>
typename operation_deserializer<BV>::size_type
operation_deserializer<BV>::deserialize_xor(bvector_type&       bv,
                                            const unsigned char* buf,
                                            set_operation        op,
                                            bool                 /*exit_on_one*/)
{
    if (op == set_OR)
    {
        bm::deserialize(bv, buf, temp_block_, ref_vect_);
        return 0;
    }
    bvector_type bv_tmp;
    bm::deserialize(bv_tmp, buf, temp_block_, ref_vect_);
    return deserialize_xor(bv, bv_tmp, op);
}

template<class BV>
void operation_deserializer<BV>::deserialize_xor_range(
                                bvector_type&       bv,
                                const unsigned char* buf,
                                size_type            idx_from,
                                size_type            idx_to)
{
    bv.clear();

    ByteOrder bo_current = globals<true>::byte_order();

    bm::decoder dec(buf);
    unsigned char header_flag = dec.get_8();
    ByteOrder bo = bo_current;
    if (!(header_flag & BM_HM_NO_BO))
    {
        bo = (bm::ByteOrder) dec.get_8();
    }

    if (bo_current == bo)
    {
        de_.set_ref_vectors(ref_vect_);
        de_.set_range(idx_from, idx_to);
        de_.deserialize(bv, buf);
        de_.reset();
    }
    else
    {
        switch (bo_current)
        {
        case BigEndian:
            {
                deserializer<BV, bm::decoder_big_endian> deserial;
                deserial.set_ref_vectors(ref_vect_);
                deserial.set_range(idx_from, idx_to);
                deserial.deserialize(bv, buf);
            }
            break;
        case LittleEndian:
            {
                deserializer<BV, bm::decoder_little_endian> deserial;
                deserial.set_ref_vectors(ref_vect_);
                deserial.set_range(idx_from, idx_to);
                deserial.deserialize(bv, buf);
            }
            break;
        default:
            BM_ASSERT(0);
        };
    }
    bv.keep_range_no_check(idx_from, idx_to);
}



template<class BV>
typename operation_deserializer<BV>::size_type
operation_deserializer<BV>::deserialize_xor(bvector_type&       bv,
                                            bvector_type&       bv_tmp,
                                            set_operation       op)
{
    size_type count = 0;
    switch (op)
    {
    case set_AND:
        bv.bit_and(bv_tmp, bvector_type::opt_compress);
        break;
    case set_ASSIGN:
        bv.swap(bv_tmp);
        break;
    case set_SUB:
        bv -= bv_tmp;
        break;
    case set_XOR:
        bv ^= bv_tmp;
        break;
    case set_COUNT: case set_COUNT_B:
        count = bv_tmp.count();
        break;
    case set_COUNT_A:
        return bv.count();
    case set_COUNT_AND:
        count += bm::count_and(bv, bv_tmp);
        break;
    case set_COUNT_XOR:
        count += bm::count_xor(bv, bv_tmp);
        break;
    case set_COUNT_OR:
        count += bm::count_or(bv, bv_tmp);
        break;
    case set_COUNT_SUB_AB:
        count += bm::count_sub(bv, bv_tmp);
        break;
    case set_COUNT_SUB_BA:
        count += bm::count_sub(bv_tmp, bv);
        break;
    case set_END:
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error("BM: serialization error");
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch

    return count;
}



template<class BV>
typename operation_deserializer<BV>::size_type
operation_deserializer<BV>::deserialize(bvector_type&        bv,
                                        const unsigned char* buf, 
                                        set_operation        op,
                                        bool                 exit_on_one)
{
    ByteOrder bo_current = globals<true>::byte_order();
    bm::decoder dec(buf);
    unsigned char header_flag = dec.get_8();

    if (header_flag & BM_HM_HXOR) // XOR compression
    {
        BM_ASSERT(ref_vect_); // reference vector must be set
        return deserialize_xor(bv, buf, op, exit_on_one);
    }

    ByteOrder bo = bo_current;
    if (!(header_flag & BM_HM_NO_BO))
        bo = (bm::ByteOrder) dec.get_8();

    if (op == bm::set_ASSIGN)
    {
        bv.clear(true);
        op = bm::set_OR;
    }

    if (header_flag & BM_HM_SPARSE)
    {
        // Sparse OR can decode directly; other operations need a temporary
        // vector. The generic entry point handles differing byte order.
        bvector_type& target = op == bm::set_OR ? bv : bv_tmp_;
        if (op != bm::set_OR)
        {
            target.clear(true);
            target.set_new_blocks_strat(bm::BM_GAP);
        }
        if (bo_current == bo)
        {
            de_.reset();
            de_.deserialize(target, buf);
        }
        else
        {
            bm::deserialize(target, buf);
        }
        return op == bm::set_OR ? 0 : bm::process_operation(bv, target, op);
    }

    if (bo_current == bo)
    {
        serial_stream_current ss(buf, &iterator_workspace_);
        return it_d_.deserialize(bv, ss, temp_block_, op, exit_on_one);
    }
    switch (bo_current) 
    {
    case BigEndian:
        {
            serial_stream_be ss(buf, &iterator_workspace_);
            return it_d_be_.deserialize(bv, ss, temp_block_, op, exit_on_one);
        }
    case LittleEndian:
        {
            serial_stream_le ss(buf, &iterator_workspace_);
            return it_d_le_.deserialize(bv, ss, temp_block_, op, exit_on_one);
        }
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error("BM::platform error: unknown endianness");
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    };
}

template<class BV>
void operation_deserializer<BV>::deserialize_range(
                       bvector_type&        bv,
                       const unsigned char* buf,
                       size_type            idx_from,
                       size_type            idx_to)
{
    ByteOrder bo_current = globals<true>::byte_order();
    bm::decoder dec(buf);
    unsigned char header_flag = dec.get_8();
    ByteOrder bo = bo_current;
    if (!(header_flag & BM_HM_NO_BO))
        bo = (bm::ByteOrder) dec.get_8();

    // check if it is empty fresh vector, set the range then
    //
    blocks_manager_type& bman = bv.get_blocks_manager();
    if (!bman.is_init())
        bv.set_range(idx_from, idx_to);
    else
    {} // assume that the target range set outside the call


    if (header_flag & BM_HM_HXOR) // XOR compression
    {
        BM_ASSERT(ref_vect_);
        bvector_type bv_tmp;
        deserialize_xor_range(bv_tmp, buf, idx_from, idx_to);
        if (bv.any())
        {
            bv.bit_and(bv_tmp, bvector_type::opt_compress);
        }
        else
        {
            bv.swap(bv_tmp);
        }
        return;
    }

    if (header_flag & BM_HM_SPARSE)
    {
        bv_tmp_.clear(true);
        bv_tmp_.set_new_blocks_strat(bm::BM_GAP);
        if (bo_current == bo)
        {
            de_.reset();
            de_.set_range(idx_from, idx_to);
            de_.deserialize(bv_tmp_, buf);
            de_.reset();
        }
        else
        {
            bm::deserialize_range(bv_tmp_, buf, idx_from, idx_to);
        }
        if (bv.any())
        {
            bv.bit_and(bv_tmp_, bvector_type::opt_compress);
        }
        else
        {
            bv.swap(bv_tmp_);
        }
        return;
    }

    const bm::set_operation op = bm::set_AND;

    if (bo_current == bo)
    {
        serial_stream_current ss(buf, &iterator_workspace_);
        it_d_.set_range(idx_from, idx_to);
        it_d_.deserialize(bv, ss, temp_block_, op, false);
        it_d_.unset_range();
        return;
    }
    switch (bo_current)
    {
    case BigEndian:
        {
            serial_stream_be ss(buf, &iterator_workspace_);
            it_d_be_.set_range(idx_from, idx_to);
            it_d_be_.deserialize(bv, ss, temp_block_, op, false);
            it_d_be_.unset_range();
            return;
        }
    case LittleEndian:
        {
            serial_stream_le ss(buf, &iterator_workspace_);
            it_d_le_.set_range(idx_from, idx_to);
            it_d_le_.deserialize(bv, ss, temp_block_, op, false);
            it_d_le_.unset_range();
            return;
        }
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error("BM::platform error: unknown endianness");
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    };
    return;
}



// ------------------------------------------------------------------

template<class BV, class SerialIterator>
void iterator_deserializer<BV, SerialIterator>::set_range(
                                        size_type from, size_type to)
{
    is_range_set_ = true;
    nb_range_from_ = (from >> bm::set_block_shift);
    nb_range_to_ = (to >> bm::set_block_shift);
}


template<class BV, class SerialIterator>
void iterator_deserializer<BV, SerialIterator>::load_id_list(
                                            bvector_type&         bv, 
                                            serial_iterator_type& sit,
                                            unsigned              id_count,
                                            bool                  set_clear)
{
    const unsigned win_size = 64;
    bm::id_t id_buffer[win_size+1];

    if (set_clear)  // set bits
    {
        for (unsigned i = 0; i <= id_count;)
        {
            unsigned j;
            for (j = 0; j < win_size && i <= id_count; ++j, ++i) 
            {
                id_buffer[j] = sit.get_id();
                sit.next();
            } // for j
            bm::combine_or(bv, id_buffer, id_buffer + j);
        } // for i
    } 
    else // clear bits
    {
        for (unsigned i = 0; i <= id_count;)
        {
            unsigned j;
            for (j = 0; j < win_size && i <= id_count; ++j, ++i) 
            {
                id_buffer[j] = sit.get_id();
                sit.next();
            } // for j
            bm::combine_sub(bv, id_buffer, id_buffer + j);
        } // for i
    }
}

template<class BV, class SerialIterator>
typename iterator_deserializer<BV, SerialIterator>::size_type
iterator_deserializer<BV, SerialIterator>::finalize_target_vector(
                                        blocks_manager_type& bman,
                                        set_operation        op,
                                        size_type            bv_block_idx)
{
    size_type count = 0;
    switch (op)
    {
    case set_OR:    case set_SUB:     case set_XOR:
    case set_COUNT: case set_COUNT_B: case set_COUNT_AND:
    case set_COUNT_SUB_BA:
        // nothing to do
        break;
    case set_ASSIGN: case set_AND:
        {
            block_idx_type nblock_last = (bm::id_max >> bm::set_block_shift);
            if (bv_block_idx <= nblock_last)
                bman.set_all_zero(bv_block_idx, nblock_last); // clear the tail
        }
        break;
    case set_COUNT_A: case set_COUNT_OR: case set_COUNT_XOR:
    case set_COUNT_SUB_AB:
        // count bits in the target vector
        {
            unsigned i, j;
            bm::get_block_coord(bv_block_idx, i, j);
            bm::word_t*** blk_root = bman.top_blocks_root();
            unsigned top_size = bman.top_block_size();
            for (;i < top_size; ++i)
            {
                bm::word_t** blk_blk = blk_root[i];
                if (blk_blk == 0) 
                {
                    bv_block_idx+=bm::set_sub_array_size-j;
                    j = 0;
                    continue;
                }
                // TODO: optimize for FULL top level
                for (; j < bm::set_sub_array_size; ++j, ++bv_block_idx)
                {
                    if (blk_blk[j])
                        count += bman.block_bitcount(blk_blk[j]);
                } // for j
                j = 0;
            } // for i
        }
        break;
    case set_END:
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    }
    return count;
}

template<class BV, class SerialIterator>
typename iterator_deserializer<BV, SerialIterator>::size_type
iterator_deserializer<BV, SerialIterator>::process_id_list(
                                    bvector_type&         bv, 
                                    serial_iterator_type& sit,
                                    set_operation         op)
{
    size_type count = 0;
    unsigned id_count = sit.get_id_count();
    bool set_clear = true;
    switch (op)
    {
    case set_AND:
        {
            // TODO: use some more optimal algorithm without temp vector
            BV bv_tmp(BM_GAP);
            load_id_list(bv_tmp, sit, id_count, true);
            bv &= bv_tmp;
        }
        break;
    case set_ASSIGN:
        BM_ASSERT(0);
        BM_FALLTHROUGH;
        // fall through
    case set_OR:
        set_clear = true;
        BM_FALLTHROUGH;
        // fall through
    case set_SUB:
        load_id_list(bv, sit, id_count, set_clear);
        break;
    case set_XOR:
        for (unsigned i = 0; i < id_count; ++i)
        {
            bm::id_t id = sit.get_id();
            bv[id] ^= true;
            sit.next();
        } // for
        break;
    case set_COUNT: case set_COUNT_B:
        for (unsigned i = 0; i < id_count; ++i)
        {
            /* bm::id_t id = */ sit.get_id();
            ++count;
            sit.next();
        } // for
        break;
    case set_COUNT_A:
        return bv.count();
    case set_COUNT_AND:
        for (size_type i = 0; i < id_count; ++i)
        {
            bm::id_t id = sit.get_id();
            count += bv.get_bit(id);
            sit.next();
        } // for
        break;
    case set_COUNT_XOR:
        {
            // TODO: get rid of the temp vector
            BV bv_tmp(BM_GAP);
            load_id_list(bv_tmp, sit, id_count, true);
            count += bm::count_xor(bv, bv_tmp);
        }
        break;
    case set_COUNT_OR:
        {
            // TODO: get rid of the temp. vector
            BV bv_tmp(BM_GAP);
            load_id_list(bv_tmp, sit, id_count, true);
            count += bm::count_or(bv, bv_tmp);
        }
        break;
    case set_COUNT_SUB_AB:
        {
            // TODO: get rid of the temp. vector
            BV bv_tmp(bv);
            load_id_list(bv_tmp, sit, id_count, false);
            count += bv_tmp.count();
        }
        break;
    case set_COUNT_SUB_BA:
        {
            BV bv_tmp(BM_GAP);
            load_id_list(bv_tmp, sit, id_count, true);
            count += bm::count_sub(bv_tmp, bv);        
        }
        break;
    case set_END:
    default:
        BM_ASSERT(0);
        #ifndef BM_NO_STL
            throw std::logic_error(err_msg());
        #else
            BM_THROW(BM_ERR_SERIALFORMAT);
        #endif
    } // switch

    return count;
}


template<class BV, class SerialIterator>
typename iterator_deserializer<BV, SerialIterator>::size_type
iterator_deserializer<BV, SerialIterator>::deserialize(
                                       bvector_type&         bv, 
                                       serial_iterator_type& sit, 
                                       bm::word_t*           temp_block,
                                       set_operation         op,
                                       bool                  exit_on_one)
{
    BM_ASSERT(temp_block);

    size_type count = 0;
    gap_word_t   gap_temp_block[bm::gap_equiv_len * 4];
    gap_temp_block[0] = 0;

    blocks_manager_type& bman = bv.get_blocks_manager();
    if (!bman.is_init())
        bman.init_tree();

    if (sit.bv_size() && (sit.bv_size() > bv.size()))
        bv.resize(sit.bv_size());

    typename serial_iterator_type::iterator_state state;
    state = sit.get_state();
    if (state == serial_iterator_type::e_list_ids)
    {
        count = process_id_list(bv, sit, op);
        return count;
    }

    size_type bv_block_idx = 0;
    size_type empty_op_cnt = 0; // counter for empty target operations
    
    for (;1;)
    {
        bm::set_operation sop = op;
        if (sit.is_eof()) // argument stream ended
        {
            count += finalize_target_vector(bman, op, bv_block_idx);
            return count;
        }

        state = sit.state();
        switch (state)
        {
        case serial_iterator_type::e_blocks:
            sit.next(); 

            // try to skip forward
            //
            if (is_range_set_ && (bv_block_idx < nb_range_from_))
            {
                // TODO: use saved bookmark block-idx
                bool skip_flag = sit.try_skip(bv_block_idx, nb_range_from_);
                if (skip_flag)
                {
                    bv_block_idx = sit.block_idx();
                    BM_ASSERT(bv_block_idx <= nb_range_from_);
                    BM_ASSERT(sit.state() == serial_iterator_type::e_blocks);
                }
            }
            continue;
        case serial_iterator_type::e_bit_block:
            {
            BM_ASSERT(sit.block_idx() == bv_block_idx);
            unsigned i0, j0;
            bm::get_block_coord(bv_block_idx, i0, j0);
            bm::word_t* blk = bman.get_block_ptr(i0, j0);
            if (IS_FULL_BLOCK(blk) && op == bm::set_OR &&
                (sit.get_block_type() == bm::set_block_bwt ||
                 sit.get_block_type() == bm::set_block_bwt_unpacked ||
                 sit.get_block_type() == bm::set_block_arithmetic ||
                 sit.get_block_type() == bm::set_block_bit_0runs_arithmetic ||
                 sit.get_block_type() == bm::set_block_gap_arithmetic))
            {
                // Consume and validate without deoptimizing FULL or running BWT.
                sit.get_bit_block(nullptr, temp_block, bm::set_ASSIGN);
                break;
            }
            if (!blk)
            {
                switch (op)
                {
                case set_AND:          case set_SUB: case set_COUNT_AND:
                case set_COUNT_SUB_AB: case set_COUNT_A:
                    // one arg is 0, so the operation gives us zero
                    // all we need to do is to seek the input stream
                    sop = set_ASSIGN;
                    break;

                case set_OR: case set_XOR: case set_ASSIGN:
                    blk = bman.make_bit_block(bv_block_idx);
                    break;

                case set_COUNT:        case set_COUNT_XOR: case set_COUNT_OR:
                case set_COUNT_SUB_BA: case set_COUNT_B:
                    // first arg is not required (should work as is)
                    sop = set_COUNT;
                    break;

                case set_END:
                default:
                    BM_ASSERT(0);
                    #ifndef BM_NO_STL
                        throw std::logic_error(err_msg());
                    #else
                        BM_THROW(BM_ERR_SERIALFORMAT);
                    #endif
                }
            }
            else // block exists
            {
                int is_gap = BM_IS_GAP(blk);
                if (is_gap || IS_FULL_BLOCK(blk))
                {
                    if (IS_FULL_BLOCK(blk) && is_const_set_operation(op))
                    {
                        blk = FULL_BLOCK_REAL_ADDR;
                    }
                    else
                    {
                        // TODO: make sure const operations do not 
                        // deoptimize GAP blocks
                        blk = bman.deoptimize_block(bv_block_idx);
                    }
                }
            }

            // 2 bit-blocks recombination
            unsigned c = sit.get_bit_block(blk, temp_block, sop);
            count += c;
			if (exit_on_one && count) // early exit
				return count;
            switch (op) // target block optimization for non-const operations
            {
            case set_AND: case set_SUB: case set_XOR: case set_OR:
                bman.optimize_bit_block(i0, j0, bvector_type::opt_compress);
                break;
            default: break;
            } // switch

            }
            break;

        case serial_iterator_type::e_zero_blocks:
            {
            BM_ASSERT(bv_block_idx == sit.block_idx());
            
            switch (op)
            {
            case set_ASSIGN: // nothing to do to rewind fwd
            case set_SUB: case set_COUNT_AND:    case set_OR:
            case set_XOR: case set_COUNT_SUB_BA: case set_COUNT_B:
                bv_block_idx = sit.skip_mono_blocks();
                continue;
                
            case set_AND: // clear the range
                {
                    size_type nb_start = bv_block_idx;
                    bv_block_idx = sit.skip_mono_blocks();
                    bman.set_all_zero(nb_start, bv_block_idx-1);
                }
                continue;
            case set_END:
            default:
                break;
            } // switch op

            
            unsigned i0, j0;
            bm::get_block_coord(bv_block_idx, i0, j0);
            bm::word_t* blk = bman.get_block_ptr(i0, j0);

            sit.next();

            if (blk)
            {
                switch (op)
                {
                case set_AND: case set_ASSIGN:
                    // the result is 0
                    //blk =
                    bman.zero_block(bv_block_idx);
                    break;

                case set_SUB: case set_COUNT_AND:    case set_OR:
                case set_XOR: case set_COUNT_SUB_BA: case set_COUNT_B:
                    // nothing to do
                    break;
                
                case set_COUNT_SUB_AB: case set_COUNT_A: case set_COUNT_OR:
                case set_COUNT:        case set_COUNT_XOR:
                    // valid bit block recombined with 0 block
                    // results with same block data
                    // all we need is to bitcount bv block
                    {
                    count += blk ? bman.block_bitcount(blk) : 0;
					if (exit_on_one && count) // early exit
						return count;
                    }
                    break;
                case set_END:
                default:
                    BM_ASSERT(0);
                } // switch op
            } // if blk
            }
            break;

        case serial_iterator_type::e_one_blocks:
            {
            BM_ASSERT(bv_block_idx == sit.block_idx());
            unsigned i0, j0;
            bm::get_block_coord(bv_block_idx, i0, j0);
            bm::word_t* blk = bman.get_block_ptr(i0, j0);

            sit.next();

            switch (op)
            {
            case set_OR: case set_ASSIGN:
                bman.set_block_all_set(bv_block_idx);
                break;
            case set_COUNT_OR: case set_COUNT_B: case set_COUNT:
                // block becomes all set
                count += bm::bits_in_block;
                break;
            case set_SUB:
                //blk =
                bman.zero_block(bv_block_idx);
                break;
            case set_COUNT_SUB_AB: case set_AND:
                // nothing to do, check maybe nothing else to do at all
                if (++empty_op_cnt > 64)
                {
                    size_type last_id;
                    bool b = bv.find_reverse(last_id);
                    if (!b)
                        return count;
                    size_type last_nb = (last_id >> bm::set_block_shift);
                    if (last_nb < bv_block_idx)
                        return count; // early exit, nothing to do here
                    empty_op_cnt = 0;
                }
                break;
            case set_COUNT_AND: case set_COUNT_A:
                count += blk ? bman.block_bitcount(blk) : 0;
                break;
            default:
                if (blk)
                {
                    switch (op)
                    {
                    case set_XOR:
                        blk = bman.deoptimize_block(bv_block_idx);
                        bm::bit_block_xor(blk, FULL_BLOCK_REAL_ADDR);
                        break;
                    case set_COUNT_XOR:
                        {
                        count += 
                            combine_count_operation_with_block(
                                                blk,
                                                FULL_BLOCK_REAL_ADDR,
                                                bm::COUNT_XOR);
                        }
                        break;
                    case set_COUNT_SUB_BA:
                        {
                        count += 
                            combine_count_operation_with_block(
                                                blk,
                                                FULL_BLOCK_REAL_ADDR,
                                                bm::COUNT_SUB_BA);
                        }
                        break;
                    default:
                        BM_ASSERT(0);
                    } // switch
                }
                else // blk == 0 
                {
                    switch (op)
                    {
                    case set_XOR:
                        // 0 XOR 1 = 1
                        bman.set_block_all_set(bv_block_idx);
                        break;
                    case set_COUNT_XOR:
                        count += bm::bits_in_block;
                        break;
                    case set_COUNT_SUB_BA:
                        // 1 - 0 = 1
                        count += bm::bits_in_block;
                        break;
                    default:
                        break;
                    } // switch
                } // else
            } // switch
            if (exit_on_one && count) // early exit
				   return count;
            }
            break;

        case serial_iterator_type::e_gap_block:
            {
            BM_ASSERT(bv_block_idx == sit.block_idx());

            unsigned i0, j0;
            bm::get_block_coord(bv_block_idx, i0, j0);
            const bm::word_t* blk = bman.get_block(i0, j0);

            sit.get_gap_block(gap_temp_block);

            unsigned len = gap_length(gap_temp_block);
            int level = gap_calc_level(len, bman.glen());
            --len;

            bool const_op = is_const_set_operation(op);
            if (const_op)
            {
                distance_metric metric = operation2metric(op);
                bm::word_t* gptr = (bm::word_t*)gap_temp_block;
                BMSET_PTRGAP(gptr);
                unsigned c = 
                    combine_count_operation_with_block(
                                        blk,
                                        gptr,
                                        metric);
                count += c;
                if (exit_on_one && count) // early exit
				    return count;

            }
            else // non-const set operation
            {
                if ((sop == set_ASSIGN) && blk) // target block override
                {
                    bman.zero_block(bv_block_idx);
                    sop = set_OR;
                }
                if (blk == 0) // target block not found
                {
                    switch (sop)
                    {
                    case set_AND: case set_SUB:
                        break;
                    case set_OR: case set_XOR: case set_ASSIGN:
                        bman.set_gap_block(
                            bv_block_idx, gap_temp_block, level);
                        break;
                    
                    default:
                        BM_ASSERT(0);
                    } // switch
                }
                else  // target block exists
                {
                    bm::operation bop = bm::setop2op(op);
                    if (level == -1) // too big to GAP
                    {
                        gap_convert_to_bitset(temp_block, gap_temp_block);
                        bv.combine_operation_with_block(bv_block_idx, 
                                                        temp_block, 
                                                        0, // BIT
                                                        bop);
                    }
                    else // GAP fits
                    {
                        set_gap_level(gap_temp_block, level);
                        bv.combine_operation_with_block(
                                                bv_block_idx, 
                                                (bm::word_t*)gap_temp_block, 
                                                1,  // GAP
                                                bop);
                    }
                }
                if (exit_on_one) 
                {
                    bm::get_block_coord(bv_block_idx, i0, j0);
                    blk = bman.get_block_ptr(i0, j0);
                    if (blk)
                    {
                        bool z = bm::check_block_zero(blk, true/*deep check*/);
                        if (!z) 
                            return 1;
                    } 
                } // if exit_on_one

            } // if else non-const op
            }
            break;

        default:
            BM_ASSERT(0);
            #ifndef BM_NO_STL
                throw std::logic_error(err_msg());
            #else
                BM_THROW(BM_ERR_SERIALFORMAT);
            #endif
        } // switch

        ++bv_block_idx;
        BM_ASSERT(bv_block_idx);

        if (is_range_set_ && (bv_block_idx > nb_range_to_))
            break;

    } // for (deserialization)

    return count;
}



} // namespace bm


#ifdef _MSC_VER
#pragma warning( pop )
#endif


#endif
