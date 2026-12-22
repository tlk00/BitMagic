#ifndef BM_SERIALIZATION_RANGE_TESTS_H__
#define BM_SERIALIZATION_RANGE_TESTS_H__

/** @file serialization_range_tests.h
    @brief Stress checks for block allocation and stream seeks during range reads.
    Both address widths use the low-level readers so no wrapper can trim
    the destination before the test examines its allocated blocks.
*/
#include <cassert>
#include <cstddef>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include "bmserial.h"
#include "bmfio.h"
#include "bmserial_profile.h"

namespace serialization_range_test
{

/** @internal Count logical seeks, including jumps within the channel buffer.
    @ingroup bvserial
*/
struct RangeChannel : bm::streams_decoder
{
    using bm::streams_decoder::streams_decoder;
    unsigned seeks = 0; ///< Number of seek requests during this decode.

    /// Count a request for BLOB-relative offset pos and return its success.
    bool seek(std::size_t pos);
};

inline
bool RangeChannel::seek(std::size_t pos)
{
    ++seeks;
    return bm::streams_decoder::seek(pos);
}

/** Read a range with partial endpoints into empty and prepopulated OR targets.
    @param source Original vector used as an independent range oracle.
    @param bytes Serialized source, borrowed for both reads.
    @param refs Optional borrowed reference planes with target row zero.
    @param base First bit of the requested block.
    @param blocks Expected allocated data blocks in a fresh target. FULL
        pointers and zero blocks do not contribute to this count.
    @param span Number of consecutive blocks touched by the requested range.
    @param expected_seeks Optional number of bookmark seeks per stream read.
*/
template<class BVect>
void CheckRange(const BVect& source,
                const typename bm::serializer<BVect>::buffer& bytes,
                const bm::bv_ref_vector<BVect>* refs,
                typename BVect::size_type base, unsigned blocks, unsigned span = 1,
                std::optional<unsigned> expected_seeks = {})
{
    const auto from = base + 7;
    const auto to = base + span * bm::gap_max_bits - 14;
    bm::deserializer<BVect, bm::decoder> ram;
    bm::streams_deserializer<BVect> stream;
    ram.set_ref_vectors(refs);
    stream.set_ref_vectors(refs);
    ram.set_gather_target_id(0);
    stream.set_gather_target_id(0);
    ram.set_range(from, to);
    stream.set_range(from, to);
    const std::string blob(reinterpret_cast<const char*>(bytes.data()), bytes.size());
    for (bool merge : {false, true})
    {
        BVect target(bm::BM_GAP);
        if (merge)
        {
            if (base)
            {
                target.set(3);
            }
            target.set(from + 1);
        }
        BVect expected;
        expected.copy_range(source, from, to);
        if (merge)
        {
            expected.set(from + 1);
        }
        BVect memory(target), streamed(target);
        const auto consumed = ram.deserialize(memory, bytes.data());
        assert(consumed && consumed <= bytes.size());
        std::istringstream input(blob + "!");
        RangeChannel channel(input);
        assert(stream.deserialize(streamed, channel));
        assert(!expected_seeks || channel.seeks == *expected_seeks);
        assert(input.get() == '!');
        for (auto* result : {&memory, &streamed})
        {
            typename BVect::statistics st;
            result->calc_stat(&st);
            // Count the caller's existing prefix block, if any.
            const auto count = blocks + unsigned(merge && base);
            if (st.bit_blocks + st.gap_blocks != count)
            {
                std::cerr << (result == &memory ? "RAM" : "stream")
                          << " from=" << from << " merge=" << merge
                          << " BIT=" << st.bit_blocks << " GAP=" << st.gap_blocks
                          << " bytes=" << st.memory_used << " expected blocks="
                          << count << std::endl;
            }
            assert(st.bit_blocks + st.gap_blocks == count);
            assert(!merge || !base || result->test(3));
            result->keep_range(from, to);
            assert(*result == expected);
        } // for result
    } // for merge
}

/** Cross the lower boundary between separate and shared XOR records.
    Each record selects the first reference wave, with an empty residual.
    The last selected block must survive skipping all previous references.
*/
template<class BVect>
void CheckGather()
{
    using Size = typename BVect::size_type;
    typename bm::serializer<BVect>::buffer bytes;
    bytes.resize(128);
    bm::encoder enc(bytes.data(), bytes.size());
    enc.put_8(bm::BM_HM_NO_BO | bm::BM_HM_NO_GAPL | bm::BM_HM_HXOR);
    Size base = 0;
#ifdef BM64ADDR
    enc.put_8(bm::set_block_32zero);
    enc.put_32(65536);
    base = Size(1) << 32;
#endif
    const unsigned char ops[] = {
        bm::set_block_xor_gather, bm::set_block_xor_ref_delta,
        bm::set_block_xor_parallel_gather, bm::set_block_xor_ref_shared
    };
    BVect source, reference;
    for (unsigned i = 0; i < 4; ++i)
    {
        const Size pos = base + i * bm::gap_max_bits + 100 + i;
        source.set(pos);
        reference.set(pos);
        reference.set(pos + 2048);
        enc.put_8(ops[i]);
        if (ops[i] == bm::set_block_xor_gather ||
            ops[i] == bm::set_block_xor_parallel_gather)
        {
            enc.put_8(3); // Delta row IDs with explicit polarity.
        }
        enc.put_h64(1);
        const bool shared = ops[i] == bm::set_block_xor_parallel_gather ||
                            ops[i] == bm::set_block_xor_ref_shared;
        if (shared)
        {
            enc.put_8(bm::set_block_1zero);
        }
        {
            bm::bit_out<bm::encoder> bits(enc);
            bits.gamma(1);
            bits.put_bit(0);
        }
        if (!shared)
        {
            enc.put_8(bm::set_block_1zero);
        }
    } // for i
    // A final plain block exercises a prefix containing both shared formats.
    enc.put_8(bm::set_block_bit_1bit);
    enc.put_16(37);
    source.set(base + 4 * bm::gap_max_bits + 37);
    enc.put_8(bm::set_block_end);
    bytes.resize(enc.size());
    bm::bv_ref_vector<BVect> refs;
    refs.add(&reference, 1);
    bm::serialization_opcode_collector<BVect> collector;
    bm::serialization_opcode_profile report;
    collector.add_blob(bytes.data(), bytes.size(), report);
    assert(report.reconciles());
    for (unsigned op : ops)
    {
        assert(report.opcode[op].count == 1);
    } // for op
    for (unsigned i = 0; i < 5; ++i)
    {
        CheckRange(source, bytes, &refs, base + i * bm::gap_max_bits, 1);
    } // for i
}

/** Check the legacy count-prefixed format which bypasses the opcode loop. */
template<class BVect>
void CheckIdList()
{
    typename bm::serializer<BVect>::buffer bytes;
    bytes.resize(32);
    bm::encoder enc(bytes.data(), bytes.size());
    enc.put_8(bm::BM_HM_ID_LIST | bm::BM_HM_NO_BO);
    enc.put_32(3);
    BVect source;
    for (unsigned i = 0; i < 3; ++i)
    {
        const unsigned id = i * bm::gap_max_bits + 31;
        enc.put_32(id);
        source.set(id);
    } // for i
    bytes.resize(enc.size());
    CheckRange<BVect>(source, bytes, nullptr, 2 * bm::gap_max_bits, 1);
}

/** Exercise real bookmark jumps followed by an unmarked prefix, with and
    without reference coding. Verify the actual wire records in both modes.
*/
template<class BVect>
void Run()
{
    using Writer = bm::serializer<BVect>;
    using Size = typename BVect::size_type;
    const Size width = bm::gap_max_bits;
    BVect source, reference;
    std::mt19937 rng(713);
    const unsigned per_thousand[] = {500, 170, 830, 500};
    for (unsigned group = 0; group < 4; ++group)
    {
        const Size base = group * 4 * width;
        // A raw or BIC block ensures a nonzero bookmark offset. Follow it
        // with a near match, an exact copy and a short GAP.
        for (unsigned i = 0; i < width; ++i)
        {
            if (rng() % 1000 < per_thousand[group])
            {
                source.set(base + i);
            }
            for (unsigned j : {1u, 2u})
            {
                if (rng() & 1u)
                {
                    source.set(base + j * width + i);
                    reference.set(base + j * width + i);
                }
            } // for j
        } // for i
        source.flip(base + width + 151);
        source.set_range(base + 3 * width + 100, base + 3 * width + 130);
    } // for group
    source.set_range(16 * width, 19 * width - 1);
    source.set(19 * width + 20);
    source.optimize();
    reference.optimize();
    bm::bv_ref_vector<BVect> refs;
    refs.add(&source, 0);
    refs.add(&reference, 1);
    for (bool use_xor : {false, true})
    {
        typename Writer::xor_sim_model_type model;
        Writer writer;
        writer.set_compression_level(6);
        if (use_xor)
        {
            writer.set_ref_vectors(&refs);
            writer.compute_sim_model(model, refs, bm::xor_sim_params());
            writer.set_sim_model(&model);
            writer.set_curr_ref_idx(0);
        }
        for (bool bookmarks : {false, true})
        {
            writer.set_bookmarks(bookmarks, 4);
            typename Writer::buffer bytes;
            writer.serialize(source, bytes);
            bm::serialization_opcode_collector<BVect> collector;
            bm::serialization_opcode_profile report;
            collector.add_blob(bytes.data(), bytes.size(), report);
            assert(report.reconciles());
            std::cout << "Range prefix XOR=" << use_xor << " bookmarks="
                      << bookmarks << " opcodes";
            for (unsigned op = 0; op < 256; ++op)
            {
                if (report.opcode[op].count)
                {
                    std::cout << ' ' << op << 'x' << report.opcode[op].count;
                }
            } // for op
            std::cout << std::endl;
            assert(report.opcode[bm::set_block_bit].count == (use_xor ? 2u : 10u));
            assert(report.opcode[bm::set_block_arr_bienc_v3s].count == 1);
            assert(report.opcode[bm::set_block_arr_bienc_inv_v3s].count == 1);
            assert(report.opcode[bm::set_block_gap_egamma_v3].count == 4);
            assert(report.opcode[bm::set_block_ref_eq].count == (use_xor ? 4u : 0u));
            assert(report.opcode[bm::set_block_xor_ref8_um].count == (use_xor ? 4u : 0u));
            assert(report.opcode[bm::set_nb_sync_mark8].count == (bookmarks ? 4u : 0u));
            assert(report.opcode[bm::set_block_8one].count == 1);
            const auto* planes = use_xor ? &refs : nullptr;
            // Starting in block zero needs no probes. Reaching block eight
            // takes two forward jumps, then all bookmarks are in the range.
            CheckRange(source, bytes, planes, 0, 16, 16, 0);
            CheckRange(source, bytes, planes, 8 * width, 8, 8, bookmarks ? 2u : 0u);
            for (unsigned nb : {11u, 9u, 10u, 8u, 5u, 13u})
            {
                CheckRange(source, bytes, planes, nb * width, 1);
            } // for nb
            // For block nine the third jump overshoots and must seek back.
            CheckRange(source, bytes, planes, 9 * width, 6, 6, bookmarks ? 4u : 0u);
            // A FULL run crosses the lower bound. Its tails are permissible.
            CheckRange(source, bytes, planes, 17 * width, 0);
        } // for bookmarks
    } // for use_xor
    CheckGather<BVect>();
    CheckIdList<BVect>();
    std::cout << "Range prefix allocation checks OK" << std::endl;
}

} // namespace serialization_range_test

#endif
