#ifndef BM_SERIALIZATION_CHUNK_TESTS_H__
#define BM_SERIALIZATION_CHUNK_TESTS_H__

/** @file serialization_chunk_tests.h
    @brief Sequential chunk planning, serialization and concatenation checks
    shared by the two stress drivers. No worker threads are used.
*/
#include <array>
#include <cassert>
#include <cstring>
#include <iostream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <vector>
#include "bmfio.h"
#include "bmserial.h"
#include "bmserial_profile.h"
#include "selective_sblock_tests.h"

namespace serialization_chunk_test
{

/** Serialize @p source with the existing settings of @p writer.
    Return the concatenated fragments and restore whole-vector mode.
    A fixed-size batch exercises resumption without retaining the plan.
*/
template<class BV>
std::vector<unsigned char> Concatenate(const BV& source, bm::serializer<BV>& writer)
{
    bm::bv_serialization_planner<BV> planner(source);
    std::array<bm::bv_serialization_chunk, 8> chunks;
    typename bm::serializer<BV>::buffer buffer;
    std::vector<unsigned char> blob;
    bool last = false;
    unsigned next = 0;
    while (size_t count = planner.build_plan(chunks.begin(), chunks.size()))
    {
        for (size_t i = 0; i < count; ++i)
        {
            const auto& chunk = chunks[i];
            assert(!last && next == chunk.sb_from && chunk.sb_count);
            assert(chunk.is_first() == blob.empty());
            next += chunk.sb_count;
            last = chunk.last;
            writer.set_chunk(chunk);
            writer.serialize(source, buffer);
            assert(buffer.size() && buffer.size() <= chunk.max_serialize_mem);
            blob.insert(blob.end(), buffer.data(), buffer.data() + buffer.size());
        } // for i
    } // while count
    writer.unset_chunk();
    assert(last && (blob.front() & bm::BM_HM_SPARSE));
    return blob;
}

/** Check the generated @p source before optimization and after logical
    operations, using @p writer at the level selected by the stress driver.
*/
template<class BV>
void CheckGenerated(const BV& source, bm::serializer<BV>& writer)
{
    auto blob = Concatenate(source, writer);
    BV restored;
    bm::deserialize(restored, blob.data());
    assert(restored == source);
    BV merged { 3, 65537 };
    restored |= merged;
    bm::operation_deserializer<BV> reader;
    reader.deserialize(merged, blob.data(), bm::set_OR);
    assert(merged == restored);
}

/** Repeat @p op on @p lhs using a chunked @p rhs from @p writer.
    Compare with @p expected and @p count from the continuous stream.
*/
template<class BV>
void CheckOperation(const BV& lhs, const BV& rhs, bm::serializer<BV>& writer,
                    bm::set_operation op, const BV& expected, typename BV::size_type count)
{
    auto blob = Concatenate(rhs, writer);
    BV actual(lhs, bm::finalization::READWRITE);
    bm::operation_deserializer<BV> reader;
    auto result = reader.deserialize(actual, blob.data(), op);
    if (bm::is_const_set_operation(op))
    {
        assert(result == count && actual == lhs);
    }
    else
    {
        assert(actual == expected);
    }
}

/** Compare managed, guarded caller storage and streamed fragments of @p source
    with @p writer. Check RAM/stream indexing and a gather across the boundaries.
    Return the concatenation for independent opcode checks.
*/
template<class BV>
std::vector<unsigned char> CheckAccess(const BV& source, bm::serializer<BV>& writer)
{
    using chunk = bm::bv_serialization_chunk;
    bm::bv_serialization_planner<BV> planner(source);
    std::vector<chunk> plan;
    const size_t planned = planner.build_plan(std::back_inserter(plan));
    assert(planned == plan.size());
    assert(!plan.empty());
    auto blob = Concatenate(source, writer);
    size_t pos = 0;
    std::ostringstream stream;
    bm::streams_encoder sink(stream);
    planner.reset();
    chunk current;
    assert(!planner.build_plan(&current, 0));
    for (const auto& entry : plan)
    {
        assert(planner.next(current));
        assert(current.sb_from == entry.sb_from && current.sb_count == entry.sb_count);
        assert(current.last == entry.last && current.type == entry.type);
        writer.set_chunk(current);
        current = {}; // selected by value
        std::vector<unsigned char> raw(entry.max_serialize_mem + 1, 0xA5);
        const size_t n = writer.serialize(source, raw.data(), raw.size() - 1);
        assert(n && n <= entry.max_serialize_mem && raw.back() == 0xA5);
        assert(pos + n <= blob.size() && !std::memcmp(raw.data(), blob.data() + pos, n));
        assert(writer.serialize(source, sink));
        pos += n;
    } // for entry
    assert(!planner.next(current) && pos == blob.size());
    writer.unset_chunk();
    assert(sink.finish());
    const auto text = stream.str();
    assert(text.size() == pos && !std::memcmp(text.data(), blob.data(), pos));

    BV restored;
    if (source.size() != bm::id_max)
    {
        restored.resize(0);
    }
    assert(bm::deserialize(restored, blob.data()) == blob.size());
    assert(restored == source && restored.size() == source.size());
    bm::deserializer<BV, bm::decoder> reader;
    bm::deserialization_index<BV> index, stream_index;
    reader.set_deserialization_index_construct(&index);
    BV dry;
    assert(reader.deserialize(dry, blob.data()) == pos && dry.none());
    reader.unset_deserialization_index();
    std::istringstream input(text + "!");
    bm::streams_decoder channel(input);
    bm::streams_deserializer<BV> streaming;
    streaming.set_deserialization_index_construct(&stream_index);
    assert(streaming.deserialize(dry, channel) && dry.none());
    assert(index.equal(stream_index) && input.get() == '!');

    BV mask, digest, gathered;
    for (const auto& entry : plan)
    {
        const auto base = typename BV::size_type(entry.sb_from) * bm::set_sub_total_bits;
        if (base)
        {
            mask.set(base - 1);
        }
        mask.set(base);
        mask.set(base + 9 * bm::gap_max_bits + 10);
        mask.set(base + bm::set_sub_total_bits - 2);
    } // for entry
    mask.build_block_digest(digest);
    reader.set_deserialization_index_use(&index);
    reader.set_block_digest_vector_use(&digest);
    assert(reader.deserialize(gathered, blob.data()) == pos);
    gathered &= mask;
    mask &= source;
    assert(gathered == mask);
    return blob;
}

/** Force three consecutive ZERO or FULL runs of lengths 6, 768 and 9.
    @param ones Select FULL runs when true.
    @param pedantic Sweep all compression levels when true.
*/
template<class BV>
void CheckRuns(bool ones, bool pedantic)
{
    using chunk = bm::bv_serialization_chunk;
    using kind = chunk::chunk_type;
    constexpr unsigned span = bm::set_sub_total_bits;
    constexpr unsigned block = bm::gap_max_bits;
    BV source;
    source.set(250 * block - 1);
    source.set(4 * span + 9 * block + 10);
    if (ones)
    {
        source.set_range(250 * block, 4 * span + 9 * block - 1);
    }
    source.optimize();
    bm::bv_serialization_planner<BV> planner(source);
    std::array<chunk, 3> plan;
    assert(planner.build_plan(plan.begin(), 2) == 2);
    assert(planner.build_plan(plan.begin() + 2, 1) == 1);
    assert(plan[0].is_first() && !plan[0].last && plan[0].type == kind::superblock);
    assert(plan[1].type == (ones ? kind::full_run : kind::zero_run));
    assert(plan[1].sb_from == 1 && plan[1].sb_count == 3 && !plan[1].last);
    assert(plan[2].sb_from == 4 && plan[2].last && plan[2].type == kind::superblock);
    bm::serializer<BV> writer;
    typename bm::serializer<BV>::buffer bytes;
    writer.set_compression_level(0);
    // Execute in reverse order with one serializer and inspect each fragment.
    writer.set_chunk(plan[2]);
    writer.serialize(source, bytes);
    assert(bytes.data()[0] == (ones ? bm::set_block_8one : (128 | 9)));
    assert(!ones || bytes.data()[1] == 9);
    writer.set_chunk(plan[1]);
    writer.serialize(source, bytes);
    bm::decoder dec(bytes.data());
    assert(bytes.size() == 3 && dec.get_8() == (ones ? bm::set_block_16one : bm::set_block_16zero));
    assert(dec.get_16() == 768);
    writer.set_chunk(plan[0]);
    writer.serialize(source, bytes);
    assert(bytes.data()[bytes.size() - 1] == (ones ? 6 : (128 | 6)));
    assert(!ones || bytes.data()[bytes.size() - 2] == bm::set_block_8one);
    bool rejected = false;
    try
    {
        writer.optimize_serialize_destroy(source, bytes);
    }
    catch (const std::logic_error&)
    {
        rejected = true;
    }
    assert(rejected);
    writer.unset_chunk();
    for (unsigned level = 0; level <= bm::set_compression_max; ++level)
    {
        if (!pedantic && level != 0 && level != 6 && level != 8 && level != 10)
        {
            continue;
        }
        writer.set_compression_level(level);
        writer.set_bookmarks(level == 6, 4);
        auto blob = CheckAccess(source, writer);
        bm::operation_deserializer<BV> reader;
        for (unsigned at : {span, 2 * span, 4 * span, 4 * span + 9 * block})
        {
            BV actual, expected;
            reader.deserialize_range(actual, blob.data(), at - 16, at + 16);
            expected.copy_range(source, at - 16, at + 16);
            assert(actual == expected);
        } // for at
        writer.serialize(source, bytes);
        BV restored;
        bm::deserialize(restored, bytes.data());
        assert(restored == source);
    } // for level
}

/** Verify independent decisions across empty groups, large positive and
    inverse BIC, and selective polarity. @p writer is reused for all levels.
*/
template<class BV>
void CheckGroups(bm::serializer<BV>& writer)
{
    using size_type = typename BV::size_type;
    constexpr size_type span = bm::set_sub_total_bits;
    BV source;
    for (unsigned i = 0; i < 70000; ++i)
    {
        source.set(span + 1 + i * 3);
    } // for i
    selective_sblock_test::Fill(source, 3 * span, 256);
    selective_sblock_test::Fill(source, 4 * span, 128);
    source.optimize();
    for (unsigned level : {8u, 9u, 10u})
    {
        writer.set_compression_level(level);
        const auto blob = CheckAccess(source, writer);
        bm::serialization_opcode_collector<BV> collector;
        bm::serialization_opcode_profile profile;
        collector.add_blob(blob.data(), blob.size(), profile);
        assert(profile.opcode[bm::set_sblock_bienc_large].count == 2);
        assert(profile.opcode[bm::set_sblock_bienc_selective].count == 1);
    } // for level

    // A preceding FULL group must leave the leading FULL block of the next
    // group available for opcode 109 (bm::set_sblock_bienc_wave_hierarchical).
    source.clear(true);
    source.set_range(0, span + bm::gap_max_bits - 1);
    for (unsigned i = 0; i < 70000; ++i)
    {
        source.set(span + 2 * bm::gap_max_bits + 2 * i);
    } // for i
    source.optimize();
    writer.set_sblock_selective_options(false);
    const auto blob = CheckAccess(source, writer);
    bm::serialization_opcode_collector<BV> collector;
    bm::serialization_opcode_profile profile;
    collector.add_blob(blob.data(), blob.size(), profile,
        [](const unsigned char* record, size_t)
        {
            if (*record == bm::set_sblock_bienc_wave_hierarchical)
            {
                bm::decoder decoder(record + 1);
                bm::bit_in<bm::decoder> prefix(decoder);
                prefix.get_bits(8);
                assert(prefix.get_bit());
            }
        });
    assert(profile.opcode[bm::set_sblock_bienc_wave_hierarchical].count == 1);
}

/** Exercise a maximal plain BIT payload and actual intra-chunk bookmark
    patches in a noninitial fragment. @p writer is restored to unmarked output.
*/
template<class BV>
void CheckCapacity(bm::serializer<BV>& writer)
{
    constexpr unsigned span = bm::set_sub_total_bits;
    BV source;
    for (unsigned i = span; i < 2 * span; i += 2)
    {
        source.set(i);
    } // for i
    bm::bv_serialization_planner<BV> planner(source);
    bm::bv_serialization_chunk chunk;
    assert(planner.next(chunk) && planner.next(chunk) && chunk.last);
    assert(chunk.max_serialize_mem == (bm::set_sub_array_size + 1) * bm::set_block_alloc_size);
    writer.set_compression_level(0);
    writer.set_bookmarks(true, 4);
    auto blob = CheckAccess(source, writer);
    assert(blob.size() > size_t(bm::set_sub_array_size) * bm::set_block_alloc_size);
    assert(blob.size() < chunk.max_serialize_mem);
    writer.set_bookmarks(false);
}

/** Check a very long initial run followed by the final physical block.
    @p writer must account for the terminator in both RAM and stream indexes.
*/
template<class BV>
void CheckLastBlock(bm::serializer<BV>& writer)
{
    BV source;
    source.set(bm::id_max - 1);
    bm::bv_serialization_planner<BV> planner(source);
    bm::bv_serialization_chunk chunk;
    assert(planner.next(chunk) && chunk.sb_count == bm::set_top_array_size - 1);
    assert(chunk.is_first() && !chunk.last);
    writer.set_compression_level(6);
    writer.set_chunk(chunk);
    typename bm::serializer<BV>::buffer buffer;
    writer.serialize(source, buffer);
    const unsigned header = 2 + 2 * bm::gap_levels;
    bm::decoder dec(buffer.data() + header);
    const auto length = (bm::set_top_array_size - 1) * bm::set_sub_array_size;
    if (length < 65536)
    {
        assert(dec.get_8() == bm::set_block_16zero && dec.get_16() == length);
    }
    else
    {
        assert(dec.get_8() == bm::set_block_32zero && dec.get_32() == length);
    }
    assert(planner.next(chunk) && chunk.last && chunk.sb_count == 1);
    assert(!planner.next(chunk));
    auto blob = CheckAccess(source, writer);
    assert(blob.back() == bm::set_block_end);
}

/** Check absolute XOR coordinates and copy settings into an independent worker.
    @tparam BV Stress driver bitmap type with its application allocator.
*/
template<class BV>
void CheckXor()
{
    using Writer = bm::serializer<BV>;
    BV source;
    for (unsigned i = 0; i < 1000; ++i)
    {
        source.set(i * 37);
        source.set(3 * bm::set_sub_total_bits + i * 37);
    } // for i
    BV reference(source);
    bm::bv_ref_vector<BV> refs;
    refs.add(&source, 0);
    refs.add(&reference, 1);
    bm::xor_sim_model<BV> model;
    Writer writer;
    writer.set_compression_level(8);
    writer.set_xor_candidate_trials(false);
    writer.set_xor_gather_runner_up(true);
    writer.set_arithmetic_coding(false);
    writer.set_arithmetic_coding_mode(bm::arithmetic_coding_mode::byte);
    writer.gap_length_serialization(true);
    writer.byte_order_serialization(false);
    writer.set_bookmarks(true, 4);
    writer.allow_stat_reset(false);
    writer.set_ref_vectors(&refs);
    assert(writer.compute_sim_model(model, refs, bm::xor_sim_params()));
    assert(!model.four_candidates);
    writer.set_sim_model(&model);
    writer.set_curr_ref_idx(0);
    unsigned main_trials = 0, local_trials = 0;
    auto observe = [](void* context, const typename Writer::xor_trial_observation&)
    {
        ++*static_cast<unsigned*>(context);
    };
    writer.set_xor_trial_observer(observe, &main_trials);
    const auto blob = Concatenate(source, writer);
    assert(blob[0] & bm::BM_HM_HXOR);
    assert(model.matr.get(0, 1).match == bm::e_xor_match_EQ);
    assert(main_trials && writer.get_compression_stat()[bm::set_block_ref_eq] == 2);
    const unsigned before = main_trials;

    // Neither writer's previous task should select the worker's next chunk.
    bm::bv_serialization_planner<BV> planner(source);
    bm::bv_serialization_chunk chunk;
    assert(planner.next(chunk) && !chunk.last);
    writer.set_chunk(chunk);
    writer.set_curr_ref_idx(1);
    Writer worker;
    worker.set_chunk(chunk);
    worker.set_curr_ref_idx(1);
    worker.set_xor_trial_observer(observe, &local_trials);
    worker.copy_settings_from(writer);
    assert(worker.get_compression_level() == 8);
    assert(worker.gather_enabled() && worker.gather_runner_enabled());
    assert(!worker.get_arithmetic_coding());
    assert(worker.get_arithmetic_coding_mode() == bm::arithmetic_coding_mode::byte);
    bm::xor_sim_params params;
    bm::xor_sim_model<BV> policy;
    worker.configure_xor_search(policy, params);
    assert(!policy.four_candidates);
    assert(worker.get_compression_stat() != writer.get_compression_stat());
    assert(!worker.get_compression_stat()[bm::set_block_ref_eq]);
    typename Writer::buffer whole;
    worker.serialize(source, whole);
    assert(!(whole.data()[0] & bm::BM_HM_SPARSE));
    assert(worker.get_compression_stat()[bm::set_block_ref_eq] == 2);
    const auto local_blob = Concatenate(source, worker);
    assert(local_blob == blob);
    assert(worker.get_compression_stat()[bm::set_block_ref_eq] == 4);
    assert(local_trials && main_trials == before);
    assert(writer.get_compression_stat()[bm::set_block_ref_eq] == 2);
    bm::deserializer<BV, bm::decoder> reader;
    reader.set_ref_vectors(&refs);
    BV restored;
    reader.deserialize(restored, whole.data());
    assert(restored == source && source == reference);
    restored.clear();
    reader.deserialize(restored, local_blob.data());
    assert(restored == source);

    // Reuse the worker after detaching all references and changing presets.
    Writer plain;
    plain.set_compression_level(9);
    plain.set_block_selection_bwt_min_gain(27);
    worker.copy_settings_from(plain);
    worker.copy_settings_from(worker);
    assert(worker.get_block_selection_statistics().bwt_min_gain == 27);
    assert(!worker.gather_runner_enabled());
    worker.serialize(source, whole);
    assert(!(whole.data()[0] & bm::BM_HM_HXOR));
    typename Writer::buffer expected;
    plain.serialize(source, expected);
    assert(whole.size() == expected.size());
    assert(!std::memcmp(whole.data(), expected.data(), expected.size()));
}

/** Verify that merging separate profiles into @p merged gives the same
    counters as direct collection into @p direct, including original IDs.
*/
inline
void CheckProfileTotals(const bm::serialization_opcode_profile& direct,
                        const bm::serialization_opcode_profile& merged)
{
    assert(direct.reconciles() && merged.reconciles());
    assert(direct.blobs == merged.blobs && direct.bytes == merged.bytes);
    assert(direct.container_bytes == merged.container_bytes);
    assert(direct.header_bytes == merged.header_bytes && direct.records == merged.records);
    assert(direct.id_list_bytes == merged.id_list_bytes && direct.ids == merged.ids);
    assert(direct.id_list_ids == merged.id_list_ids);
    assert(direct.cardinality_blobs == merged.cardinality_blobs);
    for (unsigned op = 0; op < 256; ++op)
    {
        const auto& a = direct.opcode[op];
        const auto& b = merged.opcode[op];
        assert(a.count == b.count && a.bytes == b.bytes && a.ids == b.ids);
    } // for op
    for (unsigned context = 0; context < 4; ++context)
    {
        for (unsigned mode = 0; mode < 2; ++mode)
        {
            assert(direct.arithmetic_modes[context][mode] ==
                   merged.arithmetic_modes[context][mode]);
            assert(direct.arithmetic_0runs_modes[context][mode] ==
                   merged.arithmetic_0runs_modes[context][mode]);
        } // for mode
    } // for context
}

/** Profile complete concatenated bvectors independently, then merge by addition.
    Only complete BLOBs can be passed to the opcode collector.
*/
template<class BV>
void CheckProfileMerge()
{
    bm::serialization_opcode_collector<BV> collector;
    collector.set_collect_ids();
    bm::serialization_opcode_profile direct, merged;
    bm::serializer<BV> writer;
    writer.set_compression_level(8);
    bm::id64_t ids = 0;
    for (unsigned n = 1; n <= 3; ++n)
    {
        BV source;
        source.set_range(65531, 3 * 65536 + n);
        source.set(n * bm::set_sub_total_bits + 7);
        auto blob = Concatenate(source, writer);
        collector.add_blob(blob.data(), blob.size(), direct);
        bm::serialization_opcode_profile part;
        collector.add_blob(blob.data(), blob.size(), part);
        merged.add(part);
        assert(part.blobs == 1 && part.ids == source.count());
        ids += source.count();
    } // for n
    assert(merged.blobs == 3 && merged.ids == ids && merged.cardinalities_reconcile());
    CheckProfileTotals(direct, merged);
}

/** Run boundary and reuse checks. @p pedantic enables the full level sweep. */
template<class BV>
void Run(bool pedantic)
{
    std::cout << "Sequential chunk serialization" << std::endl;
    CheckRuns<BV>(false, pedantic);
    CheckRuns<BV>(true, pedantic);
    bm::serializer<BV> writer;
    writer.gap_length_serialization(true);
    BV source;
    CheckAccess(source, writer);
    source.resize(12345);
    CheckAccess(source, writer);
    source.clear(true);
    source.set_range(0, 3 * bm::set_sub_total_bits - 1);
    source.optimize();
    CheckAccess(source, writer);
    source.clear(true);
    for (unsigned i = 0; i < 18; ++i)
    {
        source.set(i * bm::set_sub_total_bits + 10);
    } // for i
    BV frozen(source, bm::finalization::READONLY);
    CheckAccess(frozen, writer);
    CheckCapacity(writer);
    CheckLastBlock(writer);
    CheckGroups(writer);
    CheckXor<BV>();
    CheckProfileMerge<BV>();
    std::cout << "Sequential chunk serialization OK" << std::endl;
}

} // namespace serialization_chunk_test
#endif
