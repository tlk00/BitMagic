#ifndef BM_SELECTIVE_SBLOCK_TESTS_H__
#define BM_SELECTIVE_SBLOCK_TESTS_H__

/** @file selective_sblock_tests.h
    @brief Shared stress and stress64 coverage of opcode 111
    (bm::set_sblock_bienc_selective), polarity costs and routing.
    The fixtures inspect the emitted stream independently of encoder counters.
*/
#include <cassert>
#include <algorithm>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include "bmserial.h"
#include "bmserial_profile.h"

namespace selective_sblock_test
{

/** Exercise every population, both polarities and all map encodings.
    Count occupied octets independently of the serializer's H64 primitive.
*/
inline
void CheckMaps()
{
    bm::sblock_polarity_map map, decoded;
    unsigned order[256];
    std::mt19937 rng(111);
    for (unsigned layout = 0; layout < 3; ++layout)
    {
        for (unsigned j = 0; j < 256; ++j)
        {
            order[j] = layout == 1 ? (j * 73) % 256 : j;
        } // for j
        if (layout == 2)
        {
            std::shuffle(order, order + 256, rng);
        }
        map.init();
        for (unsigned k = 0; k <= 256; ++k)
        {
            if (k)
            {
                map.set(order[k - 1]);
            }
            unsigned direct = 4;
            unsigned inverse = 4;
            for (unsigned j = 0; j < 256; j += 8)
            {
                unsigned bits = 0;
                for (unsigned i = 0; i < 8; ++i)
                {
                    bits += map.test(j + i);
                } // for i
                direct += bits != 0;
                inverse += bits != 8;
            } // for j
            const unsigned cost = std::min({k, 256 - k, 32u, direct, inverse});
            unsigned predicted = 0;
            const unsigned mode = map.descriptor(predicted);
            unsigned char data[40] = {};
            bm::encoder enc(data, sizeof(data));
            map.encode(enc);
            assert(map.count() == k && data[0] == mode);
            assert(predicted == 1 + cost && enc.size() == predicted);
            bm::decoder dec(data);
            decoded.decode(dec);
            assert(dec.size() == predicted);
            for (unsigned j = 0; j < 256; ++j)
            {
                assert(decoded.test(j) == map.test(j));
            } // for j
        } // for k
    } // for layout

    // Reserved bits, unsupported layouts, duplicates and unsorted indexes.
    const unsigned char invalid[][3] = {{64}, {34}, {160}, {2, 7, 7}, {2, 9, 1}};
    for (const auto& data : invalid)
    {
        bool rejected = false;
        try
        {
            bm::decoder dec(data);
            decoded.decode(dec);
        }
        catch (const std::logic_error&)
        {
            rejected = true;
        }
        assert(rejected);
    } // for data
}

/** Serialize @p source with the configured @p writer, retaining the BLOB in
    @p bytes. Verify the decoded vector, record extents and original popcounts.
    @param descriptor Expected descriptor in every selective record, or -1
    when no specific map layout is required.
    @return Profile reconstructed from the actual records.
*/
template<class BV>
bm::serialization_opcode_profile CheckBlob(const BV& source,
    bm::serializer<BV>& writer, typename bm::serializer<BV>::buffer& bytes,
    int descriptor = -1)
{
    writer.serialize(source, bytes);
    bm::serialization_opcode_collector<BV> collector;
    bm::serialization_opcode_profile profile;
    collector.set_collect_ids();
    collector.add_blob(bytes.data(), bytes.size(), profile,
        [descriptor](const unsigned char* record, size_t size)
        {
            if (*record == bm::set_sblock_bienc_selective && descriptor >= 0)
            {
                assert(size > 1 && record[1] == descriptor);
            }
        });
    assert(profile.reconciles() && profile.cardinalities_reconcile());
    assert(profile.ids == source.count());
    if (descriptor >= 0)
    {
        assert(profile.opcode[bm::set_sblock_bienc_selective].count);
    }
    BV restored;
    assert(bm::deserialize(restored, bytes.data()) == bytes.size());
    assert(restored == source);
    std::cout << "  L" << writer.get_compression_level() << " ids=" << profile.ids
              << " bytes=" << bytes.size() << " opcodes";
    for (unsigned op = 0; op < 256; ++op)
    {
        if (profile.opcode[op].count)
        {
            std::cout << ' ' << op << 'x' << profile.opcode[op].count;
        }
    } // for op
    std::cout << std::endl;
    return profile;
}

/** Construct one mixed-polarity group at @p base in @p source.
    @param dense Number of leading inverted blocks, or 128 for alternating blocks.
    @param exceptions Number of evenly spaced exceptions across the group.
    The default adds three exceptions in each block, including both endpoints
    of the block-index domain.
*/
template<class BV>
void Fill(BV& source, typename BV::size_type base, unsigned dense,
          unsigned exceptions = 768)
{
    for (unsigned j = 0; j < 256; ++j)
    {
        const bool inv = dense == 128 ? !(j & 1) : j < dense;
        const auto start = base + j * bm::gap_max_bits;
        if (inv)
        {
            const auto end = bm::min_value(typename BV::size_type(bm::id_max - 1),
                                           typename BV::size_type(start + bm::set_block_mask));
            source.set_range(start, end);
        }
        for (unsigned i = j; i < exceptions; i += 256)
        {
            source.set(start + 100 + (i / 256) * 5, !inv);
        } // for i
    } // for j
}

/** Check complete competing records, including the legacy global inverse.
    @param pedantic Also test the upper exception-count cutoff.
*/
template<class BV>
void CheckLayouts(bool pedantic)
{
    bm::serializer<BV> writer;
    typename bm::serializer<BV>::buffer bytes;
    writer.set_compression_level(8);
    const unsigned counts[] = {1, 8, 128, 248, 255, 256};
    const int modes[] = {1, 33, 32, 161, 129, -1};
    for (unsigned i = 0; i < 6; ++i)
    {
        BV source;
        Fill(source, 0, counts[i]);
        source.optimize();
        auto profile = CheckBlob(source, writer, bytes, modes[i]);
        const unsigned winner = counts[i] == 256 ? bm::set_sblock_bienc_large :
                                                   bm::set_sblock_bienc_selective;
        assert(profile.opcode[winner].count == 1);
        assert(profile.opcode[winner].ids == source.count());
        if (!i)
        {
            // The first map is a single byte index. Truncate inside that
            // map, then inside the final BIC word, before the END marker.
            for (size_t cut : {size_t(profile.header_bytes + 2), bytes.size() - 2})
            {
                std::istringstream stream(std::string(
                    reinterpret_cast<const char*>(bytes.data()), cut));
                bm::streams_decoder channel(stream);
                bm::streams_deserializer<BV> reader;
                BV restored;
                assert(!reader.deserialize(restored, channel));
            } // for cut
        }
        const size_t selected = bytes.size();
        writer.set_sblock_selective_options(false);
        auto baseline = CheckBlob(source, writer, bytes);
        assert(!baseline.opcode[bm::set_sblock_bienc_selective].count);
        assert(counts[i] == 256 ? selected == bytes.size() : selected < bytes.size());
        writer.set_compression_level(8);
    } // for i
    for (unsigned n : {0u, 1u, 2u, 65535u, 65536u, 196607u, 196608u})
    {
        if (!pedantic && n > 65536)
        {
            continue;
        }
        BV source;
        // A single stride across block boundaries keeps the corrected SB
        // list compact even when individual GAP records also compress well.
        Fill(source, 0, 128, 0);
        for (unsigned i = 0; i < n; ++i)
        {
            const unsigned id = i * 64 + 7;
            source.set(id, bool((id >> bm::set_block_shift) & 1));
        } // for i
        source.optimize();
        auto profile = CheckBlob(source, writer, bytes);
        assert(profile.opcode[bm::set_sblock_bienc_selective].count ==
               unsigned(n <= bm::sblock_large_format::maximum));
    } // for n

    // The original population can be below the old high-count threshold.
    // A single progression spans holes in a dense block and a positive list.
    BV mixed;
    mixed.set_range(0, bm::set_block_mask);
    for (unsigned i = 0; i < 712; ++i)
    {
        mixed.set(i * 128, i >= 512);
    } // for i
    assert(mixed.count() < bm::sblock_large_format::minimum);
    CheckBlob(mixed, writer, bytes, 1);

    // The legacy inverse tail cannot encode a single hole at offset zero.
    // Keep the legal, shorter ordinary run representation when it wins.
    BV dense;
    dense.set_range(1, bm::set_sub_total_bits - 1);
    CheckBlob(dense, writer, bytes);
    dense.set(1, false);
    CheckBlob(dense, writer, bytes);
}

/** Verify the density gate and the independent complete-record size check.
    Two plain blocks cost 16386 bytes including their two opcodes. The seeded
    inputs with 44085 and 44086 set bits produce adjacent padded opcode 68
    (bm::set_sblock_bienc_v3) sizes of 16385 and 16389 bytes before selection.
    @param pedantic Extend the level sweep to all low presets.
*/
template<class BV>
void CheckRouting(bool pedantic)
{
    constexpr size_t raw_bytes = 2 * (bm::set_block_alloc_size + 1);
    constexpr unsigned below_raw = 44085;
    constexpr unsigned above_raw = below_raw + 1;
    bm::serializer<BV> writer;
    typename bm::serializer<BV>::buffer bytes;
    BV source;
    std::mt19937 rng(111);
    unsigned count = 0;
    for (unsigned n : {12288u, 12289u, below_raw, above_raw,
                       52428u, 52429u, 57344u, 63488u})
    {
        while (count < n)
        {
            const unsigned id = rng() & 131071u;
            count += !source.test(id);
            source.set(id);
        } // while count
        for (unsigned level = pedantic ? 0 : 5; level <= 10; ++level)
        {
            if (n < 52428 && level > 7)
            {
                continue;
            }
            writer.set_compression_level(level);
            // L5 normally stops at 48 * 256 set bits. Test that boundary
            // first, then admit the same two size trials as on L6 and L7.
            if (level == 5 && (n == below_raw || n == above_raw))
            {
                writer.set_sparse_cutoff(bm::sparse_max_l6);
            }
            const auto p = CheckBlob(source, writer, bytes);
            const bool sparse = level >= 5 && n <= below_raw &&
                                !(level == 5 && n == 12289);
            const auto& bic = p.opcode[bm::set_sblock_bienc_v3];
            assert(bic.count == unsigned(sparse));
            const auto* stats = writer.get_compression_stat();
            assert(stats[bm::set_sblock_bienc_v3] == bic.count);
            assert(bool(bytes.data()[0] & bm::BM_HM_SPARSE) == sparse);
            assert(!p.opcode[bm::set_sblock_bienc_selective].count);
            if (sparse && n == below_raw)
            {
                assert(bic.bytes == raw_bytes - 1);
            }
            if (n >= above_raw && level >= 5)
            {
                assert(bytes.size() <= p.header_bytes + raw_bytes + 1);
                if (n == above_raw)
                {
                    // Rollback must reproduce the ordinary stream exactly.
                    typename bm::serializer<BV>::buffer ordinary;
                    writer.set_sparse_cutoff(0);
                    writer.serialize(source, ordinary);
                    assert(bytes.size() == ordinary.size());
                    assert(std::equal(bytes.data(), bytes.data() + bytes.size(),
                                      ordinary.data()));
                }
                else
                {
                    assert(p.opcode[bm::set_block_bit].count +
                           p.opcode[bm::set_block_arithmetic].count == 2);
                }
            }
        } // for level
    } // for n

    // A constant stride compresses well on both sides of 40%. Only the early
    // density gate can reject this profitable record at the higher count.
    BV regular;
    for (unsigned i = 0; i < 52427; ++i)
    {
        regular.set(2 * i);
    } // for i
    for (unsigned n : {52428u, 52429u})
    {
        regular.set(2 * (n - 1));
        for (unsigned level : {5u, 6u, 7u, 8u})
        {
            writer.set_compression_level(level);
            if (level == 5)
            {
                writer.set_sparse_cutoff(bm::sparse_max_l6);
            }
            const auto p = CheckBlob(regular, writer, bytes);
            const bool sparse = n == 52428 || level == 8;
            assert(p.opcode[bm::set_sblock_bienc_v3].count == unsigned(sparse));
            assert(bool(bytes.data()[0] & bm::BM_HM_SPARSE) == sparse);
        } // for level
    } // for n
}

/** Verify levels, OR merges, bounded stream decoding, indexed gather and
    partial ranges in a sequence of selective and ordinary groups.
*/
template<class BV>
void CheckAccess()
{
    using size_type = typename BV::size_type;
    constexpr size_type span = bm::set_sub_total_bits;
    const size_type last_group = sizeof(size_type) == 4 ?
        size_type(bm::id_max / span) : size_type(65537);
    const size_type last = last_group * span;
    BV source;
    Fill(source, 0, 1);
    Fill(source, 2 * span, 8);
    source.set(span + 25);
    source.optimize();

    bm::serializer<BV> writer;
    typename bm::serializer<BV>::buffer bytes;
    writer.set_compression_level(8);
    writer.set_bookmarks(true, 4);
    auto marked = CheckBlob(source, writer, bytes);
    assert(!marked.opcode[bm::set_sblock_bienc_selective].count);
    writer.set_bookmarks(false);
    // A clipped last block on 32-bit builds and a wide group index on 64-bit builds.
    Fill(source, last, 255);
    source.set_range(last + 255 * bm::gap_max_bits, last + span - 2);
    source.set(last + span - 21, false);
    source.set_range(last + 11 * bm::gap_max_bits, last + 12 * bm::gap_max_bits - 1, false);
    source.optimize();
    auto profile = CheckBlob(source, writer, bytes);
    assert(profile.opcode[bm::set_sblock_bienc_selective].count == 3);
    BV merged;
    merged.set(100);
    merged.set_range(2 * span, 2 * span + bm::set_block_mask);
    merged.set(last + span - 21);
    merged.set(last + 11 * bm::gap_max_bits + 7);
    merged.optimize();
    BV expected(merged);
    expected |= source;
    assert(bm::deserialize(merged, bytes.data()) == bytes.size());
    assert(merged == expected);

    bm::deserialization_index<BV> index, stream_index;
    bm::deserializer<BV, bm::decoder> reader;
    reader.set_deserialization_index_construct(&index);
    BV dry;
    assert(reader.deserialize(dry, bytes.data()) == bytes.size());
    assert(dry.none());
    reader.unset_deserialization_index();
    reader.set_deserialization_index_use(&index);
    BV mask, digest, actual;
    for (size_type id : {size_type(100), size_type(65536 + 105),
                         size_type(2 * span + 4 * 65536 + 102), size_type(last + span - 2)})
    {
        mask.set(id);
    } // for id
    mask.build_block_digest(digest);
    reader.set_block_digest_vector_use(&digest);
    assert(reader.deserialize(actual, bytes.data()) == bytes.size());
    expected = source;
    expected &= mask;
    actual &= mask;
    assert(actual == expected);
    for (size_type id : {size_type(100), size_type(2 * span + 65536), size_type(last + span - 21)})
    {
        BV ranged, wanted;
        wanted.copy_range(source, id - 4, id + 4);
        bm::operation_deserializer<BV> op;
        op.deserialize_range(ranged, bytes.data(), id - 4, id + 4);
        assert(ranged == wanted);
    } // for id

    std::ostringstream output;
    bm::streams_encoder sink(output);
    assert(writer.serialize(source, sink));
    const std::string blob(reinterpret_cast<const char*>(bytes.data()), bytes.size());
    assert(output.str() == blob);
    std::istringstream stream(blob + "T");
    bm::streams_decoder input(stream);
    bm::streams_deserializer<BV> streaming;
    streaming.set_deserialization_index_construct(&stream_index);
    assert(streaming.deserialize(dry, input) && dry.none());
    assert(index.equal(stream_index) && stream.get() == 'T');
    std::istringstream gathered_input(blob + "T");
    bm::streams_decoder channel(gathered_input);
    bm::streams_deserializer<BV> gather;
    gather.set_deserialization_index_use(&index);
    gather.set_block_digest_vector_use(&digest);
    BV gathered;
    assert(gather.deserialize(gathered, channel));
    gathered &= mask;
    assert(gathered == expected && gathered_input.get() == 'T');
}

/** Exercise the tie at half a block, physical BIT and GAP representations,
    and a selective winner across all enabled presets.
*/
template<class BV>
void CheckDensity()
{
    bm::serializer<BV> writer;
    typename bm::serializer<BV>::buffer bytes;
    bm::large_sblock_workspace<BV> scratch;
    for (unsigned bc : {0u, 1u, 655u, 3277u, 6554u, 16384u, 26214u, 29491u,
                        32767u, 32768u, 32769u, 39322u, 49152u, 58982u,
                        62259u, 64881u, 65535u, 65536u})
    {
        BV source;
        Fill(source, 0, 128, 0);
        source.set_range(0, bm::set_block_mask, false);
        for (unsigned i = 0; i < bc; ++i)
        {
            source.set((i * 40503u) & bm::set_block_mask);
        } // for i
        source.optimize();
        const auto size = scratch.encode_selective(source, 0);
        assert(size && scratch.values.size() == std::min(bc, bm::gap_max_bits - bc));
        bm::decoder dec(scratch.selective_trial.data() + 1);
        bm::sblock_polarity_map map;
        map.decode(dec);
        assert(map.test(0) == (bc > 32768));
        writer.set_compression_level(8);
        CheckBlob(source, writer, bytes);
    } // for bc

    BV source;
    source.set_range(0, bm::set_block_mask);
    for (unsigned i = 0; i < 70000; ++i)
    {
        source.set(2 * bm::gap_max_bits + 2 * i);
    } // for i
    source.optimize();
    for (unsigned level : {5u, 6u, 7u, 8u, 9u, 10u})
    {
        writer.set_compression_level(level);
        auto p = CheckBlob(source, writer, bytes);
        assert(p.opcode[bm::set_sblock_bienc_selective].count == unsigned(level >= 8));
        if (level >= 8)
        {
            const size_t selected = bytes.size();
            writer.set_sblock_selective_options(false);
            auto legacy = CheckBlob(source, writer, bytes);
            assert(legacy.opcode[bm::set_sblock_bienc_wave_hierarchical].count == 1);
            assert(selected < bytes.size());
        }
    } // for level
}

/** Run the focused selective superblock regressions.
    @param pedantic Include the complete preset sweep and large-list boundaries.
*/
template<class BV>
void Run(bool pedantic)
{
    std::cout << "Selective superblock tests" << std::endl;
    CheckMaps();
    CheckRouting<BV>(pedantic);
    CheckLayouts<BV>(pedantic);
    CheckAccess<BV>();
    CheckDensity<BV>();
    std::cout << "Selective superblock tests OK" << std::endl;
}

} // namespace selective_sblock_test
#endif
