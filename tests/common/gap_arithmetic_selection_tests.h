#ifndef BM_GAP_ARITHMETIC_SELECTION_TESTS_H__
#define BM_GAP_ARITHMETIC_SELECTION_TESTS_H__

/** @file gap_arithmetic_selection_tests.h
    Shared BM32/BM64 stress fixtures for GAP arithmetic before binary BWT.
    Single-block records use the default header and no reference metadata.
*/
#include <algorithm>
#include <cassert>
#include <iostream>
#include <random>
#include "bm.h"
#include "bmserial.h"

namespace gap_arithmetic_test
{

/** Check L10 selection on deterministic alternating runs. The smaller
    ordinary candidate must reach the BWT search, including on ties.
    Reuse the writer across changes of preset, winner and exception layout.
*/
inline
void TestGapBeforeBWT()
{
    using BV = bm::bvector<>;
    using Writer = bm::serializer<BV>;
    Writer writer;
    Writer::buffer bytes;
    for (unsigned seed : {1u, 10u, 8u, 6u})
    {
        // The wider zero runs favor retaining the cleanup exceptions.
        const bool cleaned = seed == 10;
        std::mt19937 gen(seed);
        BV source;
        unsigned pos = 0;
        while (pos < bm::gap_max_bits)
        {
            const unsigned ones = 1 + gen() % (cleaned ? 80u : 100u);
            const unsigned zeros = 1 + gen() % (cleaned ? 32u : 13u);
            source.set_range(pos, (std::min)(65535u, pos + ones - 1));
            pos += ones + zeros;
        } // while pos
        source.optimize();
        assert(!BM_IS_GAP(source.get_blocks_manager().get_block(0u, 0u)));

        // With arithmetic disabled the BWT winner gives an independent
        // comparison size. L9 must continue to use the old trial order.
        auto encode = [&](unsigned level, bool arithmetic)
        {
            writer.set_compression_level(level);
            writer.set_sblock_large_options(false);
            writer.set_arithmetic_coding(arithmetic);
            writer.serialize(source, bytes);
            BV restored;
            bm::deserialize(restored, bytes.data());
            assert(restored == source);
            assert(bytes.size() > 3 && bytes.data()[bytes.size() - 1] == bm::set_block_azero);
            assert(writer.get_compression_stat()[bytes.data()[2]] == 1);
            return bytes.size() - 3; // exclude two header bytes and end marker
        };
        const auto bwt_size = encode(10, false);
        assert(bytes.data()[2] == bm::set_block_bwt_unpacked);
        const auto level9_size = encode(9, true);
        assert(bytes.data()[2] == bm::set_block_bwt_unpacked && level9_size == bwt_size);
        const auto level8_size = encode(8, true);
        assert(bytes.data()[2] == bm::set_block_gap_arithmetic);
        const auto selected = encode(10, true);
        const auto& stats = writer.get_block_selection_statistics();
        assert(stats.selected_bytes == selected);
        assert(stats.baseline_bytes <= level8_size);
        if (seed == 8)
        {
            assert(bytes.data()[2] == bm::set_block_bwt_unpacked);
            assert(selected == bwt_size && selected < stats.baseline_bytes);
            assert(!writer.get_compression_stat()[bm::set_block_gap_arithmetic]);
            continue;
        }
        assert(bytes.data()[2] == bm::set_block_gap_arithmetic);
        assert(!writer.get_compression_stat()[bm::set_block_bwt_unpacked]);
        assert(selected == stats.baseline_bytes);
        assert(seed == 6 ? selected == bwt_size : selected < bwt_size);
        assert(cleaned ? selected == level8_size : selected < level8_size);
        bm::decoder dec(bytes.data() + 3);
        bm::bit_in<bm::decoder> bits(dec);
        bits.get_bits(18);
        const unsigned control = bits.get_bits(8);
        assert(bool(control & 32u) == cleaned);
        assert(!(control & 64u));
    } // for seed
    std::cout << "TestGapBeforeBWT OK" << std::endl;
}

} // namespace gap_arithmetic_test
#endif
