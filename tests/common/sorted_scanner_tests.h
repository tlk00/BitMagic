#ifndef BM_TEST_SORTED_SCANNER_H
#define BM_TEST_SORTED_SCANNER_H

/// @file sorted_scanner_tests.h Bound integer equality tests for both stress runners.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
#include <bmsparsevec_algo.h>

namespace sorted_scanner_test
{
/// Compare scanner's first hit for key with the sorted reference data.
/// A miss must preserve the caller's position.
template<class Scanner, class T>
void Check(const Scanner& scanner, const std::vector<T>& data, T key)
{
    const auto it = std::lower_bound(data.begin(), data.end(), key);
    const bool expected = it != data.end() && *it == key;
    typename Scanner::size_type pos = bm::id_max;
    const bool found = scanner.bfind_eq(key, pos);
    BM_ASSERT(found == expected);
    BM_ASSERT(pos == (expected ? typename Scanner::size_type(it - data.begin()) : bm::id_max));
}

/// Check sorted sv against data at sampled maxima, adjacent rows and misses.
/// Rebind after a reset and ensure an unsorted binding cannot use stale samples.
template<unsigned Factor, class SVect>
void CheckBinding(const SVect& sv, const std::vector<typename SVect::value_type>& data)
{
    using T = typename SVect::value_type;
    constexpr unsigned step = bm::gap_max_bits / Factor;
    constexpr T min_val = (std::numeric_limits<T>::min)();
    constexpr T max_val = (std::numeric_limits<T>::max)();
    bm::sparse_vector_scanner<SVect, Factor> scanner;
    typename SVect::size_type pos = bm::id_max;
    BM_ASSERT(!scanner.bfind_eq(0, pos));
    scanner.bind(sv, true);
    Check(scanner, data, min_val);
    Check(scanner, data, max_val);
    Check(scanner, data, T(0));
    Check(scanner, data, T(1));
    Check(scanner, data, T(-1));
    if (!data.empty())
    {
        Check(scanner, data, data.front());
        Check(scanner, data, data.back());
        for (size_t i = step; i < data.size(); i += step)
        {
            Check(scanner, data, data[i - 1]);
            Check(scanner, data, data[i]);
            if (data[i] < max_val)
            {
                Check(scanner, data, T(data[i] + 1));
            }
        } // for i
        for (size_t i = 0; i < data.size(); i += 509)
        {
            Check(scanner, data, data[i]);
            if (data[i] > min_val)
            {
                Check(scanner, data, T(data[i] - 1));
            }
        } // for i
    }
    SVect other;
    other.push_back(T(3));
    scanner.bind(other, true);
    BM_ASSERT(scanner.bfind_eq(T(3), pos) && pos == 0);
    BM_ASSERT(!scanner.bfind_eq(T(0), pos));
    scanner.bind(other, false);
    BM_ASSERT(!scanner.bfind_eq(T(3), pos));
    scanner.bind(sv, true);
    Check(scanner, data, T(3));
    scanner.reset_binding();
    BM_ASSERT(!scanner.bfind_eq(data.empty() ? T(0) : data.back(), pos));
}

/// Test every supported interval length on sv and its sorted reference data.
template<class SVect>
void CheckFactors(const SVect& sv, const std::vector<typename SVect::value_type>& data)
{
    CheckBinding<4>(sv, data);
    CheckBinding<8>(sv, data);
    CheckBinding<16>(sv, data);
    CheckBinding<32>(sv, data);
    CheckBinding<64>(sv, data);
    CheckBinding<128>(sv, data);
    CheckBinding<256>(sv, data);
    CheckBinding<512>(sv, data);
}

/// Exercise integer T at full width with the runner's BVect allocator.
template<class T, class BVect>
void CheckType()
{
    using SV = bm::sparse_vector<T, BVect>;
    constexpr T min_val = (std::numeric_limits<T>::min)();
    constexpr T max_val = (std::numeric_limits<T>::max)();
    std::vector<T> data;
    SV sv;
    CheckFactors(sv, data);
    data.push_back(max_val);
    sv.push_back(max_val);
    CheckFactors(sv, data);

    // Every sample boundary lies inside a duplicate run. Include both ends
    // of the signed domain and an interval crossing zero.
    data.resize(2 * bm::gap_max_bits + 513);
    std::mt19937_64 gen(71);
    for (auto& v : data)
    {
        v = T(gen());
    } // for v
    data[0] = min_val;
    data[1] = max_val;
    data[2] = T(-1);
    data[3] = T(0);
    data[4] = T(1);
    std::sort(data.begin(), data.end());
    for (size_t i = 128; i < data.size(); i += 128)
    {
        data[i - 1] = data[i - 2];
        data[i] = data[i - 2];
    } // for i
    data.back() = max_val;
    sv.clear();
    for (T v : data)
    {
        sv.push_back(v);
    } // for v
    CheckFactors(sv, data);
    sv.optimize();
    CheckFactors(sv, data);
    sv.freeze();
    CheckFactors(sv, data);
}

/// Check aligned tails, long plateaus and constant planes in BVect storage.
template<class BVect>
void CheckIntervals()
{
    using SV = bm::sparse_vector<unsigned, BVect>;
    std::vector<unsigned> data;
    SV sv;
    for (unsigned n : {2u, 7u, 8u, 9u, 127u, 128u, 129u, 255u, 256u, 257u,
                       511u, 512u, 513u, 1023u, 1024u, 1025u, 65535u, 65536u, 65537u})
    {
        while (data.size() < n)
        {
            unsigned v = unsigned(data.size()) * 2 + 1;
            data.push_back(v);
            sv.push_back(v);
        } // while data
        CheckFactors(sv, data);
    } // for n

    // The first hit for 16 must consult a FULL block. The last block
    // contains a GAP transition, and several planes are absent throughout.
    SV runs;
    data.assign(2 * bm::gap_max_bits + 37, 16u);
    std::fill_n(data.begin(), bm::gap_max_bits, 0u);
    std::fill(data.end() - 5, data.end(), 65u);
    for (unsigned v : data)
    {
        runs.push_back(v);
    } // for v
    runs.optimize();
    runs.freeze();
    typename BVect::statistics st;
    runs.get_slice(4)->calc_stat(&st);
    BM_ASSERT(st.gap_blocks);
    BM_ASSERT(IS_FULL_BLOCK(runs.get_slice(4)->get_blocks_manager().get_block_ptr(0, 1)));
    CheckFactors(runs, data);

    // The first zero bit pattern in this interval lies in the tail padding.
    // The endpoints also share a high ZigZag bit which is absent at -1.
    using SignedSV = bm::sparse_vector<int, BVect>;
    SignedSV signed_domain;
    const std::vector<int> values = {-8, -1, 1, 7};
    for (int v : values)
    {
        signed_domain.push_back(v);
    } // for v
    CheckFactors(signed_domain, values);

    // More than eight coarse maxima exercise the binary leg of lower_bound.
    // -2 first occurs just before a block boundary and spans several equal
    // block maxima. The final block is partial and has distinct endpoints.
    constexpr unsigned block_rows = bm::gap_max_bits;
    std::vector<int> directory_data(13 * block_rows + 37);
    SignedSV directory_sv;
    auto bi = directory_sv.get_back_inserter();
    for (unsigned i = 0; i < directory_data.size(); ++i)
    {
        int value = -2;
        if (i < 2 * block_rows - 3)
        {
            value -= int(2 * block_rows - 3 - i) * 2;
        }
        else if (i >= 11 * block_rows)
        {
            value = int(i - 11 * block_rows) * 2;
        }
        directory_data[i] = value;
        bi = value;
    } // for i
    bi.flush();
    directory_sv.optimize();
    directory_sv.freeze();
    CheckFactors(directory_sv, directory_data);

    // A failed rebind must invalidate both the old maxima and cached blocks.
    SV nullable(bm::use_null);
    nullable.set(1, 3);
    bm::sparse_vector_scanner<SV> scanner;
    scanner.bind(runs, true);
    bool rejected = false;
    try
    {
        scanner.bind(nullable, true);
    }
    catch (const std::range_error&)
    {
        rejected = true;
    }
    typename SV::size_type pos = 11;
    BM_ASSERT(rejected && !scanner.bfind_eq(16, pos) && pos == 11);
    nullable.set(0, 0);
    scanner.bind(nullable, true);
    BM_ASSERT(scanner.bfind_eq(3, pos) && pos == 1);
}

/// Check every four-plane polarity and the reduction across the full window.
template<unsigned Words>
void CheckWindow()
{
    bm::word_t dst[Words], p0[Words], p1[Words], p2[Words], p3[Words];
    for (unsigned i = 0; i < Words; ++i)
    {
        // The four bits of the column number repeat every 16 columns.
        p0[i] = 0xAAAAAAAAu;
        p1[i] = 0xCCCCCCCCu;
        p2[i] = 0xF0F0F0F0u;
        p3[i] = 0xFF00FF00u;
    } // for i
    for (unsigned key = 0; key < 16; ++key)
    {
        auto refine = [&]()
        {
            return bm::bit_window_and_4way<Words>(dst, p0, p1, p2, p3,
                    (key & 1u) - 1u, ((key >> 1) & 1u) - 1u,
                    ((key >> 2) & 1u) - 1u, (key >> 3) - 1u);
        };
        std::fill_n(dst, Words, ~0u);
        bool any = refine();
        BM_ASSERT(any);
        for (unsigned i = 0; i < Words; ++i)
        {
            BM_ASSERT(dst[i] == (0x10001u << key));
        } // for i
        std::fill_n(dst, Words, 0u);
        dst[Words - 1] = 0x10000u << key;
        any = refine();
        BM_ASSERT(any && dst[Words - 1] == (0x10000u << key));
        dst[Words - 1] = 1u << (key ^ 1u);
        any = refine();
        BM_ASSERT(!any && !dst[Words - 1]);
    } // for key
}

/// Run the shared type and sampling matrix using the runner's BVect.
template<class BVect>
void Run()
{
    std::cout << "Bound integer scanner tests" << std::endl;
    CheckWindow<4>();
    CheckWindow<8>();
    CheckWindow<16>();
    CheckType<std::int8_t, BVect>();
    CheckType<std::uint8_t, BVect>();
    CheckType<std::int16_t, BVect>();
    CheckType<std::uint16_t, BVect>();
    CheckType<std::int32_t, BVect>();
    CheckType<std::uint32_t, BVect>();
    CheckType<std::int64_t, BVect>();
    CheckType<std::uint64_t, BVect>();
    CheckIntervals<BVect>();
    std::cout << "Bound integer scanner tests OK" << std::endl;
}

#ifdef BM64ADDR
/// Check a sparse sorted plateau ending beyond the 32-bit address space.
template<class BVect>
void CheckHighPosition()
{
    using SV = bm::sparse_vector<unsigned, BVect>;
    const auto first = (bm::id64_t(1) << 32) + 513;
    SV sv;
    sv.set(first, 7);
    sv.set(first + 1, 7);
    sv.set(first + 2, 9);
    sv.optimize();
    sv.freeze();
    bm::sparse_vector_scanner<SV, 4> scanner;
    scanner.bind(sv, true);
    typename SV::size_type pos = 0;
    BM_ASSERT(scanner.bfind_eq(7, pos) && pos == first);
    BM_ASSERT(!scanner.bfind_eq(8, pos) && pos == first);
    BM_ASSERT(scanner.bfind_eq(9, pos) && pos == first + 2);
}
#endif
} // namespace sorted_scanner_test

#endif
