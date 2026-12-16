#ifndef BMDBG__H__INCLUDED__
#define BMDBG__H__INCLUDED__
/*
Copyright(c) 2002-2017 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)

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

/*! \file bmdbg.h
    \brief Debugging functions (internal). Poorly documented, not well written.
*/


#include <cstdio>
#include <stdlib.h>
#include <cassert>
#include <memory>
#include <optional>
#include <time.h>

#include <iostream>
#include <sstream>
#include <fstream>
#include <iomanip>
#include <vector>
#include <map>
#include <algorithm>

#include "bmalgo_similarity.h"
#include "bmsparsevec_serial.h"
#include "bmserial_profile.h"
#include "bmdef.h"



#ifdef _MSC_VER
#pragma warning( push )
#pragma warning( disable : 4311 4312 4127)
#endif

namespace bm
{

/**
    \brief Write GAP-route totals and source GAP size distributions as text.
    \ingroup bvserial
    \internal
    \tparam OUT Output sink supporting stream insertion of text and integers.
    \tparam Statistics Statistics exposing the fields of bm::gap_route_statistics.
    \param out Destination stream; no flushing is performed.
    \param s Measurements containing superblock/direct totals, four source
        allocation-level buckets, and six additional level-zero length buckets.
    \note GAP word counts describe source storage, not compressed bytes.
        Grouped GAP bytes cannot be attributed individually; their combined
        record size is reported as superblock_bytes.
*/
template<class OUT, class Statistics>
inline
void gap_route_report(OUT& out, const Statistics& s)
{
    out << "GAP route superblocks=" << s.superblocks
        << " superblock_bytes=" << s.superblock_bytes
        << " grouped_bit=" << s.grouped_bit
        << " grouped_full=" << s.grouped_full
        << " grouped_empty=" << s.grouped_empty
        << " direct_bit=" << s.direct_bit
        << " direct_bit_bytes=" << s.direct_bit_bytes
        << " folded_gap=" << s.folded_gap << '\n';
    for (unsigned i = 0; i < 4; ++i)
    {
        out << "GAP route level=" << i
            << " direct_blocks=" << s.direct[i].blocks
            << " direct_words=" << s.direct[i].words
            << " direct_bytes=" << s.direct[i].bytes
            << " grouped_blocks=" << s.grouped[i].blocks
            << " grouped_words=" << s.grouped[i].words << '\n';
    } // for i
    static const char* names[] = { "1-4", "5-8", "9-16", "17-32", "33-64", "65+" };
    for (unsigned i = 0; i < 6; ++i)
    {
        out << "GAP route level0_words=" << names[i]
            << " direct_blocks=" << s.direct_l0[i].blocks
            << " direct_words=" << s.direct_l0[i].words
            << " direct_bytes=" << s.direct_l0[i].bytes
            << " grouped_blocks=" << s.grouped_l0[i].blocks
            << " grouped_words=" << s.grouped_l0[i].words << '\n';
    } // for i
}

/**
    \brief Write aggregate and per-block selection diagnostics as text.
    \ingroup bvserial
    \internal
    \tparam OUT Output sink supporting stream insertion of text and integers.
    \tparam Statistics Statistics exposing the fields of bm::block_selection_statistics<BV>.
    \param out Destination stream; no flushing is performed.
    \param s Measurements to report, including optional candidate families
        indicated by the composed, step2, and bwt_min_gain fields.
*/
template<class OUT, class Statistics>
inline
void block_selection_report(OUT& out, const Statistics& s)
{
    bm::id64_t block_count = 0;
    for (unsigned i = 0; i < 6; ++i)
    {
        block_count += s.chosen[i];
    } // for i
    out << "Selection summary blocks=" << block_count
        << " ordinary=" << s.chosen[0] << " periodic=" << s.chosen[1]
        << " bwt=" << s.chosen[2];
    if (s.composed) out << " composed=" << s.chosen[3];
    if (s.step2) out << " step2=" << s.chosen[4];
    if (s.chosen[5]) out << " bwt_unpacked=" << s.chosen[5];
    if (s.bwt_min_gain)
        out << " bwt_min_gain=" << s.bwt_min_gain
            << " bwt_rejected=" << s.threshold_rejected
            << " rejected_gain_bytes=" << s.threshold_lost_bytes;
    out << " baseline=" << s.baseline_bytes
        << " selected=" << s.selected_bytes << " saved=" << s.saved
        << " trials=" << s.trials << '\n';
    out << "Selection timing periodic_ns=" << s.periodic_ns
        << " bwt_ns=" << s.bwt_ns;
    if (s.composed)
        out << " compose_ns=" << s.compose_ns
            << " compose_trials=" << s.compose_trials
            << " previous=" << s.previous_bytes;
    if (s.step2)
        out << " step2_ns=" << s.step2_ns
            << " step2_trials=" << s.step2_trials
            << " fourway=" << s.fourway_bytes;
    out << '\n';
    const char* formula_parts[] = {"header", "starts", "lengths", "padding"};
    for (unsigned i = 0; i < 4; ++i)
    {
        out << "Selection formula bits kind=" << formula_parts[i]
            << " trials=" << s.formula_trial_bits[i]
            << " candidates=" << s.formula_candidate_bits[i] << '\n';
    } // for i
    const char* formula_modes[] = {"gamma", "fixed"};
    for (unsigned i = 0; i < 2; ++i)
    {
        out << "Selection formula mode=" << formula_modes[i]
            << " trials=" << s.formula_trial_modes[i]
            << " candidates=" << s.formula_candidate_modes[i] << '\n';
    } // for i
    for (size_t i = 0; i < s.blocks.size(); ++i)
    {
        const auto& b = s.blocks[i];
        BM_ASSERT(b.kind < 6 && b.prethreshold_kind < 6);
        BM_ASSERT(b.selected <= b.baseline);
        out << "Selection block vector=" << b.vector << " block=" << b.block
            << " baseline=" << b.baseline << " periodic=" << b.periodic
            << " bwt=" << b.bwt << " selected=" << b.selected
            << " kind=" << b.kind << " trials=" << b.trials
            << " bwt_payload=" << b.bwt_payload
            << " bwt_candidate=" << b.bwt_candidate;
        if (s.composed)
        {
            out << " previous=" << b.previous << " composed=" << b.composed
                << " compose_trials=" << b.compose_trials;
        }
        if (s.step2)
        {
            out << " fourway=" << b.fourway << " step2=" << b.step2
                << " step2_trials=" << b.step2_trials
                << " step2_chains=" << b.step2_chains
                << " step2_formula=" << b.step2_formula
                << " step2_residual=" << b.step2_residual;
        }
        if (s.bwt_min_gain)
            out << " prethreshold_selected=" << b.prethreshold_selected
                << " prethreshold_kind=" << b.prethreshold_kind;
        out << '\n';
    } // for i
}

/**
    \brief Write optional per-block BWT diagnostics without flushing the sink.
    \ingroup bvserial
    \internal
    \tparam OUT Output sink supporting stream insertion of text and integers.
    \tparam Statistics Statistics exposing the fields of bm::bwt_statistics<Alloc>.
    \param out Destination for aggregate timings and individual block records.
    \param s Statistics to report; an empty observation list produces no output.
*/
template<class OUT, class Statistics>
inline
void bwt_report_diagnostics(OUT& out, const Statistics& s)
{
    if (s.blocks.empty())
        return;
    out << "BWT timing transform_ns=" << s.transform_ns
        << " payload_ns=" << s.payload_ns << '\n';
    for (const auto& b : s.blocks)
    {
        out << "BWT block vector=" << b.vector << " block=" << b.block
            << " baseline=" << b.baseline << " payload=" << b.payload
            << " candidate=" << b.candidate << " selected=" << b.selected
            << " popcount=" << b.popcount << " gaps_before=" << b.gaps_before
            << " gaps_after=" << b.gaps_after << " primary=" << b.primary
            << " baseline_codec=" << b.baseline_codec << " payload_codec=" << b.payload_codec
            << " baseline_bic=" << unsigned(b.baseline_bic)
            << " payload_bic=" << unsigned(b.payload_bic) << '\n';
    } // for b
}

/**
    \brief Write periodic-search summary, block observations, and histograms.
    \ingroup bvserial
    \internal
    \tparam OUT Output sink supporting stream insertion of text and integers.
    \tparam Statistics Statistics exposing the fields of bm::periodic_order_statistics<Alloc>.
    \param out Destination stream; no flushing is performed.
    \param s Measurements including block observations, formula costs, length
        buckets, trial counts, group counts, and progression-step histograms.
*/
template<class OUT, class Statistics>
inline
void periodic_order_report(OUT& out, const Statistics& s)
{
    out << "Periodic order exhausted=" << s.exhausted << " multi_group=" << s.multi_group
        << " additions=" << s.additions << '\n';
    for (const auto& b : s.blocks)
    {
        out << "Periodic block vector=" << b.vector << " block=" << b.block
            << " baseline=" << b.baseline << " encoded=" << b.encoded
            << " trials=" << b.trials << " groups=" << b.groups
            << " chains=" << b.chains << " popcount=" << b.popcount
            << " gaps=" << b.gaps << '\n';
    } // for b
    const char* names[] = {"header", "starts", "lengths", "padding"};
    for (unsigned i = 0; i < 4; ++i)
    {
        out << "Periodic bits kind=" << names[i] << " trials=" << s.trial_bits[i]
            << " accepted=" << s.selected_bits[i] << '\n';
    } // for i
    const char* modes[] = {"gamma", "fixed"};
    for (unsigned i = 0; i < 2; ++i)
    {
        out << "Periodic formula mode=" << modes[i]
            << " trials=" << s.trial_formula_modes[i]
            << " accepted=" << s.selected_formula_modes[i] << '\n';
    } // for i
    for (unsigned i = 1; i < 44; ++i)
    {
        if (s.discovered[i] || s.retained[i] || s.selected[i])
            out << "Periodic length_bucket=" << i << " discovered=" << s.discovered[i]
                << " retained=" << s.retained[i] << " accepted=" << s.selected[i] << '\n';
    } // for i
    for (unsigned i = 1; i <= 256; ++i)
    {
        if (s.trial_counts[i] || s.selected_counts[i])
            out << "Periodic count=" << i << " trials=" << s.trial_counts[i]
                << " accepted=" << s.selected_counts[i] << '\n';
    } // for i
    for (unsigned i = 1; i <= 128; ++i)
    {
        if (s.group_counts[i])
            out << "Periodic groups=" << i << " accepted=" << s.group_counts[i] << '\n';
        if (s.step_visits[i])
            out << "Periodic order_step=" << i << " visits=" << s.step_visits[i]
                << " additions=" << s.groups_step[i] << " saved=" << s.gain_step[i] << '\n';
    } // for i
}


/// Human-readable labels and tables for serialization_opcode_profile.
inline const char* serialization_opcode_name(unsigned code)
{
    if (code & 128u) return "packed_zero_run";
    switch (code)
    {
    case bm::set_block_end: return "set_block_end";
    case bm::set_block_1zero: return "set_block_1zero";
    case bm::set_block_1one: return "set_block_1one";
    case bm::set_block_8zero: return "set_block_8zero";
    case bm::set_block_8one: return "set_block_8one";
    case bm::set_block_16zero: return "set_block_16zero";
    case bm::set_block_16one: return "set_block_16one";
    case bm::set_block_32zero: return "set_block_32zero";
    case bm::set_block_32one: return "set_block_32one";
    case bm::set_block_azero: return "set_block_azero";
    case bm::set_block_aone: return "set_block_aone";
    case bm::set_block_bit: return "set_block_bit";
    case bm::set_block_sgapbit: return "set_block_sgapbit";
    case bm::set_block_sgapgap: return "set_block_sgapgap";
    case bm::set_block_gap: return "set_block_gap";
    case bm::set_block_gapbit: return "set_block_gapbit";
    case bm::set_block_arrbit: return "set_block_arrbit";
    case bm::set_block_bit_interval: return "set_block_bit_interval";
    case bm::set_block_arrgap: return "set_block_arrgap";
    case bm::set_block_bit_1bit: return "set_block_bit_1bit";
    case bm::set_block_gap_egamma: return "set_block_gap_egamma";
    case bm::set_block_arrgap_egamma: return "set_block_arrgap_egamma";
    case bm::set_block_bit_0runs: return "set_block_bit_0runs";
    case bm::set_block_arrgap_egamma_inv: return "set_block_arrgap_egamma_inv";
    case bm::set_block_arrgap_inv: return "set_block_arrgap_inv";
    case bm::set_block_64zero: return "set_block_64zero";
    case bm::set_block_64one: return "set_block_64one";
    case bm::set_block_gap_bienc: return "set_block_gap_bienc";
    case bm::set_block_arrgap_bienc: return "set_block_arrgap_bienc";
    case bm::set_block_arrgap_bienc_inv: return "set_block_arrgap_bienc_inv";
    case bm::set_block_arrbit_inv: return "set_block_arrbit_inv";
    case bm::set_block_arr_bienc: return "set_block_arr_bienc";
    case bm::set_block_arr_bienc_inv: return "set_block_arr_bienc_inv";
    case bm::set_block_bitgap_bienc: return "set_block_bitgap_bienc";
    case bm::set_block_bit_digest0: return "set_block_bit_digest0";
    case bm::set_block_ref_eq: return "set_block_ref_eq";
    case bm::set_block_xor_parallel_gather: return "set_block_xor_parallel_gather";
    case bm::set_block_xor_ref_shared: return "set_block_xor_ref_shared";
    case bm::set_block_xor_ref_delta: return "set_block_xor_ref_delta";
    case bm::set_block_xor_gather: return "set_block_xor_gather";
    case bm::set_block_xor_ref8_h64: return "set_block_xor_ref8_h64";
    case bm::set_block_xor_ref8: return "set_block_xor_ref8";
    case bm::set_block_xor_ref16: return "set_block_xor_ref16";
    case bm::set_block_xor_ref32: return "set_block_xor_ref32";
    case bm::set_block_xor_gap_ref8: return "set_block_xor_gap_ref8";
    case bm::set_block_xor_gap_ref16: return "set_block_xor_gap_ref16";
    case bm::set_block_xor_gap_ref32: return "set_block_xor_gap_ref32";
    case bm::set_block_xor_chain: return "set_block_xor_chain";
    case bm::set_block_gap_bienc_v2: return "set_block_gap_bienc_v2";
    case bm::set_block_arrgap_bienc_v2: return "set_block_arrgap_bienc_v2";
    case bm::set_block_arrgap_bienc_inv_v2: return "set_block_arrgap_bienc_inv_v2";
    case bm::set_block_bitgap_bienc_v2: return "set_block_bitgap_bienc_v2";
    case bm::set_nb_bookmark16: return "set_nb_bookmark16";
    case bm::set_nb_bookmark24: return "set_nb_bookmark24";
    case bm::set_nb_bookmark32: return "set_nb_bookmark32";
    case bm::set_nb_sync_mark8: return "set_nb_sync_mark8";
    case bm::set_nb_sync_mark16: return "set_nb_sync_mark16";
    case bm::set_nb_sync_mark24: return "set_nb_sync_mark24";
    case bm::set_nb_sync_mark32: return "set_nb_sync_mark32";
    case bm::set_nb_sync_mark48: return "set_nb_sync_mark48";
    case bm::set_nb_sync_mark64: return "set_nb_sync_mark64";
    case bm::set_sblock_bienc: return "set_sblock_bienc";
    case bm::set_block_arr_bienc_8bh: return "set_block_arr_bienc_8bh";
    case bm::set_block_xor_ref8_um: return "set_block_xor_ref8_um";
    case bm::set_block_xor_ref16_um: return "set_block_xor_ref16_um";
    case bm::set_block_xor_ref32_um: return "set_block_xor_ref32_um";
    case bm::set_block_gap_bienc_v3: return "set_block_gap_bienc_v3";
    case bm::set_block_gap_bienc_v3s: return "set_block_gap_bienc_v3s";
    case bm::set_block_arr_bienc_v3: return "set_block_arr_bienc_v3";
    case bm::set_block_arr_bienc_inv_v3: return "set_block_arr_bienc_inv_v3";
    case bm::set_block_arr_bienc_v3s: return "set_block_arr_bienc_v3s";
    case bm::set_block_arr_bienc_inv_v3s: return "set_block_arr_bienc_inv_v3s";
    case bm::set_block_gap_egamma_v3: return "set_block_gap_egamma_v3";
    case bm::set_sblock_bienc_v3: return "set_sblock_bienc_v3";
    case bm::set_sblock_bienc_gaps_v3: return "set_sblock_bienc_gaps_v3";
    case bm::set_block_bwt: return "set_block_bwt";
    case bm::set_block_bwt_unpacked: return "set_block_bwt_unpacked";
    case bm::set_block_arithmetic: return "set_block_arithmetic";
    case bm::set_block_bit_0runs_arithmetic: return "set_block_bit_0runs_arithmetic";
    case bm::set_block_gap_arithmetic: return "set_block_gap_arithmetic";
    case bm::set_block_bwt_full_post: return "set_block_bwt_full_post";
    case bm::set_block_periodic_groups: return "set_block_periodic_groups";
    case bm::set_block_bwt_periodic_post: return "set_block_bwt_periodic_post";
    case bm::set_block_periodic_groups_reduced: return "set_block_periodic_groups_reduced";
    case bm::set_block_bwt_periodic_reduced: return "set_block_bwt_periodic_reduced";
    case bm::set_block_periodic_groups_first: return "set_block_periodic_groups_first";
    case bm::set_block_bwt_periodic_first: return "set_block_bwt_periodic_first";
    case bm::set_block_periodic_interleaved_fixed: return "set_block_periodic_interleaved_fixed";
    case bm::set_block_bwt_interleaved_fixed: return "set_block_bwt_interleaved_fixed";
    case bm::set_block_gap_xor_framed: return "set_block_gap_xor_framed";
    case bm::set_sblock_bienc_adaptive: return "set_sblock_bienc_adaptive";
    case bm::set_sblock_bienc_wave_hierarchical: return "set_sblock_bienc_wave_hierarchical";
    case bm::set_sblock_bienc_wave_runs: return "set_sblock_bienc_wave_runs";
    case bm::set_sblock_bienc_large: return "set_sblock_bienc_large";
    case bm::set_sblock_bienc_selective: return "set_sblock_bienc_selective";
    default: return "unlabelled_opcode";
    }
}

inline const char* serialization_opcode_group(unsigned code)
{
    if (code & 128u) return "zero/full runs";
    if (code == bm::set_block_arithmetic || code == bm::set_block_bit_0runs_arithmetic ||
        code == bm::set_block_gap_arithmetic) return "arithmetic";
    if (code == bm::set_block_gap_xor_framed) return "GAP-XOR";
    if (code == bm::set_block_bwt ||
        code == bm::set_block_bwt_unpacked)
        return "BIT transforms";
    if (code == bm::set_sblock_bienc || code == bm::set_sblock_bienc_v3 ||
        code == bm::set_sblock_bienc_gaps_v3 || code == bm::set_sblock_bienc_adaptive ||
        code == bm::set_sblock_bienc_wave_hierarchical || code == bm::set_sblock_bienc_wave_runs ||
        code == bm::set_sblock_bienc_large || code == bm::set_sblock_bienc_selective)
        return "superblocks";
    if (code == bm::set_block_end || code == bm::set_block_azero ||
        (code >= bm::set_nb_bookmark16 && code <= bm::set_nb_sync_mark64))
        return "framing";
    if ((code >= bm::set_block_1zero && code <= bm::set_block_32one) ||
        code == bm::set_block_64zero || code == bm::set_block_64one)
        return "zero/full runs";
    if (code == bm::set_block_xor_parallel_gather || code == bm::set_block_xor_ref_shared ||
        code == bm::set_block_xor_ref_delta || code == bm::set_block_xor_gather || code == bm::set_block_xor_ref8_h64 ||
        (code >= bm::set_block_ref_eq && code <= bm::set_block_xor_chain) ||
        (code >= bm::set_block_xor_ref8_um && code <= bm::set_block_xor_ref32_um))
        return "reference XOR";
    switch (code)
    {
    case bm::set_block_gap: case bm::set_block_gapbit:
    case bm::set_block_arrgap: case bm::set_block_gap_egamma:
    case bm::set_block_arrgap_egamma: case bm::set_block_arrgap_egamma_inv:
    case bm::set_block_arrgap_inv: case bm::set_block_gap_bienc:
    case bm::set_block_arrgap_bienc: case bm::set_block_arrgap_bienc_inv:
    case bm::set_block_gap_bienc_v2: case bm::set_block_arrgap_bienc_v2:
    case bm::set_block_arrgap_bienc_inv_v2: case bm::set_block_gap_bienc_v3:
    case bm::set_block_gap_bienc_v3s: case bm::set_block_gap_egamma_v3:
        return "GAP";
    default: return "BIT/arrays";
    }
}

template<class Out>
void print_serialization_opcode_profile(Out& out,
                                        const bm::serialization_opcode_profile& profile)
{
    struct row { unsigned code; std::uint64_t count, bytes; };
    std::vector<row> rows;
    std::map<std::string, std::pair<std::uint64_t,std::uint64_t> > groups;
    std::uint64_t packed_count = 0, packed_bytes = 0;
    for (unsigned code = 0; code < 256; ++code)
    {
        const auto& e = profile.opcode[code];
        if (!e.count) continue;
        auto& group = groups[serialization_opcode_group(code)];
        group.first += e.count; group.second += e.bytes;
        if (code & 128u) { packed_count += e.count; packed_bytes += e.bytes; }
        else rows.push_back({code,e.count,e.bytes});
    }
    if (packed_count) rows.push_back({128u,packed_count,packed_bytes});
    std::sort(rows.begin(),rows.end(),[](const row& a,const row& b)
              { return a.bytes != b.bytes ? a.bytes > b.bytes : a.code < b.code; });
    out << "Opcode profile blobs=" << profile.blobs << " bytes=" << profile.bytes
        << " header_bytes=" << profile.header_bytes
        << " id_list_bytes=" << profile.id_list_bytes
        << " records=" << profile.records
        << " opcode_bytes=" << profile.records
        << " payload_bytes=" << (profile.record_bytes()-profile.records)
        << " reconciled=" << unsigned(profile.reconciles()) << '\n';
    if (profile.container_bytes)
    {
        out << "Sparse-vector container_bytes=" << profile.container_bytes << '\n';
    }
    out << "Opcode group                 Records     Marker bytes    Payload bytes      Total bytes   Percent\n";
    for (const auto& group : groups)
    {
        const auto& e = group.second;
        out << std::left << std::setw(27) << group.first << std::right
            << std::setw(12) << e.first << std::setw(17) << e.first
            << std::setw(17) << e.second-e.first << std::setw(17) << e.second
            << std::setw(10) << std::fixed << std::setprecision(3)
            << (profile.bytes ? 100.0*double(e.second)/double(profile.bytes) : 0.0)
            << '\n';
    }
    out << "Opcode ID  Name                               Records     Marker bytes    Payload bytes      Total bytes   Percent\n";
    for (const auto& r : rows)
        out << std::setw(9) << r.code << "  " << std::left << std::setw(34)
            << serialization_opcode_name(r.code) << std::right
            << std::setw(12) << r.count << std::setw(17) << r.count
            << std::setw(17) << r.bytes-r.count << std::setw(17) << r.bytes
            << std::setw(10) << std::fixed << std::setprecision(3)
            << (profile.bytes ? 100.0*double(r.bytes)/double(profile.bytes) : 0.0)
            << '\n';
    const char* arithmetic_contexts[] = {"original", "legacy_xor", "shared_reference", "shared_gather"};
    for (unsigned context = 0; context < 4; ++context)
    {
        const auto* modes = profile.arithmetic_modes[context];
        if (modes[0] || modes[1])
        {
            out << "Arithmetic final context=" << arithmetic_contexts[context]
                << " nibble=" << modes[0] << " byte=" << modes[1] << '\n';
        }
        const auto* runs = profile.arithmetic_0runs_modes[context];
        if (runs[0] || runs[1])
        {
            out << "0runs arithmetic final context=" << arithmetic_contexts[context]
                << " nibble=" << runs[0] << " byte=" << runs[1] << '\n';
        }
    } // for context
    out << "Opcode profile scope=top_level embedded_formula_bytes=in_parent_payload\n";
    if (profile.cardinality_blobs)
    {
        out << "Opcode cardinality ids=" << profile.ids
            << " id_list_ids=" << profile.id_list_ids
            << " blobs=" << profile.cardinality_blobs
            << " reconciled=" << unsigned(profile.cardinalities_reconcile()) << '\n';
        out << "Opcode efficiency: original IDs; total includes marker, metadata and padding.\n"
            << "Opcode ID       Original IDs  Total bits/int  Payload bits/int\n";
        for (const auto& r : rows)
        {
            std::uint64_t ids = profile.opcode[r.code].ids;
            if (r.code == 128)
                for (unsigned c = 129; c < 256; ++c) ids += profile.opcode[c].ids;
            out << std::setw(9) << r.code << std::setw(19) << ids;
            if (ids)
                out << std::setw(16) << std::setprecision(6) << 8.0*double(r.bytes)/double(ids)
                    << std::setw(18) << 8.0*double(r.bytes-r.count)/double(ids);
            else out << std::setw(16) << "n/a" << std::setw(18) << "n/a";
            out << '\n';
        }
    }

}













/** Print the whole-file opcode profile, optionally preceded by its plane and digest profiles.
    @tparam SV Matching serialized sparse-vector type.
    @param out Destination stream.
    @param data Borrowed serialized bytes.
    @param size Exact object length.
    @param planes Enable per-plane reporting.
    @note Fixed-width vectors identify the reserved NULL row. Dynamic matrices
        retain their serialized row numbers. Percentages in an opcode table are
        relative to that table's BLOB or whole-file total.
*/
template<class SV, class Out>
void print_sparse_vector_opcode_profile(Out& out, const unsigned char* data,
                                        size_t size, bool planes)
{
    if (!planes)
    {
        bm::print_serialization_opcode_profile(out, bm::profile_sparse_vector<SV>(data, size));
        return;
    }
    const auto total = bm::profile_sparse_vector<SV>(data, size,
        [&](std::optional<unsigned> row, size_t offset, const bm::serialization_opcode_profile& part)
        {
            if (row)
            {
                out << "Sparse-vector plane=" << *row;
                if constexpr (!SV::is_dynamic_splices::value)
                {
                    out << " role=" << (*row == SV::sv_value_slices ? "NULL" : "value");
                }
            }
            else
            {
                out << "Sparse-vector presence digest";
            }
            out << " offset=" << offset << " bytes=" << part.bytes
                << " file_percent=" << (100.0 * double(part.bytes) / double(size)) << '\n';
            bm::print_serialization_opcode_profile(out, part);
        });
    out << "Sparse-vector whole file\n";
    bm::print_serialization_opcode_profile(out, total);
}

template<class TOut>
void PrintGap(TOut& tout, const bm::gap_word_t* gap_buf)
{
    unsigned len = (*gap_buf >> 3);
    tout << "[" << *gap_buf << " len=" << len << "] ";
    for (unsigned i = 0; i < len; ++i)
    {
        ++gap_buf;
        tout << *gap_buf << "; ";
    } 
    tout << std::endl;
}

template<class TOut>
void PrintDGap(TOut& tout, const bm::gap_word_t* gap_buf, unsigned gap_len=0)
{

    unsigned len = gap_len ? gap_len : (*gap_buf >> 3);
    tout << "[" " len=" << len << "] ";
    unsigned i = gap_len ? 0 : 1;
    for (; i < len; ++i)
    {
        tout << gap_buf[i] << "; ";
    } 
    tout << std::endl;
}

inline unsigned int iLog2(unsigned int value)
{
    unsigned int l = 0;
    while( (value >> l) > 1 ) ++l;
    return l;
}

template<class TOut>
unsigned PrintGammaCode(TOut& tout, unsigned value)
{
    unsigned bits = 0;
    // Elias gamma encode
    {
        unsigned l = iLog2(value);
        //tout << "log2=" << l << endl;
        for (unsigned i = 0; i < l; ++i)
        {
            tout << 0;
            ++bits;
        }
        tout << 1; ++bits;
        for (unsigned i = 0; i < l; ++i)
        {
            if (value & 1 << i) 
                tout << 1;
            else
                tout << 0;
            ++bits;
        }
    }
    return bits;
}

template<typename TOut>
void PrintDGapGamma(TOut& tout, const bm::gap_word_t* gap_buf, unsigned gap_len=0)
{
    unsigned total = 0;
    unsigned len = gap_len ? gap_len : (*gap_buf >> 3);
    tout << "[" " len=" << len << "] ";
    unsigned i = gap_len ? 0 : 1;
    for (; i < len; ++i)
    {
        unsigned v = gap_buf[i];

        unsigned bits = PrintGammaCode(tout, v+1);
        tout << "; ";
        total += bits;
    } 
    tout << "  gamma_bits=" << total << " src_bits =" << len * 16;
    tout << std::endl;

}

/// Read dump file into an STL container (vector of some basic type)
///
/// @return 0 - if reading went well
///
template<class VT>
int read_dump_file(const std::string& fname, VT& data)
{
    typedef typename VT::value_type  value_type;

    size_t fsize;
    std::ifstream fin(fname.c_str(), std::ios::in | std::ios::binary);
    if (!fin.good())
    {
        return -1;
    }
    fin.seekg(0, std::ios::end);
    fsize = (size_t)fin.tellg();
    
    data.resize(fsize/sizeof(value_type));

    if (!fsize)
    {
        return 0; // empty input
    }
    fin.seekg(0, std::ios::beg);
    fin.read((char*) &data[0], std::streamsize(fsize));
    if (!fin.good())
    {
        data.resize(0);
        return -2;
    }
    return 0;    
}

template<class TBV>
void LoadBVector(const char* fname, TBV& bvector, unsigned* file_size=0)
{
    std::ifstream bv_file (fname, std::ios::in | std::ios::binary);
    if (!bv_file.good())
    {
        std::cerr << "Cannot open file: " << fname << std::endl;
        exit(1);
    }
    bv_file.seekg(0, std::ios_base::end);
    unsigned length = (unsigned)bv_file.tellg();
    if (length == 0)
    {
        std::cerr << "Empty file:" << fname << std::endl;
        exit(1);
    }
    if (file_size)
        *file_size = length;
        
    bv_file.seekg(0, std::ios::beg);
    
    char* buffer = new char[length];

    bv_file.read(buffer, length);
    
    bm::deserialize(bvector, (unsigned char*)buffer);
    
    delete [] buffer;
}

template<class TBV>
void SaveBVector(const char* fname, const TBV& bvector, bool safe_mode=false)
{
    std::ofstream bfile (fname, std::ios::out | std::ios::binary);
    if (!bfile.good())
    {
        std::cerr << "Cannot open file: " << fname << std::endl;
        exit(1);
    }
    typename TBV::statistics st1;
    bvector.calc_stat(&st1);

    BM_DECLARE_TEMP_BLOCK(tb)
    bm::serializer<TBV> bv_ser(tb);
    if (safe_mode)
    {
        bv_ser.set_compression_level(3);
        bv_ser.set_bic_dynamic_range_reduce(false);
    }

    typename bm::serializer<TBV>::buffer sermem_buf;
    bv_ser.serialize(bvector, sermem_buf, 0);
    auto blob_size = sermem_buf.size();

    bfile.write((char*)sermem_buf.buf(), std::streamsize(blob_size));
    bfile.close();
}

inline
void SaveBlob(const char* name_prefix, unsigned num, const char* ext,
              const unsigned char* blob, size_t blob_size)
{
    std::stringstream fname_str;
    fname_str << name_prefix << "-" << num << ext;
    
	std::string s = fname_str.str();
    const char* fname = s.c_str();
    std::ofstream bfile (fname, std::ios::out | std::ios::binary);
    if (!bfile.good())
    {
        std::cerr << "Cannot open file: " << fname << std::endl;
        exit(1);
    }
    bfile.write((char*)blob, std::streamsize(blob_size));
    bfile.close();
}


template<typename V, typename TOut>
void PrintBinary(TOut& tout, V val)
{
    for (unsigned i = 0; i < sizeof(V)*8; i++)
    {
        tout << (unsigned)((val >> i) & 1);
        if (i == 15 && (sizeof(V)*8 > 16)) tout << "-";
    }
}

template<typename TOut>
void PrintBits32(TOut& tout, unsigned val)
{
    PrintBinary(tout, val);
}

template<typename TOut>
void PrintDistanceMatrix(TOut& tout,
   const unsigned distance[bm::set_block_plane_cnt][bm::set_block_plane_cnt])
{
    for (unsigned i = 0; i < bm::set_block_plane_cnt; ++i)
    {
        const unsigned* row = distance[i];
        tout << i << ": ";
        for (unsigned j = i; j < bm::set_block_plane_cnt; ++j)
        {
            tout << std::setw(4) << std::setfill('0') << row[j] << " ";
        }
        tout << std::endl;
    }
}

template<typename TM, typename TOut>
void PrintTMatrix(TOut& tout, const TM& tmatrix, unsigned cols=0, bool binary = false)
{
    unsigned columns = cols ? cols : tmatrix.cols();
    for (unsigned i = 0; i < tmatrix.rows(); ++i)
    {
        const typename TM::value_type* row = tmatrix.row(i);
        tout << i << ": ";
        if (i < 10) tout << " ";
        for (unsigned j = 0; j < columns; ++j)
        {
            if (!binary)
            {
                tout << std::setw(4) << std::setfill('0') << row[j] << " ";
            }
            else
            {
                PrintBinary(tout, row[j]);
            }
        }
        tout << std::endl;
    }
}

/// Binary code string converted to number
/// Bits are expected left to right
///
inline
unsigned BinStrLR(const char* str)
{
    unsigned value = 0;
    unsigned bit_idx = 0;
    for (; *str; ++str)
    {
        switch(*str)
        {
        case '0': 
            ++bit_idx;
            break;
        case '1':
            value |= (1 << bit_idx);
            ++bit_idx;
            break;
        default:
            assert(0);
        }
        if (bit_idx == sizeof(unsigned) * 8) 
            break;
    }    
    return value;
}

template<class BV, typename TOut>
void print_blocks_count(TOut& tout, const BV& bv)
{
    const unsigned sz = 128000;
    unsigned* bc_arr = new unsigned[sz];
    for(unsigned x = 0; x < sz; ++x) bc_arr[x] = 0;


    unsigned last_block = bv.count_blocks(bc_arr);
    unsigned sum = 0;

    for (unsigned i = 0; i <= last_block; ++i)
    {
        tout << i << ":";

        unsigned j = 0;
        for (; i <= last_block; ++i)
        {
            tout << std::setw(5) << std::setfill('0') << bc_arr[i] << " ";
            sum += bc_arr[i];
            if (++j == 10) break;
        }
        tout << " | " << sum << std::endl;
    }
    tout << "Total=" << sum << std::endl;
    delete [] bc_arr;
}

template<typename TOut>
void print_bc(TOut& tout, unsigned i, unsigned count)
{
    static unsigned sum = 0;
    static unsigned row_idx = 0;
    static unsigned prev = 0;

    if (i == 0) 
    {
        sum = row_idx = 0;
    }
    else
    {
        if (prev +1 < i)
            print_bc(tout, prev+1, 0);
        prev = i;
    }

    if (row_idx == 0)
    {
        tout << i << ":";
    }

    tout << std::setw(5) << std::setfill('0') << count << " ";
    sum += count;

    ++row_idx;
    if (row_idx == 10)
    {
        row_idx = 0;
        tout << " | " << sum << std::endl;
    }
}

template<class BV, typename TOut>
size_t print_bvector_stat(TOut& tout, const BV& bvect)
{
    typename BV::statistics st;
    bvect.calc_stat(&st);

    typename serializer<BV>::buffer buf;
    bm::serializer<BV> ser;
    ser.serialize(bvect, buf, &st);
    auto ssize = buf.size();
    
    tout << " - Blocks: [ "
              << "B:"     << st.bit_blocks
              << ", G:"   << st.gap_blocks << "] "
              << " count() = " << bvect.count() 
              << ", mem = " << st.memory_used << " " << (st.memory_used / (1024 * 1024)) << "MB "
              << ", max smem:" << st.max_serialize_mem << " " << (st.max_serialize_mem / (1024 * 1024)) << "MB "
              << " compressed = " << ssize << " " << (ssize / (1024 * 1024)) << "MB "
              << std::endl;
    return ssize;
}


template<class BV, typename TOut>
void print_stat(TOut& tout, const BV& bv, typename BV::block_idx_type blocks = 0)
{
    const typename BV::blocks_manager_type& bman = bv.get_blocks_manager();

    bm::id_t count = 0; (void)count;
    int printed = 0;

    int total_gap_eff = 0;

    if (!blocks)
    {
        blocks = bm::set_total_blocks;
    }

    typename BV::block_idx_type nb;
    typename BV::block_idx_type nb_prev = 0;
    for (nb = 0; nb < blocks; ++nb)
    {
        unsigned i0, j0;
        bm::get_block_coord(nb, i0, j0);
        const bm::word_t* blk = bman.get_block(i0, j0);

        if (!blk)
           continue;

        if (IS_FULL_BLOCK(blk))
        {
           if (BM_IS_GAP(blk)) // gap block
           {
               tout << "[Alert!" << nb << "]";
               assert(0);
           }
           
           typename BV::block_idx_type start = nb;
           for(auto i = nb+1; i < bm::set_total_blocks; ++i, ++nb)
           {
               bm::get_block_coord(nb, i0, j0);
               blk = bman.get_block(i0, j0);
               if (IS_FULL_BLOCK(blk))
               {
                 if (BM_IS_GAP(blk)) // gap block
                 {
                     tout << "[Alert!" << nb << "]";
                     assert(0);
                     --nb;
                     break;
                 }

               }
               else
               {
                  --nb;
                  break;
               }
           }

           tout << "{F." << start << ":" << nb << "}";
           ++printed;
        }
        else
        {
            if ((nb-1) != nb_prev)
            {
                tout << ".." << (size_t)nb-nb_prev << "..";
            }

            if (BM_IS_GAP(blk))
            {
                unsigned bc = bm::gap_bit_count(BMGAP_PTR(blk));
                /*unsigned sum = */bm::gap_control_sum(BMGAP_PTR(blk));
                unsigned level = bm::gap_level(BMGAP_PTR(blk));
                count += bc;
               unsigned len = bm::gap_length(BMGAP_PTR(blk))-1;
               unsigned raw_size=bc*2;
               unsigned cmr_len=len*2;
               size_t mem_eff = raw_size - cmr_len;
               total_gap_eff += unsigned(mem_eff);
               
               unsigned i,j;
               bm::get_block_coord(nb, i, j);
               tout << " [GAP " << nb << "(" << i << "," << j << ")"
                         << "=" << bc << ":" << level << "-L" << len << "(" << mem_eff << ")]";
                ++printed;
            }
            else // bitset
            {
                unsigned bc = bm::bit_block_count(blk);

                unsigned zw = 0;
                for (unsigned i = 0; i < bm::set_block_size; ++i) 
                {
                    zw += (blk[i] == 0);
                }

                count += bc;
                tout << " (BIT " << nb << "=" << bc << "[" << zw << "])";
                ++printed;
            }
        }
        if (printed == 10)
        {
            printed = 0;
            printf("\n");
        }
        nb_prev = nb;
    } // for nb
    tout << std::endl << "gap_efficiency=" << total_gap_eff << std::endl;

}

template<class BV>
size_t compute_serialization_size(const BV& bv)
{
    BM_DECLARE_TEMP_BLOCK(tb)
    unsigned char*  buf = 0;
    typename BV::size_type blob_size = 0;
    try
    {
        bm::serializer<BV> bvs(typename BV::allocator_type(), tb);
        //bvs.set_compression_level(4);
        
        typename BV::statistics st;
        bv.calc_stat(&st);
        
        buf = new unsigned char[st.max_serialize_mem];
        blob_size = (unsigned)bvs.serialize(bv, (unsigned char*)buf, st.max_serialize_mem);
    }
    catch (...)
    {
        delete [] buf;
        throw;
    }
    
    delete [] buf;
    return blob_size;
}

#if 0
template<class SV, typename TOut>
void print_svector_xor_stat(TOut& toutconst SV& sv)
{
    BM_DECLARE_TEMP_BLOCK(tb)
    typename SV::size_type sz = sv.size();
    if (!sz)
        return;
    typename SV::size_type nb_max = (sz >>  bm::set_block_shift);

    for (typename SV::size_type nb = 0; nb < nb_max; ++nb)
    {
        tout << "nb = " << nb << std::endl;

        unsigned i0 = unsigned(nb >> bm::set_array_shift);
        unsigned j0 = unsigned(nb &  bm::set_array_mask);

        auto planes = sv.planes();
        for (unsigned i = 0; i < planes; ++i)
        {
            const typename SV::bvector_type* bv = sv.get_plane(i);
            if (!bv)
                continue;
            const typename SV::bvector_type::blocks_manager_type& bman = bv->get_blocks_manager();
            const bm::word_t* block = bman.get_block_ptr(i0, j0);
            if (!IS_VALID_ADDR(block) || BM_IS_GAP(block))
                continue;

            // compute block complexity
            bm::block_waves_xor_descr  x_descr;
            bm::compute_complexity_descr(block, x_descr);
            unsigned gc, bc;
            bm::bit_block_change_bc32(block, &gc, &bc);
            unsigned best_metric, block_metric;
            block_metric = best_metric = gc < bc ? gc : bc;

            bool kb_found = false;
            bm::id64_t d64 = 0;
            for (unsigned k = i + 1; k < planes; ++k)
            {
                const typename SV::bvector_type* bv_x = sv.get_plane(i);
                if (!bv_x)
                    continue;
                const typename SV::bvector_type::blocks_manager_type& bman_x = bv_x->get_blocks_manager();
                const bm::word_t* block_x = bman_x.get_block_ptr(i0, j0);
                if (!IS_VALID_ADDR(block_x) || BM_IS_GAP(block_x))
                    continue;

                // evaluate potential key block as XOR filter
                bm::id64_t kb_d64 =
                    bm::compute_xor_complexity_descr(block, block_x, x_descr);
                if (kb_d64) // candidate XOR filter found
                {
                    bm::bit_block_xor_product(tb, block, block_x, kb_d64);
                    unsigned kb_bc, kb_gc;
                    bm::bit_block_change_bc32(tb, &kb_gc, &kb_bc);
                    if (kb_gc < best_metric && kb_gc < bm::bie_cut_off)
                    {
                        d64 = kb_d64;
                        best_metric = kb_gc;
                        kb_found = true;
                        //*kb_j = j0;
                    }
                    if (kb_bc < best_metric && kb_bc < bm::bie_cut_off)
                    {
                        d64 = kb_d64;
                        best_metric = kb_bc;
                        kb_found = true;
                        //*kb_j = j0;
                    }
                }
            } // for k

            if (kb_found)
            {
                tout << "XOR match " << "metric gain = " << std::endl;
            }
            tout << std::endl;
        } // for i

    } // for nb
}
#endif

template<class SV, typename TOut>
void print_svector_stat(TOut& tout, const SV& svect, bool print_sim = false)
{
    typedef typename SV::bvector_type bvector_type;
    /// Functor to compute jaccard similarity
    /// \internal
    struct Jaccard_Func
    {
        unsigned operator () (distance_metric_descriptor* dmit,
                              distance_metric_descriptor* /*dmit_end*/)
        {
            double d;
            BM_ASSERT(dmit->metric == COUNT_AND);
            typename bvector_type::size_type cnt_and = dmit->result;
            ++dmit;
            BM_ASSERT(dmit->metric == COUNT_OR);
            typename bvector_type::size_type cnt_or = dmit->result;
            if (cnt_and == 0 || cnt_or == 0)
            {
                d = 0.0;
            }
            else
            {
                d = double(cnt_and) / double(cnt_or);
            }
            unsigned res = unsigned(d * 100);
            if (res > 100) res = 100;
            return res;
        }
    };

    typedef  bm::similarity_descriptor<bvector_type, 2, unsigned, unsigned, Jaccard_Func> similarity_descriptor_type;
    typedef bm::similarity_batch<similarity_descriptor_type> similarity_batch_type;
    
    similarity_batch_type sbatch;
    
    bm::build_jaccard_similarity_batch(sbatch, svect);
    
    if (print_sim)
    {
        sbatch.calculate();
        sbatch.sort();
    }

    typename similarity_batch_type::vector_type& sim_vec = sbatch.descr_vect_;
    if (print_sim)
    {
        for (size_t k = 0; k < sim_vec.size(); ++k)
        {
            unsigned sim = sim_vec[k].similarity();
            if (sim > 10)
            {
                const typename SV::bvector_type* bv1 = sim_vec[k].get_first();
                const typename SV::bvector_type* bv2 = sim_vec[k].get_second();

                auto bv_size2 = compute_serialization_size(*bv2);
                
                typename SV::bvector_type bvx(*bv2);
                bvx ^= *bv1;
                
                auto bv_size_x = compute_serialization_size(bvx);
                if (bv_size_x < bv_size2) // true savings
                {
                    size_t diff = bv_size2 - bv_size_x;
                    
                    // compute 10% cut-off
                    size_t sz10p = bv_size2 / 10;
                    if (diff > sz10p)
                    {
                        tout << "["  << sim_vec[k].get_first_idx()
                             << ", " << sim_vec[k].get_second_idx()
                             << "] = "  << sim
                             << " size(" << sim_vec[k].get_second_idx() << ")="
                             << bv_size2
                             << " size(x)=" << bv_size_x
                             << " diff=" << diff
                             << std:: endl;
                    }
                }
            }
        } // for k
    }
    

    typename SV::statistics st;
    svect.calc_stat(&st);
    
    tout << "size = " << svect.size() << std::endl;

    tout << "Bit blocks:       " << st.bit_blocks << std::endl;
    tout << "GAP blocks:       " << st.gap_blocks << std::endl;
    tout << "GAP levels counts:";
    for (unsigned g = 0; g < bm::gap_levels; ++g)
    {
        switch (g)
        {
        case 0: tout << "[ I:  " << st.gap_levels[g] << "] "; break;
        case 1: tout << "[ II: " << st.gap_levels[g] << "] "; break;
        case 2: tout << "[ III:" << st.gap_levels[g] << "] "; break;
        case 3: tout << "[ IV: " << st.gap_levels[g] << "] "; break;
        default:
                tout << "[ " << g << ": " << st.gap_levels[g] << "] "; break;
        }
    } // for
    tout << std::endl;

    tout << "Max serialize mem:" << st.max_serialize_mem << " "
              << (st.max_serialize_mem / (1024 * 1024)) << "MB" << std::endl;
    tout << "Memory used:      " << st.memory_used << " "
              << (st.memory_used / (1024 * 1024))       << "MB" << std::endl;
    
    auto eff_max_element = svect.effective_vector_max();
    size_t std_vect_size = sizeof(typename SV::value_type) * svect.size() * eff_max_element;
    tout << "Projected mem usage for vector<value_type>:"
              << std_vect_size << " "
              << std_vect_size / (1024 * 1024) << "MB"
              << std::endl;
    if (sizeof(typename SV::value_type) > 4 && (eff_max_element == 1))
    {
        tout << "Projected mem usage for vector<long long>:"
                  << sizeof(long long) * svect.size() << std::endl;
    }
    
    tout << "\nplanes:" << std::endl;

    size_t ssize(0), octet_ssize(0);

    typename SV::bvector_type bv_join; // global OR of all planes
    auto planes = svect.get_bmatrix().rows();

    unsigned octet_cnt(0), octet(0);
    for (unsigned i = 0; i < planes; ++i)
    {
        const typename SV::bvector_type* bv_plane = svect.get_slice(i);
        tout << i << "-" << octet_cnt << ":";
        if (bv_plane == 0)
        {
            tout << "NULL\n";
            bool any_else = false;
            for (unsigned j = i+1; j < planes; ++j) // look ahead
            {
                if (svect.get_slice(j))
                {
                    any_else = true;
                    break;
                }
            }
            if (!any_else)
                break;
        }
        else
        {
            bv_join |= *bv_plane;
            auto pssize = bm::print_bvector_stat(tout,*bv_plane);
            ssize += pssize;
            octet_ssize += pssize;
        }
        if (octet_cnt == 7)
        {
            tout << "--------------------" << std::endl;
            tout << "octet N = " << octet <<
                    "  compressed = " << octet_ssize <<
                    " " << octet_ssize/(1024*1024) << "MB" << std::endl;
            octet_cnt = 0; octet_ssize = 0;
            octet++;
            tout << std::endl;
        }
        else
        {
            octet_cnt++;
        }
    } // for i
    tout << "-------------------- END of OCTETS\n";

    const typename SV::bvector_type* bv_null = svect.get_null_bvector();
    if (bv_null)
    {
        tout << "NULL plane:\n";
        ssize += print_bvector_stat(tout,*bv_null);
        typename SV::size_type not_null_cnt = bv_null->count();
        tout << " - Bitcount: " << not_null_cnt << std::endl;

        tout << "Projected mem usage for std::vector<pair<unsigned, value_type> >:"
            << ((sizeof(typename SV::value_type) + sizeof(unsigned)) * not_null_cnt) << " "
            << ((sizeof(typename SV::value_type) + sizeof(unsigned)) * not_null_cnt) / (1024 * 1024) << "MB"
            << std::endl;
    }
    else
    {
        tout << "NO NULL plane:\n";
    }

    tout << " Total serialized size (planes): " << ssize
              << std::endl
              << " " << ssize / (1024 * 1024) << " MB" << std::endl;

    if (svect.size())
    {
        bm::id64_t bv_join_cnt = bv_join.count();
        double fr = double(bv_join_cnt) / double (svect.size());
        tout << "Non-zero elements: " << bv_join_cnt << " "
                  << "ratio=" << fr
                  << std::endl;
        size_t non_zero_mem = size_t(bv_join_cnt) * sizeof(typename SV::value_type);
        tout << "Projected mem usage for non-zero elements: " << non_zero_mem << " "
                  << non_zero_mem / (1024*1024) << " MB"
                  << std::endl;        
    }
}


template<class SV, typename TOut>
void print_str_svector_stat(TOut& tout, const SV& str_svect)
{
    typename SV::octet_freq_matrix_type octet_stat_matr;
    
    str_svect.calc_octet_stat(octet_stat_matr);
    
    for (unsigned i = 0; i < octet_stat_matr.rows(); ++i)
    {
        const typename SV::octet_freq_matrix_type::value_type* row
                                                = octet_stat_matr.row(i);
        bool any = false;
        for (unsigned j = 0; j < octet_stat_matr.cols(); ++j)
        {
            if (row[j]) // letter is present
            {
                any = true;
                break;
            }
        }
        if (!any)
            continue;
    
        tout << i << " : ";
        unsigned cnt = 0;
        for (unsigned j = 0; j < octet_stat_matr.cols(); ++j)
        {
            if (row[j]) // letter is present
            {
                tout << char(j);
                ++cnt;
            }
        } // for j
        if (cnt)
        {
            tout << "\t total= " << cnt;
        }
        else
        {
            tout << " (empty) ";
        }
        tout << std::endl;
    } // for i
}

// Save std::vector
//
template<class VECT>
int save_vector(const VECT& vect, const std::string& fname)
{
    std::ofstream fout(fname.c_str(), std::ios::binary);
    if (!fout.good())
        return -1;
    size_t sz = vect.size();
    fout.write((char*)&sz, sizeof(sz));
    if (!fout.good())
        return -1;
    if (sz)
    {
        fout.write((char*)vect.data(),
            (std::streamsize) (sz*sizeof(typename VECT::value_type)));
        if (!fout.good())
            return -1;
    }
    fout.close();
    return 0;
}

// Save std::vector
//
template<class VECT>
int load_vector(VECT& vect, const std::string& fname)
{
    std::ifstream fin(fname.c_str(), std::ios::in | std::ios::binary);
    if (!fin.good())
        return -1;
    size_t sz;
    fin.read((char*) &sz, sizeof(sz));
    if (!fin.good())
        return -2;
    vect.resize(sz);
    if (sz)
    {
        fin.read((char*)vect.data(), sz*sizeof(typename VECT::value_type));
        if (!fin.good())
            return -1;
    }
    fin.close();
    return 0;
}



// save compressed collection to disk
//
template<class CBC>
int file_save_compressed_collection(const CBC& cbc, const std::string& fname, size_t* blob_size = 0)
{
    bm::compressed_collection_serializer<CBC > cbcs;
    typename CBC::buffer_type sbuf;

    cbcs.serialize(cbc, sbuf);

    std::ofstream fout(fname.c_str(), std::ios::binary);
    if (!fout.good())
    {
        return -1;
    }
    const char* buf = (char*)sbuf.buf();
    fout.write(buf, sbuf.size());
    if (!fout.good())
    {
        return -1;
    }

    fout.close();

    if (blob_size)
    {
        *blob_size = sbuf.size();
    }
    return 0;
}

// load compressed collection from disk
//
template<class CBC>
int file_load_compressed_collection(CBC& cbc, const std::string& fname)
{
    std::vector<unsigned char> buffer;

    // read the input buffer, validate errors
    auto ret = bm::read_dump_file(fname, buffer);
    if (ret != 0)
    {
        return -2;
    }
    if (buffer.size() == 0)
    {
        return -3;
    }
    
    const unsigned char* buf = &buffer[0];
    
    compressed_collection_deserializer<CBC> cbcd;
    cbcd.deserialize(cbc, buf);

    return 0;
}



// save sparse_vector dump to disk
//
template<class SV>
int file_save_svector(const SV& sv, const std::string& fname,
                      size_t* sv_blob_size=0, bool use_xor = true)
{
    BM_ASSERT(!fname.empty());
    
    bm::sparse_vector_serial_layout<SV> sv_lay;

    bm::sparse_vector_serializer<SV> sv_serializer;
    sv_serializer.set_xor_ref(use_xor);

    sv_serializer.serialize(sv, sv_lay);
    std::ofstream fout(fname.c_str(), std::ios::binary);
    if (!fout.good())
    {
        return -1;
    }
    const char* buf = (char*)sv_lay.buf();
    auto sz = sv_lay.size();
    fout.write(buf, std::streamsize(sz));
    if (!fout.good())
    {
        return -1;
    }
    
    fout.close();
    
    if (sv_blob_size)
    {
        *sv_blob_size = sv_lay.size();
    }
    return 0;
}

template<class SV>
int file_load_svector(SV& sv, const std::string& fname)
{
    std::vector<unsigned char> buffer;

    // read the input buffer, validate errors
    auto ret = bm::read_dump_file(fname, buffer);
    if (ret != 0)
    {
        return -2;
    }
    if (buffer.size() == 0)
    {
        return -3;
    }
    
    const unsigned char* buf = &buffer[0];
    BM_DECLARE_TEMP_BLOCK(tb)
    auto res = bm::sparse_vector_deserialize(sv, buf, tb);
    if (res != 0)
    {
        return -4;
    }
    return 0;
}


// compare-check if sparse vector is excatly coresponds to vector
//
// returns 0 - if equal
//         1 - no size match
//         2 - element match fails
template<class SV, class V>
int svector_check(const SV& sv, const V& vect)
{
    if (sv.size() != vect.size())
    {
        return 1;
    }
    for (size_t i = 0; i < vect.size(); ++i)
    {
        unsigned v1 = sv[(unsigned)i];
        unsigned v2 = vect[i];
        if (v1 != v2)
            return 2;
    } // for i
    return 0;
}


template<class SV, class BV>
void convert_bv2sv(SV& sv, const BV& bv)
{
    typename SV::back_insert_iterator bit = sv.get_back_inserter();
    typename BV::enumerator en = bv.first();
    for (; en.valid(); ++en)
    {
        auto v = en.value();
        bit = v;
    }
    bit.flush();
}

#if 0
/**
    Get RSS on
    @internal
 */
size_t getCurrentRSS( )
{
    long rss = 0L;
    FILE* fp = NULL;
    if ( (fp = fopen( "/proc/self/statm", "r" )) == NULL )
        return (size_t)0L;      /* Can't open? */
    if ( fscanf( fp, "%*s%ld", &rss ) != 1 )
    {
        fclose( fp );
        return (size_t)0L;      /* Can't read? */
    }
    fclose( fp );
    return (size_t)rss * (size_t)sysconf( _SC_PAGESIZE);
}
#endif


template<class BV, typename TOut>
void print_bv(TOut& tout, const BV& bv)
{
    tout << bv.count() << ": ";
    typename BV::enumerator en = bv.first();
    for (; en.valid(); ++en)
        tout << *en << ", ";
    tout << std::endl;
}


} // namespace



#ifdef _MSC_VER
#pragma warning( pop )
#endif

#endif
