#ifndef BM_TEST_SPARSE_SERIAL_CHUNKS_H
#define BM_TEST_SPARSE_SERIAL_CHUNKS_H

/** @file sparse_serial_chunk_tests.h
    Sequential sparse-vector fragment and framing checks shared by both
    address models. Run in RAM under -svser and on disk under -svfileser.
*/
#include <array>
#include <fstream>
#include <iterator>
#include <optional>
#include <random>
#include <string>
#include <vector>
#include "sparse_serial_levels_tests.h"
#include "serialization_chunk_tests.h"

namespace sparse_chunk_test
{

using Task = bm::sv_serialization_chunk;

/** Exercise ordinary, externally transferred and length-only assembly together.
    @param plan Prepared vector. @param out Borrowed channel at any position.
    @param expected Optional destination for a second enumeration after reset.
    @return Number of submitted tasks.
*/
template<class SV, class OUT>
size_t Assemble(const bm::sv_serialization_plan<SV>& plan, OUT& out,
                std::vector<Task>* expected = nullptr)
{
    using Plan = bm::sv_serialization_plan<SV>;
    using Buffer = typename Plan::buffer_type;
    using Join = bm::sv_serialization_assembler<SV>;
    bm::sv_serialization_planner<SV> cursor(plan);
    std::array<Task, 3> tasks;
    std::array<Buffer, 3> buffers;
    typename Plan::serializer_type worker;
    plan.init_worker(worker);
    Join direct(plan), layout(plan);
    bm::sv_serialization_patches<SV> patches;
    Buffer placed;
    bm::sv_serialization_buffer<SV> ram(placed);
    const size_t start = out.size();
    assert(direct.begin(out) && layout.begin(patches));
    assert(!cursor.build_plan(tasks.begin(), 0));
    size_t ordinal = 0;
    while (size_t count = cursor.build_plan(tasks.begin(), tasks.size()))
    {
        // Reverse completion order within each batch, including plane changes.
        for (size_t i = count; i; --i)
        {
            worker.serialize_chunk(plan, tasks[i - 1], buffers[i - 1]);
        } // for i
        for (size_t i = 0; i < count; ++i, ++ordinal)
        {
            const Task& task = tasks[i];
            const Buffer& bytes = buffers[i];
            assert(task.ordinal == ordinal);
            assert(bytes.size() && bytes.size() <= task.max_serialize_mem());
            size_t offset = 0;
            assert(layout.append_length(patches, task, bytes.size(), &offset));
            assert(out.size() - start == offset);
            placed.resize(offset + bytes.size());
            std::memcpy(placed.data() + offset, bytes.data(), bytes.size());
            if (i == 1)
            {
                assert(direct.begin_chunk(out, task));
                const size_t split = bytes.size() / 2;
                assert(out.write(bytes.data(), split));
                assert(out.write(bytes.data() + split, bytes.size() - split));
                assert(direct.end_chunk(out, task, bytes.size()));
            }
            else
            {
                assert(direct.append(out, task, bytes));
            }
            buffers[i].resize(0);
        } // for i
    } // while count
    assert(direct.finalize(out) && layout.finalize(patches));
    const size_t size = out.size() - start;
    assert(size == patches.size());
    assert(!patches.apply(ram)); // missing the final metadata region
    placed.resize(size);
    assert(patches.apply(ram));
    // Append a second copy via deferred metadata writes at a non-zero origin.
    const size_t second = out.size();
    assert(out.write(placed.data(), size));
    assert(patches.apply(out, second));
    assert(out.size() == second + size);
    assert(!direct.finalize(out));
    cursor.reset();
    if (expected)
    {
        assert(cursor.build_plan(std::back_inserter(*expected)) == ordinal);
    }
    return ordinal;
}

/** Check a finalized record in RAM, including indexed access.
    @param source Expected values. @param bytes Record after the prefix.
    @param size Exact byte length of one assembled record.
    @param input Optional positioned disk stream for index and value comparisons.
*/
template<class SV>
void Read(const SV& source, const unsigned char* bytes, size_t size, std::istream* input)
{
    using Codecs = sparse_serial_test::Codecs<SV>;
    using Reader = typename Codecs::reader;
    using Index = typename Reader::deserialization_index_type;
    using BV = typename SV::bvector_type;
    Reader reader;
    SV restored(source.get_null_support());
    reader.deserialize(restored, bytes);
    sparse_serial_test::Sync(restored);
    sparse_serial_test::Compare(source, restored);
    Index index;
    reader.construct_deserialization_index(index, bytes);
    if constexpr (bm::is_rsc_sparse_vector<SV>::value)
    {
        // Compare add_blob() accumulation with separately collected plane
        // profiles, including the digest. Charge the outer framing once.
        const auto direct = bm::profile_sparse_vector<SV>(bytes, size);
        bm::serialization_opcode_profile values, metadata;
        const unsigned null_row = unsigned(source.get_bmatrix().get_null_idx());
        const auto observed = bm::profile_sparse_vector<SV>(bytes, size,
            [&](std::optional<unsigned> row, size_t, const bm::serialization_opcode_profile& part)
            {
                assert(part.blobs == 1 && part.reconciles());
                if (row)
                {
                    assert(part.bytes == index.plane_serialized_size(*row));
                }
                if (!row || *row == null_row)
                {
                    metadata.add(part);
                }
                else
                {
                    values.add(part);
                }
            });
        assert(metadata.blobs == 2 && values.blobs);
        metadata.bytes += observed.container_bytes;
        metadata.container_bytes = observed.container_bytes;
        values.add(metadata);
        serialization_chunk_test::CheckProfileTotals(direct, values);
        serialization_chunk_test::CheckProfileTotals(direct, observed);
    }
    if (input)
    {
        typename Codecs::stream_reader stream;
        const auto start = input->tellg();
        Index other;
        assert(stream.construct_deserialization_index(other, *input));
        assert(other.equal(index));
        input->seekg(start);
        assert(stream.deserialize(restored, *input));
        sparse_serial_test::Sync(restored);
        sparse_serial_test::Compare(source, restored);
    }
    if (!source.size())
    {
        return;
    }
    BV mask;
    mask.set(0);
    mask.set(source.size() - 1);
    const auto last = source.size() - 1;
    const auto first = last > 65538 ? last - 65538 : 0;
    mask.set(first);
    SV expected(source.get_null_support());
    Reader indexed;
    indexed.set_deserialization_index(&index);
    indexed.set_deserialization_index_use(true);
    reader.deserialize(expected, bytes, mask);
    indexed.deserialize(restored, bytes, mask);
    sparse_serial_test::Sync(expected);
    sparse_serial_test::Sync(restored);
    sparse_serial_test::Compare(expected, restored, &mask);
    reader.deserialize_range(expected, bytes, first, last);
    indexed.deserialize_range(restored, bytes, first, last);
    sparse_serial_test::Sync(expected);
    sparse_serial_test::Sync(restored);
    sparse_serial_test::Compare(expected, restored);
}

/** Exercise @p source in memory and, when @p path is provided, on disk.
    @param level Main preset. @param refs Enable internal XOR.
*/
template<class SV>
void Check(SV& source, const char* path, unsigned level = 8, bool refs = true)
{
    using Plan = bm::sv_serialization_plan<SV>;
    sparse_serial_test::Sync(source);
    typename Plan::serializer_type writer;
    writer.set_compression_level(level);
    writer.set_null_compression_level(10);
    writer.set_bookmarks(level == 6, 4);
    writer.set_xor_ref(refs);
    Plan plan(source, writer);
    writer.set_compression_level(0);
    writer.set_xor_ref(!refs);
    typename Plan::buffer_type bytes;
    bm::sv_serialization_buffer<SV> out(bytes);
    const unsigned char prefix[] = {3, 4, 5, 6};
    assert(out.write(prefix, sizeof(prefix)));
    std::vector<Task> tasks;
    const size_t count = Assemble(plan, out, &tasks);
    const size_t length = (bytes.size() - sizeof(prefix)) / 2;
    assert(length && count == tasks.size());
    const auto* data = bytes.data() + sizeof(prefix);
    assert(!std::memcmp(prefix, bytes.data(), sizeof(prefix)));
    assert(!std::memcmp(data, data + length, length));
    if (path)
    {
        std::fstream disk(path, std::ios::binary | std::ios::in | std::ios::out | std::ios::trunc);
        disk.write("start", 5);
        bm::streams_encoder channel(disk);
        assert(channel.write(prefix, sizeof(prefix)));
        assert(Assemble(plan, channel) == count && channel.finish());
        assert(channel.size() == bytes.size());
        disk.write("end", 3);
        disk.seekg(5);
        std::vector<char> actual(bytes.size());
        disk.read(actual.data(), std::streamsize(bytes.size()));
        assert(disk && !std::memcmp(actual.data(), bytes.data(), bytes.size()));
        assert(disk.get() == 'e');
        disk.seekg(5 + sizeof(prefix));
        Read(source, data, length, &disk);
        assert(size_t(disk.tellg()) == 5 + sizeof(prefix) + length);
    }
    else
    {
        Read(source, data, length, nullptr);
    }
}

/** Verify ownership of a shared presence plane and an explicit RSC substitute.
    @param path Optional disk destination for the transformed record.
*/
template<class BV>
void CheckNull(const char* path)
{
    using SV = bm::sparse_vector<unsigned, BV>;
    using RSC = bm::rsc_sparse_vector<unsigned, SV>;
    using Buffer = typename bm::serializer<BV>::buffer;
    SV master(bm::use_null), follower(bm::use_null);
    const unsigned span = bm::set_sub_total_bits;
    for (unsigned i : {1u, 65536u, span + 1, 4 * span + 9})
    {
        master.set(i, 1);
        follower.set(i, 1);
    } // for i
    follower.attach_null_bvector(master);
    const unsigned row = unsigned(master.get_bmatrix().get_null_idx());
    bm::sparse_vector_serializer<SV> settings;
    settings.set_compression_level(6);
    settings.set_null_compression_level(10);
    settings.set_xor_ref(true);
    for (bool include : {false, true})
    {
        settings.set_serialize_external_null(include);
        bm::sv_serialization_plan<SV> plan(follower, settings);
        Buffer bytes;
        bm::sv_serialization_buffer<SV> out(bytes);
        std::vector<Task> tasks;
        Assemble(plan, out, &tasks);
        assert(!tasks.empty() && (tasks.back().plane == row) == include);
        bm::sparse_vector_deserializer<SV> reader;
        typename bm::sparse_vector_deserializer<SV>::deserialization_index_type index;
        reader.construct_deserialization_index(index, bytes.data());
        assert(bool(index.plane_offset(row)) == include);
        SV restored(bm::use_null);
        if (!include)
        {
            restored.attach_null_bvector(master);
        }
        reader.deserialize(restored, bytes.data());
        sparse_serial_test::Compare(follower, restored);
        assert((restored.get_null_bvector() == master.get_null_bvector()) == !include);
    } // for include

    // External references are borrowed. The donor is later than both rows.
    BV donor(*master.get_null_bvector());
    bm::bv_ref_vector<BV> refs;
    refs.add_sparse_vector(master);
    refs.add(&donor, 100);
    bm::xor_sim_model<BV> model;
    settings.set_xor_ref(&refs);
    settings.compute_sim_model(model, refs, bm::xor_sim_params());
    settings.set_sim_model(&model);
    bm::sv_serialization_plan<SV> external(master, settings);
    Buffer bytes;
    bm::sv_serialization_buffer<SV> out(bytes);
    Assemble(external, out);
    SV restored(bm::use_null);
    bm::sparse_vector_deserializer<SV> reader;
    bm::bv_ref_vector<BV> targets;
    reader.deserialize_structure(restored, bytes.data());
    targets.add_sparse_vector(restored);
    targets.add(&donor, 100);
    reader.set_xor_ref(&targets);
    reader.deserialize(restored, bytes.data(), false);
    sparse_serial_test::Compare(master, restored);

    RSC ranks;
    ranks.push_back(0, 1);
    ranks.resize(master.size());
    ranks.sync();
    bm::sparse_vector_serializer<RSC> rank_writer;
    rank_writer.set_compression_level(6);
    rank_writer.set_null_compression_level(10);
    rank_writer.set_xor_ref(true);
    bm::sv_serialization_plan<RSC> plan(ranks, rank_writer, &donor);
    Buffer wire;
    bm::sv_serialization_buffer<RSC> memory(wire);
    Assemble(plan, memory);
    bm::sparse_vector_deserializer<RSC> rank_indexer;
    bm::sparse_vector_deserialization_index<BV> index;
    rank_indexer.construct_deserialization_index(index, wire.data());
    const size_t offset = index.plane_offset(row);
    assert(offset && !(wire.data()[offset] & bm::BM_HM_HXOR));
    bm::serializer<BV> independent;
    independent.set_compression_level(10);
    const auto expected = serialization_chunk_test::Concatenate(donor, independent);
    assert(index.digest_offset() - offset == expected.size());
    assert(!std::memcmp(wire.data() + offset, expected.data(), expected.size()));
    std::fstream disk;
    std::stringstream ram;
    if (path)
    {
        disk.open(path, std::ios::in | std::ios::out | std::ios::binary | std::ios::trunc);
    }
    std::iostream& stream = path ? static_cast<std::iostream&>(disk) :
                                   static_cast<std::iostream&>(ram);
    bm::streams_encoder channel(stream);
    Assemble(plan, channel);
    assert(channel.finish());
    stream.seekg(0);
    bm::streams_sparse_vector_deserializer<RSC> decoder;
    RSC decoded;
    auto inverse = [&](BV& bits, bm::id64_t, bm::id64_t)
    {
        assert(bits == donor);
        bits = *ranks.get_null_bvector();
    };
    assert(decoder.deserialize_with_null(decoded, stream, inverse));
    sparse_serial_test::Compare(ranks, decoded);
}

/** Check protocol errors, synthetic wide offsets and write/patch failures. */
template<class BV>
void CheckProtocol()
{
    using SV = bm::sparse_vector<unsigned, BV>;
    using Join = bm::sv_serialization_assembler<SV>;
    using Patches = bm::sv_serialization_patches<SV>;
    SV source;
    source.set(1, 1);
    source.set(2 * bm::set_sub_total_bits, 1);
    bm::sparse_vector_serializer<SV> settings;
    bm::sv_serialization_plan<SV> plan(source, settings);
    bm::sv_serialization_planner<SV> cursor(plan);
    std::vector<Task> tasks;
    assert(cursor.build_plan(std::back_inserter(tasks)) == 3);
    Patches out;
    Join early(plan), order(plan), duplicate(plan), bad_size(plan);
    assert(early.begin(out) && !early.finalize(out));
    assert(order.begin(out) && !order.append_length(out, tasks[1], 1));
    assert(duplicate.begin(out) && duplicate.append_length(out, tasks[0], 8));
    assert(!duplicate.append_length(out, tasks[0], 8));
    assert(bad_size.begin(out) && bad_size.begin_chunk(out, tasks[0]));
    assert(out.skip(3) && !bad_size.end_chunk(out, tasks[0], 4));
    Join zero(plan), beyond(plan);
    assert(zero.begin(out) && !zero.append_length(out, tasks[0], 0));
    assert(beyond.begin(out) && !beyond.append_length(out, tasks[0],
                                                     tasks[0].max_serialize_mem() + 1));
    // Inject failures in the channel without relying on physical disk errors.
    struct Reject : Patches
    {
        bool reject_write = false; ///< Fail the next append.
        /// Reject a pending write or forward the bytes.
        bool write(const unsigned char* data, size_t n)
            { return !reject_write && Patches::write(data, n); }
        /// Reject all backward writes.
        bool patch(size_t, const unsigned char*, size_t) { return false; }
    } failure;
    Join write(plan), patch(plan);
    assert(write.begin(failure));
    failure.reject_write = true;
    typename bm::serializer<BV>::buffer payload;
    payload.resize(8);
    assert(!write.append(failure, tasks[0], payload));
    failure.reject_write = false;
    assert(!write.begin(failure));
    assert(patch.begin(failure));
    for (const auto& task : tasks)
    {
        assert(patch.append_length(failure, task, 8));
    } // for task
    assert(!patch.finalize(failure));
    // A wide table is possible even for a 32-bit bvector address model.
    unsigned char table[128];
    std::vector<unsigned> scratch;
    for (bool wide : {false, true})
    {
        const bm::id64_t hi = bm::id64_t(bm::id_max32) + unsigned(wide);
        const std::vector<bm::id64_t> offsets{41, 81, 107, hi};
        bm::encoder enc(table, sizeof(table));
        bm::sv_serial_framing::offsets(enc, offsets, scratch);
        bm::decoder dec(table);
        assert(dec.get_8() == (wide ? '6' : '3'));
        if (wide)
        {
            for (auto pos : offsets)
            {
                assert(dec.get_64() == pos);
            } // for pos
        }
        else
        {
            assert(dec.get_32() == offsets.front() && dec.get_32() == hi);
        }
    } // for wide
}

/** Exercise every matrix family at sparse, widely spaced positions.
    @param path Temporary file or null for RAM only. @param pedantic Sweep levels.
*/
template<class BV>
void Run(const char* path, bool pedantic)
{
    using U = bm::sparse_vector<unsigned, BV>;
    using I = bm::sparse_vector<int, BV>;
    using R = bm::rsc_sparse_vector<unsigned, U>;
    using RI = bm::rsc_sparse_vector<int, I>;
    using S = bm::str_sparse_vector<char, BV, 32>;
    using F = bm::sparse_vector_float<U>;
    using RF = bm::sparse_vector_float<R>;
    using size_type = typename BV::size_type;
    std::cout << "Sparse chunks " << (path ? "disk" : "RAM") << std::endl;
    const size_type span = bm::set_sub_total_bits;
    const size_type base = sizeof(size_type) == 8 ? size_type(1ull << 32) : 0;
    U empty, nulls(bm::use_null);
    Check(empty, path);
    nulls.resize(131073);
    Check(nulls, path);
    // Two homogeneous runs separated by a partially populated region.
    U runs;
    runs.set(0, 1);
    runs.set(8 * span + 123, 1);
    BV* bits = runs.get_bmatrix().get_row(0);
    bits->set_range(span - 11, 4 * span + 19);
    bits->optimize();
    {
        bm::sparse_vector_serializer<U> settings;
        settings.set_xor_ref(false);
        bm::sv_serialization_plan<U> plan(runs, settings);
        bm::sv_serialization_planner<U> cursor(plan);
        Task task;
        bool zero = false, full = false;
        using kind = bm::bv_serialization_chunk::chunk_type;
        while (cursor.next(task))
        {
            zero |= task.bv_chunk.type == kind::zero_run && task.bv_chunk.sb_count >= 2;
            full |= task.bv_chunk.type == kind::full_run && task.bv_chunk.sb_count >= 2;
        } // while cursor
        assert(zero && full);
    }
    Check(runs, path, 8, false);
    F empty_float(bm::use_null);
    Check(empty_float, path);
    U u(bm::use_null);
    I v(bm::use_null);
    F floats(bm::use_null);
    RF ranks;
    const unsigned patterns[] = {0, 0x80000000u, 1, 0x3f800000u, 0xff800000u, 0x7fc12345u};
    for (unsigned i = 0; i < 72; ++i)
    {
        const auto pos = base + (i / 24) * 3 * span + 65525 + (i % 24);
        u.set(pos, (i * 2654435761u) ^ i);
        v.set(pos, (i & 1) ? -int(i) : int(i));
        float f;
        std::memcpy(&f, &patterns[i % 6], sizeof(f));
        floats.set(pos, f);
        ranks.set(pos, f);
    } // for i
    u.resize(u.size() + 11);
    R r;
    r.load_from(u);
    RI ri;
    ri.load_from(v);
    for (unsigned level = 0; level <= bm::set_compression_max; ++level)
    {
        if (pedantic || level == 0 || level == 6 || level == 8 || level == 10)
        {
            Check(u, path, level, (level & 1) || level == 8);
        }
    } // for level
    Check(v, path);
    Check(r, path);
    Check(ri, path);
    Check(floats, path);
    Check(ranks, path);
    bm::sparse_vector<unsigned long long, BV> wide(bm::use_null);
    wide.set(base + 123, 1ull << 63);
    wide.set(base + span, ~0ull);
    Check(wide, path);
    S strings(bm::use_null);
    strings.set(0, "alpha");
    strings.set(span + 1, "alphabet");
    strings.set(4 * span + 37, "beta");
    Check(strings, path);
    S remapped(bm::use_null);
    remapped.set(1, "alphabet");
    remapped.set(131073, "beta");
    remapped.remap();
    Check(remapped, path);
    CheckNull<BV>(path);
    CheckProtocol<BV>();
    std::cout << "Sparse chunk assembly OK" << std::endl;
}

} // namespace sparse_chunk_test

#endif
