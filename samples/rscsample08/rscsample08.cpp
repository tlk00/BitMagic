/*
Copyright(c) 2026 Anatoliy Kuznetsov

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy at http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing, software distributed
under the License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR
CONDITIONS OF ANY KIND, either express or implied.
*/

/** @example rscsample08.cpp
    Serialize one rank-select compressed (RSC) sparse vector with four
    C++17 threads. RSC stores assigned values together and uses a bitmap
    to remember their original rows. A set bit means the row has a value.

    BitMagic's XOR (exclusive OR) filter saves space when data repeats. A bit
    plane holds one bit position across the values. When two planes have
    similar data, the filter can refer to one and encode only the bits
    that differ. The example compares the complete RSC record with the same
    values and NULLs serialized as a regular bm::sparse_vector using default
    settings. A second comparison changes only the RSC XOR setting.
    A separate report uses calc_stat() to estimate how much memory each
    optimized vector occupies, including the NULL bitmap and the RSC index.

    Each thread compresses chunks independently. The main thread assembles
    them in order, first in RAM and then from temporary files. Look for the
    byte comparison and round-trip checks at the end of the output.
    The opcode report is for readers curious about which encodings BitMagic
    chose and how much space each used. Applications can omit report().
    @sa bm::sv_serialization_plan
    @sa bm::sv_serialization_assembler
    @sa bm::sv_serialization_patches
*/
/** @file rscsample08.cpp
    @brief Parallel RSC encoding with independent workers and ordered assembly.
*/

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

#include "bm.h"
#include "bmsparsevec.h"
#include "bmsparsevec_compr.h"
#include "bmsparsevec_serial.h"
#include "bmfio.h"
#include "bmserial_profile.h"
#include "bmdbg.h"

namespace fs = std::filesystem;

namespace
{
using Values = bm::sparse_vector<unsigned, bm::bvector<> >;
using RSC = bm::rsc_sparse_vector<unsigned, Values>;
using Plan = bm::sv_serialization_plan<RSC>;
using Buffer = Plan::buffer_type;
using Tasks = std::vector<bm::sv_serialization_chunk>;
using Assembly = bm::sv_serialization_assembler<RSC>;
using Profile = bm::serialization_opcode_profile;
constexpr size_t worker_count = 4;

/// Throw with @p message if @p ok is false, including in release builds.
void check(bool ok, const char* message)
{
    if (!ok)
    {
        throw std::runtime_error(message);
    }
}

/** Populate empty @p source with twelve value planes and occasional changes
    to the pattern of missing rows. Repeat each four-bit value three times
    and occasionally flip one bit in the high four bits to create near matches.
    @return Estimated bytes used by the optimized, synchronized RSC vector.
*/
size_t generate(RSC& source)
{
    std::mt19937 random(2026);
    auto insert = source.get_back_inserter();
    for (unsigned i = 0; i < 40u * 1024 * 1024; ++i)
    {
        const unsigned r = random();
        // Normally 224 assigned rows out of 256. Flip one decision in 256.
        const bool assigned = (i % 256 < 224) != ((r & 255u) == 0);
        if (!assigned)
        {
            insert.add_null();
            continue;
        }
        unsigned value = ((r >> 8) & 15u) * 0x111u;
        if (((r >> 12) & 63u) == 0)
        {
            value ^= 1u << (8 + ((r >> 18) & 3u));
        }
        insert.add(value);
    } // for i
    insert.flush();
    source.optimize();
    source.sync();
    RSC::statistics stat;
    source.calc_stat(&stat);
    check(stat.memory_used < 5'000'000'000ULL, "Source exceeds the 5 GB budget");
    std::cout << source.size() << " rows, " << source.get_null_bvector()->count()
              << " assigned\n";
    return stat.memory_used;
}

/** Enumerate @p plan in wire order. Return descriptors without payloads. */
Tasks enumerate(const Plan& plan)
{
    Tasks tasks;
    bm::sv_serialization_planner<RSC> planner(plan);
    planner.build_plan(std::back_inserter(tasks));
    return tasks;
}

/** Encode @p tasks from immutable @p plan using one serializer per thread.
    Concurrent @p save calls receive distinct task indices and worker-local
    buffers. Consume or swap each buffer before returning. Join on every exit.
*/
template<class Save>
void encode(const Plan& plan, const Tasks& tasks, Save save)
{
    std::array<std::thread, worker_count> threads;
    std::array<std::exception_ptr, worker_count> errors{};
    for (size_t t = 0; t < worker_count; ++t)
    {
        try
        {
            threads[t] = std::thread([&, t]
            {
                try
                {
                    Plan::serializer_type worker;
                    plan.init_worker(worker);
                    Buffer buffer;
                    for (size_t i = t; i < tasks.size(); i += worker_count)
                    {
                        worker.serialize_chunk(plan, tasks[i], buffer);
                        save(i, buffer);
                    } // for i
                }
                catch (...)
                {
                    errors[t] = std::current_exception();
                }
            });
        }
        catch (...) // Thread creation failed.
        {
            errors[t] = std::current_exception();
            break;
        }
    } // for t
    for (auto& thread : threads)
    {
        if (thread.joinable())
        {
            thread.join();
        }
    } // for thread
    for (const auto& error : errors)
    {
        if (error)
        {
            std::rethrow_exception(error);
        }
    } // for error
}

/** Calculate the exact record size and payload positions using only @p lengths.
    @param plan Prepared source. @param tasks Ordered fragments.
    @param patches Empty destination for headers, digest, table and fixes.
    @return Record-relative position of every fragment in task order.
*/
std::vector<size_t> layout(const Plan& plan, const Tasks& tasks,
                           const std::vector<size_t>& lengths,
                           bm::sv_serialization_patches<RSC>& patches)
{
    Assembly join(plan);
    std::vector<size_t> offsets(tasks.size());
    check(join.begin(patches), "Cannot begin layout");
    for (size_t i = 0; i < tasks.size(); ++i)
    {
        check(join.append_length(patches, tasks[i], lengths[i], &offsets[i]),
              "Invalid fragment length or order");
    } // for i
    check(join.finalize(patches), "Incomplete layout");
    return offsets;
}

/** Return the actual size without XOR, including framing. Discard each payload
    after measuring it. @param plan Prepared with XOR disabled.
*/
size_t measure(const Plan& plan)
{
    const Tasks tasks = enumerate(plan);
    std::vector<size_t> lengths(tasks.size());
    encode(plan, tasks, [&](size_t i, const Buffer& bytes) { lengths[i] = bytes.size(); });
    bm::sv_serialization_patches<RSC> patches;
    layout(plan, tasks, lengths, patches);
    return patches.size();
}

/** Save @p bytes to a new binary file at @p path, checking close errors. */
void write_file(const fs::path& path, const Buffer& bytes)
{
    std::ofstream file(path, std::ios::binary);
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.write(reinterpret_cast<const char*>(bytes.data()), std::streamsize(bytes.size()));
    file.close();
}

/** Inspect the complete serialized vector @p blob after all threads join.
    An opcode tells the reader how to decode a piece of data. This optional
    diagnostic totals the counts and bytes for each encoding. @p null_row
    identifies the bitmap of assigned rows, compressed at level 10.
*/
void report(const Buffer& blob, unsigned null_row)
{
    Profile values, presence, digest;
    const auto total = bm::profile_sparse_vector<RSC>(blob.data(), blob.size(),
        [&](std::optional<unsigned> row, size_t, const Profile& part)
        {
            if (!row)
            {
                digest.add(part);
            }
            else if (*row == null_row)
            {
                presence.add(part);
            }
            else
            {
                values.add(part);
            }
        });
    check(total.reconciles() && values.blobs == 12 && presence.blobs == 1 &&
          digest.blobs == 1 && values.bytes + presence.bytes + digest.bytes +
          total.container_bytes == blob.size(), "Incomplete opcode accounting");
    const auto copies = values.opcode[bm::set_block_ref_eq].count;
    check(copies != 0, "Expected exact XOR references");
    std::cout << "Value planes (L8) " << values.bytes << " bytes, NULL (L10) "
              << presence.bytes << ", digest " << digest.bytes
              << ", container " << total.container_bytes << '\n'
              << "Exact block references (opcode 35, set_block_ref_eq) " << copies << '\n';
    bm::print_serialization_opcode_profile(std::cout, total);
}

/** Encode @p tasks from @p plan in RAM. Place payloads, apply metadata patches
    and write @p path. @p null_row selects the NULL profile. Return file size.
*/
size_t assemble_ram(const Plan& plan, const Tasks& tasks, unsigned null_row,
                    const fs::path& path)
{
    std::vector<Buffer> parts(tasks.size());
    std::vector<size_t> lengths(tasks.size());
    encode(plan, tasks, [&](size_t i, Buffer& bytes)
    {
        lengths[i] = bytes.size();
        parts[i].swap(bytes);
    });
    bm::sv_serialization_patches<RSC> patches;
    const auto offsets = layout(plan, tasks, lengths, patches);
    Buffer blob;
    blob.resize(patches.size(), false);
    for (size_t i = 0; i < tasks.size(); ++i)
    {
        std::memcpy(blob.data() + offsets[i], parts[i].data(), lengths[i]);
    } // for i
    bm::sv_serialization_buffer<RSC> out(blob);
    check(patches.apply(out), "Cannot apply RAM patches");
    write_file(path, blob);
    report(blob, null_row);
    return blob.size();
}

/** Encode @p tasks from @p plan again, each into a separate temporary file.
    Merge in plan order into @p path, retaining one input fragment at a time.
*/
void assemble_disk(const Plan& plan, const Tasks& tasks, const fs::path& path)
{
    std::vector<fs::path> parts;
    for (const auto& task : tasks)
    {
        parts.push_back(path.parent_path() / (std::to_string(task.ordinal) + ".part"));
    } // for task
    encode(plan, tasks, [&](size_t i, const Buffer& bytes) { write_file(parts[i], bytes); });

    std::ofstream file(path, std::ios::binary);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    bm::streams_encoder out(file);
    Assembly join(plan);
    check(join.begin(out), "Cannot begin disk assembly");
    Buffer bytes;
    for (size_t i = 0; i < parts.size(); ++i)
    {
        const auto length = fs::file_size(parts[i]);
        check(length && length <= tasks[i].max_serialize_mem(), "Invalid part file");
        bytes.resize(size_t(length), false);
        std::ifstream part(parts[i], std::ios::binary);
        part.exceptions(std::ios::failbit | std::ios::badbit);
        part.read(reinterpret_cast<char*>(bytes.data()), std::streamsize(length));
        part.close();
        check(join.append(out, tasks[i], bytes), "Cannot append part file");
        fs::remove(parts[i]);
    } // for i
    check(join.finalize(out) && out.finish(), "Cannot finalize disk record");
    file.close();
}

/** Return true if files @p a and @p b contain identical bytes.
    Binary mode preserves every byte on Windows. I/O failures throw.
*/
bool files_equal(const fs::path& a, const fs::path& b)
{
    auto remaining = fs::file_size(a);
    if (remaining != fs::file_size(b))
    {
        return false;
    }
    std::ifstream left(a, std::ios::binary), right(b, std::ios::binary);
    left.exceptions(std::ios::failbit | std::ios::badbit);
    right.exceptions(std::ios::failbit | std::ios::badbit);
    std::vector<char> x(65536), y(65536);
    while (remaining)
    {
        const size_t n = size_t((std::min)(remaining, std::uintmax_t(x.size())));
        left.read(x.data(), std::streamsize(n));
        right.read(y.data(), std::streamsize(n));
        if (std::memcmp(x.data(), y.data(), n))
        {
            return false;
        }
        remaining -= n;
    } // while remaining
    return true;
}

/** Restore @p path and check values, size and NULL bitmap against @p source. */
void verify(const fs::path& path, const RSC& source)
{
    std::ifstream input(path, std::ios::binary);
    bm::streams_sparse_vector_deserializer<RSC> reader;
    RSC restored;
    check(reader.deserialize(restored, input) &&
          std::uintmax_t(input.tellg()) == fs::file_size(path),
          "Incomplete RSC decode");
    restored.sync();
    check(restored.size() == source.size() && restored.equal(source) &&
          *restored.get_null_bvector() == *source.get_null_bvector(), "RSC mismatch");
    std::cout << "Round trip passed, including the NULL bitmap.\n";
}

/** Expand the synchronized RSC vector @p source into a nullable sparse vector.
    Compare its optimized memory use with @p rsc_memory bytes from generate().
    Serialize it with default settings and compare the complete record with
    the RSC byte counts @p without_xor and @p with_xor. Release the temporary
    vector and record on return.
*/
void compare_sizes(const RSC& source, size_t rsc_memory,
                   size_t without_xor, size_t with_xor)
{
    Values sv(bm::use_null);
    source.load_to(sv);
    sv.optimize();
    check(sv.size() == source.size() &&
          *sv.get_null_bvector() == *source.get_null_bvector() &&
          std::equal(sv.begin(), sv.end(), source.begin()),
          "Default sparse_vector input differs from the RSC source");

    Values::statistics stat;
    sv.calc_stat(&stat);
    std::cout << "\nEstimated vector memory from calc_stat(), including the NULL bitmap\n"
              << "  sparse_vector " << stat.memory_used << " bytes\n"
              << "  RSC (including the row index) " << rsc_memory << " bytes\n"
              << std::fixed << std::setprecision(2)
              << "Memory reduction from sparse_vector to RSC "
              << 100.0 * (1.0 - double(rsc_memory) / double(stat.memory_used))
              << "%\n";

    bm::sparse_vector_serializer<Values> defaults;
    bm::sparse_vector_serial_layout<Values> layout;
    defaults.serialize(sv, layout);
    const size_t baseline = layout.size();

    std::cout << "\nSerialized sizes for the same rows, including the NULL bitmap\n"
              << "  sparse_vector (defaults, L" << defaults.get_compression_level()
              << " values, L" << defaults.get_null_compression_level()
              << " NULL, XOR " << (defaults.is_xor_ref() ? "on" : "off")
              << ") " << baseline << " bytes\n"
              << "  RSC (L8 values, L10 NULL, XOR off) " << without_xor << " bytes\n"
              << "  RSC (L8 values, L10 NULL, XOR on)  " << with_xor << " bytes\n"
              << "Reduction from default sparse_vector to RSC with XOR "
              << 100.0 * (1.0 - double(with_xor) / double(baseline)) << "%\n"
              << "Reduction from RSC without XOR to RSC with XOR "
              << 100.0 * (1.0 - double(with_xor) / double(without_xor)) << "%\n";
}

/** Compare memory and serialized sizes and verify both RSC files in the new @p dir. */
void run(const fs::path& dir)
{
    RSC source;
    const size_t rsc_memory = generate(source);
    Plan::serializer_type settings;
    settings.set_compression_level(8);
    settings.set_null_compression_level(10);
    settings.set_xor_ref(false);
    const size_t without_xor = measure(Plan(source, settings));

    settings.set_xor_ref(true);
    const Plan plan(source, settings);
    const Tasks tasks = enumerate(plan);
    std::cout << tasks.size() << " chunks, " << worker_count << " workers\n";
    const auto ram = dir / "ram.bm";
    const auto disk = dir / "disk.bm";
    const unsigned null_row = unsigned(source.get_bmatrix().get_null_idx());
    const size_t with_xor = assemble_ram(plan, tasks, null_row, ram);
    compare_sizes(source, rsc_memory, without_xor, with_xor);
    assemble_disk(plan, tasks, disk);
    check(files_equal(ram, disk), "File contents differ");
    std::cout << ram.filename() << " and " << disk.filename() << " match byte for byte.\n";
    verify(disk, source);
}
} // namespace

/** Run in temporary storage by default. Pass a new directory as @p argv[1]
    to keep both final files. @p argc includes the program name.
    Return zero on success and one on any failure.
*/
int main(int argc, char** argv)
{
    try
    {
        check(argc <= 2, "Usage: rscsample08 [new-output-directory]");
        const bool keep = argc == 2;
        const fs::path dir = keep ? fs::path(argv[1]) : fs::temp_directory_path() /
            ("rscsample08-" + std::to_string(std::random_device{}()));
        check(fs::create_directory(dir), "Choose a new output directory");
        try
        {
            run(dir);
        }
        catch (...)
        {
            std::error_code ec;
            fs::remove_all(dir, ec);
            throw;
        }
        if (keep)
        {
            std::cout << "Files saved in " << dir << '\n';
        }
        else
        {
            fs::remove_all(dir);
        }
        return 0;
    }
    catch (const std::exception& ex)
    {
        std::cerr << ex.what() << '\n';
        return 1;
    }
}
