/*
Copyright(c) 2026 Anatoliy Kuznetsov

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy at http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing, software distributed
under the License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR
CONDITIONS OF ANY KIND, either express or implied.
*/

/** \example sample29.cpp
    Serialize one immutable bit-vector in three threads at compression level 8.

    Each worker writes one chunk. The current reader cannot deserialize
    individual chunks. Append all three files in plan order before reading
    the resulting bit-vector with the ordinary stream reader.
    \sa bm::bv_serialization_planner
    \sa bm::serializer::set_chunk
    \sa bm::streams_deserializer
    \sa \ref sample27.cpp "Buffered file I/O and indexed gather"
*/
/** \file sample29.cpp
    \brief Parallel serialization of one bit-vector into three temporary files.
*/

#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>

#include "bm.h"
#include "bmserial.h"
#include "bmfio.h"

namespace fs = std::filesystem;

namespace
{
constexpr std::size_t worker_count = 3;
using bvector_type = bm::bvector<>;
using plan_type = std::array<bm::bv_serialization_chunk, worker_count>;
using file_list = std::array<fs::path, worker_count>;

/** Set random bits in an empty @p bv, increasing the density in each third.
    Freeze the vector so all workers can read it safely.
*/
void generate_vector(bvector_type& bv)
{
    constexpr unsigned positions = 48 * 1024 * 1024;
    constexpr unsigned third = positions / 3;
    std::mt19937 random(2026);
    bv.resize(positions);
    for (unsigned region = 0; region < 3; ++region)
    {
        const unsigned base = region * third;
        for (unsigned i = 0; i < (region + 1) * 32768; ++i)
        {
            bv.set(base + unsigned(random() % third));
        } // for i
    } // for region
    bv.optimize();
    bv.freeze();
}

/** Write @p chunk of the shared @p bv to its own binary file @p path.
    Each invocation owns its serializer, scratch buffers and output channel.
*/
void write_chunk(const bvector_type& bv, const bm::bv_serialization_chunk& chunk,
                 const fs::path& path)
{
    bm::serializer<bvector_type> writer;
    writer.set_compression_level(8);
    writer.set_chunk(chunk);

    std::ofstream file(path, std::ios::binary);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    bm::streams_encoder output(file);
    if (!writer.serialize_and_finish(bv, output))
    {
        throw std::runtime_error("Cannot serialize " + path.string());
    }
    file.close();
}

/** Run one thread per chunk in @p plan. The caller keeps @p bv and
    @p files alive until all threads join. Propagate failures after joining.
*/
void write_chunks(const bvector_type& bv, const plan_type& plan, const file_list& files)
{
    std::array<std::thread, worker_count> workers;
    std::array<std::exception_ptr, worker_count> errors;
    for (std::size_t i = 0; i < workers.size(); ++i)
    {
        try
        {
            workers[i] = std::thread([&, i]
            {
                try
                {
                    write_chunk(bv, plan[i], files[i]);
                }
                catch (...)
                {
                    errors[i] = std::current_exception();
                }
            });
        }
        catch (...) // Thread creation failed. Join the workers already started.
        {
            errors[i] = std::current_exception();
            break;
        }
    } // for i
    for (auto& worker : workers)
    {
        if (worker.joinable())
        {
            worker.join();
        }
    } // for worker
    for (const auto& error : errors)
    {
        if (error)
        {
            std::rethrow_exception(error);
        }
    } // for error
}

/** Append the remaining @p files to the first in plan order. Check the
    combined length before deleting the two files that were copied.
*/
void concatenate(const file_list& files)
{
    std::uintmax_t total = 0;
    for (const auto& path : files)
    {
        const auto bytes = fs::file_size(path);
        std::cout << path.filename() << " holds " << bytes << " bytes\n";
        total += bytes;
    } // for path

    std::ofstream combined(files[0], std::ios::binary | std::ios::app);
    combined.exceptions(std::ios::failbit | std::ios::badbit);
    for (std::size_t i = 1; i < files.size(); ++i)
    {
        std::ifstream part(files[i], std::ios::binary);
        part.exceptions(std::ios::failbit | std::ios::badbit);
        combined << part.rdbuf();
    } // for i
    combined.close();
    if (fs::file_size(files[0]) != total)
    {
        throw std::runtime_error("Incomplete concatenation");
    }
    for (std::size_t i = 1; i < files.size(); ++i)
    {
        fs::remove(files[i]);
    } // for i
    std::cout << "Combined file holds " << total << " bytes\n";
}

/** Restore the combined file @p path and compare its bits and logical size
    with @p source. The reader needs no knowledge of the plan.
*/
void verify(const bvector_type& source, const fs::path& path)
{
    std::ifstream file(path, std::ios::binary);
    bm::streams_decoder input(file);
    bm::streams_deserializer<bvector_type> reader;
    bvector_type restored;
    restored.resize(0); // Allow the serialized size to grow the destination.
    if (!reader.deserialize(restored, input) || input.tell() != fs::file_size(path))
    {
        throw std::runtime_error("Cannot read exactly one complete bit-vector");
    }
    if (!restored.equal(source) || restored.size() != source.size())
    {
        throw std::runtime_error("Restored bit-vector differs from its source");
    }
    std::cout << "Round trip passed. bvector::equal() returned true and sizes match.\n";
}
} // namespace

/** Run the three-file example. Return zero after verification and cleanup,
    or report a planning, thread, I/O or comparison failure and return one.
*/
int main()
{
    try
    {
        bvector_type source;
        generate_vector(source);
        // The planner chooses the chunk boundaries. This example checks that
        // the entire plan fits in one batch of three workers.
        bm::bv_serialization_planner<bvector_type> planner(source);
        plan_type plan;
        if (planner.build_plan(plan.begin(), plan.size()) != plan.size() || !plan.back().last)
        {
            throw std::runtime_error("Expected exactly three chunks");
        }
        std::cout << source.count() << " set bits in " << source.size()
                  << " positions. Writing " << plan.size() << " chunks at L8.\n";

        const auto directory = fs::temp_directory_path() /
            ("bvsample29-" + std::to_string(std::random_device{}()));
        if (!fs::create_directory(directory))
        {
            throw std::runtime_error("Temporary directory already exists");
        }
        try
        {
            const file_list files = {directory / "chunk0.bv", directory / "chunk1.bv",
                                     directory / "chunk2.bv"};
            write_chunks(source, plan, files);
            // The reader needs the complete stream in plan order.
            concatenate(files);
            verify(source, files[0]);
            fs::remove(files[0]);
            fs::remove(directory);
        }
        catch (...)
        {
            std::error_code error;
            fs::remove_all(directory, error);
            if (error)
            {
                std::cerr << "Cleanup failed for " << directory << " (" << error.message() << ")\n";
            }
            throw;
        }
        std::cout << "Temporary files removed.\n";
        return 0;
    }
    catch (const std::exception& ex)
    {
        std::cerr << ex.what() << '\n';
        return 1;
    }
}
