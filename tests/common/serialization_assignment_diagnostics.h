#ifndef BM_TEST_SERIALIZATION_ASSIGNMENT_DIAGNOSTICS_H__
#define BM_TEST_SERIALIZATION_ASSIGNMENT_DIAGNOSTICS_H__

/** @file serialization_assignment_diagnostics.h
    Failure-only evidence for the first assignment in both serialization
    stress drivers. The driver supplies its portable bmtest_fs alias.
    Dumps survive test fixture cleanup for offline comparison.
*/
#include <algorithm>
#include <cstddef>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>
#include <system_error>
#include "bmalgo.h"
#include "bmfio.h"
#include "bmserial.h"

namespace assignment_diagnostics
{

/** @internal Save @p vector to a new @p path using level zero, independently
    of the failing codec settings. Stream the borrowed vector to limit memory.
*/
template<class BV>
void save_vector(const std::string& path, const BV& vector)
{
    std::ofstream file(path, std::ios::binary);
    bm::streams_encoder out(file);
    bm::serializer<BV> writer;
    writer.set_compression_level(0);
    const bool ok = file && writer.serialize(vector, out) && out.finish();
    file.close();
    std::cerr << "saved " << path << '=' << (ok && file.good()) << std::endl;
}

/** @internal Record a mismatch before the caller XORs the destination.
    All arguments are borrowed for this call. Keep the original failure
    visible even if saving or replaying the evidence fails.
    @param source Expected first operand.
    @param target Result of the failing assignment.
    @param input Original first operand bytes, readable for @p size bytes.
    @param size Serialized length in bytes.
    @param settings Idle serializer with the original header and bookmark options.
    @param op Planned operation with the second operand.
    @param reverse Whether the caller requested a reverse check.
    @param level1 First operand compression level.
    @param level2 Second operand compression level.
    @param bookmarks Whether the first operand has bookmarks enabled.
    @param interval Requested bookmark interval before clamping.
    @param divisor Range divisor used before assignment, or zero if skipped.
*/
template<class BV>
void report(const BV& source, const BV& target,
            const unsigned char* input, std::size_t size,
            const bm::serializer<BV>& settings, bm::set_operation op,
            bool reverse, unsigned level1, unsigned level2,
            bool bookmarks = false, unsigned interval = 0, unsigned divisor = 0)
{
    std::cerr << "Assignment mismatch op=" << unsigned(op)
              << " levels=" << level1 << ',' << level2
              << " reverse=" << reverse << " ro=" << source.is_ro()
              << " bookmarks=" << bookmarks << " requested_interval=" << interval
              << " range_divisor=" << divisor << " bytes=" << size
              << " xor_count=" << bm::count_xor(source, target) << std::endl;
    typename BV::size_type pos = 0;
    if (source.find_first_mismatch(target, pos))
    {
        std::cerr << "position=" << pos << " source=" << source.test(pos)
                  << " destination=" << target.test(pos) << std::endl;
    }

    // A working directory may be shared by multiple stress processes.
    try
    {
        std::string dir = "assignment-failure";
        for (unsigned attempt = 1; !bmtest_fs::create_directory(dir); ++attempt)
        {
            dir = "assignment-failure-" + std::to_string(attempt);
        } // for attempt
        const auto path = dir + "/input.bv";
        std::ofstream file(path, std::ios::binary);
        file.write(reinterpret_cast<const char*>(input), std::streamsize(size));
        file.close();
        std::cerr << "saved " << path << '=' << file.good() << std::endl;
        save_vector(dir + "/source.bv", source);
        save_vector(dir + "/destination.bv", target);
    }
    catch (const std::exception& error)
    {
        std::cerr << "Assignment dump failed: " << error.what() << std::endl;
    }

    try
    {
        bm::serializer<BV> writer;
        writer.copy_settings_from(settings);
        // The 32-bit driver has already reused its writer for operand two.
        writer.set_compression_level(level1);
        typename bm::serializer<BV>::buffer reference;
        writer.serialize(source, reference);
        const auto diff = std::mismatch(input, input + size, reference.data(),
                                        reference.data() + reference.size());
        std::cerr << "reencoded_bytes=" << reference.size()
                  << " equal_prefix=" << diff.first - input << std::endl;
        if (diff.first != input + size &&
            diff.second != reference.data() + reference.size())
        {
            std::cerr << "original_byte=" << unsigned(*diff.first)
                      << " reencoded_byte=" << unsigned(*diff.second) << std::endl;
        }
    }
    catch (const std::exception& error)
    {
        std::cerr << "Assignment re-encoding failed: " << error.what() << std::endl;
    }

    try
    {
        BV fresh;
        bm::operation_deserializer<BV> reader;
        reader.deserialize(fresh, input, bm::set_ASSIGN);
        std::cerr << "fresh_assignment_matches=" << fresh.equal(source) << std::endl;
    }
    catch (const std::exception& error)
    {
        std::cerr << "Fresh assignment failed: " << error.what() << std::endl;
    }
    try
    {
        BV fresh;
        bm::deserialize(fresh, input);
        std::cerr << "ordinary_matches=" << fresh.equal(source) << std::endl;
    }
    catch (const std::exception& error)
    {
        std::cerr << "Ordinary decode failed: " << error.what() << std::endl;
    }
}

} // namespace assignment_diagnostics
#endif
