#ifndef BMSPARSEVEC_SERIAL_CHUNK__H__INCLUDED__
#define BMSPARSEVEC_SERIAL_CHUNK__H__INCLUDED__
/*
Copyright(c) 2026 Anatoliy Kuznetsov
Licensed under the Apache License, Version 2.0 (the "License").
You may obtain a copy at http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing, software distributed
under the License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR
CONDITIONS OF ANY KIND, either express or implied.
*/

/** @file bmsparsevec_serial_chunk.h
    @brief Incremental sparse-vector encoding and ordered assembly.
    Include bmsparsevec_float_serial.h for floating-point vectors and bmfio.h
    for streams. Only an assembled, finalized record can be deserialized.
    The caller schedules work and owns all output and synchronization.
*/

#include "bmsparsevec_serial.h"

namespace bm
{

/** An ordered fragment of one plane, with no ownership of input or output.
    Only use descriptors returned by the planner for this immutable input.
    @ingroup svserial
*/
struct sv_serialization_chunk
{
    bm::id64_t ordinal; ///< Zero-based number in the complete record.
    unsigned component; ///< Zero for ordinary vectors, 0/1/2 for sign/exponent/mantissa.
    unsigned plane; ///< Original matrix row, zero for the sign bitmap.
    bm::bv_serialization_chunk bv_chunk; ///< Plane fragment and capacity bound.

    /// Return the maximum output bytes, excluding serializer scratch.
    unsigned max_serialize_mem() const BMNOEXCEPT { return bv_chunk.max_serialize_mem; }
};

/** @internal Matrix and encoder types for integer, RSC and string vectors.
    @ingroup svserial
*/
template<class SV>
struct sv_chunk_traits
{
    using matrix_type = SV;
    using writer_type = bm::sparse_vector_serializer<SV>;
    static constexpr unsigned components = 1; ///< Single sparse matrix.
};

/** @internal Floating-point records contain a sign vector and two matrices.
    @ingroup svserial
*/
template<class Matrix>
struct sv_chunk_traits<bm::sparse_vector_float<Matrix> >
{
    using matrix_type = Matrix;
    using writer_type = bm::sparse_vector_float_serializer<bm::sparse_vector_float<Matrix> >;
    static constexpr unsigned components = 3; ///< Sign, exponent and mantissa.
};

/** Immutable source, configuration snapshot and prepared XOR models.
    @ingroup svserial
    Keep the source, optional replacement NULL and borrowed external XOR
    references and model alive and unchanged throughout encoding. The original
    serializer may be reused immediately. The plan stores per-plane cursors,
    never a list of all fragments. Internal XOR models are computed once.
*/
template<class SV>
class sv_serialization_plan
{
    using traits = bm::sv_chunk_traits<SV>;
    using matrix_type = typename traits::matrix_type;
    using matrix_writer = bm::sparse_vector_serializer<matrix_type>;
    using BV = typename SV::bvector_type;
    using alloc_type = typename BV::allocator_type;
    using bv_writer = bm::serializer<BV>;
    using framing = bm::sv_serial_framing;
public:
    using serializer_type = typename traits::writer_type;
    using buffer_type = typename bv_writer::buffer;
    static constexpr unsigned components = traits::components; ///< Wire component count.

    /** Prepare @p sv using the settings of idle @p writer.
        Optional @p wire_null replaces an owned RSC NULL bitmap, as for stream
        serialization. The enclosing format must arrange its inverse transform.
    */
    sv_serialization_plan(const SV& sv, const serializer_type& writer,
                          const BV* wire_null = nullptr);

    /// Configure an idle @p worker once before encoding any number of fragments.
    void init_worker(serializer_type& worker) const
        { worker.copy_settings_from(settings_); }

private:
    friend serializer_type;
    friend class sv_serialization_planner<SV>;
    friend class sv_serialization_assembler<SV>;

    /** @internal Starting cursor and resolved index for an optional plane. */
    struct plane_info
    {
        bm::bv_serialization_planner<BV> parts; ///< Unbound when omitted.
        typename BV::size_type ref_idx = 0; ///< Index in the shared XOR model.
    };

    /** @internal Metadata and references for one complete wire component. */
    struct component_info
    {
        bm::heap_vector<plane_info, alloc_type, false> planes; ///< Indexed by original row.
        unsigned null_idx = 0; ///< Zero if non-nullable.
        const BV* wire_null = nullptr; ///< Independent RSC replacement, if any.
        const typename matrix_writer::bv_ref_vector_type* refs = nullptr; ///< XOR inputs.
        const typename matrix_writer::xor_sim_model_type* model = nullptr; ///< Prepared model.
        unsigned char header[framing::header_size] = {}; ///< Deferred digest position.
        const buffer_type* digest = nullptr; ///< Encoded plane presence map, null for sign.
        buffer_type remap; ///< String dictionary or unremapped marker.
    };

    /** Prepare matrix @p sv in component @p part using snapshot @p writer.
        @p wire_null optionally substitutes the owned last RSC plane.
    */
    void prepare(component_info& part, const matrix_type& sv, matrix_writer& writer,
                 const BV* wire_null = nullptr);

    /** Dispatch @p chunk to the configured @p worker and replace @p buffer. */
    void encode(serializer_type& worker, const bm::sv_serialization_chunk& chunk,
                buffer_type& buffer) const;

    serializer_type settings_; ///< Owns internal reference tables, models and digests.
    component_info parts_[components]; ///< Metadata in final wire order.
};

template<class SV>
sv_serialization_plan<SV>::sv_serialization_plan(const SV& sv,
                                                const serializer_type& writer,
                                                const BV* wire_null)
{
    settings_.copy_settings_from(writer);
    if constexpr (components == 1)
    {
        prepare(parts_[0], sv, settings_, wire_null);
    }
    else
    {
        bm::serialization_require(!wire_null);
        parts_[0].planes.resize(1);
        parts_[0].planes[0].parts = bm::bv_serialization_planner<BV>(sv.signs_);
        prepare(parts_[1], sv.exponents_, settings_.exponentSerializer_);
        settings_.mantissaSerializer_.set_serialize_external_null(
            !sv.exponents_.get_null_bvector());
        prepare(parts_[2], sv.mantissas_, settings_.mantissaSerializer_);
    }
}

template<class SV>
void sv_serialization_plan<SV>::prepare(component_info& part, const matrix_type& sv,
                                        matrix_writer& writer, const BV* wire_null)
{
    const bool skip = writer.prepare_digest(sv, wire_null);
    writer.prepare_xor(sv, skip || wire_null, part.refs, part.model);
    part.digest = &writer.plane_digest_buf_;
    part.wire_null = wire_null;
    writer.encode_header(part.header, sv, 0);
    const auto& matrix = sv.get_bmatrix();
    part.null_idx = unsigned(matrix.get_null_idx());
    part.planes.resize(matrix.rows());
    for (unsigned i = 0; i < part.planes.size(); ++i)
    {
        if (!writer.plane_digest_bv_.test(i))
        {
            continue;
        }
        const bool replace = wire_null && i == part.null_idx;
        const BV* bv = replace ? wire_null : matrix.row(i);
        auto& row = part.planes[i];
        row.parts = bm::bv_serialization_planner<BV>(*bv);
        if (part.refs && !replace)
        {
            row.ref_idx = part.refs->find_bv(bv);
            bm::serialization_require(row.ref_idx != part.refs->not_found());
        }
    } // for i
    writer.prepare_remap(sv, part.remap);
}

template<class SV>
void sv_serialization_plan<SV>::encode(serializer_type& worker,
                                       const bm::sv_serialization_chunk& chunk,
                                       buffer_type& buffer) const
{
    bm::serialization_require(chunk.component < components);
    const auto& part = parts_[chunk.component];
    bm::serialization_require(chunk.plane < part.planes.size());
    const auto& row = part.planes[chunk.plane];
    const BV* bv = row.parts.source();
    const auto& piece = chunk.bv_chunk;
    const unsigned end = row.parts.group_count();
    bm::serialization_require(bv && piece.sb_from < end &&
                              piece.sb_count <= end - piece.sb_from &&
                              piece.last == (piece.sb_count == end - piece.sb_from));

    /** @internal Drop plan-owned references and task selection on every exit. */
    struct guard
    {
        bv_writer& encoder; ///< Local worker.
        /// Restore whole-vector mode and release borrowed bindings.
        ~guard()
        {
            encoder.unset_chunk();
            encoder.set_ref_vectors(nullptr);
            encoder.set_curr_ref_idx(0);
        }
    };
    matrix_writer* matrix;
    if constexpr (components == 1)
    {
        matrix = &worker;
    }
    else
    {
        if (!chunk.component)
        {
            auto& sign = worker.signSerializer_;
            guard reset{sign};
            sign.set_chunk(piece);
            sign.serialize(*bv, buffer);
            return;
        }
        matrix = chunk.component == 1 ? &worker.exponentSerializer_ : &worker.mantissaSerializer_;
    }
    auto& encoder = matrix->get_bv_serializer();
    guard reset{encoder};
    const bool replace = part.wire_null && chunk.plane == part.null_idx;
    encoder.set_ref_vectors(replace ? nullptr : part.refs);
    encoder.set_sim_model(replace ? nullptr : part.model);
    encoder.set_curr_ref_idx(row.ref_idx);
    encoder.set_chunk(piece);
    matrix->serialize_plane(*bv, chunk.plane, part.null_idx, buffer);
}

template<class SV>
void sparse_vector_serializer<SV>::serialize_chunk(const bm::sv_serialization_plan<SV>& plan,
                                                  const bm::sv_serialization_chunk& chunk,
                                                  typename bm::serializer<bvector_type>::buffer& buffer)
{
    plan.encode(*this, chunk, buffer);
}

/** Incremental, restartable enumeration in assembly order.
    @ingroup svserial
    Independent cursors may use the same plan. Each cursor borrows the plan.
*/
template<class SV>
class sv_serialization_planner
{
public:
    using chunk_type = bm::sv_serialization_chunk;

    /// Start enumerating @p plan. It must outlive this cursor.
    explicit sv_serialization_planner(const bm::sv_serialization_plan<SV>& plan)
        : plan_(plan) {}

    /// Restart at ordinal zero without recomputing the plan.
    void reset() BMNOEXCEPT;

    /// Fill @p chunk and advance. Return false at the end.
    bool next(chunk_type& chunk) BMNOEXCEPT;

    /** Append up to @p max_chunks remaining descriptors to @p out.
        Return the number emitted. Subsequent calls resume at the next ordinal.
    */
    template<class OutputIt>
    size_t build_plan(OutputIt out, size_t max_chunks = size_t(-1));

private:
    const bm::sv_serialization_plan<SV>& plan_; ///< Prepared source.
    bm::bv_serialization_planner<typename SV::bvector_type> cursor_; ///< Active plane.
    bm::id64_t ordinal_ = 0; ///< Next fragment number.
    unsigned component_ = 0; ///< Current component.
    unsigned plane_ = 0; ///< Current matrix row.
};

template<class SV>
void sv_serialization_planner<SV>::reset() BMNOEXCEPT
{
    cursor_ = {};
    ordinal_ = component_ = plane_ = 0;
}

template<class SV>
bool sv_serialization_planner<SV>::next(chunk_type& chunk) BMNOEXCEPT
{
    while (component_ < plan_.components)
    {
        const auto& planes = plan_.parts_[component_].planes;
        while (plane_ < planes.size())
        {
            if (!cursor_.source())
            {
                cursor_ = planes[plane_].parts;
            }
            if (cursor_.next(chunk.bv_chunk))
            {
                chunk.ordinal = ordinal_++;
                chunk.component = component_;
                chunk.plane = plane_;
                return true;
            }
            ++plane_;
            cursor_ = {};
        } // while plane_
        plane_ = 0;
        ++component_;
    } // while component_
    return false;
}

template<class SV>
template<class OutputIt>
size_t sv_serialization_planner<SV>::build_plan(OutputIt out, size_t max_chunks)
{
    size_t count = 0;
    chunk_type chunk;
    while (count < max_chunks && next(chunk))
    {
        *out = chunk;
        ++out;
        ++count;
    } // while count
    return count;
}

/** Growable, seek-free RAM adapter for assembling records into a BM buffer.
    @ingroup svserial
    Existing bytes form a prefix. All positions are relative to buffer start.
    Input to write() and patch() must not alias the destination.
*/
template<class SV>
class sv_serialization_buffer
{
public:
    using buffer_type = typename bm::sv_serialization_plan<SV>::buffer_type;

    /// Append to @p buffer, which remains caller-owned.
    explicit sv_serialization_buffer(buffer_type& buffer) : data_(buffer) {}

    /// Return the logical append position.
    size_t size() const BMNOEXCEPT { return data_.size(); }

    /// Append @p n bytes from @p data. Return false on size overflow.
    bool write(const unsigned char* data, size_t n);

    /// Replace @p n bytes at @p at from @p data. Return false outside the buffer.
    bool patch(size_t at, const unsigned char* data, size_t n);
private:
    buffer_type& data_; ///< Borrowed destination, allowed to relocate.
};

template<class SV>
bool sv_serialization_buffer<SV>::write(const unsigned char* data, size_t n)
{
    const size_t pos = size();
    // byte_buffer stores its allocation in an unsigned count of words.
    const size_t limit = size_t(~0u) * sizeof(bm::word_t) - sizeof(bm::word_t);
    if (pos > limit || n > limit - pos)
    {
        return false;
    }
    if (pos + n > data_.capacity())
    {
        const size_t growth = pos + pos / 2;
        data_.reserve(growth > pos + n && growth <= limit ? growth : pos + n);
    }
    if (n)
    {
        data_.resize_no_check(pos + n);
        ::memcpy(data_.data() + pos, data, n);
    }
    return true;
}

template<class SV>
bool sv_serialization_buffer<SV>::patch(size_t at, const unsigned char* data, size_t n)
{
    if (at > size() || n > size() - at)
    {
        return false;
    }
    if (n)
    {
        ::memcpy(data_.data() + at, data, n);
    }
    return true;
}

/** Deferred, variable-length write in a serialization patch list. @ingroup svserial */
struct serialization_patch
{
    size_t offset; ///< Destination relative to the beginning of the record.
    size_t data_offset; ///< Offset in the list's owned byte storage.
    size_t size; ///< Number of bytes to replace.
};

/** Output adapter for planning placement from actual fragment lengths alone.
    @ingroup svserial
    Pass to begin(), append_length() and finalize(). Place the payloads at
    the returned offsets, reserving size() bytes in total. Then apply() writes
    the framing into that space. Writes are replayed in issue order, including
    any later replacements of earlier headers. The list owns all metadata.
*/
template<class SV>
class sv_serialization_patches
{
    using alloc_type = typename SV::bvector_type::allocator_type;
public:
    /// Return the logical record size including skipped payload.
    size_t size() const BMNOEXCEPT { return pos_; }

    /// Return the number of recorded writes.
    size_t count() const BMNOEXCEPT { return entries_.size(); }

    /// Return the descriptor at valid index @p i, borrowed until the next write.
    const bm::serialization_patch& operator[](size_t i) const { return entries_[i]; }

    /// Return the owned bytes for descriptor @p i until the next write.
    const unsigned char* data(size_t i) const { return data_.data() + entries_[i].data_offset; }

    /// Advance over @p n payload bytes without reading them. Return false on overflow.
    bool skip(size_t n);

    /// Record @p n bytes at @p data as an append. Return false on overflow.
    bool write(const unsigned char* data, size_t n);

    /// Record a replacement at @p at from @p data of size @p n. Return false on bounds errors.
    bool patch(size_t at, const unsigned char* data, size_t n);

    /** Apply the writes to already reserved @p out starting at @p origin.
        Return false on bounds or output failure. The append position is preserved.
    */
    template<class OUT> bool apply(OUT& out, size_t origin = 0) const;

private:
    size_t pos_ = 0; ///< Virtual append position.
    bm::heap_vector<bm::serialization_patch, alloc_type, true> entries_; ///< Ordered writes.
    typename bm::sv_serialization_plan<SV>::buffer_type data_; ///< Owned framing bytes.
};

template<class SV>
bool sv_serialization_patches<SV>::skip(size_t n)
{
    if (n > size_t(-1) - pos_)
    {
        return false;
    }
    pos_ += n;
    return true;
}

template<class SV>
bool sv_serialization_patches<SV>::write(const unsigned char* data, size_t n)
{
    const size_t at = pos_;
    return skip(n) && patch(at, data, n);
}

template<class SV>
bool sv_serialization_patches<SV>::patch(size_t at, const unsigned char* data, size_t n)
{
    if (at > pos_ || n > pos_ - at)
    {
        return false;
    }
    if (n)
    {
        bm::serialization_patch entry{at, data_.size(), n};
        bm::sv_serialization_buffer<SV> storage(data_);
        if (!storage.write(data, n))
        {
            return false;
        }
        entries_.push_back(entry);
    }
    return true;
}

template<class SV>
template<class OUT>
bool sv_serialization_patches<SV>::apply(OUT& out, size_t origin) const
{
    if (origin > out.size() || pos_ > out.size() - origin)
    {
        return false;
    }
    for (size_t i = 0; i < count(); ++i)
    {
        const auto& entry = entries_[i];
        if (!out.patch(origin + entry.offset, data(i), entry.size))
        {
            return false;
        }
    } // for i
    return true;
}

/** Assemble one ordinary sparse-vector or composite float record in wire order.
    @ingroup svserial
    OUT provides size(), write(bytes, length), and patch(position, bytes, length).
    Positions start at the channel origin. Each successful write consumes its
    input before returning. Patches preserve the append position. Use the same
    output for all calls. Output errors and invalid sequences return false and
    invalidate this assembly. Exceptions propagate. Abandon failed records.
    The caller owns final synchronization, e.g. streams_encoder::finish().
    @code
    bm::sv_serialization_plan<SV> plan(sv, settings);
    bm::sv_serialization_planner<SV> planner(plan);
    bm::sv_serialization_assembler<SV> assembly(plan);
    plan.init_worker(worker);
    if (!assembly.begin(out)) return false;
    bm::sv_serialization_chunk task;
    while (planner.next(task))
    {
        worker.serialize_chunk(plan, task, buffer);
        if (!assembly.append(out, task, buffer)) return false;
    }
    return assembly.finalize(out);
    @endcode
*/
template<class SV>
class sv_serialization_assembler
{
    using plan_type = bm::sv_serialization_plan<SV>;
    using alloc_type = typename SV::bvector_type::allocator_type;
    using framing = bm::sv_serial_framing;
    enum class phase { idle, ready, open, done, failed };
public:
    using chunk_type = bm::sv_serialization_chunk;

    /// Borrow @p plan for this assembly, independent of its scheduling cursor.
    explicit sv_serialization_assembler(const plan_type& plan) : plan_(plan) {}

    /// Write the initial framing to @p out. Return true on success.
    template<class OUT> bool begin(OUT& out);

    /** Append @p buffer for @p chunk to @p out. Return true on success.
        The buffer can be reused immediately.
    */
    template<class OUT, class Buffer>
    bool append(OUT& out, const chunk_type& chunk, const Buffer& buffer);

    /** Account for @p length actual payload bytes of @p chunk using out.skip().
        Store the starting position in @p offset if requested. Return false
        on failure. Use a logical output @p out such as sv_serialization_patches.
    */
    template<class OUT>
    bool append_length(OUT& out, const chunk_type& chunk, size_t length,
                       size_t* offset = nullptr);

    /** Validate @p chunk for external transfer to @p out.
        On success the application must advance out.size() by exactly the
        contributed bytes and call end_chunk() before any other operation.
    */
    template<class OUT> bool begin_chunk(OUT& out, const chunk_type& chunk);

    /** Complete external transfer of @p length bytes for @p chunk to @p out.
        Return false on order, length or framing failure. May append metadata.
    */
    template<class OUT>
    bool end_chunk(OUT& out, const chunk_type& chunk, size_t length);

    /// Finish all tables and patch @p out. Return false on missing chunks or I/O failure.
    template<class OUT> bool finalize(OUT& out);

private:
    /// Mark the current record incomplete and return false.
    bool fail() BMNOEXCEPT { state_ = phase::failed; return false; }

    /// Start the next component at the current end of @p out. Return I/O success.
    template<class OUT> bool open_component(OUT& out);

    /// Close the current component, updating @p out and its byte length. Return I/O success.
    template<class OUT> bool close_component(OUT& out);

    /// Skip absent rows and handle component transitions in @p out. Return I/O success.
    template<class OUT> bool advance(OUT& out);

    const plan_type& plan_; ///< Borrowed immutable metadata.
    phase state_ = phase::idle; ///< Protocol state.
    size_t origin_ = 0; ///< Channel position of the enclosing record.
    size_t start_ = 0; ///< Channel position of the current component.
    size_t pos_ = 0; ///< Expected append position or open payload start.
    size_t lengths_[plan_type::components] = {}; ///< Actual component sizes.
    bm::id64_t ordinal_ = 0; ///< Required next fragment.
    unsigned component_ = 0; ///< Current component.
    unsigned plane_ = 0; ///< Expected row in the current component.
    unsigned next_ = 0; ///< Next absolute group in this row.
    chunk_type pending_{}; ///< Descriptor accepted for external transfer.
    bm::heap_vector<bm::id64_t, alloc_type, true> starts_; ///< Relative plane starts.
    bm::heap_vector<unsigned, alloc_type, true> scratch_; ///< BIC input.
    typename plan_type::buffer_type metadata_; ///< Encoded offset table.
};

template<class SV>
template<class OUT>
bool sv_serialization_assembler<SV>::begin(OUT& out)
{
    if (state_ != phase::idle)
    {
        return fail();
    }
    state_ = phase::failed;
    origin_ = out.size();
    if constexpr (plan_type::components == 3)
    {
        unsigned char header[3 + sizeof(lengths_)] = {'b', 'f', '0'};
        if (!out.write(header, sizeof(header)))
        {
            return false;
        }
    }
    return open_component(out) && advance(out);
}

template<class SV>
template<class OUT>
bool sv_serialization_assembler<SV>::open_component(OUT& out)
{
    start_ = out.size();
    plane_ = next_ = 0;
    starts_.resize(0);
    const auto& part = plan_.parts_[component_];
    return !part.digest || out.write(part.header, sizeof(part.header));
}

template<class SV>
template<class OUT>
bool sv_serialization_assembler<SV>::close_component(OUT& out)
{
    const auto& part = plan_.parts_[component_];
    if (part.digest)
    {
        if (part.remap.size() && !out.write(part.remap.data(), part.remap.size()))
        {
            return false;
        }
        // The digest follows any string dictionary. Its position and all
        // plane starts are relative to this matrix, even inside a float.
        unsigned char patch[8];
        bm::encoder pos(patch, sizeof(patch));
        pos.put_64(bm::id64_t(out.size() - start_));
        if (starts_.size() > (size_t(-1) - 128) / 8)
        {
            return false;
        }
        metadata_.resize(starts_.size() * 8 + 128, false);
        bm::encoder enc(metadata_.data(), metadata_.size());
        framing::offsets(enc, starts_, scratch_);
        if (!out.write(part.digest->data(), part.digest->size()) ||
            !out.write(metadata_.data(), enc.size()) ||
            !out.patch(start_ + framing::digest_pos, patch, sizeof(patch)))
        {
            return false;
        }
    }
    lengths_[component_] = out.size() - start_;
    return true;
}

template<class SV>
template<class OUT>
bool sv_serialization_assembler<SV>::advance(OUT& out)
{
    for (;;)
    {
        const auto& planes = plan_.parts_[component_].planes;
        while (plane_ < planes.size() && !planes[plane_].parts.source())
        {
            ++plane_;
        } // while plane_
        if (plane_ < planes.size() || component_ + 1 == plan_type::components)
        {
            pos_ = out.size();
            state_ = phase::ready;
            return true;
        }
        if (!close_component(out))
        {
            return false;
        }
        ++component_;
        if (!open_component(out))
        {
            return false;
        }
    } // for component_
}

template<class SV>
template<class OUT>
bool sv_serialization_assembler<SV>::begin_chunk(OUT& out, const chunk_type& chunk)
{
    const auto& planes = plan_.parts_[component_].planes;
    if (state_ != phase::ready || pos_ != out.size() || chunk.ordinal != ordinal_ ||
        chunk.component != component_ || chunk.plane != plane_ || plane_ >= planes.size())
    {
        return fail();
    }
    const auto& piece = chunk.bv_chunk;
    const unsigned end = planes[plane_].parts.group_count();
    if (piece.sb_from != next_ || !piece.sb_count || piece.sb_count > end - next_ ||
        piece.last != (piece.sb_count == end - next_))
    {
        return fail();
    }
    pending_ = chunk;
    state_ = phase::open;
    return true;
}

template<class SV>
template<class OUT>
bool sv_serialization_assembler<SV>::end_chunk(OUT& out, const chunk_type& chunk,
                                               size_t length)
{
    const auto& piece = pending_.bv_chunk;
    if (state_ != phase::open || !length || length > piece.max_serialize_mem ||
        out.size() < pos_ || out.size() - pos_ != length ||
        chunk.ordinal != ordinal_ || chunk.component != component_ || chunk.plane != plane_ ||
        chunk.bv_chunk.sb_from != piece.sb_from || chunk.bv_chunk.sb_count != piece.sb_count ||
        chunk.bv_chunk.last != piece.last || chunk.bv_chunk.type != piece.type ||
        chunk.max_serialize_mem() != piece.max_serialize_mem)
    {
        return fail();
    }
    state_ = phase::failed;
    if (piece.is_first())
    {
        starts_.push_back(bm::id64_t(pos_ - start_));
    }
    ++ordinal_;
    next_ += piece.sb_count;
    if (piece.last)
    {
        ++plane_;
        next_ = 0;
    }
    return advance(out);
}

template<class SV>
template<class OUT, class Buffer>
bool sv_serialization_assembler<SV>::append(OUT& out, const chunk_type& chunk,
                                           const Buffer& buffer)
{
    const size_t length = buffer.size();
    if (!length || length > chunk.max_serialize_mem() || !begin_chunk(out, chunk))
    {
        return fail();
    }
    if (!out.write(buffer.data(), length))
    {
        return fail();
    }
    return end_chunk(out, chunk, length);
}

template<class SV>
template<class OUT>
bool sv_serialization_assembler<SV>::append_length(OUT& out, const chunk_type& chunk,
                                                  size_t length, size_t* offset)
{
    if (!length || length > chunk.max_serialize_mem() || !begin_chunk(out, chunk))
    {
        return fail();
    }
    if (offset)
    {
        *offset = pos_;
    }
    if (!out.skip(length))
    {
        return fail();
    }
    return end_chunk(out, chunk, length);
}

template<class SV>
template<class OUT>
bool sv_serialization_assembler<SV>::finalize(OUT& out)
{
    if (state_ != phase::ready || pos_ != out.size() ||
        component_ + 1 != plan_type::components ||
        plane_ != plan_.parts_[component_].planes.size())
    {
        return fail();
    }
    state_ = phase::failed;
    if (!close_component(out))
    {
        return false;
    }
    if constexpr (plan_type::components == 3)
    {
        // bf0 uses three native size_t lengths, independent of BM64ADDR.
        if (!out.patch(origin_ + 3, reinterpret_cast<const unsigned char*>(lengths_),
                       sizeof(lengths_)))
        {
            return false;
        }
    }
    state_ = phase::done;
    return true;
}

} // namespace bm

#endif
