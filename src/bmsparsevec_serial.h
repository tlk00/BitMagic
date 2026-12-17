#ifndef BMSPARSEVEC_SERIAL__H__INCLUDED__
#define BMSPARSEVEC_SERIAL__H__INCLUDED__
/*
Copyright(c) 2002-2026 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)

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

/*! \file bmsparsevec_serial.h
    \brief Serialization for sparse_vector<>
*/


#ifndef BM__H__INCLUDED__
// BitMagic utility headers do not include main "bm.h" declaration 
// #include "bm.h" or "bm64.h" explicitly 
# error missing include (bm.h or bm64.h)
#endif

#include "bmsparsevec.h"
#include "bmserial.h"
#include "bmfunc.h"
#include "encoding.h"
#include "bmbuffer.h"
#include "bmdef.h"
#ifndef BM_NO_STL
#include <iosfwd>
#endif


namespace bm
{

/** \defgroup svserial Sparse vector serialization
    Sparse vector serialization
    \ingroup svector
 */

struct sv_serialization_chunk;
template<class SV> class sv_serialization_plan;
template<class SV> class sv_serialization_planner;
template<class SV> class sv_serialization_assembler;

/*!
    \brief layout class for serialization buffer structure
    
    Class keeps a memory block sized for the target sparse vector BLOB.
    This class also provides acess to bit-plane memory, so it becomes possible
    to use parallel storage methods to save bit-planes into
    different storage shards.
    
    \ingroup svserial
*/
template<class SV>
struct sparse_vector_serial_layout
{
    typedef typename SV::value_type   value_type;
    typedef typename SV::bvector_type bvector_type;
    typedef typename bvector_type::allocator_type allocator_type;
    typedef typename serializer<bvector_type>::buffer buffer_type;

    sparse_vector_serial_layout() BMNOEXCEPT {}
    
    ~sparse_vector_serial_layout() {}
    
    /*!
        \brief resize capacity
        \param capacity - new capacity
        \return new buffer or 0 if failed
    */
    unsigned char* reserve(size_t capacity)
    {
        if (capacity == 0)
        {
            freemem();
            return 0;
        }
        buf_.reinit(capacity);
        return buf_.data();
    }
    
    /// return current serialized size
    size_t  size() const BMNOEXCEPT { return buf_.size();  }
    
    /// Set new serialized size
    void resize(size_t ssize) { buf_.resize(ssize);  }

    /// Set new serialized size (shrink)
    void shrink(size_t ssize) { buf_.shrink(ssize);  }

    /// return serialization buffer capacity
    size_t  capacity() const BMNOEXCEPT { return buf_.capacity(); }
    
    /// free memory
    void freemem() BMNOEXCEPT { buf_.release(); }
    
    /// Set plane output pointer and size
    void set_plane(unsigned i, unsigned char* ptr, size_t buf_size) BMNOEXCEPT
    {
        plane_ptrs_[i] = ptr;
        plane_size_[i] = buf_size;
    }
    
    /// Get plane pointer
    const unsigned char* get_plane(unsigned i) const BMNOEXCEPT
        { return plane_ptrs_[i]; }
    
    /// Get serialized byte length for a plane in the current layout.
    size_t get_plane_size(unsigned i) const BMNOEXCEPT
        { return plane_size_[i]; }

    /// Return serialization buffer pointer
    const unsigned char* buf() const BMNOEXCEPT { return buf_.buf();  }
    /// Return serialization buffer pointer
    const unsigned char* data() const BMNOEXCEPT { return buf_.buf();  }

    /// Resize for the target number of plains / bit-slices
    void resize_slices(unsigned new_slices_size)
    {
        plane_ptrs_.resize(new_slices_size);
        plane_size_.resize(new_slices_size);
    }

private:
    sparse_vector_serial_layout(const sparse_vector_serial_layout&);
    void operator=(const sparse_vector_serial_layout&);
protected:
    typedef bm::heap_vector<unsigned char*, allocator_type, true> ptr_vector_type;
    typedef bm::heap_vector<size_t, allocator_type, true> sizet_vector_type;


    buffer_type       buf_;        ///< serialization buffer
    ptr_vector_type   plane_ptrs_; ///< pointers on serialized bit-planes
    sizet_vector_type plane_size_; ///< serialized plane size

};


// -------------------------------------------------------------------------

template<typename BV> class sparse_vector_deserialization_index;
template<typename CharType, typename BV, unsigned STR_SIZE> class str_sparse_vector;

// -------------------------------------------------------------------------

/** @internal Common sparse-vector framing for continuous and assembled output.
    All offsets are relative to the start of this matrix. @ingroup svserial
*/
struct sv_serial_framing
{
    static constexpr unsigned header_size = 41; ///< Versions 3 and 4.
    static constexpr unsigned digest_pos = 21; ///< Eight-byte digest position.

    /** Write present-plane @p starts to @p enc. Reuse @p scratch for BIC. */
    template<class OffsetsVect, class ScratchVect>
    static void offsets(bm::encoder& enc, const OffsetsVect& starts, ScratchVect& scratch);
};

template<class OffsetsVect, class ScratchVect>
void sv_serial_framing::offsets(bm::encoder& enc, const OffsetsVect& starts,
                                ScratchVect& scratch)
{
    // Present planes are in wire order. Only the largest start determines width.
    if (starts.size() < 4 || starts.back() > bm::id_max32)
    {
        enc.put_8('6');
        for (size_t i = 0; i < starts.size(); ++i)
        {
            enc.put_64(starts[i]);
        } // for i
        return;
    }
    const unsigned count = unsigned(starts.size());
    scratch.resize(count);
    for (unsigned i = 0; i < count; ++i)
    {
        scratch[i] = unsigned(starts[i]);
    } // for i
    const unsigned lo = scratch[0], hi = scratch[count - 1];
    enc.put_8('3');
    enc.put_32(lo);
    enc.put_32(hi);
    bm::bit_out<bm::encoder> bits(enc);
    bits.bic_encode_u32_cm(scratch.data() + 1, count - 2, lo, hi);
    bits.flush();
}

/*! 
    \brief Serialize sparse vector into a memory buffer(s) structure
 
 Serialization format:

 | HEADER | BIT-VECTORS ... | REMAP_MATRIX

 Header structure:
 -----------------
   BYTE+BYTE: Magic-signature 'BM' or 'BC' (c-compressed)
   BYTE : Byte order ( 0 - Big Endian, 1 - Little Endian)
   {
        BYTE : Number of Bit-vector planes (total) (non-zero when < 255 planes)
        |
        BYTE: zero - flag of large plane matrix
        INT64: Nnmber of bit-vector planes
   }
   INT64: Vector size
   INT64: Offset of plane 0 from the header start (value 0 means plane is empty)
   INT64: Offset of plane 1 from
   ...
   INT32: reserved
 
Bit-vectors:
------------
   Based on current bit-vector serialization

Remap Matrix:
   SubHeader | Matrix BLOB
 
   sub-header:
     BYTE:  'R' (remapping) or 'N' (no remapping)
             N - means no other info is saved on the stream
     INT64:  remap matrix size
 
    \ingroup svector
    \ingroup svserial
*/
template<typename SV>
class sparse_vector_serializer
{
    template<class> friend class sv_serialization_plan;
public:
    typedef typename SV::bvector_type       bvector_type;
    typedef const bvector_type*             bvector_type_const_ptr;
    typedef bvector_type*                   bvector_type_ptr;
    typedef typename SV::value_type         value_type;
    typedef typename SV::size_type          size_type;
    typedef typename bvector_type::allocator_type       alloc_type;
    typedef typename alloc_type::allocator_pool_type    allocator_pool_type;
    typedef typename
    bm::serializer<bvector_type>::bv_ref_vector_type bv_ref_vector_type;
    typedef typename
    bm::serializer<bvector_type>::xor_sim_model_type xor_sim_model_type;


public:
    sparse_vector_serializer();

    /** Copy value and NULL compression options, bookmarks and XOR policy.
        @param src Idle source, safe for concurrent readers.
        External XOR references and models are borrowed and must remain
        immutable and alive during use. Internal references and models are
        built locally for each input. The destination retains its buffers,
        counters and observers and resumes whole-vector mode. Self-copy is safe.
    */
    void copy_settings_from(const sparse_vector_serializer& src);

    /** Encode one @p chunk from @p plan into reusable @p buffer.
        Initialize this worker with plan.init_worker() before the first call.
        The source and plan must remain unchanged. Assemble in plan order
        before decoding. Chunk selection and temporary bindings are released
        on return, including when encoding throws.
    */
    void serialize_chunk(const bm::sv_serialization_plan<SV>& plan,
                         const bm::sv_serialization_chunk& chunk,
                         typename bm::serializer<bvector_type>::buffer& buffer);


    /*! @name Compression settings                               */
    ///@{

    /** Select the compression preset for the plane digest and all bit planes.
        @param level Bvector compression level (0 through 10).
        A valid level clears the NULL override. Invalid levels change neither preset.
        @note Apply any custom bvector options after selecting the preset.
    */
    void set_compression_level(unsigned level) BMNOEXCEPT;

    /// Return the compression level used for the digest and value planes.
    unsigned get_compression_level() const BMNOEXCEPT
        { return bvs_.get_compression_level(); }

    /** Override the preset for the serialized NULL (presence) bitmap.
        @param level Bvector compression level (0 through 10). Invalid levels
            leave the current override unchanged.
        Applies to a replacement wire bitmap as well. Omitted planes stay
        omitted. A matching level uses the main serializer's customizations.
        A different level selects its own codec defaults while retaining
        bookmarks, the original XOR reference list and the similarity model.
        @sa set_compression_level
    */
    void set_null_compression_level(unsigned level) BMNOEXCEPT;

    /// Return the effective NULL level, which defaults to the value level.
    unsigned get_null_compression_level() const BMNOEXCEPT
        { return use_null_settings_ ? null_settings_.compression_level_ : get_compression_level(); }

    /**
        Add skip-markers for faster range deserialization

        @param enable - TRUE searilization will add bookmark codes
        @param bm_interval - bookmark interval in (number of blocks)
                            (suggested between 4 and 512)
        smaller interval means more bookmarks added to the skip list thus
        more increasing the BLOB size
    */
    void set_bookmarks(bool enable, unsigned bm_interval = 256) BMNOEXCEPT
        { bvs_.set_bookmarks(enable, bm_interval); }

    /**
        Enable XOR compression on vector serialization
        @sa set_xor_ref
        @sa disable_xor_compression
     */
    void enable_xor_compression() BMNOEXCEPT
        { set_xor_ref(true); }

    /**
        Disable XOR compression on serialization
     */
    void disable_xor_compression() BMNOEXCEPT
        { set_xor_ref((const bv_ref_vector_type*)0); }

    /** Turn ON and OFF XOR compression of sparse vectors
        Enables XOR reference compression for the sparse vector.
        Default: disabled
        Reference bit-vectors from the sparse vector itself
    */
    void set_xor_ref(bool is_enabled) BMNOEXCEPT;

    /** Enable external XOR serialization via external reference vectors
       (data frame ref. vector).
       This method is useful when we serialize a group of related
       sparse vectors which benefits from the XOR referencial compression

       @param bv_ref_ptr - external reference vector
       if NULL - resets the use of reference vector
    */
    void set_xor_ref(const bv_ref_vector_type* bv_ref_ptr) BMNOEXCEPT;

    /**
        Calculate XOR similarity model for ref_vector
        refernece vector must be associated before
        @sa set_ref_vectors, set_sim_model
        @internal
     */
    void compute_sim_model(xor_sim_model_type& sim_model,
                           const bv_ref_vector_type& ref_vect,
                           const bm::xor_sim_params& params);

    /**
        Attach serizalizer to a pre-computed similarity model
        @param sim_model - pointer to external computed model
     */
    void set_sim_model(const xor_sim_model_type* sim_model) BMNOEXCEPT;

    /**
        Returns the XOR reference compression status (enabled/disabled)
    */
    bool is_xor_ref() const BMNOEXCEPT { return is_xor_ref_; }

    /**
        Configure serialization of externally attached NULL planes.

        By default attached NULL planes are omitted from the serialized BLOB.
        This keeps the wire format unchanged but requires the target vector to
        be attached to its master NULL plane before deserialization. Enable this
        option for legacy/self-contained BLOBs where an attached vector must
        carry a copy of the NULL plane.

        \param enable - TRUE saves external NULL plane, FALSE omits it
    */
    void set_serialize_external_null(bool enable) BMNOEXCEPT
        { serialize_external_null_ = enable; }

    /** return TRUE if externally attached NULL planes are serialized */
    bool is_serialize_external_null() const BMNOEXCEPT
        { return serialize_external_null_; }

    ///@}

    /*! @name Serialization                                     */
    ///@{

    /*!
        \brief Serialize sparse vector into a memory buffer(s) structure
     
        \param sv                 - sparse vector to serialize
        \param sv_layout  - buffer structure to keep the result
        as defined in bm::serialization_flags
        @par Sparse-vector header evolution
        Versions 1/2 identify the original 32-bit/BM64 address models.
        Versions 3/4 retain these models and the internal value count, but
        replace the reserved word at byte 29 with a 32-bit extension length.
        The extension starts at byte 33 with the 64-bit logical size; its
        current length is 8. Additional optional bytes are skipped through
        the absolute plane/digest offsets. Bit-plane encoding is unchanged.
        New readers accept both formats. Writers always emit the current
        format; reading new BLOBs requires an upgraded library.
    */
    void serialize(const SV&                        sv,
                   sparse_vector_serial_layout<SV>& sv_layout);

    /** Serialize sparse-vector planes to a buffered output channel.
        @tparam OUT Output channel implementing the bvector serialization contract.
        @param sv Integer, rank-select compressed, or string sparse vector.
        @param out Output channel; the caller owns completion via finish().
        @param wire_null Optional replacement for the owned RSC presence plane.
            Borrowed for this call only. The caller signals the transform in
            its enclosing format and supplies the inverse to
            streams_sparse_vector_deserializer::deserialize_with_null().
            The logical size and dense count still describe the original RSC.
            The replacement is independent of XOR coding of the value planes.
            Externally supplied XOR plans are incompatible with this option.
        @return True if all bytes and header patches were accepted.
        @note Without a replacement this produces the RAM format verbatim.
              I/O exceptions propagate.
              Output must be unbound on entry and support patching. On return
              its buffer is unbound; false leaves an incomplete output object.
        @code
        std::ofstream file("values.sv", std::ios::binary);
        bm::streams_encoder output(file); // include bmfio.h for file I/O
        bm::sparse_vector_serializer<SV> serializer;
        bool ok = serializer.serialize(sv, output);
        if (ok) ok = output.finish();
        @endcode
    */
    template<class OUT>
    bool serialize(const SV& sv, OUT& out, const bvector_type* wire_null = 0);

    /** Get access to the underlying bit-vector serializer
        This access can be used to fine tune compression settings
        @sa bm::serializer::set_compression_level
    */
    bm::serializer<bvector_type>& get_bv_serializer() BMNOEXCEPT
        { return bvs_; }
        
    ///@}


protected:
    void build_xor_ref_vector(const SV& sv, bool skip_external_null);

    /** Prepare the presence digest for @p sv with optional @p wire_null.
        Return true when an externally attached NULL plane is omitted.
    */
    bool prepare_digest(const SV& sv, const bvector_type* wire_null);

    /** Select external or compute internal @p refs and @p model for @p sv.
        Exclude the NULL row from internal search when @p skip_null is true.
        Returned pointers borrow this writer or the configured external bindings.
    */
    void prepare_xor(const SV& sv, bool skip_null, const bv_ref_vector_type*& refs,
                     const xor_sim_model_type*& model);
/*
    static
    void build_plane_digest(bvector_type& digest_bv, const SV& sv);
*/
    typedef typename SV::remap_matrix_type  remap_matrix_type;

    /// serialize the remap matrix used for SV encoding
    void encode_remap_matrix(bm::encoder& enc, const SV& sv);

    /** Emit string remap metadata with safe flush boundaries.
        @param sv Source string vector.
        @param out Unbound output channel, unbound again on success.
        @return True if all remap bytes were accepted.
    */
    template<class OUT> bool encode_remap_stream(const SV& sv, OUT& out);

    typedef bm::heap_vector<unsigned, alloc_type, true> u32_vector_type;
    typedef bm::serializer<bvector_type>                serializer_type;
    typedef typename serializer_type::buffer            buffer_type;
    /** Encode @p sv metadata in @p data with @p digest_offset (zero to defer). */
    static void encode_header(unsigned char* data, const SV& sv, bm::id64_t digest_offset);

    /** Save the optional @p sv string dictionary in plan-owned @p remap. */
    void prepare_remap(const SV& sv, buffer_type& remap);

private:
    sparse_vector_serializer(const sparse_vector_serializer&) = delete;
    sparse_vector_serializer& operator=(const sparse_vector_serializer&) = delete;

    /** Write one plane using its effective preset and restore the main settings.
        @param bv Borrowed plane after any wire substitution.
        @param i Matrix row being emitted.
        @param null_idx NULL row index, zero for a non-nullable matrix.
        @param args Borrowed buffer and capacity or buffered output channel.
        @return Byte count for RAM output or success flag for channel output.
    */
    template<class... Args>
    auto serialize_plane(const bvector_type& bv, unsigned i, unsigned null_idx,
                         Args&... args);

    bm::serializer_compression_settings null_settings_; ///< Optional NULL preset.
    bool use_null_settings_ = false; ///< Follow the main level until overridden.

protected:
    bm::serializer<bvector_type>     bvs_;

    bvector_type                     plane_digest_bv_; ///< bv.digest of bit-planes
    buffer_type                      plane_digest_buf_; ///< serialization buf
    buffer_type                      stream_metadata_; ///< retained output metadata buffer
    bm::heap_vector<bm::id64_t, alloc_type, true> stream_offsets_; ///< BLOB-relative plane offsets
    u32_vector_type                  plane_off_vect_;

    u32_vector_type                  remap_rlen_vect_;
    // XOR compression member vars
    bool                             is_xor_ref_;
    bool                             serialize_external_null_ = false;
    bv_ref_vector_type               bv_ref_;
    xor_sim_model_type               sim_model_;
    const bv_ref_vector_type*        bv_ref_ptr_;
    const xor_sim_model_type*        sim_model_ptr_ = nullptr; ///< Borrowed external XOR model.
};

/**
    sparse vector de-serializer

*/
template<typename SV>
class sparse_vector_deserializer
{
public:
    typedef typename SV::bvector_type       bvector_type;
    typedef const bvector_type*             bvector_type_const_ptr;
    typedef bvector_type*                   bvector_type_ptr;
    typedef typename SV::value_type         value_type;
    typedef typename SV::size_type          size_type;
    typedef bm::sparse_vector_deserialization_index<bvector_type>
                                            deserialization_index_type;
    typedef typename bvector_type::allocator_type::allocator_pool_type allocator_pool_type;
    typedef typename bm::serializer<bvector_type>::bv_ref_vector_type bv_ref_vector_type;

public:
    sparse_vector_deserializer();
    ~sparse_vector_deserializer();

    /**
        Set deserialization finalization to force deserialized vectors into READONLY (or READWRITE) mode.
        Performance impact: Turning ON finalization will make deserialization a lit slower,
        because each bit-vector will be re-converted into new mode (READONLY).
        Following (search) operations may perform a bit faster.

        @param is_final - finalization code
                        (use bm::finalization::READONLY to produce an immutable vector)
     */
    void set_finalization(bm::finalization is_final);


    /** Set external XOR reference vectors
        (data frame referenece vectors)

        @param bv_ref_ptr - external reference vector
        if NULL - resets the use of reference
    */
    void set_xor_ref(bv_ref_vector_type* bv_ref_ptr);

    /**
        Attach an optional non-owning deserialization index for masked/gather
        deserialization. The caller owns the index and must keep it alive while
        it is attached to the deserializer.

        @param index - external index to use, or NULL to disable index-assisted deserialization
    */
    void set_deserialization_index(deserialization_index_type* index) BMNOEXCEPT
        { deserialization_index_ = index; deserialization_index_use_ = false; }

    /*! Enable use of attached deserialization index for masked deserialization. */
    void set_deserialization_index_use(bool enable = true) BMNOEXCEPT
        { deserialization_index_use_ = enable; }

    /*!
        Construct deserialization index for the serialized sparse vector.

        The method performs a dry deserialization pass to collect the information
        needed for later selective deserialization. Decoded temporary plane
        content is cleared immediately after every plane, and remap data is not loaded.

        @param index - [out] deserialization index to populate
        @param buf - input BLOB source memory pointer
    */
    void construct_deserialization_index(deserialization_index_type& index,
                                         const unsigned char* buf);

    /*!
        Deserialize sparse vector

        @param sv - [out] target sparse vector to populate
        @param buf - input BLOB source memory pointer
        @param clear_sv - if true clears the target vector (sv)

        @sa deserialize_range
    */
    void deserialize(SV& sv,
                     const unsigned char* buf,
                     bool clear_sv = true);

    /*!
        Deserialize sparse vector for the range [from, to]

        @param sv - [out] target sparse vector to populate
        @param buf - input BLOB  source memory pointer
        @param from - start vector index for deserialization range
        @param to - end vector index for deserialization range
        @param clear_sv - if true clears the target vector

    */
    void deserialize_range(SV& sv, const unsigned char* buf,
                           size_type from, size_type to,
                           bool clear_sv = true);

    /*!
        Better use deserialize_range()
        @sa deserialize_range
    */
    void deserialize(SV& sv, const unsigned char* buf,
                     size_type from, size_type to)
    {
        deserialize_range(sv, buf, from, to);
    }



    /*!
        Deserialize sparse vector using address mask vector
        Address mask defines (by set bits) which vector elements to be extracted
        from the compressed BLOB

        @param sv - [out] target sparse vector to populate
        @param buf - source memory pointer
        @param mask_bv - AND mask bit-vector (address gather vector)
    */
    void deserialize(SV& sv,
                     const unsigned char* buf,
                     const bvector_type& mask_bv)
    { idx_range_set_ = false;
      deserialize_sv(sv, buf, &mask_bv, true);
    }


    /*!
        Load serialization descriptor, create vectors but DO NOT perform full deserialization
        @param sv - [out] target sparse vector to populate
        @param buf - source memory pointer
    */
    void deserialize_structure(SV& sv,
                               const unsigned char* buf);


protected:
    typedef typename bvector_type::allocator_type      alloc_type;


    /// Deserialize header/version and other common info
    ///
    /// @return number of bit-planes
    ///
    unsigned load_header(bm::decoder& dec, SV& sv, unsigned char& matr_s_ser);

    void deserialize_sv(SV& sv, const unsigned char* buf,
                        const bvector_type* mask_bv,
                        bool clear_sv);


    /** Initialize storage using explicit logical extent when available.
        @param sv Destination whose internal serialized size has been read.
        @param size Serialized internal element count.
    */
    void resize_stream_target(SV& sv, size_type size);

    /** Validate RSC extent and rebuild derived indexes after decoding.
        @param sv Decoded target, with its complete NULL plane available.
    */
    void sync_stream_target(SV& sv);

    /// deserialize bit-vector planes
    void deserialize_planes(SV& sv, unsigned planes,
                            const unsigned char* buf,
                            const bvector_type* mask_bv = 0);

    /// deserialize bit-vector planes without an AND mask
    void deserialize_planes_nomask(SV& sv, unsigned planes,
                                   const unsigned char* buf);

    /// deserialize bit-vector planes using an AND mask
    void deserialize_planes_masked(SV& sv, unsigned planes,
                                   const unsigned char* buf,
                                   const bvector_type& mask_bv);

    /// load offset table
    void load_planes_off_table(const unsigned char* buf, bm::decoder& dec, unsigned planes);

    /// load offset table from attached deserialization index if available
    bool load_planes_off_table_from_index(unsigned planes);

    /// deserialize one plane and optionally build or use deserialization index entries
    size_t deserialize_plane_with_deserialization_index(
                    bvector_type& bv, const unsigned char* bv_buf_ptr,
                    unsigned plane_idx,
                    const bvector_type* block_digest_bv = 0);

    /// load NULL bit-plane (returns new planes count)
    int load_null_plane(SV& sv,
                        int planes,
                        const unsigned char* buf,
                        const bvector_type* mask_bv);

    template<bool V> struct bool_tag {};

    /// Return mutable deserialized NULL plane for variant-specific post-mask cleanup.
    bvector_type* get_deserialized_null_bvect(SV& sv)
    {
        return get_deserialized_null_bvect(
            sv, bool_tag<SV::is_rsc_support::value>(),
            bool_tag<SV::is_remap_support::value>());
    }

    /// RSC vectors share NULL state through rank-compressed ownership; no plane is masked here.
    template<bool remap>
    bvector_type* get_deserialized_null_bvect(SV&, bool_tag<true>, bool_tag<remap>)
        { return 0; }

    /// Return plain sparse-vector NULL plane decoded as the extra value-slice row.
    bvector_type* get_deserialized_null_bvect(SV& sv, bool_tag<false>, bool_tag<false>)
        { return sv.get_bmatrix().get_row(SV::sv_value_slices); }

    /// Return remapped sparse-vector NULL plane decoded through remap-aware storage.
    bvector_type* get_deserialized_null_bvect(SV& sv, bool_tag<false>, bool_tag<true>)
        { return sv.get_null_bvect(); }

    /// load string remap dict
    void load_remap(SV& sv, const unsigned char* remap_buf_ptr,
                    const unsigned char* blob);

    /** Decode remap metadata from a buffered source using checked primitives.
        @param sv Target string vector.
        @param in Bound input channel at the remap marker.
        @param buffer Input buffer owned by the caller; may grow for row lengths.
        @return True on successful decoding; stream failures return false.
    */
    template<class IN, class Buffer>
    bool load_remap_stream(SV& sv, IN& in, Buffer& buffer);

    /// throw error on incorrect deserialization
    static void raise_invalid_header();
    /// throw error on incorrect deserialization
    static void raise_invalid_64bit();
    /// throw error on incorrect deserialization
    static void raise_invalid_bitdepth();
    /// throw error on incorrect deserialization
    static void raise_invalid_format();
    /// throw error on incorrect deserialization
    static void raise_missing_remap_matrix();
    /// setup deserializers
    void setup_xor_compression();

    /// unset XOR compression vectors
    void clear_xor_compression();

private:
    sparse_vector_deserializer(const sparse_vector_deserializer&) = delete;
    sparse_vector_deserializer& operator=(const sparse_vector_deserializer&) = delete;

    typedef bm::heap_vector<unsigned, alloc_type, true> rlen_vector_type;

protected:
    bm::finalization                is_final_ = bm::finalization::UNDEFINED;
    const unsigned char*            remap_buf_ptr_ = 0;
    alloc_type                      alloc_;
    bm::word_t*                     temp_block_ = 0;
    allocator_pool_type             pool_;

    bvector_type                     plane_digest_bv_; // digest of bit-planes
    bm::id64_t                       sv_size_;
    bm::id64_t                       logical_size_ = 0; ///< Explicit logical extent.
    bool                             has_logical_size_ = false; ///< Header carries logical size.
    bm::id64_t                       header_size_ = 33; ///< Header plus optional extension bytes.
    bm::id64_t                       digest_offset_;

    bm::deserializer<bvector_type, bm::decoder> deserial_;
    bm::operation_deserializer<bvector_type>    op_deserial_;
    bm::rank_compressor<bvector_type>           rsc_compressor_;
    bvector_type                                not_null_mask_bv_;
    bvector_type                                rsc_mask_bv_;
    bvector_type                                mask_block_digest_bv_;
    ///< Scratch decode target for serialized NULL discarded by attached vectors.
    bvector_type                                null_decode_scratch_bv_;
    bm::heap_vector<size_t, alloc_type, true>   off_vect_;
    bm::heap_vector<unsigned, alloc_type, true>  off32_vect_;
    rlen_vector_type                            remap_rlen_vect_;
    deserialization_index_type*                deserialization_index_ = 0;
    bool                                        deserialization_index_use_ = false;

    // XOR compression variables
    bv_ref_vector_type              bv_ref_;         ///< reference vector
    bv_ref_vector_type*             bv_ref_ptr_ = 0; ///< external ref bit-vect

    // Range deserialization parameters
    bool                                        idx_range_set_ = false;
    size_type                                   idx_range_from_;
    size_type                                   idx_range_to_;
};


/*!
    \brief Acceleration index for selective sparse vector deserialization.

    The index is built once from a serialized sparse vector BLOB and can be
    attached to a deserializer to speed up masked/gather deserialization. It
    lets the deserializer seek directly to serialized regions needed by the
    requested element mask and skip unrelated data. The object is reusable for
    the same serialized BLOB. Rebuild it whenever the serialized data changes.

    \ingroup svserial
*/
template<typename BV>
class sparse_vector_deserialization_index
{
public:
    typedef BV                                               bvector_type;
    typedef typename bvector_type::allocator_type            allocator_type;
    typedef bm::deserializer<BV, bm::decoder>                deserializer_type;
    typedef typename deserializer_type::deserialization_index_type row_type;
    typedef typename row_type::marker_offset_type             offset_type;
    typedef bm::heap_vector<row_type, allocator_type, false> row_vector_type;
    typedef bm::heap_vector<size_t, allocator_type, true>     plane_offset_vector_type;

public:
    /** Compare all stored metadata and child indexes. @param other Reference index. @return Equality. */
    bool equal(const sparse_vector_deserialization_index& other) const BMNOEXCEPT;
    /** Exchange complete index state. @param other Index to exchange. */
    void swap(sparse_vector_deserialization_index& other) BMNOEXCEPT;
    template<class T> friend class sparse_vector_deserialization_index_serializer;
    template<class T> friend class sparse_vector_deserialization_index_deserializer;
    /*!
        \brief Reset the index and allocate rows for serialized sparse-vector planes.

        Existing index content is discarded. Empty row containers are created for
        every plane expected in the serialized sparse vector.

        \param rows - number of plane rows to prepare in the index
    */
    void reset(unsigned rows);

    /*!
        \brief Return number of plane rows stored in the index.

        \return number of indexed plane rows
    */
    unsigned rows() const BMNOEXCEPT;

    /** Get the full plane BLOB length, including for marker-free ID lists.
        @param row Zero-based plane index.
        @return Serialized bytes, or zero for an absent or out-of-range plane.
    */
    size_t plane_serialized_size(unsigned row) const BMNOEXCEPT
        { return row < rows_.size() ? rows_[row].serialized_size() : 0; }

    /*!
        \brief Create or replace an index row for a serialized plane.

        The requested row is cleared before it is returned. If the requested row
        is beyond the current index size, the index is expanded to include it.

        \param row - zero-based sparse-vector plane index
        \return mutable row used to collect deserialization offsets for the plane
    */
    row_type* construct_row(unsigned row);

    /*!
        \brief Get a mutable index row for a serialized plane.

        Empty and out-of-range rows are reported as NULL.

        \param row - zero-based sparse-vector plane index
        \return mutable row pointer, or NULL when the row has no index entries
    */
    row_type* get_row(unsigned row) BMNOEXCEPT;

    /*!
        \brief Get a read-only index row for a serialized plane.

        Empty and out-of-range rows are reported as NULL.

        \param row - zero-based sparse-vector plane index
        \return const row pointer, or NULL when the row has no index entries
    */
    const row_type* get_row(unsigned row) const BMNOEXCEPT;

    /*!
        \brief Count serialized offset entries collected in the index.

        \param non_empty_rows - optional output for the number of rows with entries
        \return total number of offset entries in all index rows
    */
    size_t count_offsets(unsigned* non_empty_rows = 0) const BMNOEXCEPT;

    /*!
        \brief Count collected serialized stream bookmarks.

        \param non_empty_rows - optional output for the number of rows with bookmarks
        \return total number of bookmark entries in all index rows
    */
    size_t count_bookmarks(unsigned* non_empty_rows = 0) const BMNOEXCEPT;

    /*! Store sparse-vector plane offsets decoded from the serialized stream. */
    void set_plane_offsets(const plane_offset_vector_type& offsets,
                           size_t digest_offset,
                           size_t remap_offset = 0);

    /*! Return true if the index has cached sparse-vector plane offsets. */
    bool has_plane_offsets() const BMNOEXCEPT;

    /*! Return cached plane offset by row index. */
    size_t plane_offset(unsigned row) const BMNOEXCEPT;

    /*! Return cached plane-offset table digest offset. */
    size_t digest_offset() const BMNOEXCEPT;

    /*! Store serialized remap matrix offset. */
    void set_remap_offset(size_t remap_offset) BMNOEXCEPT;

    /*! Return serialized remap matrix offset, or 0 if it is not cached. */
    size_t remap_offset() const BMNOEXCEPT;

    /*!
        \brief Release unused row capacity after index construction.

        This compacts index memory after the deserializer has collected all
        offset entries for the serialized BLOB.
    */
    void optimize();

    /*!
        \brief Estimate memory used by this deserialization index.

        \return approximate memory footprint in bytes, including row containers
    */
    size_t memory_used() const BMNOEXCEPT;

protected:
    row_vector_type          rows_;
    plane_offset_vector_type plane_offsets_;
    size_t                   digest_offset_ = 0;
    size_t                   remap_offset_ = 0;
};

/** @internal Bounded transport and fixed-width framing for composite indexes. */
namespace sv_di_detail
{
/** Require valid composite metadata. @param ok Validity condition. */
inline void require(bool ok)
{
    if (!ok)
    {
#ifndef BM_NO_STL
        throw std::logic_error("BM: sparse-vector index format");
#else
        BM_THROW(BM_ERR_SERIALFORMAT);
#endif
    }
}
/** Checked byte-count addition. @param a First count. @param b Second count. @return Sum. */
inline size_t add(size_t a, size_t b)
{
    require(b <= size_t(-1) - a); return a + b;
}
/** Decode a portable unsigned field. @param p Eight little-endian bytes. @return Value. */
inline bm::id64_t get64(const unsigned char* p)
{
    bm::id64_t n = 0;
    for (unsigned i = 0; i < 8; ++i) n |= bm::id64_t(p[i]) << (i * 8);
    return n;
}
/** Encode a portable unsigned field. @param p Eight writable bytes. @param n Value. */
inline void put64(unsigned char* p, bm::id64_t n)
{
    for (unsigned i = 0; i < 8; ++i) p[i] = (unsigned char)(n >> (i * 8));
}
/** Bounded memory output. */
struct memory_output
{
    unsigned char* data; ///< Caller storage.
    size_t capacity; ///< Available bytes.
    size_t pos = 0; ///< Bytes written.
    /** Write bytes. @param p Source. @param n Length. @return True on success. */
    bool write(const unsigned char* p, size_t n)
    {
        require(n <= capacity - pos); ::memcpy(data + pos, p, n); pos += n; return true;
    }
    /** Patch prior bytes. @param at Offset. @param p Source. @param n Length. @return True on success. */
    bool patch(size_t at, const unsigned char* p, size_t n)
    {
        require(at <= pos && n <= pos - at); ::memcpy(data + at, p, n); return true;
    }
};
/** Bounded memory input. */
struct memory_input
{
    const unsigned char* data; ///< Caller bytes.
    size_t remaining; ///< Unconsumed extent.
    size_t pos = 0; ///< Bytes consumed.
    /** Read bytes. @param p Destination. @param n Length. @return True on success. */
    bool read(unsigned char* p, size_t n)
    {
        require(n <= remaining); ::memcpy(p, data + pos, n); pos += n; remaining -= n; return true;
    }
};
/** Write an unsigned field. @tparam OUT Transport. @param out Output. @param n Value. @return Success. */
template<class OUT> bool write64(OUT& out, bm::id64_t n)
{
    unsigned char b[8]; put64(b, n); return out.write(b, 8);
}
/** Read an unsigned size field. @tparam IN Transport. @param in Input. @param n Result. @return Success. */
template<class IN> bool read_size(IN& in, size_t& n)
{
    unsigned char b[8]; if (!in.read(b, 8)) return false;
    bm::id64_t v = get64(b); require(v <= bm::id64_t(size_t(-1))); n = size_t(v); return true;
}
/** Write framing with a size placeholder. @tparam OUT Transport. @param out Output.
    @param compact Omit signature/version. @param kind Sparse=1, float=2. @return Success. */
template<class OUT> bool begin(OUT& out, bool compact, unsigned kind)
{
    unsigned char b[12] = {'S', 'I', 1, (unsigned char)kind};
    return out.write(b + (compact ? 4 : 0), compact ? 8 : 12);
}
/** Complete framing. @tparam OUT Transport. @param out Output. @param start Record start.
    @param compact Framing mode. @return Record byte count, or zero on I/O failure. */
template<class OUT> size_t finish(OUT& out, size_t start, bool compact)
{
    size_t n = out.pos - start; unsigned char b[8]; put64(b, n);
    return out.patch(start + (compact ? 0 : 4), b, 8) ? n : 0;
}
/** Read framing and bound the remaining record. @tparam IN Transport. @param in Input.
    @param compact Framing mode. @param kind Expected kind. @param tail Bytes beyond record.
    @return True on successful I/O. */
template<class IN> bool begin_read(IN& in, bool compact, unsigned kind, size_t& tail)
{
    const size_t available = in.remaining, h = compact ? 8 : 12;
    require(available >= h);
    if (!compact)
    {
        unsigned char b[4]; if (!in.read(b, 4)) return false;
        require(b[0] == 'S' && b[1] == 'I' && b[2] == 1 && b[3] == kind);
    }
    size_t n; if (!read_size(in, n)) return false;
    require(n >= h && n <= available); tail = available - n; in.remaining = n - h; return true;
}
} // namespace sv_di_detail

/** Persist a sparse-vector index, including cached offsets and compact bvector rows.
    Applies to signed/unsigned, RSC and string vectors sharing BV.
    Version 1 uses little-endian framing and the existing compact bvector index codec.
    Standalone framing is SI, version=1, kind=1, followed by a 64-bit record size.
    Compact framing retains only the record size and requires a versioned parent.
    The payload stores 64-bit row count, cached-offset count, digest and remap
    offsets, then the cached offsets. Each row has a 64-bit length followed by
    a compact bvector index record. A zero length denotes a default empty row;
    marker-empty rows with a source BLOB size still carry a child record.
    Offsets are relative to their original data BLOBs and are never rebased.
    Persistence does not establish that an index belongs to a particular BLOB.
    Stream overloads (bmfio.h) require seekable input/output and buffer only one
    child index at a time; output stream completion remains caller-owned.
    @tparam BV Bvector type.
*/
template<class BV> class sparse_vector_deserialization_index_serializer
{
public:
    typedef sparse_vector_deserialization_index<BV> index_type; ///< Source index.
    typedef typename deserialization_index_serializer<BV>::buffer buffer; ///< Allocator-backed bytes.
    /** Set child compression. @param level Bvector index compression level. */
    void set_compression_level(unsigned level) { child_.set_compression_level(level); }
    /** Set framing. @param compact True when embedded in a versioned parent. */
    void set_compact(bool compact) BMNOEXCEPT { compact_ = compact; }
    /** Bound output memory. @param index Source. @return Conservative bytes. */
    size_t max_serialize_mem(const index_type& index) const;
    /** Encode into caller memory. @param index Source. @param data Output.
        @param capacity Available bytes. @return Encoded bytes. */
    size_t serialize(const index_type& index, unsigned char* data, size_t capacity);
    /** Encode into managed memory. @param index Source. @param data Output. @return Encoded bytes. */
    size_t serialize(const index_type& index, buffer& data);
#ifndef BM_NO_STL
    /** Encode to a seekable stream; definition in bmfio.h. Does not flush the stream.
        @param index Source. @param stream Output at record start.
        @return Encoded bytes, or zero on I/O failure; stream exceptions propagate. */
    size_t serialize(const index_type& index, std::ostream& stream);
#endif
    /** @internal Shared transport encoding. @tparam OUT Transport. @param index Source.
        @param out Output adapter. @return Encoded bytes, or zero on I/O failure. */
    template<class OUT> size_t serialize_to(const index_type& index, OUT& out);
private:
    bool compact_ = false; ///< Omit standalone signature when nested.
    deserialization_index_serializer<BV> child_; ///< Existing row codec.
    buffer scratch_; ///< Reused child-record memory.
};

/** Transactional bounded restore of a sparse-vector index. @tparam BV Bvector type. */
template<class BV> class sparse_vector_deserialization_index_deserializer
{
public:
    typedef sparse_vector_deserialization_index<BV> index_type; ///< Destination index.
    /** Set expected framing. @param compact True for an embedded record. */
    void set_compact(bool compact) BMNOEXCEPT { compact_ = compact; }
    /** Restore one record; failures preserve index. @param index Destination.
        @param data Input. @param size Available bytes. @return Consumed bytes. */
    size_t deserialize(index_type& index, const unsigned char* data, size_t size);
#ifndef BM_NO_STL
    /** Restore from a seekable stream; definition in bmfio.h. Success leaves it after the record.
        @param index Destination, unchanged on failure. @param stream Input at record start.
        @return Consumed bytes, or zero on I/O failure; format/stream exceptions propagate. */
    size_t deserialize(index_type& index, std::istream& stream);
#endif
    /** @internal Shared transport decoding. @tparam IN Transport. @param index Destination.
        @param in Input adapter. @return Consumed bytes, or zero on I/O failure. */
    template<class IN> size_t deserialize_from(index_type& index, IN& in);
private:
    bool compact_ = false; ///< Expected framing.
    deserialization_index_deserializer<BV> child_; ///< Existing row decoder.
    typename deserialization_index_serializer<BV>::buffer scratch_; ///< Reused child-record memory.
};



/*!
    \brief Serialize sparse vector into a memory buffer(s) structure
 
    \param sv         - sparse vector to serialize
    \param sv_layout  - buffer structure to keep the result
    \param temp_block - temporary buffer 
                        (allocate with BM_DECLARE_TEMP_BLOCK(x) for speed)
    
    \ingroup svserial
    
    @sa serialization_flags
    @sa sparse_vector_deserializer
*/
template<class SV>
void sparse_vector_serialize(
                const SV&                        sv,
                sparse_vector_serial_layout<SV>& sv_layout,
                bm::word_t*                      temp_block = 0)
{
    (void)temp_block;
    bm::sparse_vector_serializer<SV> sv_serializer;
//    sv_serializer.enable_xor_compression();
    sv_serializer.serialize(sv, sv_layout);
}

// -------------------------------------------------------------------------

/*!
    \brief Deserialize sparse vector
    \param sv         - target sparse vector
    \param buf        - source memory buffer
    \param temp_block - temporary block buffer to avoid re-allocations
 
    \return 0  (error processing via std::logic_error)
 
    \ingroup svserial
    @sa sparse_vector_deserializer
*/
template<class SV>
int sparse_vector_deserialize(SV& sv,
                              const unsigned char* buf,
                              bm::word_t* temp_block=0)
{
    (void)temp_block;
    bm::sparse_vector_deserializer<SV> sv_deserializer;
    sv_deserializer.deserialize(sv, buf);
    return 0;
}

// -------------------------------------------------------------------------

/**
    Seriaizer for compressed collections
*/
template<class CBC>
class compressed_collection_serializer
{
public:
    typedef CBC                                  compressed_collection_type;
    typedef typename CBC::bvector_type           bvector_type;
    typedef typename CBC::buffer_type            buffer_type;
    typedef typename CBC::statistics             statistics_type;
    typedef typename CBC::address_resolver_type  address_resolver_type;
    
public:
    void serialize(const CBC&    buffer_coll,
                   buffer_type&  buf,
                   bm::word_t*   temp_block = 0);
};

/**
    Deseriaizer for compressed collections
*/
template<class CBC>
class compressed_collection_deserializer
{
public:
    typedef CBC                                  compressed_collection_type;
    typedef typename CBC::bvector_type           bvector_type;
    typedef typename bvector_type::allocator_type allocator_type;
    typedef typename CBC::buffer_type            buffer_type;
    typedef typename CBC::statistics             statistics_type;
    typedef typename CBC::address_resolver_type  address_resolver_type;
    typedef typename CBC::container_type         container_type;

public:
    int deserialize(CBC&                 buffer_coll,
                    const unsigned char* buf,
                    bm::word_t*          temp_block=0);
};


// -------------------------------------------------------------------------

/**
    \brief Serialize compressed collection into memory buffer

Serialization format:


<pre>
 | MAGIC_HEADER | ADDRESS_BITVECTROR | LIST_OF_BUFFER_SIZES | BUFFER(s)
 
   MAGIC_HEADER:
   BYTE+BYTE: Magic-signature 'BM' or 'BC'
   BYTE : Byte order ( 0 - Big Endian, 1 - Little Endian)
 
   ADDRESS_BITVECTROR:
   INT64: address bit-vector size
   [memblock]: serialized address bit-vector
 
   LIST_OF_BUFFER_SIZES:
   INT64 - buffer sizes count
   INT32 - buffer size 0
   INT32 - buffer size 1
   ...
 
   BUFFERS:
   [memblock]: block0
   [memblock]: block1
   ...
 
</pre>
*/

template<class CBC>
void compressed_collection_serializer<CBC>::serialize(const CBC&    buffer_coll,
                                                      buffer_type&  buf,
                                                      bm::word_t*   temp_block)
{
    statistics_type st;
    buffer_coll.calc_stat(&st);

    buf.resize(st.max_serialize_mem);
    
    // ptr where bit-planes start
    unsigned char* buf_ptr = buf.data();
    
    bm::encoder enc(buf.data(), buf.capacity());
    ByteOrder bo = globals<true>::byte_order();
    enc.put_8('B');
    enc.put_8('C');
    enc.put_8((unsigned char)bo);
    
    unsigned char* mbuf1 = enc.get_pos(); // bookmark position
    enc.put_64(0);  // address vector size (reservation)

    buf_ptr = enc.get_pos();

    const address_resolver_type& addr_res = buffer_coll.resolver();
    const bvector_type& bv = addr_res.get_bvector();
    {
        bm::serializer<bvector_type > bvs(temp_block);
        bvs.gap_length_serialization(false);

        size_t addr_bv_size = bvs.serialize(bv, buf_ptr, buf.size());
        buf_ptr += addr_bv_size;

        enc.set_pos(mbuf1); // rewind to bookmark
        enc.put_64(addr_bv_size); // save the address vector size
    }
    enc.set_pos(buf_ptr); // restore stream position
    size_t coll_size = buffer_coll.size();
    
    enc.put_64(coll_size);
    
    // pass 1 (save buffer sizes)
    {
        for (unsigned i = 0; i < buffer_coll.size(); ++i)
        {
            const buffer_type& cbuf = buffer_coll.get(i);
            size_t sz = cbuf.size();
            enc.put_64(sz);
        } // for i
    }
    // pass 2 (save buffers)
    {
        for (unsigned i = 0; i < buffer_coll.size(); ++i)
        {
            const buffer_type& cbuf = buffer_coll.get(i);
            size_t sz = cbuf.size();
            enc.memcpy(cbuf.buf(), sz);
        } // for i
    }
    buf.resize(enc.size());
}

// -------------------------------------------------------------------------
template<class CBC>
int compressed_collection_deserializer<CBC>::deserialize(
                                CBC&                 buffer_coll,
                                const unsigned char* buf,
                                bm::word_t*          temp_block)
{
    // TODO: implement correct processing of byte-order corect deserialization
    //    ByteOrder bo_current = globals<true>::byte_order();
    
    bm::decoder dec(buf);
    unsigned char h1 = dec.get_8();
    unsigned char h2 = dec.get_8();

    BM_ASSERT(h1 == 'B' && h2 == 'C');
    if (h1 != 'B' && h2 != 'C')  // no magic header? issue...
    {
        return -1;
    }
    //unsigned char bv_bo =
        dec.get_8();

    // -----------------------------------------
    // restore address resolver
    //
    bm::id64_t addr_bv_size = dec.get_64();
    
    const unsigned char* bv_buf_ptr = dec.get_pos();
    
    address_resolver_type& addr_res = buffer_coll.resolver();
    bvector_type& bv = addr_res.get_bvector();
    bv.clear();
    
    bm::deserialize(bv, bv_buf_ptr, temp_block);
    addr_res.sync();
    
    typename bvector_type::size_type addr_cnt = bv.count();
    dec.seek((int)addr_bv_size);
    
    // -----------------------------------------
    // read buffer sizes
    //
    bm::id64_t coll_size = dec.get_64();
    if (coll_size != addr_cnt)
    {
        return -2; // buffer size collection does not match address vector
    }
    
    typedef size_t vect_size_type;
    bm::heap_vector<bm::id64_t, allocator_type, true> buf_size_vec;

	buf_size_vec.resize(vect_size_type(coll_size));
    {
        for (unsigned i = 0; i < coll_size; ++i)
        {
            bm::id64_t sz = dec.get_64();
            buf_size_vec[i] = sz;
        } // for i
    }

    {
        container_type& buf_vect = buffer_coll.container();
        buf_vect.resize(vect_size_type(coll_size));
        for (unsigned i = 0; i < coll_size; ++i)
        {
            bm::id64_t sz = buf_size_vec[i];
            buffer_type& b = buf_vect.at(i);
            b.resize(sz);
            dec.memcpy(b.data(), size_t(sz));
        } // for i
    }
    buffer_coll.sync();
    return 0;
}

// -------------------------------------------------------------------------
// sparse_vector_deserialization_index methods
// -------------------------------------------------------------------------

template<typename BV>
void sparse_vector_deserialization_index<BV>::reset(unsigned rows)
{
    rows_.resize(rows);
    for (unsigned i = 0; i < rows; ++i)
        rows_[i].clear();
    plane_offsets_.reset();
    digest_offset_ = 0;
    remap_offset_ = 0;
}

// -------------------------------------------------------------------------

template<typename BV>
unsigned sparse_vector_deserialization_index<BV>::rows() const BMNOEXCEPT
{
    return unsigned(rows_.size());
}

// -------------------------------------------------------------------------

template<typename BV>
typename sparse_vector_deserialization_index<BV>::row_type*
sparse_vector_deserialization_index<BV>::construct_row(unsigned row)
{
    if (row >= rows_.size())
        rows_.resize(row + 1);
    rows_[row].clear();
    return &rows_[row];
}

// -------------------------------------------------------------------------

template<typename BV>
typename sparse_vector_deserialization_index<BV>::row_type*
sparse_vector_deserialization_index<BV>::get_row(unsigned row) BMNOEXCEPT
{
    return (row < rows_.size() && !rows_[row].empty()) ? &rows_[row] : 0;
}

// -------------------------------------------------------------------------

template<typename BV>
const typename sparse_vector_deserialization_index<BV>::row_type*
sparse_vector_deserialization_index<BV>::get_row(unsigned row) const BMNOEXCEPT
{
    return (row < rows_.size() && !rows_[row].empty()) ? &rows_[row] : 0;
}

// -------------------------------------------------------------------------

template<typename BV>
size_t sparse_vector_deserialization_index<BV>::count_offsets(
                                    unsigned* non_empty_rows) const BMNOEXCEPT
{
    size_t count = 0;
    unsigned non_empty = 0;
    for (unsigned i = 0; i < rows_.size(); ++i)
    {
        size_t sz = rows_[i].size();
        if (sz)
        {
            ++non_empty;
            count += sz;
        }
    }
    if (non_empty_rows)
        *non_empty_rows = non_empty;
    return count;
}

// -------------------------------------------------------------------------

template<typename BV>
size_t sparse_vector_deserialization_index<BV>::count_bookmarks(
                                    unsigned* non_empty_rows) const BMNOEXCEPT
{
    size_t count = 0;
    unsigned non_empty = 0;
    for (unsigned i = 0; i < rows_.size(); ++i)
    {
        size_t sz = rows_[i].bookmark_size();
        if (sz)
        {
            ++non_empty;
            count += sz;
        }
    }
    if (non_empty_rows)
        *non_empty_rows = non_empty;
    return count;
}

// -------------------------------------------------------------------------

template<typename BV>
void sparse_vector_deserialization_index<BV>::set_plane_offsets(
                                const plane_offset_vector_type& offsets,
                                size_t digest_offset,
                                size_t remap_offset)
{
    plane_offsets_.resize(unsigned(offsets.size()));
    for (unsigned i = 0; i < offsets.size(); ++i)
        plane_offsets_[i] = offsets[i];
    digest_offset_ = digest_offset;
    remap_offset_ = remap_offset;
}

// -------------------------------------------------------------------------

template<typename BV>
bool sparse_vector_deserialization_index<BV>::has_plane_offsets() const BMNOEXCEPT
{
    return !plane_offsets_.empty();
}

// -------------------------------------------------------------------------

template<typename BV>
size_t sparse_vector_deserialization_index<BV>::plane_offset(unsigned row) const BMNOEXCEPT
{
    return (row < plane_offsets_.size()) ? plane_offsets_[row] : 0;
}

// -------------------------------------------------------------------------

template<typename BV>
size_t sparse_vector_deserialization_index<BV>::digest_offset() const BMNOEXCEPT
{
    return digest_offset_;
}

// -------------------------------------------------------------------------

template<typename BV>
void sparse_vector_deserialization_index<BV>::set_remap_offset(
                                                    size_t remap_offset) BMNOEXCEPT
{
    remap_offset_ = remap_offset;
}

// -------------------------------------------------------------------------

template<typename BV>
size_t sparse_vector_deserialization_index<BV>::remap_offset() const BMNOEXCEPT
{
    return remap_offset_;
}

// -------------------------------------------------------------------------

template<typename BV>
void sparse_vector_deserialization_index<BV>::optimize()
{
    for (unsigned i = 0; i < rows_.size(); ++i)
    {
        row_type& row = rows_[i];
        row.optimize();
    }
}

// -------------------------------------------------------------------------

template<typename BV>
size_t sparse_vector_deserialization_index<BV>::memory_used() const BMNOEXCEPT
{
    size_t mem = sizeof(*this) + rows_.capacity() * sizeof(row_type);
    mem += plane_offsets_.capacity() * sizeof(size_t);
    for (unsigned i = 0; i < rows_.size(); ++i)
        mem += rows_[i].memory_used();
    return mem;
}

// -------------------------------------------------------------------------
// sparse_vector_serializer methods
// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_serializer<SV>::copy_settings_from(
                                    const sparse_vector_serializer& src)
{
    if (this == &src)
    {
        return;
    }
    // The plane encoder can hold temporary bindings owned by the source.
    // Only the sparse serializer's external bindings may be shared.
    bvs_.set_ref_vectors(nullptr);
    bvs_.copy_options_from(src.bvs_);
    null_settings_ = src.null_settings_;
    use_null_settings_ = src.use_null_settings_;
    serialize_external_null_ = src.serialize_external_null_;
    is_xor_ref_ = src.is_xor_ref_;
    bv_ref_ptr_ = src.bv_ref_ptr_;
    sim_model_ptr_ = bv_ref_ptr_ ? src.sim_model_ptr_ : nullptr;
}

template<typename SV>
void sparse_vector_serializer<SV>::set_compression_level(unsigned level) BMNOEXCEPT
{
    if (level <= bm::set_compression_max)
    {
        bvs_.set_compression_level(level);
        use_null_settings_ = false;
    }
}

template<typename SV>
void sparse_vector_serializer<SV>::set_null_compression_level(unsigned level) BMNOEXCEPT
{
    if (level <= bm::set_compression_max)
    {
        null_settings_.init(level);
        use_null_settings_ = true;
    }
}

template<typename SV>
template<class... Args>
auto sparse_vector_serializer<SV>::serialize_plane(
    const bvector_type& bv, unsigned i, unsigned null_idx, Args&... args)
{
    if (!null_idx || i != null_idx ||
        get_null_compression_level() == get_compression_level())
    {
        return bvs_.serialize(bv, args...);
    }

    /** @internal Restore even on a failed stream write or a throwing observer.
        The public level setter would discard custom options and statistics.
    */
    struct settings_guard
    {
        bm::serializer_compression_settings& active; ///< Borrowed serializer settings.
        bm::serializer_compression_settings saved; ///< Main preset with overrides.

        /// Restore the active settings without resetting counters or scratch.
        ~settings_guard() { active = saved; }
    } guard = { bvs_.settings_.compression, bvs_.settings_.compression };
    guard.active = null_settings_;
    return bvs_.serialize(bv, args...);
}

template<typename SV>
sparse_vector_serializer<SV>::sparse_vector_serializer()
: bv_ref_ptr_(0)
{
    bvs_.gap_length_serialization(false);
    #ifdef BMXORCOMP
        is_xor_ref_ = true;
    #else
        is_xor_ref_ = false;
    #endif
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_serializer<SV>::set_xor_ref(
                          const bv_ref_vector_type* bv_ref_ptr) BMNOEXCEPT
{
    bv_ref_ptr_ = bv_ref_ptr;
    is_xor_ref_ = bool(bv_ref_ptr);
    sim_model_ptr_ = 0;
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_serializer<SV>::set_xor_ref(bool is_enabled) BMNOEXCEPT
{
    bv_ref_ptr_ = 0; // reset external ref.vector
    is_xor_ref_ = is_enabled;
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_serializer<SV>::compute_sim_model(
                                xor_sim_model_type& sim_model,
                                const bv_ref_vector_type& ref_vect,
                                const xor_sim_params& params)
{
    bvs_.compute_sim_model(sim_model, ref_vect, params);
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_serializer<SV>::set_sim_model(
                const xor_sim_model_type* sim_model) BMNOEXCEPT
{
    sim_model_ptr_ = sim_model;
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_serializer<SV>::build_xor_ref_vector(
                                        const SV& sv, bool skip_external_null)
{
    bv_ref_.reset();
    const auto& bmatr = sv.get_bmatrix();
    unsigned rows = (unsigned)bmatr.rows();
    unsigned null_idx = unsigned(bmatr.get_null_idx());
    for (unsigned r = 0; r < rows; ++r)
    {
        if (skip_external_null && r == null_idx)
            continue;
        if (bvector_type_const_ptr bv = bmatr.get_row(r))
            bv_ref_.add(bv, r);
    }
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_serializer<SV>::encode_remap_matrix(bm::encoder& enc,
                                             const SV& sv)
{
    const typename SV::remap_matrix_type* rm = sv.get_remap_matrix();
    BM_ASSERT(rm);

    const remap_matrix_type& rmatr = *rm;

    size_t rows = rmatr.rows();
    size_t cols = rmatr.cols();

    BM_ASSERT(cols <= 256);
    BM_ASSERT(rows <= ~0u);

    // compute CSR capacity vector
    remap_rlen_vect_.resize(0);
    for (size_t r = 0; r < rows; ++r)
    {
        const unsigned char* BMRESTRICT remap_row = rmatr.row(r);
        size_t cnt = bm::count_nz(remap_row, cols);
        if (!cnt)
            break;
        remap_rlen_vect_.push_back(unsigned(cnt));
    } // for r

    rows = remap_rlen_vect_.size(); // effective rows in the remap table

    size_t csr_size_max = rows * sizeof(bm::gap_word_t);
    for (size_t r = 0; r < rows; ++r)
    {
        unsigned rl = remap_rlen_vect_[r];
        csr_size_max += rl * 2;
    } // for r

    size_t remap_size = sv.remap_size();

    if (remap_size < csr_size_max)
    {
        const unsigned char* matrix_buf = sv.get_remap_buffer();
        BM_ASSERT(matrix_buf);
        BM_ASSERT(remap_size);

        enc.put_8('R');
        enc.put_64(remap_size);
        enc.memcpy(matrix_buf, size_t(remap_size));
    }
    else
    {
        enc.put_8('C'); // Compressed sparse row (CSR)
        enc.put_32(unsigned(rows));
        enc.put_16(bm::gap_word_t(cols)); // <= 255 chars

        {
            bm::bit_out<bm::encoder> bo(enc);
            for (size_t r = 0; r < rows; ++r)
            {
                unsigned rl = remap_rlen_vect_[r];
                bo.gamma(rl);
            } // for r
        }

        for (size_t r = 0; r < rows; ++r)
        {
            const unsigned char* BMRESTRICT row = rmatr.row(r);
            for (size_t j = 0; j < cols; ++j)
            {
                unsigned char v = row[j];
                if (v)
                {
                    enc.put_8((unsigned char)j);
                    enc.put_8(v);
                }
            } // for j
        } // for r
    }

    enc.put_8('E'); // end of matrix (integrity check token)
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_serializer<SV>::serialize(const SV&  sv,
                      sparse_vector_serial_layout<SV>&  sv_layout)
{
    bvs_.allow_stat_reset(false); // stats accumulate mode for all bit-slices
    bvs_.reset_compression_stats();

    const auto& bmatr = sv.get_bmatrix();
    unsigned planes = (unsigned)bmatr.rows();
    const unsigned null_idx = unsigned(bmatr.get_null_idx());
    const bool skip_external_null = sv.is_null_external() &&
                                    !serialize_external_null_ && null_idx;

    bmatr.build_plane_digest(plane_digest_bv_);
    if (skip_external_null)
        plane_digest_bv_.clear_bit_no_check(null_idx);
    plane_digest_bv_.optimize();


    bvs_.set_ref_vectors(0); // disable possible XOR compression for offs.bv
    bvs_.serialize(plane_digest_bv_, plane_digest_buf_);

    sv_layout.resize_slices(planes);

    // ----------------------------------------------------
    // memory pre-reservation
    //
    typename SV::statistics sv_stat;
    sv.calc_stat(&sv_stat);
    sv_stat.max_serialize_mem += plane_digest_buf_.size() + (8 * planes) + 8;
    unsigned char* buf = sv_layout.reserve(sv_stat.max_serialize_mem);

    // ----------------------------------------------------
    //
    bm::encoder enc(buf, sv_layout.capacity());

    // header size in bytes
    unsigned h_size = 1 + 1 +        // "BM" or "BC" (magic header)
                      1 +            // byte-order
                      1 +            // number of bit-planes (for vector)
                      8 +            // size (internal 64-bit)
                      8 +            // offset to digest (64-bit)
                      4; //  reserve
    // for large plane matrixes
    {
        h_size += 1 + // version number
                  8;  // number of planes (64-bit)
    }

    h_size += 8; // reserved word becomes extension length

    // ----------------------------------------------------
    // Setup XOR reference compression
    //
    if (is_xor_ref())
    {
        if (bv_ref_ptr_) // use external reference
        {
            // ref vector and similarity model, both must(!) be set
            BM_ASSERT(sim_model_ptr_);
            bvs_.set_ref_vectors(bv_ref_ptr_);
            bvs_.set_sim_model(sim_model_ptr_);
        }
        else
        {
            bm::xor_sim_params xs_params;
            build_xor_ref_vector(sv, skip_external_null);
            bvs_.set_ref_vectors(&bv_ref_);
            if (bvs_.compute_sim_model(sim_model_, bv_ref_, xs_params))
                bvs_.set_sim_model(&sim_model_);
        }
    }

    // ----------------------------------------------------
    // Serialize all bvector planes
    //

    ::memset(buf, 0, h_size);
    unsigned char* buf_ptr = buf + h_size; // ptr where planes start (start+hdr)

    for (unsigned i = 0; i < planes; ++i)
    {
        typename SV::bvector_type_const_ptr bv = bmatr.row(i);
        if (skip_external_null && i == null_idx)
        {
            BM_ASSERT(!plane_digest_bv_.test(i));
            sv_layout.set_plane(i, 0, 0);
            continue;
        }
        if (!bv)  // empty plane
        {
            BM_ASSERT(!plane_digest_bv_.test(i));
            sv_layout.set_plane(i, 0, 0);
            continue;
        }
        BM_ASSERT(plane_digest_bv_.test(i));
        if (is_xor_ref())
        {
            unsigned idx;
            if (bv_ref_ptr_) // use external reference
                idx = (unsigned)bv_ref_ptr_->find_bv(bv);
            else
                idx = (unsigned)bv_ref_.find_bv(bv);
            BM_ASSERT(idx != bv_ref_.not_found());
            bvs_.set_curr_ref_idx(idx);
        }
        size_t buf_size = size_t(serialize_plane(*bv, i, null_idx, buf_ptr,
                                                 sv_stat.max_serialize_mem));
#ifdef BM_TRACE_SV_DESERIAL
        if (i == 43)
        {
            std::cout << "SV serialize trace plane=43, offset="
                      << (unsigned long long)(buf_ptr - buf)
                      << ", size=" << (unsigned long long)buf_size
                      << std::endl;
        }
#endif
        
        sv_layout.set_plane(i, buf_ptr, buf_size);
        buf_ptr += buf_size;
        if (sv_stat.max_serialize_mem > buf_size)
        {
            sv_stat.max_serialize_mem -= buf_size;
            continue;
        }
        BM_ASSERT(0); // TODO: throw an exception here
    } // for i

    bvs_.set_ref_vectors(0); // dis-engage XOR ref vector

    // -----------------------------------------------------
    // serialize the re-map matrix
    //
    if (bm::conditional<SV::is_remap_support::value>::test()) // test remapping trait
    {
        bm::encoder enc_m(buf_ptr, sv_stat.max_serialize_mem);
        if (sv.is_remap())
            encode_remap_matrix(enc_m, sv);
        else
            enc_m.put_8('N');
        buf_ptr += enc_m.size(); // add encoded data size
    }

    // ------------------------------------------------------
    // save the digest vector
    //
    size_t digest_offset = size_t(buf_ptr - buf); // digest position from the start
    auto pd_size =  plane_digest_buf_.size();
    ::memcpy(buf_ptr, plane_digest_buf_.buf(), pd_size);
    buf_ptr += pd_size;
    {
        bool use_64bit = false;
        plane_off_vect_.resize(0);
        for (unsigned i = 0; i < planes; ++i)
        {
            const unsigned char* p = sv_layout.get_plane(i);
            if (p)
            {
                size_t offset = size_t(p - buf);
                if (offset > bm::id_max32)
                {
                    use_64bit = true;
                    break;
                }
                plane_off_vect_.push_back(unsigned(offset)); // cast is not a bug
            }
        } // for i
        bm::encoder enc_o(buf_ptr, sv_stat.max_serialize_mem);
        if (use_64bit || (plane_off_vect_.size() < 4))
        {
            enc_o.put_8('6');
            // save the offset table as a list of 64-bit values
            //
            for (unsigned i = 0; i < planes; ++i)
            {
                const unsigned char* p = sv_layout.get_plane(i);
                if (p)
                {
                    size_t offset = size_t(p - buf);
                    enc_o.put_64(offset);
                }
            } // for
        }
        else  // searialize 32-bit offset table using BIC
        {
            BM_ASSERT(plane_off_vect_.size() == plane_digest_bv_.count());
            unsigned min_v = plane_off_vect_[0];
            unsigned max_v = plane_off_vect_[plane_off_vect_.size()-1];

            enc_o.put_8('3');
            enc_o.put_32(min_v);
            enc_o.put_32(max_v);

            {
            bm::bit_out<bm::encoder> bo(enc_o);
            bo.bic_encode_u32_cm(plane_off_vect_.data()+1,
                                 unsigned(plane_off_vect_.size()-2),
                                 min_v, max_v);
            bo.flush();
            }
        }
        buf_ptr += enc_o.size();
    }



    sv_layout.shrink(size_t(buf_ptr - buf)); // set the true occupied size

    // -----------------------------------------------------
    // save the header
    //
    ByteOrder bo = bm::globals<true>::byte_order();
    
    enc.put_8('B');  // magic header 'BM' - bit matrix 'BC' - bit compressed
    if (sv.is_compressed())
        enc.put_8('C');
    else
        enc.put_8('M');
    
    enc.put_8((unsigned char)bo);  // byte order
    
    unsigned char matr_s_ser = 1;
#ifdef BM64ADDR
    matr_s_ser = 2;
#endif
    
    enc.put_8(0);              // number of planes == 0 (legacy magic number)
    enc.put_8(matr_s_ser + 2); // version 3 (32-bit) or 4 (BM64), at byte 4
    {
        bm::id64_t planes_code = planes | (1ull << 63);
        enc.put_64(planes_code);        // number of rows in the bit-matrix
    }
    enc.put_64(sv.size_internal());
    enc.put_64(bm::id64_t(digest_offset));
    enc.put_32(8); // extension byte length at byte 29
    enc.put_64(sv.size()); // logical size at byte 33
}

// -------------------------------------------------------------------------
//
// -------------------------------------------------------------------------

template<class SV>
void sparse_vector_serializer<SV>::encode_header(unsigned char* data, const SV& sv, bm::id64_t digest_offset)
{
    bm::encoder hdr(data, bm::sv_serial_framing::header_size);
    hdr.put_8('B');
    hdr.put_8(sv.is_compressed() ? 'C' : 'M');
    hdr.put_8((unsigned char)bm::globals<true>::byte_order());
    hdr.put_8(0);
#ifdef BM64ADDR
    hdr.put_8(4);
#else
    hdr.put_8(3);
#endif
    hdr.put_64(bm::id64_t(sv.get_bmatrix().rows()) | (1ull << 63));
    hdr.put_64(sv.size_internal());
    BM_ASSERT(hdr.size() == bm::sv_serial_framing::digest_pos);
    hdr.put_64(digest_offset);
    hdr.put_32(8);
    hdr.put_64(sv.size());
    BM_ASSERT(hdr.size() == bm::sv_serial_framing::header_size);
}

template<class SV>
void sparse_vector_serializer<SV>::prepare_remap(const SV& sv, buffer_type& remap)
{
    if constexpr (SV::is_remap_support::value)
    {
        if (!sv.is_remap())
        {
            remap.resize(1)[0] = 'N';
            return;
        }
        // The existing encoder chooses raw bytes if the sparse entries would
        // exceed them. Allow a gamma length per row plus framing and padding.
        const size_t rows = sv.get_remap_matrix()->rows();
        bm::serialization_require(rows <= (size_t(-1) - 64) / 8 &&
                                  sv.remap_size() <= size_t(-1) - 64 - rows * 8);
        remap.resize(sv.remap_size() + rows * 8 + 64, false);
        bm::encoder enc(remap.data(), remap.size());
        encode_remap_matrix(enc, sv);
        remap.shrink(enc.size());
    }
}

template<typename SV>
bool sparse_vector_serializer<SV>::prepare_digest(const SV& sv,
                                                   const bvector_type* wire_null)
{
    const auto& matrix = sv.get_bmatrix();
    const unsigned null_idx = unsigned(matrix.get_null_idx());
    if (wire_null)
    {
        bm::serialization_require(SV::is_rsc_support::value && !sv.is_null_external() &&
                                  !bv_ref_ptr_ && null_idx + 1 == matrix.rows());
    }
    const bool skip = sv.is_null_external() && !serialize_external_null_ && null_idx;
    matrix.build_plane_digest(plane_digest_bv_);
    if (skip)
    {
        plane_digest_bv_.clear_bit_no_check(null_idx);
    }
    plane_digest_bv_.optimize();
    bvs_.set_ref_vectors(nullptr);
    bvs_.serialize(plane_digest_bv_, plane_digest_buf_);
    return skip;
}

template<typename SV>
void sparse_vector_serializer<SV>::prepare_xor(const SV& sv, bool skip_null,
                                              const bv_ref_vector_type*& refs,
                                              const xor_sim_model_type*& model)
{
    refs = nullptr;
    model = nullptr;
    if (!is_xor_ref())
    {
        return;
    }
    if (bv_ref_ptr_)
    {
        bm::serialization_require(sim_model_ptr_ != nullptr);
        refs = bv_ref_ptr_;
        model = sim_model_ptr_;
        return;
    }
    build_xor_ref_vector(sv, skip_null);
    if (bv_ref_.size())
    {
        refs = &bv_ref_;
        if (bvs_.compute_sim_model(sim_model_, bv_ref_, bm::xor_sim_params()))
        {
            model = &sim_model_;
        }
    }
}

template<typename SV>
template<class OUT>
bool sparse_vector_serializer<SV>::serialize(const SV& sv, OUT& out,
                                             const bvector_type* wire_null)
{
    if (!out.is_good())
        return false;
    // Every exit releases borrowed buffers and internal XOR references.
    struct guard_type
    {
        OUT& out;
        serializer_type& bvs;
        ~guard_type() { out.unbind_buffer(); bvs.set_ref_vectors(0); }
    } guard = {out, bvs_};
    bvs_.allow_stat_reset(false);
    bvs_.reset_compression_stats();
    const size_t origin = out.size();
    const unsigned planes = unsigned(sv.get_bmatrix().rows());
    // Raw 64-bit offsets bound the integer-vector metadata; BIC uses <=32
    // bits per offset plus word padding. No source-size estimate is needed.
    stream_metadata_.resize(size_t(planes) * 8 + 128, false);
    const auto& matrix = sv.get_bmatrix();
    const unsigned null_idx = unsigned(matrix.get_null_idx());
    const bool skip_null = prepare_digest(sv, wire_null);
    constexpr unsigned header_size = bm::sv_serial_framing::header_size;
    unsigned char header[header_size] = {};
    out.bind_buffer(stream_metadata_.data(), stream_metadata_.size());
    out.get_encoder().memcpy(header, header_size);
    if (!out.flush()) return false;
    out.unbind_buffer();
    const bv_ref_vector_type* refs;
    const xor_sim_model_type* model;
    prepare_xor(sv, skip_null || wire_null, refs, model);
    bvs_.set_ref_vectors(refs);
    bvs_.set_sim_model(model);
    stream_offsets_.resize(0);
    for (unsigned i = 0; i < planes; ++i)
    {
        const bvector_type* bv = matrix.row(i);
        if (!bv || (skip_null && i == null_idx)) continue;
        const size_t offset = out.size() - origin;
        stream_offsets_.push_back(bm::id64_t(offset));
        if (wire_null && i == null_idx)
        {
            // The last plane has different coordinates from all XOR sources.
            bvs_.set_ref_vectors(0);
            bv = wire_null;
        }
        else if (refs)
        {
            bvs_.set_curr_ref_idx(unsigned(refs->find_bv(bv)));
        }
        if (!serialize_plane(*bv, i, null_idx, out))
        {
            return false;
        }
    }
    bvs_.set_ref_vectors(0);
    if constexpr (SV::is_remap_support::value)
        if (!encode_remap_stream(sv, out)) return false;
    const size_t digest_offset = out.size() - origin;
    // Digest is small metadata already encoded with the legacy RAM encoder.
    out.bind_buffer(plane_digest_buf_.data(), plane_digest_buf_.size());
    out.get_encoder().set_pos(plane_digest_buf_.data() + plane_digest_buf_.size());
    if (!out.flush()) return false;
    out.unbind_buffer();
    out.bind_buffer(stream_metadata_.data(), stream_metadata_.size());
    bm::sv_serial_framing::offsets(out.get_encoder(), stream_offsets_, plane_off_vect_);
    if (!out.flush())
    {
        return false;
    }
    encode_header(header, sv, bm::id64_t(digest_offset));
    return out.patch(origin, header, header_size);
}

template<typename SV>
template<class OUT>
bool sparse_vector_serializer<SV>::encode_remap_stream(const SV& sv, OUT& out)
{
    const auto* matrix = sv.get_remap_matrix();
    size_t rows = 0, cols = 0, csr_size = 0;
    remap_rlen_vect_.resize(0);
    if (sv.is_remap())
    {
        BM_ASSERT(matrix);
        cols = matrix->cols();
        for (size_t r = 0; r < matrix->rows(); ++r)
        {
            unsigned count = unsigned(bm::count_nz(matrix->row(r), cols));
            if (!count) break;
            remap_rlen_vect_.push_back(count);
            csr_size += sizeof(bm::gap_word_t) + count * 2;
        }
        rows = remap_rlen_vect_.size();
    }
    // A complete gamma sequence needs at most 17 bits per row (length <=256).
    // Keep that sequence contiguous; emit the dictionary itself row by row.
    const size_t capacity = rows * 8 + 1024;
    if (stream_metadata_.size() < capacity) stream_metadata_.resize(capacity, false);
    out.bind_buffer(stream_metadata_.data(), stream_metadata_.size());
    bm::encoder& enc = out.get_encoder();
    if (!sv.is_remap())
        enc.put_8('N');
    else if (sv.remap_size() < csr_size)
    {
        enc.put_8('R'); enc.put_64(sv.remap_size());
        if (!out.flush()) return false;
        const unsigned char* data = sv.get_remap_buffer();
        for (size_t pos = 0; pos < sv.remap_size();)
        {
            size_t n = sv.remap_size() - pos;
            if (n >= stream_metadata_.size()) n = stream_metadata_.size()-1;
            enc.memcpy(data + pos, n);
            if (!out.flush()) return false;
            pos += n;
        }
        enc.put_8('E');
    }
    else
    {
        enc.put_8('C'); enc.put_32(unsigned(rows)); enc.put_16(bm::gap_word_t(cols));
        {
            bm::bit_out<bm::encoder> bits(enc);
            for (size_t r = 0; r < rows; ++r) bits.gamma(remap_rlen_vect_[r]);
        }
        if (!out.flush()) return false;
        for (size_t r = 0; r < rows; ++r)
        {
            const unsigned char* row = matrix->row(r);
            for (size_t c = 0; c < cols; ++c)
                if (row[c]) { enc.put_8((unsigned char)c); enc.put_8(row[c]); }
            if (!out.flush()) return false;
        }
        enc.put_8('E');
    }
    if (!out.flush()) return false;
    out.unbind_buffer();
    return true;
}

template<typename SV>
template<class IN, class Buffer>
bool sparse_vector_deserializer<SV>::load_remap_stream(SV& sv, IN& in, Buffer& buffer)
{
    if (!in.prepare(16)) return false;
    auto& dec = in.get_decoder();
    unsigned kind = dec.get_8();
    if (kind == 'N') return true;
    if (kind == 'R')
    {
        bm::id64_t size = dec.get_64();
        auto* matrix = sv.get_remap_matrix();
        if (!matrix || !size || size % 256 || size/256 > sv.get_bmatrix().rows()/8)
            return false;
        matrix->resize(size_t(size/256), 256, false);
        unsigned char* dest = sv.init_remap_buffer();
        if (!dest || !size || size != sv.remap_size()) return false;
        for (size_t pos = 0; pos < size;)
        {
            size_t n = size_t(size)-pos;
            if (n > buffer.size()) n = buffer.size();
            if (!in.prepare(n)) return false;
            dec.memcpy(dest+pos, n);
            pos += n;
        }
    }
    else if (kind == 'C')
    {
        unsigned rows = dec.get_32(), cols = dec.get_16();
        auto* matrix = sv.get_remap_matrix();
        if (!matrix || !cols || cols > 256 || rows > sv.get_bmatrix().rows()/8)
            return false;
        matrix->resize(rows, cols, false);
        if (rows)
        {
            matrix->set_zero();
            remap_rlen_vect_.resize(rows);
            size_t capacity = size_t(rows)*8 + 128;
            if (!in.reserve(buffer, capacity) || !in.prepare(capacity)) return false;
            {
                typedef typename std::remove_reference<decltype(dec)>::type decoder_type;
                bm::bit_in<decoder_type> bits(dec);
                for (unsigned r = 0; r < rows; ++r)
                {
                    unsigned count = bits.gamma();
                    if (!count || count > cols) return false;
                    remap_rlen_vect_[r] = count;
                }
            }
            for (unsigned r = 0; r < rows; ++r)
            {
                unsigned count = remap_rlen_vect_[r];
                if (!in.reserve(buffer, 512) || !in.prepare(count*2)) return false;
                unsigned char* row = matrix->row(r);
                for (unsigned j = 0; j < count; ++j)
                {
                    unsigned col = dec.get_8();
                    unsigned char value = dec.get_8();
                    if (col >= cols) return false;
                    row[col] = value;
                }
            }
        }
    }
    else return false;
    if (!in.prepare(1) || dec.get_8() != 'E') return false;
    sv.set_remap();
    return true;
}

template<typename SV>
void sparse_vector_deserializer<SV>::resize_stream_target(SV& sv, size_type size)
{
    sv.resize_internal(has_logical_size_ ? size_type(logical_size_) : size);
}

template<typename SV>
void sparse_vector_deserializer<SV>::sync_stream_target(SV& sv)
{
    if (has_logical_size_ && SV::is_rsc_support::value)
    {
        const bvector_type* nulls = sv.get_null_bvector();
        typename bvector_type::size_type last = 0;
        if (!nulls || (nulls->find_reverse(last) && last >= logical_size_) ||
            nulls->count() != sv_size_)
            raise_invalid_header();
    }
    sv.sync(true, !has_logical_size_);
}

template<typename SV>
sparse_vector_deserializer<SV>::sparse_vector_deserializer()
{
    temp_block_ = alloc_.alloc_bit_block();
    not_null_mask_bv_.set_allocator_pool(&pool_);
    rsc_mask_bv_.set_allocator_pool(&pool_);
    mask_block_digest_bv_.set_allocator_pool(&pool_);
    mask_block_digest_bv_.set_new_blocks_strat(bm::BM_GAP);
    // The scratch NULL decode target uses the deserializer pool, not master NULL ownership.
    null_decode_scratch_bv_.set_allocator_pool(&pool_);
}

// -------------------------------------------------------------------------

template<typename SV>
sparse_vector_deserializer<SV>::~sparse_vector_deserializer()
{
    if (temp_block_)
        alloc_.free_bit_block(temp_block_);
}

// -------------------------------------------------------------------------

template<typename SV>
void
sparse_vector_deserializer<SV>::set_finalization(bm::finalization is_final)
{
    this->is_final_ = is_final;
}

// -------------------------------------------------------------------------

template<typename SV>
void
sparse_vector_deserializer<SV>::set_xor_ref(bv_ref_vector_type* bv_ref_ptr)
{
    bv_ref_ptr_ = bv_ref_ptr;
    if (!bv_ref_ptr_)
        clear_xor_compression();
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::clear_xor_compression()
{
    op_deserial_.set_ref_vectors(0);
    deserial_.set_ref_vectors(0);
    bv_ref_.reset();
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::setup_xor_compression()
{
    if (bv_ref_ptr_)
    {
        op_deserial_.set_ref_vectors(bv_ref_ptr_);
        deserial_.set_ref_vectors(bv_ref_ptr_);
    }
    else
    {
        op_deserial_.set_ref_vectors(&bv_ref_);
        deserial_.set_ref_vectors(&bv_ref_);
    }
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::deserialize(SV& sv,
                                                 const unsigned char* buf,
                                                 bool clear_sv)
{
    BM_ASSERT(buf);

    idx_range_set_ = false;
    deserialize_sv(sv, buf, 0, clear_sv);
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::deserialize_structure(SV& sv,
                                            const unsigned char* buf)
{
    bm::decoder dec(buf); // TODO: implement correct processing of byte-order

    unsigned char matr_s_ser = 0;
    unsigned planes = load_header(dec, sv, matr_s_ser);
    if (!planes)
        return;

    load_planes_off_table(buf, dec, planes); // read the offset vector of bit-planes

    sv.get_bmatrix().allocate_rows(planes);

    for (unsigned i = 0; i < planes; ++i)
    {
        if (!off_vect_[i]) // empty vector
            continue;
        bvector_type* bv = sv.get_create_slice(i);
        BM_ASSERT(bv); (void)bv;
    } // for i
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::construct_deserialization_index(
                                            deserialization_index_type& matrix,
                                            const unsigned char* buf)
{
    BM_ASSERT(buf);

    SV sv_tmp;
    remap_buf_ptr_ = 0;
    idx_range_set_ = false;

    bm::decoder dec(buf); // TODO: implement correct processing of byte-order

    unsigned char matr_s_ser = 0;
    unsigned planes = load_header(dec, sv_tmp, matr_s_ser);
    (void)matr_s_ser;
    matrix.reset(planes);
    if (!sv_size_ && !logical_size_ && !has_logical_size_)
        return;

    sv_tmp.resize_internal(size_type(sv_size_));
    sv_tmp.get_bmatrix().allocate_rows(planes);
    bv_ref_.reset();

    load_planes_off_table(buf, dec, planes); // read the offset vector of bit-planes
    matrix.set_plane_offsets(off_vect_, size_t(digest_offset_));

    unsigned remap_plane = 0;
    size_t max_plane_offset = 0;
    if (bm::conditional<SV::is_remap_support::value>::test())
    {
        for (unsigned i = 0; i < planes; ++i)
        {
            if (off_vect_[i] > max_plane_offset)
            {
                max_plane_offset = off_vect_[i];
                remap_plane = i;
            }
        }
    }

    for (unsigned i = 0; i < planes; ++i)
    {
        if (!off_vect_[i]) // empty vector
            continue;

        bvector_type* bv = sv_tmp.get_create_slice(i);
        BM_ASSERT(bv);
        if (!bv_ref_ptr_)
            bv_ref_.add(bv, i);
    } // for i

    setup_xor_compression();

    struct marker_map_guard_type
    {
        bm::deserializer<bvector_type, bm::decoder>& deserial_;
        bm::operation_deserializer<bvector_type>&    op_deserial_;
        bv_ref_vector_type&                          bv_ref_;

        ~marker_map_guard_type() BMNOEXCEPT
        {
            deserial_.unset_deserialization_index();
            deserial_.unset_block_digest_vector();
            op_deserial_.set_ref_vectors(0);
            deserial_.set_ref_vectors(0);
            bv_ref_.reset();
        }
    } marker_map_guard = { deserial_, op_deserial_, bv_ref_ };

    for (int i = int(planes-1); i >= 0; --i)
    {
        size_t offset = off_vect_[unsigned(i)];
        if (!offset) // empty vector
            continue;

        const unsigned char* bv_buf_ptr = buf + offset; // seek to position
        bvector_type* bv = sv_tmp.get_bmatrix().get_row(unsigned(i));
        BM_ASSERT(bv);

        deserial_.unset_deserialization_index();
        deserial_.unset_block_digest_vector();
        deserial_.set_deserialization_index_construct(matrix.construct_row(unsigned(i)));
        size_t read_bytes = deserial_.deserialize(*bv, bv_buf_ptr, temp_block_);
        if (max_plane_offset && unsigned(i) == remap_plane)
            matrix.set_remap_offset(offset + read_bytes);
        bv->clear(true);
    } // for i
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::deserialize_range(SV& sv,
                                                 const unsigned char* buf,
                                                 size_type from,
                                                 size_type to,
                                                 bool clear_sv)
{
    if (clear_sv)
    {
        if (sv.is_null_external())
            sv.clear_all_preserve_null(true, 1);
        else
            sv.clear_all(true, 1);
    }

    idx_range_set_ = true; idx_range_from_ = from; idx_range_to_ = to;

    remap_buf_ptr_ = 0;
    bm::decoder dec(buf); // TODO: implement correct processing of byte-order

    unsigned char matr_s_ser = 0;
    unsigned planes = load_header(dec, sv, matr_s_ser);

    if (!sv_size_ && !logical_size_ && !has_logical_size_) // legacy empty vector
        return;

    resize_stream_target(sv, size_type(sv_size_));
    bv_ref_.reset();

    if (!load_planes_off_table_from_index(planes))
        load_planes_off_table(buf, dec, planes); // read the offset vector of bit-planes
    if (deserialization_index_ && !deserialization_index_use_)
    {
        deserialization_index_->reset(planes);
    }

    setup_xor_compression();

    sv.get_bmatrix().allocate_rows(planes);

    // TODO: add range for not NULL plane
    planes = (unsigned)load_null_plane(sv, int(planes), buf, 0);

    // check if mask needs to be relaculated using the NULL (index) vector
    if (bm::conditional<SV::is_rsc_support::value>::test())
    {
        // recalculate planes range
        size_type sv_left, sv_right;
        bool range_valid = sv.resolve_range(from, to, &sv_left, &sv_right);
        if (!range_valid)
        {
            sv.clear();
            if (has_logical_size_)
            {
                resize_stream_target(sv, size_type(sv_size_));
                sv.sync(true, false);
            }
            clear_xor_compression();
            idx_range_set_ = false;
            return;
        }
        else
        {
            idx_range_set_ = true; idx_range_from_ = sv_left; idx_range_to_ = sv_right;
        }
    }

    deserialize_planes(sv, planes, buf, 0);

    clear_xor_compression();

    // load the remap matrix
    //
    if (bm::conditional<SV::is_remap_support::value>::test()) // test remap trait
    {
        if (matr_s_ser)
            load_remap(sv, remap_buf_ptr_, buf);
    } // if remap traits

    sync_stream_target(sv);

    remap_buf_ptr_ = 0;

    idx_range_set_ = false;
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::deserialize_sv(SV& sv,
                                                 const unsigned char* buf,
                                                 const bvector_type* mask_bv,
                                                 bool clear_sv)
{
    if (clear_sv)
    {
        if (sv.is_null_external())
            sv.clear_all_preserve_null(true, 1); // keep shared NULL intact
        else
            sv.clear_all(true, 1); // free memory, keep remap matrix
    }

    remap_buf_ptr_ = 0;
    bm::decoder dec(buf); // TODO: implement correct processing of byte-order

    unsigned char matr_s_ser = 0;
    unsigned planes = load_header(dec, sv, matr_s_ser);
    if (!sv_size_ && !logical_size_ && !has_logical_size_)
        return;  // empty vector
        
    resize_stream_target(sv, size_type(sv_size_));
    bv_ref_.reset();

    if (!load_planes_off_table_from_index(planes))
        load_planes_off_table(buf, dec, planes); // read the offset vector of bit-planes
    if (deserialization_index_ && !deserialization_index_use_)
    {
        deserialization_index_->reset(planes);
    }

    setup_xor_compression();

    if (mask_bv && !idx_range_set_ &&
        !bm::conditional<SV::is_rsc_support::value>::test())
    {
        idx_range_set_ = mask_bv->find_range(idx_range_from_, idx_range_to_);
    }

    sv.get_bmatrix().allocate_rows(planes);
    planes = (unsigned)load_null_plane(sv, int(planes), buf, mask_bv);


    // check if mask needs to be relaculated using the NULL (index) vector
    if (bm::conditional<SV::is_rsc_support::value>::test())
    {
        if (mask_bv)
        {
            const bvector_type* bv_null = sv.get_null_bvector();
            BM_ASSERT(bv_null);
            rsc_mask_bv_.clear(true);
            not_null_mask_bv_.bit_and(*bv_null, *mask_bv, bvector_type::opt_compress);
            rsc_compressor_.compress(rsc_mask_bv_, *bv_null, not_null_mask_bv_);
            mask_bv = &rsc_mask_bv_;

            // if it needs range recalculation
            if (idx_range_set_) // range setting is in effect
            {
                //bool rf =
                rsc_mask_bv_.find_range(idx_range_from_, idx_range_to_);
            }
        }
    }

    deserialize_planes(sv, planes, buf, mask_bv);

    if (mask_bv && !bm::conditional<SV::is_rsc_support::value>::test() &&
        sv.is_nullable() && !sv.is_null_external())
    {
        bvector_type* bv_null = get_deserialized_null_bvect(sv);
        if (bv_null)
            bv_null->bit_and(*mask_bv, bvector_type::opt_compress);
    }

    // restore NULL slice index
#ifdef _MSC_VER
#pragma warning( push )
#pragma warning( disable : 4127)
#endif
    if (sv.max_vector_size == 1 && !sv.is_null_external())
    {
        // NULL vector at: (sv.max_vector_size * sizeof(value_type) * 8 + 1)
        const bvector_type* bv_null =
            sv.get_bmatrix().get_row(sv.sv_value_slices);
        if (bv_null)
            sv.mark_null_idx(sv.sv_value_slices); // last slice is NULL
    }
#ifdef _MSC_VER
#pragma warning( pop )
#endif


    clear_xor_compression();

    // load the remap matrix
    //
    if (bm::conditional<SV::is_remap_support::value>::test()) // test remap trait
    {
        if (matr_s_ser)
            load_remap(sv, remap_buf_ptr_, buf);
    } // if remap traits
    
    sync_stream_target(sv);
    remap_buf_ptr_ = 0;
}

// -------------------------------------------------------------------------

template<typename SV>
unsigned sparse_vector_deserializer<SV>::load_header(
        bm::decoder& dec, SV& sv, unsigned char& matr_s_ser)
{
    (void)sv;
    has_logical_size_ = false;
    logical_size_ = 0;
    header_size_ = 33;
    bm::id64_t planes_code = 0;
    unsigned char h1 = dec.get_8();
    unsigned char h2 = dec.get_8();

    BM_ASSERT(h1 == 'B' && (h2 == 'M' || h2 == 'C' || h2 == 'Z'));

    bool sig2_ok = (h2 == 'M' || h2 == 'C' || h2 == 'Z');
    if (h1 != 'B' || !sig2_ok) //&& (h2 != 'M' || h2 != 'C'))  // no magic header?
        raise_invalid_header();
    unsigned planes = 0;
    if (h2 == 'Z') // empty serialization package
    {
        sv_size_ = 0;
        return planes;
    }

    unsigned char bv_bo = dec.get_8(); (void) bv_bo;
    planes = dec.get_8();
    if (planes == 0)  // bit-matrix
    {
        matr_s_ser = dec.get_8(); // matrix serialization version
        planes_code = dec.get_64();
        planes = (unsigned) planes_code; // number of rows in the bit-matrix
    }
    #ifdef BM64ADDR
    #else
        if (matr_s_ser == 2 || matr_s_ser == 4) // 64-bit matrix
            raise_invalid_64bit();
    #endif

    if constexpr (SV::is_dynamic_splices::value == false)
    {
        unsigned sv_planes = sv.stored_slices();
        if (!planes || planes > sv_planes)
            raise_invalid_bitdepth();
    }

    if (matr_s_ser > 4) raise_invalid_header();
    sv_size_ = dec.get_64();

    digest_offset_ = 0;
    if (planes_code & (1ull << 63))
    {
        digest_offset_ = dec.get_64();
    }

    if (matr_s_ser >= 3)
    {
        if (!digest_offset_) raise_invalid_header();
        unsigned ext_size = dec.get_32();
        if (ext_size < 8 || bm::id64_t(ext_size) + 33 > digest_offset_)
            raise_invalid_header();
        logical_size_ = dec.get_64();
        if (logical_size_ < sv_size_ || logical_size_ > bm::id_max)
            raise_invalid_header();
        if (h2 == 'M' && logical_size_ != sv_size_) raise_invalid_header();
        header_size_ += ext_size;
        has_logical_size_ = true;
    }

#ifdef BM_TRACE_SV_DESERIAL
    std::cout << "SV deserialize header: h2=" << char(h2)
              << ", matr_s_ser=" << unsigned(matr_s_ser)
              << ", planes=" << planes
              << ", sv_size=" << (unsigned long long)sv_size_
              << ", digest_offset=" << (unsigned long long)digest_offset_
              << std::endl;
#endif

    return planes;
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::deserialize_planes(
                                                SV& sv,
                                                unsigned planes,
                                                const unsigned char* buf,
                                                const bvector_type* mask_bv)
{
    if (mask_bv)
    {
        if (!idx_range_set_)
            idx_range_set_ = mask_bv->find_range(idx_range_from_, idx_range_to_);
        deserialize_planes_masked(sv, planes, buf, *mask_bv);
    }
    else
    {
        deserialize_planes_nomask(sv, planes, buf);
    }

    switch (is_final_)
    {
    case bm::finalization::READONLY:
        sv.set_ro_flag(true);
        break;
    default:
        break;
    }

    deserial_.unset_range();
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::deserialize_planes_nomask(
                                                SV& sv,
                                                unsigned planes,
                                                const unsigned char* buf)
{
    // Read-deserialize the planes based on offsets in backward order
    // to bring the NULL vector first.
    for (int i = int(planes-1); i >= 0; --i)
    {
        size_t offset = off_vect_[unsigned(i)];
        if (!offset) // empty vector
            continue;
        const unsigned char* bv_buf_ptr = buf + offset; // seek to position
        bvector_type*  bv = sv.get_create_slice(unsigned(i));
        BM_ASSERT(bv);

        // add the vector into the XOR reference list
        if (!bv_ref_ptr_)
            bv_ref_.add(bv, unsigned(i));

        if (bm::conditional<SV::is_remap_support::value>::test() &&
            !remap_buf_ptr_)
        {
            size_t read_bytes =
                deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i));
            remap_buf_ptr_ = bv_buf_ptr + read_bytes;
#ifdef BM_TRACE_SV_DESERIAL
            std::cout << "SV deserialize remap candidate: plane=" << unsigned(i)
                      << ", plane_offset=" << (unsigned long long)offset
                      << ", read_bytes=" << (unsigned long long)read_bytes
                      << ", remap_offset=" << (unsigned long long)(remap_buf_ptr_ - buf)
                      << std::endl;
#endif
        }
        else
        {
            if (idx_range_set_)
            {
                deserial_.set_range(idx_range_from_, idx_range_to_);
                deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i));
            }
            else
            {
                deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i));
            }
        }
        
        if (idx_range_set_)
            bv->keep_range(idx_range_from_, idx_range_to_);
        else
        if (!bm::conditional<SV::is_rsc_support::value>::test())
        {
            if (sv_size_)
                bv->keep_range(0, size_type(sv_size_ - 1));
            else
                bv->clear(true);
        }

        switch (is_final_)
        {
        case bm::finalization::READONLY:
            bv->optimize_freeze(temp_block_, bvector_type::opt_compress);
            break;
        default:
            break;
        }
    } // for i
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::deserialize_planes_masked(
                                                SV& sv,
                                                unsigned planes,
                                                const unsigned char* buf,
                                                const bvector_type& mask_bv)
{
    // Current masked restore decodes each selected plane, then applies AND.
    // Keep it isolated for future bookmark-aware masked decoding.
    const bvector_type* block_digest_bv = 0;
    if (deserialization_index_ && deserialization_index_use_)
    {
        mask_bv.build_block_digest(mask_block_digest_bv_);
        block_digest_bv = &mask_block_digest_bv_;
    }

    for (int i = int(planes-1); i >= 0; --i)
    {
        size_t offset = off_vect_[unsigned(i)];
        if (!offset) // empty vector
            continue;
        const unsigned char* bv_buf_ptr = buf + offset; // seek to position
        bvector_type*  bv = sv.get_create_slice(unsigned(i));
        BM_ASSERT(bv);

        // add the vector into the XOR reference list
        if (!bv_ref_ptr_)
            bv_ref_.add(bv, unsigned(i));

        typename bvector_type::mem_pool_guard mp_g_z(pool_, *bv);
        if (bm::conditional<SV::is_remap_support::value>::test()
            && !remap_buf_ptr_) // last plane vector (special case)
        {
            if (deserialization_index_ && deserialization_index_use_ &&
                deserialization_index_->remap_offset())
            {
                remap_buf_ptr_ = buf + deserialization_index_->remap_offset();
                deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i),
                                                      block_digest_bv);
            }
            else
            {
                size_t read_bytes =
                    deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i));
                remap_buf_ptr_ = bv_buf_ptr + read_bytes;
            }
        }
        else
        {
            if (idx_range_set_ && !block_digest_bv)
                deserial_.set_range(idx_range_from_, idx_range_to_);
            deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i),
                                                  block_digest_bv);
        }
    } // for i

    for (int i = int(planes-1); i >= 0; --i)
    {
        size_t offset = off_vect_[unsigned(i)];
        if (!offset) // empty vector
            continue;
        bvector_type* bv = sv.get_bmatrix().get_row(unsigned(i));
        if (!bv)
            continue;

        bv->bit_and(mask_bv, bvector_type::opt_compress); // apply mask

        switch (is_final_)
        {
        case bm::finalization::READONLY:
            bv->optimize_freeze(temp_block_, bvector_type::opt_compress);
            break;
        default:
            break;
        }
    } // for i
}

// -------------------------------------------------------------------------

template<typename SV>
int sparse_vector_deserializer<SV>::load_null_plane(SV& sv,
                                                    int planes,
                                                    const unsigned char* buf,
                                                    const bvector_type* mask_bv)
{
    BM_ASSERT(planes > 0);
    if (!sv.is_nullable())
        return planes;
    int i = planes - 1;
    size_t offset = off_vect_[unsigned(i)];
    if (!offset)
    {
        // An omitted NULL plane requires a target attached to an external
        // NULL plane. Reject a mismatched target through the format-error
        // path, including builds with internal assertions enabled.
        if (!sv.is_null_external())
            raise_invalid_format();
        return planes-1;
    }
    if (offset)
    {
        // TODO: improve serialization format to avoid non-range decode of
        // the NULL vector just to get to the offset of remap table

        const unsigned char* bv_buf_ptr = buf + offset; // seek to position
        bvector_type* bv = sv.get_bmatrix().get_row(unsigned(i));
        const bool is_external_null = sv.is_null_external();
        if (is_external_null)
        {
            // Decode legacy serialized NULL into scratch; keep master NULL untouched.
            null_decode_scratch_bv_.clear(true);
            bv = &null_decode_scratch_bv_;
        }

        if (!bv_ref_ptr_)
            bv_ref_.add(bv, unsigned(i));

        const bvector_type* block_digest_bv = 0;
        if (mask_bv && deserialization_index_ && deserialization_index_use_ &&
            !bm::conditional<SV::is_rsc_support::value>::test())
        {
            mask_bv->build_block_digest(mask_block_digest_bv_);
            block_digest_bv = &mask_block_digest_bv_;
        }

        if (bm::conditional<SV::is_rsc_support::value>::test())
        {
            // load the whole not-NULL vector regardless of range
            // TODO: load [0, idx_range_to_]
            size_t read_bytes =
                deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i));
            remap_buf_ptr_ = bv_buf_ptr + read_bytes;
        }
        else // non-compressed SV
        {
            // NULL plane in string vector with substitute re-map
            //
            if (bm::conditional<SV::is_remap_support::value>::test())
            {
                BM_ASSERT(!remap_buf_ptr_);
                if (deserialization_index_ && deserialization_index_use_ &&
                    deserialization_index_->remap_offset())
                {
                    remap_buf_ptr_ = buf + deserialization_index_->remap_offset();
                    deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i),
                                                          block_digest_bv);
                }
                else
                {
                    size_t read_bytes =
                        deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i));
                    remap_buf_ptr_ = bv_buf_ptr + read_bytes;
                }
                if (idx_range_set_)
                    bv->keep_range(idx_range_from_, idx_range_to_);
            }
            else
            if (idx_range_set_)
            {
                if (!block_digest_bv)
                    deserial_.set_range(idx_range_from_, idx_range_to_);
                deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i),
                                                      block_digest_bv);
                if (!block_digest_bv)
                    bv->keep_range(idx_range_from_, idx_range_to_);
                deserial_.unset_range();
            }
            else
            {
                deserialize_plane_with_deserialization_index(*bv, bv_buf_ptr, unsigned(i),
                                                      block_digest_bv);
            }
        }

        if (!is_external_null)
        {
            if (!bm::conditional<SV::is_rsc_support::value>::test())
            {
                if (idx_range_set_)
                    bv->keep_range(idx_range_from_, idx_range_to_);
                else if (!sv_size_)
                    bv->clear(true);
                else
                    bv->keep_range(0, size_type(sv_size_ - 1));
            }

            switch (is_final_)
            {
            case bm::finalization::READONLY:
                bv->optimize_freeze(temp_block_, bvector_type::opt_compress);
                break;
            default:
                break;
            }
        }

    }
    return planes-1;
}

// -------------------------------------------------------------------------

template<typename SV>
size_t sparse_vector_deserializer<SV>::deserialize_plane_with_deserialization_index(
                    bvector_type& bv, const unsigned char* bv_buf_ptr,
                    unsigned plane_idx,
                    const bvector_type* block_digest_bv)
{
    struct deserial_map_guard_type
    {
        bm::deserializer<bvector_type, bm::decoder>& deserial_;
        void reset_deserializer_maps() BMNOEXCEPT
        {
            deserial_.unset_deserialization_index();
            deserial_.unset_block_digest_vector();
        }
        ~deserial_map_guard_type() BMNOEXCEPT
        {
            reset_deserializer_maps();
        }
    } deserial_map_guard = { deserial_ };    
    deserial_map_guard.reset_deserializer_maps();

    if (deserialization_index_)
    {
        if (deserialization_index_use_)
        {
            const typename deserialization_index_type::row_type* row =
                deserialization_index_->get_row(plane_idx);
            if (row && block_digest_bv)
            {
                deserial_.set_deserialization_index_use(row);
                deserial_.set_block_digest_vector_use(block_digest_bv);
            }
            return deserial_.deserialize(bv, bv_buf_ptr, temp_block_);
        }

        deserial_.set_deserialization_index_construct(
            deserialization_index_->construct_row(plane_idx));
        return deserial_.deserialize(bv, bv_buf_ptr, temp_block_);
    }
    return deserial_.deserialize(bv, bv_buf_ptr, temp_block_);
}

// -------------------------------------------------------------------------

template<typename SV>
bool sparse_vector_deserializer<SV>::load_planes_off_table_from_index(
                                                            unsigned planes)
{
    if (!deserialization_index_ || !deserialization_index_use_ ||
        !deserialization_index_->has_plane_offsets())
    {
        return false;
    }

    if (deserialization_index_->rows() < planes)
        return false;

    off_vect_.resize(planes);
    for (unsigned i = 0; i < planes; ++i)
        off_vect_[i] = deserialization_index_->plane_offset(i);
    digest_offset_ = deserialization_index_->digest_offset();
    return true;
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::load_planes_off_table(
            const unsigned char* buf, bm::decoder& dec, unsigned planes)
{
    off_vect_.resize(planes);
    if (digest_offset_)
    {
        plane_digest_bv_.clear(false);
        const unsigned char* buf_ptr = buf + digest_offset_;
        size_t read_bytes =
            deserial_.deserialize(plane_digest_bv_, buf_ptr, temp_block_);
        buf_ptr += read_bytes;

        bm::decoder dec_o(buf_ptr);

        unsigned char dtype = dec_o.get_8();
#ifdef BM_TRACE_SV_DESERIAL
        std::cout << "SV deserialize plane offset table: digest_offset="
                  << (unsigned long long)digest_offset_
                  << ", digest_read_bytes=" << (unsigned long long)read_bytes
                  << ", dtype=" << char(dtype)
                  << ", digest_count=" << (unsigned long long)plane_digest_bv_.count()
                  << std::endl;
#endif
        switch (dtype)
        {
        case '6':
            for (unsigned i = 0; i < planes; ++i)
            {
                size_t offset = 0;
                if (plane_digest_bv_.test(i))
                    offset = (size_t) dec_o.get_64();
                off_vect_[i] = offset;
            } // for i
            break;
        case '3':
        {
            unsigned osize = (unsigned)plane_digest_bv_.count();
            BM_ASSERT(osize);
            off32_vect_.resize(osize);

            unsigned min_v = dec_o.get_32();
            unsigned max_v = dec_o.get_32();

            off32_vect_[0] = min_v;
            off32_vect_[osize-1] = max_v;

            bm::bit_in<bm::decoder> bi(dec_o);
            bi.bic_decode_u32_cm(off32_vect_.data()+1, osize-2, min_v, max_v);

            unsigned k = 0;
            for (unsigned i = 0; i < planes; ++i)
            {
                if (plane_digest_bv_.test(i))
                {
                    off_vect_[i] = off32_vect_[k];
                    ++k;
                }
                else
                    off_vect_[i] = 0;
            }
        }
        break;
        default:
            // TODO: raise an exception
            BM_ASSERT(0);
        } // switch
    }
    else
    {
        for (unsigned i = 0; i < planes; ++i)
        {
            size_t offset = (size_t) dec.get_64();
            off_vect_[i] = offset;
        } // for i
    }
#ifdef BM_TRACE_SV_DESERIAL
    size_t min_offset = size_t(-1), max_offset = 0;
    unsigned non_zero = 0, first_plane = 0, last_plane = 0;
    for (unsigned i = 0; i < planes; ++i)
    {
        size_t offset = off_vect_[i];
        if (!offset)
            continue;
        if (!non_zero)
            first_plane = i;
        last_plane = i;
        ++non_zero;
        if (offset < min_offset)
            min_offset = offset;
        if (offset > max_offset)
            max_offset = offset;
    }
    std::cout << "SV deserialize plane offsets: non_zero=" << non_zero
              << ", first_plane=" << first_plane
              << ", last_plane=" << last_plane
              << ", min_offset=" << (unsigned long long)(non_zero ? min_offset : 0)
              << ", max_offset=" << (unsigned long long)max_offset
              << std::endl;
    if (planes)
    {
        unsigned start = (planes > 8) ? planes - 8 : 0;
        std::cout << "SV deserialize tail offsets:";
        for (unsigned i = start; i < planes; ++i)
            std::cout << ' ' << i << ':' << (unsigned long long)off_vect_[i];
        std::cout << std::endl;
    }
#endif
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::load_remap(SV& sv,
                                         const unsigned char* remap_buf_ptr,
                                         const unsigned char* blob)
{
    if (!remap_buf_ptr)
    {
        if (!digest_offset_) return;
        for (size_t i = 0; i < off_vect_.size(); ++i)
            if (off_vect_[i]) return;
        // With no planes, remap metadata follows the header directly (no last plane
        // whose consumed size could establish the remap position).
        remap_buf_ptr = blob + size_t(header_size_);
    }

    bm::decoder dec_m(remap_buf_ptr);

    unsigned char rh = dec_m.get_8();
#ifdef BM_TRACE_SV_DESERIAL
    std::cout << "SV deserialize remap marker: " << char(rh) << std::endl;
#endif
    switch (rh)
    {
    case 'N':
        return;
    case 'R':
        {
            size_t remap_size = (size_t) dec_m.get_64();
#ifdef BM_TRACE_SV_DESERIAL
            std::cout << "SV deserialize remap flat size="
                      << (unsigned long long)remap_size << std::endl;
#endif
            // Dynamic string dictionaries have no allocated rows in a fresh
            // target. Flat coding carries their dimensions as a byte count.
            typename SV::remap_matrix_type* matrix = sv.get_remap_matrix();
            if (!matrix || !remap_size || remap_size % 256 ||
                remap_size/256 > sv.get_bmatrix().rows()/8)
                raise_invalid_format();
            matrix->resize(remap_size/256, 256, false);
            unsigned char* remap_buf = sv.init_remap_buffer();
            BM_ASSERT(remap_buf);
            size_t target_remap_size = sv.remap_size();
            if (!remap_size || !remap_buf || remap_size != target_remap_size)
            {
                raise_invalid_format();
            }
            dec_m.memcpy(remap_buf, remap_size);
        }
        break;

    case 'C': // CSR remap
        {
            //sv.init_remap_buffer();
            typename SV::remap_matrix_type* rmatr = sv.get_remap_matrix();
            if (!rmatr)
            {
                raise_missing_remap_matrix();
            }
            size_t rows = (size_t) dec_m.get_32();
            size_t cols = dec_m.get_16();
#ifdef BM_TRACE_SV_DESERIAL
            std::cout << "SV deserialize remap CSR: rows="
                      << (unsigned long long)rows
                      << ", cols=" << (unsigned long long)cols
                      << std::endl;
#endif
            if (cols > 256)
            {
                raise_invalid_format();
            }
            rmatr->resize(rows, cols, false);
            if (rows)
            {
                rmatr->set_zero();

                // read gamma encoded row lens
                remap_rlen_vect_.resize(0);
                {
                    bm::bit_in<bm::decoder> bi(dec_m);
                    for (size_t r = 0; r < rows; ++r)
                    {
                        unsigned rl = bi.gamma();
                        remap_rlen_vect_.push_back(rl);
                    } // for r
                }

                for (size_t r = 0; r < rows; ++r)
                {
                    unsigned char* BMRESTRICT row = rmatr->row(r);
                    size_t cnt = remap_rlen_vect_[r];
                    if (!cnt || cnt > 256)
                    {
                        raise_invalid_format(); // format corruption!
                    }
                    for (size_t j = 0; j < cnt; ++j)
                    {
                        unsigned idx = dec_m.get_8();
                        unsigned char v = dec_m.get_8();
                        row[idx] = v;
                    } // for j
                } // for r
            }
        }
        break;
    default:
        // re-map matrix code error
        raise_invalid_format();
    } // switch

    // finalize the remap matrix read
    //
    unsigned char end_tok = dec_m.get_8();
    if (end_tok != 'E')
    {
        raise_invalid_format();
    }
    sv.set_remap();
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::raise_invalid_header()
{
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization signature header");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::raise_invalid_64bit()
{
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization target (64-bit BLOB)");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::raise_invalid_bitdepth()
{
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization target (bit depth)");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::raise_invalid_format()
{
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization fromat (BLOB corruption?)");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
}

// -------------------------------------------------------------------------

template<typename SV>
void sparse_vector_deserializer<SV>::raise_missing_remap_matrix()
{
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization format (remap matrix)");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
}


// -----------------------------------------------------------------------------
// Implementations for: sparse_vector_deserialization_index
// -----------------------------------------------------------------------------

template<class BV>
bool sparse_vector_deserialization_index<BV>::equal(
    const sparse_vector_deserialization_index& other) const BMNOEXCEPT
{
    if (rows_.size() != other.rows_.size() ||
        !plane_offsets_.equal(other.plane_offsets_) ||
        digest_offset_ != other.digest_offset_ ||
        remap_offset_ != other.remap_offset_)
    {
        return false;
    }

    for (size_t i = 0; i < rows_.size(); ++i)
    {
        if (!rows_[i].equal(other.rows_[i]))
        {
            return false;
        }
    } // for i

    return true;
}

template<class BV>
void sparse_vector_deserialization_index<BV>::swap(
    sparse_vector_deserialization_index& other) BMNOEXCEPT
{
    rows_.swap(other.rows_);
    plane_offsets_.swap(other.plane_offsets_);
    bm::simple_swap(&digest_offset_, &other.digest_offset_);
    bm::simple_swap(&remap_offset_, &other.remap_offset_);
}

// -----------------------------------------------------------------------------
// Implementations for: sparse_vector_deserialization_index_serializer
// -----------------------------------------------------------------------------

template<class BV>
size_t sparse_vector_deserialization_index_serializer<BV>::max_serialize_mem(
    const index_type& index) const
{
    // The frame is followed by four 64-bit metadata fields.
    size_t bytes = (compact_ ? 8 : 12) + 4 * 8;
    const size_t offsets = index.plane_offsets_.size();
    bm::serialization_require(offsets <= (size_t(-1) - bytes) / 8);
    bytes += offsets * 8;

    const typename index_type::row_type empty;
    for (size_t i = 0; i < index.rows_.size(); ++i)
    {
        const auto& row = index.rows_[i];
        bytes = bm::sv_di_detail::add(bytes, 8);
        if (!row.equal(empty))
        {
            bytes = bm::sv_di_detail::add(bytes, child_.max_serialize_mem(row));
        }
    } // for i
    return bytes;
}

template<class BV>
size_t sparse_vector_deserialization_index_serializer<BV>::serialize(
    const index_type& index, unsigned char* data, size_t capacity)
{
    bm::serialization_require(data && capacity >= max_serialize_mem(index));
    bm::sv_di_detail::memory_output out{data, capacity};
    return serialize_to(index, out);
}

template<class BV>
size_t sparse_vector_deserialization_index_serializer<BV>::serialize(
    const index_type& index, buffer& data)
{
    data.resize(max_serialize_mem(index), false);
    bm::sv_di_detail::memory_output out{data.data(), data.size()};
    const size_t bytes = serialize_to(index, out);
    data.resize(bytes);
    return bytes;
}

template<class BV>
template<class OUT>
size_t sparse_vector_deserialization_index_serializer<BV>::serialize_to(
    const index_type& index, OUT& out)
{
    const size_t start = out.pos;
    if (!bm::sv_di_detail::begin(out, compact_, 1) ||
        !bm::sv_di_detail::write64(out, index.rows_.size()) ||
        !bm::sv_di_detail::write64(out, index.plane_offsets_.size()) ||
        !bm::sv_di_detail::write64(out, index.digest_offset_) ||
        !bm::sv_di_detail::write64(out, index.remap_offset_))
    {
        return 0;
    }

    for (size_t i = 0; i < index.plane_offsets_.size(); ++i)
    {
        if (!bm::sv_di_detail::write64(out, index.plane_offsets_[i]))
        {
            return 0;
        }
    } // for i

    child_.set_format(bm::deserialization_index_serializer<BV>::format_compact);
    const typename index_type::row_type empty;
    for (size_t i = 0; i < index.rows_.size(); ++i)
    {
        const auto& row = index.rows_[i];
        const size_t row_bytes = row.equal(empty) ? 0 : child_.serialize(row, scratch_);
        if (!bm::sv_di_detail::write64(out, row_bytes) ||
            (row_bytes && !out.write(scratch_.data(), row_bytes)))
        {
            return 0;
        }
    } // for i

    return bm::sv_di_detail::finish(out, start, compact_);
}

// -----------------------------------------------------------------------------
// Implementations for: sparse_vector_deserialization_index_deserializer
// -----------------------------------------------------------------------------
template<class BV>
size_t sparse_vector_deserialization_index_deserializer<BV>::deserialize(
    index_type& index, const unsigned char* data, size_t size)
{
    bm::serialization_require(data != 0);
    bm::sv_di_detail::memory_input in{data, size};
    return deserialize_from(index, in);
}

template<class BV>
template<class IN>
size_t sparse_vector_deserialization_index_deserializer<BV>::deserialize_from(
    index_type& index, IN& in)
{
    const size_t start = in.pos;
    size_t tail;
    if (!bm::sv_di_detail::begin_read(in, compact_, 1, tail))
    {
        return 0;
    }
    size_t rows, offsets, digest, remap;
    if (!bm::sv_di_detail::read_size(in, rows) ||
        !bm::sv_di_detail::read_size(in, offsets) ||
        !bm::sv_di_detail::read_size(in, digest) ||
        !bm::sv_di_detail::read_size(in, remap))
    {
        return 0;
    }

    // One length word per row and one word per cached offset must fit before allocation.
    bm::serialization_require(rows <= unsigned(-1) && offsets <= unsigned(-1) &&
                              rows <= in.remaining / 8 &&
                              offsets <= in.remaining / 8 - rows);
    index_type tmp;
    tmp.reset(unsigned(rows));

    tmp.plane_offsets_.resize(unsigned(offsets));
    tmp.digest_offset_ = digest;
    tmp.remap_offset_ = remap;

    for (size_t i = 0; i < offsets; ++i)
    {
        if (!bm::sv_di_detail::read_size(in, tmp.plane_offsets_[i]))
        {
            return 0;
        }
    } // for i

    child_.set_format(bm::deserialization_index_deserializer<BV>::format_compact);
    for (size_t i = 0; i < rows; ++i)
    {
        size_t row_bytes;
        if (!bm::sv_di_detail::read_size(in, row_bytes))
        {
            return 0;
        }
        bm::serialization_require(row_bytes <= in.remaining &&
                                  rows - i - 1 <= (in.remaining - row_bytes) / 8);
        if (!row_bytes)
        {
            continue;
        }
        scratch_.resize(row_bytes, false);
        if (!in.read(scratch_.data(), row_bytes))
        {
            return 0;
        }
        const size_t consumed = child_.deserialize(tmp.rows_[i], scratch_.data(), row_bytes);
        bm::serialization_require(consumed == row_bytes);
    } // for i
    bm::serialization_require(in.remaining == 0);
    in.remaining = tail;
    index.swap(tmp);

    return in.pos - start;
}

} // namespace bm

#include "bmsparsevec_serial_chunk.h"

#endif
