#ifndef BM_SPARSE_VEC_FLOAT_SERIAL_INCLUDED
#define BM_SPARSE_VEC_FLOAT_SERIAL_INCLUDED

/*
Copyright(c) 2026 Anatoliy Kuznetsov(tolikkuznetsov66 at gmail.com)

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

/*! \file sparse_vector_float_serial.h
    \brief Serialization for sparse_vector_float
*/

#include <memory.h>
#include <cstring>
#include <stdexcept>

#include "bm.h"

#include "bmsparsevec_float.h"
#include "bmsparsevec.h"
#include "bmsparsevec_serial.h"

namespace bm
{

template<class SV>
class sparse_vector_float_serial_layout
{
    template<class SVT> friend class sparse_vector_float_serializer;
    template<class SVT> friend class sparse_vector_float_deserializer;
public:
    typedef typename SV::value_type         value_type;
    typedef typename SV::bvector_type       bvector_type;
    typedef typename SV::sparse_vector_u    sparse_vector_u;

    /*! \brief constructor for serial_layout s*/
    sparse_vector_float_serial_layout() BMNOEXCEPT {}
    ~sparse_vector_float_serial_layout() {if (buf_)free(buf_);}
    sparse_vector_float_serial_layout(const sparse_vector_float_serial_layout&);

    
    /*!
        \brief resize capacity
        \param capacity - new capacity
        \return new buffer or 0 if failed
    */
    unsigned char* reserve(size_t capacity);

    /// return current serialized size
    size_t size();

    /// Set new serialized size
    void resize(size_t ssize);

    /// Set new serialized size (shrink)
    void shrink(size_t ssize);

    /// return serialization buffer capacity
    size_t  capacity() const BMNOEXCEPT;
    
    /// free memory
    void freemem() BMNOEXCEPT;

    /// Return serialization buffer pointer
    const unsigned char* buf() const BMNOEXCEPT { return buf_;  }

    /// Return serialization buffer pointer
    const unsigned char* data() const BMNOEXCEPT { return buf_;  }
    
private:
    unsigned char* buf_ = nullptr;  ///!< buf storing the serialized sparse_vector_float
    size_t size_ = 0;               ///!< how much space the buf is using
    size_t capacity_ = 0;           ///!< how much space is allocated to the buf
};


/**
    \brief Serializer for bm::sparse_vector_float<> containers.

    Serializes a floating sparse vector as a compact three-part BLOB: sign
    bit-vector, exponent sparse vector, and mantissa sparse vector. The exponent
    and mantissa planes use the regular sparse-vector serializer, so options such
    as bookmarks and XOR reference compression apply to the embedded sparse
    vectors. The resulting BLOB can be used for full, range, or masked gather
    deserialization, including deserialization-index assisted reads.

    @tparam SV bm::sparse_vector_float<> specialization.
    @ingroup sv
    @sa sparse_vector_float_deserializer
    @sa sparse_vector_float_serial_layout
*/
template<typename SV>
class sparse_vector_float_serializer
{
    template<class> friend class sv_serialization_plan;
public:
    typedef typename SV::bvector_type                bvector_type;
    typedef typename
    bm::serializer<bvector_type>::bv_ref_vector_type bv_ref_vector_type;
    typedef typename
    bm::serializer<bvector_type>::xor_sim_model_type xor_sim_model_type;
    typedef typename SV::sparse_vector_u             sparse_vector_type;

public:
    /// @brief constructor
    sparse_vector_float_serializer() {}

    /** Copy sign, exponent and mantissa settings, including the NULL preset.
        @param src Idle source, safe for concurrent readers. Keep any borrowed
        external XOR references and models immutable and alive during use.
        Each component retains its own buffers, counters and observers.
        Self-copy has no effect.
    */
    void copy_settings_from(const sparse_vector_float_serializer& src);

    /** Encode one sign, exponent or mantissa @p chunk from @p plan into
        reusable @p buffer. Call plan.init_worker() first and assemble all
        chunks in plan order before decoding.
    */
    void serialize_chunk(const bm::sv_serialization_plan<SV>& plan,
                         const bm::sv_serialization_chunk& chunk,
                         typename bm::serializer<bvector_type>::buffer& buffer);

    /** Select one preset for sign, exponent and mantissa serialization.
        @param level Bvector compression level (0 through 10).
        Valid levels also reset the NULL override.
        Invalid levels leave all component presets unchanged.
    */
    void set_compression_level(unsigned level) BMNOEXCEPT
    {
        signSerializer_.set_compression_level(level);
        exponentSerializer_.set_compression_level(level);
        mantissaSerializer_.set_compression_level(level);
    }

    /// Return the shared component compression preset.
    unsigned get_compression_level() const BMNOEXCEPT
        { return signSerializer_.get_compression_level(); }

    /** Select the preset for the shared NULL bitmap of nullable floats.
        @param level Bvector compression level (0 through 10). Invalid levels
            leave both sparse components unchanged.
        The sign vector and the exponent and mantissa values keep their level.
        @sa set_compression_level
    */
    void set_null_compression_level(unsigned level) BMNOEXCEPT;

    /// Return the effective NULL level of the exponent and mantissa components.
    unsigned get_null_compression_level() const BMNOEXCEPT
        { return exponentSerializer_.get_null_compression_level(); }

    /**
        Add skip-markers for faster range deserialization

        @param enable - TRUE searilization will add bookmark codes
        @param bm_interval - bookmark interval in (number of blocks)
                            (suggested between 4 and 512)
        smaller interval means more bookmarks added to the skip list thus
        more increasing the BLOB size
    */
    void set_bookmarks(bool enable, unsigned bm_interval = 256) BMNOEXCEPT;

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
        { set_xor_ref(false); }

    /** Turn ON and OFF XOR compression of sparse vectors
        Enables XOR reference compression for the sparse vector float.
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
    bool is_xor_ref() const BMNOEXCEPT;

    /*!
        \brief Serialize sparse vector into a memory buffer(s) structure
     
        \param sv                 - sparse vector to serialize
        \param sv_layout  - buffer structure to keep the result
        as defined in bm::serialization_flags
    */
    void serialize(const SV&                        sv,
                   sparse_vector_float_serial_layout<SV>& sv_layout);


    /** Stream the legacy-compatible composite BLOB using retained component buffers.
        @tparam OUT Buffered encoder supporting size, binding, flush and patch.
        @param sv Source vector.
        @param out Seekable output channel; finish remains caller-owned.
        @return True if all components and the header patch were written.
    */
    template<class OUT> bool serialize(const SV& sv, OUT& out);

protected:
    bm::serializer<bvector_type>                     signSerializer_;       ///!< serializer for the sign bvector
    bm::sparse_vector_serializer<sparse_vector_type> exponentSerializer_;   ///!< serializer for the exponent sparse_vector
    bm::sparse_vector_serializer<sparse_vector_type> mantissaSerializer_;   ///!< serializer for the mantissa sparse_vector
    
};

template<typename SV> class sparse_vector_float_deserializer;

/**
    Acceleration index for selective sparse_vector_float deserialization.

    The index is built once from a serialized sparse_vector_float BLOB and can
    be attached to a deserializer to speed up masked/gather deserialization.
    It lets the deserializer seek directly to serialized regions needed by the
    requested element mask and skip unrelated data.

    The object is reusable for the same serialized BLOB. Rebuild it whenever
    the serialized data changes.
*/
template<typename SV>
class sparse_vector_float_deserialization_index
{
    typedef typename SV::sparse_vector_u sparse_vector_type;
    typedef bm::sparse_vector_deserializer<sparse_vector_type> sparse_vector_deserializer_type;

public:
    typedef typename sparse_vector_deserializer_type::deserialization_index_type deserialization_index_type;

public:
    /** Compare both child indexes. @param other Reference. @return Equality. */
    bool equal(const sparse_vector_float_deserialization_index& other) const BMNOEXCEPT;
    /** Exchange both child indexes. @param other Index to exchange. */
    void swap(sparse_vector_float_deserialization_index& other) BMNOEXCEPT;
    void reset();
    void optimize();
    size_t count_offsets() const BMNOEXCEPT;
    /**
        \brief Count serialized bookmarks collected in the float child indexes.
        \ingroup bvserial
        \return Total bookmark entries across exponent and mantissa planes.
        \note The sign bit-vector is not stored in this gather index.
    */
    size_t count_bookmarks() const BMNOEXCEPT;
    size_t memory_used() const BMNOEXCEPT;

private:
    template<class T> friend class sparse_vector_float_deserialization_index_serializer;
    template<class T> friend class sparse_vector_float_deserialization_index_deserializer;
    friend class bm::sparse_vector_float_deserializer<SV>;
    template<class T> friend class streams_sparse_vector_float_deserializer;

    deserialization_index_type exponent_index_;
    deserialization_index_type mantissa_index_;
};

/** Persist exponent and mantissa indexes for a float sparse vector.
    Version 1 uses little-endian framing and the existing compact bvector index codec.
    @tparam SV Float sparse-vector type.
*/
template<class SV> class sparse_vector_float_deserialization_index_serializer
{
public:
    typedef typename SV::bvector_type BV; ///< Underlying bvector.
    typedef sparse_vector_float_deserialization_index<SV> index_type; ///< Source index.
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
    sparse_vector_deserialization_index_serializer<BV> child_; ///< Existing row codec.
};

/** Transactional bounded restore of a float sparse-vector index. @tparam SV Float sparse-vector type. */
template<class SV> class sparse_vector_float_deserialization_index_deserializer
{
public:
    typedef typename SV::bvector_type BV; ///< Underlying bvector.
    typedef sparse_vector_float_deserialization_index<SV> index_type; ///< Destination index.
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
    sparse_vector_deserialization_index_deserializer<BV> child_; ///< Existing row decoder.
};


/**
    \brief Deserializer for bm::sparse_vector_float<> BLOBs.

    Restores floating sparse vectors serialized by sparse_vector_float_serializer.
    The input BLOB contains sign bits plus embedded sparse-vector BLOBs for
    exponent and mantissa planes, so this class delegates most plane decoding to
    bm::sparse_vector_deserializer while preserving the float-vector NULL
    relationship between exponent and mantissa storage.

    Supported modes:
    - full deserialization into a target vector;
    - range deserialization for a closed [from, to] interval;
    - masked/gather deserialization using an address bit-vector;
    - optional deserialization-index assisted masked reads for repeated random
      access workloads.

    XOR reference vectors and deserialization indexes are non-owning attachments:
    the caller must keep them alive for the duration of deserializer use.

    @tparam SV bm::sparse_vector_float<> specialization.
    @ingroup sv
    @sa sparse_vector_float_serializer
    @sa sparse_vector_float_deserialization_index
*/
template<typename SV>
class sparse_vector_float_deserializer
{
    public:
    typedef typename SV::bvector_type       bvector_type;
    typedef typename SV::size_type          size_type;
    typedef typename bm::serializer<bvector_type>::bv_ref_vector_type bv_ref_vector_type;
    typedef typename SV::sparse_vector_u   sparse_vector_type;
    typedef bm::sparse_vector_deserializer<sparse_vector_type> sparse_vector_deserializer_type;
    typedef bm::sparse_vector_float_deserialization_index<SV> deserialization_index_type;

public:
    /// @brief constructor
    sparse_vector_float_deserializer();
    ~sparse_vector_float_deserializer();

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

    /*! Attach external deserialization index. */
    void set_deserialization_index(deserialization_index_type* index) BMNOEXCEPT;

    /*! Enable use of attached deserialization index for masked deserialization. */
    void set_deserialization_index_use(bool enable = true) BMNOEXCEPT;

    /*! Build deserialization index for the serialized float sparse vector. */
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
        Deserialize sparse vector float for the range [from, to]

        @param sv - [out] target sparse vector float to populate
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
                     const bvector_type& mask_bv);

private:
    sparse_vector_deserializer_type exponentDeserializer_;   ///!< Exponents deserializer
    sparse_vector_deserializer_type mantissaDeserializer_;   ///!< Mantissas deserializer
};

//---------------------------------------------------------------------

/*!
    \brief Serialize sparse vector float into a memory buffer(s) structure
 
    \param sv         - sparse vector float to serialize
    \param sv_layout  - buffer structure to keep the result
    \param temp_block - temporary buffer 
                        (allocate with BM_DECLARE_TEMP_BLOCK(x) for speed)
    
    \ingroup svserial
    
    @sa serialization_flags
    @sa sparse_vector_deserializer
*/
template<class SV>
void sparse_vector_float_serialize(
                const SV&                              sv,
                sparse_vector_float_serial_layout<SV>& sv_layout,
                bm::word_t*                            temp_block = 0)
{
    (void)temp_block;
    bm::sparse_vector_float_serializer<SV> sv_serializer;
//  sv_serializer.enable_xor_compression();
    sv_serializer.serialize(sv, sv_layout);
}

//---------------------------------------------------------------------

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
int sparse_vector_float_deserialize(SV& sv,
                              const unsigned char* buf,
                              bm::word_t* temp_block=0)
{
    (void)temp_block;
    bm::sparse_vector_float_deserializer<SV> sv_deserializer;
    sv_deserializer.deserialize(sv, buf);
    return 0;
}

//---------------------------------------------------------------------
//sparse_vec_float_serial_layout methods

template<class SV>
sparse_vector_float_serial_layout<SV>::sparse_vector_float_serial_layout(const sparse_vector_float_serial_layout<SV>&)
{}

//---------------------------------------------------------------------

template<class SV>
unsigned char* sparse_vector_float_serial_layout<SV>::reserve(size_t capacity)
{
    if (capacity > capacity_)
    {
            unsigned char* new_buf = (unsigned char*)realloc(buf_, capacity);
            if (new_buf)
            {
                buf_ = new_buf;
                capacity_ = capacity;
            }
        }
    return buf_;
}

//---------------------------------------------------------------------

template<class SV>
size_t sparse_vector_float_serial_layout<SV>::size()
{
    return size_;
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_serial_layout<SV>::resize(size_t ssize)
{
    reserve(ssize);
    size_ = ssize;
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_serial_layout<SV>::shrink(size_t ssize)
{
    if (ssize < size_)
        size_ = ssize;
}

//---------------------------------------------------------------------

template<class SV>
size_t sparse_vector_float_serial_layout<SV>::capacity() const BMNOEXCEPT
{
    return capacity_;
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_serial_layout<SV>::freemem() BMNOEXCEPT
{
    if (buf_)
    {
        ::free(buf_);
        buf_      = nullptr;
        capacity_ = 0;
        size_     = 0;
    }
}

//---------------------------------------------------------------------
//sparse_vec_float_serializer methods

template<class SV>
void sparse_vector_float_serializer<SV>::serialize_chunk(
                        const bm::sv_serialization_plan<SV>& plan,
                        const bm::sv_serialization_chunk& chunk,
                        typename bm::serializer<bvector_type>::buffer& buffer)
{
    plan.encode(*this, chunk, buffer);
}

template<class SV>
void sparse_vector_float_serializer<SV>::copy_settings_from(
                                    const sparse_vector_float_serializer& src)
{
    signSerializer_.copy_settings_from(src.signSerializer_);
    exponentSerializer_.copy_settings_from(src.exponentSerializer_);
    mantissaSerializer_.copy_settings_from(src.mantissaSerializer_);
}

template<class SV>
void sparse_vector_float_serializer<SV>::set_null_compression_level(unsigned level) BMNOEXCEPT
{
    exponentSerializer_.set_null_compression_level(level);
    mantissaSerializer_.set_null_compression_level(level);
}

template<class SV>
void sparse_vector_float_serializer<SV>::set_bookmarks(bool enable, unsigned bm_interval) BMNOEXCEPT
{
    signSerializer_.set_bookmarks(enable, bm_interval);
    exponentSerializer_.set_bookmarks(enable, bm_interval);
    mantissaSerializer_.set_bookmarks(enable, bm_interval);
}

template<class SV>
void sparse_vector_float_serializer<SV>::set_xor_ref(bool is_enabled) BMNOEXCEPT
{
    exponentSerializer_.set_xor_ref(is_enabled);
    mantissaSerializer_.set_xor_ref(is_enabled);
}

template<class SV>
void sparse_vector_float_serializer<SV>::set_xor_ref(const bv_ref_vector_type* bv_ref_ptr) BMNOEXCEPT
{
    exponentSerializer_.set_xor_ref(bv_ref_ptr);
    mantissaSerializer_.set_xor_ref(bv_ref_ptr);
}

template<class SV>
void sparse_vector_float_serializer<SV>::compute_sim_model(xor_sim_model_type& sim_model,
                                                            const bv_ref_vector_type& ref_vect,
                                                            const bm::xor_sim_params& params)
{
    exponentSerializer_.compute_sim_model(sim_model, ref_vect, params);
}

template<class SV>
void sparse_vector_float_serializer<SV>::set_sim_model(const xor_sim_model_type* sim_model) BMNOEXCEPT
{
    signSerializer_.set_sim_model(sim_model);
    exponentSerializer_.set_sim_model(sim_model);
    mantissaSerializer_.set_sim_model(sim_model);
}

template<class SV>
bool sparse_vector_float_serializer<SV>::is_xor_ref() const BMNOEXCEPT
{
    return mantissaSerializer_.is_xor_ref();
}

template<class SV>
void sparse_vector_float_serializer<SV>::serialize(const SV&                        sv,
                                                    sparse_vector_float_serial_layout<SV>& sv_layout)
{
    typedef typename SV::sparse_vector_u sparse_vector_u_type;

    typename serializer<typename SV::bvector_type>::buffer signBufTemp;
    sparse_vector_serial_layout<sparse_vector_u_type> expLayTemp;
    sparse_vector_serial_layout<sparse_vector_u_type> mantLayTemp;

    signSerializer_.serialize(sv.signs_, signBufTemp);
    exponentSerializer_.serialize(sv.exponents_, expLayTemp);
    
    const bvector_type* bv_non_null_mask = sv.exponents_.get_null_bvector();
    if (bv_non_null_mask)
    {
        mantissaSerializer_.set_serialize_external_null(false);
    }
    
    mantissaSerializer_.serialize(sv.mantissas_, mantLayTemp);

    size_t sign_size_ = signBufTemp.size();
    size_t exp_size_ = expLayTemp.size();
    size_t mant_size_ = mantLayTemp.size();

    size_t header_size = 3 + sizeof(size_t) * 3;
    size_t totalSize = header_size + signBufTemp.size() + expLayTemp.size() + mantLayTemp.size();

    sv_layout.resize(totalSize);
    unsigned char* dest = sv_layout.buf_;

    std::memcpy(dest, "bf0", 3);
    dest += 3;

    std::memcpy(dest, &sign_size_, sizeof(size_t));
    dest += sizeof(size_t);
    std::memcpy(dest, &exp_size_, sizeof(size_t));
    dest += sizeof(size_t);
    std::memcpy(dest, &mant_size_, sizeof(size_t));
    dest += sizeof(size_t);

    std::memcpy(dest, signBufTemp.data(), sign_size_);
    dest += sign_size_;
    std::memcpy(dest, expLayTemp.buf(), exp_size_);
    dest += exp_size_;
    std::memcpy(dest, mantLayTemp.buf(), mant_size_);
}

template<class SV>
template<class OUT>
bool sparse_vector_float_serializer<SV>::serialize(const SV& sv, OUT& out)
{
    if (!out.is_good()) return false;
    const size_t origin = out.size();
    const size_t header_size = 3 + 3 * sizeof(size_t);
    unsigned char header[header_size + 1] = {};
    std::memcpy(header, "bf0", 3);
    out.bind_buffer(header, sizeof(header));
    try
    {
        for (size_t i = 0; i < header_size; ++i) out.get_encoder().put_8(header[i]);
        if (!out.flush()) { out.unbind_buffer(); return false; }
    }
    catch (...) { out.unbind_buffer(); throw; }
    out.unbind_buffer();
    size_t start = out.size(), sizes[3];
    if (!signSerializer_.serialize(sv.signs_, out)) return false;
    sizes[0] = out.size() - start; start = out.size();
    if (!exponentSerializer_.serialize(sv.exponents_, out)) return false;
    sizes[1] = out.size() - start; start = out.size();
    mantissaSerializer_.set_serialize_external_null(!sv.exponents_.get_null_bvector());
    if (!mantissaSerializer_.serialize(sv.mantissas_, out)) return false;
    sizes[2] = out.size() - start;
    std::memcpy(header + 3, sizes, sizeof(sizes));
    return out.patch(origin, header, header_size);
}

//---------------------------------------------------------------------
// sparse_vector_float_deserialization_index methods

template<class SV>
void sparse_vector_float_deserialization_index<SV>::reset()
{
    exponent_index_.reset(0);
    mantissa_index_.reset(0);
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserialization_index<SV>::optimize()
{
    exponent_index_.optimize();
    mantissa_index_.optimize();
}

//---------------------------------------------------------------------

template<class SV>
size_t sparse_vector_float_deserialization_index<SV>::count_offsets() const BMNOEXCEPT
{
    return exponent_index_.count_offsets() + mantissa_index_.count_offsets();
}

//---------------------------------------------------------------------

template<class SV>
inline
size_t sparse_vector_float_deserialization_index<SV>::count_bookmarks() const BMNOEXCEPT
{
    return exponent_index_.count_bookmarks() + mantissa_index_.count_bookmarks();
}

//---------------------------------------------------------------------

template<class SV>
size_t sparse_vector_float_deserialization_index<SV>::memory_used() const BMNOEXCEPT
{
    return exponent_index_.memory_used() + mantissa_index_.memory_used();
}

//---------------------------------------------------------------------
//sparse_vec_float_deserializer methods

template<class SV>
sparse_vector_float_deserializer<SV>::sparse_vector_float_deserializer()
: exponentDeserializer_(), mantissaDeserializer_()
{}

//---------------------------------------------------------------------

template<class SV>
sparse_vector_float_deserializer<SV>::~sparse_vector_float_deserializer()
{}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserializer<SV>::set_finalization(bm::finalization is_final)
{
    exponentDeserializer_.set_finalization(is_final);
    mantissaDeserializer_.set_finalization(is_final);
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserializer<SV>::set_xor_ref(bv_ref_vector_type* bv_ref_ptr)
{
    exponentDeserializer_.set_xor_ref(bv_ref_ptr);
    mantissaDeserializer_.set_xor_ref(bv_ref_ptr);
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserializer<SV>::set_deserialization_index(
                                    deserialization_index_type* index) BMNOEXCEPT
{
    exponentDeserializer_.set_deserialization_index(
        index ? &index->exponent_index_ : 0);
    mantissaDeserializer_.set_deserialization_index(
        index ? &index->mantissa_index_ : 0);
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserializer<SV>::set_deserialization_index_use(
                                                            bool enable) BMNOEXCEPT
{
    exponentDeserializer_.set_deserialization_index_use(enable);
    mantissaDeserializer_.set_deserialization_index_use(enable);
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserializer<SV>::construct_deserialization_index(
                                    deserialization_index_type& index,
                                    const unsigned char* buf)
{
    const unsigned char* ptr = buf;
    if (ptr[0] != 'b' || ptr[1] != 'f' || ptr[2] != '0')
    {
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization signature header");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
    }
    ptr += 3;

    size_t sign_size, exp_size, mant_size;
    std::memcpy(&sign_size, ptr, sizeof(size_t));
    ptr += sizeof(size_t);
    std::memcpy(&exp_size,  ptr, sizeof(size_t));
    ptr += sizeof(size_t);
    std::memcpy(&mant_size, ptr, sizeof(size_t));
    ptr += sizeof(size_t);

    ptr += sign_size;
    exponentDeserializer_.construct_deserialization_index(index.exponent_index_, ptr);
    ptr += exp_size;
    (void)mant_size;
    mantissaDeserializer_.construct_deserialization_index(index.mantissa_index_, ptr);
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserializer<SV>::deserialize(SV& sv,
                                                        const unsigned char* buf,
                                                        bool clear_sv )
{
    if (buf[0] != 'b' || buf[1] != 'f' || buf[2] != '0')
    {
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization signature header");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
    }
    
    if (clear_sv)
        sv.clear();

    size_t sign_size, exp_size, mant_size;
    
    buf+=3;
    
    std::memcpy(&sign_size, buf, sizeof(size_t)); buf += sizeof(size_t);
    std::memcpy(&exp_size,  buf, sizeof(size_t)); buf += sizeof(size_t);
    std::memcpy(&mant_size, buf, sizeof(size_t)); buf += sizeof(size_t);

    bm::deserialize(sv.signs_, buf);
    buf += sign_size;

    exponentDeserializer_.deserialize(sv.exponents_, buf, clear_sv);
    buf += exp_size;
    
    if(is_rsc_sparse_vector<SV>::value)
    {
        sv.exponents_.sync(false, false);
        sv.mantissas_.attach_null_bvector(sv.exponents_);
    }
    mantissaDeserializer_.deserialize(sv.mantissas_, buf, clear_sv);
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserializer<SV>::deserialize_range(SV& sv, const unsigned char* buf,
                                                            size_type from, size_type to,
                                                            bool clear_sv)
{
    const unsigned char* ptr = buf;
    if (ptr[0] != 'b' || ptr[1] != 'f' || ptr[2] != '0')
    {
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization signature header");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
    }
    if (clear_sv)
        sv.clear();
    
    ptr+=3;

    size_t sign_size, exp_size, mant_size;
    std::memcpy(&sign_size, ptr, sizeof(size_t)); 
    ptr += sizeof(size_t);
    std::memcpy(&exp_size,  ptr, sizeof(size_t)); 
    ptr += sizeof(size_t);
    std::memcpy(&mant_size, ptr, sizeof(size_t)); 
    ptr += sizeof(size_t);
    
    bm::deserialize_range(sv.signs_,    ptr,              from, to);
    ptr += sign_size;
    exponentDeserializer_.deserialize_range(sv.exponents_, ptr, from, to);
    ptr += exp_size;
    mantissaDeserializer_.deserialize_range(sv.mantissas_, ptr, from, to);
}

//---------------------------------------------------------------------

template<class SV>
void sparse_vector_float_deserializer<SV>::deserialize(SV& sv,
                                                        const unsigned char* buf,
                                                        const bvector_type& mask_bv)
{
    const unsigned char* ptr = buf;
    if (ptr[0] != 'b' || ptr[1] != 'f' || ptr[2] != '0')
    {
#ifndef BM_NO_STL
    throw std::logic_error("BitMagic: Invalid serialization signature header");
#else
    BM_THROW(BM_ERR_SERIALFORMAT);
#endif
    }
    ptr+=3;
    sv.clear();

    size_t sign_size, exp_size, mant_size;
    std::memcpy(&sign_size, ptr, sizeof(size_t)); 
    ptr += sizeof(size_t);
    std::memcpy(&exp_size,  ptr, sizeof(size_t)); 
    ptr += sizeof(size_t);
    std::memcpy(&mant_size, ptr, sizeof(size_t)); 
    ptr += sizeof(size_t);

    bm::deserialize(sv.signs_, ptr);
    sv.signs_ &= mask_bv;
    ptr += sign_size;

    exponentDeserializer_.deserialize(sv.exponents_, ptr, mask_bv);
    ptr += exp_size;

    if constexpr (is_rsc_sparse_vector<sparse_vector_type>::value)
        sv.exponents_.sync(false, false);

    sv.attach_mantissa_null_plane_();
    mantissaDeserializer_.deserialize(sv.mantissas_, ptr, mask_bv);
}

//---------------------------------------------------------------------


// --------------------------------------------
// Implementations for: sparse_vector_float_deserialization_index
// --------------------------------------------
template<class SV>
bool sparse_vector_float_deserialization_index<SV>::equal(const sparse_vector_float_deserialization_index& other) const BMNOEXCEPT
{
    return exponent_index_.equal(other.exponent_index_) && mantissa_index_.equal(other.mantissa_index_);
}
template<class SV>
void sparse_vector_float_deserialization_index<SV>::swap(sparse_vector_float_deserialization_index& other) BMNOEXCEPT
{
    exponent_index_.swap(other.exponent_index_); mantissa_index_.swap(other.mantissa_index_);
}
// --------------------------------------------
// Implementations for: sparse_vector_float_deserialization_index_serializer
// --------------------------------------------
template<class SV>
size_t sparse_vector_float_deserialization_index_serializer<SV>::max_serialize_mem(const index_type& index) const
{
    return sv_di_detail::add(compact_ ? 8 : 12,
        sv_di_detail::add(child_.max_serialize_mem(index.exponent_index_), child_.max_serialize_mem(index.mantissa_index_)));
}
template<class SV>
size_t sparse_vector_float_deserialization_index_serializer<SV>::serialize(const index_type& index, unsigned char* data, size_t capacity)
{
    sv_di_detail::require(data && capacity >= max_serialize_mem(index));
    sv_di_detail::memory_output out{data, capacity}; return serialize_to(index, out);
}
template<class SV>
size_t sparse_vector_float_deserialization_index_serializer<SV>::serialize(const index_type& index, buffer& data)
{
    data.resize(max_serialize_mem(index));
    size_t n = serialize(index, data.data(), data.size()); data.resize(n); return n;
}
template<class SV>
template<class OUT>
size_t sparse_vector_float_deserialization_index_serializer<SV>::serialize_to(const index_type& index, OUT& out)
{
    const size_t start = out.pos;
    child_.set_compact(true);
    if (!sv_di_detail::begin(out, compact_, 2) ||
        !child_.serialize_to(index.exponent_index_, out) ||
        !child_.serialize_to(index.mantissa_index_, out)) return 0;
    return sv_di_detail::finish(out, start, compact_);
}
// ----------------------------------------------------------------------------
// Implementations for: sparse_vector_float_deserialization_index_deserializer
// ----------------------------------------------------------------------------

template<class SV>
size_t sparse_vector_float_deserialization_index_deserializer<SV>::deserialize(index_type& index, const unsigned char* data, size_t size)
{
    sv_di_detail::require(data != 0);
    sv_di_detail::memory_input in{data, size}; return deserialize_from(index, in);
}
template<class SV>
template<class IN>
size_t sparse_vector_float_deserialization_index_deserializer<SV>::deserialize_from(index_type& index, IN& in)
{
    const size_t start = in.pos; size_t tail;
    if (!sv_di_detail::begin_read(in, compact_, 2, tail)) return 0;
    index_type tmp; child_.set_compact(true);
    if (!child_.deserialize_from(tmp.exponent_index_, in) ||
        !child_.deserialize_from(tmp.mantissa_index_, in)) return 0;
    sv_di_detail::require(in.remaining == 0);
    in.remaining = tail; index.swap(tmp); return in.pos - start;
}

}//namespace bm
#endif
