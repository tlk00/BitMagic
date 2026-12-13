#ifndef BMSPARSEVEC_ALGO__H__INCLUDED__
#define BMSPARSEVEC_ALGO__H__INCLUDED__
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
/*! \file bmsparsevec_algo.h
    \brief Algorithms for bm::sparse_vector
*/

#ifndef BM__H__INCLUDED__
// BitMagic utility headers do not include main "bm.h" declaration 
// #include "bm.h" or "bm64.h" explicitly 
# error missing include (bm.h or bm64.h)
#endif

#include <limits>
#include <string.h>
#include <cstring>
#include <type_traits>

#include "bmdef.h"
#include "bmsparsevec.h"
#include "bmaggregator.h"
#include "bmbuffer.h"
#include "bmalgo.h"
#include "bmdef.h"

#ifdef _MSC_VER
# pragma warning( disable: 4146 )
#endif



/** \defgroup svalgo Sparse vector algorithms
    Sparse vector algorithms
    \ingroup svector
 */


namespace bm
{

/*!
    \brief Visit sparse vector values using chunked decode() instead of iterators.

    The visitor functor receives (value, is_null, idx). It can return a negative
    value to interrupt traversal, following the bit-vector visitor convention.
    This API is expected to be a fast traversal path compared to the traditional
    const_iterator approach, because it decodes values in reusable chunks.

    @param sv Sparse vector to traverse.
    @param func Visitor functor called as func(value, is_null, idx).
    @param buf_size Decode buffer size used for chunked traversal.

    \ingroup svalgo
*/
template<class SV, class Func>
int for_each_sparse(const SV& sv, Func& func,
                    typename SV::size_type buf_size = 8 * 1024)
{
    typedef typename SV::value_type value_type;
    typedef typename SV::size_type size_type;
    typedef typename SV::allocator_type allocator_type;
    typedef bm::heap_vector<value_type, allocator_type, true> buffer_type;

    const size_type sv_size = sv.size();
    if (!sv_size || !buf_size)
        return 0;

    buffer_type buf;
    value_type* buf_ptr = buf.resize_no_copy(buf_size);
    const typename SV::bvector_type* bv_null = sv.get_null_bvector();

    auto invoke_visitor = [&func](const value_type& value,
                              bool is_null, size_type idx) -> int
    {
        if constexpr (std::is_void<decltype(func(value, is_null, idx))>::value)
        {
            func(value, is_null, idx);
            return 0;
        }
        else
        {
            return func(value, is_null, idx);
        }
    };

    size_type pos = 0;
    while (pos < sv_size)
    {
        const size_type tail = sv_size - pos;
        const size_type dec_size = (tail < buf_size) ? tail : buf_size;

        sv.decode(buf_ptr, pos, dec_size, true);
        for (size_type i = 0; i < dec_size; ++i)
        {
            const size_type idx = pos + i;
            const bool is_null = bv_null && !bv_null->test(idx);
            int ret = invoke_visitor(buf_ptr[i], is_null, idx);
            if (ret < 0)
                return ret;
        } // for i
        pos += dec_size;
    } // while
    return 0;
}

/*!
    \brief Visit sparse vector values selected by a bit-vector filter.

    The visitor functor receives (value, is_null, idx). It can return a negative
    value to interrupt traversal, following the bit-vector visitor convention.
    This overload enumerates the filter bit-vector into sorted index chunks and
    uses gather() to decode only selected sparse vector values.

    @param sv Sparse vector to traverse.
    @param filter_bv Bit-vector filter selecting vector indexes to visit.
    @param func Visitor functor called as func(value, is_null, idx).
    @param buf_size Gather buffer size used for filtered chunk traversal.

    \ingroup svalgo
*/
template<class SV, class Func>
int for_each_sparse(const SV& sv,
                    const typename SV::bvector_type& filter_bv,
                    Func& func,
                    typename SV::size_type buf_size = 1024)
{
    typedef typename SV::value_type value_type;
    typedef typename SV::size_type size_type;
    typedef typename SV::allocator_type allocator_type;
    typedef bm::heap_vector<value_type, allocator_type, true> buffer_type;
    typedef bm::heap_vector<size_type, allocator_type, true> index_buffer_type;

    const size_type sv_size = sv.size();
    if (!sv_size || !buf_size)
        return 0;

    buffer_type buf;
    index_buffer_type idx_buf;
    value_type* buf_ptr = buf.resize_no_copy(buf_size);
    size_type* idx_ptr = idx_buf.resize_no_copy(buf_size);
    const typename SV::bvector_type* bv_null = sv.get_null_bvector();

    auto invoke_visitor = [&func](const value_type& value,
                              bool is_null, size_type idx) -> int
    {
        if constexpr (std::is_void<decltype(func(value, is_null, idx))>::value)
        {
            func(value, is_null, idx);
            return 0;
        }
        else
        {
            return func(value, is_null, idx);
        }
    };

    if constexpr (bm::is_rsc_sparse_vector<SV>::value)
    {
        index_buffer_type idx_tmp_buf;
        size_type* idx_tmp_ptr = idx_tmp_buf.resize_no_copy(buf_size);

        typename SV::bvector_type::enumerator en = filter_bv.first();
        while (en.valid())
        {
            size_type idx_cnt = 0;
            for (; en.valid() && idx_cnt < buf_size; ++en)
            {
                const size_type idx = *en;
                if (idx >= sv_size)
                    break;
                idx_ptr[idx_cnt++] = idx;
            } // for en

            if (!idx_cnt)
                break;

            sv.gather(buf_ptr, idx_ptr, idx_tmp_ptr, idx_cnt, bm::BM_SORTED);

            for (size_type i = 0; i < idx_cnt; ++i)
            {
                const size_type idx = idx_ptr[i];
                const bool is_null = bv_null && !bv_null->test(idx);
                int ret = invoke_visitor(buf_ptr[i], is_null, idx);
                if (ret < 0)
                    return ret;
            } // for i
        } // while
    }
    else
    {
        typename SV::bvector_type::enumerator en = filter_bv.first();
        while (en.valid())
        {
            size_type idx_cnt = 0;
            for (; en.valid() && idx_cnt < buf_size; ++en)
            {
                const size_type idx = *en;
                if (idx >= sv_size)
                    break;
                idx_ptr[idx_cnt++] = idx;
            } // for en

            if (!idx_cnt)
                break;

            sv.gather(buf_ptr, idx_ptr, idx_cnt, bm::BM_SORTED);

            for (size_type i = 0; i < idx_cnt; ++i)
            {
                const size_type idx = idx_ptr[i];
                const bool is_null = bv_null && !bv_null->test(idx);
                int ret = invoke_visitor(buf_ptr[i], is_null, idx);
                if (ret < 0)
                    return ret;
            } // for i
        } // while
    }
    return 0;
}

/*!
    \brief Visit sparse float vector values using chunked decode_buf().

    The float specialization keeps scratch buffers for exponent and mantissa
    planes. For RSC sparse floats this lets decode_buf() run one rank/count pass
    and scatter both planes together. This API is expected to be a fast traversal
    path compared to the traditional const_iterator approach.

    @param sv Sparse float vector to traverse.
    @param func Visitor functor called as func(value, is_null, idx).
    @param buf_size Decode buffer size used for chunked traversal.

    \ingroup svalgo
*/
template<class SV, class Func>
int for_each_sparse(const sparse_vector_float<SV>& sv, Func& func,
                    typename sparse_vector_float<SV>::size_type buf_size =
                                                        8 * 1024)
{
    typedef sparse_vector_float<SV> svf_type;
    typedef typename svf_type::value_type value_type;
    typedef typename svf_type::size_type size_type;
    typedef typename svf_type::unsigned_value_type unsigned_value_type;
    typedef typename svf_type::allocator_type allocator_type;
    typedef bm::heap_vector<value_type, allocator_type, true> buffer_type;
    typedef bm::heap_vector<unsigned_value_type, allocator_type, true>
                                                        unsigned_buffer_type;

    const size_type sv_size = sv.size();
    if (!sv_size || !buf_size)
        return 0;

    buffer_type buf;
    unsigned_buffer_type exp_buf;
    unsigned_buffer_type mant_buf;
    value_type* buf_ptr = buf.resize_no_copy(buf_size);
    unsigned_value_type* exp_buf_ptr = exp_buf.resize_no_copy(buf_size);
    unsigned_value_type* mant_buf_ptr = mant_buf.resize_no_copy(buf_size);
    const typename svf_type::bvector_type* bv_null = sv.get_null_bvector();

    auto invoke_visitor = [&func](const value_type& value,
                              bool is_null, size_type idx) -> int
    {
        if constexpr (std::is_void<decltype(func(value, is_null, idx))>::value)
        {
            func(value, is_null, idx);
            return 0;
        }
        else
        {
            return func(value, is_null, idx);
        }
    };

    size_type pos = 0;
    while (pos < sv_size)
    {
        const size_type tail = sv_size - pos;
        const size_type dec_size = (tail < buf_size) ? tail : buf_size;

        sv.decode_buf(buf_ptr, exp_buf_ptr, mant_buf_ptr, pos, dec_size, true);
        for (size_type i = 0; i < dec_size; ++i)
        {
            const size_type idx = pos + i;
            const bool is_null = bv_null && !bv_null->test(idx);
            int ret = invoke_visitor(buf_ptr[i], is_null, idx);
            if (ret < 0)
                return ret;
        } // for i
        pos += dec_size;
    } // while
    return 0;
}

/*!
    \brief Visit sparse float vector values selected by a bit-vector filter.

    The visitor functor receives (value, is_null, idx). It can return a negative
    value to interrupt traversal, following the bit-vector visitor convention.
    This overload enumerates the filter bit-vector into sorted index chunks and
    uses gather() to decode only selected sparse float vector values.

    @param sv Sparse float vector to traverse.
    @param filter_bv Bit-vector filter selecting vector indexes to visit.
    @param func Visitor functor called as func(value, is_null, idx).
    @param buf_size Gather buffer size used for filtered chunk traversal.

    \ingroup svalgo
*/
template<class SV, class Func>
int for_each_sparse(const sparse_vector_float<SV>& sv,
                    const typename sparse_vector_float<SV>::bvector_type& filter_bv,
                    Func& func,
                    typename sparse_vector_float<SV>::size_type buf_size = 1024)
{
    typedef sparse_vector_float<SV> svf_type;
    typedef typename svf_type::value_type value_type;
    typedef typename svf_type::size_type size_type;
    typedef typename svf_type::allocator_type allocator_type;
    typedef bm::heap_vector<value_type, allocator_type, true> buffer_type;
    typedef bm::heap_vector<size_type, allocator_type, true> index_buffer_type;

    const size_type sv_size = sv.size();
    if (!sv_size || !buf_size)
        return 0;

    buffer_type buf;
    index_buffer_type idx_buf;
    value_type* buf_ptr = buf.resize_no_copy(buf_size);
    size_type* idx_ptr = idx_buf.resize_no_copy(buf_size);
    const typename svf_type::bvector_type* bv_null = sv.get_null_bvector();

    auto invoke_visitor = [&func](const value_type& value,
                              bool is_null, size_type idx) -> int
    {
        if constexpr (std::is_void<decltype(func(value, is_null, idx))>::value)
        {
            func(value, is_null, idx);
            return 0;
        }
        else
        {
            return func(value, is_null, idx);
        }
    };

    typename svf_type::bvector_type::enumerator en = filter_bv.first();
    while (en.valid())
    {
        size_type idx_cnt = 0;
        for (; en.valid() && idx_cnt < buf_size; ++en)
        {
            const size_type idx = *en;
            if (idx >= sv_size)
                break;
            idx_ptr[idx_cnt++] = idx;
        } // for en

        if (!idx_cnt)
            break;

        sv.gather(buf_ptr, idx_ptr, idx_cnt, bm::BM_SORTED);

        for (size_type i = 0; i < idx_cnt; ++i)
        {
            const size_type idx = idx_ptr[i];
            const bool is_null = bv_null && !bv_null->test(idx);
            int ret = invoke_visitor(buf_ptr[i], is_null, idx);
            if (ret < 0)
                return ret;
        } // for i
    } // while
    return 0;
}

/*!
    \brief Clip dynamic range for signal higher than specified
    
    \param  svect - sparse vector to do clipping
    \param  high_bit - max bit (inclusive) allowed for this signal vector
    
    
    \ingroup svalgo
    \sa dynamic_range_clip_low
*/
template<typename SV>
void dynamic_range_clip_high(SV& svect, unsigned high_bit)
{
    unsigned sv_planes = svect.slices();
    
    BM_ASSERT(sv_planes > high_bit && high_bit > 0);
    
    typename SV::bvector_type bv_acc;
    unsigned i;
    
    // combine all the high bits into accumulator vector
    for (i = high_bit+1; i < sv_planes; ++i)
    {
        if (typename SV::bvector_type* bv = svect.slice(i))
        {
            bv_acc.bit_or(*bv);
            svect.free_slice(i);
        }
    } // for i
    
    // set all bits ON for all low vectors, which happen to be clipped
    for (i = high_bit; true; --i)
    {
        typename SV::bvector_type* bv = svect.get_create_slice(i);
        bv->bit_or(bv_acc);
        if (!i)
            break;
    } // for i
}


/*!
    \brief Clip dynamic range for signal lower than specified (boost)
    
    \param  svect - sparse vector to do clipping
    \param  low_bit - low bit (inclusive) allowed for this signal vector
    
    \ingroup svalgo
    \sa dynamic_range_clip_high 
*/
template<typename SV>
void dynamic_range_clip_low(SV& svect, unsigned low_bit)
{
    if (low_bit == 0) return; // nothing to do
    BM_ASSERT(svect.slices() > low_bit);
    
    unsigned sv_planes = svect.slices();
    typename SV::bvector_type bv_acc1;
    unsigned i;
    
    // combine all the high bits into accumulator vector
    for (i = low_bit+1; i < sv_planes; ++i)
    {
        if (typename SV::bvector_type* bv = svect.slice(i))
            bv_acc1.bit_or(*bv);
    } // for i
    
    // accumulate all vectors below the clipping point
    typename SV::bvector_type bv_acc2;
    typename SV::bvector_type* bv_low_plane = svect.get_create_slice(low_bit);
    
    for (i = low_bit-1; true; --i)
    {
        if (typename SV::bvector_type* bv = svect.slice(i))
        {
            bv_acc2.bit_or(*bv);
            svect.free_slice(i);
            if (i == 0)
                break;
        }
    } // for i
    
    // now we want to set 1 in the clipping low plane based on
    // exclusive or (XOR) between upper and lower parts)
    // as a result high signal (any bits in the upper planes) gets
    // slightly lower value (due to clipping) low signal gets amplified
    // (lower contrast algorithm)
    
    bv_acc1.bit_xor(bv_acc2);
    bv_low_plane->bit_or(bv_acc1);
}

/**
    Find first mismatch (element which is different) between two sparse vectors
    (uses linear scan in bit-vector planes)

    Function works with both NULL and NOT NULL vectors
    NULL means unassigned (uncertainty), so first mismatch NULL is a mismatch
    even if values in vectors can be formally the same (i.e. 0)

    @param sv1 - vector 1
    @param sv2 - vector 2
    @param midx - mismatch index
    @param null_proc - defines if we want to include (not) NULL
                  vector into comparison (bm::use_null) or not.
                  By default search takes NULL vector into account 

    @return true if mismatch found

    @sa sparse_vector_find_mismatch

    \ingroup svalgo
*/
template<typename SV>
bool sparse_vector_find_first_mismatch(const SV& sv1,
                                       const SV& sv2,
                                       typename SV::size_type& midx,
                                       bm::null_support  null_proc = bm::use_null)
{
    typename SV::size_type mismatch = bm::id_max;
    bool found = false;

    unsigned sv_idx = 0;

    unsigned planes1 = (unsigned)sv1.get_bmatrix().rows();
    BM_ASSERT(planes1);

    typename SV::bvector_type_const_ptr bv_null1 = sv1.get_null_bvector();
    typename SV::bvector_type_const_ptr bv_null2 = sv2.get_null_bvector();

    // for RSC vector do NOT compare NULL planes

    if (bm::conditional<SV::is_rsc_support::value>::test())
    {
        //--planes1;
    }
    else // regular sparse vector - may have NULL planes
    {
        if (null_proc == bm::use_null)
        {
            if (bv_null1 && bv_null2) // both (not) NULL vectors present
            {
                bool f = bv_null1->find_first_mismatch(*bv_null2, midx, mismatch);
                if (f && (midx < mismatch)) // better mismatch found
                {
                    found = f; mismatch = midx;
                }
            }
            else // one or both NULL vectors are not present
            {
                if (bv_null1)
                {
                    typename SV::bvector_type bv_tmp; // TODO: get rid of temp bv
                    bv_tmp.resize(sv2.size());
                    bv_tmp.invert(); // turn into true NULL vector

                    // find first NULL value (mismatch)
                    bool f = bv_null1->find_first_mismatch(bv_tmp, midx, mismatch);
                    if (f && (midx < mismatch)) // better mismatch found
                    {
                        found = f; mismatch = midx;
                    }
                }
                if (bv_null2)
                {
                    typename SV::bvector_type bv_tmp; // TODO: get rid of temp bv
                    bv_tmp.resize(sv1.size());
                    bv_tmp.invert();

                    bool f = bv_null2->find_first_mismatch(bv_tmp, midx, mismatch);
                    if (f && (midx < mismatch)) // better mismatch found
                    {
                        found = f; mismatch = midx;
                    }
                }
            }
        } // null_proc
    }

    for (unsigned i = 0; mismatch && (i < planes1); ++i)
    {
        typename SV::bvector_type_const_ptr bv1 = sv1.get_slice(i);
        if (bv1 == bv_null1)
            bv1 = 0;
        typename SV::bvector_type_const_ptr bv2 = sv2.get_slice(i);
        if (bv2 == bv_null2)
            bv2 = 0;

        if (!bv1)
        {
            if (!bv2)
                continue;
            bool f = bv2->find(midx);
            if (f && (midx < mismatch))
            {
                found = f; sv_idx = 2; mismatch = midx;
            }
            continue;
        }
        if (!bv2)
        {
            BM_ASSERT(bv1);
            bool f = bv1->find(midx);
            if (f && (midx < mismatch))
            {
                found = f; sv_idx = 1; mismatch = midx;
            }
            continue;
        }
        // both planes are not NULL
        //
        bool f = bv1->find_first_mismatch(*bv2, midx, mismatch);
        if (f && (midx < mismatch)) // better mismatch found
        {
            found = f; mismatch = midx;
            // which vector has '1' at mismatch position?
            if (bm::conditional<SV::is_rsc_support::value>::test())
                sv_idx = (bv1->test(mismatch)) ? 1 : 2;
        }

    } // for i

    // RSC address translation here
    //
    if (bm::conditional<SV::is_rsc_support::value>::test())
    {
        if (found) // RSC address translation
        {
            BM_ASSERT(sv1.is_compressed());
            BM_ASSERT(sv2.is_compressed());

            switch (sv_idx)
            {
            case 1:
                found = sv1.find_rank(midx + 1, mismatch);
                break;
            case 2:
                found = sv2.find_rank(midx + 1, mismatch);
                break;
            default: // unknown, try both
                BM_ASSERT(0);
            }
            BM_ASSERT(found);
            midx = mismatch;
        }
        if (null_proc == bm::use_null)
        {
            // no need for address translation in this case
            bool f = bv_null1->find_first_mismatch(*bv_null2, midx, mismatch);
            if (f && (midx < mismatch)) // better mismatch found
            {
                found = f; mismatch = midx;
            }
        }
    }

    midx = mismatch; // minimal mismatch
    return found;
}

/**
    Find mismatch vector, indicating positions of mismatch between two sparse vectors
    (uses linear scan in bit-vector planes)

    Function works with both NULL and NOT NULL vectors

    @param bv - [out] - bit-ector with mismatch positions indicated as 1s
    @param sv1 - vector 1
    @param sv2 - vector 2
    @param null_proc - rules of processing for (not) NULL plane
      bm::no_null - NULLs from both vectors are treated as uncertainty
                    and NOT included into final result
      bm::use_null - difference in NULLs accounted into the result

    @sa sparse_vector_find_first_mismatch

    \ingroup svalgo
*/
template<typename SV1, typename SV2>
void sparse_vector_find_mismatch(typename SV1::bvector_type& bv,
                                 const SV1&                  sv1,
                                 const SV2&                  sv2,
                                 bm::null_support            null_proc)
{
    typedef typename SV1::bvector_type       bvector_type;
    typedef typename bvector_type::allocator_type        allocator_type;
    typedef typename allocator_type::allocator_pool_type allocator_pool_type;

    allocator_pool_type  pool; // local pool for blocks
    typename bvector_type::mem_pool_guard mp_guard_bv;
    mp_guard_bv.assign_if_not_set(pool, bv);


    if (bm::conditional<SV1::is_rsc_support::value>::test())
    {
        BM_ASSERT(0); // TODO: fixme
    }
    if (bm::conditional<SV2::is_rsc_support::value>::test())
    {
        BM_ASSERT(0); // TODO: fixme
    }

    bv.clear();

    unsigned planes = sv1.effective_slices();; // slices();
    if (planes < sv2.slices())
        planes = sv2.slices();

    for (unsigned i = 0; i < planes; ++i)
    {
        typename SV1::bvector_type_const_ptr bv1 = sv1.get_slice(i);
        typename SV2::bvector_type_const_ptr bv2 = sv2.get_slice(i);

        if (!bv1)
        {
            if (!bv2)
                continue;
            bv |= *bv2;
            continue;
        }
        if (!bv2)
        {
            BM_ASSERT(bv1);
            bv |= *bv1;
            continue;
        }

        // both planes are not NULL, compute XOR diff
        //
        bvector_type bv_xor;
        typename bvector_type::mem_pool_guard mp_guard;
        mp_guard.assign_if_not_set(pool, bv_xor);

        bv_xor.bit_xor(*bv1, *bv2, SV1::bvector_type::opt_none);
        bv |= bv_xor;

    } // for i

    // size mismatch check
    {
        typename SV1::size_type sz1 = sv1.size();
        typename SV2::size_type sz2 = sv2.size();
        if (sz1 != sz2)
        {
            if (sz1 < sz2)
            {
            }
            else
            {
                bm::xor_swap(sz1, sz2);
            }
            bv.set_range(sz1, sz2-1);
        }
    }

    // NULL processings
    //
    typename SV1::bvector_type_const_ptr bv_null1 = sv1.get_null_bvector();
    typename SV2::bvector_type_const_ptr bv_null2 = sv2.get_null_bvector();

    switch (null_proc)
    {
    case bm::no_null:
        // NULL correction to exclude all NULL (unknown) values from the result set
        //  (AND with NOT NULL vector)
        if (bv_null1 && bv_null2)
        {
            bvector_type bv_or;
            typename bvector_type::mem_pool_guard mp_guard;
            mp_guard.assign_if_not_set(pool, bv_or);

            bv_or.bit_or(*bv_null1, *bv_null2, bvector_type::opt_none);
            bv &= bv_or;
        }
        else
        {
            if (bv_null1)
                bv &= *bv_null1;
            if (bv_null2)
                bv &= *bv_null2;
        }
    break;
    case bm::use_null:
        if (bv_null1 && bv_null2)
        {
            bvector_type bv_xor;
            typename bvector_type::mem_pool_guard mp_guard;
            mp_guard.assign_if_not_set(pool, bv_xor);

            bv_xor.bit_xor(*bv_null1, *bv_null2, bvector_type::opt_none);
            bv |= bv_xor;
        }
        else
        {
            bvector_type bv_null;
            typename bvector_type::mem_pool_guard mp_guard;
            mp_guard.assign_if_not_set(pool, bv_null);
            if (bv_null1)
            {
                bv_null = *bv_null1;
                bv_null.resize(sv1.size());
            }
            if (bv_null2)
            {
                bv_null = *bv_null2;
                bv_null.resize(sv2.size());
            }
            bv_null.invert();
            bv |= bv_null;
        }
    break;
    default:
        BM_ASSERT(0);
    }
}

/**
    \brief Index for SV sorted vectors for approximate range queries

    @internal
 */
template<typename SV>
class sv_sample_index
{
public:
    typedef typename SV::value_type                             value_type;
    typedef typename SV::size_type                              size_type;
    typedef typename SV::bvector_type                           bvector_type;
    typedef typename bvector_type::allocator_type               allocator_type;
    typedef bm::dynamic_heap_matrix<value_type, allocator_type> heap_matrix_type;

    sv_sample_index(){}
    sv_sample_index(const SV& sv, unsigned s_factor)
    {
        construct(sv, s_factor);
    }



    /**
        Build sampling index for the sorted sprase vector
        @param sv - string sparse vector to index
        @param s_factor - sampling factor
    */
    void construct(const SV& sv, unsigned s_factor);


    /// Original SV size
    size_type sv_size() const BMNOEXCEPT { return sv_size_; }

    /// Index size (number of sampled elements)
    size_type size() const BMNOEXCEPT { return idx_size_; }

    /// returns true if all index values are unique
    bool is_unique() const BMNOEXCEPT { return idx_unique_; }

    /// find range (binary)
    /// @internal
    bool bfind_range(const value_type* search_str,
                     size_t            in_len,
                     size_type&        l,
                     size_type&        r) const BMNOEXCEPT;

    /// find common prefix between index elements and search string
    ///
    size_type common_prefix_length(const value_type* search_str,
                                   size_t in_len,
                                   size_type l, size_type r) const BMNOEXCEPT;


    /**
        recalculate range into SV coordinates range [from..to)
    */
    void recalc_range(const value_type* search_str,
                      size_type&        l,
                      size_type&        r) const BMNOEXCEPT;

    /// Return length of minimal indexed string
    size_t get_min_len() const BMNOEXCEPT { return min_key_len_; }



private:
    heap_matrix_type      s_cache_; ///< cache for SV sampled elements
    unsigned              s_factor_ = 0;
    size_type             sv_size_ = 0;       ///< original sv size
    size_type             idx_size_ = 0;      ///< index size
    bool                  idx_unique_ = true; ///< inx value unique or there are dups?
    size_t                min_key_len_ = 0;   ///< minimal key size in index
};


/**
    @internal Refine one aligned 128, 256 or 512-bit window for sorted integer equality.
    Plane pointers retain BM's GAP tag and empty/full block representation.
*/
template<unsigned Words>
class sv_search_window
{
public:
    /// Return the first matching bit relative to the window, or its width.
    /// planes supplies the low bits of key in plane order. offset is the
    /// bit offset of the aligned window. bits counts the varying low planes.
    unsigned find(const bm::word_t* const* planes, unsigned offset,
                  bm::id64_t key, unsigned bits) BMNOEXCEPT;

private:
    /// Intersect candidates with the requested bit in block at bit offset.
    /// Return false when the window becomes empty.
    bool match(const bm::word_t* block, unsigned offset, unsigned bit) BMNOEXCEPT;

    static constexpr unsigned width = Words * 32;
    alignas(64) bm::word_t candidates_[Words]; ///< Surviving positions in row order.
};

// -----------------------------------------------------------------------------

template<unsigned Words>
bool sv_search_window<Words>::match(const bm::word_t* block,
                                    unsigned offset, unsigned bit) BMNOEXCEPT
{
    if (!block || IS_FULL_BLOCK(block))
    {
        return bit == unsigned(block != nullptr);
    }
    bm::word_t any = 0;
    if (BM_IS_GAP(block))
    {
        const bm::gap_word_t* gap = BMGAP_PTR(block);
        unsigned value;
        unsigned i = bm::gap_bfind(gap, offset, &value);
        const unsigned end = offset + width;
        if (gap[i] >= end - 1)
        {
            return value == bit;
        }
        // Discard only the mismatching runs inside this window.
        unsigned pos = offset;
        do
        {
            unsigned next = unsigned(gap[i++]) + 1;
            if (next > end)
            {
                next = end;
            }
            if (value != bit)
            {
                bm::sub_bit_block(candidates_, pos - offset, next - pos);
            }
            pos = next;
            value ^= 1;
        } while (pos < end);
        for (unsigned j = 0; j < Words; ++j)
        {
            any |= candidates_[j];
        } // for j
    }
    else
    {
        block += offset >> bm::set_word_shift;
        const bm::word_t invert = bit - 1u;
        for (unsigned j = 0; j < Words; ++j)
        {
            candidates_[j] &= block[j] ^ invert;
            any |= candidates_[j];
        } // for j
    }
    return any != 0;
}

// -----------------------------------------------------------------------------

template<unsigned Words>
unsigned sv_search_window<Words>::find(const bm::word_t* const* planes,
                                       unsigned offset, bm::id64_t key,
                                       unsigned bits) BMNOEXCEPT
{
    BM_ASSERT(bits && bits <= 64);
    BM_ASSERT(!(offset % width) && offset + width <= bm::gap_max_bits);
    for (unsigned j = 0; j < Words; ++j)
    {
        candidates_[j] = ~0u;
    } // for j

    const unsigned word = offset >> bm::set_word_shift;
    unsigned plane = 0;
    for (; plane + 4 <= bits; plane += 4)
    {
        // Low integer planes often form consecutive plain blocks. Test them
        // together so a miss can exit before traversing higher GAP planes.
        const auto* p0 = planes[plane];
        const auto* p1 = planes[plane + 1];
        const auto* p2 = planes[plane + 2];
        const auto* p3 = planes[plane + 3];
        const unsigned b0 = unsigned(key >> plane) & 1u;
        const unsigned b1 = unsigned(key >> (plane + 1)) & 1u;
        const unsigned b2 = unsigned(key >> (plane + 2)) & 1u;
        const unsigned b3 = unsigned(key >> (plane + 3)) & 1u;
        if (IS_VALID_ADDR(p0) && IS_VALID_ADDR(p1) &&
            IS_VALID_ADDR(p2) && IS_VALID_ADDR(p3) &&
            !(BM_IS_GAP(p0) | BM_IS_GAP(p1) | BM_IS_GAP(p2) | BM_IS_GAP(p3)))
        {
            if (!bm::bit_window_and_4way<Words>(candidates_, p0 + word, p1 + word,
                    p2 + word, p3 + word, b0 - 1u, b1 - 1u, b2 - 1u, b3 - 1u))
            {
                return width;
            }
        }
        else if (!match(p0, offset, b0) || !match(p1, offset, b1) ||
                 !match(p2, offset, b2) || !match(p3, offset, b3))
        {
            return width;
        }
    } // for plane
    for (; plane < bits; ++plane)
    {
        if (!match(planes[plane], offset, unsigned(key >> plane) & 1u))
        {
            return width;
        }
    } // for plane
    for (unsigned j = 0; j < Words; ++j)
    {
        if (candidates_[j])
        {
            return j * 32 + bm::bit_scan_forward32(candidates_[j]);
        }
    } // for j
    return width;
}

// -----------------------------------------------------------------------------

/**
    @internal Two levels of inclusive maxima in native numeric order, one per
    64K-row block and one per sample interval. The plane directory borrows
    pointers from the bound vector, which must remain unchanged.
*/
template<class SVect>
class sv_int_sample_index
{
    typedef typename SVect::value_type value_type;
    typedef typename SVect::size_type size_type;
    typedef typename SVect::allocator_type allocator_type;
    static constexpr unsigned planes = sizeof(value_type) * 8;

public:
    /// Index non-empty sorted sv at step rows per sample. Step divides 64K.
    void construct(const SVect& sv, unsigned step);

    /// Forget the binding and all borrowed pointers, retaining index capacity.
    void reset() BMNOEXCEPT;

    /// Search the bound samples for value. On success set pos to its first row.
    /// Step must match the interval used by construct().
    template<unsigned Step>
    bool find(value_type value, size_type& pos) const BMNOEXCEPT;

private:
    bm::heap_vector<value_type, allocator_type, true> block_maxima_; ///< Last value of each 64K-row block.
    bm::heap_vector<value_type, allocator_type, true> maxima_; ///< Last value of each interval.
    bm::heap_vector<const bm::word_t*, allocator_type, true> blocks_; ///< Blocks by row group and plane.
    size_type size_ = 0; ///< Bound row count, zero when inactive.
    value_type first_ = 0; ///< Inclusive lower bound for the first interval.
};

// -----------------------------------------------------------------------------

template<class SVect>
void sv_int_sample_index<SVect>::reset() BMNOEXCEPT
{
    size_ = 0;
    block_maxima_.clear();
    maxima_.clear();
    blocks_.clear();
}

// -----------------------------------------------------------------------------

template<class SVect>
void sv_int_sample_index<SVect>::construct(const SVect& sv, unsigned step)
{
    BM_ASSERT(sv.size() && step && !(bm::gap_max_bits % step));
    const size_type last = sv.size() - 1;
    const size_type count = last / step + 1;
    const size_type nb = (last >> bm::set_block_shift) + 1;
    if (count > (std::numeric_limits<size_t>::max)() / sizeof(value_type) ||
        nb > (std::numeric_limits<size_t>::max)() / (planes * sizeof(bm::word_t*)))
    {
        SVect::throw_bad_alloc();
    }
    auto* maxima = maxima_.resize_no_copy(size_t(count));
    auto* block_maxima = block_maxima_.resize_no_copy(size_t(nb));
    auto* blocks = blocks_.resize_no_copy(size_t(nb) * planes);
    first_ = sv.get(0);
    for (size_type s = 0; s < count; ++s)
    {
        maxima[s] = sv.get(s + 1 == count ? last : (s + 1) * step - 1);
        BM_ASSERT((s ? maxima[s - 1] : first_) <= maxima[s]);
    } // for s
    const size_type factor = bm::gap_max_bits / step;
    for (size_type b = 0; b < nb; ++b)
    {
        block_maxima[b] = maxima[b + 1 == nb ? count - 1 : (b + 1) * factor - 1];
        unsigned i, j;
        bm::get_block_coord(b, i, j);
        for (unsigned p = 0; p < planes; ++p)
        {
            const auto* bv = sv.get_slice(p);
            *blocks++ = bv ? bv->get_blocks_manager().get_block_ptr(i, j) : nullptr;
        } // for p
    } // for b
    size_ = sv.size();
}

// -----------------------------------------------------------------------------

template<class SVect>
template<unsigned Step>
bool sv_int_sample_index<SVect>::find(value_type value, size_type& pos) const BMNOEXCEPT
{
    if (!size_ || value < first_ || value > block_maxima_.back())
    {
        return false;
    }
    if (value == first_)
    {
        pos = 0;
        return true;
    }
    // At both levels select the earliest range that can contain value.
    const size_t block = bm::lower_bound_idx(block_maxima_.data(), block_maxima_.size(), value);
    BM_ASSERT(block < block_maxima_.size());
    constexpr size_t factor = bm::gap_max_bits / Step;
    const size_t first_sample = block * factor;
    const size_t remaining = maxima_.size() - first_sample;
    const size_t count = remaining < factor ? remaining : factor;
    const size_t local = bm::lower_bound_idx(maxima_.data() + first_sample, count, value);
    BM_ASSERT(local < count);
    const size_t s = first_sample + local;
    // The previous maximum is strictly less than value, even for duplicates.
    // ZigZag codes are monotone within either sign. Across zero use the
    // largest endpoint magnitude to bound the significant planes.
    const auto low = SVect::s2u(s ? maxima_[s - 1] : first_);
    const auto high = SVect::s2u(maxima_[s]);
    bm::id64_t varying = low ^ high;
    if constexpr (SVect::is_signed())
    {
        if (varying & 1u)
        {
            varying = low | high;
        }
    }
    const unsigned bits = bm::bit_scan_reverse(varying) + 1;
    const auto key = SVect::s2u(value);
    const size_type start = size_type(s) * Step;
    const auto* blocks = blocks_.data() + block * planes;
    constexpr unsigned width = Step < 512 ? Step : 512;
    bm::sv_search_window<width / 32> window;
    const unsigned offset = unsigned(start & bm::set_block_mask);
    const unsigned valid = size_ - start < Step ? unsigned(size_ - start) : Step;
    // For factors 128, 256 and 512 the interval fits in one window. For
    // longer intervals search in row order to return the earliest duplicate.
    for (unsigned i = 0; i < Step; i += width)
    {
        if constexpr (Step > width)
        {
            if (i >= valid)
            {
                break;
            }
        }
        unsigned bit = window.find(blocks, offset + i, key, bits);
        if (bit != width)
        {
            // Padding in the last physical window follows every valid row.
            if (bit >= valid - i)
            {
                return false;
            }
            pos = start + i + bit;
            return true;
        }
    } // for i
    return false;
}

// -----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
class sparse_vector_scanner;

template<typename... T>
struct sparse_vector_scanner_void_type
{
    typedef void type;
};

template<typename SV, unsigned S_FACTOR, typename = void>
class sparse_vector_scanner_float_storage
{};

template<typename SV, unsigned S_FACTOR>
class sparse_vector_scanner_float_storage<SV, S_FACTOR,
    typename sparse_vector_scanner_void_type<typename SV::sparse_vector_u>::type>
{
protected:
    typedef bm::sparse_vector_scanner<typename SV::sparse_vector_u, S_FACTOR>
                                                svf_scanner_type;

    svf_scanner_type& get_svf_scanner() BMNOEXCEPT
        { return svf_scanner_; }

private:
    svf_scanner_type svf_scanner_;
};


/**
    \brief algorithms for sparse_vector scan/search
 
    Scanner uses properties of bit-vector planes to answer questions
    like "find all sparse vector elements equivalent to XYZ".

    Class uses fast algorithms based on properties of bit-planes.
    This is NOT a brute force, direct scan, scanner uses search space pruning and cache optimizations
    to run the search.

    S_FACTOR specifies samples per 65536 rows for bound sorted searches.
    Powers of two from 4 through 64 are supported, default 16. Integer sparse
    vectors also accept 128, 256 and 512. Higher factors trade more index
    memory for smaller search intervals.
 
    @ingroup svalgo
    @ingroup setalgo
*/
template<typename SV, unsigned S_FACTOR>
class sparse_vector_scanner : private sparse_vector_scanner_float_storage<SV, S_FACTOR>
{
public:
    typedef typename SV::bvector_type       bvector_type;
    typedef const bvector_type*             bvector_type_const_ptr;
    typedef bvector_type*                   bvector_type_ptr;
    typedef typename SV::value_type         value_type;
    typedef typename SV::size_type          size_type;
    
    typedef typename bvector_type::allocator_type        allocator_type;
    typedef typename allocator_type::allocator_pool_type allocator_pool_type;

    typedef bm::aggregator<bvector_type>                 aggregator_type;
    typedef
    bm::heap_vector<value_type, typename bvector_type::allocator_type, true>
                                                    remap_vector_type;
    typedef
    bm::heap_vector<bvector_type*, allocator_type, true> bvect_vector_type;
    typedef
    typename aggregator_type::bv_count_vector_type bv_count_vector_type;

    /**
       Scanner options to control execution
     */
    typedef
    typename aggregator_type::run_options run_options;

    template<typename SV_Other, unsigned S_FACTOR_Other>
    friend class sparse_vector_scanner;
    
public:


    /**
        Pipeline to run multiple searches against a particular SV faster using cache optimizations.
        USAGE:
        - setup the pipeline (add searches)
        - run all searches at once
        - get the search results (in the order it was added)
     */
    template<class Opt = bm::agg_run_options<> >
    class pipeline
    {
    public:
        typedef
        typename aggregator_type::template pipeline<Opt> aggregator_pipeline_type;
    public:
        pipeline(const SV& sv)
            : sv_(sv), bv_and_mask_(0),
            eff_slices_(sv_.get_bmatrix().calc_effective_rows_not_null())
        {}

        /// Set pipeline run options
        run_options& options() BMNOEXCEPT
            { return agg_pipe_.options(); }

        /// Get pipeline run options
        const run_options& get_options() const BMNOEXCEPT
            { return agg_pipe_.options(); }

        /** Set pipeline mask bit-vector to restrict the search space
            @param bv_mask - pointer to bit-vector restricting search to vector indexes marked
            as 1s. Pointer ownership is not transferred, NULL value resets the mask.
            bv_mask defines the mask for all added searches.

        */
        void set_search_mask(const bvector_type* bv_mask) BMNOEXCEPT;

        /**
          Set search limit for results. Requires that bit-counting to be enabled in the template parameters.
          Warning: search limit is approximate (for performance reasons) so it can occasinally find more
          than requested. It cannot find less. Search limit works for individual results (not ORed aggregate)
          @param limit - search limit (target population count to search for)
         */
        void set_search_count_limit(size_type limit) BMNOEXCEPT
            { agg_pipe_.set_search_count_limit(limit); }

        /**
            Attach OR (aggregator vector).
            Pipeline results all will be OR-ed (UNION) into the OR target vector
           @param bv_or - OR target vector
         */
        void set_or_target(bvector_type* bv_or) BMNOEXCEPT
            { agg_pipe_.set_or_target(bv_or); }

        /*! @name pipeline fill-in methods */
        //@{

        /**
            Add new search string
            @param str - zero terminated string pointer to configure a search for
         */
        void add(const typename SV::value_type* str);

        /** Prepare pipeline for the execution (resize and init internal structures)
            Once complete, you cannot add() to it.
        */
        void complete() { agg_pipe_.complete(); }
        
        bool is_complete() const BMNOEXCEPT
            { return agg_pipe_.is_complete(); }

        size_type size() const BMNOEXCEPT { return agg_pipe_.size(); }

        //@}

        /** Return results vector used for pipeline execution */
        bvect_vector_type& get_bv_res_vector()  BMNOEXCEPT
            { return agg_pipe_.get_bv_res_vector(); }
        /** Return results vector count used for pipeline execution */

        bv_count_vector_type& get_bv_count_vector()  BMNOEXCEPT
            { return agg_pipe_.get_bv_count_vector(); }


        /**
            get aggregator pipeline (access to compute internals)
            @internal
         */
         aggregator_pipeline_type& get_aggregator_pipe() BMNOEXCEPT
            { return agg_pipe_; }

    protected:
        friend class sparse_vector_scanner;

        pipeline(const pipeline&) = delete;
        pipeline& operator=(const pipeline&) = delete;
    protected:
        const SV&                    sv_;               ///< target sparse vector ref
        aggregator_pipeline_type     agg_pipe_;         ///< traget aggregator pipeline
        remap_vector_type            remap_value_vect_; ///< remap buffer
        const bvector_type*          bv_and_mask_;
        size_t                       eff_slices_; ///< number of effectice NOT NULL value slices
    };

public:
    sparse_vector_scanner();

    /**
        \brief bind sparse vector for all searches
        
        \param sv - input sparse vector to bind for searches
        \param sorted - source index is sorted, build index for binary search

        For integer bfind_eq(), bind a nondecreasing vector without NULLs.
        Binding indexes the last key of each 64K-row block and of each
        sample interval. Lookup searches interval maxima only in the first
        block whose maximum reaches the key.
        The scanner borrows plane blocks. Keep sv alive and unchanged until
        reset_binding() or rebind, including no optimize() or freeze() calls.
        A sorted integer binding with unassigned entries raises a range error.
    */
    void bind(const SV& sv, bool sorted);

    /**
        \brief reset sparse vector binding
    */
    void reset_binding() BMNOEXCEPT;


    /*! @name Find in scalar vector */
    //@{

    /**
        \brief find all sparse vector elements EQ to search value

        Find all sparse vector elements equivalent to specified value

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] == value)
    */
    void find_eq(const SV&  sv, value_type  value, bvector_type& bv_out);


    /**
        \brief find all sparse vector elements EQ to search value

        Find all sparse vector elements equivalent to specified value

        \param sv - input sparse vector
        \param value - value to search for
        \param bi - back insert iterator for the search results
    */
    template<typename BII>
    void find_eq(const SV&  sv, value_type  value, BII bi);


    /**
        \brief find first sparse vector element

        Find all sparse vector elements equivalent to specified value.
        Works well if sperse vector represents unordered set

        \param sv - input sparse vector
        \param value - value to search for
        \param pos - output found sparse vector element index
     
        \return true if found
    */
    bool find_eq(const SV&  sv, value_type value, size_type& pos);

    /**
        \brief binary search for position in the sorted sparse vector

        Method assumes the sparse array is sorted, if value is found pos returns its index,
        if not found, pos would contain index where it could be inserted to maintain the order

        \param sv - input sparse vector
        \param val - value to search for
        \param pos - output sparse vector element index (actual index if found or insertion
                    point if not found)

        \return true if value found
    */
    bool bfind(const SV&  sv, const value_type  val, size_type&  pos);

    /**
        \brief Find the first equal element in a bound sorted integer vector.
        \param value Native signed or unsigned integer to look up.
        \param pos Receives the first matching row, unchanged on a miss.
        \return True on an exact match. An empty or inactive index returns false.
        \sa bind, reset_binding, bfind
    */
    bool bfind_eq(value_type value, size_type& pos) const BMNOEXCEPT;

    /**
        \brief find all elements  sparse vector element greater (>) than value

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] > value)
    */
    void find_gt(const SV& sv, value_type  val, bvector_type&  bv_out);

    /**
        \brief find all elements  sparse vector element greater or equal (>=) than value

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] >= value)
    */
    void find_ge(const SV& sv, value_type  val, bvector_type&  bv_out);


    /**
        \brief find all elements  sparse vector element less  (<) than value

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] < value)
    */
    void find_lt(const SV& sv, value_type  val, bvector_type&  bv_out);

    /**
        \brief find all elements  sparse vector element less  or equal (<=) than value

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] <= value)
    */
    void find_le(const SV& sv, value_type  val, bvector_type&  bv_out);


    /**
        \brief find all elements  sparse vector element in closed range [left..right] interval

        \param sv - input sparse vector
        \param from - range from
        \param to - range to
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] <= value)
    */
    void find_range(const SV&  sv,
                    value_type from, value_type to,
                    bvector_type&  bv_out);


    //@}


    // --------------------------------------------------
    //
    /*! @name Find in bit-transposed string vector */
    //@{


    /**
        \brief find sparse vector elements (string)
        @param sv  - sparse vector of strings to search
        @param str - string to search for
        @param bv_out - search result bit-vector (search result masks 1 elements)
    */
    bool find_eq_str(const SV& sv, const value_type* str, bvector_type& bv_out);

    /**
        \brief find sparse vector elementa (string) in the attached SV
        @param str - string to search for
        @param bv_out - search result bit-vector (search result masks 1 elements)
    */
    bool find_eq_str(const value_type* str, bvector_type& bv_out);

    /**
        \brief find first sparse vector element (string)
        @param sv  - sparse vector of strings to search
        @param str - string to search for
        @param pos - [out] index of the first found
    */
    bool find_eq_str(const SV& sv, const value_type* str, size_type&  pos);

    /**
        \brief binary find first sparse vector element (string)
        Sparse vector must be attached (bind())
        @param str - string to search for
        @param pos - [out] index of the first found
        @sa bind
    */
    bool find_eq_str(const value_type* str, size_type& pos);

    /**
        \brief find sparse vector elements  with a given prefix (string)
        @param sv  - sparse vector of strings to search
        @param str - string prefix to search for
                     "123" is a prefix for "1234567"
        @param bv_out - search result bit-vector (search result masks 1 elements)
    */
    bool find_eq_str_prefix(const SV& sv, const value_type* str,
                            bvector_type& bv_out);

    /**
        \brief find sparse vector elements using search pipeline
        @param pipe  - pipeline to run
     */
    template<class TPipe>
    void find_eq_str(TPipe& pipe);

    /**
        \brief binary find first sparse vector element (string). Sparse vector must be sorted.

        @param sv  - sparse vector of strings to search
        @param str - string prefix to search for
        @param pos - [out] first position found
    */
    bool bfind_eq_str(const SV& sv,
                      const value_type* str, size_type& pos);

    /**
        \brief lower bound search for an array position
     
        Method assumes the sparse array is sorted
     
        \param sv - input sparse vector
        \param str - value to search for
        \param pos - output sparse vector element index

        \return true if value found
    */
    bool lower_bound_str(const SV&            sv,
                         const value_type*    str,
                         size_type&           pos);

    /**
        \brief binary find first sparse vector element (string)
        Sparse vector must be sorted and attached (use method bind())

        @param str - string prefix to search for
        @param pos - [out] first position found

        @sa bind
    */
    bool bfind_eq_str(const value_type* str, size_type& pos);

    /**
        \brief binary find first sparse vector element (string)
        Sparse vector must be sorted and attached (use method bind())

        @param str - string prefix to search for
        @param len - string length
        @param pos - [out] first position found

        @sa bind
    */
    bool bfind_eq_str(const value_type* str, size_t len, size_type& pos);


    //@}
     // --------------------------------------------------
    //
    /*! @name Find in sparse_vector_float */
    //@{

    /**
        \brief find all elements in a sparse_vector_float greater (>) than value

        \param sv - input sparse_vector_float
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] > value)
    */
    void find_gt_float(const SV& sv, value_type  val, bvector_type&  bv_out);

    /**
        \brief find all elements in a sparse_vector_float greater or equal (>=) than value

        \param sv - input sparse_vector_float
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] >= value)
    */
    void find_ge_float(const SV& sv, value_type  val, bvector_type&  bv_out);


    /**
        \brief find all elements in a sparse_vector_float less  (<) than value

        \param sv - input sparse_vector_float
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] < value)
    */
    void find_lt_float(const SV& sv, value_type  val, bvector_type&  bv_out);

    /**
        \brief find all elements in a sparse_vector_float less  or equal (<=) than value

        \param sv - input sparse_vector_float
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] <= value)
    */
    void find_le_float(const SV& sv, value_type  val, bvector_type&  bv_out);


    /**
        \brief find all elements in a sparse_vector_float in closed range [left..right] interval

        \param sv - input sparse_vector_float
        \param from - range from
        \param to - range to
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] <= value)
    */
    void find_range_float(const SV&  sv,
                        value_type from, value_type to,
                        bvector_type&  bv_out);
    
    /**
        \brief find all elements in a sparse_vector_float in open range [left..right] interval

        \param sv - input sparse_vector_float
        \param from - range from
        \param to - range to
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] <= value)
    */
    void find_range_float_unbounded(const SV&  sv,
                                    value_type from, value_type to,
                                    bvector_type&  bv_out);

    //@}

    /**
        \brief find all sparse vector elements EQ to 0
        \param sv - input sparse vector
        \param bv_out - output bit-vector (search result masks 1 elements)
        \param null_correct - flag to perform NULL correction
    */
    void find_zero(const SV& sv, bvector_type& bv_out, bool null_correct = true);

    /*!
        \brief Find non-zero elements
        Output vector is computed as a logical OR (join) of all planes

        \param  sv - input sparse vector
        \param  bv_out - output bit-bector of non-zero elements
    */
    void find_nonzero(const SV& sv, bvector_type& bv_out);

    /*!
        \brief Find non-negative elements, honoring the current AND mask.
        Output vector includes zeros and positive values.

        \param  sv - input sparse vector
        \param  bv_out - output bit-vector of non-negative elements
    */
    void find_nonnegative(const SV& sv, bvector_type& bv_out);


    /**
        \brief invert search result ("EQ" to "not EQ")

        \param  sv - input sparse vector
        \param  bv_out - output bit-bector of non-zero elements
    */
    void invert(const SV& sv, bvector_type& bv_out);

    /**
        \brief find all values A IN (C, D, E, F)
        \param  sv - input sparse vector
        \param  start - start iterator (set to search) 
        \param  end   - end iterator (set to search)
        \param  bv_out - output bit-bector of non-zero elements
     */
    template<typename It>
    void find_eq(const SV&  sv,
                 It    start, 
                 It    end,
                 bvector_type& bv_out)
    {
        typename bvector_type::mem_pool_guard mp_guard;
        mp_guard.assign_if_not_set(pool_, bv_out); // set algorithm-local memory pool to avoid heap contention

        bvector_type bv1;
        typename bvector_type::mem_pool_guard mp_guard1(pool_, bv1);
        bool any_zero = false;
        for (; start < end; ++start)
        {
            value_type v = *start;
            any_zero |= (v == 0);
            bool found = find_eq_with_nulls(sv, v, bv1);
            if (found)
                bv_out.bit_or(bv1);
            else
            {
                BM_ASSERT(!bv1.any());
            }
        } // for
        if (any_zero)
            correct_nulls(sv, bv_out);
    }
    
    /// For internal purposes only. Sets AND mask for search operations.
    ///
    /// @internal
    ///
    void set_and_mask(const bvector_type* bv_mask)
        { bv_and_mask_ = bv_mask; }


    /// For testing purposes only
    ///
    /// @internal
    void find_eq_with_nulls_horizontal(const SV& sv, value_type value,
                                       bvector_type&  bv_out);

    /**
        \brief Internal/testing greater-than search implementation.

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - search result bit-vector
        \param null_correct - if true, exclude NULL values during finalization
        \param apply_mask - if true, apply the current scanner AND mask in the search
        \param finalize_result - if true, decompress and NULL-correct the result
        @internal
    */
    void find_gt_horizontal(const SV&      sv,
                            value_type     value,
                            bvector_type&  bv_out,
                            bool null_correct = true,
                            bool apply_mask = true,
                            bool finalize_result = true);

    /**
        \brief Internal unsigned greater-than search implementation.

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - search result bit-vector
        \param null_correct - if true, exclude NULL values during finalization
        \param finalize_result - if true, decompress and NULL-correct the result
        @internal
    */
    void find_gt_horizontal_u(const SV&      sv,
                              value_type     value,
                              bvector_type&  bv_out,
                              bool null_correct = true,
                              bool finalize_result = true);

    /**
        \brief Internal signed greater-than search implementation.

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - search result bit-vector
        \param null_correct - if true, exclude NULL values during finalization
        \param finalize_result - if true, decompress and NULL-correct the result
        @internal
    */
    void find_gt_horizontal_s(const SV&      sv,
                              value_type     value,
                              bvector_type&  bv_out,
                              bool null_correct = true,
                              bool finalize_result = true);


    /** Exclude possible NULL values from the result vector
        \param  sv - input sparse vector
        \param  bv_out - output bit-bector of non-zero elements
    */
    void correct_nulls(const SV& sv, bvector_type& bv_out);

    /// Return allocator pool for blocks
    ///  (Can be used to improve performance of repeated searches with the same scanner)
    ///
    allocator_pool_type& get_bvector_alloc_pool() BMNOEXCEPT { return pool_; }
    
protected:

    template<class Scanner>
    class and_mask_guard
    {
    public:
        typedef typename std::remove_reference<Scanner>::type scanner_type;
        typedef typename scanner_type::bvector_type scanner_bvector_type;

        and_mask_guard(Scanner& scanner, const scanner_bvector_type* bv_mask) BMNOEXCEPT
            : scanner_(scanner), bv_mask_save_(scanner.bv_and_mask_)
        {
            scanner_.set_and_mask(bv_mask);
        }

        ~and_mask_guard() BMNOEXCEPT
        {
            scanner_.set_and_mask(bv_mask_save_);
        }

    private:
        and_mask_guard(const and_mask_guard&) = delete;
        and_mask_guard& operator=(const and_mask_guard&) = delete;

    private:
        Scanner& scanner_;
        const scanner_bvector_type* bv_mask_save_;
    };

    template<bool BOUND>
    bool bfind_eq_str_impl(const SV& sv,
                           const value_type* str, size_t in_len,
                           bool remaped,
                           size_type& pos);


    /// Remap input value into SV char encodings
    static
    bool remap_tosv(remap_vector_type& remap_vect_target,
                    const value_type* str,
                    const SV& sv);

    /// set search boundaries (hint for the aggregator)
    void set_search_range(size_type from, size_type to) BMNOEXCEPT;
    
    /// reset (disable) search range
    void reset_search_range() BMNOEXCEPT;

    /// find value (may include NULL indexes)
    bool find_eq_with_nulls(const SV&   sv,
                            value_type         value,
                            bvector_type&      bv_out,
                            size_type          search_limit = 0);

    /// find first value (may include NULL indexes)
    bool find_first_eq(const SV&   sv,
                       value_type  value,
                       size_type&  idx);
    
    /// find first string value (may include NULL indexes)
    bool find_first_eq(const SV&          sv,
                       const value_type*  str,
                       size_t             in_len,
                       size_type&         idx,
                       bool               remaped,
                       unsigned           prefix_len);

    /// find EQ str / prefix impl
    bool find_eq_str_impl(const SV&                      sv,
                     const value_type* str,
                     bvector_type& bv_out,
                     bool prefix_sub);

    /// Prepare aggregator for AND-SUB (EQ) search
    bool prepare_and_sub_aggregator(const SV& sv, value_type value,
                                    bool apply_mask = true);

    /**
        \brief Internal integer equality search without finalization.

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - internal address-space search result bit-vector
        \param apply_mask - if true, apply the current scanner AND mask in the search
        @internal
    */
    void find_eq_internal(const SV& sv, value_type value,
                          bvector_type& bv_out,
                          bool apply_mask);

    /**
        \brief Internal integer greater-than search without finalization.

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - internal address-space search result bit-vector
        \param apply_mask - if true, apply the current scanner AND mask in the search
        @internal
    */
    void find_gt_internal(const SV& sv, value_type value,
                          bvector_type& bv_out,
                          bool apply_mask);

    /**
        \brief Internal integer greater-or-equal search without finalization.

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - internal address-space search result bit-vector
        \param apply_mask - if true, apply the current scanner AND mask in the search
        @internal
    */
    void find_ge_internal(const SV& sv, value_type value,
                          bvector_type& bv_out,
                          bool apply_mask);
    
    /**
        \brief Internal integer greater-or-equal search without finalization.

        \param sv - input sparse vector
        \param value - value to search for
        \param bv_out - internal address-space search result bit-vector
        @internal
    */
    void find_le_internal(const SV& sv, value_type val,
                          bvector_type& bv_out);
    
    /**
        \brief internal find all elements in a sparse_vector_float greater (>) than value

        \param sv - input sparse_vector_float
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] > value)
        @internal
    */
    void find_gt_float_internal(const SV& sv, value_type  val, bvector_type&  bv_out);

    /**
        \brief internal find all elements in a sparse_vector_float greater or equal (>=) than value

        \param sv - input sparse_vector_float
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] >= value)
        @internal
    */
    void find_ge_float_internal(const SV& sv, value_type  val, bvector_type&  bv_out);


    /**
        \brief internal find all elements in a sparse_vector_float less  (<) than value

        \param sv - input sparse_vector_float
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] < value)
        @internal
    */
    void find_lt_float_internal(const SV& sv, value_type  val, bvector_type&  bv_out);

    /**
        \brief internal find all elements in a sparse_vector_float less  or equal (<=) than value

        \param sv - input sparse_vector_float
        \param value - value to search for
        \param bv_out - search result bit-vector (search result  is a vector of 1s when sv[i] <= value)
        @internal
    */
    void find_le_float_internal(const SV& sv, value_type  val, bvector_type&  bv_out);

    /// Prepare aggregator for AND-SUB (EQ) search (string)
    bool prepare_and_sub_aggregator(const SV&  sv,
                                    const value_type*  str,
                                    unsigned octet_start,
                                    bool prefix_sub);

    /// Rank-Select decompression for RSC vectors
    void decompress(const SV&   sv, bvector_type& bv_out);

    /**
        \brief Invert search result in the sparse vector internal address space.

        \param sv - input sparse vector
        \param bv_out - bit-vector to invert
        @internal
    */
    void invert_internal(const SV& sv, bvector_type& bv_out);

    /**
        \brief Finalize internal search result with optional mask, decompression and NULL correction.

        \param sv - input sparse vector
        \param bv_out - internal search result bit-vector to finalize
        \param apply_mask - if true, apply the current scanner AND mask before decompression
        \param null_correct - if true, exclude NULL values after decompression
        @internal
    */
    void finalize_search_result(const SV& sv,
                                bvector_type& bv_out,
                                bool apply_mask,
                                bool null_correct);

    /// Return true if EQ predicate may include zero-coded NULL elements.
    static bool needs_null_correct_eq(value_type value) BMNOEXCEPT
        { return value == value_type(0); }

    /// Return true if GT predicate may include zero-coded NULL elements.
    static bool needs_null_correct_gt(value_type value) BMNOEXCEPT
    {
        if constexpr (std::is_signed<value_type>::value)
            return value < value_type(0);
        else
            return false;
    }

    /// Return true if GE predicate may include zero-coded NULL elements.
    static bool needs_null_correct_ge(value_type value) BMNOEXCEPT
    {
        if constexpr (std::is_signed<value_type>::value)
            return value <= value_type(0);
        else
            return value == value_type(0);
    }

    /// Return true if LT predicate may include zero-coded NULL elements.
    static bool needs_null_correct_lt(value_type value) BMNOEXCEPT
        { return value > value_type(0); }

    /// Return true if LE predicate may include zero-coded NULL elements.
    static bool needs_null_correct_le(value_type value) BMNOEXCEPT
    {
        if constexpr (std::is_signed<value_type>::value)
            return value >= value_type(0);
        else
            return true;
    }

    /// compare sv[idx] with input str
    template <bool BOUND>
    int compare_str(const SV& sv, size_type idx,
                    const value_type* str) const BMNOEXCEPT;

    /// compare sv[idx] with input value
    int compare(const SV& sv, size_type idx, const value_type val) BMNOEXCEPT;

    ///  @internal
    void aggregate_OR_slices(bvector_type& bv_target, const SV& sv,
                unsigned from, unsigned total_planes);

    ///  @internal
    static
    void aggregate_AND_OR_slices(bvector_type& bv_target,
                const bvector_type& bv_mask,
                const SV& sv,
                unsigned from, unsigned total_planes);

    /// Return the slice limit for signed/unsigned vector value types
    /// @internal
    static constexpr int gt_slice_limit() noexcept
    {
        if constexpr (std::is_signed<value_type>::value)
            return 1; // last plane
        else
            return 0;
    }

    void resize_buffers()
    {
        value_vect_.resize_no_copy(effective_str_max_ * 2);
        remap_value_vect_.resize_no_copy(effective_str_max_ * 2);
        remap_prefix_vect_.resize_no_copy(effective_str_max_ * 2);
    }

    /*!
        \brief Find non-zero elements
        Output vector is computed as a logical OR (join) of all planes

        \param  sv - input sparse vector
        \param  bv_out - output bit-bector of non-zero elements
        @internal
    */
    void find_nonzero_no_mask(const SV& sv, bvector_type& bv_out);

    /*!
        \brief Find non-negative elements without applying the current AND mask.
        Output vector includes zeros and positive values.

        \param  sv - input sparse vector
        \param  bv_out - output bit-vector of non-negative elements
        @internal
    */
    void find_nonnegative_no_mask(const SV& sv, bvector_type& bv_out);


protected:
    sparse_vector_scanner(const sparse_vector_scanner&) = delete;
    void operator=(const sparse_vector_scanner&) = delete;

protected:
    enum search_algo_params
    {
        linear_cutoff1 = 16,
        linear_cutoff2 = 128
    };

    typedef bm::dynamic_heap_matrix<value_type, allocator_type> heap_matrix_type;
    typedef bm::dynamic_heap_matrix<value_type, allocator_type> matrix_search_buf_type;

    typedef
    bm::heap_vector<bm::id64_t, typename bvector_type::allocator_type, true>
                                            mask_vector_type;

protected:

    /// Addd char  to aggregator (AND-SUB)
    template<typename AGG>
    static
    void add_agg_char(AGG& agg,
                      const SV& sv,
                      int octet_idx, bm::id64_t planes_mask,
                      unsigned value)
    {
        unsigned char bits[64];
        unsigned short bit_count_v = bm::bitscan(value, bits);
        for (unsigned i = 0; i < bit_count_v; ++i)
        {
            unsigned bit_idx = bits[i];
            BM_ASSERT(value & (value_type(1) << bit_idx));
            unsigned plane_idx = (unsigned(octet_idx) * 8) + bit_idx;
            const bvector_type* bv = sv.get_slice(plane_idx);
            BM_ASSERT(bv != sv.get_null_bvector());
            agg.add(bv, 0); // add to the AND group
        } // for i
        unsigned vinv = unsigned(value);
        if constexpr (sizeof(value_type) == 1)
            vinv ^= 0xFF;
        else // 2-byte char
        {
            BM_ASSERT(sizeof(value_type) == 2);
            vinv ^= 0xFFFF;
        }
        // exclude the octet bits which are all not set (no vectors)
        vinv &= unsigned(planes_mask);
        for (unsigned octet_plane = (unsigned(octet_idx) * 8); vinv; vinv &= vinv-1)
        {
            bm::id_t t = vinv & -vinv;
            unsigned bit_idx = bm::word_bitcount(t - 1);
            unsigned plane_idx = octet_plane + bit_idx;
            const bvector_type* bv = sv.get_slice(plane_idx);
            BM_ASSERT(bv);
            BM_ASSERT(bv != sv.get_null_bvector());
            agg.add(bv, 1); // add to SUB group
        } // for
    }

    enum code
    {
        sub_bfind_block_cnt = S_FACTOR,
        sub_block_l1_size = bm::gap_max_bits / S_FACTOR // size in bits/elements
    };

private:
    allocator_pool_type                pool_;
    bvector_type                       bv_tmp_;
    aggregator_type                    agg_;
    bm::rank_compressor<bvector_type>  rank_compr_;
    
    size_type                          mask_from_;
    size_type                          mask_to_;
    bool                               mask_set_;
    
    const SV*                          bound_sv_;

    static constexpr bool integer_sv =
        std::is_same<SV, bm::sparse_vector<value_type, bvector_type> >::value;
    typedef typename std::conditional<integer_sv, bm::sv_int_sample_index<SV>,
                                      bm::sv_sample_index<SV> >::type sample_index_type;
    sample_index_type                 range_idx_;      ///< Bound search index.
/*
    heap_matrix_type                   block_l0_cache_; ///< cache for elements[0] of each block
    heap_matrix_type                   block_l1_cache_; ///< cache for elements[x]
*/
    size_type                          effective_str_max_;
    
    remap_vector_type                  value_vect_;        ///< value buffer
    remap_vector_type                  remap_value_vect_;  ///< remap buffer
    remap_vector_type                  remap_prefix_vect_; ///< common prefix buffer
    /// masks of allocated bit-planes (1 - means there is a bit-plane)
    mask_vector_type                   vector_plane_masks_;
    matrix_search_buf_type             hmatr_; ///< heap matrix for string search linear stage
    const bvector_type*                bv_and_mask_ = 0; ///< AND mask for search operations
};


/*!
    \brief Integer set to set transformation (functional image in groups theory)
    https://en.wikipedia.org/wiki/Image_(mathematics)
 
    Input sets gets translated through the function, which is defined as
    "one to one (or NULL)" binary relation object (sparse_vector).
    Also works for M:1 relationships.
 
    \ingroup svalgo
    \ingroup setalgo
*/
template<typename SV>
class set2set_11_transform
{
public:
    typedef typename SV::bvector_type       bvector_type;
    typedef typename SV::value_type         value_type;
    typedef typename SV::size_type          size_type;
    typedef typename bvector_type::allocator_type::allocator_pool_type allocator_pool_type;
public:

    set2set_11_transform();
    ~set2set_11_transform();


    /**  Get read access to zero-elements vector
         Zero vector gets populated after attach_sv() is called
         or as a side-effect of remap() with immediate sv param
    */
    const bvector_type& get_bv_zero() const { return bv_zero_; }

    /** Perform remapping (Image function) (based on attached translation table)

    \param bv_in  - input set, defined as a bit-vector
    \param bv_out - output set as a bit-vector

    @sa attach_sv
    */
    void remap(const bvector_type&        bv_in,
               bvector_type&              bv_out);

    /** Perform remapping (Image function)
   
     \param bv_in  - input set, defined as a bit-vector
     \param sv_brel   - binary relation (translation table) sparse vector
     \param bv_out - output set as a bit-vector
    */
    void remap(const bvector_type&        bv_in,
               const    SV&               sv_brel,
               bvector_type&              bv_out);
    
    /** Remap single set element
   
     \param id_from  - input value
     \param sv_brel  - translation table sparse vector
     \param id_to    - out value
     
     \return - true if value was found and remapped
    */
    bool remap(size_type id_from, const SV& sv_brel, size_type& id_to);


    /** Run remap transformation
   
     \param bv_in  - input set, defined as a bit-vector
     \param sv_brel   - translation table sparse vector
     \param bv_out - output set as a bit-vector
     
     @sa remap
    */
    void run(const bvector_type&        bv_in,
             const    SV&               sv_brel,
             bvector_type&              bv_out)
    {
        remap(bv_in, sv_brel, bv_out);
    }
    
    /** Attach a translation table vector for remapping (Image function)

        \param sv_brel   - binary relation sparse vector pointer
                          (pass NULL to detach)
        \param compute_stats - flag to perform computation of some statistics
                               later used in remapping. This only make sense
                               for series of remappings on the same translation
                               vector.
        @sa remap
    */
    void attach_sv(const SV* sv_brel, bool compute_stats = false);

    
protected:
    void one_pass_run(const bvector_type&        bv_in,
                      const    SV&               sv_brel,
                      bvector_type&              bv_out);
    
    /// @internal
    template<unsigned BSIZE>
    struct gather_buffer
    {
        size_type   BM_VECT_ALIGN gather_idx_[BSIZE] BM_VECT_ALIGN_ATTR;
        value_type  BM_VECT_ALIGN buffer_[BSIZE] BM_VECT_ALIGN_ATTR;
    };
    
    enum gather_window_size
    {
        sv_g_size = 1024 * 8
    };
    typedef gather_buffer<sv_g_size>  gather_buffer_type;
    

protected:
    set2set_11_transform(const set2set_11_transform&) = delete;
    void operator=(const set2set_11_transform&) = delete;
    
protected:
    const SV*              sv_ptr_;    ///< current translation table vector
    gather_buffer_type*    gb_;        ///< intermediate buffers
    bvector_type           bv_product_;///< temp vector
    
    bool                   have_stats_; ///< flag of statistics presense
    bvector_type           bv_zero_;   ///< bit-vector for zero elements
    
    allocator_pool_type    pool_;
};



//----------------------------------------------------------------------------
//
//----------------------------------------------------------------------------

template<typename SV>
set2set_11_transform<SV>::set2set_11_transform()
: sv_ptr_(0), gb_(0), have_stats_(false)
{
    // set2set_11_transform for signed int is not implemented yet
    static_assert(std::is_unsigned<value_type>::value,
                  "BM: unsigned sparse vector is required for transform");
    gb_ = (gather_buffer_type*)::malloc(sizeof(gather_buffer_type));
    if (!gb_)
    {
        SV::throw_bad_alloc();
    }
}

//----------------------------------------------------------------------------

template<typename SV>
set2set_11_transform<SV>::~set2set_11_transform()
{
    if (gb_)
        ::free(gb_);
}


//----------------------------------------------------------------------------

template<typename SV>
void set2set_11_transform<SV>::attach_sv(const SV*  sv_brel, bool compute_stats)
{
    sv_ptr_ = sv_brel;
    if (!sv_ptr_)
    {
        have_stats_ = false;
    }
    else
    {
        if (sv_brel->empty() || !compute_stats)
            return; // nothing to do
        const bvector_type* bv_non_null = sv_brel->get_null_bvector();
        if (bv_non_null)
            return; // already have 0 elements vector
        

        typename bvector_type::mem_pool_guard mp_g_z;
        mp_g_z.assign_if_not_set(pool_, bv_zero_);

        bm::sparse_vector_scanner<SV> scanner;
        scanner.find_zero(*sv_brel, bv_zero_);
        have_stats_ = true;
    }
}

//----------------------------------------------------------------------------

template<typename SV>
bool set2set_11_transform<SV>::remap(size_type  id_from,
                                     const SV&  sv_brel,
                                     size_type& id_to)
{
    if (sv_brel.empty())
        return false; // nothing to do

    const bvector_type* bv_non_null = sv_brel.get_null_bvector();
    if (bv_non_null)
    {
        if (!bv_non_null->test(id_from))
            return false;
    }
    size_type idx = sv_brel.translate_address(id_from);
    id_to = sv_brel.get(idx);
    return true;
}

//----------------------------------------------------------------------------

template<typename SV>
void set2set_11_transform<SV>::remap(const bvector_type&        bv_in,
                                     const    SV&               sv_brel,
                                     bvector_type&              bv_out)
{
    typename bvector_type::mem_pool_guard mp_g_out, mp_g_p, mp_g_z;
    mp_g_out.assign_if_not_set(pool_, bv_out);
    mp_g_p.assign_if_not_set(pool_, bv_product_);
    mp_g_z.assign_if_not_set(pool_, bv_zero_);

    attach_sv(&sv_brel);
    
    remap(bv_in, bv_out);

    attach_sv(0); // detach translation table
}

template<typename SV>
void set2set_11_transform<SV>::remap(const bvector_type&        bv_in,
                                     bvector_type&              bv_out)
{
    BM_ASSERT(sv_ptr_);

    bv_out.clear();

    if (sv_ptr_ == 0 || sv_ptr_->empty())
        return; // nothing to do

    bv_out.init(); // just in case to "fast set" later

    typename bvector_type::mem_pool_guard mp_g_out, mp_g_p, mp_g_z;
    mp_g_out.assign_if_not_set(pool_, bv_out);
    mp_g_p.assign_if_not_set(pool_, bv_product_);
    mp_g_z.assign_if_not_set(pool_, bv_zero_);


    const bvector_type* enum_bv;

    const bvector_type * bv_non_null = sv_ptr_->get_null_bvector();
    if (bv_non_null)
    {
        // TODO: optimize with 2-way ops
        bv_product_ = bv_in;
        bv_product_.bit_and(*bv_non_null);
        enum_bv = &bv_product_;
    }
    else // non-NULL vector is not available
    {
        enum_bv = &bv_in;
        // if we have any elements mapping into "0" on the other end
        // we map it once (chances are there are many duplicates)
        //
        
        if (have_stats_) // pre-attached translation statistics
        {
            bv_product_ = bv_in;
            size_type cnt1 = bv_product_.count();
            bv_product_.bit_sub(bv_zero_);
            size_type cnt2 = bv_product_.count();
            
            BM_ASSERT(cnt2 <= cnt1);
            
            if (cnt1 != cnt2) // mapping included 0 elements
                bv_out.set_bit_no_check(0);
            
            enum_bv = &bv_product_;
        }
    }

    

    auto flush = [&](size_type count)
    {
        sv_ptr_->gather(gb_->buffer_, gb_->gather_idx_, count, bm::BM_SORTED_UNIFORM);
        if constexpr (std::is_same_v<value_type, size_type>)
        {
            bv_out.set(gb_->buffer_, count, bm::BM_SORTED);
        }
        else
        {
            // The gathered inputs are consumed. Reuse their address-width buffer.
            for (size_type i = 0; i < count; ++i)
            {
                gb_->gather_idx_[i] = gb_->buffer_[i];
            } // for i
            bv_out.set(gb_->gather_idx_, count, bm::BM_UNKNOWN);
        }
    };

    size_type buf_cnt, nb_old, nb;
    buf_cnt = nb_old = 0;
    
    typename bvector_type::enumerator en(enum_bv->first());
    for (; en.valid(); ++en)
    {
        typename SV::size_type idx = *en;
        idx = sv_ptr_->translate_address(idx);
        
        nb = unsigned(idx >> bm::set_block_shift);
        if (nb != nb_old) // new blocks
        {
            if (buf_cnt)
            {
                flush(buf_cnt);
                buf_cnt = 0;
            }
            nb_old = nb;
            gb_->gather_idx_[buf_cnt++] = idx;
        }
        else
        {
            gb_->gather_idx_[buf_cnt++] = idx;
        }
        
        if (buf_cnt == sv_g_size)
        {
            flush(buf_cnt);
            buf_cnt = 0;
        }
    } // for en
    if (buf_cnt)
    {
        flush(buf_cnt);
    }
}


//----------------------------------------------------------------------------

template<typename SV>
void set2set_11_transform<SV>::one_pass_run(const bvector_type&        bv_in,
                                            const    SV&               sv_brel,
                                            bvector_type&              bv_out)
{
    if (sv_brel.empty())
        return; // nothing to do

    bv_out.init();

    typename SV::const_iterator it = sv_brel.begin();
    for (; it.valid(); ++it)
    {
        typename SV::value_type t_id = *it;
        size_type idx = it.pos();
        if (bv_in.test(idx))
        {
            bv_out.set_bit_no_check(t_id);
        }
    } // for
}


//----------------------------------------------------------------------------
//
//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
sparse_vector_scanner<SV, S_FACTOR>::sparse_vector_scanner()
{
    mask_set_ = false;
    mask_from_ = mask_to_ = bm::id_max;

    bound_sv_ = 0;
    effective_str_max_ = 0;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::bind(const SV&  sv, bool sorted)
{
    static_assert(S_FACTOR >= 4 && S_FACTOR <= (integer_sv ? 512 : 64) &&
                  (S_FACTOR & (S_FACTOR - 1)) == 0,
    "BM: sparse_vector_scanner<> incorrect sampling factor template parameter");

    (void)sorted; // MSVC warning over if constexpr variable "not-referenced"
    if constexpr (integer_sv)
    {
        reset_binding();
        if (sorted && sv.size())
        {
            const auto* present = sv.get_null_bvector();
            if (present && present->count() != sv.size())
            {
                SV::throw_range_error("BM: sorted integer search requires assigned values");
                return;
            }
            range_idx_.construct(sv, sub_block_l1_size);
        }
    }
    else if constexpr (SV::is_str()) // bindings for the string sparse vector
    {
        effective_str_max_ = sv.effective_vector_max();
        resize_buffers();

        if (sorted)
        {
            range_idx_.construct(sv, S_FACTOR);
        }
        // pre-calculate vector plane masks
        //
        vector_plane_masks_.resize(effective_str_max_);
        for (unsigned i = 0; i < effective_str_max_; ++i)
        {
            vector_plane_masks_[i] = sv.get_slice_mask(i);
        } // for i
    }
    bound_sv_ = &sv;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::reset_binding() BMNOEXCEPT
{
    if constexpr (integer_sv)
    {
        range_idx_.reset();
    }
    bound_sv_ = 0;
    effective_str_max_ = 0;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_zero(const SV&     sv,
                                          bvector_type& bv_out,
                                          bool null_correct)
{
    if (sv.size() == 0)
    {
        bv_out.clear();
        return;
    }
    find_nonzero_no_mask(sv, bv_out);
    if constexpr (SV::is_compressed())
    {
        bv_out.invert();
        bv_out.set_range(sv.effective_size(), bm::id_max - 1, false);
        if (bv_and_mask_)
            bv_out.bit_and(*bv_and_mask_, bvector_type::optmode::opt_free_0);
        decompress(sv, bv_out);
    }
    else // plain (non-RSC) vector
    {
        invert(sv, bv_out);
        if (bv_and_mask_)
            bv_out.bit_and(*bv_and_mask_, bvector_type::optmode::opt_free_0);
    }
    if (null_correct)
        correct_nulls(sv, bv_out);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::invert(const SV& sv, bvector_type& bv_out)
{
    if (sv.size() == 0)
    {
        bv_out.clear();
        return;
    }
    // TODO: find a better algorithm (NAND?)
    auto old_sz = bv_out.size();
    bv_out.resize(sv.size());
    bv_out.invert();
    bv_out.resize(old_sz);
    correct_nulls(sv, bv_out);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::invert_internal(
                                                const SV& sv,
                                                bvector_type& bv_out)
{
    if (sv.size() == 0)
    {
        bv_out.clear();
        return;
    }
    auto old_sz = bv_out.size();
    if constexpr (SV::is_compressed())
        bv_out.resize(sv.effective_size());
    else
        bv_out.resize(sv.size());
    bv_out.invert();
    bv_out.resize(old_sz);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::finalize_search_result(
                                                const SV& sv,
                                                bvector_type& bv_out,
                                                bool apply_mask,
                                                bool null_correct)
{
    if (apply_mask && bv_and_mask_)
        bv_out.bit_and(*bv_and_mask_, bvector_type::optmode::opt_free_0);
    decompress(sv, bv_out);
    if (null_correct)
        correct_nulls(sv, bv_out);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::correct_nulls(const SV&   sv,
                                              bvector_type& bv_out)
{
    const bvector_type* bv_null = sv.get_null_bvector();
    if (bv_null) // correct result to only use not NULL elements
        bv_out.bit_and(*bv_null);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_eq_with_nulls(const SV&    sv,
                                    value_type     value,
                                    bvector_type&  bv_out,
                                    size_type      search_limit)
{
    if (sv.empty())
        return false; // nothing to do

    if (!value)
    {
        find_zero(sv, bv_out);
        return bv_out.any();
    }
    agg_.reset();
    
    bool found = prepare_and_sub_aggregator(sv, value);
    if (!found)
    {
        bv_out.clear();
        return found;
    }

    bool any = (search_limit == 1);
    found = agg_.combine_and_sub(bv_out, any);
    agg_.reset();
    return found;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_first_eq(const SV&   sv,
                                            value_type    value,
                                            size_type&    idx)
{
    if (sv.empty())
        return false; // nothing to do
    
    BM_ASSERT(value); // cannot handle zero values
    if (!value)
        return false;

    agg_.reset();
    bool found = prepare_and_sub_aggregator(sv, value);
    if (!found)
        return found;
    found = agg_.find_first_and_sub(idx);
    agg_.reset();
    return found;
}


//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_first_eq(
                                const SV&                       sv,
                                const value_type*               str,
                                size_t                          in_len,
                                size_type&                      idx,
                                bool                            remaped,
                                unsigned                        prefix_len)
{
    BM_ASSERT(*str && in_len);
    BM_ASSERT(in_len == ::strlen(str));

    if (!*str)
        return false;
    agg_.reset();
    unsigned common_prefix_len = 0;

    value_type* pref = remap_prefix_vect_.data();
    if (mask_set_) // it is assumed that the sv is SORTED so common prefix check
    {
        // if in range is exactly one block
        if (/*bool one_nb = */agg_.set_range_hint(mask_from_, mask_to_))
        {
            if (prefix_len == ~0u) // not valid (uncalculated) prefix len
            {
                common_prefix_len =
                    sv.template common_prefix_length<true>(mask_from_, mask_to_, pref);
                if (common_prefix_len)
                {
                    if (remaped)
                        str = remap_value_vect_.data();
                    // next comparison is in the remapped form
                    for (unsigned i = 0; i < common_prefix_len; ++i)
                        if (str[i] != pref[i])
                            return false;
                }
            }
            else
            {
#if (0)
                unsigned pl; (void)pl;
                BM_ASSERT(prefix_len <=
                                (pl=sv.template common_prefix_length<true>(
                                                mask_from_, mask_to_, pref)));
#endif
                common_prefix_len = prefix_len;
            }
        } // if one block hit
        else
        {
            if (prefix_len != ~0u) // not valid (uncalculated) prefix len
            {
#if (0)
                unsigned pl; (void)pl;
                BM_ASSERT(prefix_len <=
                                (pl=sv.template common_prefix_length<true>(
                                                mask_from_, mask_to_, pref)));
#endif
                common_prefix_len = prefix_len;
            }
        }
    }

    // prefix len checks
    if (common_prefix_len && (in_len <= common_prefix_len))
    {
        if (in_len == common_prefix_len)
            --common_prefix_len;
        else // (in_len < common_prefix_len)
            return false;
    }

    const value_type* search_str = str;
    if (remaped)
        str = remap_value_vect_.data();
    else
    {
        if (sv.is_remap() && (str != remap_value_vect_.data()))
        {
            bool r = sv.remap_tosv(
                remap_value_vect_.data(), sv.effective_max_str(), str);
            if (!r)
                return r;
            str = remap_value_vect_.data();
        }
    }
    
    bool found = prepare_and_sub_aggregator(sv, str, common_prefix_len, true);
    if (found)
    {
        found = agg_.find_first_and_sub(idx);
        if (found && idx > mask_to_) // out of bounds? may be false positive
        {
            int cmp = sv.compare(idx, search_str);
            found = (cmp == 0);
        }
    }

    agg_.reset();
    return found;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::prepare_and_sub_aggregator(
                                      const SV&  sv,
                                      const value_type*  str,
                                      unsigned           octet_start,
                                      bool               prefix_sub)
{
    int len = 0;
    for (; str[len] != 0; ++len)
    {}
    BM_ASSERT(len);

    // use reverse order (faster for sorted arrays)
    // octet_start is the common prefix length (end index)
    for (int octet_idx = len-1; octet_idx >= int(octet_start); --octet_idx)
    {
        unsigned value = unsigned(str[octet_idx]) & 0xFFu;
        BM_ASSERT(value != 0);
        bm::id64_t planes_mask;
        if (&sv == bound_sv_)
            planes_mask = vector_plane_masks_[unsigned(octet_idx)];
        else
            planes_mask = sv.get_slice_mask(unsigned(octet_idx));

        if ((value & planes_mask) != value) // pre-screen for impossible values
            return false; // found non-existing plane

        add_agg_char(agg_, sv, octet_idx, planes_mask, value); // AND-SUB aggregator
     } // for octet_idx
    
    // add all vectors above string len to the SUB aggregation group
    //
    if (prefix_sub)
    {
        typename SV::size_type planes = sv.get_bmatrix().rows_not_null();
        for (unsigned plane_idx = unsigned(len * 8);
                            plane_idx < planes; ++plane_idx)
        {
            if (bvector_type_const_ptr bv = sv.get_slice(plane_idx))
                agg_.add(bv, 1); // agg to SUB group
        } // for
    }
    return true;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::prepare_and_sub_aggregator(
                                                        const SV&   sv,
                                                        value_type   value,
                                                        bool         apply_mask)
{
    using unsigned_value_type = typename SV::unsigned_value_type;
    
    agg_.reset();
    
    unsigned char bits[sizeof(value) * 8];
    unsigned_value_type uv = sv.s2u(value);
    
    unsigned short bit_count_v = bm::bitscan(uv, bits);
    BM_ASSERT(bit_count_v);
    const unsigned_value_type mask1 = 1;
    
    if (apply_mask && bv_and_mask_) // if external AND mask is set, add to the group
        agg_.add(bv_and_mask_);
    
    // prep the lists for combined AND-SUB aggregator
    //   (backward order has better chance for bit reduction on AND)
    //
    for (unsigned i = bit_count_v; i > 0; --i)
    {
        unsigned bit_idx = bits[i-1];
        BM_ASSERT(uv & (mask1 << bit_idx));
        if (const bvector_type* bv = sv.get_slice(bit_idx))
            agg_.add(bv); // AND group
        else
            return false;
    }
    unsigned sv_planes = sv.effective_slices();
    for (unsigned i = 0; i < sv_planes; ++i)
    {
        unsigned_value_type mask = mask1 << i;
        if (bvector_type_const_ptr bv = sv.get_slice(i); bv && !(uv & mask))
            agg_.add(bv, 1); // agg to SUB group
    } // for i
    return true;
}


//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_eq_with_nulls_horizontal(
                                  const SV&     sv,
                                  value_type    value,
                                  bvector_type& bv_out)
{
    bv_out.clear();
    if (sv.empty())
        return; // nothing to do

    if (!value)
    {
        find_zero(sv, bv_out);
        return;
    }

    unsigned char bits[sizeof(value) * 8];
    typename SV::unsigned_value_type uv = sv.s2u(value);
    unsigned short bit_count_v = bm::bitscan(uv, bits);
    BM_ASSERT(bit_count_v);

    // aggregate AND all matching vectors
    if (const bvector_type* bv_plane = sv.get_slice(bits[--bit_count_v]))
        bv_out = *bv_plane;
    else // plane not found
    {
        bv_out.clear();
        return;
    }
    for (unsigned i = 0; i < bit_count_v; ++i)
    {
        const bvector_type* bv_plane = sv.get_slice(bits[i]);
        if (bv_plane)
            bv_out &= *bv_plane;
        else // mandatory plane not found - empty result!
        {
            bv_out.clear();
            return;
        }
    } // for i

    // SUB all other planes
    unsigned sv_planes = sv.effective_slices();
    for (unsigned i = 0; (i < sv_planes) && uv; ++i)
    {
        if (const bvector_type* bv = sv.get_slice(i); bv && !(uv & (1u << i)))
            bv_out -= *bv;
    } // for i
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_gt(
                                        const SV&      sv,
                                        value_type     val,
                                        bvector_type&  bv_out)
{
    find_gt_internal(sv, val, bv_out, true /* apply_mask */);
    finalize_search_result(sv, bv_out, false /* apply_mask */,
                           needs_null_correct_gt(val));
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_gt_internal(
                                        const SV&      sv,
                                        value_type     val,
                                        bvector_type&  bv_out,
                                        bool           apply_mask)
{
    find_gt_horizontal(sv, val, bv_out,
                       false /* null_correct */, apply_mask,
                       false /* finalize_result */);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_ge(
                                        const SV&      sv,
                                        value_type     val,
                                        bvector_type&  bv_out)
{
    find_ge_internal(sv, val, bv_out, true /* apply_mask */);
    finalize_search_result(sv, bv_out, false /* apply_mask */,
                           needs_null_correct_ge(val));
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_ge_internal(
                                        const SV&      sv,
                                        value_type     val,
                                        bvector_type&  bv_out,
                                        bool           apply_mask)
{
    if (sv.empty())
    {
        bv_out.clear();
        return;
    }

    const size_type internal_size =
        SV::is_compressed() ? sv.effective_size() : sv.size();

    if constexpr (std::is_signed<value_type>::value)
    {
        if (val == std::numeric_limits<value_type>::min())
        {
            if (apply_mask && bv_and_mask_)
            {
                bv_out.bit_or(*bv_and_mask_);
                bv_out.set_range(internal_size, bm::id_max - 1, false);
            }
            else
            {
                bv_out.set_range(0, internal_size - 1);
            }
        }
        else
        {
            --val;
            find_gt_internal(sv, val, bv_out, apply_mask);
        }
    }
    else // unsigned
    {
        if (val)
        {
            --val;
            find_gt_internal(sv, val, bv_out, apply_mask);
        }
        else // val == 0
        {
            if (apply_mask && bv_and_mask_)
            {
                bv_out.bit_or(*bv_and_mask_);
                bv_out.set_range(internal_size, bm::id_max - 1, false);
            }
            else
            {
                bv_out.set_range(0, internal_size - 1);
            }
        }
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_lt(
                                        const SV&      sv,
                                        value_type     val,
                                        bvector_type&  bv_out)
{
    if (sv.empty())
    {
        bv_out.clear();
        return;
    }

    const size_type internal_size =
        SV::is_compressed() ? sv.effective_size() : sv.size();

    bvector_type bv_ge;
    find_ge_internal(sv, val, bv_ge, bv_and_mask_ != 0 /* apply_mask */);

    if (bv_and_mask_)
    {
        bv_out.bit_or(*bv_and_mask_);
        bv_out.set_range(internal_size, bm::id_max - 1, false);
    }
    else
    {
        bv_out.set_range(0, internal_size - 1);
    }
    bv_out.bit_sub(bv_ge);
    finalize_search_result(sv, bv_out, false /* apply_mask */,
                           needs_null_correct_lt(val));
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_le(const SV& sv,
                                                  value_type val,
                                                  bvector_type&  bv_out)
{
    find_le_internal(sv, val, bv_out);
    finalize_search_result(sv, bv_out, false /* apply_mask */, true /* null_correct */);
}

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_le_internal(const SV& sv, value_type val, bvector_type& bv_out)
{
    if (sv.empty())
    {
        bv_out.clear();
        return;
    }

    const size_type internal_size =
        SV::is_compressed() ? sv.effective_size() : sv.size();

    bvector_type bv_gt;
    find_gt_internal(sv, val, bv_gt, bv_and_mask_ != 0 /* apply_mask */);

    if (bv_and_mask_)
    {
        bv_out.bit_or(*bv_and_mask_);
        bv_out.set_range(internal_size, bm::id_max - 1, false);
    }
    else
    {
        bv_out.set_range(0, internal_size - 1);
    }
    bv_out.bit_sub(bv_gt);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_range(const SV&  sv,
                                           value_type from, value_type to,
                                           bvector_type&  bv_out)
{
    if (sv.empty())
    {
        bv_out.clear();
        return;
    }
    if (to < from)
        bm::xor_swap(from, to);

    find_ge(sv, from, bv_out);

    bvector_type bv_gt;
    find_gt(sv, to, bv_gt);
    bv_out.bit_sub(bv_gt);
}

//----------------------------------------------------------------------------


template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_gt_horizontal(const SV&   sv,
                                                   value_type     value,
                                                   bvector_type&  bv_out,
                                                   bool null_correct,
                                                   bool apply_mask,
                                                   bool finalize_result)
{
    const bvector_type* bv_and_mask_save = bv_and_mask_;
    if (!apply_mask)
        bv_and_mask_ = 0;

    if constexpr (std::is_signed<value_type>::value)
    {
        this->find_gt_horizontal_s(sv, value, bv_out, null_correct,
                                   finalize_result);
    }
    else // unsigned
    {
        this->find_gt_horizontal_u(sv, value, bv_out, null_correct,
                                   finalize_result);
    }
    bv_and_mask_ = bv_and_mask_save;
}


//----------------------------------------------------------------------------


template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_gt_horizontal_u(const SV&   sv,
                                                   value_type     value,
                                                   bvector_type&  bv_out,
                                                   bool /*null_correct*/,
                                                   bool finalize_result)
{
    static_assert(!std::is_signed<value_type>::value,
                  "find_gt_horizontal_u requires unsigned value_type");
    const bool apply_mask = bv_and_mask_ != 0;
    bv_out.clear(true);
    if (sv.size() == 0)
        return;

    unsigned char blist[64];
    unsigned bit_count_v;

    if (!value)
    {
        if (apply_mask)
            find_nonzero(sv, bv_out);
        else
            find_nonzero_no_mask(sv, bv_out);
        if (finalize_result)
            decompress(sv, bv_out);
        return;
    }

    bit_count_v = bm::bitscan(value, blist);
    BM_ASSERT(bit_count_v);


    // aggregate all top bit-slices (surely greater)
    // TODO: use aggregator function

    {
        unsigned total_planes = sv.effective_slices();
        const bvector_type* bv_sign = sv.get_slice(0); (void)bv_sign;
        agg_.reset();
        bvector_type bv_top_or;
        typename bvector_type::mem_pool_guard mp_guard_top(pool_, bv_top_or);
        {
            if (total_planes < unsigned(blist[bit_count_v-1]+1))
                return; // number is greater than anything in this vector (empty set)
            if (apply_mask && bv_and_mask_)
                aggregate_AND_OR_slices(bv_top_or, *bv_and_mask_, sv, blist[bit_count_v-1]+1, total_planes);
            else
                aggregate_OR_slices(bv_top_or, sv, blist[bit_count_v-1]+1, total_planes);
        }
        agg_.reset();
        
        bv_out.merge(bv_top_or);
    }

    bvector_type bv_and_eq; // AND accum
    bool first = true; // flag for initial assignment
    bvector_type bv_and_eq_masked;
    typename bvector_type::mem_pool_guard mp_guard_eq(pool_, bv_and_eq);
    typename bvector_type::mem_pool_guard mp_guard_eq_masked(pool_, bv_and_eq_masked);

    // GT search
    for (int i = int(bit_count_v)-1; i >= 0; --i)
    {
        int slice_idx = blist[i];
        if (slice_idx == gt_slice_limit()) // last plane
            break;
        const bvector_type* bv_base_plane = sv.get_slice(unsigned(slice_idx));
        if (!bv_base_plane)
            break;
        if (first)
        {
            first = false;
            bv_and_eq.bit_or(*bv_base_plane); // initial assignment via OR (arg can be RO)
        }
        else
        {
            bv_and_eq.bit_and(*bv_base_plane, bvector_type::optmode::opt_free_0);
        }

        int next_slice_idx = 0;
        if (i)
        {
            next_slice_idx = blist[i-1];
            if (slice_idx-1 == next_slice_idx)
                continue;
            ++next_slice_idx;
        }

        // AND-OR the mid-planes
        //
        const bvector_type* bv_and_eq_arg = &bv_and_eq;
        if (apply_mask && bv_and_mask_)
        {
            bv_and_eq_masked.clear(true);
            bv_and_eq_masked.bit_or_and(bv_and_eq, *bv_and_mask_);
            bv_and_eq_arg = &bv_and_eq_masked;
        }
        for (int j = slice_idx-1; j >= next_slice_idx; --j)
        {
            if (const bvector_type* bv_sub_plane = sv.get_slice(unsigned(j)))
                bv_out.bit_or_and(*bv_and_eq_arg, *bv_sub_plane);
        } // for j

    } // for i
    
    // Mask is already applied by the top-plane and mid-plane search stages.
    // if (apply_mask && bv_and_mask_)
    //     bv_out.bit_and(*bv_and_mask_, bvector_type::optmode::opt_free_0);
    
    if (finalize_result)
        decompress(sv, bv_out);
}




//----------------------------------------------------------------------------


template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_gt_horizontal_s(const SV&   sv,
                                                   value_type     value,
                                                   bvector_type&  bv_out,
                                                   bool null_correct,
                                                   bool finalize_result)
{
    static_assert(std::is_signed<value_type>::value,
                  "find_gt_horizontal_s requires signed value_type");
    const bool apply_mask = bv_and_mask_ != 0;

    unsigned char blist[64];
    unsigned bit_count_v;

    if (sv.empty())
    {
        bv_out.clear();
        return; // nothing to do
    }

    if (!value)
    {
        if (apply_mask)
            find_nonzero(sv, bv_out);
        else
            find_nonzero_no_mask(sv, bv_out);
        if (const bvector_type* bv_sign = sv.get_slice(0)) // sign bvector
            bv_out.bit_sub(*bv_sign);  // all but negatives
        if (finalize_result)
        {
            decompress(sv, bv_out);
            if (null_correct)
                correct_nulls(sv, bv_out);
        }
        return;
    }
    bv_out.clear();

    bvector_type bv_gtz; // all >= 0
    typename bvector_type::mem_pool_guard mp_guard_gtz(pool_, bv_gtz);

    find_nonnegative_no_mask(sv, bv_gtz); // all non-negatives are greater than all negs
    auto finalize = [&](bool do_null_correct)
    {
        if (apply_mask && bv_and_mask_)
            bv_out.bit_and(*bv_and_mask_, bvector_type::optmode::opt_free_0);
        if (finalize_result)
        {
            decompress(sv, bv_out);
            if (do_null_correct && null_correct)
                correct_nulls(sv, bv_out);
        }
    };

    if (value == -1)
    {
        bv_out.swap(bv_gtz);
        finalize(true);
        return;
    }
    if (value == -2)
    {
        const bvector_type* bv_and_mask_save = bv_and_mask_;
        if (!apply_mask)
            bv_and_mask_ = 0;
        find_eq_with_nulls(sv, -1, bv_out, 0);
        bv_and_mask_ = bv_and_mask_save;
        bv_out.bit_or(bv_gtz);
        finalize(true);
        return;
    }

    auto uvalue = SV::s2u(value + bool(value < 0)); // turns it int LE expression
    uvalue &= ~1u; // drop the negative bit
    BM_ASSERT(uvalue);
    bit_count_v = bm::bitscan(uvalue, blist);
    BM_ASSERT(bit_count_v);


    // aggregate all top bit-slices (surely greater)
    // TODO: use aggregator function
    bvector_type bv_top_or;
    typename bvector_type::mem_pool_guard mp_guard_top(pool_, bv_top_or);

    unsigned total_planes = sv.effective_slices();
    const bvector_type* bv_sign = sv.get_slice(0); (void)bv_sign;

    agg_.reset();
    if (value < 0)
    {
        if (!bv_sign) // no negatives at all
        {
            bv_out.swap(bv_gtz); // return all >= 0
            finalize(true);
            return;
        }
        aggregate_AND_OR_slices(bv_top_or, *bv_sign, sv, blist[bit_count_v-1]+1, total_planes);
    }
    else // value > 0
    {
        if (apply_mask && bv_and_mask_)
            aggregate_AND_OR_slices(bv_top_or, *bv_and_mask_, sv,
                                    blist[bit_count_v-1]+1, total_planes);
        else
            aggregate_OR_slices(bv_top_or, sv,
                                blist[bit_count_v-1]+1, total_planes);
    }
    agg_.reset();
    
    bv_out.merge(bv_top_or);

    // TODO: optimize FULL blocks

    bvector_type bv_and_eq; // AND accum
    bool first = true; // flag for initial assignment
    bvector_type bv_and_eq_masked;
    typename bvector_type::mem_pool_guard mp_guard_eq(pool_, bv_and_eq);
    typename bvector_type::mem_pool_guard mp_guard_eq_masked(pool_, bv_and_eq_masked);

    // GT search
    for (int i = int(bit_count_v)-1; i >= 0; --i)
    {
        int slice_idx = blist[i];
        if (slice_idx == gt_slice_limit()) // last plane
            break;
        const bvector_type* bv_base_plane = sv.get_slice(unsigned(slice_idx));
        if (!bv_base_plane)
            break;
        if (first)
        {
            first = false;
            if (value < 0)
                bv_and_eq.bit_and(*bv_base_plane, *bv_sign); // use negatives for AND mask
            else // value > 0
                bv_and_eq.bit_and(*bv_base_plane, bv_gtz);
        }
        else
            bv_and_eq.bit_and(*bv_base_plane); // AND base to accumulator

        int next_slice_idx = 0;
        if (i)
        {
            next_slice_idx = blist[i-1];
            if (slice_idx-1 == next_slice_idx)
                continue;
            ++next_slice_idx;
        }

        // AND-OR the mid-planes
        //
        const bvector_type* bv_and_eq_arg = &bv_and_eq;
        if (apply_mask && bv_and_mask_)
        {
            bv_and_eq_masked.clear(true);
            bv_and_eq_masked.bit_or_and(bv_and_eq, *bv_and_mask_);
            bv_and_eq_arg = &bv_and_eq_masked;
        }
        for (int j = slice_idx-1; j >= next_slice_idx; --j)
        {
            if (j == 0) // sign plane
                break; // do not process the sign plane at all
            if (const bvector_type* bv_sub_plane = sv.get_slice(unsigned(j)))
                bv_out.bit_or_and(*bv_and_eq_arg, *bv_sub_plane);
        } // for j
    } // for i

    size_type internal_size;
    if constexpr (SV::is_compressed())
        internal_size = sv.effective_size();
    else
        internal_size = sv.size();

    if (value < 0)
    {
        // now we have negatives greter by abs value
        bv_top_or.set_range(0, internal_size - 1);
        bv_top_or.bit_sub(bv_out);
        bv_out.swap(bv_top_or);
        finalize(true);
    }
    else // value > 0
    {
        bv_gtz.resize(internal_size);
        bv_gtz.invert(); // now it is all < 0
        bv_out.bit_sub(bv_gtz); // exclude all negatives
        finalize(false);
    }
}



//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::aggregate_OR_slices(
                bvector_type& bv_target,
                const SV& sv,
                unsigned from, unsigned total_planes)
{
    for (unsigned i = from; i < total_planes; ++i)
    {
        if (const bvector_type* bv_slice = sv.get_slice(i))
        {
            BM_ASSERT(bv_slice != sv.get_null_bvector());
            agg_.add(bv_slice);
        }
    }
    agg_.combine_or(bv_target);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::aggregate_AND_OR_slices(bvector_type& bv_target,
            const bvector_type& bv_mask,
            const SV& sv,
            unsigned from, unsigned total_planes)
{
    for (unsigned i = from; i < total_planes; ++i)
    {
        if (const bvector_type* bv_slice = sv.get_slice(i))
        {
            BM_ASSERT(bv_slice != sv.get_null_bvector());
            bv_target.bit_or_and(bv_mask, *bv_slice);
        }
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_eq_str_prefix(const SV&   sv,
                                const typename SV::value_type* str,
                                typename SV::bvector_type&     bv_out)
{
    return find_eq_str_impl(sv, str, bv_out, false);
}


//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_eq_str(
                                        const typename SV::value_type* str,
                                        typename SV::size_type&        pos)
{
    BM_ASSERT(bound_sv_);
    return this->find_eq_str(*bound_sv_, str, pos);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_eq_str(
                                const SV&                      sv,
                                const typename SV::value_type* str,
                                typename SV::size_type&        pos)
{
    bool found = false;
    if (sv.empty())
        return found;
    if (*str)
    {
        bool remaped = false;
        if constexpr (SV::is_remap_support::value) // test remapping trait
        {
            if (sv.is_remap() && str != remap_value_vect_.data())
            {
                auto str_len = sv.effective_vector_max();
                remap_value_vect_.resize(str_len);
                remaped = sv.remap_tosv(
                    remap_value_vect_.data(), str_len, str);
                if (!remaped)
                    return remaped;
                str = remap_value_vect_.data();
            }
        }

        size_t in_len = ::strlen(str);
        size_type found_pos;
        found = find_first_eq(sv, str, in_len, found_pos, remaped, ~0u);
        if (found)
        {
            pos = found_pos;
            if constexpr (SV::is_rsc_support::value) // test rank/select trait
            {
                if constexpr (sv.is_compressed()) // if compressed vector - need rank translation
                    found = sv.find_rank(found_pos + 1, pos);
            }
        }
    }
    else // search for zero(empty str) value
    {
        // TODO: implement optimized version which would work witout temp vector
        typename SV::bvector_type bv_zero;
        find_zero(sv, bv_zero);
        found = bv_zero.find(pos);
    }
    return found;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_eq_str(
                                        const typename SV::value_type* str,
                                        typename SV::bvector_type& bv_out)
{
    BM_ASSERT(bound_sv_);
    return find_eq_str(*bound_sv_, str, bv_out);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_eq_str(
                                            const SV&                      sv,
                                            const typename SV::value_type* str,
                                            typename SV::bvector_type& bv_out)
{
    return find_eq_str_impl(sv, str, bv_out, true);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::remap_tosv(
                                remap_vector_type& remap_vect_target,
                                const typename SV::value_type* str,
                                const SV& sv)
{
    auto str_len = sv.effective_vector_max();
    remap_vect_target.resize(str_len);
    bool remaped = sv.remap_tosv(remap_vect_target.data(), str_len, str);
    return remaped;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_eq_str_impl(
                             const SV&  sv,
                             const typename SV::value_type* str,
                             typename SV::bvector_type& bv_out,
                             bool prefix_sub)
{
    bool found = false;
    bv_out.clear(true);
    if (sv.empty())
        return false; // nothing to do
    if constexpr (SV::is_rsc_support::value) // test rank/select trait
    {
        // search in RS compressed string vectors is not implemented
        BM_ASSERT(0);
    }

    if (*str)
    {
        if constexpr (SV::is_remap_support::value) // test remapping trait
        {
            if (sv.is_remap() && (str != remap_value_vect_.data()))
            {
                bool remaped = remap_tosv(remap_value_vect_, str, sv);
                if (!remaped)
                    return false; // not found because
                str = remap_value_vect_.data();
            }
        }
        /// aggregator search
        agg_.reset();

        const unsigned common_prefix_len = 0;
        found = prepare_and_sub_aggregator(sv, str, common_prefix_len,
                                           prefix_sub);
        if (!found)
            return found;
        found = agg_.combine_and_sub(bv_out);

        agg_.reset();
    }
    else // search for zero(empty str) value
    {
        find_zero(sv, bv_out);
        found = bv_out.any();
    }
    return found;

}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR> template<class TPipe>
void sparse_vector_scanner<SV, S_FACTOR>::find_eq_str(TPipe& pipe)
{
    if (pipe.bv_and_mask_)
    {
        size_type first, last;
        bool any = pipe.bv_and_mask_->find_range(first, last);
        if (!any)
            return;
        agg_.set_range_hint(first, last);
    }
    agg_.combine_and_sub(pipe.agg_pipe_);
    agg_.reset_range_hint();
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
template<bool BOUND>
bool sparse_vector_scanner<SV, S_FACTOR>::bfind_eq_str_impl(
                                    const SV&                      sv,
                                    const typename SV::value_type* str,
                                    size_t                         in_len,
                                    bool                           remaped,
                                    typename SV::size_type&        pos)
{
    bool found = false;
    if (sv.empty())
        return found;

    unsigned prefix_len = ~0u;

    if (in_len)
    {
        reset_search_range();
        
        size_type l, r;
        size_type found_pos;

        if constexpr (BOUND)
        {
            found = range_idx_.bfind_range(str, in_len, l, r);
            if (!found)
                return found;

            prefix_len =
                (unsigned) range_idx_.common_prefix_length(str, in_len, l, r);

            if ((l == r) && (in_len == prefix_len))
            {
                range_idx_.recalc_range(str, l, r);
                pos = l;
                return found;
            }

            range_idx_.recalc_range(str, l, r);
            set_search_range(l, r); // r := r-1 (may happen here) [l..r] interval

            BM_ASSERT(this->compare_str<false>(sv, l, str) <= 0);
            // bad assert, because of the r = r-1 correction in recalc_range()
            //BM_ASSERT(this->compare_str<false>(sv, r, str) >= 0);

        }
        else
        {
            // narrow down the search
            const unsigned min_distance_cutoff = bm::gap_max_bits + bm::gap_max_bits / 2;
            size_type dist;
            l = 0; r = sv.size()-1;

            // binary search to narrow down the search window
            while (l <= r)
            {
                dist = r - l;
                if (dist < min_distance_cutoff)
                {
                    // we are in an narrow <2 blocks window, but still may be in two
                    // different neighboring blocks, lets try to narrow
                    // to exactly one block

                    size_type nb_l = (l >> bm::set_block_shift);
                    size_type nb_r = (r >> bm::set_block_shift);
                    if (nb_l != nb_r)
                    {
                        size_type mid = nb_r * bm::gap_max_bits;
                        if (mid < r)
                        {
                            int cmp = this->compare_str<BOUND>(sv, mid, str);
                            if (cmp < 0) // mid < str
                                l = mid;
                            else
                                r = mid-(cmp!=0); // branchless if (cmp==0) r=mid;
                            BM_ASSERT(l < r);
                        }
                        nb_l = unsigned(l >> bm::set_block_shift);
                        nb_r = unsigned(r >> bm::set_block_shift);
                    }

                    if (nb_l == nb_r)
                    {
                        size_type max_nb = sv.size() >> bm::set_block_shift;
                        if (nb_l != max_nb)
                        {
                            // linear scan to identify the sub-range
                            size_type mid = nb_r * bm::gap_max_bits + sub_block_l1_size;
                            for (unsigned i = 0; i < (sub_bfind_block_cnt-1);
                                                 ++i, mid += sub_block_l1_size)
                            {
                                int cmp = this->compare_str<BOUND>(sv, mid, str);
                                if (cmp < 0)
                                    l = mid;
                                else
                                {
                                    r = mid;
                                    break;
                                }
                            } // for i
                        }
                        set_search_range(l, r);
                        break;
                    }
                }

                typename SV::size_type mid = dist/2+l;
                size_type nb = (mid >> bm::set_block_shift);
                mid = nb * bm::gap_max_bits;
                int cmp;
                if (mid <= l)
                {
                    if (nb == 0 && r > bm::gap_max_bits)
                        mid = bm::gap_max_bits;
                    else
                    {
                        mid = dist / 2 + l;
                        cmp = this->compare_str<false>(sv, mid, str);
                        goto l1;
                    }
                }
                BM_ASSERT(mid > l);
                cmp = this->compare_str<BOUND>(sv, mid, str);
                l1:
                if (cmp == 0)
                {
                    found_pos = mid;
                    //found = true;
                    set_search_range(l, mid);
                    break;
                }
                if (cmp < 0)
                    l = mid+1;
                else
                    r = mid-1;
            } // while
        }

        // use linear search (range is set)
        found = find_first_eq(sv, str, in_len, found_pos, remaped, prefix_len);
        if (found)
        {
            pos = found_pos;
            if constexpr (SV::is_compressed()) // if compressed vector - need rank translation
                found = sv.find_rank(found_pos + 1, pos);
        }
        reset_search_range();
    }
    else // search for zero value
    {
        // TODO: implement optimized version which would work without temp vector
        typename SV::bvector_type bv_zero;
        find_zero(sv, bv_zero);
        found = bv_zero.find(pos);
    }
    return found;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::bfind_eq_str(const SV& sv,
                                    const value_type* str, size_type& pos)
{
    size_t len = ::strlen(str);
    effective_str_max_ = sv.effective_max_str();
    if (len > effective_str_max_)
        return false; // impossible value

    resize_buffers();

    bool remaped = false;
    if constexpr (SV::is_remap_support::value)
    {
        if (sv.is_remap())
        {
            remap_value_vect_.resize_no_copy(len);
            remaped = sv.remap_tosv(remap_value_vect_.data(),
                                        effective_str_max_, str);
            if (!remaped)
                return remaped;
        }
    }
    return bfind_eq_str_impl<false>(sv, str, len, remaped, pos);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::bfind_eq_str(
                                            const typename SV::value_type* str,
                                            typename SV::size_type&        pos)
{
    BM_ASSERT(bound_sv_); // this function needs prior bind()
    size_t len = ::strlen(str);
    if (len > effective_str_max_)
        return false; // impossible value
    bool remaped = false;
    if constexpr (SV::is_remap_support::value)
    {
        if (bound_sv_->is_remap())
        {
            remaped = bound_sv_->remap_tosv(remap_value_vect_.data(),
                                                 effective_str_max_, str);
            if (!remaped)
                return remaped;
        }
    }
    return bfind_eq_str_impl<true>(*bound_sv_, str, len, remaped, pos);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::bfind_eq_str(
                        const value_type* str, size_t in_len, size_type& pos)
{
    BM_ASSERT(str);
    BM_ASSERT(bound_sv_);

    if (in_len > effective_str_max_)
        return false; // impossible value

    value_type* s = value_vect_.data(); // copy to temp buffer, put zero end

    bool remaped = false;
    // test search pre-condition based on remap tables
    if constexpr (SV::is_remap_support::value)
    {
        if (bound_sv_->is_remap())
        {
            remaped = bound_sv_->remap_n_tosv_2way(
                                            remap_value_vect_.data(),
                                            s,
                                            effective_str_max_,
                                            str,
                                            in_len);
            if (!remaped)
                return remaped;
        }
    }
    if (!remaped) // copy string, make sure it is zero terminated
    {
        for (size_t i = 0; i < in_len && *str; ++i)
            s[i] = str[i];
        s[in_len] = value_type(0);
    }
    return bfind_eq_str_impl<true>(*bound_sv_, s, in_len, remaped, pos);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_gt_float(const SV& sv,
                                                        value_type  val,
                                                        bvector_type&  bv_out)
{
    find_gt_float_internal(sv, val, bv_out);
    
    const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
    if (bv_non_null_mask)
    {
        bv_out.bit_and(*bv_non_null_mask);
    }
    else
    {
        auto& svf_scanner = this->get_svf_scanner();
        svf_scanner.set_and_mask(0);
        svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
    }
    
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_ge_float(const SV& sv,
                                                        value_type  val,
                                                        bvector_type&  bv_out)
{
    find_ge_float_internal(sv, val, bv_out);
    
    const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
    if(!bv_non_null_mask)
    {
        auto& svf_scanner = this->get_svf_scanner();
        svf_scanner.set_and_mask(0);
        svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_ge_float_internal(const SV& sv,
                                                                 value_type  val,
                                                                 bvector_type&  bv_out)
{
    const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
    if (bv_non_null_mask)
        bv_out.bit_or(*bv_non_null_mask);
    else
        bv_out.set_range(0, sv.size()-1, true);
    
    bvector_type bv_inverse;
    find_lt_float_internal(sv, val, bv_inverse);
    
    bv_out.bit_sub(bv_inverse);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_lt_float(const SV& sv,
                                                        value_type  val,
                                                        bvector_type&  bv_out)
{
    find_lt_float_internal(sv, val, bv_out);
    
    const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
    if (bv_non_null_mask)
    {
        bv_out.bit_and(*bv_non_null_mask);
    }
    else
    {
        auto& svf_scanner = this->get_svf_scanner();
        svf_scanner.set_and_mask(0);
        svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_le_float(const SV& sv,
                                                        value_type  val,
                                                        bvector_type&  bv_out)
{
    find_le_float_internal(sv, val, bv_out);
    
    const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
    if(!bv_non_null_mask)
    {
        auto& svf_scanner = this->get_svf_scanner();
        svf_scanner.set_and_mask(0);
        svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_le_float_internal(const SV& sv,
                                                                 value_type  val,
                                                                 bvector_type&  bv_out)
{
    bv_out.clear();
    
    const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
    if (bv_non_null_mask)
        bv_out.bit_or(*bv_non_null_mask);
    else
        bv_out.set_range(0, sv.size()-1, true);
    
    bvector_type bv_inverse;
    find_gt_float_internal(sv, val, bv_inverse);
    
    bv_out.bit_sub(bv_inverse);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_range_float(const SV&  sv,
                                                           value_type from,
                                                           value_type to,
                                                           bvector_type&  bv_out)
{
    if (from > to) std::swap(from, to);
    find_le_float_internal(sv, to, bv_out);
    bvector_type bv_ge;
    find_ge_float_internal(sv, from, bv_ge);
    bv_out.bit_and(bv_ge);
    
    const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
    if (bv_non_null_mask)
    {
        bv_out.bit_and(*bv_non_null_mask);
    }
    else
    {
        auto& svf_scanner = this->get_svf_scanner();
        svf_scanner.set_and_mask(0);
        svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_range_float_unbounded(const SV&  sv,
                                                                     value_type from,
                                                                     value_type to,
                                                                     bvector_type&  bv_out)
{
    if (from > to) std::swap(from, to);
    find_lt_float_internal(sv, to, bv_out);
    bvector_type bv_ge;
    find_gt_float_internal(sv, from, bv_ge);
    bv_out.bit_and(bv_ge);
    
    const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
    if (bv_non_null_mask)
    {
        bv_out.bit_and(*bv_non_null_mask);
    }
    else
    {
        auto& svf_scanner = this->get_svf_scanner();
        svf_scanner.set_and_mask(0);
        svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
    }
}

 //--------------------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_gt_float_internal(const SV& sv,
                                                                 value_type  val,
                                                                 bvector_type&  bv_out)
{
    bv_out.clear();
    unsigned int bits;
    std::memcpy(&bits, &val, sizeof(float));

    unsigned int sign     = (bits >> 31) & 0x1;
    unsigned int exponent = (bits >> 23) & 0xFF;
    unsigned int mantissa =  bits        & 0x7FFFFF;

    auto& svf_scanner = this->get_svf_scanner();
    svf_scanner.set_and_mask(0);

    if (sign == 1)
    {
        svf_scanner.find_le_internal(sv.exponents_, exponent, bv_out);
        
        {
            and_mask_guard<decltype(svf_scanner)> mask_guard(svf_scanner, &bv_out);
            
            bvector_type bv_bounds_exp;
            svf_scanner.find_eq_internal(sv.exponents_, exponent, bv_bounds_exp, true);

            bvector_type bv_bounds_mant;
            svf_scanner.find_ge_internal(sv.mantissas_, mantissa, bv_bounds_mant, true);
            
            bv_bounds_exp.bit_and(bv_bounds_mant);
            bv_out.bit_sub(bv_bounds_exp);
        }
        
        const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
        if (bv_non_null_mask)
        {
            svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
        }
        
        {
            bvector_type bv_pos;
            bv_pos.set_range(0, sv.size() - 1, true);
            bv_pos.bit_sub(sv.signs_);
            bv_out.bit_or(bv_pos);
        }
    }
    else
    {
        svf_scanner.find_ge_internal(sv.exponents_, exponent, bv_out, false);

        {
            and_mask_guard<decltype(svf_scanner)> mask_guard(svf_scanner, &bv_out);
            
            bvector_type bv_bounds_exp;
            svf_scanner.find_eq_internal(sv.exponents_, exponent, bv_bounds_exp, true);

            bvector_type bv_bounds_mant;
            svf_scanner.find_le_internal(sv.mantissas_, mantissa, bv_bounds_mant);
            
            bv_bounds_exp.bit_and(bv_bounds_mant);
            bv_out.bit_sub(bv_bounds_exp);
            
            const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
            if (bv_non_null_mask)
            {
                svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
            }
            
            bv_out.bit_sub(sv.signs_);
        }
    }
}

//--------------------------------------------------------------------------------------
 
template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_lt_float_internal(const SV& sv,
                                                                 value_type  val,
                                                                 bvector_type&  bv_out)
{
    bv_out.clear();
    unsigned int bits;
    std::memcpy(&bits, &val, sizeof(float));

    unsigned int sign     = (bits >> 31) & 0x1;
    unsigned int exponent = (bits >> 23) & 0xFF;
    unsigned int mantissa =  bits        & 0x7FFFFF;

    auto& svf_scanner = this->get_svf_scanner();
    svf_scanner.set_and_mask(0);

    if (sign == 1)
    {
        svf_scanner.find_ge_internal(sv.exponents_, exponent, bv_out, false);
        
        {
            and_mask_guard<decltype(svf_scanner)> mask_guard(svf_scanner, &bv_out);
            
            bvector_type bv_bounds_exp;
            svf_scanner.find_eq_internal(sv.exponents_, exponent, bv_bounds_exp, true);
            
            bvector_type bv_bounds_mant;
            svf_scanner.find_le_internal(sv.mantissas_, mantissa, bv_bounds_mant);
            
            bv_bounds_exp.bit_and(bv_bounds_mant);
            bv_out.bit_sub(bv_bounds_exp);
            
            const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
            if (bv_non_null_mask)
            {
                svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
            }
            
            bv_out.bit_and(sv.signs_);
        }
    }
    else
    {
        svf_scanner.find_le_internal(sv.exponents_, exponent, bv_out);

        {
            and_mask_guard<decltype(svf_scanner)> mask_guard(svf_scanner, &bv_out);
            
            bvector_type bv_bounds_exp;
            svf_scanner.find_eq_internal(sv.exponents_, exponent, bv_bounds_exp, true);
            
            bvector_type bv_bounds_mant;
            svf_scanner.find_ge_internal(sv.mantissas_, mantissa, bv_bounds_mant, true);
            
            
            bv_bounds_exp.bit_and(bv_bounds_mant);
            bv_out.bit_sub(bv_bounds_exp);
            
            const bvector_type* bv_non_null_mask = sv.mantissas_.get_null_bvector();
            if (bv_non_null_mask)
            {
                svf_scanner.finalize_search_result(sv.exponents_, bv_out, false, true);
            }
            
            bv_out.bit_or(sv.signs_);
        }
    }
}


//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::bfind_eq(
                                value_type value, size_type& pos) const BMNOEXCEPT
{
    static_assert(integer_sv, "BM: bfind_eq requires an integer sparse vector");
    return range_idx_.template find<sub_block_l1_size>(value, pos);
}

// -----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::bfind(
                                      const SV&                      sv,
                                      const typename SV::value_type  val,
                                      typename SV::size_type&        pos)
{
    int cmp;
    size_type l = 0, r = sv.size();
    if (l == r) // empty vector
    {
        pos = 0;
        return false;
    }
    --r;
    
    // check initial boundary conditions if insert point is at tail/head
    cmp = this->compare(sv, l, val); // left (0) boundary check
    if (cmp > 0) // vect[x] > str
    {
        pos = 0;
        return false;
    }
    if (cmp == 0)
    {
        pos = 0;
        return true;
    }
    cmp = this->compare(sv, r, val); // right(size-1) boundary check
    if (cmp == 0)
    {
        pos = r;
        // back-scan to rewind all duplicates
        // TODO: adapt one-sided binary search to traverse large platos
        for (; r >= 0; --r)
        {
            cmp = this->compare(sv, r, val);
            if (cmp != 0)
                return true;
            pos = r;
        } // for i
        return true;
    }
    if (cmp < 0) // vect[x] < str
    {
        pos = r+1;
        return false;
    }
    
    size_type dist = r - l;
    if (dist < linear_cutoff1)
    {
        for (; l <= r; ++l)
        {
            cmp = this->compare(sv, l, val);
            if (cmp == 0)
            {
                pos = l;
                return true;
            }
            if (cmp > 0)
            {
                pos = l;
                return false;
            }
        } // for
    }
    
    while (l <= r)
    {
        size_type mid = (r-l)/2+l;
        cmp = this->compare(sv, mid, val);
        if (cmp == 0)
        {
            pos = mid;
            // back-scan to rewind all duplicates
            for (size_type i = mid-1; i >= 0; --i)
            {
                cmp = this->compare(sv, i, val);
                if (cmp != 0)
                    return true;
                pos = i;
            } // for i
            pos = 0;
            return true;
        }
        if (cmp < 0)
            l = mid+1;
        else
            r = mid-1;

        dist = r - l;
        if (dist < linear_cutoff2) // do linear scan here
        {
            typename SV::const_iterator it(&sv, l);
            for (; it.valid(); ++it, ++l)
            {
                typename SV::value_type sv_value = it.value();
                if (sv_value == val)
                {
                    pos = l;
                    return true;
                }
                if (sv_value > val) // vect[x] > val
                {
                    pos = l;
                    return false;
                }
            } // for it
            BM_ASSERT(0);
            pos = l;
            return false;
        }
    } // while
    
    BM_ASSERT(0);
    return false;
}


//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::lower_bound_str(
                                        const SV&  sv,
                                        const typename SV::value_type* str,
                                        typename SV::size_type&        pos)
{
    int cmp;
    size_type l = 0, r = sv.size();
    
    if (l == r) // empty vector
    {
        pos = 0;
        return false;
    }
    --r;
    
    // check initial boundary conditions if insert point is at tail/head
    cmp = this->compare_str<false>(sv, l, str); // left (0) boundary check
    if (cmp > 0) // vect[x] > str
    {
        pos = 0;
        return false;
    }
    if (cmp == 0)
    {
        pos = 0;
        return true;
    }
    cmp = this->compare_str<false>(sv, r, str); // right(size-1) boundary check
    if (cmp == 0)
    {
        pos = r;
        // back-scan to rewind all duplicates
        // TODO: adapt one-sided binary search to traverse large platos
        for (; r >= 0; --r)
        {
            cmp = this->compare_str<false>(sv, r, str);
            if (cmp != 0)
                return true;
            pos = r;
        } // for i
        return true;
    }
    if (cmp < 0) // vect[x] < str
    {
        pos = r+1;
        return false;
    }
    
    size_type dist = r - l;
    if (dist < linear_cutoff1)
    {
        for (; l <= r; ++l)
        {
            cmp = this->compare_str<false>(sv, l, str);
            if (cmp == 0)
            {
                pos = l;
                return true;
            }
            if (cmp > 0)
            {
                pos = l;
                return false;
            }
        } // for
    }
    while (l <= r)
    {
        size_type mid = (r-l)/2+l;
        cmp = this->compare_str<false>(sv, mid, str);
        if (cmp == 0)
        {
            pos = mid;
            // back-scan to rewind all duplicates
            for (size_type i = mid-1; i >= 0; --i)
            {
                cmp = this->compare_str<false>(sv, i, str);
                if (cmp != 0)
                    return true;
                pos = i;
            } // for i
            pos = 0;
            return true;
        }
        if (cmp < 0)
            l = mid+1;
        else
            r = mid-1;

        dist = r - l;
        if (dist < linear_cutoff2) // do linear scan here
        {
            if (!hmatr_.is_init())
            {
                unsigned max_str = (unsigned)sv.effective_max_str();
                hmatr_.resize(linear_cutoff2, max_str+1, false);
            }

            dist = sv.decode(hmatr_, l, dist+1);
            for (unsigned i = 0; i < dist; ++i, ++l)
            {
                const typename SV::value_type* hm_str = hmatr_.row(i);
                cmp = ::strcmp(hm_str, str);
                if (cmp == 0)
                {
                    pos = l;
                    return true;
                }
                if (cmp > 0) // vect[x] > str
                {
                    pos = l;
                    return false;
                }
            }
            cmp = this->compare_str<false>(sv, l, str);
            if (cmp > 0) // vect[x] > str
            {
                pos = l;
                return false;
            }
            BM_ASSERT(0);
            pos = l;
            return false;
        }
    } // while
    
    BM_ASSERT(0);
    pos = l;
    return false;
}


//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
template <bool BOUND>
int sparse_vector_scanner<SV, S_FACTOR>::compare_str(
                                           const SV& sv,
                                           size_type idx,
                                           const value_type* BMRESTRICT str
                                           ) const BMNOEXCEPT
{
#if 0
    if constexpr (BOUND)
    {
        BM_ASSERT(bound_sv_ == &sv);

        size_type nb = (idx >> bm::set_block_shift);
        size_type nbit = (idx & bm::set_block_mask);
        int res = 0;
        const value_type* BMRESTRICT s0;
        /*
        if (!nbit) // access to sentinel, first block element
            s0 = block_l0_cache_.row(nb);
        else
        {
            BM_ASSERT(nbit % sub_block_l1_size == 0);
            size_type k =
              (nb * (sub_bfind_block_cnt-1)) + (nbit / sub_block_l1_size - 1);
            s0 = block_l1_cache_.row(k);
        }
        */
        // strcmp
        /*
        if constexpr (sizeof(void*) == 8) // TODO: improve for WASM
        {
            for (unsigned i = 0; true; i+=sizeof(bm::id64_t))
            {
                bm::id64_t o64, v64;
                ::memcpy(&o64, str+i, sizeof(o64));
                ::memcpy(&v64, s0+i, sizeof(v64));

                if (o64 != v64 || bm::has_zero_byte_u64(o64)
                               || bm::has_zero_byte_u64(v64))
                {
                    do
                    {
                        char octet = str[i]; char value = s0[i];
                        res = (value > octet) - (value < octet);
                        if (res || !octet)
                            return res;
                        ++i;
                    } while(1);
                }
            } // for i
        }
        else */
        {
            for (unsigned i = 0; true; ++i)
            {
                char octet = str[i]; char value = s0[i];
                res = (value > octet) - (value < octet);
                if (res || !octet)
                    break;
            } // for i
        }

        return res;
    }
    else
#endif
    {
        return sv.compare(idx, str);
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
int sparse_vector_scanner<SV, S_FACTOR>::compare(
                                        const SV& sv,
                                        size_type idx,
                                        const value_type val) BMNOEXCEPT
{
    // TODO: implement sentinel elements cache (similar to compare_str())
    return sv.compare(idx, val);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_eq(
                                        const SV&                  sv,
                                        typename SV::value_type    value,
                                        typename SV::bvector_type& bv_out)
{
    find_eq_internal(sv, value, bv_out, true /* apply_mask */);
    finalize_search_result(sv, bv_out, false /* apply_mask */,
                           needs_null_correct_eq(value));
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_eq_internal(
                                        const SV&                  sv,
                                        typename SV::value_type    value,
                                        typename SV::bvector_type& bv_out,
                                        bool                       apply_mask)
{
    if (sv.empty())
    {
        bv_out.clear();
        return; // nothing to do
    }
    if (!value)
    {
        find_nonzero_no_mask(sv, bv_out);
        invert_internal(sv, bv_out);
        if (apply_mask && bv_and_mask_)
            bv_out.bit_and(*bv_and_mask_, bvector_type::optmode::opt_free_0);
        return;
    }

    bool found = prepare_and_sub_aggregator(sv, value, apply_mask);
    if (found)
        agg_.combine_and_sub(bv_out);
    else
        bv_out.clear();
    agg_.reset();
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR> template<typename BII>
void sparse_vector_scanner<SV, S_FACTOR>::find_eq(
                            const SV&  sv, value_type  value, BII bi)
{
    static_assert(!SV::is_compressed(), "BM:find_eq on RSC vector not implemented");

    if (sv.empty())
        return; // nothing to do
    if (!value)
    {
        // TODO: better implementation for 0 value seach
        typename SV::bvector_type bv_out;
        find_zero(sv, bv_out);
        typename SV::bvector_type::enumerator en = bv_out.get_enumerator(0);
        for (; en.valid(); ++en)
            *bi = *en;
        return;
    }

    // search for value with aggregator
    //
    agg_.reset();

    bool found = prepare_and_sub_aggregator(sv, value);
    if (!found)
        return; // impossible value

    found = agg_.combine_and_sub_bi(bi);
    agg_.reset();
}


//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
bool sparse_vector_scanner<SV, S_FACTOR>::find_eq(
                                        const SV&                  sv,
                                        typename SV::value_type    value,
                                        typename SV::size_type&    pos)
{
    if (!value) // zero value - special case
    {
        bvector_type bv_zero;
        find_eq(sv, value, bv_zero);
        bool found = bv_zero.find(pos);
        return found;
    }

    size_type found_pos;
    bool found = find_first_eq(sv, value, found_pos);
    if (found)
    {
        pos = found_pos;
        if (bm::conditional<SV::is_rsc_support::value>::test()) // test rank/select trait
        {
            if constexpr (SV::is_compressed()) // if compressed vector - need rank translation
                found = sv.find_rank(found_pos + 1, pos);
        }
    }
    return found;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_nonzero(
                                            const    SV&               sv,
                                            typename SV::bvector_type& bv_out)
{
    this->find_nonzero_no_mask(sv, bv_out);
    if (bv_and_mask_)
    {
        // TODO: performance optimization needs agg_.combine_or_and(...)
        bv_out.bit_and(*bv_and_mask_, bvector_type::optmode::opt_free_0);
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_nonzero_no_mask(
                                        const    SV&               sv,
                                        typename SV::bvector_type& bv_out)
{
    agg_.reset(); // in case if previous scan was interrupted
    auto sz = sv.effective_slices(); // sv.slices();
    for (unsigned i = 0; i < sz; ++i)
        agg_.add(sv.get_slice(i));
    agg_.combine_or(bv_out);
    agg_.reset();
}


//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_nonnegative(
                                     const SV&                  sv,
                                     typename SV::bvector_type& bv_out)
{
    this->find_nonnegative_no_mask(sv, bv_out);
    if (bv_and_mask_)
        bv_out.bit_and(*bv_and_mask_, bvector_type::optmode::opt_free_0);
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::find_nonnegative_no_mask(
                                     const SV&                  sv,
                                     typename SV::bvector_type& bv_out)
{
    BM_ASSERT(sv.size());
    const size_type internal_size =
        SV::is_compressed() ? sv.effective_size() : sv.size();
    bv_out.set_range(0, internal_size - 1); // select all internal elements
    if constexpr (std::is_signed<value_type>::value)
    {
        if (const bvector_type* bv_sign = sv.get_slice(0)) // sign bvector
            bv_out.bit_sub(*bv_sign);  // all MINUS negatives
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::decompress(
                                           const SV&   sv,
                                           typename SV::bvector_type& bv_out)
{
    if constexpr (SV::is_compressed())
    {
        const bvector_type* bv_non_null = sv.get_null_bvector();
        BM_ASSERT(bv_non_null);

        const typename bvector_type::rs_index_type* rs_idx = sv.get_RS();
        rank_compr_.decompress(bv_tmp_, *bv_non_null, bv_out, rs_idx);
        bv_out.swap(bv_tmp_);
    }
    else
    {
        (void)sv; (void)bv_out;
    }
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::set_search_range(
                                size_type from, size_type to) BMNOEXCEPT
{
    BM_ASSERT(from <= to);
    mask_from_ = from; mask_to_ = to; mask_set_ = true;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR>
void sparse_vector_scanner<SV, S_FACTOR>::reset_search_range() BMNOEXCEPT
{
    mask_set_ = false;
}


//----------------------------------------------------------------------------
// sparse_vector_scanner<SV, S_FACTOR>::pipeline<Opt>
//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR> template<class Opt>
void
sparse_vector_scanner<SV, S_FACTOR>::pipeline<Opt>::set_search_mask(
                                const bvector_type* bv_mask) BMNOEXCEPT
{
    static_assert(Opt::is_masks(),
                  "BM: Search masking needs to be enabled in template parameter options before function call. see bm::agg_run_options<> ");
    bv_and_mask_ = bv_mask;
}

//----------------------------------------------------------------------------

template<typename SV, unsigned S_FACTOR> template<class Opt>
void
sparse_vector_scanner<SV, S_FACTOR>::pipeline<Opt>::add(
                                    const typename SV::value_type* str)
{
    BM_ASSERT(str);

    typename aggregator_type::arg_groups* arg = agg_pipe_.add();
    BM_ASSERT(arg);

    if constexpr (SV::is_remap_support::value) // test remapping trait
    {
        if (sv_.is_remap() && (str != remap_value_vect_.data()))
        {
            bool remaped = remap_tosv(remap_value_vect_, str, sv_);
            if (!remaped)
                return; // not found (leaves the arg(arg_group) empty
            str = remap_value_vect_.data();
        }
    }
    int len = 0;
    for (; str[len] != 0; ++len)
    {}
    BM_ASSERT(len);

    if constexpr(Opt::is_masks())
        arg->add(bv_and_mask_, 0);
    arg->add(sv_.get_null_bvector(), 0);

    // use reverse order (faster for sorted arrays)

    for (int octet_idx = len-1; octet_idx >= 0; --octet_idx)
    {
        //if (unsigned(octet_idx) < octet_start) // common prefix
        //    break;

        unsigned value = unsigned(str[octet_idx]) & 0xFF;
        BM_ASSERT(value != 0);

        bm::id64_t planes_mask;
        #if (0)
        if (&sv == bound_sv_)
            planes_mask = vector_plane_masks_[unsigned(octet_idx)];
        else
        #endif
        planes_mask = sv_.get_slice_mask(unsigned(octet_idx));

        if ((value & planes_mask) != value) // pre-screen for impossible values
        {
            arg->reset(); // reset is necessary to disable single plane AND
            return;       // found non-existing plane
        }

        sparse_vector_scanner<SV>::add_agg_char(
            *arg, sv_, octet_idx, planes_mask, value); // AND-SUB aggregator
     } // for octet_idx


    // add all vectors above string len to the SUB aggregation group
    //
    //if (prefix_sub)
    {
        unsigned plane_idx = unsigned(len * 8);
        // SUB group should not include not NULL bvector
        size_type planes = size_type(this->eff_slices_);
        for (; plane_idx < planes; ++plane_idx)
        {
            if (bvector_type_const_ptr bv = sv_.get_slice(plane_idx))
                arg->add(bv, 1); // agg to SUB group
        } // for
    }

}

//----------------------------------------------------------------------------
// sv_sample_index<SV>
//----------------------------------------------------------------------------

template<typename SV>
void sv_sample_index<SV>::construct(const SV& sv, unsigned s_factor)
{
    BM_ASSERT(SV::is_str());
    s_factor_ = s_factor;
    sv_size_ = sv.size();
    if (!sv_size_)
        return;

    // resize and init the cache matrix
    //
    auto effective_str_max = sv.effective_vector_max() + 1;
    size_type total_nb = (sv_size_ / bm::gap_max_bits) + 1;
    size_type idx_size = total_nb * s_factor + 1;
    s_cache_.init_resize(idx_size, effective_str_max);
    s_cache_.set_zero();

    // build the index
    const size_type cols = size_type(s_cache_.cols());
    const size_type s_step = bm::gap_max_bits / s_factor;
    idx_size_ = 0;
    for(size_type i = 0; true; )
    {
        value_type* s_str = s_cache_.row(idx_size_);
        ++idx_size_;
        sv.get(i, s_str, cols);

        if (i == sv_size_-1) // last element was aleady covered, break
            break;
        i += s_step;
        if (i >= sv_size_) // add the last sampled element
        {
            i = sv_size_-1;
            if (i)
            {
                s_str = s_cache_.row(idx_size_);
                ++idx_size_;
                sv.get(i, s_str, cols);
            }
            break;
        }
    } // for i

    size_t min_len = 0;
    {
        const value_type* s = s_cache_.row(0);
        min_len = ::strlen(s);
    }

    // find index duplicates, minimum key size, ...
    //
    idx_unique_ = true;
    const value_type* str_prev = s_cache_.row(0);
    for(size_type i = 1; i < idx_size_; ++i)
    {
        const value_type* str_curr = s_cache_.row(i);
        size_t curr_len = ::strlen(str_curr);
        if (curr_len < min_len)
            min_len = curr_len;

        int cmp = SV::compare_str(str_prev, str_curr);
        BM_ASSERT(cmp <= 0);
        if (cmp == 0) // duplicate
        {
            idx_unique_ = false;
            break;
        }
        str_prev = str_curr;
    } // for i

    min_key_len_ = min_len;

}

//----------------------------------------------------------------------------

template<typename SV>
bool sv_sample_index<SV>::bfind_range(const value_type* search_str,
                                      size_t            in_len,
                                      size_type&        l,
                                      size_type&        r) const BMNOEXCEPT
{
    const size_type linear_cutoff = 4;
    if (!idx_size_)
        return false;
    l = 0; r = idx_size_ - 1;
    int cmp;

    size_t min_len = this->min_key_len_;
    if (in_len < min_len)
        min_len = in_len;

    // check the left-right boundaries
    {
        const value_type* str = s_cache_.row(l);
        cmp = SV::compare_str(search_str, str, min_len);
        if (cmp < 0)
            return false;

        str = s_cache_.row(r);
        cmp = SV::compare_str(search_str, str, min_len);
        if (cmp > 0)
            return false;
    }

    while (l < r)
    {
        size_type dist = r - l;
        if (dist < linear_cutoff) // do linear scan here
        {
            for (size_type i = l+1; i < r; ++i)
            {
                const value_type* str_i = s_cache_.row(i);
                cmp = SV::compare_str(search_str, str_i, min_len);
                if (cmp > 0) // |----i-*--|----|
                {            // |----*----|----|
                    l = i;
                    continue; // continue searching
                }
                /*
                if (cmp == 0)   // |----*----|----|
                {
                    l = r = i;
                    return true;
                }
                */
                // |--*-i----|----|
                BM_ASSERT(i);
                r = i;
                break;
            } // for i
            return true;
        } // if linear scan

        size_type mid = (r-l) / 2 + l;
        const value_type* str_m = s_cache_.row(mid);
        cmp = SV::compare_str(str_m, search_str, min_len);
        if (cmp <= 0) // str_m <= search_str
            l = mid;
        else         // str_m > search_str
            r = mid;
    } // while

    return true;
}

//----------------------------------------------------------------------------

template<typename SV>
typename sv_sample_index<SV>::size_type
sv_sample_index<SV>::common_prefix_length(const value_type* str_s,
                                          size_t            in_len,
                                          size_type l,
                                          size_type r) const BMNOEXCEPT
{
    const value_type* str_l = s_cache_.row(l);
    const value_type* str_r = s_cache_.row(r);

    size_t min_len = (in_len < min_key_len_) ? in_len : min_key_len_;
    size_type i = 0;
    if (min_len >= 4)
    {
        for (; i < min_len-3; i+=4)
        {
            unsigned i2, i1;
            ::memcpy(&i2, &str_l[i], sizeof(i2));
            ::memcpy(&i1, &str_r[i], sizeof(i1));
            BM_ASSERT(!bm::has_zero_byte_u64(
                                bm::id64_t(i2) | (bm::id64_t(i1) << 32)));
            if (i1 != i2)
                break;
            ::memcpy(&i2, &str_s[i], sizeof(i2));
            BM_ASSERT(!bm::has_zero_byte_u64(
                                bm::id64_t(i2) | (bm::id64_t(i1) << 32)));
            if (i1 != i2)
                break;
        } // for i
    }

    for (; true; ++i)
    {
        auto ch1 = str_l[i]; auto ch2 = str_r[i];
        if (ch1 != ch2 || (!(ch1|ch2))) // chars not the same or both zero
            break;
        auto chs = str_s[i];
        if (ch1 != chs)
            break;
    } // for i
    return i;
}


//----------------------------------------------------------------------------

template<typename SV>
void sv_sample_index<SV>::recalc_range(const value_type* search_str,
                                       size_type&      l,
                                       size_type&      r) const BMNOEXCEPT
{
    BM_ASSERT(l <= r);
    BM_ASSERT(r < idx_size_);

    // -1 correction here below is done to get it to the closed interval
    // [from..to] when possible, because it reduces search space
    // by one scan wave

    const size_type s_step = bm::gap_max_bits / s_factor_;
    if (r == idx_size_-1) // last element
    {
        l *= s_step;
        if (l == r)
        {
            r = sv_size_-1;
            BM_ASSERT(l <= r);
            return;
        }
        r = sv_size_-1;
        if (l > r)
            l = 0;
    }
    else
    {
        if (l == r)
        {
            l *= s_step;
            r = l + s_step-1;
            if (r >= sv_size_)
                r = sv_size_-1;
        }
        else
        {
            const value_type* str = s_cache_.row(r);
            l *= s_step;
            r *= s_step;
            int cmp = SV::compare_str(search_str, str);
            BM_ASSERT(cmp <= 0);
            if (cmp != 0)
                r -= (r && idx_unique_); // -1 correct
            else
                if (idx_unique_)
                {
                    l = r;
                }
        }
    }
    BM_ASSERT(r <= sv_size_);
    BM_ASSERT(l <= r);
}

//----------------------------------------------------------------------------

} // namespace bm


#endif
