#ifndef BMSPARSEVEC_PARALLEL__H__INCLUDED__
#define BMSPARSEVEC_PARALLEL__H__INCLUDED__
/*
Copyright(c) 2020-2026 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)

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

/*! \file bmsparsevec_parallel.h
    \brief Parallel planner for operations with sparse vectors
*/

#include <algorithm>
#include <atomic>
#include <functional>
#include <iterator>
#include <utility>
#include <vector>
#include "bmtask.h"
#include "bmsparsevec_serial.h"

namespace bm
{

/**
    Builder class to prepare a batch of tasks for parallel optimization of
    a sparse vector
    @ingroup bmtasks
 */
template<typename SVect, typename Lock>
class optimize_plan_builder
{
public:
    typedef SVect                                     sparse_vector_type;
    typedef Lock                                      lock_type;

    typedef typename sparse_vector_type::bvector_type bvector_type;
    typedef typename bvector_type::allocator_type     allocator_type;
    typedef typename bvector_type::optmode            optmode_type;
    typedef typename sparse_vector_type::statistics   sv_statistics_type;

    struct task_batch : public bm::task_batch<allocator_type>
    {
        typedef bm::task_batch<allocator_type>          parent_type;
        typedef typename parent_type::task_vector_type  task_vector_type;
    };

    /**
        Build paralell optimization batch (of tasks) for sparse vector
        @param batch - target batch (can be re-used for multiple vectors)
        @param sv - sparse vector for optimization
        @param opt_mode - optimization mode (see bvector<>::optmode)
        @param st - sparse vector statistics to compute with optimization pass (optional)
    */
    static
    void build_plan(task_batch&                              batch,
                    sparse_vector_type&                      sv,
                    typename bvector_type::optmode
                                    opt_mode = bvector_type::opt_compress,
                    typename sparse_vector_type::statistics* st = 0)
    {
        typename task_batch::task_vector_type& tv = batch.get_task_vector();
        auto rsize = sv.get_bmatrix().rows();
        tv.reserve(rsize);
        if (st)
            st->reset();

        for (unsigned k = 0; k < rsize; ++k)
        {
            if (bvector_type* bv = sv.get_bmatrix().get_row(k))
            {
                bm::task_function_t task([bv, opt_mode, st] (void* /*argp*/) {
                    typename bvector_type::statistics stbv;
                    stbv.reset();
                    BM_DECLARE_TEMP_BLOCK(tb)
                    bv->optimize(tb, opt_mode, &stbv);
                    if (st)
                    {
                        static lock_type lk;
                        bm::lock_guard<lock_type> lg(lk);
                        st->add(stbv);
                    }
                    return 0;
                });
                batch.add(task, 0);
            }
        } // for
    }

};

/**
    Parallel plan builder for the XOR filter scanner.
    Each task searches the occupied block coordinates in one superblock-local range.
    @ingroup bmtasks
 */
template<typename BV>
class compute_sim_matrix_plan_builder
{
public:
    typedef BV                                       bvector_type;
    typedef typename BV::size_type                   size_type;
    typedef typename bvector_type::allocator_type    allocator_type;
    typedef bm::bv_ref_vector<BV>                    bv_ref_vector_type;


    struct task_batch : public bm::task_batch<allocator_type>
    {
        typedef bm::task_batch<allocator_type>          parent_type;
        typedef typename parent_type::task_vector_type  task_vector_type;
    };

    /** Choose a superblock-local range width from the XOR group height.
        @param reference_count Number of registered reference bit-vectors.
        @return 256 block coordinates for up to five vectors, 128 for six to
            ten, and 64 for larger groups. An empty group schedules no work.
    */
    static unsigned automatic_task_width(size_type reference_count) BMNOEXCEPT;

    /** Append a search plan using the width selected for the entire group.
        @param batch Batch receiving the tasks.
        @param sim_model Destination model, reset before scheduling.
        @param ref_vect Immutable reference planes. These and sim_model must
            outlive execution.
        @param xs_params Scanner bounds copied into the tasks.
        @param policy Optional serializer supplying level and gather policy.
    */
    void build_plan_auto(task_batch& batch, bm::xor_sim_model<BV>& sim_model,
                         const bv_ref_vector_type& ref_vect,
                         const bm::xor_sim_params& xs_params,
                         const bm::serializer<BV>* policy = nullptr)
    {
        build_plan(batch, sim_model, ref_vect, xs_params, policy, automatic_task_width(ref_vect.size()));
    }

    /**
        Append one task per nonempty range. The reference collection and
        destination model must outlive execution. Each task owns consecutive
        digest columns and processes only occupied coordinates.
        @param batch Batch receiving the tasks.
        @param sim_model Destination model, reset before scheduling.
        @param ref_vect Immutable reference planes in decode dependency order.
        @param xs_params Scanner bounds copied into the tasks.
        @param policy Optional serializer supplying level and gather policy.
            Omitting it preserves the original single-incumbent search.
        @param blocks_per_task Width in block coordinates, clamped to 1..256.
            Ranges start at each superblock boundary. One restores single-block
            scheduling and 256 assigns one task per occupied superblock.
     */
    void build_plan(task_batch& batch,
                    bm::xor_sim_model<BV>& sim_model,
                    const bv_ref_vector_type& ref_vect,
                    const bm::xor_sim_params& xs_params,
                    const bm::serializer<BV>* policy = nullptr,
                    unsigned blocks_per_task = 64)
    {
        bm::xor_sim_params params = xs_params;
        sim_model.four_candidates = false;
        if (policy)
        {
            policy->configure_xor_search(sim_model, params);
        }
        if (!sim_model.init(ref_vect, policy && policy->gather_enabled(),
                            policy && policy->gather_runner_enabled()))
        {
            return;
        }

        const unsigned width = (std::min)((std::max)(blocks_per_task, 1u), bm::set_sub_array_size);
        typename bvector_type::enumerator en(sim_model.bv_blocks);
        size_type col = 0;
        while (en.valid())
        {
            const size_type first = *en;
            const unsigned offset = unsigned(first % bm::set_sub_array_size);
            const unsigned remaining = bm::set_sub_array_size - offset;
            const unsigned span = width - offset % width;
            const size_type last = first + (std::min)(span, remaining) - 1;
            const size_type first_col = col;
            do
            {
                ++en;
                ++col;
            } while (en.valid() && *en <= last);

            bm::task_function_t task(
            [first, first_col, col, params, &sim_model, &ref_vect] (void* /*argp*/) {
                thread_local bm::xor_scanner<BV> xor_scan;
                xor_scan.set_ref_vector(&ref_vect);
                xor_scan.sync_nb_vect();
                typename bvector_type::enumerator blocks(sim_model.bv_blocks, first);
                for (size_type k = first_col; k < col; ++k, ++blocks)
                {
                    const size_type nb = *blocks;
                    xor_scan.compute_sim_model(sim_model.matr, nb, k, params,
                                               sim_model.four_candidates ? &sim_model : nullptr);
                    if (sim_model.gather.is_init())
                    {
                        thread_local bm::gather_window<BV> window;
                        unsigned i, j;
                        bm::get_block_coord(nb, i, j);
                        for (size_type row = 0; row + 1 < ref_vect.size(); ++row)
                        {
                            auto* target = ref_vect.get_bv(row)->get_blocks_manager().get_block(i, j);
                            if (!target || IS_FULL_BLOCK(target) || BM_IS_GAP(target))
                            {
                                continue;
                            }
                            window.init(ref_vect, row, nb);
                            bm::search_gather_waves(target, window, sim_model.gather.row(row)[k],
                                sim_model.runners.is_init() ? &sim_model.runners.row(row)[k] : nullptr);
                        } // for row
                    }
                } // for k
                return 0;
            });
            batch.add(task, 0);
        } // while en
    }
};


template<typename BV>
unsigned compute_sim_matrix_plan_builder<BV>::automatic_task_width(size_type reference_count) BMNOEXCEPT
{
    if (reference_count <= 5)
    {
        return bm::set_sub_array_size;
    }
    return reference_count <= 10 ? bm::set_sub_array_size / 2 : bm::set_sub_array_size / 4;
}



/** Prepare bounded batches of independent sparse-vector encoding tasks.
    @ingroup bmtasks
    The plan owns the prepared XOR model and metadata. Keep it and its
    borrowed inputs alive and immutable through execution and assembly.
    Only the caller advances the cursor and assembles results in plan order.
    Each executor thread reuses a private serializer across tasks.
    @sa bm::sv_serialization_plan, bm::sv_serialization_assembler
*/
template<class SVect>
class sv_serialization_plan_builder
{
public:
    using plan_type = bm::sv_serialization_plan<SVect>;
    using chunk_type = bm::sv_serialization_chunk;
    using buffer_type = typename plan_type::buffer_type;
    using allocator_type = typename SVect::bvector_type::allocator_type;

    /// Concurrent consumer. Return true after consuming the borrowed bytes.
    using sink_type = std::function<bool(const chunk_type&, const buffer_type&)>;

    /** One result slot per task in assembly order. Do not move, modify,
        rebuild or destroy this batch while an executor holds its tasks.
        Read results only after successful completion and before reuse.
    */
    class task_batch : public bm::task_batch<allocator_type>
    {
    public:
        /// Create an empty batch with no results.
        task_batch() = default;
        task_batch(const task_batch&) = delete;
        task_batch& operator=(const task_batch&) = delete;

        /// Return the planned descriptor at batch-local index @p i.
        const chunk_type& chunk(unsigned i) const { return chunks_[i]; }

        /// Return encoded bytes at @p i in RAM mode only.
        const buffer_type& buffer(unsigned i) const { return buffers_.at(i); }

        /// Return the encoded length at @p i in either storage mode.
        size_t length(unsigned i) const { return lengths_[i]; }

        /// Return true if every task completed without an encoding or sink error.
        bool success() const BMNOEXCEPT;

        /** Check the entire RAM batch before appending it to @p out with
            @p assembly. Return false for external storage, incomplete or
            failed tasks, or failed output. Abandon a failed assembly.
        */
        template<class OUT>
        bool append_to(bm::sv_serialization_assembler<SVect>& assembly, OUT& out) const;

    private:
        friend class sv_serialization_plan_builder<SVect>;

        /// Encode slot @p i. Return zero on success or nonzero on sink failure.
        int encode(unsigned i);

        const plan_type* plan_ = nullptr; ///< Borrowed by all tasks in this batch.
        std::vector<chunk_type> chunks_; ///< Ordered descriptors.
        std::vector<buffer_type> buffers_; ///< Reusable RAM outputs, empty with a sink.
        std::vector<size_t> lengths_; ///< Actual sizes, published on completion.
        sink_type sink_; ///< Optional external consumer shared by the workers.
    };

    /// Start enumerating @p plan. The builder and each batch borrow it independently.
    explicit sv_serialization_plan_builder(const plan_type& plan)
        : plan_(plan), cursor_(plan) {}

    /// Restart at the first chunk of the same immutable plan.
    void reset() BMNOEXCEPT { cursor_.reset(); }

    /** Replace the idle @p batch with up to @p max_chunks tasks (positive).
        Return the number prepared, or zero at the end. Repeated calls resume
        the same plan. An optional thread-safe @p sink receives the descriptor
        and bytes on the executor thread, in arbitrary order. It must consume
        the data before returning. In this mode only lengths are retained.
    */
    unsigned build_plan(task_batch& batch, unsigned max_chunks, sink_type sink = {});

private:
    const plan_type& plan_; ///< Immutable settings and inputs.
    bm::sv_serialization_planner<SVect> cursor_; ///< Next chunk to schedule.
};

template<class SVect>
unsigned sv_serialization_plan_builder<SVect>::build_plan(
    task_batch& batch, unsigned max_chunks, sink_type sink)
{
    bm::serialization_require(max_chunks != 0);
    auto& tasks = batch.get_task_vector();
    tasks.clear();
    batch.plan_ = &plan_;
    batch.sink_ = std::move(sink);
    batch.chunks_.clear();
    const unsigned count = unsigned(cursor_.build_plan(
        std::back_inserter(batch.chunks_), max_chunks));
    batch.lengths_.assign(count, 0);
    batch.buffers_.resize(batch.sink_ ? 0 : count);
    tasks.reserve(count);
    for (unsigned i = 0; i < count; ++i)
    {
        tasks.emplace_back([&batch, i](void*) { return batch.encode(i); });
    } // for i
    return count;
}

template<class SVect>
int sv_serialization_plan_builder<SVect>::task_batch::encode(unsigned i)
{
    // Pool threads can service unrelated plans successively. Refresh settings
    // on every task while retaining the codec workspace on the executing thread.
    thread_local typename plan_type::serializer_type worker;
    thread_local buffer_type scratch;
    plan_->init_worker(worker);
    auto& bytes = sink_ ? scratch : buffers_[i];
    worker.serialize_chunk(*plan_, chunks_[i], bytes);
    if (sink_ && !sink_(chunks_[i], bytes))
    {
        return -1;
    }
    lengths_[i] = bytes.size();
    return 0;
}

template<class SVect>
bool sv_serialization_plan_builder<SVect>::task_batch::success() const BMNOEXCEPT
{
    const auto& tasks = this->get_task_vector();
    if (tasks.size() != chunks_.size())
    {
        return false;
    }
    for (const auto& task : tasks)
    {
        if (!task.done.load(std::memory_order_acquire) || task.err_code)
        {
            return false;
        }
    } // for task
    return true;
}

template<class SVect>
template<class OUT>
bool sv_serialization_plan_builder<SVect>::task_batch::append_to(
    bm::sv_serialization_assembler<SVect>& assembly, OUT& out) const
{
    if (sink_ || !success())
    {
        return false;
    }
    for (unsigned i = 0; i < chunks_.size(); ++i)
    {
        if (!assembly.append(out, chunks_[i], buffers_[i]))
        {
            return false;
        }
    } // for i
    return true;
}


} // namespace bm

#endif
