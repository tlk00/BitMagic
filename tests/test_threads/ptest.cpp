 /*
Copyright(c) 2002-2018 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)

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


//#define BMSSE2OPT
//#define BMSSE42OPT
//#define BMAVX2OPT
//#define BM_USE_EXPLICIT_TEMP
//#define BM_USE_GCC_BUILD

#define BMXORCOMP
#define BM_NONSTANDARD_EXTENTIONS

#include <stdio.h>
#include <stdlib.h>
#undef NDEBUG
#include <cassert>
#undef BM_ASSERT
#define BM_ASSERT assert
#include <time.h>
#include <math.h>
#include <string.h>

#include <iostream>
#include <iomanip>
#include <utility>
#include <memory>
#include <random>
#include <algorithm>
#include <stdarg.h>
#include <mutex>

#include <functional>
#include <atomic>
#include <charconv>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <future>
#include <iterator>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <bm.h>
#include <bmalgo.h>
#include <bmxor.h>
#include <bmaggregator.h>
#include <bmutil.h>
#include <bmserial.h>
#include <bmserial_profile.h>
#include <bmrandom.h>
#include <bmvmin.h>
#include <bmbmatrix.h>
#include <bmintervals.h>
#include <bmsparsevec.h>
#include <bmsparsevec_algo.h>
#include <bmsparsevec_serial.h>
#include <bmalgo_similarity.h>
#include <bmsparsevec_util.h>
#include <bmsparsevec_compr.h>
#include <bmsparsevec_float.h>
#include <bmsparsevec_float_serial.h>
#include <bmstrsparsevec.h>
#include <bmfio.h>
#include <bmtimer.h>
#include <bmtask.h>
#include <bmsparsevec_parallel.h>
#include <bmthreadpool.h>

// The shared index and round-trip checks use the full stress workload here.
static constexpr bool is_fast = false;
#include "../common/serialization_chunk_tests.h"
#include "../common/sparse_serial_chunk_tests.h"

using namespace bm;
using namespace std;

#include <limits.h>

// ----------------------------------------------------
// Globals
//

unsigned                                num_threads = 4;
bool                                    gather_only = false;
bool                                    pool_tests = false;
bool                                    bv_chunks = false;
bool                                    sv_chunks = false;
std::filesystem::path                   chunk_directory;
std::string                             chunk_pattern = "test_chunk_###.bm.tmp";

bm::chrono_taker<>::duration_map_type     timing_map;

// ----------------------------------------------------


typedef bm::bvector<> bvect;
typedef bvect::allocator_type  bv_allocator_type;

typedef std::vector<unsigned> ref_vect_type;

typedef bm::sparse_vector<unsigned, bvect > sparse_vector_u32;
typedef bm::sparse_vector<unsigned long long, bvect > sparse_vector_u64;
typedef bm::rsc_sparse_vector<unsigned, sparse_vector_u32> rsc_sparse_vector_u32;
typedef bm::rsc_sparse_vector<unsigned long long, sparse_vector_u64> rsc_sparse_vector_u64;


typedef
bm::thread_pool<bm::task_descr*, bm::spin_lock<bm::pad0_struct> > pool_spin_type;
typedef
bm::thread_pool<bm::task_descr*, std::mutex > pool_mutex_type;

namespace pool_test
{
using Batch = bm::task_batch<bv_allocator_type>;
constexpr auto timeout = std::chrono::seconds(5);

/** @internal One-shot rendezvous. The test owns both promises until the
    paused thread has resumed and joined. @ingroup bmtasks
*/
struct Gate
{
    std::promise<void> reached; ///< Signals arrival at the chosen event.
    std::promise<void> resume;  ///< Released by the controlling thread.

    /// Announce arrival and wait for the controller to release this thread.
    void pause();
    /// Wait for arrival. Fail the test if the expected event never occurs.
    void wait();
    /// Allow the paused thread to continue.
    void release() { resume.set_value(); }
};

void Gate::pause()
{
    reached.set_value();
    resume.get_future().wait();
}

void Gate::wait()
{
    const auto status = reached.get_future().wait_for(timeout);
    assert(status == std::future_status::ready);
}

/** @internal Pause the calling thread immediately after its next queue
    unlock. Other threads keep using the real lock. @ingroup bmtasks
*/
template<class Lock>
struct GatedLock
{
    Lock lock_; ///< Queue mutex or spin lock.
    inline static thread_local Gate* next = nullptr; ///< Borrowed until unlock.

    /// Acquire the underlying lock.
    void lock() { lock_.lock(); }
    /// Release the lock before signaling the optional one-shot gate.
    void unlock() noexcept;
};

template<class Lock>
void GatedLock<Lock>::unlock() noexcept
{
    lock_.unlock();
    if (Gate* gate = std::exchange(next, nullptr))
    {
        gate->pause();
    }
}

/** Run @p batch on @p pool with the requested final @p wait. Stop the pool
    and return false if the submitting thread gets stuck.
*/
template<class Pool>
bool RunWithTimeout(Pool& pool, Batch& batch, bool wait)
{
    auto caller = std::async(std::launch::async, [&]
    {
        bm::thread_pool_executor<Pool>::run(pool, batch, wait);
    });
    const bool ready = caller.wait_for(timeout) == std::future_status::ready;
    if (!ready)
    {
        pool.stop();
    }
    caller.get();
    return ready;
}

/** Check a middle and a final barrier in both submission modes, including
    growth of the batch from a barrier callback.
    Return false if a barrier waits for itself or any later task.
*/
template<class Pool>
bool CheckBarriers()
{
    for (bool wait : {true, false})
    {
        std::atomic<unsigned> sequence{0};
        Batch batch;
        auto& tasks = batch.get_task_vector();
        tasks.reserve(4);
        for (unsigned i = 0; i < 4; ++i)
        {
            tasks.emplace_back([&, i](void*)
            {
                const unsigned order = sequence.fetch_add(1);
                assert(order == i);
                if (i == 1 && wait)
                {
                    // Force relocation of the currently executing barrier.
                    tasks.reserve(tasks.capacity() + 1);
                    tasks.emplace_back([&sequence](void*)
                    {
                        const unsigned last = sequence.fetch_add(1);
                        assert(last == 4);
                        return 0;
                    });
                }
                return 0;
            });
        } // for i
        tasks[1].flags = bm::task_descr::barrier_any;
        tasks[3].flags = bm::task_descr::barrier_ok;
        Pool pool;
        pool.start(1);
        if (!RunWithTimeout(pool, batch, wait))
        {
            return false;
        }
        assert(sequence == (wait ? 5u : 4u));
        for (const auto& task : tasks)
        {
            assert(task.done.load() && !task.err_code);
        } // for task
    } // for wait
    return true;
}

/** Force the worker's failed pop, then enqueue a job and request a drain
    before it can observe the stop flag. Return true if the job ran once.
*/
template<class Lock>
bool CheckDrain()
{
    using Pool = bm::thread_pool<bm::task_descr*, GatedLock<Lock>>;
    Gate empty;
    std::atomic<unsigned> calls{0};
    Batch warmup, jobs;
    warmup.get_task_vector().emplace_back([&](void*)
    {
        GatedLock<Lock>::next = &empty;
        return 0;
    });
    jobs.get_task_vector().emplace_back([&](void*)
    {
        ++calls;
        return 0;
    });
    Pool pool;
    pool.start(1);
    bm::thread_pool_executor<Pool>::run(pool, warmup, false);
    empty.wait();
    bm::thread_pool_executor<Pool>::run(pool, jobs, false);
    pool.set_stop_mode(Pool::stop_when_done);
    empty.release();
    pool.join();
    try
    {
        bm::task_descr late([](void*) { return 0; });
        pool.get_job_queue().push(&late);
        return false;
    }
    catch (const std::logic_error&)
    {
        // A closed queue must reject further work.
    }
    return calls == 1 && jobs.get_task(0)->done.load() && pool.get_job_queue().empty();
}

/** Two external producers share one worker. Check a final wait or, when
    @p barrier is set, an explicit barrier. Return true if the first producer
    can finish while the second has both a running and a queued job.
*/
template<class Lock>
bool CheckProducers(bool barrier)
{
    using Pool = bm::thread_pool<bm::task_descr*, GatedLock<Lock>>;
    using Executor = bm::thread_pool_executor<Pool>;
    Gate submitted, running;
    Batch first, second;
    first.get_task_vector().emplace_back([](void*) { return 0; });
    if (barrier)
    {
        first.get_task_vector().emplace_back([](void*) { return 0; });
        first.get_task(1)->flags = bm::task_descr::barrier_any;
    }
    auto& tasks = second.get_task_vector();
    tasks.reserve(2);
    tasks.emplace_back([&](void*)
    {
        running.pause();
        return 0;
    });
    tasks.emplace_back([](void*) { return 0; });
    Pool pool;
    pool.start(1);
    auto caller = std::async(std::launch::async, [&]
    {
        GatedLock<Lock>::next = &submitted;
        Executor::run(pool, first, !barrier);
    });
    submitted.wait(); // first job enqueued, producer has not started waiting
    Executor::run(pool, second, false);
    running.wait();
    assert(first.get_task(0)->done.load() && !pool.get_job_queue().empty());
    submitted.release();
    const bool independent = caller.wait_for(timeout) == std::future_status::ready;
    running.release();
    if (!independent)
    {
        pool.stop();
        caller.get();
        return false;
    }
    caller.get();
    pool.set_stop_mode(Pool::stop_when_done);
    pool.join();
    assert(tasks[0].done.load() && tasks[1].done.load());
    return first.get_task(first.size() - 1)->done.load();
}

/** Return true if a worker can enqueue asynchronous work on its own pool
    and both forms of nested synchronous submission fail before enqueueing.
*/
template<class Pool>
bool CheckNested()
{
    using Executor = bm::thread_pool_executor<Pool>;
    Batch parent, nested, child;
    auto& tasks = nested.get_task_vector();
    tasks.emplace_back([](void*) { return 0; });
    tasks.emplace_back([](void*) { return 0; });
    child.get_task_vector().emplace_back([](void*) { return 0; });
    Pool pool;
    parent.get_task_vector().emplace_back([&](void*)
    {
        for (bool wait : {true, false})
        {
            if (!wait)
            {
                tasks[1].flags = bm::task_descr::barrier_any;
            }
            try
            {
                Executor::run(pool, nested, wait);
                return 1;
            }
            catch (const std::logic_error&)
            {
                // Both an explicit wait and a barrier would block this worker.
            }
        } // for wait
        Executor::run(pool, child, false);
        try
        {
            Executor::wait_for_batch_done(pool, child, 0, 0);
            return 1;
        }
        catch (const std::logic_error&)
        {
            return 0;
        }
    });
    pool.start(1);
    if (!RunWithTimeout(pool, parent, true))
    {
        return false;
    }
    pool.set_stop_mode(Pool::stop_when_done);
    pool.join();
    return !parent.get_task(0)->err_code && child.get_task(0)->done.load() &&
           !tasks[0].done.load() && !tasks[1].done.load();
}

/** @internal Private control-flow signal used by the worker tests.
    @ingroup bmtasks
*/
struct StopSearch {};

/** Return true if a standard exception fails just its task and the same
    worker can run a callback that handles its own control-flow signal.
*/
template<class Pool>
bool CheckExceptions()
{
    Batch batch;
    auto& tasks = batch.get_task_vector();
    tasks.emplace_back([](void*) -> int
    {
        throw std::runtime_error("Injected task error");
    });
    tasks.emplace_back([](void*)
    {
        try
        {
            throw StopSearch{};
        }
        catch (const StopSearch&)
        {
            return 0;
        }
    });
    Pool pool;
    pool.start(1);
    bm::thread_pool_executor<Pool>::run(pool, batch, true);
    return tasks[0].done.load() && tasks[0].err_code == -1 &&
           tasks[1].done.load() && tasks[1].err_code == 0;
}

/** Run in a dedicated test process. Only termination from the worker's
    uncaught StopSearch succeeds. Return failure if the pool absorbs it.
*/
template<class Pool>
int CheckFailFast()
{
    Batch batch;
    batch.get_task_vector().emplace_back([](void*) -> int
    {
        std::set_terminate([]()
        {
            // Reject unrelated termination, including a different exception.
            std::set_terminate([]() { std::_Exit(EXIT_FAILURE); });
            try
            {
                throw;
            }
            catch (const StopSearch&)
            {
                std::_Exit(EXIT_SUCCESS);
            }
        });
        throw StopSearch{};
    });
    Pool pool;
    pool.start(1);
    bm::thread_pool_executor<Pool>::run(pool, batch, true);
    return EXIT_FAILURE;
}

/** Run the pool regressions for lock type @p label. Report each outcome
    independently and return true only if all scenarios completed correctly.
*/
template<class Lock>
bool Run(const char* label)
{
    using Pool = bm::thread_pool<bm::task_descr*, Lock>;
    auto report = [&](const char* name, bool ok)
    {
        std::cout << "Pool (" << label << ") " << name
                  << (ok ? " passed" : " FAILED") << std::endl;
        return ok;
    };
    bool ok = report("graceful shutdown", CheckDrain<Lock>());
    ok &= report("independent producers", CheckProducers<Lock>(false));
    ok &= report("independent barriers", CheckProducers<Lock>(true));
    ok &= report("barriers", CheckBarriers<Pool>());
    ok &= report("nested submissions", CheckNested<Pool>());
    ok &= report("task exceptions", CheckExceptions<Pool>());
    return ok;
}
} // namespace pool_test



static
void TestSimpleQueue()
{
    cout << " ----------------------------- TestSimpleQueue()" << endl;

    typedef bm::simple_queue<unsigned, bvect::allocator_type, true> squeue_u32;

    {
        squeue_u32 sq;
        squeue_u32::value_type val;

        assert(sq.empty());
        assert(sq.size()==0);

        bool b = sq.try_push(0);
        assert(!b);
        b = sq.try_pop(val);
        assert(!b);
    }

    {
        squeue_u32 sq;
        squeue_u32::value_type val;

        sq.reserve(1);
        bool b;
        b = sq.try_push(0);
        assert(b);
        auto v = sq.front();
        assert(v == 0);
        assert(!sq.empty());
        b = sq.try_push(1);
        assert(b);
        b = sq.try_push(2);
        assert(!b);
        sq.push(2); // try again with resize
        auto sz = sq.size();
        assert(sz == 3);

        for (unsigned i = 0; i < 3; ++i)
        {
            b = sq.try_pop(val);
            assert(b);
            assert(val == i);
        } // for
        sz = sq.size();
        assert(sz == 0);
        b = sq.try_pop(val);
        assert(!b);
        assert(sq.empty());

        b = sq.try_push(0);
        assert(b);
        b = sq.try_pop(val);
        assert(b);
        assert(val == 0);
    }

    cout << " ----------------------------- TestSimpleQueue() OK" << endl;
}

static
void TestTaskDescr()
{
    cout << " ----------------------------- TestTaskDescr()" << endl;

    {
        task_descr td;
    }
    {
        std::function<int(void*)> f1([](void*)
        {
            return 10;
        });
    }

    {
        task_descr td([](void*) { return 2; }, nullptr);
        int ret = td.func(td.argp);
        assert(ret == 2);
    }

    {
        task_descr td;
        td.init([](void*) { return 3; }, nullptr);
        td.run();
        assert(td.done == 1);
        assert(td.err_code == 3);
    }

    {
        typedef bm::task_batch<bv_allocator_type> task_batch_type;
        task_batch_type tb;
        std::function<int(void*)> f1([](void*) { return 110; });
        tb.add(f1, nullptr);
        assert(tb.size() == 1);
        int ret = tb.get_task(0)->run();
        assert(ret == 110);
    }

    cout << " ----------------------------- TestTaskDescr() OK" << endl;
}



static
void Check_SimModel(const bm::xor_sim_model<bvect>& sim1,
                    const bm::xor_sim_model<bvect>& sim2)
{
    bool eq = sim1.bv_blocks.equal(sim2.bv_blocks);
    if (!eq)
    {
        cerr << "Sim model Blocks vectors does not match! (BV)" << std::endl;
        assert(0); exit(1);
    }
    eq = sim1.matr.equal(sim2.matr);
    if (!eq)
    {
        cerr << "Sim model Blocks vectors does not match! (Matr)" << std::endl;
        std::this_thread::sleep_for (std::chrono::seconds(1));
        eq = sim1.matr.equal(sim2.matr);
        if (eq)
        {
            cerr << "Race!" << endl;
        }

        auto cols = sim1.matr.cols();
        auto rows = sim1.matr.rows();
        for (unsigned i = 0; i < rows; ++i)
        {
            for (unsigned j = i+1; j < cols; ++j)
            {
                auto v1 = sim1.matr.get(i,j);
                auto v2 = sim2.matr.get(i, j);
                if (!(v1 == v2))
                {
                    std::cerr << " Mismatch at: " << i << ":" << j << endl;
                    if (v1.chain_size != v2.chain_size)
                        cerr << "Chain size mismatch" << endl;
                    std::cerr << "chains=" << v1.chain_size << " " << v2.chain_size << endl;

                    if (v1.nb != v2.nb)
                        std::cerr << "NB mismatch!" << endl;
                    if (v1.match != v2.match)
                        std::cerr << "XOR match type  mismatch!" << endl;
                    cerr << "Match type = " << v1.match << endl;

                    auto chain_size = v1.chain_size;
                    assert(chain_size < 64);
                    for (unsigned k = 0; k < chain_size; ++k)
                        if (v1.ref_idx[k] != v2.ref_idx[k])
                            std::cerr << "refs " << v1.ref_idx[k] << " " << v2.ref_idx[k] << " ";
                    std::cerr << endl;
                    for (unsigned k = 0; k < chain_size; ++k)
                        if (v1.xor_d64[k] != v2.xor_d64[k])
                            std::cerr << "D64 " << v1.xor_d64[k] << " " << v2.xor_d64[k];
                    std::cerr << endl;

                }
            } // j
        } // i

        assert(0); exit(1);
    }
}

static
void generate_df_svu32_set(sparse_vector_u32& sv1i, 
                           sparse_vector_u32& sv2i, 
                           sparse_vector_u32& sv3i, 
                           sparse_vector_u32& sv4i,
                           bvect::size_type size_max)
{
    auto bi1(sv1i.get_back_inserter());
    auto bi2(sv2i.get_back_inserter());
    auto bi3(sv3i.get_back_inserter());
    auto bi4(sv4i.get_back_inserter());

    for (bvect::size_type i = 0; i < size_max; i += 2)
    {
        bi1 = 4 + 8 + 16 + 32 + 64 + 128 + 512 + 1024 + 2048;
        bi1 = 0;
        bi2 = 2 + 8;
        bi2 = 0;
        bi3 = 1 + 0;
        bi3.add_null();
        bi4 = (bvect::size_type)rand() % 256000;
        bi4.add_null();

    } // for

    bi1.flush();
    bi2.flush();
    bi3.flush();
    bi4.flush();

}


/** Exercise automatic width planning at both group-height cutoffs. */
static void TestAutomaticXorPlan()
{
    using planner_type = bm::compute_sim_matrix_plan_builder<bvect>;
    planner_type planner;
    bm::bv_ref_vector<bvect> refs;
    bvect planes[11];
    bm::serializer<bvect> serializer;
    serializer.set_compression_level(8);
    bm::xor_sim_params params;
    bm::xor_sim_model<bvect> model, control;
    pool_mutex_type pool;
    pool.start(num_threads);
    bm::thread_pool_executor<pool_mutex_type> executor;
    for (unsigned height = 0; height <= 11; ++height)
    {
        if (height)
        {
            auto& plane = planes[height - 1];
            // The first superblock occupies all four quarters, the second only one.
            for (unsigned nb : {0u, 64u, 128u, 192u, 256u})
            {
                plane.set(nb * bm::gap_max_bits + height);
            } // for nb
            refs.add(&plane, height - 1);
        }
        planner_type::task_batch batch;
        planner.build_plan_auto(batch, model, refs, params, &serializer);
        if (!height)
        {
            assert(batch.size() == 0);
            continue;
        }
        // Independent expectations at heights 1..11, including 5/6 and 10/11.
        const unsigned widths[] = {256, 256, 256, 256, 256, 128, 128, 128, 128, 128, 64};
        const unsigned jobs[] = {2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 5};
        assert(planner.automatic_task_width(refs.size()) == widths[height - 1]);
        assert(batch.size() == jobs[height - 1]);
        executor.run(pool, batch, true);
        serializer.compute_sim_model(control, refs, params);
        Check_SimModel(control, model);
        assert(model.gather.is_init() && model.four_candidates);
    } // for height
    pool.set_stop_mode(pool_mutex_type::stop_when_done);
    pool.join();
    cout << "Automatic XOR widths and model parity OK" << endl;
}

/** Exercise L8 gather on a sparse vector with known per-wave donors.
    @param label Fixture and pool name for the opcode report.
    @param distant Use depth 16 beyond empty slots, mixed polarity, and the
        optional runner-up policy. The other fixture rotates three donors.
    @param width Maximum block coordinates per job.
    @param expected_tasks Expected number of nonempty ranges.
*/
template<class Pool>
static void TestParallelSV_SerialGather(const char* label, bool distant, unsigned width,
                                        unsigned expected_tasks)
{
    sparse_vector_u32 sv;
    constexpr unsigned blocks = 4;
    std::mt19937 random(distant ? 1129 : 2027);
    auto donor = [distant](unsigned wave, unsigned block)
    {
        if (distant && block == 1 && wave < 2)
        {
            return 3u; // GAP donor with a transition every 256 bits
        }
        return distant ? ((wave + block) % 2 ? 16u : 2u)
                       : 1u + (wave + block) % 3;
    };
    auto inverted = [distant](unsigned wave)
    {
        return distant ? wave % 3 == 0 : wave % 4 == 0;
    };
    {
        const unsigned distant_coords[blocks] = {63, 64, 255, 256};
        for (unsigned nb = 0; nb < blocks; ++nb)
        {
            if (distant)
            {
                sv.resize(distant_coords[nb] * bm::gap_max_bits);
            }
            auto out = sv.get_back_inserter();
            for (unsigned bit = 0; bit < bm::gap_max_bits; ++bit)
            {
                const unsigned wave = bit / 1024;
                unsigned planes = random() & (distant ? 0x1fffeu : 0xeu);
                if (distant && nb)
                {
                    // Retain the original depth of row 16 after the holes.
                    planes &= (1u << 16) | (1u << 2);
                    if (nb == 1 && (bit & 256))
                    {
                        planes |= 1u << 3;
                    }
                    if (nb == 2)
                    {
                        planes |= 1u << 4; // Full reference slot.
                    }
                }
                const unsigned noise = (bit % 1024 == (37 * wave + nb) % 1024);
                const unsigned target = ((planes >> donor(wave, nb)) & 1) ^ inverted(wave) ^ noise;
                out = planes | (distant && wave == 63 ? 0u : target);
            } // for bit
            out.flush();
        } // for nb
    }
    sv.optimize();
    using serializer_type = bm::sparse_vector_serializer<sparse_vector_u32>;
    serializer_type serializer;
    serializer.set_compression_level(8);
    auto& bv_serializer = serializer.get_bv_serializer();
    bv_serializer.set_xor_gather_runner_up(distant);
    serializer_type::bv_ref_vector_type refs;
    refs.add_vectors(sv.get_bmatrix());
    serializer.set_xor_ref(&refs);
    bm::xor_sim_params params;
    if (distant)
    {
        // Gather must compete even without an admitted classic XOR recipe.
        params.max_lookup_depth = 0;
    }
    serializer_type::xor_sim_model_type control, model;
    serializer.compute_sim_model(control, refs, params);
    assert(control.four_candidates && !control.gather.is_init());
    serializer.set_sim_model(&control);
    bm::sparse_vector_serial_layout<sparse_vector_u32> baseline, parallel;
    serializer.serialize(sv, baseline);

    bm::compute_sim_matrix_plan_builder<bvect> builder;
    bm::compute_sim_matrix_plan_builder<bvect>::task_batch batch;
    builder.build_plan(batch, model, refs, params, &bv_serializer, width);
    assert(batch.size() == expected_tasks);
    Pool pool;
    pool.start(num_threads);
    bm::thread_pool_executor<Pool> exec;
    exec.run(pool, batch, true);
    pool.set_stop_mode(Pool::stop_when_done);
    pool.join();
    assert(model.four_candidates && model.gather.cols() == blocks);
    assert(model.runners.is_init() == distant);
    Check_SimModel(control, model);
    for (unsigned k = 0; k < 3; ++k)
    {
        assert(model.alternatives[k].equal(control.alternatives[k]));
    } // for k
    if (distant)
    {
        assert(!model.bv_blocks.test(65) && model.bv_blocks.test(256));
        const auto* gap = refs.get_bv(3)->get_blocks_manager().get_block(0, 64);
        assert(BM_IS_GAP(gap));
        assert(IS_FULL_BLOCK(refs.get_bv(4)->get_blocks_manager().get_block(0, 255)));
    }
    for (unsigned nb = 0; nb < blocks; ++nb)
    {
        const auto& recipe = model.gather.row(0)[nb];
        assert(recipe.mask == (~bm::id64_t(0) >> unsigned(distant)));
        if (distant)
        {
            assert(model.matr.get(0, nb).match == bm::e_no_xor_match);
        }
        for (unsigned wave = 0; wave < 64 - unsigned(distant); ++wave)
        {
            assert(recipe.slot(wave) + 1 == donor(wave, nb));
            assert(((recipe.dense >> wave) & 1) == inverted(wave));
        } // for wave
    } // for nb
    serializer.set_sim_model(&model);
    serializer.serialize(sv, parallel);
    assert(parallel.size() == baseline.size());
    assert(!std::memcmp(parallel.buf(), baseline.buf(), parallel.size()));
    const auto original = bm::profile_sparse_vector<sparse_vector_u32>(baseline.buf(), baseline.size());
    size_t plane_bytes = 0;
    bool saw_digest = false, saw_target = false;
    bm::serialization_opcode_profile target;
    const auto planned = bm::profile_sparse_vector<sparse_vector_u32>(parallel.buf(), parallel.size(),
        [&](auto row, size_t offset, const bm::serialization_opcode_profile& part)
        {
            assert(!saw_digest && part.reconciles() && part.blobs == 1);
            plane_bytes += part.bytes;
            if (row)
            {
                assert(parallel.buf() + offset == parallel.get_plane(*row));
                assert(part.bytes == parallel.get_plane_size(*row));
                if (*row == 0)
                {
                    target = part;
                    saw_target = true;
                }
            }
            else
            {
                saw_digest = true;
            }
        });
    assert(saw_target && saw_digest && plane_bytes + planned.container_bytes == parallel.size());
    assert(original.reconciles() && planned.reconciles());
    for (unsigned op = 0; op < 256; ++op)
    {
        assert(original.opcode[op].count == planned.opcode[op].count);
        assert(original.opcode[op].bytes == planned.opcode[op].bytes);
    } // for op

    // Inspect plane zero specifically: each emitted gather must belong to a
    // target whose wave-to-reference choices were checked above.
    const auto legacy = target.opcode[bm::set_block_xor_gather].count;
    const auto shared = target.opcode[bm::set_block_xor_parallel_gather].count;
    assert(target.reconciles() && legacy + shared == blocks);

    sparse_vector_u32 restored;
    bm::sparse_vector_deserializer<sparse_vector_u32> reader;
    reader.deserialize_structure(restored, parallel.buf());
    serializer_type::bv_ref_vector_type decode_refs;
    decode_refs.add_vectors(restored.get_bmatrix());
    reader.set_xor_ref(&decode_refs);
    reader.deserialize(restored, parallel.buf(), false);
    assert(restored.equal(sv));

    // Reusing the model for an inline build must invalidate all gather rows.
    serializer.compute_sim_model(model, refs, params);
    assert(!model.gather.is_init() && !model.runners.is_init());
    cout << label << " width=" << width << " jobs=" << batch.size() << " target plane: opcode 100=" << legacy
         << " opcode 102=" << shared << " bytes=" << parallel.size() << endl;
}


template<typename PoolType>
void TestParallelSV_Serial(const char* test_label,
                           bool        check_sim,
                           bool        serialize,
                           bool        deserialize)
{
    cout << " ----------------------------- TestParallelSV_Serial() - "
         << test_label << endl;
    {
        bm::sparse_vector_serializer<sparse_vector_u32> sv_serializer;
        bm::sparse_vector_deserializer<sparse_vector_u32> sv_deserial;

        sparse_vector_u32 sv1i, sv2i, sv3i(bm::use_null), sv4i(bm::use_null);
        sparse_vector_u32 sv1o, sv2o, sv3o(bm::use_null), sv4o(bm::use_null);

        bm::sparse_vector_serial_layout<sparse_vector_u32> sv_lay1, sv_lay2, sv_lay3, sv_lay4;

        typedef PoolType pool_type;

        {
        cout << "Sample set generation..." << flush;

        const bvect::size_type idmax = 50000000;
        generate_df_svu32_set(sv1i, sv2i, sv3i, sv4i, idmax);

        cout << "Ok" << endl;
        }

        bm::xor_sim_params       xor_search_params;

        pool_type tpool;  // our thread pool here (no threads created yet)
        tpool.start(num_threads); // start the threads

        bm::serializer<bvect>::xor_sim_model_type sim_model_c;
        bool control_ready(false);

        bm::chrono_taker tt1(cout, test_label, 1, &timing_map);

        for (unsigned pass = 0; pass < 2; ++pass)
        {
            bm::sparse_vector_serializer<sparse_vector_u32>::bv_ref_vector_type bv_ref;
            // add references in reverse(!) order
            bv_ref.add_vectors(sv4i.get_bmatrix());
            bv_ref.add_vectors(sv3i.get_bmatrix());
            bv_ref.add_vectors(sv2i.get_bmatrix());
            bv_ref.add_vectors(sv1i.get_bmatrix());

            sv_serializer.set_xor_ref(&bv_ref);
            assert(sv_serializer.is_xor_ref());

            bm::sparse_vector_serializer<sparse_vector_u32>::xor_sim_model_type sim_model;

            if (check_sim && !control_ready)
            {
                sv_serializer.compute_sim_model(sim_model_c, bv_ref, xor_search_params);
                control_ready = true; // to avoid double re-calc
            }


            {
                bm::compute_sim_matrix_plan_builder<bvect> pbuilder;
                bm::compute_sim_matrix_plan_builder<bvect>::task_batch tbatch;

                // Check both batch widths on the dense 50M-element fixture.
                if (check_sim && pass)
                {
                    pbuilder.build_plan(tbatch, sim_model, bv_ref, xor_search_params,
                                        nullptr, bm::set_sub_array_size);
                    assert(tbatch.size() == (sv1i.size() - 1) / bm::set_sub_total_bits + 1);
                }
                else
                {
                    pbuilder.build_plan(tbatch, sim_model, bv_ref, xor_search_params);
                    assert(tbatch.size() == (sv1i.size() - 1) / (64u * bm::gap_max_bits) + 1);
                }

                {
                    bm::thread_pool_executor<pool_type> exec;
                    exec.run(tpool, tbatch, true);
                }

                if (check_sim)
                {
                    assert(control_ready);
                    Check_SimModel(sim_model_c, sim_model);
                    cout << "XOR model check - OK." << endl;
                }
            }

            if (serialize)
            {
                sv_serializer.set_sim_model(&sim_model);

                sv_serializer.serialize(sv1i, sv_lay1);
                {
                    const bvect::size_type* cstat = sv_serializer.get_bv_serializer().get_compression_stat();
                    assert(cstat[bm::set_block_ref_eq]>0);
                }

                sv_serializer.serialize(sv2i, sv_lay2);
                {
                    const bvect::size_type* cstat = sv_serializer.get_bv_serializer().get_compression_stat();
                    assert(cstat[bm::set_block_ref_eq]>=1 || cstat[bm::set_block_xor_ref32] >= 1);
                }

                sv_serializer.serialize(sv3i, sv_lay3);
                {
                    const bvect::size_type* cstat = sv_serializer.get_bv_serializer().get_compression_stat();
                    assert(cstat[bm::set_block_ref_eq]>=1 || cstat[bm::set_block_xor_ref32] >= 1);
                }

                sv_serializer.serialize(sv4i, sv_lay4);
                {
                    //const bvect::size_type* cstat = sv_serializer.get_bv_serializer().get_compression_stat();
                }
            }

            sim_model.bv_blocks.clear(true);

            // ----------

            if (deserialize)
            {
                bm::sparse_vector_deserializer<sparse_vector_u32>::bv_ref_vector_type bv_ref_d;

                const unsigned char* buf = sv_lay1.buf();
                auto sz2 = sv_lay1.size();
                assert(sz2); (void)sz2;

                sv_deserial.deserialize_structure(sv1o, sv_lay1.buf());
                sv_deserial.deserialize_structure(sv2o, sv_lay2.buf());
                sv_deserial.deserialize_structure(sv3o, sv_lay3.buf());
                sv_deserial.deserialize_structure(sv4o, sv_lay4.buf());

                bv_ref_d.add_vectors(sv4o.get_bmatrix());
                bv_ref_d.add_vectors(sv3o.get_bmatrix());
                bv_ref_d.add_vectors(sv2o.get_bmatrix());
                bv_ref_d.add_vectors(sv1o.get_bmatrix());

                sv_deserial.set_xor_ref(&bv_ref_d);

                sv_deserial.deserialize(sv1o, buf, false);
                bool eq = sv1i.equal(sv1o);
                assert(eq);

                buf = sv_lay2.buf();
                sz2 = sv_lay2.size();

                sv_deserial.deserialize(sv2o, buf, false);
                eq = sv2i.equal(sv2o);
                assert(eq);

                buf = sv_lay3.buf();
                sz2 = sv_lay3.size();

                sv_deserial.deserialize(sv3o, buf, false);
                eq = sv3i.equal(sv3o);
                assert(eq);

                buf = sv_lay4.buf();

                sv_deserial.deserialize(sv4o, buf, false);
                eq = sv4i.equal(sv4o);
                assert(eq);
                sv_deserial.set_xor_ref(0); // unset
            }

            if (pass == 0)
            {
                cout << " sparse vector optimization... " << flush;

                bm::optimize_plan_builder<sparse_vector_u32, std::mutex> op_builder;
                bm::optimize_plan_builder<sparse_vector_u32, std::mutex>::task_batch opt_batch;


                op_builder.build_plan(opt_batch, sv1i);
                auto bsize = opt_batch.size();
                assert(bsize > 0);

                op_builder.build_plan(opt_batch, sv2i);
                assert(bsize < opt_batch.size());
                bsize = opt_batch.size();

                op_builder.build_plan(opt_batch, sv3i);
                assert(bsize < opt_batch.size());
                bsize = opt_batch.size();

                op_builder.build_plan(opt_batch, sv4i);
                assert(bsize < opt_batch.size());

                // run the plan
                {
                    bm::thread_pool_executor<pool_type> exec;
                    exec.run(tpool, opt_batch, true);
                }

                cout << "OK" << endl;

            }

        } // for pass

        tpool.set_stop_mode(pool_type::stop_when_done);
        tpool.join();
    }

    cout << " ----------------------------- TestParallelSV_Serial() OK" << endl;
}

template<typename PoolType>
void TestParallelSV_Optimize(const char* test_label)
{
    cout << " ----------------------------- TestParallelSV_Optimize() - "
         << test_label << endl;
    {
        sparse_vector_u32 sv1i, sv2i, sv3i(bm::use_null), sv4i(bm::use_null);

        typedef PoolType pool_type;

        {
            cout << " Sample set generation..." << flush;

            const bvect::size_type idmax = 100000000;
            generate_df_svu32_set(sv1i, sv2i, sv3i, sv4i, idmax);

            cout << "Ok" << endl;
        }

        sparse_vector_u32 sv1c(sv1i), sv2c(sv2i), sv3c(sv3i), sv4c(sv4i); // control copy
        sparse_vector_u32::statistics st1, st2, st3, st4;
        sparse_vector_u32::statistics st1c, st2c, st3c, st4c;

        {
            cout << " compute controls... " << flush;

            BM_DECLARE_TEMP_BLOCK(tb)

            std::string l(" (non-parallel)");
            bm::chrono_taker tt1(cout, test_label + l, 1, &timing_map);

            sv1c.optimize(tb, sparse_vector_u32::bvector_type::opt_compress, &st1c);
            sv2c.optimize(tb, sparse_vector_u32::bvector_type::opt_compress, &st2c);
            sv3c.optimize(tb, sparse_vector_u32::bvector_type::opt_compress, &st3c);
            sv4c.optimize(tb, sparse_vector_u32::bvector_type::opt_compress, &st4c);
            cout << "OK" << endl;
        }

        pool_type tpool;  // our thread pool here (no threads created yet)
        tpool.start(num_threads); // start the threads

        {
            bm::chrono_taker tt1(cout, test_label, 1, &timing_map);

            cout << " sparse vector optimization... " << flush;

            bm::optimize_plan_builder<sparse_vector_u32, std::mutex> op_builder;
            bm::optimize_plan_builder<sparse_vector_u32, std::mutex>::task_batch opt_batch;


            op_builder.build_plan(opt_batch, sv1i, sparse_vector_u32::bvector_type::opt_compress, &st1);
            auto bsize = opt_batch.size();
            assert(bsize > 0);

            op_builder.build_plan(opt_batch, sv2i, sparse_vector_u32::bvector_type::opt_compress, &st2);
            assert(bsize < opt_batch.size());
            bsize = opt_batch.size();

            op_builder.build_plan(opt_batch, sv3i, sparse_vector_u32::bvector_type::opt_compress, &st3);
            assert(bsize < opt_batch.size());
            bsize = opt_batch.size();

            op_builder.build_plan(opt_batch, sv4i, sparse_vector_u32::bvector_type::opt_compress, &st4);
            assert(bsize < opt_batch.size());

            // run the plan
            {
                bm::thread_pool_executor<pool_type> exec;
                exec.run(tpool, opt_batch, true);
            }

            assert(st1.gap_blocks == st1c.gap_blocks);
            assert(st1.bit_blocks == st1c.bit_blocks);
            assert(st2.gap_blocks == st2c.gap_blocks);
            assert(st2.bit_blocks == st2c.bit_blocks);
            assert(st3.gap_blocks == st3c.gap_blocks);
            assert(st3.bit_blocks == st3c.bit_blocks);
            assert(st4.gap_blocks == st4c.gap_blocks);
            assert(st4.bit_blocks == st4c.bit_blocks);

            cout << "OK" << endl;
        }

        tpool.set_stop_mode(pool_type::stop_when_done);
        tpool.join();
    }
    cout << " ----------------------------- TestParallelSV_Optimize() OK" << endl;
}

namespace chunk_test
{
namespace fs = std::filesystem;
using RSC = rsc_sparse_vector_u32;
using Plan = bm::sv_serialization_plan<RSC>;
using Buffer = Plan::buffer_type;
using Chunk = bm::sv_serialization_chunk;

/** Submit @p batch to the running @p pool and wait for completion.
    If submission itself fails, drain any already queued pointers before
    unwinding the caller's batch and its borrowed inputs.
*/
template<class Pool>
void Execute(Pool& pool, bm::task_batch_base& batch)
{
    try
    {
        bm::thread_pool_executor<Pool>::run(pool, batch, true);
    }
    catch (const std::exception&)
    {
        pool.set_stop_mode(Pool::stop_when_done);
        pool.join();
        throw;
    }
}

/** Submit a batch in reverse order without moving any task or result. */
class ReverseBatch : public bm::task_batch_base
{
public:
    /// Borrow @p batch until all the submitted tasks have completed.
    explicit ReverseBatch(bm::task_batch_base& batch) : batch_(batch) {}
    /// Return the number of tasks in the original batch.
    size_type size() const override { return batch_.size(); }
    /// Return the descriptor at reverse index @p i.
    bm::task_descr* get_task(size_type i) override
        { return batch_.get_task(size() - 1 - i); }
private:
    bm::task_batch_base& batch_; ///< Original batch in assembly order.
};

/** Compare ordinary and indexed reads of the inclusive range [@p from, @p to]
    in the assembled @p blob with the original @p source. The borrowed @p index
    must have been built from this blob.
*/
void CheckBitVectorRange(const bvect& source, const unsigned char* blob,
                         const bm::deserialization_index<bvect>& index,
                         bvect::size_type from, bvect::size_type to)
{
    bvect expected, actual;
    expected.copy_range(source, from, to);
    bm::operation_deserializer<bvect> op;
    op.deserialize_range(actual, blob, from, to);
    assert(actual == expected);

    // The indexed decoder uses the requested blocks to seek to a bookmark.
    bvect digest, indexed;
    digest.set_range(from >> bm::set_block_shift, to >> bm::set_block_shift);
    bm::deserializer<bvect, bm::decoder> reader;
    reader.set_deserialization_index_use(&index);
    reader.set_block_digest_vector_use(&digest);
    reader.set_range(from, to);
    assert(reader.deserialize(indexed, blob) == index.serialized_size());
    indexed.keep_range(from, to);
    assert(indexed == expected);
}

/** Require a usable forward jump in the data @p chunk. Check each jump
    in @p index against the plane-relative byte interval [@p begin, @p end)
    and call @p visit with the first bit of each target block.
*/
template<class Visitor>
void CheckChunkBookmarks(const bm::deserialization_index<bvect>& index,
                         const bm::bv_serialization_chunk& chunk,
                         size_t begin, size_t end, Visitor visit)
{
    using Block = bvect::block_idx_type;
    const Block first = Block(chunk.sb_from) * bm::set_sub_array_size;
    Block limit = first + bm::set_sub_array_size - 1;
    Block start, target, marker;
    size_t target_pos, marker_pos;
    unsigned jumps = 0;
    // Search backwards. The nearest target may belong to an earlier chunk.
    while (index.find_bookmark_target(limit, start, target, target_pos) &&
           target >= first)
    {
        assert(first <= start && start < target && target <= limit);
        assert(index.find_bookmark(start, marker, marker_pos) && marker == start);
        assert(begin <= marker_pos && marker_pos < target_pos && target_pos < end);
        visit(bvect::size_type(target) * bm::gap_max_bits);
        ++jumps;
        limit = target - 1;
    } // while target
    assert(jumps);
}

/** Submit a bit-vector plan to the running @p pool and check ordered assembly.
    When @p dense is true, require intra-chunk bookmarks at every tested level.
*/
template<class Pool>
void CheckBitVector(Pool& pool, bool dense)
{
    using Writer = bm::serializer<bvect>;
    using Part = bm::bv_serialization_chunk;
    using Kind = Part::chunk_type;
    constexpr bvect::size_type span = bm::set_sub_total_bits;
    const bvect::size_type base = sizeof(bvect::size_type) == 8 ?
        bvect::size_type(1ull << 32) : 0;

    // Three data chunks separated by three FULL groups and three ZERO groups.
    bvect source;
    source.resize(base + 8 * span + 10 * bm::gap_max_bits);
    source.set_range(base + span - 17, base + 4 * span + 17);
    // Populate enough bits to exceed the sparse group limit of 65535,
    // leaving several ordinary blocks in which to place forward jumps.
    const unsigned samples = dense ? 2 * bm::gap_max_bits : 8192;
    if (dense)
    {
        source.set(base + 5 * span - 11); // last block before the ZERO run
    }
    std::mt19937 random(2026);
    for (unsigned group : {0u, 4u, 8u})
    {
        for (unsigned i = 0; i < samples; ++i)
        {
            auto offset = unsigned(random() % (9 * bm::gap_max_bits));
            source.set(base + group * span + offset);
        } // for i
    } // for group
    source.optimize();
    bm::bv_serialization_planner<bvect> planner(source);
    std::vector<Part> chunks;
    planner.build_plan(std::back_inserter(chunks));
    const size_t first = base ? 1 : 0;
    assert(chunks.size() == first + 5);
    assert(chunks[first].type == Kind::superblock);
    assert(chunks[first + 1].type == Kind::full_run && chunks[first + 1].sb_count == 3);
    assert(chunks[first + 2].type == Kind::superblock);
    assert(chunks[first + 3].type == Kind::zero_run && chunks[first + 3].sb_count == 3);
    assert(chunks[first + 4].type == Kind::superblock);

    Writer settings;
    std::vector<Writer::buffer> parts(chunks.size());
    for (unsigned level : {6u, 8u, 10u})
    {
        settings.set_compression_level(level);
        settings.set_bookmarks(dense || level == 6, 4);
        const auto expected = serialization_chunk_test::Concatenate(source, settings);
        bm::task_batch<bv_allocator_type> batch;
        auto& tasks = batch.get_task_vector();
        tasks.reserve(chunks.size());
        for (size_t i = 0; i < chunks.size(); ++i)
        {
            tasks.emplace_back([&, i](void*)
            {
                thread_local Writer worker;
                worker.copy_settings_from(settings);
                worker.set_chunk(chunks[i]);
                worker.serialize(source, parts[i]);
                worker.unset_chunk();
                return 0;
            });
        } // for i
        if (level == 8)
        {
            ReverseBatch reverse(batch);
            Execute(pool, reverse);
        }
        else
        {
            Execute(pool, batch);
        }
        std::vector<unsigned char> blob;
        blob.reserve(expected.size());
        for (size_t i = 0; i < parts.size(); ++i)
        {
            assert(tasks[i].done.load(std::memory_order_acquire) && !tasks[i].err_code);
            const auto& part = parts[i];
            assert(part.size() && part.size() <= chunks[i].max_serialize_mem);
            blob.insert(blob.end(), part.data(), part.data() + part.size());
        } // for i
        assert(blob == expected);
        bvect restored;
        restored.resize(0);
        assert(bm::deserialize(restored, blob.data()) == blob.size());
        assert(restored.size() == source.size() && restored == source);

        // Verify the assembled index and read across every planned boundary.
        bm::deserialization_index<bvect> index;
        bm::deserializer<bvect, bm::decoder> reader;
        bvect dry, mask, digest, gathered;
        reader.set_deserialization_index_construct(&index);
        assert(reader.deserialize(dry, blob.data()) == blob.size());
        reader.unset_deserialization_index();
        size_t offset = 0;
        for (size_t i = 0; i < chunks.size(); ++i)
        {
            const auto& chunk = chunks[i];
            if (dense && chunk.type == Kind::superblock)
            {
                CheckChunkBookmarks(index, chunk, offset, offset + parts[i].size(),
                    [&](bvect::size_type bit)
                    {
                        CheckBitVectorRange(source, blob.data(), index,
                                            bit + 3, bit + bm::set_block_mask - 3);
                    });
            }
            offset += parts[i].size();
            if (!chunk.is_first())
            {
                const auto boundary = bvect::size_type(chunk.sb_from) * span;
                mask.set_range(boundary - bm::gap_max_bits, boundary + bm::set_block_mask);
                CheckBitVectorRange(source, blob.data(), index,
                                    boundary - bm::gap_max_bits - 3,
                                    boundary + bm::gap_max_bits + 3);
            }
        } // for i
        mask.build_block_digest(digest);
        reader.set_deserialization_index_use(&index);
        reader.set_block_digest_vector_use(&digest);
        assert(reader.deserialize(gathered, blob.data()) == blob.size());
        gathered &= mask;
        mask &= source;
        assert(gathered == mask);
    } // for level
}

/** Run sparse and dense bit-vector fixtures on one pool named by @p label. */
template<class Pool>
void RunBitVector(const char* label)
{
    Pool pool;
    pool.start(num_threads);
    CheckBitVector(pool, false);
    CheckBitVector(pool, true);
    pool.set_stop_mode(Pool::stop_when_done);
    pool.join();
    std::cout << "Parallel bvector chunks (" << label << ") passed" << std::endl;
}

/** Check the same @p plan with a direct sequential encoder and the running
    @p pool. Vary batch sizes and submission order, then validate indexed and
    ordinary reads against @p source. Return the assembled reference bytes.
*/
template<class SVect, class Pool>
Buffer CheckRAM(const SVect& source, const bm::sv_serialization_plan<SVect>& plan,
                Pool& pool)
{
    using Builder = bm::sv_serialization_plan_builder<SVect>;
    using Assembly = bm::sv_serialization_assembler<SVect>;
    Buffer reference;
    bm::sv_serialization_buffer<SVect> seq(reference);
    Assembly baseline(plan);
    bm::sv_serialization_planner<SVect> cursor(plan);
    typename Builder::plan_type::serializer_type worker;
    plan.init_worker(worker);
    Chunk chunk;
    Buffer bytes;
    unsigned count = 0;
    assert(baseline.begin(seq));
    while (cursor.next(chunk))
    {
        worker.serialize_chunk(plan, chunk, bytes);
        assert(baseline.append(seq, chunk, bytes));
        ++count;
    } // while cursor
    assert(baseline.finalize(seq));

    Builder builder(plan);
    typename Builder::task_batch batch;
    Buffer result;
    for (unsigned limit : {1u, 3u, 8u, ~0u})
    {
        builder.reset();
        result.resize(0);
        bm::sv_serialization_buffer<SVect> out(result);
        Assembly assembly(plan);
        assert(assembly.begin(out));
        unsigned ordinal = 0;
        while (builder.build_plan(batch, limit))
        {
            assert(!batch.success() && batch.size() <= limit);
            if (limit == 3)
            {
                bm::run_task_batch(batch);
            }
            else if (limit == 8)
            {
                ReverseBatch reverse(batch);
                Execute(pool, reverse);
            }
            else
            {
                Execute(pool, batch);
            }
            assert(batch.success());
            for (unsigned i = 0; i < batch.size(); ++i)
            {
                assert(batch.chunk(i).ordinal == ordinal);
                assert(batch.length(i) == batch.buffer(i).size());
                assert(batch.length(i) <= batch.chunk(i).max_serialize_mem());
                ++ordinal;
            } // for i
            assert(batch.append_to(assembly, out));
        } // while batch
        assert(ordinal == count && assembly.finalize(out));
        assert(result.size() == reference.size());
        assert(!std::memcmp(result.data(), reference.data(), reference.size()));
    } // for limit
    sparse_chunk_test::Read(source, result.data(), result.size(), nullptr);
    return result;
}

/** Exercise internal XOR and independent NULL settings for @p source on
    the same running @p pool. Toggle @p xor_enabled between successive plans.
*/
template<class SVect, class Pool>
void CheckVector(SVect& source, Pool& pool, bool xor_enabled = true)
{
    using VectorPlan = bm::sv_serialization_plan<SVect>;
    sparse_serial_test::Sync(source);
    typename VectorPlan::serializer_type settings;
    settings.set_compression_level(xor_enabled ? 8 : 6);
    settings.set_null_compression_level(10);
    settings.set_bookmarks(!xor_enabled, 4);
    settings.set_xor_ref(xor_enabled);
    VectorPlan plan(source, settings);
    settings.set_compression_level(0);
    settings.set_xor_ref(!xor_enabled);
    CheckRAM(source, plan, pool);
}

/** Check values and NULLs of @p source in the inclusive range [@p from, @p to].
    Read the assembled @p blob with and without its @p index. A contiguous
    mask also exercises bookmark seeks through the individual plane indexes.
*/
template<class SVect>
void CheckSparseRange(const SVect& source, const unsigned char* blob,
                      bm::sparse_vector_deserialization_index<bvect>& index,
                      bvect::size_type from, bvect::size_type to)
{
    auto check = [&](SVect& restored)
    {
        sparse_serial_test::Sync(restored);
        assert(restored.size() == source.size());
        unsigned counts[2] = {};
        for (auto i = from; i <= to; ++i)
        {
            unsigned expected, actual;
            const bool present = source.try_get(i, expected);
            assert(restored.try_get(i, actual) == present);
            if (present)
            {
                assert(actual == expected);
                counts[0] += expected & 1u;
                counts[1] += (expected >> 1) & 1u;
            }
        } // for i
        // No extra values outside the range. RSC retains its full NULL map.
        for (unsigned p = 0; p < 2; ++p)
        {
            const auto* plane = restored.get_slice(p);
            assert((plane ? plane->count() : 0) == counts[p]);
        } // for p
    };
    SVect restored(bm::use_null);
    bm::sparse_vector_deserializer<SVect> reader;
    reader.deserialize_range(restored, blob, from, to);
    check(restored);
    reader.set_deserialization_index(&index);
    reader.set_deserialization_index_use(true);
    reader.deserialize_range(restored, blob, from, to);
    check(restored);
    bvect mask;
    mask.set_range(from, to);
    reader.deserialize(restored, blob, mask);
    check(restored);
}

/** Encode the NULL bitmap @p bits independently at @p level. As the last
    XOR row it has no later donor. Keep the XOR header and four-block interval
    so the returned bytes can be compared directly with the assembled plane.
*/
std::vector<unsigned char> EncodeNullPlane(const bvect& bits, unsigned level)
{
    bm::bv_ref_vector<bvect> refs;
    refs.add(&bits, 0);
    bm::xor_sim_model<bvect> model;
    bm::serializer<bvect> writer;
    writer.set_compression_level(level);
    writer.set_bookmarks(true, 4);
    writer.set_ref_vectors(&refs);
    assert(writer.compute_sim_model(model, refs, bm::xor_sim_params()));
    writer.set_sim_model(&model);
    return serialization_chunk_test::Concatenate(bits, writer);
}

/** Serialize the synchronized two-plane @p source on @p pool. Check the
    independent L10 NULL preset, XOR references, and all intra-chunk jumps.
    RSC value planes use packed ranks, while NULL uses logical positions.
*/
template<class SVect, class Pool>
void CheckSparseBookmarks(const SVect& source, Pool& pool)
{
    using Builder = bm::sv_serialization_plan_builder<SVect>;
    using Size = bvect::size_type;
    const unsigned null_row = unsigned(source.get_bmatrix().get_null_idx());
    const auto& nulls = *source.get_null_bvector();
    const auto expected_null = EncodeNullPlane(nulls, 10);
    assert(expected_null != EncodeNullPlane(nulls, 6));
    assert(expected_null != EncodeNullPlane(nulls, 8));
    for (unsigned level : {6u, 8u, 10u})
    {
        bm::sparse_vector_serializer<SVect> settings;
        settings.set_compression_level(level);
        settings.set_null_compression_level(10);
        settings.set_bookmarks(true, 4);
        settings.set_xor_ref(true);
        bm::sv_serialization_plan<SVect> plan(source, settings);
        Builder builder(plan);
        typename Builder::task_batch batch;
        assert(builder.build_plan(batch, ~0u));
        ReverseBatch reverse(batch);
        Execute(pool, reverse);
        Buffer result;
        bm::sv_serialization_buffer<SVect> out(result);
        bm::sv_serialization_assembler<SVect> assembly(plan);
        assert(assembly.begin(out) && batch.append_to(assembly, out));
        assert(assembly.finalize(out));

        const auto* blob = result.data();
        bm::sparse_vector_deserializer<SVect> reader;
        bm::sparse_vector_deserialization_index<bvect> index;
        reader.construct_deserialization_index(index, blob);
        assert(index.plane_offset(0) && index.plane_offset(1));
        const size_t pos = index.plane_offset(null_row);
        assert(pos && pos + expected_null.size() <= result.size());
        assert(index.plane_serialized_size(null_row) == expected_null.size());
        assert(!std::memcmp(blob + pos, expected_null.data(), expected_null.size()));
        // Locate exact XOR references in plane zero by parsing complete records.
        const auto* plane = blob + index.plane_offset(0);
        std::set<size_t> references;
        bm::serialization_opcode_collector<bvect> collector;
        bm::serialization_opcode_profile profile;
        collector.add_blob(plane, index.plane_serialized_size(0), profile,
            [&](const unsigned char* record, size_t)
            {
                if (*record == bm::set_block_ref_eq)
                {
                    references.insert(size_t(record - plane));
                }
            });
        assert(profile.reconciles());

        // Deduplicate ranges shared by matching planes. Each row's index
        // starts at byte zero of that plane, independently of its file offset.
        std::set<Size> starts;
        size_t offset = 0;
        unsigned data_chunks = 0;
        for (unsigned i = 0; i < batch.size(); ++i)
        {
            const auto& task = batch.chunk(i);
            const auto& chunk = task.bv_chunk;
            const auto* row = index.get_row(task.plane);
            assert(row);
            auto logical = [&](Size bit)
            {
                if constexpr (bm::is_rsc_sparse_vector<SVect>::value)
                {
                    if (task.plane != null_row)
                    {
                        Size id;
                        assert(source.find_rank(bit + 1, id));
                        return id;
                    }
                }
                return bit;
            };
            if (!chunk.is_first())
            {
                const Size boundary = logical(Size(chunk.sb_from) * bm::set_sub_total_bits);
                starts.insert(boundary - 128);
            }
            if (chunk.type == bm::bv_serialization_chunk::chunk_type::superblock)
            {
                if (!task.plane)
                {
                    const auto it = references.lower_bound(offset);
                    assert(it != references.end() && *it < offset + batch.length(i));
                }
                CheckChunkBookmarks(*row, chunk, offset, offset + batch.length(i),
                    [&](Size bit) { starts.insert(logical(bit)); });
                ++data_chunks;
            }
            offset += batch.length(i);
            if (chunk.last)
            {
                assert(offset == row->serialized_size() && data_chunks == 2);
                offset = 0;
                data_chunks = 0;
            }
        } // for i
        for (Size from : starts)
        {
            assert(from + 256 < source.size());
            CheckSparseRange(source, blob, index, from, from + 256);
        } // for from
    } // for level
}

/** Build matching nullable and rank-compressed fixtures for @p pool.
    A long run of present zeros keeps both packed value chunks populated.
    Duplicate only some blocks so even the XOR-coded plane has room for jumps.
*/
template<class Pool>
void RunSparseBookmarks(Pool& pool)
{
    using Size = bvect::size_type;
    constexpr Size base = sizeof(Size) == 8 ? Size(1ull << 32) : 0;
    constexpr Size boundary = base + bm::set_sub_total_bits;
    constexpr unsigned width = 7 * bm::gap_max_bits;
    sparse_vector_u32 values(bm::use_null);
    values.resize(boundary + width);
    values.get_null_bvector()->set_range(base, boundary - width - 1);
    std::mt19937 random(713);
    for (unsigned i = 0; i < 2 * width; ++i)
    {
        const unsigned block = i / bm::gap_max_bits;
        const auto r = random();
        // A periodic NULL block distinguishes L10 from the L6 value preset.
        if (block == 0 ? i % 17 >= 8 : r % 32 == 0)
        {
            continue;
        }
        unsigned value = unsigned((r >> 8) & 31u);
        if (value > 3)
        {
            value = 0;
        }
        if (block % 7 < 3 && value)
        {
            value = 3;
        }
        values.set(boundary - width + i, value);
    } // for i
    values.set(boundary - 1, 1);
    values.set_null(boundary);
    values.set(boundary + 1, 3);
    values.set(values.size() - 1, 3);
    values.optimize();
    RSC ranks;
    ranks.load_from(values);
    ranks.optimize();
    ranks.sync();
    CheckSparseBookmarks(values, pool);
    CheckSparseBookmarks(ranks, pool);
}

/** Exercise a failed middle task on @p pool. Nothing from the partially
    successful batch for @p plan may reach the destination.
*/
template<class Pool>
void CheckFailure(const Plan& plan, Pool& pool)
{
    using Builder = bm::sv_serialization_plan_builder<RSC>;
    Builder builder(plan);
    Builder::task_batch batch;
    assert(builder.build_plan(batch, 3) == 3);
    batch.get_task(1)->func = [](void*) -> int
    {
        throw std::runtime_error("Injected worker failure");
    };
    Execute(pool, batch);
    assert(!batch.success() && batch.get_task(1)->err_code != 0);
    Buffer bytes;
    bm::sv_serialization_buffer<RSC> out(bytes);
    bm::sv_serialization_assembler<RSC> assembly(plan);
    assert(assembly.begin(out));
    const size_t start = out.size();
    assert(!batch.append_to(assembly, out) && out.size() == start);
    builder.reset();
    assert(builder.build_plan(batch, 3) == 3);
    Execute(pool, batch);
    assert(batch.append_to(assembly, out));
}

/** Own only a newly created child of the requested output directory.
    All streams and tasks must finish before this guard goes out of scope.
*/
class ChunkDirectory
{
public:
    /// Create an exclusive working directory under the existing @p parent.
    explicit ChunkDirectory(const fs::path& parent);
    ChunkDirectory(const ChunkDirectory&) = delete;
    ChunkDirectory& operator=(const ChunkDirectory&) = delete;

    /// Remove the merged record and any outstanding parts, including on error.
    ~ChunkDirectory();

    /// Return the owned directory. Copy the path to check cleanup after scope exit.
    const fs::path& path() const { return path_; }

    /// Return the one-based filename for @p chunk using the validated pattern.
    fs::path part(const Chunk& chunk) const;
private:
    fs::path path_; ///< Fresh directory for this invocation only.
};

ChunkDirectory::ChunkDirectory(const fs::path& parent)
{
    path_ = parent / ("bm-ptest-" + std::to_string(std::random_device{}()));
    if (!fs::create_directory(path_))
    {
        throw std::runtime_error("Cannot create a fresh ptest directory");
    }
}

ChunkDirectory::~ChunkDirectory()
{
    std::error_code ec;
    fs::remove_all(path_, ec);
    if (ec)
    {
        std::cerr << "Cannot remove " << path_ << " (" << ec.message() << ")\n";
    }
}

fs::path ChunkDirectory::part(const Chunk& chunk) const
{
    std::ostringstream number;
    number << std::setw(3) << std::setfill('0') << chunk.ordinal + 1;
    auto name = chunk_pattern;
    name.replace(name.find("###"), 3, number.str());
    return path_ / name;
}

/** Use @p pool to write @p plan into @p files, then merge in plan order.
    Compare the closed record with @p reference from RAM. With @p fail_write,
    simulate a rejected part after writing and leave cleanup to the guard.
*/
template<class Pool>
void CheckFiles(const Plan& plan, Pool& pool, const ChunkDirectory& files,
                const Buffer& reference, bool fail_write)
{
    using Builder = bm::sv_serialization_plan_builder<RSC>;
    Builder builder(plan);
    Builder::task_batch batch;
    auto save = [&](const Chunk& chunk, const Buffer& bytes)
    {
        std::ofstream file(files.part(chunk), std::ios::binary);
        file.write(reinterpret_cast<const char*>(bytes.data()), std::streamsize(bytes.size()));
        file.close();
        return file.good() && !(fail_write && chunk.ordinal == 1);
    };
    while (builder.build_plan(batch, 4, save))
    {
        Execute(pool, batch);
        if (!batch.success())
        {
            if (fail_write && batch.size() > 1 && batch.chunk(1).ordinal == 1 &&
                batch.get_task(1)->err_code && !batch.length(1) && batch.length(0))
            {
                return;
            }
            throw std::runtime_error("Failed to write a chunk file");
        }
        for (unsigned i = 0; i < batch.size(); ++i)
        {
            if (fs::file_size(files.part(batch.chunk(i))) != batch.length(i))
            {
                throw std::runtime_error("Incomplete chunk file");
            }
        } // for i
    } // while batch
    if (fail_write)
    {
        throw std::runtime_error("Expected the file sink to reject a chunk");
    }

    // Enumerate the plan again. No directory scan or retained payloads needed.
    const auto merged = files.path() / "assembled.bm";
    std::ofstream file(merged, std::ios::binary);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    bm::streams_encoder out(file);
    bm::sv_serialization_assembler<RSC> assembly(plan);
    if (!assembly.begin(out))
    {
        throw std::runtime_error("Cannot begin file assembly");
    }
    bm::sv_serialization_planner<RSC> cursor(plan);
    Chunk chunk;
    Buffer bytes;
    while (cursor.next(chunk))
    {
        const auto path = files.part(chunk);
        const auto size = fs::file_size(path);
        if (!size || size > chunk.max_serialize_mem())
        {
            throw std::runtime_error("Invalid chunk file size");
        }
        bytes.resize(size_t(size), false);
        std::ifstream part(path, std::ios::binary);
        part.exceptions(std::ios::failbit | std::ios::badbit);
        part.read(reinterpret_cast<char*>(bytes.data()), std::streamsize(size));
        part.close();
        if (!assembly.append(out, chunk, bytes))
        {
            throw std::runtime_error("Cannot append chunk file");
        }
        fs::remove(path);
    } // while cursor
    if (!assembly.finalize(out) || !out.finish())
    {
        throw std::runtime_error("Cannot finalize file assembly");
    }
    file.close();
    std::ifstream input(merged, std::ios::binary);
    input.exceptions(std::ios::failbit | std::ios::badbit);
    if (fs::file_size(merged) != reference.size())
    {
        throw std::runtime_error("File and RAM record lengths differ");
    }
    bytes.resize(65536, false);
    for (size_t pos = 0; pos < reference.size(); )
    {
        const size_t count = (std::min)(bytes.size(), reference.size() - pos);
        input.read(reinterpret_cast<char*>(bytes.data()), std::streamsize(count));
        if (std::memcmp(bytes.data(), reference.data() + pos, count))
        {
            throw std::runtime_error("File and RAM records differ");
        }
        pos += count;
    } // for pos
}

/** Run the chunk fixtures with one persistent pool. @p label names the lock.
    Test internal XOR search independently of the external-model fixtures.
*/
template<class Pool>
void Run(const char* label)
{
    std::cout << "Parallel sparse-vector chunks (" << label << ")" << std::endl;
    Pool pool;
    pool.start(num_threads);
    sparse_vector_u32 empty;
    CheckVector(empty, pool, false);

    // A plane spanning multiple chunks with whole FULL and ZERO runs.
    const bvect::size_type span = bm::set_sub_total_bits;
    const bvect::size_type base = sizeof(bvect::size_type) == 8 ?
        bvect::size_type(1ull << 32) : 0;
    sparse_vector_u32 runs;
    runs.set(base, 1);
    runs.set(base + 7 * span + 5, 1);
    runs.get_bmatrix().get_row(0)->set_range(base + span - 9, base + 4 * span + 3);
    runs.optimize();
    CheckVector(runs, pool, false);
    RunSparseBookmarks(pool);

    // Three identical groups of planes plus irregular NULLs. The serializer
    // prepares a single internal model before any tasks are submitted.
    RSC source;
    std::mt19937 random(713);
    auto insert = source.get_back_inserter();
    for (unsigned i = 0; i < 3 * bm::gap_max_bits; ++i)
    {
        // Split the L10 NULL plane across chunks while keeping values packed.
        if (i == bm::gap_max_bits)
        {
            insert.add_null(3 * span);
        }
        const auto r = random();
        if (r % 11 == 0)
        {
            insert.add_null();
        }
        else
        {
            insert.add(unsigned(r & 15u) * 0x111u);
        }
    } // for i
    insert.flush();
    source.optimize();
    source.sync();
    Plan::serializer_type settings;
    settings.set_compression_level(8);
    settings.set_null_compression_level(10);
    settings.set_xor_ref(true);
    Plan plan(source, settings);
    const Buffer reference = CheckRAM(source, plan, pool);
    auto profile = bm::profile_sparse_vector<RSC>(reference.data(), reference.size());
    assert(profile.reconciles() && profile.opcode[bm::set_block_ref_eq].count);
    CheckVector(source, pool, false);
    CheckFailure(plan, pool);
    if (!chunk_directory.empty())
    {
        for (bool fail_write : {true, false})
        {
            fs::path directory;
            {
                ChunkDirectory files(chunk_directory);
                directory = files.path();
                CheckFiles(plan, pool, files, reference, fail_write);
            }
            if (fs::exists(directory))
            {
                throw std::runtime_error("Chunk test left temporary files behind");
            }
        } // for fail_write
        std::cout << "File assembly and temporary file cleanup passed" << std::endl;
    }

    bm::str_sparse_vector<char, bvect, 32> strings(bm::use_null);
    strings.set(1, "alpha");
    strings.set(65541, "alphabet");
    strings.set(131073, "beta");
    strings.remap();
    CheckVector(strings, pool);
    bm::sparse_vector_float<sparse_vector_u32> floats(bm::use_null);
    bm::sparse_vector_float<RSC> ranks;
    unsigned i = 0;
    for (unsigned bits : {0u, 0x80000000u, 1u, 0x3f800000u, 0xff800000u, 0x7fc12345u})
    {
        float f;
        std::memcpy(&f, &bits, sizeof(f));
        floats.set(i, f);
        ranks.set(i, f);
        i += 65537;
    } // for bits
    CheckVector(floats, pool);
    CheckVector(ranks, pool);
    pool.set_stop_mode(Pool::stop_when_done);
    pool.join();
    std::cout << "Parallel sparse-vector RAM checks passed" << std::endl;
}
} // namespace chunk_test

/// List supported thread counts, focused tests and optional file settings.
static
void show_help()
{
    std::cerr
        << "BitMagic C++ stress test for parallel algorithms " << endl
        << "--gather                - run only L8 gather parity fixtures" << endl
        << "--pool                  - run thread-pool synchronization tests" << endl
        << "--pool-fail-fast LOCK   - isolated worker termination test (mutex or spin)" << endl
        << "--bvchunks              - run only parallel bit-vector chunk tests" << endl
        << "--svchunks              - run only parallel sparse-vector chunk tests" << endl
        << "--svchunks-dir DIR      - include file checks in a writable directory (implies --svchunks)" << endl
        << "--svchunks-pattern NAME - filename with one ###, default test_chunk_###.bm.tmp" << endl
        << "-h                      - help" << endl
        << "-j <number-of-threads>  - set number of threads to run" << endl
        ;
}


/** Parse @p argc entries in @p argv into the test options before pool startup.
    Return zero to run the selected tests, or one on help or invalid input.
*/
static
int parse_args(int argc, char *argv[])
{
    bool pattern_set = false;
    for (int i = 1; i < argc; ++i)
    {
        std::string arg = argv[i];
        if ((arg == "-h") || (arg == "--h"))
        {
            show_help();
            return 1;
        }
        if (arg == "--gather")
        {
            gather_only = true;
            continue;
        }
        if (arg == "--pool")
        {
            pool_tests = true;
            continue;
        }
        if (arg == "--bvchunks")
        {
            bv_chunks = true;
            continue;
        }
        if (arg == "--svchunks")
        {
            sv_chunks = true;
            continue;
        }
        if (arg == "--svchunks-dir" || arg == "--svchunks-pattern")
        {
            if (++i >= argc || !*argv[i])
            {
                std::cerr << arg << " requires a value\n";
                return 1;
            }
            if (arg == "--svchunks-dir")
            {
                chunk_directory = argv[i];
            }
            else
            {
                chunk_pattern = argv[i];
                pattern_set = true;
            }
            sv_chunks = true;
            continue;
        }
        if (arg == "-j")
        {
            if (i + 1 < argc)
            {
                const char* nt = argv[++i];
                const auto end = nt + std::strlen(nt);
                const auto result = std::from_chars(nt, end, num_threads);
                if (result.ec != std::errc() || result.ptr != end || !num_threads)
                {
                    std::cerr << "-j requires a positive thread count" << std::endl;
                    return 1;
                }
            }
            else
            {
                std::cerr << "Error: -j requires number of threads" << std::endl;
                return 1;
            }
            continue;
        }
    } // for
    if (gather_only && (pool_tests || sv_chunks || bv_chunks))
    {
        std::cerr << "Choose either --gather or the pool and chunk tests\n";
        return 1;
    }
    if (chunk_directory.empty() && pattern_set)
    {
        std::cerr << "--svchunks-pattern requires --svchunks-dir\n";
        return 1;
    }
    // A single filename only. Never interpret a supplied path or printf format.
    constexpr const char* allowed =
        "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-#";
    if (chunk_pattern.find("###") == std::string::npos ||
        std::count(chunk_pattern.begin(), chunk_pattern.end(), '#') != 3 ||
        chunk_pattern.find_first_not_of(allowed) != std::string::npos)
    {
        std::cerr << "Use a filename with one ### and only letters, digits, '.', '_' or '-'\n";
        return 1;
    }
    return 0;
}

int main(int argc, char *argv[])
{
    if (argc == 3 && std::string(argv[1]) == "--pool-fail-fast")
    {
        const std::string lock = argv[2];
        if (lock == "mutex")
        {
            return pool_test::CheckFailFast<pool_mutex_type>();
        }
        if (lock == "spin")
        {
            return pool_test::CheckFailFast<pool_spin_type>();
        }
        return EXIT_FAILURE;
    }
    cout << bm::_copyright<true>::_p << endl;

    typedef std::function<int(void)> job_func_type;


    std::function<int(void)> f1([]()
        {
            cout << "func-type1" << endl; return 0;
        });
    int a = 10;
    int b = 20;
    std::function<int(void)> f2([a, b]()
        {
            cout << "func-type2 " << a << " " << b << endl; return 0;
        });
    cout << sizeof(f2) << endl;
    std::deque<job_func_type> job_queue;
    job_queue.push_back(f1);
    job_queue.push_back(f2);

    while(!job_queue.empty()) {
        auto func = job_queue.front();
        int r = func();
        cout << "returned: " << r << endl;
        job_queue.pop_front();
    } // while



    {
        auto ret = parse_args(argc, argv);
        if (ret != 0)
            return ret;
    }
    cout << "Threads:" << num_threads << endl;

    bm::chrono_taker tt(cout, "TOTAL", 1);
    try
    {
        cout << endl;


        const bool all_tests = !gather_only && !pool_tests && !bv_chunks && !sv_chunks;
        if (all_tests || pool_tests)
        {
            const bool mutex_ok = pool_test::Run<std::mutex>("mutex");
            const bool spin_ok = pool_test::Run<bm::spin_lock<>>("spin");
            if (!mutex_ok || !spin_ok)
            {
                return 1;
            }
        }
        if (all_tests || bv_chunks)
        {
            chunk_test::RunBitVector<pool_mutex_type>("mutex");
            chunk_test::RunBitVector<pool_spin_type>("spin");
        }
        if (all_tests || sv_chunks)
        {
            chunk_test::Run<pool_mutex_type>("mutex");
            chunk_test::Run<pool_spin_type>("spin");
        }
        if (pool_tests || bv_chunks || sv_chunks)
        {
            return 0;
        }
        TestAutomaticXorPlan();
        TestParallelSV_SerialGather<pool_spin_type>("L8 rotating donors (spin)", false, 64, 1);
        TestParallelSV_SerialGather<pool_spin_type>("L8 distant donors (spin)", true, 64, 4);
        TestParallelSV_SerialGather<pool_spin_type>("L8 distant donors (spin)", true, 128, 3);
        TestParallelSV_SerialGather<pool_mutex_type>("L8 rotating donors (mutex)", false, 1, 4);
        TestParallelSV_SerialGather<pool_mutex_type>("L8 distant donors (mutex)", true, 256, 2);
        TestParallelSV_SerialGather<pool_mutex_type>("L8 distant donors (mutex)", true, 96, 3);
        if (gather_only)
        {
            return 0;
        }
        TestSimpleQueue();

        TestTaskDescr();

        TestParallelSV_Optimize<pool_spin_type>("005-s. optimize() ");
        TestParallelSV_Optimize<pool_mutex_type>("005-m. optimize() ");


        TestParallelSV_Serial<pool_spin_type>(
            "001-s. XOR filter (check)", true, false, false);

        TestParallelSV_Serial<pool_spin_type>(
            "002-s. XOR filter (no-check)", false, false, false);

        TestParallelSV_Serial<pool_spin_type>(
            "003-s. XOR filter/serialization (no-check)", false, true, false);

        TestParallelSV_Serial<pool_spin_type>(
            "004-s. XOR filter/serialization/deserialization (no-check)",
            false, true, true);

        TestParallelSV_Serial<pool_mutex_type>(
            "001-m. XOR filter (check)", true, false, false);

        TestParallelSV_Serial<pool_mutex_type>(
            "002-m. XOR filter (no-check)", false, false, false);

        TestParallelSV_Serial<pool_mutex_type>(
            "003-m. XOR filter/serialization (no-check)", false, true, false);

        TestParallelSV_Serial<pool_mutex_type>(
            "004-m. XOR filter/serialization/deserialization (no-check)",
            false, true, true);

        {
            std::cout << std::endl << "Performance:" << std::endl;
            bm::chrono_taker<>::print_duration_map(cout, timing_map, bm::chrono_taker<>::ct_time);
        }

        cout << endl;
    }
    catch (std::exception& ex)
    {
        cerr << ex.what() << endl;
        exit(1);
    }
    return 0;

}

