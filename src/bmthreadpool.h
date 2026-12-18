#ifndef BMTPOOL__H__INCLUDED__
#define BMTPOOL__H__INCLUDED__
/*
Copyright(c) 2002-2021 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)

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

#include <type_traits>
#include <queue>
#include <thread>
#include <mutex>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <exception>
#include <stdexcept>

#include "bmbuffer.h"
#include "bmtask.h"

namespace bm
{


/// Pad 60 bytes so that the final  ocupiles 64 bytes (1 cache line)
/// @internal
struct pad60_struct { char c[60]; };
/// Empty padding
/// @internal
struct pad0_struct {  };

/**
    Spin-lock with two-phase acquire (read + cas)
    padding parameter optionally adds a buffer to avoid CPU cache
    line contention.
    TODO: test if padding realy helps in our case

    Generally spin_lock does not have advantage over std::mutex
    but in some specific cases like WebAssembly it may be better
    due no "noexcept" property

    @ingroup bmtasks
 */
template<class Pad = bm::pad0_struct>
class spin_lock
{
public:
    spin_lock() noexcept : locked_(0) {}

    /// Lock the lock
    void lock() noexcept
    {
        while(1) // spin loop
        {
            unsigned locked = locked_.load(std::memory_order_relaxed);
            if (!locked &&
                 locked_.compare_exchange_weak(locked, true,
                                               std::memory_order_acquire))
                break;
#if defined(BMSSE2OPT) || defined(BMSSE42OPT) || defined(BMAVX2OPT) || defined(BMAVX512OPT)
            _mm_pause();
#endif
        } // while
    }

    /// Try to acquire the lock, return true if successfull
    ///
    bool try_lock() noexcept
    {
        unsigned locked = locked_.load(std::memory_order_relaxed);
        if (!locked &&
             locked_.compare_exchange_weak(locked, true,
                                           std::memory_order_acquire))
            return true;
        return false;
    }

    /// Unlock the lock
    void unlock() noexcept
    {
        locked_.store(false, std::memory_order_release);
    }
private:
    spin_lock(const spin_lock&)=delete;
    spin_lock& operator=(const spin_lock&)=delete;

private:
    std::atomic<unsigned> locked_;
    Pad p_;
};

/// Wait for multiple threads to exit
///
/// @internal
/// @ingroup bmtasks
///
template<typename TCont>
void join_multiple_threads(TCont& tcont)
{
    typename TCont::iterator it_end = tcont.end();
    for (typename TCont::iterator it = tcont.begin(); it != it_end; ++it)
    {
        if (it->joinable())
            it->join();
    } // for it
}


template<typename QValue, typename Lock> class thread_pool;


/**
    Thread-sync queue with MT access protecion

    @ingroup bmtasks
    @internal
 */
template<typename Value, typename Lock>
class queue_sync
{
public:
    typedef Value     value_type;
    typedef Lock      lock_type;

    /// constructor
    ///
    queue_sync() noexcept {}

    /// Push value to the back of the queue
    /// @param v - value to put in the queue
    ///
    /// Throws std::logic_error if the pool has closed the queue.
    /// @sa push_no_lock
    ///
    void push(const value_type& v) //noexcept(bm::is_lock_noexcept<lock_type>::value)
    {
        {
            std::lock_guard<lock_type> lg(dq_lock_);
            push_no_lock(v);
        }
        queue_push_cond_.notify_one(); // noexcept
    }

    /// Push value to the back of the queue without lock protection
    /// The caller must own the queue lock or have exclusive access before
    /// processing starts. Throws std::logic_error after the queue closes.
    ///
    /// @param v - value to put in the queue
    /// @sa push
    ///
    void push_no_lock(const value_type& v)
    {
        if (closed_.load(std::memory_order_acquire))
        {
            throw std::logic_error("Cannot submit tasks to a stopped pool");
        }
        data_queue_.push(v);
    }


    /// Extract value
    /// @param v - [out] value returned
    /// @return true if extracted
    ///
    bool try_pop(value_type& v)
    {
        std::lock_guard<lock_type> guard(dq_lock_);
        if (data_queue_.empty())
            return false;
        v = data_queue_.front();
        data_queue_.pop();
        return true;
    }

    /// @return true if empty
    bool empty() const //noexcept(bm::is_lock_noexcept<lock_type>::value)
    {
        std::lock_guard<lock_type> guard(dq_lock_);
        return data_queue_.empty();
    }

    /// lock the queue access
    /// @sa push_no_lock, unlock
    void lock() noexcept(bm::is_lock_noexcept<lock_type>::value)
        { dq_lock_.lock(); }

    /// Try to lock the queue exclusively
    ///
    bool try_lock() noexcept(bm::is_lock_noexcept<lock_type>::value)
        { return dq_lock_.try_lock(); }

    /// unlock the queue access
    /// @sa push_no_lock, lock
    void unlock() noexcept(bm::is_lock_noexcept<lock_type>::value)
    {
        dq_lock_.unlock();
        // lock-unlock is done to protect bulk push, need to wake up
        // all waiting workers
        queue_push_cond_.notify_all(); // noexcept
    }

    template<typename QV, typename L> friend class bm::thread_pool;

protected:
    typedef std::queue<value_type>     queue_type;

private:
    queue_sync(const queue_sync&) = delete;
    queue_sync& operator=(const queue_sync&) = delete;
private:
    queue_type                data_queue_; ///< queue object
    mutable lock_type         dq_lock_;    ///< lock for queue
    std::atomic_bool          closed_{false}; ///< Reject new work during shutdown.

    // signal structure for wait on empty queue
protected:
    mutable std::mutex        signal_mut_; ///< signal mutex for q submissions
    std::condition_variable   queue_push_cond_;   ///< mutex paired conditional
};


/**
    Thread pool with a synchronized task queue.

    @tparam QValue Task queue value type.
    @tparam Lock Queue lock type, such as std::mutex or bm::spin_lock<>.

    @par Worker exception contract
    Workers catch only std::exception and its public subclasses. A caught
    exception sets the task's err_code to -1 and marks it done. Other C++
    exceptions escaping the worker cause std::terminate (fail fast).
    A task that throws to unwind its own call stack for control flow must
    catch that signal inside the callback and return its intended result.
    Leave hardware faults such as access violations to the platform. On MSVC
    prefer /EHsc and avoid translating faults into std::exception objects.

    @ingroup bmtasks
*/
template<typename QValue, typename Lock>
class thread_pool
{
public:
    typedef QValue    value_type;
    typedef Lock      lock_type;
    typedef bm::queue_sync<QValue, lock_type> queue_type;

    /**
        Stop modes for threads:
        0 - keep running/waiting for jobs
        1 - wait for empty task queue then stop threads
        2 - stop threads now even if there are pending tasks
    */
    enum stop_mode
    {
        no_stop = 0,          ///< keep spinning on busy-wait
        stop_when_done = 1,   ///< stop after draining the task queue
        stop_now = 2          ///< stop right now
    };

public:
    /// Set initial mode @p sm. In drain mode tasks can be staged before start().
    thread_pool(stop_mode sm = no_stop) noexcept
        : stop_flag_(sm)
        { job_queue_.closed_.store(sm == stop_now, std::memory_order_relaxed); }

    ~thread_pool();

    /** Set shutdown mode @p sm and wake workers. A stop closes the queue
        to new submissions. stop_when_done drains all accepted tasks.
        Reset to no_stop only after join() and before restarting the pool.
    */
    void set_stop_mode(stop_mode sm) noexcept;

    /**
        Request an immediate stop of all threads in the pool
     */
    void stop() noexcept { set_stop_mode(stop_now); }

    /**
        Start thread pool worker threads.
        @param tcount - number of threads to start
     */
    void start(unsigned tcount);

    /**
        Wait for threads to finish (or stop if stop was requested)
    */
    void join();

    /**
        Conditional spin-wait for the queue to empty
        (Important note: tasks may still be running, but the queue is empty)
     */
     void wait_empty_queue();

    /// Get access to the job submission queue
    ///
    queue_type& get_job_queue() noexcept { return job_queue_; }

    /// Return if thread pool is stopped by a request
    int is_stopped() const noexcept
        { return stop_flag_.load(std::memory_order_acquire); }

    /// Return true when called from a worker of this particular pool.
    bool is_worker_thread() const noexcept { return worker_pool() == this; }

protected:

    /// Internal worker wrapper with busy-wait spin loop
    /// making pthread-like call for tasks
    ///
    void worker_func();

private:
    thread_pool(const thread_pool&)=delete;
    thread_pool& operator=(const thread_pool&)=delete;

    /// Return the pool serving this worker thread, or null for an external caller.
    static const thread_pool*& worker_pool() noexcept;

private:
    queue_type                job_queue_;    ///< queue (thread sync)
    std::vector<std::thread>  thread_vect_;  ///< threads servicing queue
    std::atomic_int           stop_flag_{0}; ///< stop flag to all threads

    // notification channel for results wait
    mutable std::mutex        task_done_mut_; ///< signal mutex for task done
    std::condition_variable   task_done_cond_;///< mutex paired conditional

};

/**
    Utility class to submit task batch to the running thread pool
    and optionally wait for it getting done
    
    @ingroup bmtasks
 */
template<typename TPool>
class thread_pool_executor
{
public:
    typedef TPool thread_pool_type;
    typedef task_batch_base::size_type size_type;

public:
    thread_pool_executor() {}

    /** Submit @p tasks to the running @p tpool. External producers may run
        independent batches concurrently. Barriers wait for preceding tasks
        in this batch. @p wait_for_batch also waits for the remaining tasks.
        A worker may only enqueue asynchronous, barrier-free work on its own
        pool. A synchronous nested submission throws std::logic_error.
        Keep submitted descriptors and their inputs alive until completion,
        including on asynchronous submission failure or immediate stop.
        Barriers run on the submitting thread. Their exceptions propagate
        directly to the caller, outside the worker exception contract.
        A barrier may append tasks. It must stop using its descriptor pointer
        before an append that can relocate the batch.
    */
    static
    void run(thread_pool_type&    tpool,
             bm::task_batch_base& tasks,
             bool                  wait_for_batch);

    /**
        Wait for @p tasks in the inclusive interval [@p from_idx, @p to_idx]
        on @p tpool, returning early on immediate stop. A worker cannot wait
        for pending tasks on its own pool.
    */
    static
    void wait_for_batch_done(thread_pool_type&          tpool,
                             bm::task_batch_base&       tasks,
                             task_batch_base::size_type from_idx,
                             task_batch_base::size_type to_idx);
private:
    /** @internal Keep previously submitted task pointers valid if a
        synchronous queue push throws. Dismiss after a successful push.
        @ingroup bmtasks
    */
    struct submission_guard
    {
        thread_pool_type&    pool;  ///< Running pool borrowed from run().
        bm::task_batch_base& batch; ///< Caller-owned batch.
        size_type            count; ///< Length of the prefix to wait for, or zero.

        /// Wait for the accepted prefix before the caller can release it.
        ~submission_guard() noexcept;
    };

    thread_pool_executor(const thread_pool_executor&) = delete;
    thread_pool_executor& operator=(const thread_pool_executor&) = delete;
};


// ========================================================================
// thread_pool<> implementations
// ========================================================================


// -----------------------------------------------------------------------

template<typename QValue, typename Lock>
thread_pool<QValue, Lock>::~thread_pool()
{
    int is_stop = stop_flag_;
    if (!is_stop) // finish the outstanding jobs and close threads
        set_stop_mode(stop_when_done);
    join();
}

// -----------------------------------------------------------------------

template<typename QValue, typename Lock>
void thread_pool<QValue, Lock>::set_stop_mode(stop_mode sm) noexcept
{
    // Publish closure before asking workers to drain. A producer that already
    // passed the check holds the queue lock until its push is visible to pop.
    job_queue_.closed_.store(sm != no_stop, std::memory_order_release);
    stop_flag_.store(sm, std::memory_order_release);
    job_queue_.queue_push_cond_.notify_all(); // this is noexcept
}

// -----------------------------------------------------------------------

template<typename QValue, typename Lock>
void thread_pool<QValue, Lock>::start(unsigned tcount)
{
    int is_stop = stop_flag_.load(std::memory_order_relaxed);
    if (is_stop == stop_now) // immediate stop requested
        return;
    if (is_stop == stop_when_done)
    {
        // A pool constructed in drain mode may have pre-staged jobs.
        job_queue_.closed_.store(true, std::memory_order_release);
    }
    // TODO: consider lock protect of thread_vect_ member
    for(unsigned i = 0;i < tcount; ++i)
    {
        thread_vect_.emplace_back(
                        std::thread(&thread_pool::worker_func,this));
    } // for
}

// -----------------------------------------------------------------------

template<typename QValue, typename Lock>
void thread_pool<QValue, Lock>::join()
{
    bm::join_multiple_threads(thread_vect_);
    thread_vect_.resize(0);
}

// -----------------------------------------------------------------------

template<typename QValue, typename Lock>
void thread_pool<QValue, Lock>::wait_empty_queue()
{
    const std::chrono::duration<int, std::milli> wait_duration(20);
    while(1)
    {
        if (job_queue_.empty())
            break;
        std::cv_status wait_res;
        {
            std::unique_lock<std::mutex> lk(task_done_mut_);
            wait_res = task_done_cond_.wait_for(lk, wait_duration);
        }
        if (wait_res == std::cv_status::timeout)
        {
            std::this_thread::yield();
            int is_stop = is_stopped();
            if (is_stop == stop_now) // immediate stop requested
                return;
        }
    } // while
}

// -----------------------------------------------------------------------

template<typename QValue, typename Lock>
const thread_pool<QValue, Lock>*& thread_pool<QValue, Lock>::worker_pool() noexcept
{
    static thread_local const thread_pool* current = nullptr;
    return current;
}

template<typename QValue, typename Lock>
void thread_pool<QValue, Lock>::worker_func()
{
    worker_pool() = this;
    const std::chrono::duration<int, std::milli> wait_duration(10);
    while(1)
    {
        int is_stop = is_stopped();
        if (is_stop == stop_now) // immediate stop requested
            break;

        bm::task_descr* task_descr;
        if (job_queue_.try_pop(task_descr))
        {
            BM_ASSERT(task_descr->done == 0);
            try
            {
                task_descr->err_code = task_descr->func(task_descr->argp);
            }
            // A catch-all can swallow an access violation under MSVC /EHa.
            // Only standard C++ exceptions are recoverable task errors.
            catch (const std::exception&)
            {
                task_descr->err_code = -1;
            }
            task_descr->done.store(1, std::memory_order_release);
            task_done_cond_.notify_one();
            continue;
        }
        // Only an empty pop AFTER observing drain proves the queue is done.
        // A producer may have submitted work between a failed pop and stop.
        if (is_stop == stop_when_done)
        {
            return;
        }
        if (is_stopped())
        {
            continue;
        }

        // enter a temporal condition wait
        //   notifications are treated as unreliable re-verified
        //   via spin over the poll of the queue
        std::cv_status wait_res;
        {
            std::unique_lock<std::mutex> lk(job_queue_.signal_mut_);
            wait_res =
                job_queue_.queue_push_cond_.wait_for(lk, wait_duration);
        }
        if (wait_res == std::cv_status::timeout)
        {
            is_stop = is_stopped();
            if (is_stop == stop_now) // immediate stop requested
                return;
            std::this_thread::yield();
        }
    } // while
    return;
}

// ========================================================================
// thread_pool_executor<> implementations
// ========================================================================


template<typename TPool>
thread_pool_executor<TPool>::submission_guard::~submission_guard() noexcept
{
    if (count)
    {
        thread_pool_executor::wait_for_batch_done(pool, batch, 0, count - 1);
    }
}

template<typename TPool>
void thread_pool_executor<TPool>::run(
                             thread_pool_type&     tpool,
                             bm::task_batch_base&  task_batch,
                             bool                  wait_for_batch)
{
    typename thread_pool_type::queue_type& qu = tpool.get_job_queue();

    task_batch_base::size_type batch_size = task_batch.size();
    if (batch_size && tpool.is_worker_thread())
    {
        // Reject the whole submission before publishing any borrowed pointer.
        for (size_type i = 0; i < batch_size; ++i)
        {
            if (wait_for_batch ||
                task_batch.get_task(i)->flags != bm::task_descr::no_flag)
            {
                throw std::logic_error("A pool worker cannot wait on its own pool");
            }
        } // for i
    }
    for (task_batch_base::size_type i = 0; i < batch_size; ++i)
    {
        bm::task_descr* tdescr = task_batch.get_task(i);
        tdescr->argp = tdescr; // restore the self reference
        BM_ASSERT(!tdescr->done);

        if (tdescr->flags != bm::task_descr::no_flag) // barrier task ?
        {
            if (i) // wait until all previously scheduled tasks are done
            {
                wait_for_batch_done(tpool, task_batch, 0, i - 1);
            }
            if (tpool.is_stopped() == thread_pool_type::stop_now)
            {
                return;
            }

            // A barrier may append tasks and reallocate the descriptor vector.
            // Keep its callback alive and reacquire the descriptor by index.
            bm::task_function_t barrier = tdescr->func;
            const int result = barrier(tdescr);
            tdescr = task_batch.get_task(i);
            tdescr->argp = tdescr;
            tdescr->err_code = result;
            tdescr->done.store(1, std::memory_order_release);

            // re-read the batch size, if barrier added more tasks
            task_batch_base::size_type new_batch_size = task_batch.size();
            if (new_batch_size != batch_size)
                batch_size = new_batch_size;
            continue;
        }

        // A concurrent drain can reject a suffix. Preserve the lifetime
        // of the accepted prefix without intercepting the exception.
        submission_guard guard{tpool, task_batch, wait_for_batch ? i : 0u};
        qu.push(tdescr);
        guard.count = 0;

        auto is_stop = tpool.is_stopped();
        if (is_stop == thread_pool_type::stop_now)
            break; // thread pool stop requested

    } // for i


    // implicit wait barrier for all tasks
    if (wait_for_batch && batch_size)
    {
        wait_for_batch_done(tpool, task_batch, 0, batch_size - 1);
    }
}


// -----------------------------------------------------------------------

template<typename TPool>
void thread_pool_executor<TPool>::wait_for_batch_done(
                         thread_pool_type&          tpool,
                         bm::task_batch_base&       tasks,
                         task_batch_base::size_type from_idx,
                         task_batch_base::size_type to_idx)
{
    BM_ASSERT(from_idx <= to_idx);
    BM_ASSERT(to_idx < tasks.size());

    for (task_batch_base::size_type i = from_idx; i <= to_idx; ++i)
    {
        const bm::task_descr* tdescr = tasks.get_task(i);
        auto done = tdescr->done.load(std::memory_order_acquire);
        if (!done && tpool.is_worker_thread())
        {
            throw std::logic_error("A pool worker cannot wait on its own pool");
        }
        while (!done)
        {
            auto is_stop = tpool.is_stopped();
            if (is_stop == thread_pool_type::stop_now)
                return; // thread pool stopped, jobs will not be done
            std::this_thread::yield();
            // TODO: subscribe to a conditional wait for job done in tpool
            done = tdescr->done.load(std::memory_order_acquire);
        } // while
    } // for

}

// -----------------------------------------------------------------------


} // bm

#endif
