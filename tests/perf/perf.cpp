/*
Copyright(c) 2002-2017 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)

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

#include <bitset>
#include <chrono>
#include <cstdint>
#include <functional>
#include <limits>
#include <tuple>
#include <type_traits>
#include <iostream>
#include <fstream>
#include <time.h>
#include <stdio.h>
#include <sstream>
#include <string>
#include <cassert>
#include <cstring>
#include <stdexcept>

//#define BMWASMSIMDOPT
//#define BMSSE2OPT
//#define BMSSE42OPT
//#define BMAVX2OPT
//#define BM_USE_GCC_BUILD

#define BM_DBG_SERIAL

#define BM_NONSTANDARD_EXTENTIONS
//#define BM64ADDR
#ifdef _MSC_VER
#pragma warning( push )
#pragma warning( disable : 4996)
#endif

#include <vector>
#include <random>
#include <memory>
#include <algorithm>

#ifndef _WIN32
#include <errno.h>
#include <string.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

#include "bm.h"
#include "bmalgo.h"
#include "bmintervals.h"
#include "bmaggregator.h"
#include "bmserial.h"
#include "bmarithmetic.h"
#include "bmsparsevec.h"
#include "bmsparsevec_algo.h"
#include "bmsparsevec_serial.h"
#include "bmstrsparsevec.h"
#include "bmsparsevec_compr.h"
#include "bmfio.h"
#include "bmrandom.h"

#include "bmtimer.h"

#include "bmdbg.h"
#include "bmsparsevec_float.h"
#include "bmsparsevec_float_serial.h"

#include <math.h>

using namespace std;

const unsigned int BSIZE = 130000000;
const unsigned int REPEATS = 1200;

typedef  bitset<BSIZE>  test_bitset;

unsigned platform_test = 1;

unsigned long long c_acc = 0; ///< technical var. to help silence some code analysis warnings and too smart optimizer

std::random_device rand_dev;
std::mt19937 gen(rand_dev()); // mersenne_twister_engine 
std::uniform_int_distribution<> rand_dis(0, BSIZE); // generate uniform numebrs for [1, vector_max]

// Optional, reproducible backend workloads.
#include "simd_bench.h"

struct perf_run_options
{
    simd_bench_options bench;
    const char* group = 0; ///< Selected independent benchmark group, or all groups.
    bool fast = false; ///< Use one timed repetition while retaining all benchmark sections.
    bool print_timings = true;
    bool print_space = false;
    bool silent = false;
};

perf_run_options g_perf_options;

/// @internal Names of the disjoint groups used by the parallel perf runner.
static const char* const perf_groups[] = {
    "bit-core", "bit-scan", "bit-shift", "codec-encode", "codec-decode",
    "bit-enum", "bit-interval", "bit-logic", "sparse-transform",
    "sparse-access", "sparse-access-signed", "sparse-scan", "sparse-bfind", "sparse-bfind-large",
    "sparse-scan-signed", "sparse-scan-string", "sparse-serial",
    "sparse-gather", "float-serial", "rsc", "string",
    "float-plain-scan", "float-plain-results", "float-rsc-scan",
    "float-rsc-results", "float-compare-plain", "float-compare-rsc",
    "float-compare-extra", "mmap-global-1", "mmap-global-rest", "mmap-tail"
};

/// @internal Check whether a name identifies one independent perf group.
/// @param name Candidate group name.
/// @return True if the name occurs in the perf group table.
static
bool IsPerfGroup(const char* name)
{
    for (const char* group : perf_groups)
    {
        if (::strcmp(group, name) == 0)
            return true;
    } // for group
    return false;
}

/// @internal Check whether this process should execute a named group.
/// @param name Group assigned to a test section.
/// @return True for a full run or a matching selected group.
static
bool RunPerfGroup(const char* name)
{
    return !g_perf_options.group || ::strcmp(g_perf_options.group, name) == 0;
}

/// @internal Print command-line usage for the perf driver.
static
void PrintUsage(const char* app_name)
{
    cout << "Usage: " << app_name << " [options]" << endl
         << "Options:" << endl
         << "  -bench-kernels  Run focused SIMD bit-block kernel benchmarks." << endl
         << "  -bench-dense    Run focused dense bvector benchmarks." << endl
         << "  -bench-gap      Run focused GAP block benchmarks." << endl
         << "                  Focused workloads can be combined; without one, run the full suite." << endl
         << "  -bench-repeats N  Sweeps per focused sample (1..1000000000; default 200)." << endl
         << "  -bench-blocks N   Blocks per focused input (1..4096; default 64)." << endl
         << "  -bench-seed N     Focused input random seed (0..1000000000; default 1337)." << endl
         << "  --fast    Run each timed repetition once with smaller large fixtures." << endl
         << "  --group NAME  Run only one independent benchmark group." << endl
         << "  --list-groups  Print group names, one per line, and exit." << endl
         << "  -mem      Print memory, serialized-size, and mask statistics." << endl
         << "  -silent   Run correctness checks without timing or space output." << endl
         << "  -h, --help  Print this help and exit." << endl;
    cout << "Groups:";
    for (const char* group : perf_groups)
        cout << " " << group;
    cout << endl;
}

/// @internal Parse perf-driver command-line options.
static
bool ParseCommandLine(int argc, char* argv[])
{
    for (int i = 1; i < argc; ++i)
    {
        const char* arg = argv[i];
        if (::strcmp(arg, "-bench-kernels") == 0)
            g_perf_options.bench.kernels = true;
        else if (::strcmp(arg, "--fast") == 0)
            g_perf_options.fast = true;
        else if (::strcmp(arg, "--group") == 0)
        {
            if (++i == argc || !IsPerfGroup(argv[i]) || g_perf_options.group)
            {
                cerr << "Expected one valid group name after --group" << endl;
                exit(1);
            }
            g_perf_options.group = argv[i];
        }
        else if (::strcmp(arg, "--list-groups") == 0)
        {
            for (const char* group : perf_groups)
                cout << group << endl;
            return false;
        }
        else if (::strcmp(arg, "-bench-dense") == 0)
            g_perf_options.bench.dense = true;
        else if (::strcmp(arg, "-bench-gap") == 0)
            g_perf_options.bench.gap = true;
        else if (::strcmp(arg, "-bench-repeats") == 0 ||
                 ::strcmp(arg, "-bench-blocks") == 0 ||
                 ::strcmp(arg, "-bench-seed") == 0)
        {
            if (++i == argc) { cerr << "Missing value for " << arg << endl; exit(1); }
            char* end = 0;
            unsigned long n = std::strtoul(argv[i], &end, 10);
            if (!argv[i][0] || *end || argv[i][0] == '-' || n > 1000000000ul)
                { cerr << "Invalid value for " << arg << endl; exit(1); }
            if (::strcmp(arg, "-bench-seed") == 0) g_perf_options.bench.seed = unsigned(n);
            else if (::strcmp(arg, "-bench-blocks") == 0)
            {
                if (!n || n > 4096) { cerr << "Blocks must be 1..4096" << endl; exit(1); }
                g_perf_options.bench.blocks = unsigned(n);
            }
            else
            {
                if (!n) { cerr << "Repeats must be positive" << endl; exit(1); }
                g_perf_options.bench.repeats = unsigned(n);
            }
        }
        else if (::strcmp(arg, "-mem") == 0)
        {
            g_perf_options.print_space = true;
        }
        else if (::strcmp(arg, "-silent") == 0)
        {
            g_perf_options.silent = true;
            g_perf_options.print_timings = false;
            g_perf_options.print_space = false;
        }
        else if (::strcmp(arg, "--help") == 0 || ::strcmp(arg, "-h") == 0)
        {
            PrintUsage(argv[0]);
            return false;
        }
        else
        {
            cerr << "Unknown option: " << arg << endl;
            PrintUsage(argv[0]);
            exit(1);
        }
    }
    return true;
}

/// @internal Select the timed repetition count for the current run mode.
/// @param repeats Normal-mode repetition count.
/// @return One in fast mode, or the normal-mode count otherwise.
static
unsigned PerfRepeats(unsigned repeats)
{
    return g_perf_options.fast ? 1u : repeats;
}

/// @internal Run a measured section unless timing output is disabled.
template<class Func>
void RunTimed(const char* label, unsigned repeats, Func func)
{
    if (g_perf_options.print_timings)
    {
        bm::chrono_taker<> tt(cout, label, repeats);
        func();
    }
    else
    {
        func();
    }
}

typedef bm::bvector<> bvect;
typedef bm::str_sparse_vector<char, bvect, 8> str_svect_type;
typedef bm::str_sparse_vector<char, bvect, 8> str_sv_type;

float g_fl_cnt = 0;


// generate pseudo-random bit-vector, mix of compressed/non-compressed blocks
//
/// @internal Generate a pseudo-random bit-vector for low-level benchmarks.
static
void generate_bvector(bvect& bv, unsigned vector_max = 40000000, bool optimize = true)
{
    unsigned i, j;
    for (i = 0; i < vector_max;)
    {
        // generate bit-blocks
        {
            bvect::bulk_insert_iterator iit(bv);
            for (j = 0; j < 65535 * 10; i += 10, j++)
            {
                iit = i;
            }
        }
        if (i > vector_max)
            break;
        // generate GAP (compressed) blocks
        for (j = 0; j < 65535; i += 120, j++)
        {
            unsigned len = (unsigned)rand() % 64;
            bv.set_range(i, i + len);
            i += len;
            if (i > vector_max)
                break;
        }
    }
    if (optimize)
        bv.optimize();
}


/// @internal Fill both STL and BitMagic test sets with simple periodic values.
static
void SimpleFillSets(test_bitset* bset, 
                       bvect& bv,
                       unsigned min, 
                       unsigned max,
                       unsigned fill_factor,
                       bool set_flag=true)
{
    bv.init();
    for (unsigned i = min; i < max; i+=fill_factor)
    {
        if (bset)
            (*bset)[i] = set_flag;
        if (set_flag)
            bv.set_bit_no_check(i);
        else
            bv.clear_bit_no_check(i);
    } // for i
}


//
// Interval filling.
// 111........111111........111111..........11111111.......1111111...
//
/// @internal Fill test sets using repeated intervals.
static
void FillSetsIntervals(test_bitset* bset,
                       bvect& bv,
                       unsigned min = 0, 
                       unsigned max = BSIZE,
                       unsigned fill_factor = 10,
                       bool set_flag=true)
{
    while(fill_factor==0)
    {
        fill_factor=(unsigned)rand()%10;
    }

    unsigned i, j;
    unsigned factor = 10 * fill_factor;
    for (i = min; i < max; ++i)
    {
        unsigned len, end; 

        do
        {
            len = unsigned(rand()) % factor;
            end = i+len;
            
        } while (end >= max);
        for (j = i; j < end; ++j)
        {
            if (set_flag)
            {
                if (bset)
                    bset->set(j, true);
                bv[j]= true;
            }
            else
            {
                if (bset)
                    bset->set(j, false);
                bv[j] = false;
            }
                           
        } // j
        i = end;
        len = (unsigned)rand() % 10;

        i+=len;
        {
            for(unsigned k=0; k < 1000 && i < max; k+=3,i+=3)
            {
                if (set_flag)
                {
                    if (bset)
                        bset->set(i, true);
                    bv[i] = true;
                }
                else
                {
                    if (bset)
                        bset->set(j, false);
                    bv[j] = false;
                }
            }
        }

    } // for i

}

/// @internal Generate a sparse random bit-vector.
static
void generate_sparse_bvector(bvect& bv,
                             unsigned min = 0,
                             unsigned max = BSIZE,
                             unsigned fill_factor = 65536)
{
    bvect::bulk_insert_iterator iit(bv);
    unsigned ff = fill_factor / 10;
    for (unsigned i = min; i < max; i+= ff)
    {
        //bv.set(i);
        iit = i;
        ff += ff / 2;
        if (ff > fill_factor)
            ff = fill_factor / 10;
    }
    iit.flush();
}


/// @internal Generate a collection of synthetic bit-vectors.
static
void GenerateTestCollection(std::vector<bvect>* target,
                            unsigned count = 30,
                            unsigned vector_max = 40000000,
                            bool optimize = true)
{
    assert(target);
    bvect bv_common; // sub-vector common for all collection
    generate_sparse_bvector(bv_common, vector_max/10, vector_max, 250000);
    
    unsigned cnt1 = (count / 2);
    
    unsigned i = 0;
    
    for (i = 0; i < cnt1; ++i)
    {
        std::unique_ptr<bvect> bv (new bvect);
        generate_bvector(*bv, vector_max, optimize);
        *bv |= bv_common;
        if (optimize)
            bv->optimize();
        target->push_back(std::move(*bv));
    } // for
    
    unsigned fill_factor = 10;
    for (; i < count; ++i)
    {
        std::unique_ptr<bvect> bv (new bvect);
        
        FillSetsIntervals(0, *bv, vector_max/ 10, vector_max, fill_factor);
        *bv |= bv_common;

        target->push_back(std::move(*bv));
    } // for
}

/// @internal Generate deterministic strings for scanner benchmarks.
static
void GenerateTestStrCollection(std::vector<string>& str_coll, unsigned max_coll)
{
    string prefix = "az";
    string str;
    for (unsigned i = 0; i < max_coll; ++i)
    {
        str = prefix;
        str.append(to_string(i));
        str_coll.emplace_back(str);

        if (i % 1024 == 0) // generate new prefix
        {
            prefix.clear();
            unsigned prefix_len = (unsigned)rand() % 5;
            for (unsigned j = 0; j < prefix_len; ++j)
            {
                char cch = char('a' + (unsigned)rand() % 26);
                prefix.push_back(cch);
            } // for j
        }
    } // for i
}


static
void MemCpyTest()
{
    unsigned* m1 = new unsigned[BSIZE/32];
    unsigned* m2 = new unsigned[BSIZE/32];
    
    unsigned int i,j;

    if (!platform_test)
    {
    bm::chrono_taker<std::ostream> tt(cout, "Memory ADD transfer test", PerfRepeats(REPEATS * 4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        for (j = 0; j < BSIZE/32; j+=4)
        {
            m1[j+0] += m2[j+0];
            m1[j+1] += m2[j+1];
            m1[j+2] += m2[j+2];
            m1[j+3] += m2[j+3];
        }
    }
    }
    
    if (!platform_test)
    {
    bm::chrono_taker<std::ostream> tt(cout, "memcpy transfer test", PerfRepeats(REPEATS * 4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        memcpy(m1, m2, BSIZE/32 * sizeof(unsigned));
    }
    }
    
    delete [] m1;
    delete [] m2;
}

static
void BitCountTest()
{
    {
    bvect*  bv = new bvect();
    test_bitset*  bset = new test_bitset();
    unsigned value = 0;

    FillSetsIntervals(bset, *bv, 0, BSIZE, 10);
    {
        auto c0 = bset->count();
        auto c1 = bv->count();
        assert(c0 == c1);
        if (c0 != c1)
        {
            cerr << "Fill sets integrity failed!" << endl;
            exit(1);
        }
    }

    //if (!platform_test)
    {
        bm::chrono_taker<std::ostream> tt(cout, "bvector<>::count() ", PerfRepeats(REPEATS*10));
        for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
        {
            value+=bv->count();
        }
    }


    volatile unsigned* p = &value;
    unsigned c1;
    c1 = value = 0;
    c_acc+= c1;

    if (!platform_test)
    {
    bm::chrono_taker<std::ostream> tt(cout, "BitCount. Random bitvector (STL)", PerfRepeats(REPEATS*2));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*2); ++i)
    {    
        value += (unsigned)bset->count();
    }
    }

    (c1 = *p); c_acc += c1;
    
    c1 = value = 0;
    stringstream s;
    s << value << c1; // to fool the optimization

    bv->freeze();

    {
        bm::chrono_taker<std::ostream> tt(cout, "bvector<>::count() (RO)", PerfRepeats(REPEATS*10));
        for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
        {
            value+=bv->count();
        }
    }


    delete bset;
    delete bv;

    }
}

/// @internal Compare bit-list output produced by different enumeration paths.
static
void CheckBitList(const unsigned* bl1, unsigned bl1_cnt,
                  const unsigned* bl2, unsigned bl2_cnt)
{
    assert(bl1_cnt == bl2_cnt);
    if (bl1_cnt != bl2_cnt)
    {
        cerr << "Check list count failed!" << endl;
        exit(1);
    }
    for (unsigned i = 0; i < bl1_cnt; ++i)
    {
        assert(bl1[i] == bl2[i]);
        if (bl1[i] != bl2[i])
        {
            cerr << "BitList check failed!" << endl;
            exit(1);
        }
    }
}

static
void BitForEachTest()
{
    // setup the test data
    //
    unsigned value_to = 65536 * 64;
    size_t value = 0;
    unsigned* test_arr = new unsigned[value_to];
    {
        unsigned j=0;
        for (; j < value_to/3; ++j) // sparse
        {
            test_arr[j] = (1u << 25) | (1u << 7) | 2u | 4u;
            test_arr[++j] = 0;
        }
        for (; j < 2 * (value_to/3) ; ++j) // medium
            test_arr[j] = j;

        for (; j < value_to ; ++j) // dense
            test_arr[j] = ~0u & ~((7u << 25) | (19u << 7) | 2u | 4u);
    }

    // quick test
    {
        unsigned bit_list0[32];
        unsigned bit_list1[32];
        unsigned bit_list2[32];
        for (unsigned j = 0; j < value_to; ++j)
        {
            auto c0 = bm::bitscan_nibble(test_arr[j], bit_list0);
            auto c1 = bm::bitscan_popcnt(test_arr[j], bit_list1);
            auto c2 = bm::bitscan_bsf(test_arr[j], bit_list2);
            CheckBitList(bit_list0, c0, bit_list1, c1);
            CheckBitList(bit_list0, c0, bit_list2, c2);
        }
    }

    bm::id64_t sum1(0);
    if (platform_test)
    {
        unsigned bit_list[32];
        bm::chrono_taker<std::ostream> tt(cout, "BitScan-nibble (switch based)", PerfRepeats(REPEATS));

        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            for (unsigned j = 0; j < value_to; ++j)
            {
                sum1 += bm::bitscan_nibble(test_arr[j], bit_list);
            }
        }
    }
    #ifdef BM_NONSTANDARD_EXTENTIONS
    #ifdef __GNUC__
    bm::id64_t sum2(0);
    if (platform_test)
    {
        unsigned bit_list[32];
        bm::chrono_taker<std::ostream> tt(cout, "BitScan-nibble (GCC goto)", PerfRepeats(REPEATS));

        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            for (unsigned j = 0; j < value_to; ++j)
            {
                sum2 += bm::bitscan_nibble_gcc(test_arr[j], bit_list);
            }
        }
    }
    assert(sum1 == sum2);
    #endif
    #endif

    bm::id64_t sum3(0);
    {
        unsigned bit_list[32];
        bm::chrono_taker<std::ostream> tt(cout, "BitScan-POPCNT ", PerfRepeats(REPEATS));
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            for (unsigned j = 0; j < value_to; j+=2)
            {
                sum3 += bm::bitscan_popcnt(test_arr[j], bit_list);
                sum3 += bm::bitscan_popcnt(test_arr[j+1], bit_list);
            }
        }
    }
    assert(sum1 == sum3);
    sum3 = 0;
    {
        unsigned bit_list[64];
        bm::chrono_taker<std::ostream> tt(cout, "BitScan-POPCNT-64 ", PerfRepeats(REPEATS));
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            for (unsigned j = 0; j < value_to; j+=2)
            {
                bm::id64_t w0 = test_arr[j];
                bm::id64_t w1 = test_arr[j+1];
                bm::id64_t w = w0 | (w1 << 32);
                sum3 += bm::bitscan_popcnt64(w, bit_list);
            }
        }
    }
    assert(sum1 == sum3);


    bm::id64_t sum4(0);
    {
        unsigned bit_list[32];
        bm::chrono_taker<std::ostream> tt(cout, "BitScan-BSF ", PerfRepeats(REPEATS));
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            for (unsigned j = 0; j < value_to; j+=2)
            {
                sum4 += bm::bitscan_bsf(test_arr[j], bit_list);
                sum4 += bm::bitscan_bsf(test_arr[j+1], bit_list);
            }
        }
    }
    assert(sum1 == sum4);
    sum4 = 0;

    {
        unsigned bit_list[32];
        bm::chrono_taker<std::ostream> tt(cout, "BitScan-BSF-64 ", PerfRepeats(REPEATS));
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            for (unsigned j = 0; j < value_to; j+=2)
            {
                bm::id64_t w0 = test_arr[j];
                bm::id64_t w1 = test_arr[j+1];
                bm::id64_t w = w0 | (w1 << 32);
                sum4 += bm::bitscan_bsf64(w, bit_list);
            }
        }
    }
    assert(sum1 == sum4);

    g_fl_cnt += float(value); // to fool some smart compilers like ICC using global

    delete [] test_arr;
}

static
void WordSelectTest()
{
    const unsigned test_size = g_perf_options.fast ? 1024u : 50000000u;

    std::vector<bm::id64_t> vect_v(test_size);
    std::vector<unsigned> vect_cnt(test_size);
    std::vector<std::pair<unsigned, unsigned> > vect_cnt32(test_size);
    std::vector<unsigned> vect_r1(test_size);
    std::vector<unsigned> vect_r2(test_size);
    std::vector<std::pair<unsigned, unsigned> > vect_r2_32(test_size);

    for (unsigned i = 0; i < test_size; ++i)
    {
        unsigned w;
        bm::id64_t w64;
        do
        {
            w = unsigned(rand());
            if (i % 3 == 0)
                w64 = w << rand()%2048;
            else
            if (i % 4 == 0)
                w64 = bm::id64_t(w) | (bm::id64_t(w) << 32);
            else
                w64 = bm::id64_t(w) | (0xFFAull << 33ull);
        } while (!w64);
        
        if (i % 3 == 0)
            w64 = w << rand()%32;
        else
        if (i % 4 == 0)
            w64 = w | (bm::id64_t(w) << 32);
        else
            w64 = w | (1ull << 60);
        
        unsigned bc = bm::word_bitcount64(w64);
        
        vect_v[i] = w64;
        vect_cnt[i] = bc;
        unsigned w0 = unsigned(w64);
        unsigned w1 = unsigned(w64 >> 32);
        vect_cnt32[i].first = bm::word_bitcount64(w0);
        vect_cnt32[i].second = bm::word_bitcount64(w1);
    }
    
    {
        bm::chrono_taker<std::ostream> tt(cout, "select64 linear", 1);
        for (unsigned i = 0; i < vect_v.size(); ++i)
        {
            bm::id64_t w64 = vect_v[i];
            unsigned bc = vect_cnt[i];
            if (bc)
            {
                for (unsigned j = 1; j <= bc; ++j)
                {
                    unsigned idx = bm::word_select64_linear(w64, j);
                    vect_r1[i] = idx;
                }
            }
            else
            {
                vect_r1[i] = 0;
            }
        }
    }

    {
        bm::chrono_taker<std::ostream> tt(cout, "select64 bitscan_popcnt", 1);
        for (unsigned i = 0; i < vect_v.size(); ++i)
        {
            bm::id64_t w64 = vect_v[i];
            unsigned bc = vect_cnt[i];
            if (bc)
            {
                for (unsigned j = 1; j <= bc; ++j)
                {
                    unsigned idx = bm::word_select64_bitscan_popcnt(w64, j);
                    vect_r2[i] = idx;
                }
            }
            else
            {
                vect_r2[i] = 0;
            }
        }
    }
    {
        bm::chrono_taker<std::ostream> tt(cout, "select64 bitscan_tz", 1);
        for (unsigned i = 0; i < vect_v.size(); ++i)
        {
            bm::id64_t w64 = vect_v[i];
            unsigned bc = vect_cnt[i];
            if (bc)
            {
                for (unsigned j = 1; j <= bc; ++j)
                {
                    unsigned idx = bm::word_select64_bitscan_tz(w64, j);
                    vect_r2[i] = idx;
                }
            }
            else
            {
                vect_r2[i] = 0;
            }
        }
    }

    {
        bm::chrono_taker<std::ostream> tt(cout, "select32 bitscan_popcnt", 1);
        for (unsigned i = 0; i < vect_v.size(); ++i)
        {
            bm::id64_t w64 = vect_v[i];
            unsigned w0 = unsigned(w64);
            unsigned w1 = unsigned(w64 >> 32);
            unsigned bc0 = vect_cnt32[i].first;
            unsigned bc1 = vect_cnt32[i].second;
            if (bc0)
            {
                for (unsigned j = 1; j <= bc0; ++j)
                {
                    unsigned idx = bm::word_select32_bitscan_popcnt(w0, j);
                    vect_r2_32[i].first = idx;
                }
            }
            else
            {
                vect_r2_32[i].first = 0;
            }
            if (bc1)
            {
                for (unsigned j = 1; j <= bc1; ++j)
                {
                    unsigned idx = bm::word_select32_bitscan_popcnt(w1, j);
                    vect_r2_32[i].second = idx;
                }
            }
            else
            {
                vect_r2_32[i].second = 0;
            }
        }
    }

    {
        bm::chrono_taker<std::ostream> tt(cout, "select32 bitscan_tz", 1);
        for (unsigned i = 0; i < vect_v.size(); ++i)
        {
            bm::id64_t w64 = vect_v[i];
            unsigned w0 = unsigned(w64);
            unsigned w1 = unsigned(w64 >> 32);
            unsigned bc0 = vect_cnt32[i].first;
            unsigned bc1 = vect_cnt32[i].second;
            if (bc0)
            {
                for (unsigned j = 1; j <= bc0; ++j)
                {
                    unsigned idx = bm::word_select32_bitscan_tz(w0, j);
                    vect_r2_32[i].first = idx;
                }
            }
            else
            {
                vect_r2_32[i].first = 0;
            }
            if (bc1)
            {
                for (unsigned j = 1; j <= bc1; ++j)
                {
                    unsigned idx = bm::word_select32_bitscan_tz(w1, j);
                    vect_r2_32[i].second = idx;
                }
            }
            else
            {
                vect_r2_32[i].second = 0;
            }
        }
    }


#ifdef BMBMI1OPT
    std::vector<unsigned> vect_r3(test_size);
    std::vector<unsigned> vect_r4(test_size);

    {
        bm::chrono_taker<> tt(cout, "select64 BMI1 lead-zero", 1);
        for (unsigned i = 0; i < vect_v.size(); ++i)
        {
            bm::id64_t w64 = vect_v[i];
            unsigned bc = vect_cnt[i];
            if (bc)
            {
                for (unsigned j = 1; j <= bc; ++j)
                {
                    unsigned idx = bm::bmi1_select64_lz(w64, j);
                    vect_r3[i] = idx;
                }
            }
            else
            {
                vect_r3[i] = 0;
            }
        }
    }
    
    {
        bm::chrono_taker<std::ostream> tt(cout, "select64 BMI1 bitscan", 1);
        for (unsigned i = 0; i < vect_v.size(); ++i)
        {
            bm::id64_t w64 = vect_v[i];
            unsigned bc = vect_cnt[i];
            if (bc)
            {
                for (unsigned j = 1; j <= bc; ++j)
                {
                    unsigned idx = bm::bmi1_select64_tz(w64, j);
                    vect_r4[i] = idx;
                }
            }
            else
            {
                vect_r4[i] = 0;
            }
        }
    }
#endif

#ifdef BMBMI2OPT
    std::vector<unsigned> vect_r5(test_size);

    {
        bm::chrono_taker<std::ostream> tt(cout, "select64 BMI2 pdep", 1);
        for (unsigned i = 0; i < vect_v.size(); ++i)
        {
            bm::id64_t w64 = vect_v[i];
            unsigned bc = vect_cnt[i];
            if (bc)
            {
                for (unsigned j = 1; j <= bc; ++j)
                {
                    unsigned idx = bm::bmi2_select64_pdep(w64, j);
                    vect_r5[i] = idx;
                }
            }
            else
            {
                vect_r5[i] = 0;
            }
        }
    }
    
#endif


    // validation
    //
    for (unsigned i = 0; i < vect_v.size(); ++i)
    {
        auto r1 = vect_r1[i];
        auto r2 = vect_r2[i];
        
        if (r1 != r2)
        {
            std::cerr << "WordSelect64 error(1) at: " << i << std::endl;
            exit(1);
        }
#ifdef BMBMI1OPT
        auto r3 = vect_r3[i];
        auto r4 = vect_r4[i];

        if (r1 != r3)
        {
            std::cerr << "WordSelect64 BMI1 error(3) at: " << i << std::endl;
            exit(1);
        }
        if (r1 != r4)
        {
            std::cerr << "WordSelect64 BMI1 error(4) at: " << i << std::endl;
            exit(1);
        }
#endif

#ifdef BMBMI2OPT
        auto r5 = vect_r5[i];

        if (r1 != r5)
        {
            std::cerr << "WordSelect64 BMI2 error(5) at: " << i << std::endl;
            exit(1);
        }
#endif

    }

}

static
void BitCountSparseTest()
{
    bvect*  bv = new bvect();
    test_bitset*  bset = new test_bitset();
    size_t value = 0, c1, value2(0);
    size_t value_t = 0, value2_t = 0;
    volatile size_t* p = &value;

    SimpleFillSets(bset, *bv, 0, BSIZE, 130);
    bv->set_range(65536, 65536*3); // create a dense area of FULL blocks
/*
    {
        bm::chrono_taker<std::ostream> tt(cout, "BitCount: Sparse bitset ", REPEATS*10);
        for (unsigned i = 0; i < REPEATS*10; ++i)
        {    
            value += bv->count();
        }
    }
*/
    if (!platform_test)
    {
        bm::chrono_taker<std::ostream> tt(cout, "BitCount: Sparse bitset (STL)", PerfRepeats(REPEATS*10));
        for (unsigned int i = 0; i < PerfRepeats(REPEATS*10); ++i)
        {    
            value += bset->count();
        }
    }

    c1 = *p;
    ::memcpy(&c_acc, &c1, sizeof(c1)); // to trick static anal.and optimizer
    value = c1 = 0;

    bvect*  bv_c = new bvect(*bv);


    std::vector<bvect::size_type> sample_vec;
    sample_vec.reserve(g_perf_options.fast ? size_t(bv->count()) * 2 : BSIZE * 2);
    {
        auto en = bv->get_enumerator(0);
        auto prev = *en;
        for (; en.valid(); ++en)
        {
            auto v = *en;
            sample_vec.push_back(v);
            if (prev+1 != v)
                sample_vec.push_back(prev);
            prev = v;
        }
        std::random_device rd;
        std::mt19937 g(rd());
        std::shuffle(sample_vec.begin(), sample_vec.end(), g);
    }


    BM_DECLARE_TEMP_BLOCK(tb)
    bv->optimize(tb);
    {
    bvect::statistics st;
    bv->calc_stat(&st);
    assert(st.gap_blocks);
    assert(!st.bit_blocks);
    }

    {
    bvect::statistics st_c;
    bv_c->calc_stat(&st_c);
    assert(st_c.gap_blocks == 0);
    assert(st_c.bit_blocks > 0);
    }

/*
    {
        bm::chrono_taker<std::ostream> tt(cout, "BitCount: (GAP) Sparse bitset", PerfRepeats(REPEATS*100));
        for (unsigned i = 0; i < PerfRepeats(REPEATS*100); ++i)
        {    
            value3 += bv->count();
        }
    }
*/

    std::unique_ptr<bvect::rs_index_type> bc_arr(new bvect::rs_index_type());
    bv->build_rs_index(bc_arr.get());

    std::unique_ptr<bvect::rs_index_type> bc_arr_c(new bvect::rs_index_type());
    bv_c->build_rs_index(bc_arr_c.get());



    unsigned rs_max = PerfRepeats(100);


    {
        bm::chrono_taker<std::ostream> tt(cout, "count_to(): (RS-index) (GAP) bitset", rs_max);
        for (unsigned j = 0; j < rs_max; j++)
        {
            for (size_t i = 0; i < sample_vec.size(); ++i)
            {
                auto idx = sample_vec[i];
                value += bv->count_to_test(idx, *bc_arr);
            }
        }
    }

    {
        bm::chrono_taker<std::ostream> tt(cout, "count_to_test(): (RS-index) (GAP) bitset", rs_max);
        for (unsigned j = 0; j < rs_max; j++)
        {
            for (size_t i = 0; i < sample_vec.size(); ++i)
            {
                auto idx = sample_vec[i];
                value_t += bv->count_to_test(idx, *bc_arr);
            }
        }
    }

    {
        bm::chrono_taker<std::ostream> tt(cout, "count_to(): (RS-index) (BITS) bitset", rs_max);
        for (unsigned j = 0; j < rs_max; j++)
        {
            for (size_t i = 0; i < sample_vec.size(); ++i)
            {
                auto idx = sample_vec[i];
                value2 += bv_c->count_to(idx, *bc_arr_c);
            }
        }
        assert(value == value2);
        assert(value);
    }

    {
        bm::chrono_taker<std::ostream> tt(cout, "count_to_test(): (RS-index) (BITS) bitset", rs_max);
        for (unsigned j = 0; j < rs_max; j++)
        {
            for (size_t i = 0; i < sample_vec.size(); ++i)
            {
                auto idx = sample_vec[i];
                value2_t += bv_c->count_to_test(idx, *bc_arr_c);
            }
        }

        assert(value_t == value2_t);
        assert(value_t);
    }


    // validation
    {
        bm::chrono_taker<std::ostream> tt(cout, "count_to(): (RS-index) (GAP+BITS) bitset", rs_max);
        for (unsigned j = 0; j < rs_max; j++)
        {
            for (size_t i = 0; i < sample_vec.size(); ++i)
            {
                auto idx = sample_vec[i];
                auto cnt   = bv->count_to(idx, *bc_arr);
                auto cnt_c = bv_c->count_to(idx, *bc_arr_c);

                if(cnt != cnt_c)
                {
                    std::cerr << "Error in count_to()!" << std::endl;
                    assert(0); exit(1);
                }
            }
        }
    }

    bv->freeze();
    bv_c->freeze();

    {
        bm::chrono_taker<std::ostream> tt(cout, "count_to(): (RS-index) (GAP+BITS) bitset (RO) ", rs_max);
        for (unsigned j = 0; j < rs_max; j++)
        {
            for (size_t i = 0; i < sample_vec.size(); ++i)
            {
                auto idx = sample_vec[i];
                auto cnt   = bv->count_to(idx, *bc_arr);
                auto cnt_c = bv_c->count_to(idx, *bc_arr_c);

                if(cnt != cnt_c)
                {
                    std::cerr << "Error in count_to() (RO)!" << std::endl;
                    assert(0); exit(1);
                }
            }
        }
    }

    delete bv;
    delete bv_c;
    delete bset;
}

/// @internal Swap two logical bits using a temporary value.
template<class BV>
void swap_bits(BV& bv, typename BV::size_type i1, typename BV::size_type i2)
{
    auto b1 = bv.test(i1);
    auto b2 = bv.test(i2);
    if (b1 != b2)
    {
        bv.set(i1, b2);
        bv.set(i2, b1);
    }
}

static
void BitSwapTest()
{
    unique_ptr<bvect>  bv0(new bvect());
    unique_ptr<bvect>  bv1(new bvect());
    unique_ptr<bvect>  bv2(new bvect());
    unique_ptr<test_bitset>  bset0(new test_bitset());
    unique_ptr<test_bitset>  bset1(new test_bitset());
    unique_ptr<test_bitset>  bset2(new test_bitset());

    SimpleFillSets(bset0.get(), *bv0, 0, BSIZE, 9530);
    SimpleFillSets(bset1.get(), *bv1, 0, BSIZE, 1000);
    SimpleFillSets(bset2.get(), *bv2, 0, BSIZE, 120);

    bv1->optimize();
    bv2->optimize();

    const unsigned repeats = PerfRepeats(REPEATS * 100000);

    std::vector<unsigned> idx;
    for (unsigned i = 0; i < repeats; ++i)
    {
        idx.push_back(unsigned(rand_dis(gen)));
    }



    unique_ptr<bvect>  bv0c(new bvect(*bv0));
    unique_ptr<bvect>  bv1c(new bvect(*bv1));
    unique_ptr<bvect>  bv2c(new bvect(*bv2));

#if 1
    {
        bm::chrono_taker<std::ostream> tt(cout, "naive swap(i1, i2) (BIT+GAP) ", repeats);
        unsigned j = repeats-1;
        for (unsigned i = 0; i < repeats; ++i, --j)
        {
            unsigned idx1 = idx[i];
            unsigned idx2 = idx[j];
            swap_bits(*bv0c, idx1, idx2);
            swap_bits(*bv1c, idx1, idx2);
            swap_bits(*bv2c, idx1, idx2);
        }
    }
#endif

    {
        bm::chrono_taker<std::ostream> tt(cout, "bvector<>::swap(i1, i2) (BIT+GAPS) ", repeats);
        unsigned j = repeats-1;
        for (unsigned i = 0; i < repeats; ++i, --j)
        {
            unsigned idx1 = idx[i];
            unsigned idx2 = idx[j];
            bv0->swap(idx1, idx2);
            bv1->swap(idx1, idx2);
            bv2->swap(idx1, idx2);
        }
    }
//return;
    bool eq;
    eq = bv0c->equal(*bv0);
    if (!eq)
    {
        cerr << "swap 0 integrity check failed!" << endl;
        assert(0); exit(1);
    }
    eq = bv1c->equal(*bv1);
    if (!eq)
    {
        cerr << "swap 1 integrity check failed!" << endl;
        assert(0); exit(1);
    }
    eq = bv2c->equal(*bv2);
    if (!eq)
    {
        cerr << "swap 2 integrity check failed!" << endl;
        assert(0); exit(1);
    }

}

static
void BitTestSparseTest()
{
    unique_ptr<bvect>  bv0(new bvect());
    unique_ptr<bvect>  bv1(new bvect());
    unique_ptr<bvect>  bv2(new bvect());
    unique_ptr<test_bitset>  bset0(new test_bitset());
    unique_ptr<test_bitset>  bset1(new test_bitset());
    unique_ptr<test_bitset>  bset2(new test_bitset());

    const unsigned repeats = PerfRepeats(REPEATS * 300000);

    size_t value = 0;

    SimpleFillSets(bset0.get(), *bv0, 0, BSIZE, 9530);
    SimpleFillSets(bset1.get(), *bv1, 0, BSIZE, 1000);
    SimpleFillSets(bset2.get(), *bv2, 0, BSIZE, 120);

    std::vector<unsigned> idx;
    idx.resize(repeats);
    for (unsigned i = 0; i < repeats; ++i)
        idx.push_back(unsigned(rand_dis(gen)));


    {
        bm::chrono_taker<std::ostream> tt(cout, "BitTest: bvector<>::test() (BIT) ", repeats);
        for (unsigned i = 0; i < repeats; ++i)
        {
            unsigned id = idx[i];
            value += bv0->test(id);
            value += bv1->test(id);
            value += bv2->test(id);
        }
    }


    size_t value2 = 0;

    BM_DECLARE_TEMP_BLOCK(tb)
    bv0->optimize(tb);
    bv1->optimize(tb);
    bv2->optimize(tb);

    {
        bm::chrono_taker<std::ostream> tt(cout, "BitTest: bvector<>::test() (GAP) ", repeats);
        for (unsigned i = 0; i < repeats; ++i)
        {
            unsigned id = idx[i];
            value2 += bv0->test(id);
            value2 += bv1->test(id);
            value2 += bv2->test(id);
        }
    }
    assert(value == value2);

}

static
void BitSetConditionalTest()
{
    const unsigned repeats = PerfRepeats(10);
    std::random_device rd;
    std::mt19937 g(rd());

    std::vector<bvect::size_type> idx_vect;
    const bvect::size_type index_limit = g_perf_options.fast ? 100000u : bm::id_max-256;
    for (bvect::size_type i = 0; i < index_limit; i+=100)
        idx_vect.push_back(i);

    std::shuffle(idx_vect.begin(), idx_vect.end(), g);

    {
        bvect bv2(bm::BM_BIT);
        bv2.invert();
        bvect bv3(bm::BM_GAP);
        bv3.invert();

        {
            bm::chrono_taker<std::ostream> tt(cout, "BitSetConditional: bvector<>::set_bit_conditional() (BIT) ", repeats);
            for (bvect::size_type i = 0; i < idx_vect.size(); ++i)
            {
                auto idx = idx_vect[i];
                bool changed = bv2.set_bit_conditional(idx, false, true);
                if (!changed) {
                    cout << "Conditional bit set failed. " << i << endl;
                    exit(1);
                }
                changed = bv2.set_bit_conditional(idx, false, true);
                if (changed) {
                    cout << "Conditional bit set failed. " << i << endl;
                    exit(1);
                }
            } // for
        }
        unsigned c = 0;
        {
            bv2.invert();
            auto cnt = bv2.count();
            c+=cnt;
            assert(cnt == idx_vect.size());
            bv2.clear(true);
        }
        {
            bm::chrono_taker<std::ostream> tt(cout, "BitSetConditional: bvector<>::set_bit_conditional() (GAP) ", repeats);
            for (bvect::size_type i = 0; i < idx_vect.size(); ++i)
            {
                auto idx = idx_vect[i];
                bool changed = bv3.set_bit_conditional(idx, false, true);
                if (!changed) {
                    cout << "Conditional bit set failed. " << i << endl;
                    exit(1);
                }
                changed = bv3.set_bit_conditional(idx, false, true);
                if (changed) {
                    cout << "Conditional bit set failed. " << i << endl;
                    exit(1);
                }
            } // for
        }
        {
            bv3.invert();
            auto cnt = bv3.count();
            c+=cnt;
            assert(cnt == idx_vect.size());
        }
        if (!c) // this is to fool compiler from de-optimizing
            cout << "\r";
    }
}


static
void EnumeratorGoToTest()
{
    unique_ptr<bvect>  bv0(new bvect());
    unique_ptr<bvect>  bv1(new bvect());
    unique_ptr<bvect>  bv2(new bvect());
    unique_ptr<test_bitset>  bset0(new test_bitset());
    unique_ptr<test_bitset>  bset1(new test_bitset());
    unique_ptr<test_bitset>  bset2(new test_bitset());

    const unsigned repeats = PerfRepeats(REPEATS * 300000);

    bm::id64_t value = 0;

    SimpleFillSets(bset0.get(), *bv0, 0, BSIZE, 512);
    SimpleFillSets(bset1.get(), *bv1, 0, BSIZE, 256);
    SimpleFillSets(bset2.get(), *bv2, 0, BSIZE, 120);

    std::vector<unsigned> idx;
    idx.resize(repeats);
    for (unsigned i = 0; i < repeats; ++i)
    {
        idx.push_back(unsigned(rand_dis(gen)));
    }


    {
        bm::chrono_taker<std::ostream> tt(cout, "Enumerator at BIT pos:  ", repeats);
        for (unsigned i = 0; i < repeats; ++i)
        {
            unsigned id = idx[i];
            bvect::enumerator en0 = bv0->get_enumerator(id);
            bvect::enumerator en1 = bv1->get_enumerator(id);
            bvect::enumerator en2 = bv2->get_enumerator(id);

            value += *en0;
            value += *en1;
            value += *en2;
        }
    }

    bm::id64_t value2 = 0;

    BM_DECLARE_TEMP_BLOCK(tb)
    bv0->optimize(tb);
    bv1->optimize(tb);
    bv2->optimize(tb);

    {
        bm::chrono_taker<std::ostream> tt(cout, "Enumerator at GAP pos: ", repeats);
        for (unsigned i = 0; i < repeats; ++i)
        {
            unsigned id = idx[i];
            bvect::enumerator en0 = bv0->get_enumerator(id);
            bvect::enumerator en1 = bv1->get_enumerator(id);
            bvect::enumerator en2 = bv2->get_enumerator(id);

            value2 += *en0;
            value2 += *en1;
            value2 += *en2;
        }
    }
    assert(value == value2);
}


static
void BitCompareTest()
{
    {
    bvect*  bv1 = new bvect();
    bvect*  bv2 = new bvect();
    test_bitset*  bset = new test_bitset();
        int value = 0; (void)value;

    SimpleFillSets(bset, *bv1, 0, BSIZE, 10);
    SimpleFillSets(bset, *bv2, 0, BSIZE, 10);

    {
    bm::chrono_taker<std::ostream> tt(cout, "BitCompare: Random bitvector", PerfRepeats(REPEATS*10));
    for (unsigned int i = 0; i < PerfRepeats(REPEATS*10); ++i)
    {    
        value+=bv1->compare(*bv2);
    }
    }

    delete bset;
    delete bv1;
    delete bv2;

    }

    if (platform_test) return;

    unsigned cnt = PerfRepeats(REPEATS * 100000);
    unsigned* arr1 = new unsigned[cnt];
    unsigned* arr2 = new unsigned[cnt];

    unsigned i;
    for (i = 0; i < cnt; ++i)
    {
        if ((rand() % 10) == 0)
        {
            arr1[i] = 0;
        }
        else 
        {
            arr1[i] = unsigned(rand());
            arr2[i] = unsigned(rand());
        }
    }

    {
    bm::chrono_taker<std::ostream> tt(cout, "wordcmp complex: Random words comparison", cnt);

    for (i = 0; i < cnt; ++i)
    {    
        int res2 = bm::wordcmp(arr1[i], arr2[i]);
        int res = bm::wordcmp0(arr1[i], arr2[i]);

        if (res != res2)
        {
            cerr << "Incorrect result ! " << arr1[i] 
                 << "<=>" << arr2[i] << " res=" << res <<
                 endl;
            exit(1);
        }
    }
    }

    int c = 0;
    volatile void* p = &c;

    {
    bm::chrono_taker<std::ostream> tt(cout, "wordcmp0. Random words comparison", cnt);
    for (i = 0; i < cnt; ++i)
    {    
        c += bm::wordcmp0(arr1[i], arr2[i]);
    }
    }


    {
    bm::chrono_taker<std::ostream> tt(cout, "wordcmp. Random words comparison", cnt);
    for (i = 0; i < cnt; ++i)
    {    
        c += bm::wordcmp(arr1[i], arr2[i]);
    }
    }

    c = 0;;

    delete [] arr1;
    delete [] arr2;

    if (p)
        g_fl_cnt += 10.0f; // to fool some smart compilers like ICC using global

}

unsigned long long g_acc = 0;
extern "C" {
    static
    int bit_visitor_func(void* handle_ptr, bm::id_t bit_idx)
    {
        std::vector<bvect::size_type>* vp = (std::vector<bm::id_t>*)handle_ptr;
        (void)vp;
        //vp->push_back(bit_idx);
        g_acc += bit_idx;
        return 0;
    }
} // extern C


static
void FindTest()
{
    bvect                 bv1, bv2, bv3, bv4;
    bvect                 bv_empty;
    test_bitset*  bset = new test_bitset();
    
    bv_empty[1] = true;
    bv_empty[1] = false;
    bv_empty[100000000] = true;
    bv_empty[100000000] = false;
    
    SimpleFillSets(bset, bv1, 0, BSIZE/2, 3);
    SimpleFillSets(bset, bv1, 0, BSIZE/2, 4);
    SimpleFillSets(bset, bv1, 0, BSIZE/2, 5);
    
    FillSetsIntervals(bset, bv2, 0, BSIZE/2, 8);
    FillSetsIntervals(bset, bv3, 0, BSIZE/2, 12);
    FillSetsIntervals(bset, bv4, 0, BSIZE/2, 120);
    
    unsigned i;
    unsigned pos_sum = 0;
    {
        bm::chrono_taker<std::ostream> tt(cout, "bvector<>::find_reverse()", PerfRepeats(REPEATS*100));
        for (i = 0; i < PerfRepeats(REPEATS*100); ++i)
        {
            bm::id_t pos;
            bool found;
            found = bv1.find_reverse(pos);
            if (found)
                pos_sum += pos;
            found = bv2.find_reverse(pos);
            if (found)
                pos_sum += pos;
            found = bv3.find_reverse(pos);
            if (found)
                pos_sum += pos;
            found = bv4.find_reverse(pos);
            if (found)
                pos_sum += pos;
            found = bv_empty.find_reverse(pos);
            if (!found)
                pos_sum += pos;
            else
            {
                cerr << "incorrect find result!" << endl;
                exit(1);
            }
        }
    }
    g_fl_cnt += float(pos_sum); // to fool some smart compilers like ICC using global

    {
        bm::chrono_taker<std::ostream> tt(cout, "bvector<>::find()", PerfRepeats(REPEATS*100));
        for (i = 0; i < PerfRepeats(REPEATS*100); ++i)
        {
            bm::id_t pos;
            bool found;
            found = bv1.find(0, pos);
            if (found)
                pos_sum += pos;
            found = bv2.find(0, pos);
            if (found)
                pos_sum += pos;
            found = bv3.find(0, pos);
            if (found)
                pos_sum += pos;
            found = bv4.find(0, pos);
            if (found)
                pos_sum += pos;
            found = bv_empty.find(0, pos);
            if (!found)
                pos_sum += pos;
            else
            {
                cerr << "incorrect find result!" << endl;
                exit(1);
            }
        }
    }

    delete bset;
}

static
void EnumeratorTest()
{
    bvect                 bv1, bv2, bv3, bv4;
    bvect::statistics     st1, st2, st3, st4;;
    std::vector<bvect::size_type> v1,  v2,  v3,  v4;
    
    {
        test_bitset*  bset = 0;// new test_bitset();

        SimpleFillSets(bset, bv1, 0, BSIZE / 2, 3);
        SimpleFillSets(bset, bv1, 0, BSIZE / 2, 4);
        SimpleFillSets(bset, bv1, 0, BSIZE / 2, 5);

        //delete bset;
    }

    FillSetsIntervals(nullptr, bv2, 0, BSIZE/2, 8);
    FillSetsIntervals(nullptr, bv3, 0, BSIZE/2, 12);
    FillSetsIntervals(nullptr, bv4, 0, BSIZE/2, 120);

    bv1.calc_stat(&st1);
    bv2.calc_stat(&st2);
    bv3.calc_stat(&st3);
    bv4.calc_stat(&st4);


    unsigned i;

    {
        unsigned long long acc = 0; (void)acc;
        bm::chrono_taker<std::ostream> tt(cout, "bvector<>::enumerator", PerfRepeats(REPEATS/10));
        for (i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            {
                bvect::enumerator en = bv1.first();
                for (;en.valid();++en)
                {
                    auto v = *en;
                    acc += v;
                }
            }
            {
                bvect::enumerator en = bv2.first();
                for (;en.valid();++en)
                {
                    auto v = *en;
                    acc ^= v;
                }
            }
            {
                bvect::enumerator en = bv3.first();
                for (;en.valid();++en)
                {
                    auto v = *en;
                    acc += v;
                }
            }
            {
                bvect::enumerator en = bv4.first();
                for (;en.valid();++en)
                {
                    auto v = *en;
                    acc ^= v;
                }
            }

        } // for REPEATS
    }
    


    // -----------------------------------------------
    {
        unsigned long long acc = 0; (void)acc;

        bm::chrono_taker<std::ostream> tt(cout, "bvector<>::get_next()", PerfRepeats(REPEATS/10));
        for (i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            if (bv1.any())
            {
                unsigned v = bv1.get_first();
                do
                {
                    v = bv1.get_next(v);
                    acc += v;
                    //v1.push_back(v);
                } while(v);
            }

            if (bv2.any())
            {
                unsigned v = bv2.get_first();
                do
                {
                    v = bv2.get_next(v);
                    acc ^= v;
                } while(v);
            }
            if (bv3.any())
            {
                unsigned v = bv3.get_first();
                do
                {
                    v = bv3.get_next(v);
                    acc += v;
                } while(v);
            }
            if (bv4.any())
            {
                unsigned v = bv4.get_first();
                do
                {
                    v = bv4.get_next(v);
                    acc ^= v;
                } while(v);
            }
        } // for REPEATS
    }

    // -----------------------------------------------
    
    
    {
        bm::chrono_taker<std::ostream> tt(cout, "bm::visit_each_bit()", PerfRepeats(REPEATS/10));
        for (i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            bm::visit_each_bit(bv1, (void*)&v1, bit_visitor_func);
            bm::visit_each_bit(bv2, (void*)&v2, bit_visitor_func);
            bm::visit_each_bit(bv3, (void*)&v3, bit_visitor_func);
            bm::visit_each_bit(bv4, (void*)&v4, bit_visitor_func);

        } // for REPEATS

    }

    bv1.freeze();
    bv2.freeze();
    bv3.freeze();
    bv4.freeze();

    {
        bm::chrono_taker<std::ostream> tt(cout, "bm::visit_each_bit() (RO)", PerfRepeats(REPEATS/10));
        for (i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            bm::visit_each_bit(bv1, (void*)&v1, bit_visitor_func);
            bm::visit_each_bit(bv2, (void*)&v2, bit_visitor_func);
            bm::visit_each_bit(bv3, (void*)&v3, bit_visitor_func);
            bm::visit_each_bit(bv4, (void*)&v4, bit_visitor_func);
        } // for REPEATS
    }

    
    // -----------------------------------------------


}

static
void EnumeratorTestGAP()
{
    bvect*  bv = new bvect();
    test_bitset*  bset = new test_bitset();
    unsigned i;

    SimpleFillSets(bset, *bv, 0, BSIZE, 2500);
    bv->optimize();

    unsigned k = 1;
    unsigned cnt = 0;
    {
    bm::chrono_taker<std::ostream> tt(cout, "bvector<>::get_next() (GAP) ", PerfRepeats(REPEATS*10*(k+1)));
    for (i = 0; i < PerfRepeats(REPEATS*10*(k+1)); ++i)
    {
        if (bv->any())
        {
            unsigned v = bv->get_first();
            do
            {
                v = bv->get_next(v);
                cnt += v;
            } while (v);
        }
    }
    }

    unsigned v = 0;
    {
    bm::chrono_taker<std::ostream> tt(cout, "bvector<>::enumerator (GAP) ", PerfRepeats(REPEATS*10*(k+1)));
    for (i = 0; i < PerfRepeats(REPEATS*10*(k+1)); ++i)
    {    
        bvect::enumerator en = bv->first();
        bvect::enumerator bend = bv->end();

        while (en < bend)
        {
            v += *en;
            ++en;
        }
    }
    }
    stringstream s;
    s << v << endl; // attempt to fool optimization

    bv->freeze();
    {
    bm::chrono_taker<std::ostream> tt(cout, "bvector<>::enumerator (GAP) (RO)", PerfRepeats(REPEATS*10*(k+1)));
    for (i = 0; i < PerfRepeats(REPEATS*10*(k+1)); ++i)
    {
        bvect::enumerator en = bv->first();
        bvect::enumerator bend = bv->end();

        while (en < bend)
        {
            v += *en;
            ++en;
        }
    }
    }
    s << v << endl; // attempt to fool optimization

    g_fl_cnt += float(cnt); // to fool some smart compilers like ICC using global


    delete bv;
    delete bset;
}

static
void SerializationTest()
{
    bvect bv_sparse;
    // stack declaration of temp block instead of re-allocation makes things faster
    BM_DECLARE_TEMP_BLOCK(tb)


    // prepare a test bitset with a small number of bits set somewhere
    // far from the beginning
    for (unsigned i = 0; i < 5; ++i)
    {
        bv_sparse[BSIZE/2 + i * 3] = true;		
    }
    bv_sparse[100] = true;
    bv_sparse[70000] = true;
    bv_sparse[200000] = true;

    bv_sparse.optimize(tb);

    unsigned cnt = bv_sparse.count();
    bvect::statistics st;
    bv_sparse.calc_stat(&st);
    unsigned char*  buf = new unsigned char[st.max_serialize_mem];

    size_t len, id_size; (void)len;
    len = id_size = 0;
    {
    bm::chrono_taker<std::ostream> tt(cout, "Small bvector serialization", PerfRepeats(REPEATS*70000));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*70000); ++i)
    {
        len += bm::serialize(bv_sparse, buf, tb, bm::BM_NO_BYTE_ORDER|bm::BM_NO_GAP_LENGTH);
        id_size += cnt * (unsigned)sizeof(unsigned);
    }
    }
    
    delete [] buf; buf = 0;
        
    bvect*  bv = new bvect();

    SimpleFillSets(nullptr, *bv, 0, BSIZE, 4);
    
    cnt = bv->count();
    bv->calc_stat(&st);
    buf = new unsigned char[st.max_serialize_mem];
    
    {
    bm::chrono_taker<std::ostream> tt(cout, "Large bvector serialization", PerfRepeats(REPEATS/3));
    for (unsigned i = 0; i < PerfRepeats(REPEATS/3); ++i)
    {
        len += bm::serialize(*bv, buf, tb, bm::BM_NO_BYTE_ORDER|bm::BM_NO_GAP_LENGTH);
        id_size += cnt * (unsigned)sizeof(unsigned);
    }
    }

    g_fl_cnt += float(id_size); // to fool some smart compilers like ICC using global


    delete bv;
    delete [] buf;
}

static
void InvertTest()
{
    bvect*  bv = new bvect();
    test_bitset*  bset = new test_bitset();
    unsigned i;
    //unsigned value = 0;

    SimpleFillSets(bset, *bv, 0, BSIZE, 2500);
    {
    bm::chrono_taker<std::ostream> tt(cout, "Invert bvector", PerfRepeats(REPEATS*4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bv->flip();    
    }
    }

    if (!platform_test)
    {
    bm::chrono_taker<std::ostream> tt(cout, "Invert bvector (STL)", PerfRepeats(REPEATS*4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bset->flip();    
    }
    }

    delete bv;
    delete bset;
}

static
void OrTest()
{
    bvect bv1, bv2;
    bvect bvt1, bvt2, bvt3;
    generate_bvector(bv1, 40000000, false);
    generate_bvector(bv2, 40000000, false);
    
    {
    bm::chrono_taker<std::ostream> tt(cout, "OR-optimize (2 operand) bvector test", PerfRepeats(REPEATS*4));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bvt1 = bv1;
        bvt1 |= bv2;
        bvt1.optimize();
    }
    }
    
    {
    bm::chrono_taker<std::ostream> tt(cout, "OR-optimize (3 operand) bvector test", PerfRepeats(REPEATS*4));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bvt2.bit_or(bv1, bv2, bvect::opt_compress);
    }
    }

    int cmp = bvt1.compare(bvt2);
    if (cmp)
    {
        cerr << "Error: OR mismatch!" << endl;
        exit(1);
    }

    bv1.freeze();
    bv2.freeze();

    {
    bm::chrono_taker<std::ostream> tt(cout, "OR-optimize (3 operand) bvector test (RO)", PerfRepeats(REPEATS*4));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bvt3.bit_or(bv1, bv2, bvect::opt_compress);
    }
    }

    bool eq = bvt1.equal(bvt3);
    if (!eq)
    {
        cerr << "Error: RO OR mismatch!" << endl;
        exit(1);
    }

}

static
void AndTest()
{
    bvect*  bv1 = new bvect();
    test_bitset*  bset1 = new test_bitset();
    test_bitset*  bset2 = new test_bitset();
    bvect*  bv2 = new bvect();
    unsigned i;
    //unsigned value = 0;

    SimpleFillSets(bset1, *bv1, 0, BSIZE, 100);
    SimpleFillSets(bset1, *bv2, 0, BSIZE, 100);

    {
    bm::chrono_taker<std::ostream> tt(cout, "AND bvector test", PerfRepeats(REPEATS*4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        *bv1 &= *bv2;
    }
    }

    if (!platform_test)
    {
    bm::chrono_taker<std::ostream> tt(cout, "AND bvector test(STL)", PerfRepeats(REPEATS*4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        *bset1 &= *bset2;
    }
    }


    delete bv1;
    delete bv2;

    delete bset1;
    delete bset2;
}

static
void OrAndTest()
{
    bvect bv_res1, bv_res2, bv_res3;
    bvect*  bv1 = new bvect();
    test_bitset*  bset1 = new test_bitset();
    test_bitset*  bset2 = new test_bitset();
    bvect*  bv2 = new bvect();
    unsigned i;
    //unsigned value = 0;

    SimpleFillSets(bset1, *bv1, 0, BSIZE, 100);
    SimpleFillSets(bset1, *bv2, 0, BSIZE, 100);

    {
    bm::chrono_taker<std::ostream> tt(cout, "AND+OR bvector test", PerfRepeats(REPEATS*4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bvect bv;
        bv.bit_and(*bv1, *bv2);
        bv_res1 |= bv;
    }
    }

    {
    bm::chrono_taker<std::ostream> tt(cout, "AND_OR( fused) bvector test", PerfRepeats(REPEATS*4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bv_res2.bit_or_and(*bv1, *bv2);
    }
    }

    bool b = bv_res1.equal(bv_res2);
    if (!b)
    {
        cerr << "OR-AND test failed!" << endl;
        exit(1);
    }

    bv1->freeze();
    bv2->freeze();

    {
    bm::chrono_taker<std::ostream> tt(cout, "AND_OR( fused) bvector test (RO)", PerfRepeats(REPEATS*4));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bv_res3.bit_or_and(*bv1, *bv2);
    }
    }

    b = bv_res1.equal(bv_res3);
    if (!b)
    {
        cerr << "OR-AND (RO) test failed!" << endl;
        exit(1);
    }

    delete bv1;
    delete bv2;

    delete bset1;
    delete bset2;
}


static
void XorTest()
{
    bvect*  bv1 = new bvect();
    test_bitset*  bset1 = new test_bitset();
    test_bitset*  bset2 = new test_bitset();
    bvect*  bv2 = new bvect();
    unsigned i;
    //unsigned value = 0;

    SimpleFillSets(bset1, *bv1, 0, BSIZE, 100);
    SimpleFillSets(bset1, *bv2, 0, BSIZE, 100);

    {
        bm::chrono_taker<std::ostream> tt(cout, "XOR bvector test", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            *bv1 ^= *bv2;
        }
    }

    bv2->freeze();

    {
        bm::chrono_taker<std::ostream> tt(cout, "XOR bvector test (RO)", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            *bv1 ^= *bv2;
        }
    }

    if (!platform_test)
    {
        bm::chrono_taker<std::ostream> tt(cout, "XOR bvector test(STL)", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            *bset1 ^= *bset2;
        }
    }

    delete bv1;
    delete bv2;

    delete bset1;
    delete bset2;
}

static
void SubTest()
{
    bvect bv1, bv2;
    bvect bvt0, bvt1, bvt2, bvt3;
    generate_bvector(bv1, 40000000, false);
    generate_bvector(bv2, 40000000, false);
    
    {
    bm::chrono_taker<> tt(cout, "AND-NOT bvector test", PerfRepeats(REPEATS*4));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bvect bv_tmp(bv2);
        bv_tmp.invert();
        
        bvt0 = bv1;
        bvt0 &= bv_tmp;
        bvt0.optimize();
    }

    }
    
    {
    bm::chrono_taker<> tt(cout, "SUB-optimize (2 operand) bvector test", PerfRepeats(REPEATS*4));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bvt1 = bv1;
        bvt1 -= bv2;
        bvt1.optimize();
    }
    }
    
    {
    bm::chrono_taker<> tt(cout, "SUB-optimize (3 operand) bvector test", PerfRepeats(REPEATS*4));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bvt2.bit_sub(bv1, bv2, bvect::opt_compress);
    }
    }

    bv1.freeze();
    bv2.freeze();
    {
    bm::chrono_taker<> tt(cout, "SUB-optimize (3 operand) bvector test (RO)", PerfRepeats(REPEATS*4));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bvt3.bit_sub(bv1, bv2, bvect::opt_compress);
    }
    }


    int cmp = bvt1.compare(bvt2);
    if (cmp)
    {
        cerr << "Error: (1)SUB mismatch!" << endl;
        exit(1);
    }
    cmp = bvt0.compare(bvt2);
    if (cmp)
    {
        cerr << "Error: (2)SUB mismatch!" << endl;
        exit(1);
    }
    cmp = bvt0.compare(bvt2);
    if (cmp)
    {
        cerr << "Error: (2)SUB mismatch (RO)!" << endl;
        exit(1);
    }

}

static
void XorCountTest()
{
    bvect*  bv1 = new bvect();
    bvect*  bv2 = new bvect();
    test_bitset*  bset1 = new test_bitset();
    test_bitset*  bset2 = new test_bitset();
    unsigned i;

    SimpleFillSets(bset1, *bv1, 0, BSIZE, 400);
    SimpleFillSets(bset2, *bv2, 0, BSIZE, 500);

    unsigned count1 = 0;
    unsigned count2 = 0;
    unsigned count3 = 0;
    unsigned test_count = 0;

    if (!platform_test)
    {
    bvect bv_tmp;
    bm::chrono_taker<> tt(cout, "XOR COUNT bvector test with TEMP vector", PerfRepeats(REPEATS*10));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bv_tmp.clear();
        bv_tmp |= *bv1;
        bv_tmp ^= *bv2;
        count1 += bv_tmp.count();
    }
    }

    if (!platform_test)
    {
    test_bitset*  bset_tmp = new test_bitset();
    bm::chrono_taker<> tt(cout, "XOR COUNT bvector test with TEMP vector (STL)", PerfRepeats(REPEATS*10));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bset_tmp->reset();
        *bset_tmp |= *bset1;
        *bset_tmp ^= *bset2;
        test_count += (unsigned)bset_tmp->count();
    }
    }


    {
    bm::chrono_taker<> tt(cout, "XOR COUNT bvector test", PerfRepeats(REPEATS*10));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        count2 += bm::count_xor(*bv1, *bv2);
    }
    }

//    assert(count1 == count2);

    
    if (!platform_test)    
        if (count1 != count2)
        {
            cout << "Check failed !" << endl;
            cout << count1 << " " << count2 << " " << test_count << endl;
            exit(1);
        }
    count1 = count2 = 0;
    
    // -----------------------------------------
    if (!platform_test)
    {
        cout << "One optimized vector" << endl;
    }
    BM_DECLARE_TEMP_BLOCK(tb)
    bv2->optimize(tb);

    if (!platform_test)
    {
    bvect bv_tmp;
    bm::chrono_taker<> tt(cout, "XOR COUNT bvector test with TEMP vector", PerfRepeats(REPEATS*10));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bv_tmp.clear(false);
        bv_tmp |= *bv1;
        bv_tmp ^= *bv2;
        count1 += (unsigned)bv_tmp.count();
    }
    }

    {
    bm::chrono_taker<> tt(cout, "XOR COUNT bvector(opt1) test", PerfRepeats(REPEATS*10));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        count2 += (unsigned)bm::count_xor(*bv1, *bv2);
    }
    }

    if (!platform_test)
        if (count1 != count2)
        {
            cout << "Check failed !" << endl;
            exit(1);
        }
    count1 = count2 = 0;

    // -----------------------------------------
    if (!platform_test)
    {
        cout << "Both vectors optimized" << endl;
    }
    bv1->optimize(tb);
    //bv1->stat();
    if (!platform_test)
    {
    bvect bv_tmp;
    bm::chrono_taker<> tt(cout, "XOR COUNT bvector test with TEMP vector", PerfRepeats(REPEATS*10));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        bv_tmp.clear(false);
        bv_tmp |= *bv1;
        bv_tmp ^= *bv2;
        count1 += (unsigned)bv_tmp.count();
    }
    }

    {
    bm::chrono_taker<> tt(cout, "XOR COUNT bvector(opt2) test", PerfRepeats(REPEATS*10));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        count2 += (unsigned)bm::count_xor(*bv1, *bv2);
    }
    }
    if (!platform_test)
        if (count1 != count2)
        {
            cout << "Check failed !" << endl;
            exit(1);
        }

    bv1->freeze();
    bv2->freeze();

    {
    bm::chrono_taker<> tt(cout, "XOR COUNT bvector(opt2) test (RO)", PerfRepeats(REPEATS*10));
    for (i = 0; i < PerfRepeats(REPEATS*4); ++i)
    {
        count3 += (unsigned)bm::count_xor(*bv1, *bv2);
    }
    }
    assert(count2 == count3);



    delete bv1;
    delete bv2;
    
    delete bset1;
    delete bset2;    
}

static
void AndCountTest()
{
    bvect*  bv1 = new bvect();
    bvect*  bv2 = new bvect();
    test_bitset*  bset1 = new test_bitset();
    test_bitset*  bset2 = new test_bitset();
    unsigned i;

    SimpleFillSets(bset1, *bv1, 0, BSIZE, 400);
    SimpleFillSets(bset2, *bv2, 0, BSIZE, 500);

    unsigned count1 = 0;
    unsigned count2 = 0;
    unsigned count3 = 0;
    unsigned test_count = 0;

    if (!platform_test)
    {
        bvect bv_tmp;
        bm::chrono_taker<> tt(cout, "AND COUNT bvector test with TEMP vector", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            bv_tmp.clear(false);
            bv_tmp |= *bv1;
            bv_tmp &= *bv2;
            count1 += bv_tmp.count();
        }
    }

    if (!platform_test)
    {
        test_bitset*  bset_tmp = new test_bitset();
        bm::chrono_taker<> tt(cout, "AND COUNT bvector test with TEMP vector (STL)", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            bset_tmp->reset();
            *bset_tmp |= *bset1;
            *bset_tmp &= *bset2;
            test_count += (unsigned)bset_tmp->count();
        }
    }


    {
        bm::chrono_taker<> tt(cout, "AND COUNT bvector test", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            count2 += bm::count_and(*bv1, *bv2);
        }
    }


    if (!platform_test)
        if (count1 != count2)
        {
            cout << "Check failed !" << endl;
            cout << count1 << " " << count2 << " " << test_count << endl;
            exit(1);
        }
    count1 = count2 = 0;

    // -----------------------------------------
    if (!platform_test)
    {
        cout << "One optimized vector" << endl;
    }
    BM_DECLARE_TEMP_BLOCK(tb)
        bv2->optimize(tb);

    if (!platform_test)
    {
        bvect bv_tmp;
        bm::chrono_taker<> tt(cout, "AND COUNT bvector test with TEMP vector", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            bv_tmp.clear(false);
            bv_tmp |= *bv1;
            bv_tmp &= *bv2;
            count1 += (unsigned)bv_tmp.count();
        }
    }

    {
        bm::chrono_taker<> tt(cout, "AND COUNT bvector test", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            count2 += (unsigned)bm::count_and(*bv1, *bv2);
        }
    }

    if (!platform_test)
        if (count1 != count2)
        {
            cout << "Check failed !" << endl;
            exit(1);
        }
    count1 = count2 = 0;

    // -----------------------------------------
    if (!platform_test)
    {
        cout << "Both vectors optimized" << endl;
    }
    bv1->optimize(tb);
    //bv1->stat();
    if (!platform_test)
    {
        bvect bv_tmp;
        bm::chrono_taker<> tt(cout, "AND COUNT bvector test with TEMP vector", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            bv_tmp.clear(false);
            bv_tmp |= *bv1;
            bv_tmp &= *bv2;
            count1 += (unsigned)bv_tmp.count();
        }
    }

    {
        bm::chrono_taker<> tt(cout, "AND COUNT bvector(opt) test", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            count2 += (unsigned)bm::count_and(*bv1, *bv2);
        }
    }
    if (!platform_test)
        if (count1 != count2)
        {
            cout << "Check failed !" << endl;
            exit(1);
        }

    bv1->freeze();
    bv2->freeze();

    {
        bm::chrono_taker<> tt(cout, "AND COUNT bvector(opt) test (RO)", PerfRepeats(REPEATS * 10));
        for (i = 0; i < PerfRepeats(REPEATS * 4); ++i)
        {
            count3 += (unsigned)bm::count_and(*bv1, *bv2);
        }
    }
    assert(count3 == count2);

    ::memcpy(&c_acc, &count1, sizeof(count1));
    //count1 = count2 = 0;
 

    delete bv1;
    delete bv2;

    delete bset1;
    delete bset2;
}


static
void TI_MetricTest()
{
    bvect*  bv1 = new bvect();
    bvect*  bv2 = new bvect();
    test_bitset*  bset1 = new test_bitset();
    test_bitset*  bset2 = new test_bitset();
    unsigned i;

    SimpleFillSets(bset1, *bv1, 0, BSIZE, 500);
    SimpleFillSets(bset2, *bv2, 0, BSIZE, 250);

    unsigned count1 = 0;
    unsigned countA=0, countB=0, test_countA=0, test_countB=0;
    unsigned test_count = 0;
    double ti1=0, ti2=0, ti3=0;
    double di1=0, di2=0;
    {
    bm::chrono_taker<> tt(cout, "Tversky Index bvector test vector", PerfRepeats(REPEATS));
    for (i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        count1 = bm::count_and(*bv1, *bv2);
        
        countA = bm::count_sub(*bv1, *bv2);
        countB = bm::count_sub(*bv2, *bv1);
        
        ti1 = double(count1) / double(0.4*countA + 0.5*countB + count1);
    }
    }


    if (!platform_test)
    {
    test_bitset*  bset_tmp = new test_bitset();
        double test_dice = 0; (void) test_dice;
    bm::chrono_taker<> tt(cout, "Dice bvector test with TEMP vector(STL)", PerfRepeats(REPEATS));
    for (i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        bset_tmp->reset();
        *bset_tmp |= *bset1;
        *bset_tmp &= *bset2;
        test_count += (unsigned)bset_tmp->count();
        
        test_countA += (unsigned)bset1->count();
        test_countB += (unsigned)bset2->count();
        
        test_countA += (unsigned)bset1->count();
        test_countB += (unsigned)bset2->count();
        
        test_dice += double(2*test_count) / double(test_countA + test_countB);
    }
    }


    {
    bm::distance_metric_descriptor dmd[3];
    dmd[0].metric = bm::COUNT_AND;
    dmd[1].metric = bm::COUNT_SUB_AB;
    dmd[2].metric = bm::COUNT_SUB_BA;    
    
    bm::chrono_taker<> tt(cout, "Tversky Index bvector test (pipeline)", PerfRepeats(REPEATS));
    for (i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        bm::distance_operation(*bv1, *bv2, &dmd[0], (&dmd[0])+3);
                
        ti2 = double(dmd[0].result) / double(0.4*dmd[1].result + 0.5*dmd[2].result + dmd[0].result);
        
        dmd[0].result = dmd[1].result = dmd[2].result = 0;
    }
    }

    
    if (fabs(ti2 - ti1) > 0.1)
    {
        cout << "Check failed ! error=" << fabs(ti2 - ti1) << endl;
        cout << ti1 << " " << ti2 << endl;
        exit(1);
    }
    c_acc += count1 ;
    //count1 = 0;

    // -----------------------------------------
    if (!platform_test)
    {
        cout << "One optimized vector" << endl;
    }
    BM_DECLARE_TEMP_BLOCK(tb)
    bv2->optimize(tb);
    bv1->count(); // trying to fool the CPU cache

    
    {
    bm::chrono_taker<> tt(cout, "Dice metric bvector test", PerfRepeats(REPEATS));
    for (i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        count1 = bm::count_and(*bv1, *bv2);
        
        countA = bm::count_sub(*bv1, *bv2);
        countB = bm::count_sub(*bv2, *bv1);
        
        di1 = double(count1) / double(0.4*countA + 0.5*countB + count1);
    }
    }

    {
        bvect bv1_ro(*bv1, bm::finalization::READONLY);
        bvect bv2_ro(*bv2, bm::finalization::READONLY);

        {
        bm::chrono_taker<> tt(cout, "Dice metric bvector test (RO)", PerfRepeats(REPEATS));
        for (i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            count1 = bm::count_and(bv1_ro, bv2_ro);

            countA = bm::count_sub(bv1_ro, bv2_ro);
            countB = bm::count_sub(bv2_ro, bv1_ro);

            di2 = double(count1) / double(0.4*countA + 0.5*countB + count1);
        }
        }
        if (fabs(di2 - di1) > 0.1)
        {
            cout << "Dice RO Check failed !" << endl;
            cout << di1 << " " << di2 << endl;
            exit(1);
        }

    }



    {
    bm::distance_metric_descriptor dmd[3];
    dmd[0].metric = bm::COUNT_AND;
    dmd[1].metric = bm::COUNT_SUB_AB;
    dmd[2].metric = bm::COUNT_SUB_BA;    
    
    bm::chrono_taker<> tt(cout, "Tversky Index bvector test(pipeline)", PerfRepeats(REPEATS));
    for (i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        bm::distance_operation(*bv1, *bv2, &dmd[0], (&dmd[0])+3);
                
        ti2 = double(dmd[0].result) / double(0.4*dmd[1].result + 0.5*dmd[2].result + dmd[0].result);
        
        dmd[0].result = dmd[1].result = dmd[2].result = 0;
    }
    }


    if (fabs(ti2 - ti1) > 0.1)
    {
        cout << "Check failed !" << endl;
        cout << ti1 << " " << ti2 << endl;
        exit(1);
    }
    //count1 = 0;


    // -----------------------------------------
    if (!platform_test)
    {
        cout << "Both vectors optimized" << endl;
    }
    bv1->optimize(tb);

    {
    bm::chrono_taker<> tt(cout, "Tversky index bvector test", PerfRepeats(REPEATS));
    for (i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        count1 = bm::count_and(*bv1, *bv2);
        
        countA = bm::count_sub(*bv1, *bv2);
        countB = bm::count_sub(*bv2, *bv1);
        
        ti1 = double(count1) / double(0.4*countA + 0.5*countB + count1);
    }
    }

    {
    bm::distance_metric_descriptor dmd[3];
    dmd[0].metric = bm::COUNT_AND;
    dmd[1].metric = bm::COUNT_SUB_AB;
    dmd[2].metric = bm::COUNT_SUB_BA;    
    
    bm::chrono_taker<> tt(cout, "Tversky Index bvector test (pipeline)", PerfRepeats(REPEATS));
    for (i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        bm::distance_operation(*bv1, *bv2, &dmd[0], (&dmd[0])+3);
                
        ti2 = double(dmd[0].result) / double(0.4*dmd[1].result + 0.5*dmd[2].result + dmd[0].result);
        
        dmd[0].result = dmd[1].result = dmd[2].result = 0;
    }
    }

    if (fabs(ti2 - ti1) > 0.1)
    {
        cout << "Check failed !" << endl;
        cout << ti1 << " " << ti2 << endl;
        exit(1);
    }

    bv1->freeze();
    bv2->freeze();


    {
    bm::distance_metric_descriptor dmd[3];
    dmd[0].metric = bm::COUNT_AND;
    dmd[1].metric = bm::COUNT_SUB_AB;
    dmd[2].metric = bm::COUNT_SUB_BA;

    bm::chrono_taker<> tt(cout, "Tversky Index bvector test (pipeline) (RO)", PerfRepeats(REPEATS));
    for (i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        bm::distance_operation(*bv1, *bv2, &dmd[0], (&dmd[0])+3);

        ti3 = double(dmd[0].result) / double(0.4*dmd[1].result + 0.5*dmd[2].result + dmd[0].result);

        dmd[0].result = dmd[1].result = dmd[2].result = 0;
    }
    }

    if (fabs(ti3 - ti1) > 0.1)
    {
        cout << "Check failed ! (RO)" << endl;
        cout << ti1 << " " << ti3 << endl;
        exit(1);
    }



    delete bv1;
    delete bv2;
    
    delete bset1;
    delete bset2;    
}

#if 0
static
void BitBlockTransposeTest()
{
/*
    bm::word_t BM_VECT_ALIGN block1[bm::set_block_size] BM_VECT_ALIGN_ATTR = { 0, };

    for (unsigned i = 0; i < bm::set_block_size; ++i)
    {
        block1[i] = 1 | (1 << 5) | (7 << 15) | (3 << 22);
    }
*/
    unsigned   BM_VECT_ALIGN tmatrix1[32][bm::set_block_plain_size] BM_VECT_ALIGN_ATTR;

    const unsigned blocks_count = 70000;
    bm::word_t* blocks[blocks_count];
    for (unsigned k = 0; k < blocks_count; ++k)
    {
        blocks[k] = bm::block_allocator::allocate(bm::set_block_size, 0);
        for (unsigned i = 0; i < bm::set_block_size; ++i)
        {
            blocks[k][i] = 1 | (1 << 5) | (7 << 15) | (3 << 22);
        }
    }

    unsigned cnt=0;
/*
    {
    TimeTaker tt("Bit-block transpose.", PerfRepeats(REPEATS*1000));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*1000); ++i)
    {
        bm::bit_block_transpose(block1, tmatrix1);
    }
    }

    {
    TimeTaker tt("Bit-block trestore.", PerfRepeats(REPEATS*1000));
    for (unsigned i = 0; i < PerfRepeats(REPEATS*1000); ++i)
    {
        bm::bit_block_trestore(tmatrix1, block2);
        cnt += block2[10];

    }
    }

    {
    TimeTaker tt("Bit-block transpose distance.", PerfRepeats(REPEATS*1000));
    unsigned distance[bm::set_block_plain_cnt][bm::set_block_plain_cnt];
    for (unsigned i = 0; i < PerfRepeats(REPEATS*1000); ++i)
    {
        bm::bit_block_tmatrix_distance(tmatrix1, distance);
        cnt += distance[1][1];
    }
    }
    printf("", cnt);
*/

    unsigned d2[bm::set_block_plain_cnt][bm::set_block_plain_cnt];
    {
    TimeTaker tt("Bit-block transpose+distance", PerfRepeats(100000));
    unsigned distance[bm::set_block_plain_cnt][bm::set_block_plain_cnt];
    unsigned idx = 0;
    for (unsigned i = 0; i < PerfRepeats(100000); ++i)
    {
        bm::vect_bit_transpose<unsigned, 
                               bm::set_block_plain_cnt, 
                               bm::set_block_plain_size>
                               (blocks[idx], bm::set_block_size, tmatrix1);
        bm::tmatrix_distance<unsigned, 
                             bm::set_block_plain_cnt, 
                             bm::set_block_plain_size>
                             (tmatrix1, distance);
    
        cnt += distance[1][1];
        ++idx;
        if (idx >= blocks_count) idx = 0;
        memcpy(d2, distance, sizeof(distance));
    }

    }
    

    g_fl_cnt += cnt; // to fool some smart compilers like ICC using global
    g_fl_cnt += d2[10][10];



    for (unsigned i = 0; i < blocks_count; ++i)
    {
        bm::block_allocator::deallocate(blocks[i], 0);
    }

}
#endif

static
void BitBlockRotateTest()
{
    bm::word_t blk0[bm::set_block_size] = { 0 };
    bm::word_t blk1[bm::set_block_size] = { 0 };
    unsigned i;
    unsigned repeats = PerfRepeats(20000000);

    for (i = 0; i < bm::set_block_size; ++i)
    {
        blk0[i] = blk1[i] = unsigned(rand());
    }

    {
        bm::chrono_taker<> tt(cout, "Bit-block left rotate 1", repeats);
        for (i = 0; i < repeats; ++i)
        {
            bm::bit_block_rotate_left_1(blk0);
        }
    }
    {
        bm::chrono_taker<> tt(cout, "Bit-block left rotate 1 unrolled", repeats);
        for (i = 0; i < repeats; ++i)
        {
            bm::bit_block_rotate_left_1_unr(blk1);
        }
    }

    for (i = 0; i < bm::set_block_size; ++i)
    {
        if (blk0[i] != blk1[i])
        {
            cerr << "Steress Cyclic rotate check failed" << endl;
            exit(1);
        }
    }

}

static
void BitBlockShiftTest()
{
    bm::word_t BM_VECT_ALIGN blk0[bm::set_block_size] BM_VECT_ALIGN_ATTR = { 0 };
    bm::word_t BM_VECT_ALIGN blk1[bm::set_block_size] BM_VECT_ALIGN_ATTR = { 0 };
    unsigned i;
    unsigned repeats = PerfRepeats(20000000);
    unsigned acc0, acc1;

    for (i = 0; i < bm::set_block_size; ++i)
    {
        blk0[i] = blk1[i] = unsigned(rand());
    }

    {
        bm::chrono_taker<> tt(cout, "Bit-block shift-r(1)", repeats);
        {
            for (i = 0; i < repeats; ++i)
            {
                bm::bit_block_shift_r1(blk0, &acc0, 0);
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "Bit-block shift-r(1) unrolled", repeats);
        for (i = 0; i < repeats; ++i)
        {
            bm::bit_block_shift_r1_unr(blk1, &acc1, 0);
        }
    }

    for (i = 0; i < bm::set_block_size; ++i)
    {
        if (blk0[i] != blk1[i])
        {
            cerr << "Stress SHIFT-r(1) check failed" << endl;
            exit(1);
        }
    }
    
    
    for (i = 0; i < bm::set_block_size; ++i)
    {
        blk0[i] = blk1[i] = unsigned(rand());
    }

    {
        bm::chrono_taker<> tt(cout, "Bit-block shift-l(1)", repeats);
        for (i = 0; i < repeats; ++i)
        {
            bm::bit_block_shift_l1(blk0, &acc0, 0);
        }
    }

    {
        bm::chrono_taker<> tt(cout, "Bit-block shift-l(1) unrolled", repeats);
        for (i = 0; i < repeats; ++i)
        {
            bm::bit_block_shift_l1_unr(blk1, &acc1, 0);
        }
    }

    for (i = 0; i < bm::set_block_size; ++i)
    {
        if (blk0[i] != blk1[i])
        {
            cerr << "Stress SHIFT-l(1) check failed" << endl;
            exit(1);
        }
    }


}


/// @internal Scratch playground for ad-hoc profiling experiments.
inline
void ptest()
{
    bvect*  bv_small = new bvect(bm::BM_GAP);
    bvect*  bv_large = new bvect(bm::BM_GAP);

    test_bitset*  bset = new test_bitset();

    FillSetsIntervals(bset, *bv_large, 0, 2000000000, 10);

    for (unsigned i = 0; i < 2000; ++i)
    {
        bv_small->set(i*10000);
    }

    {
    bm::chrono_taker<> tt(cout, "Operation &= test", PerfRepeats(REPEATS * 10));
        unsigned count = 0; (void)(count);
    for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
    {
        bvect t1(bm::BM_GAP);
        t1 = *bv_small;
        t1 &= *bv_large;
        count += t1.count();
    }
    }



    {
    bm::chrono_taker<> tt(cout, "Operation &= with enumerator test", PerfRepeats(REPEATS * 10));
    unsigned count = 0; (void) count;
    for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
    {
        bvect t1(bm::BM_GAP);
        bvect t2(bm::BM_GAP);
        t1 = *bv_small;
        
        for (bvect::enumerator it = t1.first(); it != t1.end(); ++it) {
            if ((*bv_large)[*it]) {
                t2.set_bit(*it);
            }
        }
        count += t2.count();
    }
    }


}


typedef bm::sparse_vector<unsigned, bvect> svect;
typedef bm::sparse_vector<unsigned, bvect> sparse_vector_u32;
typedef bm::sparse_vector<int, bvect> sparse_vector_i32;

typedef bm::sparse_vector<unsigned, bvect > sparse_vector_u32;
typedef bm::sparse_vector<unsigned long long, bvect > sparse_vector_u64;
typedef bm::rsc_sparse_vector<unsigned, sparse_vector_u32> rsc_sparse_vector_u32;


// create a benchmark svector with a few dufferent distribution patterns
//
/// @internal Fill a sparse vector with interval-like test data.
template<class SV>
void FillSparseIntervals(SV& sv)
{
    sv.resize(250000000);
    unsigned i;
    for (i = 256000; i < 712000 * 2; ++i)
    {
        if constexpr (SV::is_signed())
            sv.set(i, -0xFFE);
        else
            sv.set(i, 0xFFE);
    }
    for (i = 712000 * 3; i < 712000 * 5; ++i)
    {
        sv.set(i, (typename SV::value_type)i);
    }
    for (i = 180000000; i < 190000000; ++i)
    {
        sv.set(i, (typename SV::value_type)rand() % 128000);
    }
    for (i = 200000000; i < 210000000; ++i)
    {
        if constexpr (SV::is_signed())
            sv.set(i, (typename SV::value_type)(0 - (rand() % 128000)));
        else
            sv.set(i, (typename SV::value_type)rand() % 128000);
    }
}


/// @internal Fill a nullable sparse vector with deterministic sparse values.
template<class SV>
void FillSparseNullVector(SV& sv, typename SV::size_type size,
                          unsigned data_size, unsigned null_factor)
{
    typename SV::size_type i = 0;
    for (; i < size; i+= null_factor)
    {
        typename SV::size_type k = 0;
        for (;k < data_size; ++k, ++i)
        {
            sv[i] = 0x0DFA;
        } // for k
    } // for i
}

/// @internal Fill a nullable sparse vector with pseudo-random sparse values.
template<class SV>
void FillRandomSparseNullVector(SV& sv, typename SV::size_type size,
                          unsigned data_size, unsigned null_factor)
{
    typename SV::size_type i = 0;
    if (null_factor)
    {
        for (; i < size; i+= null_factor)
        {
            typename SV::size_type k = 0;
            for (;k < data_size; ++k, ++i)
                sv.push_back(i, unsigned(rand()) & 0xFFF);
        } // for i
    }
    else
    {
        auto bi = sv.get_back_inserter();
        for (; i < size; i++)
            bi = unsigned(rand()) & 0xFFF;
    }
}


static
void SparseVectorAccessTest()
{
    std::vector<unsigned> target, target1, target2;
    svect   sv1;

    FillSparseIntervals(sv1);
    BM_DECLARE_TEMP_BLOCK(tb)
    sv1.optimize(tb);

    {
        svect sv2, sv3;
        {
            bm::chrono_taker<> tt(cout, "sparse_vector random element assignment test", PerfRepeats(REPEATS / 10));
            for (unsigned i = 0; i < PerfRepeats(REPEATS / 10); ++i)
            {
                for (unsigned j = 256000; j < 19000000 / 2; ++j)
                {
                    sv2.set(j, 0xF8A);
                }
            }
        }

        {
            bm::chrono_taker<> tt(cout, "sparse_vector back_inserter test", PerfRepeats(REPEATS / 10));
            for (unsigned i = 0; i < PerfRepeats(REPEATS / 10); ++i)
            {
                {
                    sv3.resize(256000);
                    svect::back_insert_iterator bi(sv3.get_back_inserter());
                    for (unsigned j = 256000; j < 19000000 / 2; ++j)
                    {
                        *bi = 0xF8A;
                    }
                }
            }
        }

        // check 
        //
        if (!sv2.equal(sv3))
        {
            std::cerr << "Error! sparse_vector back_insert mismatch."
                << std::endl;
            std::cerr << "sv2.size()=" << sv2.size() << std::endl;
            std::cerr << "sv3.size()=" << sv3.size() << std::endl;

            for (unsigned i = 0; i < sv2.size(); ++i)
            {
                unsigned v2 = sv2[i];
                unsigned v3 = sv3[i];
                if (v2 != v3)
                {
                    std::cerr << "mismatch at: " << i
                        << " v2=" << v2 << " v3=" << v3
                        << std::endl;
                    exit(1);
                }
            }
            exit(1);
        }
    }


    unsigned long long cnt = 0;
    
    unsigned gather_from = 256000;
    unsigned gather_to = 19000000/2;
    std::vector<unsigned> idx;
    for (unsigned j = gather_from; j < gather_to; ++j)
    {
        idx.push_back(j);
    }

    bm::id64_t sum1 = 0;
    {
        bm::chrono_taker<> tt(cout, "sparse_vector random element access test", PerfRepeats(REPEATS/10) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            for (unsigned j = gather_from; j < gather_to; ++j)
                sum1 += sv1[j];
        }
    }

    std::vector<unsigned> target_v;
    target_v.resize(idx.size());
    {
        bm::chrono_taker<> tt(cout, "sparse_vectot<>::gather() UNSORTED ", PerfRepeats(REPEATS/5) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS/5); ++i)
        {
            sv1.gather(target_v.data(), idx.data(), unsigned(idx.size()), bm::BM_UNSORTED);
        }
    }
    bm::id64_t sum2 = 0;
    for (size_t i = 0; i < idx.size(); ++i)
    {
        sum2 += target_v[i];
        auto idx_v = idx[i];
        auto v = sv1[idx_v]; (void) v;
        assert(v == target_v[i]);
    }
    if (sum1 != sum2)
    {
        cout << "\r";
    }

    {
        bm::chrono_taker<> tt(cout, "sparse_vector<>::decode()", PerfRepeats(REPEATS / 5));
        auto from = gather_from; (void) from;
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            auto dsize = sv1.decode(target_v.data(), gather_from, (unsigned)idx.size(), (i == 0));
            from += (dsize % 123);
        }
    }

    target1.resize(idx.size());
    target2.resize(idx.size());
    target.resize(idx.size());
    sv1.decode(target1.data(), 0, unsigned(target1.size()), true);

    unsigned long long cnt1 = 0, cnt2 = 0, cnt3 = 0, cnt4 = 0;
    {
        bm::chrono_taker<> tt(cout, "sparse_vector const_iterator test", PerfRepeats(REPEATS) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            auto it = sv1.begin();
            auto it_end = sv1.end();
            auto sz = target2.size();
            for (unsigned k = 0; it != it_end && k < sz; ++it, ++k)
            {
                auto v = *it;
                cnt1 += target2[k] = v;
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "sparse_vector for_each_sparse test", PerfRepeats(REPEATS) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            unsigned k = 0;
            auto visitor = [&](unsigned v, bool is_null, svect::size_type) -> int
            {
                if (k >= target.size())
                    return -1;
                unsigned value = is_null ? 0 : v;
                cnt3 += target[k++] = value;
                return (k < target.size()) ? 0 : -1;
            };
            bm::for_each_sparse(sv1, visitor);
        }
    }

    // check
    //
    size_t sz = min(target1.size(), target2.size());
    sz = min(sz, target.size());
    for (unsigned j = 0; j < sz; ++j)
    {
        if (target1[j] != target2[j] || target1[j] != target[j])
        {
            std::cerr << "Error! sparse_vector mismatch at: " << j
            << " t1 = " << target1[j] << " t2 = " << target2[j]
            << " t3 = " << target[j]
            << " sv[] = " << sv1[j]
            << std::endl;
            exit(1);
        }
    }

    sv1.freeze();
    target_v.resize(idx.size());

    {
        bm::chrono_taker<> tt(cout, "sparse_vectot<>::gather() UNSORTED (RO) ", PerfRepeats(REPEATS/5) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS/5); ++i)
        {
            sv1.gather(target_v.data(), idx.data(), unsigned(idx.size()), bm::BM_UNSORTED);
        }
    }

    {
        bm::chrono_taker<> tt(cout, "sparse_vector<>::decode() (RO)", PerfRepeats(REPEATS / 5));
        auto from = gather_from; (void)from;
        for (unsigned i = 0; i < PerfRepeats(REPEATS) ; ++i)
        {
            auto dsize = sv1.decode(target_v.data(), gather_from, (unsigned)idx.size(), (i == 0));
            from += (dsize % 123);
        }
    }

    {
        bm::chrono_taker<> tt(cout, "sparse_vector const_iterator test (RO)", PerfRepeats(REPEATS) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            auto it = sv1.begin();
            auto it_end = sv1.end();
            auto tsz = target2.size();
            for (unsigned k = 0; it != it_end && k < tsz; ++it, ++k)
            {
                auto v = *it;
                cnt2 += target2[k] = v;
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "sparse_vector for_each_sparse test (RO)", PerfRepeats(REPEATS) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
        {
            unsigned k = 0;
            auto visitor = [&](unsigned v, bool is_null, svect::size_type) -> int
            {
                if (k >= target.size())
                    return -1;
                unsigned value = is_null ? 0 : v;
                cnt4 += target[k++] = value;
                return (k < target.size()) ? 0 : -1;
            };
            bm::for_each_sparse(sv1, visitor);
        }
    }

    for (unsigned j = 0; j < sz; ++j)
    {
        if (target1[j] != target2[j] || target1[j] != target[j])
        {
            std::cerr << "Error! sparse_vector RO mismatch at: " << j
            << " t1 = " << target1[j] << " t2 = " << target2[j]
            << " t3 = " << target[j]
            << " sv[] = " << sv1[j]
            << std::endl;
            exit(1);
        }
    }

    assert(cnt1 == cnt2);
    assert(cnt1 == cnt3);
    assert(cnt1 == cnt4);

    g_fl_cnt += float(cnt); // to fool some smart compilers like ICC using global
}

static
void SparseVectorSignedAccessTest()
{
    std::vector<int> target, target1, target2;
    sparse_vector_i32   sv1;

    FillSparseIntervals(sv1);
    BM_DECLARE_TEMP_BLOCK(tb)
    sv1.optimize(tb);

    {
        sparse_vector_i32 sv2, sv3;
        {
            bm::chrono_taker<> tt(cout, "sparse_vector<int> random element assignment test", PerfRepeats(REPEATS / 10));
            for (unsigned i = 0; i < PerfRepeats(REPEATS / 10); ++i)
            {
                for (unsigned j = 256000; j < 19000000 / 2; ++j)
                {
                    sv2.set(j, -0xF8A);
                }
            }
        }

        {
            bm::chrono_taker<> tt(cout, "sparse_vector<int> back_inserter test", PerfRepeats(REPEATS / 10));
            for (unsigned i = 0; i < PerfRepeats(REPEATS / 10); ++i)
            {
                {
                    sv3.resize(256000);
                    sparse_vector_i32::back_insert_iterator bi(sv3.get_back_inserter());
                    for (unsigned j = 256000; j < 19000000 / 2; ++j)
                    {
                        *bi = -0xF8A;
                    }
                }
            }
        }

        // check
        //
        if (!sv2.equal(sv3))
        {
            std::cerr << "Error! sparse_vector<int> back_insert mismatch."
                << std::endl;
            std::cerr << "sv2.size()=" << sv2.size() << std::endl;
            std::cerr << "sv3.size()=" << sv3.size() << std::endl;

            for (unsigned i = 0; i < sv2.size(); ++i)
            {
                const auto v2 = sv2[i];
                const auto v3 = sv3[i];
                if (v2 != v3)
                {
                    std::cerr << "mismatch at: " << i
                        << " v2=" << v2 << " v3=" << v3
                        << std::endl;
                    exit(1);
                }
            }
            exit(1);
        }
    }

    unsigned long long cnt = 0;

    unsigned gather_from = 256000;
    unsigned gather_to = 19000000/2;
    std::vector<unsigned> idx;
    for (unsigned j = gather_from; j < gather_to; ++j)
    {
        idx.push_back(j);
    }

    long long sum1 = 0;
    {
        bm::chrono_taker<> tt(cout, "sparse_vector<int> random element access test", PerfRepeats(REPEATS/10) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            for (unsigned j = gather_from; j < gather_to; ++j)
                sum1 += sv1[j];
        }
    }

    std::vector<int> target_v;
    target_v.resize(idx.size());
    {
        bm::chrono_taker<> tt(cout, "sparse_vectot<int>::gather() UNSORTED ", PerfRepeats(REPEATS/5) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            sv1.gather(target_v.data(), idx.data(), unsigned(idx.size()), bm::BM_UNSORTED);
        }
    }
    long long sum2 = 0;
    for (size_t i = 0; i < idx.size(); ++i)
    {
        sum2 += target_v[i];
        const auto idx_v = idx[i];
        const auto v = sv1[idx_v]; (void)v;
        assert(v == target_v[i]);
    }
    if (sum1 != sum2)
    {
        cout << "\r";
    }

    {
        bm::chrono_taker<> tt(cout, "sparse_vector<int>::decode()", PerfRepeats(REPEATS / 5));
        auto from = gather_from; (void) from;
        for (unsigned i = 0; i < PerfRepeats(REPEATS / 10); ++i)
        {
            auto dsize = sv1.decode(target_v.data(), gather_from, (unsigned)idx.size(), (i == 0));
            from += (dsize % 123);
        }
    }
    target_v.resize(0);
    target_v.shrink_to_fit();

    target1.resize(idx.size());
    target2.resize(idx.size());
    target.resize(idx.size());
    sv1.decode(target1.data(), 0, unsigned(target1.size()), true);

    {
        bm::chrono_taker<> tt(cout, "sparse_vector<int> const_iterator test", PerfRepeats(REPEATS) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            auto it = sv1.begin();
            auto it_end = sv1.end();
            auto sz = target2.size();
            for (unsigned k = 0; it != it_end && k < sz; ++it, ++k)
            {
                auto v = *it;
                target2[k] = v;
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "sparse_vector<int> for_each_sparse test", PerfRepeats(REPEATS) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            unsigned k = 0;
            auto visitor = [&](int v, bool is_null, sparse_vector_i32::size_type) -> int
            {
                if (k >= target.size())
                    return -1;
                int value = is_null ? 0 : v;
                target[k++] = value;
                return (k < target.size()) ? 0 : -1;
            };
            bm::for_each_sparse(sv1, visitor);
        }
    }

    // check
    //
    size_t sz = min(target1.size(), target2.size());
    sz = min(sz, target.size());
    for (unsigned j = 0; j < sz; ++j)
    {
        if (target1[j] != target2[j] || target1[j] != target[j])
        {
            std::cerr << "Error! sparse_vector<int> mismatch at: " << j
            << " t1 = " << target1[j] << " t2 = " << target2[j]
            << " t3 = " << target[j]
            << " sv[] = " << sv1[j]
            << std::endl;
            exit(1);
        }
    }

    g_fl_cnt += float(cnt); // to fool some smart compilers like ICC using global

}


static
void RSC_SparseVectorFillTest()
{
    bvect bv;// { 10, 20, 100, 200 };

    generate_bvector(bv, 4000000);
    bvect::size_type first, last, mid;
    bv.find_range(first, last);
    mid = first + ((last - first) / 4);


    rsc_sparse_vector_u32 csv1;
    rsc_sparse_vector_u32 csv2(bv);

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector() set values", PerfRepeats(REPEATS*1));

        bvect::enumerator en = bv.get_enumerator(mid);
        for (;en.valid(); ++en)
        {
            auto idx = *en;
            csv1.set(idx, 40);
        }
        en.go_to(0);
        for (;en.valid(); ++en)
        {
            auto idx = *en;
            if (idx >= mid)
                break;
            csv1.set(idx, 40);
        }
    }

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector() set values (rs-index)", PerfRepeats(REPEATS*1));
        csv2.sync();

        bvect::enumerator en = bv.get_enumerator(mid);
        for (;en.valid(); ++en)
        {
            auto idx = *en;
            csv2.set(idx, 40);
        }

        en.go_to(0);
        for (;en.valid(); ++en)
        {
            auto idx = *en;
            if (idx >= mid)
                break;
            csv2.set(idx, 40);
        }

    }

    bool eq = csv1.equal(csv2);
    if (!eq)
    {
        cerr << "Error: rsc_sparse_vector() set values check failed" << endl;
        assert(0); exit(1);
    }

}

static
void RSC_SparseVectorRandomAccesTest()
{
    const unsigned test_size = 250000000;
    BM_DECLARE_TEMP_BLOCK(tb)

    rsc_sparse_vector_u32   sv1(bm::use_null);
    rsc_sparse_vector_u32   sv2(bm::use_null);


    FillRandomSparseNullVector(sv1, test_size, 100, 153);
    FillRandomSparseNullVector(sv2, test_size, 0, 0);
    sv2.optimize();
    sv2.sync();

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::sync() (BIT)", PerfRepeats(REPEATS*10) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
        {
            sv1.sync(true, true);
        }
    }
    sv1.sync(false, false);

    //bm::print_svector_stat(cout, sv2);

    std::vector<rsc_sparse_vector_u32::size_type> test_idx;
    std::vector<rsc_sparse_vector_u32::size_type> idx_buf_vec;
    std::vector<rsc_sparse_vector_u32::size_type> test_arr;

    unsigned idx = 0;
    test_idx.push_back(0);
    for (unsigned i = 0; i < 300*65536; ++i)
    {
        idx = i*65535;
        if (idx < sv1.size())
            test_idx.push_back(idx);
        idx = i*65535;
        if (idx < sv1.size())
            test_idx.push_back(idx);
        idx = (unsigned)rand() % test_size;
        if (idx < sv1.size())
            test_idx.push_back(idx);
    }

    idx_buf_vec.resize(test_idx.size());
    test_arr.resize(test_idx.size());

    unsigned long long sum1 = 0, sum2 = 0, sum1d = 0, sum1g = 0, sum1g_ro = 0;
    (void)sum1g_ro; (void) sum1d;

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::is_null()+get() (DENSE)", PerfRepeats(REPEATS*10) );
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            idx = test_idx[i];
            if (!sv2.is_null(idx))
            {
                unsigned v = sv2.get(idx);
                sum1d += v;
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::is_null()+get() (BIT)", PerfRepeats(REPEATS*10) );
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            idx = test_idx[i];
            if (!sv1.is_null(idx))
            {
                unsigned v = sv1.get(idx);
                sum1 += v;
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::try_get_sync() (BIT)", PerfRepeats(REPEATS*10) );
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            idx = test_idx[i];
            unsigned v;
            if (sv1.try_get_sync(idx, v))
                sum2 += v;
        }
    }

    {
        {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::gather() (BIT)", PerfRepeats(REPEATS*10) );
        unsigned sz = (unsigned)test_idx.size();
        sz = sv1.gather(test_arr.data(), test_idx.data(), idx_buf_vec.data(), sz, bm::BM_UNKNOWN);
        c_acc += sz; // to fool optimizer a bit
        }
        // validate
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            unsigned v = test_arr[i];
            sum1g += v;
            unsigned v1;
            if (sv1.try_get_sync(test_idx[i], v1))
            {
                assert(v1 == v);
            }
            else
            {
                assert(!v);
            }
        }
    }

    if (sum1 != sum2)
    {
        cerr << "Error! RSC random access check failed!" << endl;
        assert(0);exit(1);
    }
    if (sum1 != sum1g)
    {
        cerr << "Error! RSC random access check failed (gather)!" << endl;
        assert(0);exit(1);
    }

    unsigned long long sum3 = 0, sum4 = 0, sum5 = 0;
    sv1.optimize(tb);

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::sync() (GAP)", PerfRepeats(REPEATS*10) );
        for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
        {
            sv1.sync(true, true);
        }
    }

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::is_null()+get() (GAP)", PerfRepeats(REPEATS*10) );
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            idx = test_idx[i];
            if (!sv1.is_null(idx))
            {
                unsigned v = sv1.get(idx);
                sum3 += v;
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::try_get_sync() (GAP)", PerfRepeats(REPEATS*10) );
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            idx = test_idx[i];
            unsigned v;
            if (sv1.try_get_sync(idx, v))
                sum4 += v;
        }
    }
    {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::try_get() (GAP)", PerfRepeats(REPEATS * 10));
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            idx = test_idx[i];
            unsigned v;
            if (sv1.try_get(idx, v))
                sum5 += v;
        }
    }

    {
        sum1g = 0;
        {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::gather() (GAP)", PerfRepeats(REPEATS*10) );
        unsigned sz = (unsigned)test_idx.size();
        sz = sv1.gather(test_arr.data(), test_idx.data(), idx_buf_vec.data(), sz, bm::BM_UNKNOWN);
        c_acc += sz; // to fool optimizer
        }
        // validate
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            unsigned v = test_arr[i];
            sum1g += v;
            unsigned v1;
            if (sv1.try_get_sync(test_idx[i], v1))
            {
                assert(v1 == v);
            }
            else
            {
                assert(!v);
            }
        }
    }


    sv1.freeze();
    {
        sum1g_ro = 0;
        {
        bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::gather() (GAP) (RO)", PerfRepeats(REPEATS*10) );
        unsigned sz = (unsigned)test_idx.size();
        sz = sv1.gather(test_arr.data(), test_idx.data(), idx_buf_vec.data(), sz, bm::BM_UNKNOWN);
        c_acc += sz; // to fool optimizer
        }

        // validate
        for (unsigned i = 0; i < test_idx.size(); ++i)
        {
            unsigned v = test_arr[i];
            sum1g_ro += v;
            unsigned v1;
            if (sv1.try_get_sync(test_idx[i], v1))
            {
                assert(v1 == v);
            }
            else
            {
                assert(!v);
            }
        }
    }

    if (sum3 != sum4 || sum2 != sum3 || sum4 != sum5 || sum5 != sum1g)
    {
        cerr << "Error! RSC random access check failed!" << endl;
        assert(0);exit(1);
    }


}


static
void RSC_SparseVectorAccesTest()
{
    BM_DECLARE_TEMP_BLOCK(tb)

    unsigned test_size = 250000000;
    unsigned dec_size = 65536 * 3;

    std::vector<unsigned> vect, vect1, vect2;
    vect.resize(dec_size);
    vect1.resize(dec_size);
    vect2.resize(dec_size);


    sparse_vector_u32   sv1(bm::use_null);
    rsc_sparse_vector_u32::size_type sz, sz1;
    (void)sz1;

    FillSparseNullVector(sv1, test_size, 2, 150);
    {
        rsc_sparse_vector_u32 csv1;
        csv1.load_from(sv1);
        csv1.optimize(tb);
        sv1.clear();

        {
            bm::chrono_taker<> tt(cout, "rsc_sparse_vector()::decode() test (sparse)", PerfRepeats(REPEATS*10) );
            unsigned from = 0;
            for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
            {
                sz = csv1.decode(&vect[0], from, dec_size);
                assert(sz); (void)sz;
                from += 3;//rand() % dec_size;
                if (from > csv1.size())
                    from = 0;
            } // for
        }
        {
            bm::chrono_taker<> tt(cout, "rsc_sparse_vector()::decode_buf() test (sparse)", PerfRepeats(REPEATS*10) );
            unsigned from = 0;
            for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
            {
                sz1 = csv1.decode_buf(&vect1[0], &vect2[0], from, dec_size);
                assert(sz); (void)sz;
                from += 3;//rand() % dec_size;
                if (from > csv1.size())
                    from = 0;
            } // for
        }
        assert (sz == sz1);
        for (unsigned i = 0; i < sz; ++i)
        {
            auto v = vect[i];
            auto v1 = vect1[i];
            if (v != v1)
            {
                std::cerr << "decode integrity check failed" << std::endl;
                assert(0);  exit(1);
            }
        }

    }

    FillSparseNullVector(sv1, test_size, 64, 5);
    {
        rsc_sparse_vector_u32 csv1;
        csv1.load_from(sv1);
        csv1.optimize(tb);
        sv1.clear();

        {
            bm::chrono_taker<> tt(cout, "rsc_sparse_vector<>::decode() test (dense)", PerfRepeats(REPEATS*10) );
            unsigned from = 0;
            for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
            {
                sz = csv1.decode(&vect[0], from, dec_size);

                assert(sz);(void)sz;
                from += 7; // rand() % dec_size;
                if (from > csv1.size())
                    from = 0;
            } // for
        }
        {
            bm::chrono_taker<> tt(cout, "rsc_sparse_vector()::decode_buf() test (dense)", PerfRepeats(REPEATS*10) );
            unsigned from = 0;
            for (unsigned i = 0; i < PerfRepeats(REPEATS*10); ++i)
            {
                sz1 = csv1.decode_buf(&vect1[0], &vect2[0], from, dec_size);
                assert(sz); (void)sz;
                from += 7; // rand() % dec_size;
                if (from > csv1.size())
                    from = 0;
            } // for
        }
        assert (sz == sz1);
        for (unsigned i = 0; i < sz; ++i)
        {
            assert(vect[i] == vect1[i]);
        }

    }



}




static
void OptimizeTest()
{
    std::vector<bvect> bv_coll;
    std::vector<bvect> bv_coll_control;

    GenerateTestCollection(&bv_coll, 100, 80000000, false);
    bv_coll_control = bv_coll;
    
    BM_DECLARE_TEMP_BLOCK(tb)
    {
        bm::chrono_taker<> tt(cout, "bvector<>::optimize() ", 1);
        for (unsigned k = 0; k < bv_coll.size(); ++k)
        {
            bv_coll[k].optimize(tb);
        }
    }
    for (unsigned k = 0; k < bv_coll.size(); ++k)
    {
        const bvect& bv1 = bv_coll[k];
        const bvect& bv2 = bv_coll_control[k];
        int cmp = bv1.compare(bv2);
        if (cmp != 0)
        {
            std::cerr << "Optimization error!" << endl;
            exit(1);
        }
    }

    
}

static
void AggregatorTest()
{
    int res;
    bvect* bv_arr[128] = { 0, };
    bvect* bv_arr2[128] = { 0, };
    bm::aggregator<bvect> agg;
    
    std::vector<bvect> bv_coll;
    GenerateTestCollection(&bv_coll, 25, 80000000);
    std::vector<bvect> bv_coll2;
    GenerateTestCollection(&bv_coll2, 7, 50000000);

    if (!bv_coll.size())
        return;
    
    std::vector<bvect>& bvc = bv_coll;
    for (unsigned k = 0; k < bv_coll.size(); ++k)
    {
        bv_arr[k] = &(bvc[k]);
    } // for
    std::vector<bvect>& bvc2 = bv_coll2;
    for (unsigned k = 0; k < bv_coll2.size(); ++k)
    {
        bv_arr2[k] = &(bvc2[k]);
    } // for

    std::unique_ptr<bvect> bv_target1(new bvect);
    std::unique_ptr<bvect> bv_target2(new bvect);

    {
    bm::chrono_taker<> tt(cout, "Horizontal aggregator OR ", PerfRepeats(REPEATS));
    for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        agg.combine_or_horizontal(*bv_target1, bv_arr, unsigned(bv_coll.size()));
    } // for
    }

    {
    bm::chrono_taker<> tt(cout, "aggregator OR", PerfRepeats(REPEATS));
    for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        agg.combine_or(*bv_target2, bv_arr, unsigned(bv_coll.size()));
    } // for
    }

    res = bv_target1->compare(*bv_target2);
    if (res != 0)
    {
        std::cerr << "Error: Aggregator OR integrity failed." << std::endl;
        exit(1);
    }


    // ------------------------------------------------------------------
    {
    bm::chrono_taker<> tt(cout, "Horizontal aggregator AND", PerfRepeats(REPEATS));
    for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        agg.combine_and_horizontal(*bv_target1, bv_arr, unsigned(bv_coll.size()));
    } // for
    }

    {
    bm::chrono_taker<> tt(cout, "aggregator AND", PerfRepeats(REPEATS));
    for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        agg.combine_and(*bv_target2, bv_arr, unsigned(bv_coll.size()));
    } // for
    }
    auto and_cnt = bv_target1->count();

    res = bv_target1->compare(*bv_target2);
    if (res != 0)
    {
        std::cerr << "Error: Aggregator AND integrity failed." << std::endl;
        exit(1);
    }

    {
    bm::chrono_taker<> tt(cout, "Horizontal aggregator AND-SUB", PerfRepeats(REPEATS));
    for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        agg.combine_and_sub_horizontal(*bv_target1,
                                        bv_arr, unsigned(bv_coll.size()),
                                        bv_arr2, unsigned(bv_coll2.size())
                                        );
    } // for
    }
    
    auto and_sub_cnt = bv_target1->count();
    if (and_sub_cnt > and_cnt)
    {
        std::cerr << "Error: Aggregator count AND-SUB integrity failed." << std::endl;
        exit(1);
    }

    {
    bm::chrono_taker<> tt(cout, "aggregator AND-SUB", PerfRepeats(REPEATS));
    for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        agg.combine_and_sub(*bv_target2,
                            bv_arr, unsigned(bv_coll.size()),
                            bv_arr2, unsigned(bv_coll2.size()),
                            false
                            );
    } // for
    }
    
    res = bv_target1->compare(*bv_target2);
    if (res != 0)
    {
        std::cerr << "Error: Aggregator AND-SUB integrity failed." << std::endl;
        exit(1);
    }


    for (size_t i = 0; i < bv_coll.size(); ++i)
        bv_arr[i]->freeze();
    for (size_t i = 0; i < bv_coll2.size(); ++i)
        bv_arr2[i]->freeze();


    {
    bm::chrono_taker<> tt(cout, "aggregator AND-SUB (RO)", PerfRepeats(REPEATS));
    for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
    {
        agg.combine_and_sub(*bv_target2,
                            bv_arr, unsigned(bv_coll.size()),
                            bv_arr2, unsigned(bv_coll2.size()),
                            false
                            );
    } // for
    }
    res = bv_target1->compare(*bv_target2);
    if (res != 0)
    {
        std::cerr << "Error: Aggregator AND-SUB integrity failed. (RO)" << std::endl;
        exit(1);
    }

    //std::cout << bv_target1->count() << std::endl;
}


static
void BvectorShiftTest()
{

    {
        std::vector<bvect> bv_coll;
        GenerateTestCollection(&bv_coll, 25, 80000000);

        if (!bv_coll.size())
            return;

        {
            bm::chrono_taker<> tt(cout, "bvector<>::shift_right() ", PerfRepeats(REPEATS));
            for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
            {
                for (unsigned k = 0; k < bv_coll.size(); ++k)
                {
                    bv_coll[k].shift_right();
                } // for
            } // for
        }
    }

    {
        std::vector<bvect> bv_coll;
        GenerateTestCollection(&bv_coll, 25, 80000000);

        if (!bv_coll.size())
            return;

        {
            bm::chrono_taker<> tt(cout, "bvector<>::shift_left() ", PerfRepeats(REPEATS));
            for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
            {
                for (unsigned k = 0; k < bv_coll.size(); ++k)
                {
                    bv_coll[k].shift_left();
                } // for
            } // for
        }
    }


    bvect mask_bv; // mask vector
    mask_bv.init();
    generate_bvector(mask_bv, 75000000, false); // mask is shorter on both ends

    std::vector<bvect> bv_coll1;
    GenerateTestCollection(&bv_coll1, 25, 80000000);
    
    std::vector<bvect> bv_coll2;
    GenerateTestCollection(&bv_coll2, 25, 80000000);
    

    {
        {
            bm::chrono_taker<> tt(cout, "bvector<>::shift_right()+AND ", PerfRepeats(REPEATS));
            for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
            {
                bvect bv(mask_bv);
                for (unsigned k = 0; k < bv_coll1.size(); ++k)
                {
                    bv.shift_right();
                    bv &= bv_coll1[k];
                } // for
            } // for
        }
    }

    {
        bm::aggregator<bvect> agg;
        
        {
            bm::chrono_taker<> tt(cout, "aggregator::shift_right_and() ", PerfRepeats(REPEATS));
            agg.add(&mask_bv);
            for (unsigned k = 0; k < bv_coll2.size(); ++k)
            {
                agg.add(&bv_coll2[k]);
            }
            for (unsigned i = 0; i < PerfRepeats(REPEATS); ++i)
            {
                bvect bv;
                agg.combine_shift_right_and(bv);
            }
        }
    }
/*
    // check correcness
    //
    for (unsigned k = 0; k < bv_coll1.size(); ++k)
    {
        const bvect& bv1 = bv_coll1[k];
        const bvect& bv2 = bv_coll2[k];
        auto cmp = bv1.compare(bv2);
        if (cmp != 0)
        {
            cerr << "Mismatch error!" << endl;
            exit(1);
        }
    } // for
*/

    //std::cout << bv_target1->count() << std::endl;
}



static
void Set2SetTransformTest()
{
    svect   sv;
    
    FillSparseIntervals(sv);
    BM_DECLARE_TEMP_BLOCK(tb)
    sv.optimize(tb);
    
    bvect bv_values;
    bvect bv_non_values;
    bvect bv_sample;
    bvect bv_non_sample;

    {
        bm::sparse_vector_scanner<svect> scanner;
        scanner.find_nonzero(sv, bv_values);
        scanner.find_zero(sv, bv_non_values);
    
        unsigned non_v_count = bv_non_values.count() / 20;
        if (non_v_count > 3000000)
            non_v_count = 3000000;

        if (non_v_count)
        {
            bm::random_subset<bvect> rand_sampler;
            rand_sampler.sample(bv_sample, bv_values, 6000000);
            rand_sampler.sample(bv_non_sample, bv_non_values, non_v_count);
            //cout << "zero mix = " << bv_non_sample.count() << endl;
            bv_sample |= bv_non_sample; // add some missing values
        }
    }
    
    bm::set2set_11_transform<svect> set2set;
    int cnt = 0;
    {
        bm::chrono_taker<> tt(cout, "set2set_11_transform::run()", PerfRepeats(REPEATS/10));
        for (unsigned i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            bvect bv_out;
            set2set.run(bv_sample, sv, bv_out);
            cnt += bv_out.any();
        }
    }

    bv_sample.freeze();
    sv.freeze();

    int cnt2 = 0;
    {
        bm::chrono_taker<> tt(cout, "set2set_11_transform::run() (RO)", PerfRepeats(REPEATS/10));
        for (unsigned i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            bvect bv_out;
            set2set.run(bv_sample, sv, bv_out);
            cnt2 += bv_out.any();
        }
    }

    assert(cnt == cnt2);


    /*
    {
    TimeTaker tt("set2set_11_transform::one_pass_run", PerfRepeats(REPEATS/10));

        for (unsigned i = 0; i < PerfRepeats(REPEATS/10); ++i)
        {
            bvect bv_out;
            set2set.one_pass_run(bv_sample, sv, bv_out);

            cnt += bv_out.any();
        }
    }
    */
    g_fl_cnt += float(cnt); // to fool some smart compilers like ICC using global

}

static
void RangeCopyTest()
{
    const unsigned vect_max = BSIZE;
    bvect bv;
    generate_bvector(bv, vect_max);

    {
        bm::chrono_taker<> tt(cout, "bvector<>::copy_range()", PerfRepeats(REPEATS * 25));
        for (unsigned i = 0; i < PerfRepeats(REPEATS * 25); ++i)
        {
            unsigned from = vect_max / 4;
            from = from * (unsigned)(rand() % 3);
            unsigned to = from + 1 + (unsigned)(65536 * rand() % 5);
            bvect bv_cp;
            bv_cp.copy_range(bv, from, to);
        } // for
    }
    {
        bm::chrono_taker<> tt(cout, "bvector<>:: copy range constructor", PerfRepeats(REPEATS * 25));
        for (unsigned i = 0; i < PerfRepeats(REPEATS * 25); ++i)
        {
            unsigned from = vect_max / 4;
            from = from * (unsigned)(rand() % 3);
            unsigned to = from + 1 + (unsigned)(65536 * rand() % 5);
            bvect bv_cp(bv, from, to);
        } // for
    }

    {
        bm::chrono_taker<> tt(cout, "copy range with AND", PerfRepeats(REPEATS * 25));
        for (unsigned i = 0; i < PerfRepeats(REPEATS * 25); ++i)
        {
            unsigned from = vect_max / 4;
            from = from * (unsigned)(rand() % 3);
            unsigned to = from + 1 + (unsigned)(65536 * rand() % 5);
            bvect bv_cp;
            bv_cp.set_range(from, to);
            bv_cp &= bv;
        } // for
    }
}

/// Reference (naive) interval detector based on population counting 
/// and boundaries tests
///
/// @internal Validate interval search behavior for one vector type.
template<typename BV>
bool test_interval(const BV& bv,
        typename BV::size_type left, typename BV::size_type right) noexcept
{
    if (left > right)
        bm::xor_swap(left, right); // make sure left <= right
    bool is_left(0), is_right(0);
    if (left) // check left-1 bit (if exists)
        is_left = bv.test(left - 1);
    if ((is_left == false) && (right < bm::id_max - 1))
        is_right = bv.test(right + 1); // check [...right] range condition
    if (is_left == false && is_right == false)
    {
        typename BV::size_type cnt = bv.count_range(left, right);
        if (cnt == (1 + right - left))
            return true;
    }
    return false;
}

static
void IntervalsTest()
{
    const unsigned vect_max = g_perf_options.fast ? 1000000u : BSIZE * 2;
    bvect bv, bv_inv;

    // generate the test vector
    {
        bool b;
        bvect::size_type istart(0), ilen(0);
        bvect::bulk_insert_iterator iit(bv);
        for (istart = 0; istart < vect_max; )
        {
            for (bvect::size_type i = istart; i <= (istart+ilen); ++i)
            {
                iit = i;
            } // for i
            iit.flush();

            ilen += 1;
            b = bv.test(istart + ilen); (void)b;
            assert(!b);
            istart += (ilen + 2);
            if (ilen > 1024)
                ilen = 0;
            
        } // for istart
    }
    bv_inv = bv;
    bv_inv.invert();
    //auto cnt = bm::count_intervals(bv);
    //cout << cnt << endl;

    const char* msg = "bvector<>::is_all_one_range() (BITS)";
    const char* msg2 = "bvector<>::any_range() (BITS)";
    const char* msg3 = "bvector<>::count_range() (BITS)";
    const char* msg4 = "bvector<>::is_interval() (BITS)";
    const char* msg5 = "reference_is_interval() (BITS)";
    const char* msg6 = "bvector<>::find_interval_start() (BITS)";
    const char* msg7 = "bvector<>::find_interval_end() (BITS)";
    const char* msg8 = "interval_enumerator<> (BITS)";
    const char* msg9 = "bvector<>::enumerator (BITS)";

    for (unsigned pass = 0; pass < 2; ++pass)
    {
        {
            bm::chrono_taker<> tt(cout, msg3, PerfRepeats(REPEATS * 1));
            bvect::size_type istart(0), ilen(0);
            for (istart = 0; istart < vect_max; )
            {
                for (bvect::size_type i = istart; i <= (istart + ilen); ++i)
                {
                    auto cnt = bv.count_range(istart, i);
                    if (!cnt)
                    {
                        cerr << "Errro: count_range test failed! (1)" << endl;
                        assert(0); exit(1);
                    }
                    auto icnt = bv_inv.count_range(istart, i);
                    if (icnt)
                    {
                        cerr << "Errro: count_range test failed! (2)" << endl;
                        assert(0); exit(1);
                    }
                } // for i
                ilen += 1;
                istart += (ilen + 2);
                if (ilen > 1024)
                    ilen = 0;
            } // for istart
        }

        {
            bm::chrono_taker<> tt(cout, msg, PerfRepeats(REPEATS * 1));
            bvect::size_type istart(0), ilen(0);
            for (istart = 0; istart < vect_max; )
            {
                for (bvect::size_type i = istart; i <= (istart+ilen); ++i)
                {
                    bool all_one = bv.is_all_one_range(istart, i);
                    if (!all_one)
                    {
                        cerr << "Errro: is_all_one_range test failed! (1)" << endl;
                        assert(0); exit(1);
                    }
                    all_one = bv_inv.is_all_one_range(istart, i);
                    if (all_one)
                    {
                        cerr << "Errro: is_all_one_range test failed! (2)" << endl;
                        assert(0); exit(1);
                    }
                } // for i
                ilen += 1;
                istart += (ilen + 2);
                if (ilen > 1024)
                    ilen = 0;
            } // for istart
        }

        {
            bm::chrono_taker<> tt(cout, msg4, PerfRepeats(REPEATS * 1));
            bvect::size_type istart(0), ilen(0);
            for (istart = 0; istart < vect_max; )
            {
                for (bvect::size_type i = istart; i <= (istart + ilen); ++i)
                {
                    bool is_int = bm::is_interval(bv, istart, i);
                    if (!is_int)
                    {
                        if (i == istart + ilen)
                        {
                            cerr << "Error: is_interval test failed! (1)" << endl;
                            is_int = bm::is_interval(bv, istart, i); (void) is_int;
                            assert(0); exit(1);
                        }
                    }
                    else
                    {
                        assert(i == istart + ilen);
                    }

                    is_int = bm::is_interval(bv_inv, istart, i);
                    if (is_int)
                    {
                        cerr << "Errro: is_interval test failed! (2)" << endl;
                        assert(0); exit(1);
                    }
                } // for i
                ilen += 1;
                istart += (ilen + 2);
                if (ilen > 1024)
                    ilen = 0;
            } // for istart
        }

        {
            bm::chrono_taker<> tt(cout, msg5, PerfRepeats(REPEATS * 1));
            bvect::size_type istart(0), ilen(0);
            for (istart = 0; istart < vect_max; )
            {
                for (bvect::size_type i = istart; i <= (istart + ilen); ++i)
                {
                    bool is_int = test_interval(bv, istart, i);
                    if (!is_int)
                    {
                        if (i == istart + ilen)
                        {
                            cerr << "Error: test_interval test failed! (1)" << endl;
                            assert(0); exit(1);
                        }
                    }
                    else
                    {
                        assert(i == istart + ilen);
                    }
                    is_int = test_interval(bv_inv, istart, i);
                    if (is_int)
                    {
                        cerr << "Errro: test_interval test failed! (2)" << endl;
                        assert(0); exit(1);
                    }
                } // for i
                ilen += 1;
                istart += (ilen + 2);
                if (ilen > 1024)
                    ilen = 0;
            } // for istart
        }

        {
            bm::chrono_taker<> tt(cout, msg2, PerfRepeats(REPEATS * 1));
            bvect::size_type istart(0), ilen(0);
            for (istart = 0; istart < vect_max; )
            {
                for (bvect::size_type i = istart; i <= (istart+ilen); ++i)
                {
                    bool any_one = bv.any_range(istart, i);
                    if (!any_one)
                    {
                        cerr << "Errro: any_range test failed! (1)" << endl;
                        assert(0); exit(1);
                    }
                    any_one = bv_inv.any_range(istart, i);
                    if (any_one)
                    {
                        cerr << "Errro: any_range test failed! (2)" << endl;
                        assert(0); exit(1);
                    }

                } // for i
                ilen += 1;
                istart += (ilen + 2);
                if (ilen > 1024)
                    ilen = 0;
            } // for istart
        }

        {
            bm::chrono_taker<> tt(cout, msg6, PerfRepeats(REPEATS * 1));
            bvect::size_type istart(0), ilen(0);
            for (istart = 0; istart < vect_max; )
            {
                for (bvect::size_type i = istart; i <= (istart + ilen); ++i)
                {
                    bvect::size_type pos;
                    auto diff = i - istart;
                    if (!diff)
                        continue;
                    bool b = bm::find_interval_start(bv, istart+diff, pos);
                    assert(b); (void)b;
                    assert(pos == istart);
                } // for i
                ilen += 1;
                istart += (ilen + 2);
                if (ilen > 1024)
                    ilen = 0;
            } // for istart
        }

        {
            bm::chrono_taker<> tt(cout, msg7, PerfRepeats(REPEATS * 1));
            bvect::size_type istart(0), ilen(0);
            for (istart = 0; istart < vect_max; )
            {
                for (bvect::size_type i = istart; i <= (istart + ilen); ++i)
                {
                    bvect::size_type pos;
                    auto diff = i - istart;
                    if (!diff)
                        continue;
                    bool b = bm::find_interval_end(bv, istart+diff, pos);
                    assert(b); (void)b;
                    assert(pos == istart+ilen);
                } // for i
                ilen += 1;
                istart += (ilen + 2);
                if (ilen > 1024)
                    ilen = 0;
            } // for istart
        }

        bvect::size_type cnt_c = bv.count();
        {
            bm::chrono_taker<> tt(cout, msg8, PerfRepeats(REPEATS * 10));
   
            for (unsigned i = 0; i < PerfRepeats(REPEATS * 10); ++i)
            {
                bvect::size_type cnt = 0;
                bm::interval_enumerator<bvect> ien(bv);
                if (ien.valid())
                {
                    do {
                        auto s = ien.start();
                        auto e = ien.end();
                        cnt += e - s + 1;
                    } while (ien.advance());
                }
                assert(cnt == cnt_c);
                if (cnt != cnt_c)
                {
                    cerr << "Count mismatch!" << endl;
                    exit(1);
                }
            }
        }
        {
            bvect::size_type sum = 0;
            bm::chrono_taker<> tt(cout, msg9, PerfRepeats(REPEATS/4));

            for (unsigned i = 0; i < PerfRepeats(REPEATS/4); ++i)
            {
                bvect::size_type cnt = 0;
                bvect::enumerator en = bv.get_enumerator(0);
                while (en.valid())
                {
                    auto v = *en; 
                    sum += v;
                    ++cnt;
                    ++en;
                }
                assert(cnt == cnt_c);
            }

            g_fl_cnt += float(sum); // to fool some smart compilers like ICC using global

        }

        bv.optimize();
        bv_inv.optimize();

        msg = "bvector<>::is_all_one_range() (BITS+GAPS)";
        msg2 = "bvector<>::any_range() (BITS+GAPS)";
        msg3 = "bvector<>::count_range() (BITS+GAPS)";
        msg4 = "bvector<>::is_interval() (BITS+GAPS)";
        msg5 = "reference_is_interval() (BITS+GAPS)";
        msg6 = "bvector<>::find_interval_start() (BITS+GAPS)";
        msg7 = "bvector<>::find_interval_end() (BITS+GAPS)";
        msg8 = "interval_enumerator<> (BITS+GAPS)";
        msg9 = "bvector<>::enumerator (BITS+GAPS)";
    } // for pass

}

static
void RankCompressionTest()
{
    bvect bv_i1, bv_s1, bv11, bv12, bv21, bv22;
    bvect bv_i2, bv_s2;
    bvect bv11_s, bv12_s, bv21_s, bv22_s;

    generate_bvector(bv_i1);
    generate_bvector(bv_i2);
    bv_i2.optimize();

    bm::random_subset<bvect> rsub;
    rsub.sample(bv_s1, bv_i1, 1000);
    rsub.sample(bv_s2, bv_i2, 1000);
    bv_s2.optimize();

    bm::rank_compressor<bvect> rc;

    std::unique_ptr<bvect::rs_index_type> bc1(new bvect::rs_index_type());
    bv_i1.build_rs_index(bc1.get());
    std::unique_ptr<bvect::rs_index_type> bc2(new bvect::rs_index_type());
    bv_i2.build_rs_index(bc2.get());

    {
        bm::chrono_taker<> tt(cout, "Rank compression test", PerfRepeats(REPEATS * 10));
        for (unsigned i = 0; i < PerfRepeats(REPEATS * 10); ++i)
        {
            rc.compress(bv11, bv_i1, bv_s1);
            rc.compress(bv12, bv_i2, bv_s2);
        } // for
    }
    {
        bm::chrono_taker<> tt(cout, "Rank compression (by source) test", PerfRepeats(REPEATS * 10));
        for (unsigned i = 0; i < PerfRepeats(REPEATS * 10); ++i)
        {
            rc.compress_by_source(bv21, bv_i1, *bc1, bv_s1);
            rc.compress_by_source(bv22, bv_i2, *bc2, bv_s2);
        } // for
    }
    
    {
        bm::chrono_taker<> tt(cout, "Rank decompression test", PerfRepeats(REPEATS * 10));
        for (unsigned i = 0; i < PerfRepeats(REPEATS * 10); ++i)
        {
            rc.decompress(bv11_s, bv_i1, bv11);
            rc.decompress(bv12_s, bv_i2, bv12);
            rc.decompress(bv21_s, bv_i1, bv21);
            rc.decompress(bv22_s, bv_i2, bv22);
        } // for
    }

    int cmp;
    cmp = bv11_s.compare(bv_s1);
    if (cmp != 0)
    {
        std::cerr << "1. Rank check failed!" << std::endl;
        exit(1);
    }
    cmp = bv12_s.compare(bv_s2);
    if (cmp != 0)
    {
        std::cerr << "2. Rank check failed!" << std::endl;
        exit(1);
    }
    cmp = bv21_s.compare(bv_s1);
    if (cmp != 0)
    {
        std::cerr << "3. Rank check failed!" << std::endl;
        exit(1);
    }
    cmp = bv22_s.compare(bv_s2);
    if (cmp != 0)
    {
        std::cerr << "4. Rank check failed!" << std::endl;
        exit(1);
    }
    
}

/// @internal Generate sparse-vector data used by serialization benchmarks.
static
void generate_serialization_test_set(sparse_vector_u32&   sv,
                                     unsigned vector_max = BSIZE)
{
    sparse_vector_u32::back_insert_iterator bi(sv.get_back_inserter());

    unsigned v = 0;
    for (unsigned i = 0; i < vector_max; ++i)
    {
        unsigned plato = (unsigned)rand() % 16;
        for (unsigned j = 0; i < vector_max && j < plato; ++i, ++j)
        {
            *bi = v;
        } // for j
        if (++v > 100000)
            v = 0;
        unsigned nulls = (unsigned)rand() % 16;
        if (nulls)
            bi.add_null(nulls);
        i += nulls;
    } // for i

    sv.optimize();
}


/// @internal Generate paired STL and sparse-vector scanner data.
template<typename VECT, typename SVECT>
void generate_scanner_test_set(VECT&          vect,
                               bvect&         bv_null,
                               SVECT&         sv,
                               unsigned vector_max = BSIZE)
{
    auto bi(sv.get_back_inserter());

    vect.resize(vector_max);
    bv_null.reset();

    for (unsigned i = 0; i < vector_max; ++i)
    {
        unsigned vg = unsigned(rand_dis(gen));
        typename VECT::value_type v;
        if constexpr (std::is_signed<typename VECT::value_type>::value)
        {
            v = (typename VECT::value_type)vg;
            if (v & 1)
                v = -v;
        }
        else
            v = vg;

        vect[i] = v;
        bv_null[i] = true; // not NULL(assigned) element
        *bi = v; // push back an element to sparse vector
        if (i % 64 == 0)
        {
            bi.add_null(5);  // add 5 unassigned elements using back inserter
            i += 5;  // insert a small NULL plate (unassigned values)
        }
    } // for
    sv.optimize();
}

/// @internal Run equality search on a plain STL vector.
template<typename VECT>
void vector_search(const VECT&                vect,
                   const bvect&               bv_null,
                   typename VECT::value_type  value,
                   bvect&                     bv_res)
{
    bv_res.init(); // always use init() if set_bit_no_check()
    for (size_t i = 0; i < vect.size(); ++i)
    {
        if (vect[i] == value)
            bv_res.set_bit_no_check((bm::id_t)i);
    } // for
    bv_res &= bv_null; // correct results to only include non-NULL values
}

/// @internal Run greater-than search on a plain STL vector.
template<typename VECT>
void vector_search_GT(const VECT& vect,
                      const bvect&                 bv_null,
                      typename VECT::value_type    value,
                      bvect&                       bv_res)
{
    bv_res.init(); // always use init() if set_bit_no_check()
    auto sz = vect.size();
    for (size_t i = 0; i < sz; ++i)
    {
        if (vect[i] > value)
            bv_res.set_bit_no_check((bm::id_t)i);
    } // for
    bv_res &= bv_null; // correct results to only include non-NULL values
}


/// @internal Run sorted greater-than search on a plain STL vector.
template<typename VECT>
void vector_search_GT_sorted(const VECT& vect,
                             const bvect&                 bv_null,
                             typename VECT::value_type    value,
                             bvect&                       bv_res)
{
    bv_res.init(); // always use init() if set_bit_no_check()
    auto it = std::lower_bound(vect.begin(), vect.end(), value);

    if (it == vect.end())
        return;

    for (; it < vect.end(); ++it)
    {
        auto v = *it;
        if (v > value)
        {
            auto idx_from = it - vect.begin();
            bv_res.set_range(bvect::size_type(idx_from), bvect::size_type(vect.size()-1));
            break;
        }
    }
    bv_res &= bv_null; // correct results to only include non-NULL values
}




/// @internal Build deterministic search samples for scanner benchmarks.
template<typename VECT>
void generate_search_samples(VECT& search_vect,
                             size_t search_size,
                             const VECT& src_vect)
{
    assert(src_vect.size() >= search_size);
    search_vect.reserve(search_size);
    size_t step = src_vect.size() / search_size;
    for (size_t i = 0; i < src_vect.size(); i+= step)
    {
        auto v = src_vect[i];
        search_vect.push_back(v);
    } // for
    assert(search_vect.size() >= search_size);
}


static
void SparseVectorScannerCmpTest()
{
    std::vector<unsigned> vect;
    bvect bv_null;
    sparse_vector_u32 sv(bm::use_null);

    generate_scanner_test_set(vect, bv_null, sv,
                              g_perf_options.fast ? 1000000u : BSIZE / 4);

    // generate a search vector for benchmarking
    std::vector<unsigned> search_vect;
    generate_search_samples(search_vect, PerfRepeats(REPEATS), vect);

    bm::sparse_vector_scanner<sparse_vector_u32> scanner;

    bvect bv_res1, bv_res2, bv_res3, bv_res4;

    unsigned search_repeats = PerfRepeats(REPEATS);

    // run GT validation
    {
        bm::chrono_taker<> tt(cout, "GT validation", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            unsigned vs = search_vect[i];
            bvect bv1, bv2;
            vector_search_GT(vect, bv_null, vs, bv1);

            scanner.find_gt_horizontal(sv, vs, bv2, true /*NULL correct*/);
            bool eq = bv1.equal(bv2);
            if (!eq)
            {
                cerr << "ERROR: Failed GT integrity checks!" << endl;
                assert(0); exit(1);
            }
        } // for
    }


    {
        bm::chrono_taker<> tt(cout, "std::vector<> GT scan ", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            unsigned vs = search_vect[i];
            vector_search_GT(vect, bv_null, vs, bv_res1);
            bv_res1.clear();
        } // for
    }


    std::sort(vect.begin(), vect.end());
    sparse_vector_u32 sv2;
    {
        auto bi(sv2.get_back_inserter());
        for (size_t i=0; i < vect.size(); ++i)
            bi = vect[i];
        bi.flush();
    }
    sv2.optimize();

    {
        bvect bv_all;
        bv_all.set_range(0, sv2.size()-1);
        bm::chrono_taker<> tt(cout, "GT validation (sorted)", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            unsigned vs = search_vect[i];
            bvect bv1, bv2, bv3;
            vector_search_GT(vect, bv_all, vs, bv1);
            vector_search_GT_sorted(vect, bv_all, vs, bv2);

            scanner.find_gt_horizontal(sv2, vs, bv3, false /*no NULL correct*/);
            bool eq = bv1.equal(bv2);
            if (!eq)
            {
                cerr << "ERROR: Failed GT (sorted) integrity checks (1)!" << endl;
                assert(0); exit(1);
            }
            eq = bv1.equal(bv3);
            if (!eq)
            {
                cerr << "ERROR: Failed GT (sorted) integrity checks (2)!" << endl;
                assert(0); exit(1);
            }
        } // for
    }

    {
        bm::chrono_taker<> tt(cout, "std::vector<> GT scan (lower_bound) ", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            unsigned vs = search_vect[i];
            vector_search_GT_sorted(vect, bv_null, vs, bv_res3);
        } // for
    }


    vect.resize(0);
    vect.shrink_to_fit();

    {
        bm::chrono_taker<> tt(cout, "horizontal sparse vector scanner find_GT()", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            unsigned vs = search_vect[i];
            scanner.find_gt_horizontal(sv, vs, bv_res2, true /*NULL correct*/);
        } // for
    }

    {
        bm::chrono_taker<> tt(cout, "horizontal sparse vector scanner find_GT() (sorted)", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            unsigned vs = search_vect[i];
            scanner.find_gt_horizontal(sv2, vs, bv_res4, true /*NULL correct*/);
        } // for
    }


}

static
void SparseVectorScannerSignedCmpTest()
{
    std::vector<int> vect;
    bvect bv_null;
    sparse_vector_i32 sv(bm::use_null);

    generate_scanner_test_set(vect, bv_null, sv,
                              g_perf_options.fast ? 1000000u : BSIZE / 4);

    // generate a search vector for benchmarking
    std::vector<int> search_vect;
    generate_search_samples(search_vect, PerfRepeats(REPEATS), vect);

    bm::sparse_vector_scanner<sparse_vector_i32> scanner;

    bvect bv_res1, bv_res2, bv_res3, bv_res4;

    unsigned search_repeats = PerfRepeats(REPEATS);

    // run GT validation
    {
        bm::chrono_taker<> tt(cout, "GT (signed)validation", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            auto vs = search_vect[i];
            bvect bv1, bv2;
            vector_search_GT(vect, bv_null, vs, bv1);

            scanner.find_gt_horizontal(sv, vs, bv2, true /*NULL correct*/);
            bool eq = bv1.equal(bv2);
            if (!eq)
            {
                cerr << "ERROR: Failed GT integrity checks!" << endl;
                assert(0); exit(1);
            }
        } // for
    }


    {
        bm::chrono_taker<> tt(cout, "std::vector<> GT (signed) scan ", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            auto vs = search_vect[i];
            vector_search_GT(vect, bv_null, vs, bv_res1);
            bv_res1.clear();
        } // for
    }

    std::sort(vect.begin(), vect.end());
    sparse_vector_i32 sv2;
    {
        auto bi(sv2.get_back_inserter());
        for (size_t i=0; i < vect.size(); ++i)
            bi = vect[i];
        bi.flush();
    }
    sv2.optimize();

    {
        bvect bv_all;
        bv_all.set_range(0, sv2.size()-1);
        bm::chrono_taker<> tt(cout, "GT validation (signed)(sorted)", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            auto vs = search_vect[i];
            bvect bv1, bv2, bv3;
            vector_search_GT(vect, bv_all, vs, bv1);
            vector_search_GT_sorted(vect, bv_all, vs, bv2);

            scanner.find_gt_horizontal(sv2, vs, bv3, false /*no NULL correct*/);
            bool eq = bv1.equal(bv2);
            if (!eq)
            {
                cerr << "ERROR: Failed GT (sorted) integrity checks (1)!" << endl;
                assert(0); exit(1);
            }
            eq = bv1.equal(bv3);
            if (!eq)
            {
                cerr << "ERROR: Failed GT (sorted) integrity checks (2)!" << endl;
                assert(0); exit(1);
            }
        } // for
    }

    {
        bm::chrono_taker<> tt(cout, "std::vector<> GT (signed) scan (lower_bound) ", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            auto vs = search_vect[i];
            vector_search_GT_sorted(vect, bv_null, vs, bv_res3);
        } // for
    }


    vect.resize(0);
    vect.shrink_to_fit();

    {
        bm::chrono_taker<> tt(cout, "horizontal sparse vector scanner (signed) find_GT()", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            auto vs = search_vect[i];
            scanner.find_gt_horizontal(sv, vs, bv_res2, true /*NULL correct*/);
        } // for
    }

    {
        bm::chrono_taker<> tt(cout, "horizontal sparse vector scanner find_GT()(signed) (sorted)", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            auto vs = search_vect[i];
            scanner.find_gt_horizontal(sv2, vs, bv_res4, true /*NULL correct*/);
        } // for
    }

}


/**
    @internal Check unbound and bound searches before timing the same probe batches.
    @param sv Frozen sorted vector, kept alive for all scanner bindings.
    @param queries Hit keys followed by in-range miss keys in separate batches.
    @param positions Expected lower-bound row for every key in queries.
    @param group Perf record prefix identifying the fixture.
    @param passes Number of timed passes used to select the median batch duration.
    @tparam Factors Number of samples per 64K-row block for each bound scanner.
*/
template<class T, unsigned... Factors>
static
void MeasureSparseVectorBFind(const bm::sparse_vector<T, bvect>& sv,
                              const std::vector<T> (&queries)[2],
                              const std::vector<bvect::size_type> (&positions)[2],
                              const char* group, unsigned passes)
{
    using SV = bm::sparse_vector<T, bvect>;
    using size_type = typename SV::size_type;
    using clock_type = std::chrono::steady_clock;
    bm::id64_t checksum[2] = {};
    for (size_type pos : positions[0])
    {
        checksum[0] += bm::id64_t(pos) + 1;
    } // for pos
    /// @internal Dispatch once per batch so each lookup can be inlined.
    struct measurement
    {
        unsigned factor; ///< Zero denotes the unbound bfind baseline.
        std::function<bm::id64_t(unsigned)> run; ///< Run one hit or miss batch.
        std::vector<double> batch_ms[2]; ///< Hit and miss batch times in milliseconds.
    };
    bm::sparse_vector_scanner<SV> baseline;
    std::tuple<bm::sparse_vector_scanner<SV, Factors>...> scanners;
    std::vector<measurement> rows;
    auto check_and_add = [&](unsigned factor, auto lookup)
    {
        for (unsigned kind = 0; kind < 2; ++kind)
        {
            for (size_t i = 0; i < queries[kind].size(); ++i)
            {
                size_type pos = bm::id_max;
                bool found = lookup(queries[kind][i], pos);
                // bfind reports an insertion point, bfind_eq preserves pos.
                size_type expected = (kind && factor) ? bm::id_max : positions[kind][i];
                if (found != (kind == 0) || pos != expected)
                {
                    cerr << "factor=" << factor << " key=" << queries[kind][i]
                         << " found=" << found << " pos=" << pos
                         << " expected=" << expected << endl;
                    throw std::runtime_error("Sorted integer search mismatch");
                }
            } // for i
        } // for kind
        rows.push_back({factor, [lookup, &queries](unsigned kind)
        {
            bm::id64_t sum = 0;
            for (T key : queries[kind])
            {
                size_type pos = 0;
                if (lookup(key, pos))
                {
                    sum += pos + 1;
                }
            } // for key
            return sum;
        }, {}});
    };
    check_and_add(0, [&](T key, size_type& pos)
    {
        return baseline.bfind(sv, key, pos);
    });
    auto bind_and_check = [&](unsigned factor, auto& scanner)
    {
        scanner.bind(sv, true);
        check_and_add(factor, [&scanner](T key, size_type& pos)
        {
            return scanner.bfind_eq(key, pos);
        });
    };
    (bind_and_check(Factors, std::get<bm::sparse_vector_scanner<SV, Factors>>(scanners)), ...);
    if (!g_perf_options.print_timings)
    {
        return;
    }
    const std::string type_name = (std::is_signed_v<T> ? "int" : "uint")
                                + std::to_string(sizeof(T) * 8);
    for (unsigned pass = 0; pass < passes; ++pass)
    {
        // Alternate traversal order to distribute warm-cache effects.
        for (size_t i = 0; i < rows.size(); ++i)
        {
            auto& row = rows[pass & 1 ? rows.size() - 1 - i : i];
            for (unsigned j = 0; j < 2; ++j)
            {
                unsigned kind = j ^ (pass & 1);
                auto start = clock_type::now();
                bm::id64_t sum = row.run(kind);
                auto elapsed = clock_type::now() - start;
                if (sum != checksum[kind])
                {
                    throw std::runtime_error("Sorted integer search checksum mismatch");
                }
                double ms = std::chrono::duration<double, std::milli>(elapsed).count();
                row.batch_ms[kind].push_back(ms);
            } // for j
        } // for i
    } // for pass
    for (auto& row : rows)
    {
        std::string label = std::string(group) + " " + type_name;
        label += row.factor ? " bfind_eq factor=" + std::to_string(row.factor)
                            : " bfind";
        for (unsigned kind = 0; kind < 2; ++kind)
        {
            auto& times = row.batch_ms[kind];
            std::sort(times.begin(), times.end());
            bm::chrono_taker<>::print_duration(cout, label + (kind ? " miss" : " hit"),
                                               times[passes / 2]);
        } // for kind
    } // for row
}

/// Benchmark random sorted keys of type T at each sampling factor in Factors.
template<class T, unsigned... Factors>
static
void SparseVectorBFindTest()
{
    using SV = bm::sparse_vector<T, bvect>;
    using size_type = typename SV::size_type;
    // Include a partial final window in both modes.
    const unsigned count = (g_perf_options.fast ? 1u : 16u) * bm::gap_max_bits + 37u;
    const unsigned probes = g_perf_options.fast ? 256u : 8192u;
    std::mt19937_64 rng(12345);
    // Translate the same random ranks into each type's numeric domain.
    // This preserves duplicate positions and miss insertion points across
    // signed and unsigned runs without out-of-range signed conversions.
    auto random_key = [&rng]() -> T
    {
        using U = std::make_unsigned_t<T>;
        const U rank = U(rng());
        if constexpr (std::is_signed_v<T>)
        {
            constexpr U midpoint = U(1) << std::numeric_limits<T>::digits;
            return rank < midpoint ? (std::numeric_limits<T>::min)() + T(rank)
                                   : T(rank - midpoint);
        }
        else
        {
            return rank;
        }
    };
    std::vector<T> keys(count);
    for (T& key : keys)
    {
        key = random_key();
    } // for key
    std::sort(keys.begin(), keys.end());
    // Include duplicate runs straddling sample and block boundaries.
    for (unsigned i = 256; i < count; i += 256)
    {
        keys[i] = keys[i - 1];
    } // for i
    SV sv;
    {
        auto bi = sv.get_back_inserter();
        for (T key : keys)
        {
            bi = key;
        } // for key
        bi.flush();
    }
    sv.optimize();
    sv.freeze();

    std::vector<T> queries[2];
    std::vector<size_type> positions[2];
    for (unsigned kind = 0; kind < 2; ++kind)
    {
        queries[kind].reserve(probes);
        positions[kind].reserve(probes);
        while (queries[kind].size() < probes)
        {
            T key = kind ? random_key() : keys[rng() % count];
            if (!kind && queries[kind].empty())
            {
                key = keys[bm::gap_max_bits]; // Duplicate across two blocks.
            }
            if (kind && (key <= keys.front() || key >= keys.back()))
            {
                continue;
            }
            auto it = std::lower_bound(keys.begin(), keys.end(), key);
            if (kind && *it == key)
            {
                continue;
            }
            size_type pos = size_type(it - keys.begin());
            queries[kind].push_back(key);
            positions[kind].push_back(pos);
        } // while queries
    } // for kind

    MeasureSparseVectorBFind<T, Factors...>(sv, queries, positions, "sparse-bfind", PerfRepeats(5));
}

/// Benchmark a two-level directory over a billion logical rows. Populate planes
/// by runs so the fixture needs no dense array of reference keys.
static
void SparseVectorBFindLargeTest()
{
    using T = std::uint64_t;
    using SV = bm::sparse_vector<T, bvect>;
    const unsigned count = (g_perf_options.fast ? (1u << 20) : (1u << 30)) + 37;
    const unsigned probes = g_perf_options.fast ? 256u : 8192u;
    constexpr unsigned shift = 11;
    constexpr unsigned run = 256;
    constexpr unsigned high_plane = 50;
    // Row i belongs to group q = (i + shift) / run. Its key has a common
    // high bit, followed by (q << 4) | (q & 15). Runs cross block boundaries.
    SV sv;
    sv.resize(count);
    sv.get_create_slice(high_plane)->set_range(0, count - 1);
    const unsigned last_group = (count - 1 + shift) / run;
    for (unsigned p = 0; p < 5 + bm::bit_scan_reverse(last_group); ++p)
    {
        T span = T(run) << (p < 4 ? p : p - 4);
        auto* plane = sv.get_create_slice(p);
        for (T i = span - shift; i < count; i += 2 * span)
        {
            plane->set_range(unsigned(i), unsigned(std::min<T>(count, i + span) - 1));
        } // for i
        plane->optimize();
    } // for p
    sv.freeze();

    std::mt19937_64 rng(12345);
    std::vector<T> queries[2];
    std::vector<bvect::size_type> positions[2];
    for (unsigned i = 0; i < probes; ++i)
    {
        // Choose interior groups so both probes go through the sample index.
        unsigned q = 1 + unsigned(rng() % (last_group - 1));
        T hit = (T(1) << high_plane) | (T(q) << 4) | (q & 15u);
        T miss = hit ^ 1u;
        queries[0].push_back(hit);
        queries[1].push_back(miss);
        positions[0].push_back(q * run - shift);
        positions[1].push_back((q + (miss > hit)) * run - shift);
    } // for i
    MeasureSparseVectorBFind<T, 128, 512>(sv, queries, positions, "sparse-bfind-large",
                                          PerfRepeats(11));
}

// -----------------------------------------------------------------------------

static
void SparseVectorScannerTest()
{
    std::vector<unsigned> vect;
    bvect bv_null;
    sparse_vector_u32 sv(bm::use_null);
    
    generate_scanner_test_set(vect, bv_null, sv,
                              g_perf_options.fast ? 1000000u : BSIZE / 4);

    // generate a search vector for benchmarking
    std::vector<unsigned> search_vect;
    {
        bm::bvector<> bv_tmp;
        search_vect.reserve(PerfRepeats(REPEATS));
        for (unsigned i = 0; i < PerfRepeats(REPEATS);)
        {
            bm::id_t idx = bm::id_t(rand_dis(gen));
            if (!bv_tmp.test(idx)) // check if number is unique
            {
                search_vect.push_back(idx);
                bv_tmp[idx] = 1;
                ++i;
            }
        }
    }

    bm::sparse_vector_scanner<sparse_vector_u32> scanner;

    bvect bv_res1, bv_res2, bv_res3, bv_res4;

    unsigned search_repeats = PerfRepeats(REPEATS);
    {
        bm::chrono_taker<> tt(cout, "std::vector<> scan ", search_repeats);
        for (unsigned i = 0; i < search_repeats; ++i)
        {
            unsigned vs = search_vect[i];
            vector_search(vect, bv_null, vs, bv_res1);
        } // for
    }
    vect.resize(0);
    vect.shrink_to_fit();

    {
    bm::chrono_taker<> tt(cout, "horizontal sparse vector scanner find_eq()", search_repeats);
    for (unsigned i = 0; i < search_repeats; ++i)
    {
        {
        bvect bv1;
        scanner.find_eq_with_nulls_horizontal(sv, search_vect[i], bv1);
        bv_res2 |= bv1;
        }
    } // for
    scanner.correct_nulls(sv, bv_res2);
    }
    
    {
    bm::chrono_taker<> tt(cout, "sparse vector scanner find_eq() ", search_repeats);
    {
        scanner.find_eq(sv, search_vect.begin(), search_vect.end(), bv_res3);
    } // for
    }
    
    int res = bv_res3.compare(bv_res1);
    if (res != 0)
    {
        std::cerr << "1. Sparse scanner integrity check failed!" << std::endl;
        exit(1);
    }

    res = bv_res2.compare(bv_res1);
    if (res != 0)
    {
        std::cerr << "2. Sparse scanner integrity check failed!" << std::endl;
        exit(1);
    }

    sv.freeze();
    {
    bm::chrono_taker<> tt(cout, "sparse vector scanner find_eq() (RO)", search_repeats);
    {
        scanner.find_eq(sv, search_vect.begin(), search_vect.end(), bv_res4);
    } // for
    }

    res = bv_res4.compare(bv_res1);
    if (res != 0)
    {
        std::cerr << "3. Sparse scanner integrity check failed! (RO)" << std::endl;
        exit(1);
    }


}



/// @internal Generate string data used by pipeline scanner benchmarks.
inline
void GeneratePipelineTestData(std::vector<string>& str_coll,
                              str_svect_type&      str_sv,
                              unsigned max_coll = 8000000,
                              unsigned repeat_factor=10)
{
    auto bi(str_sv.get_back_inserter());
    string str;
    for (unsigned i = 10; i < max_coll; i+= (rand()&0xF))
    {
        switch (i & 0xF)
        {
        case 0: str = "AB"; break;
        case 1: str = "GTx"; break;
        case 2: str = "cnv"; break;
        default: str = "AbY11"; break;
        }
        str.append(to_string(i));

        for (unsigned k = 0; k < repeat_factor; ++k)
        {
            str_coll.emplace_back(str);
            bi = str;
        }
    } // for i
    bi.flush();
}

static
void SparseVectorPipelineScannerTest()
{
   const unsigned max_coll = g_perf_options.fast ? 1000000u : 8000000u;
   std::vector<string> str_coll;
   str_svect_type      str_sv;


   GeneratePipelineTestData(str_coll, str_sv, max_coll, 10);

    str_sv.remap();
    str_sv.optimize();


    //bm::print_svector_stat(str_sv);

    unsigned test_runs = PerfRepeats(10000);
    std::vector<string> str_test_coll;
    for (bvect::size_type i = 0; i < test_runs; ++i)
    {
        bvect::size_type idx = (unsigned) rand() % test_runs;
        if (idx >= test_runs)
            idx = test_runs/2;
        str_test_coll.push_back(str_coll[idx]);
    }
    assert(str_test_coll.size() == test_runs);

    unsigned search_repeats = test_runs;

    std::vector<unique_ptr<bvect> > res_vec1;
    bm::sparse_vector_scanner<str_svect_type> scanner;

    {
        bm::chrono_taker<> tt(cout, "scanner::find_eq_str()", search_repeats);

        for (bvect::size_type i = 0; i < test_runs; ++i)
        {
            const string& str = str_test_coll[i];
            str_svect_type::bvector_type* bv_res(new bvect);
            scanner.find_eq_str(str_sv, str.c_str(), *bv_res);
            res_vec1.emplace_back(unique_ptr<bvect>(bv_res));
        } // for
    }

    bm::sparse_vector_scanner<str_svect_type>::pipeline<> pipe(str_sv);
    {
        bm::chrono_taker<> tt(cout, "scanner::pipeline find_eq_str()", search_repeats);

        for (bvect::size_type i = 0; i < test_runs; ++i)
        {
            const string& str = str_test_coll[i];
            pipe.add(str.c_str());
        }
        pipe.complete(); // finish the pipeline construction with this call
        scanner.find_eq_str(pipe); // run the search pipeline
    }

    bm::sparse_vector_scanner<str_svect_type>::pipeline<bm::agg_opt_only_counts> pipe2(str_sv);
    {
        bm::chrono_taker<> tt(cout, "scanner::pipeline find_eq_str()-count()", search_repeats);

        for (bvect::size_type i = 0; i < test_runs; ++i)
        {
            const string& str = str_test_coll[i];
            pipe2.add(str.c_str());
        }
        pipe2.complete(); // finish the pipeline construction with this call
        scanner.find_eq_str(pipe2); // run the search pipeline
    }

    unsigned c1 = 0;
    bvect bv_or_acc;
    {
        auto& res_vect = pipe.get_bv_res_vector();
        auto& cnt_vect = pipe2.get_bv_count_vector();

        for (size_t i = 0; i < res_vect.size(); ++i)
        {
            const bvect* bv1 = res_vec1[i].get();
            const auto* bv = res_vect[i];
            assert(bv);
            bool match = bv1->equal(*bv);
            assert(match); (void)match;
            auto c = cnt_vect[i];
            auto cnt = bv->count();
            assert(cnt == c);
            c1 += cnt; c1+= c;
            bv_or_acc |= *bv;
        }
    }
    if (!c1)
        cout << "\r";

    bvect bv_or;
    typedef bm::agg_run_options<false, false> scanner_custom_opt;
    bm::sparse_vector_scanner<str_svect_type>::pipeline<scanner_custom_opt> pipe3(str_sv);
    {
        bm::chrono_taker<> tt(cout, "scanner::pipeline find_eq_str()-OR", search_repeats);
        pipe3.set_or_target(&bv_or); // Assign OR aggregation target

        for (bvect::size_type i = 0; i < test_runs; ++i)
        {
            const string& str = str_test_coll[i];
            pipe3.add(str.c_str());
        }
        pipe3.complete(); // finish the pipeline construction with this call
        scanner.find_eq_str(pipe3); // run the search pipeline
    }
    bool match = bv_or.equal(bv_or_acc);
    if (!match)
    {
        cerr << "scanner::pipeline<>-OR vector mismatch!" << endl;
        assert(0);
        exit(1);
    }

    bv_or.clear(true);

    typedef bm::agg_run_options<false, true> scanner_custom_opt4;
    bm::sparse_vector_scanner<str_svect_type>::pipeline<scanner_custom_opt4> pipe4(str_sv);
    {
        bm::chrono_taker<> tt(cout, "scanner::pipeline find_eq_str()-count-OR", search_repeats);
        pipe4.set_or_target(&bv_or); // Assign OR aggregation target

        for (bvect::size_type i = 0; i < test_runs; ++i)
        {
            const string& str = str_test_coll[i];
            pipe4.add(str.c_str());
        }
        pipe4.complete(); // finish the pipeline construction with this call
        scanner.find_eq_str(pipe4); // run the search pipeline
    }

    match = bv_or.equal(bv_or_acc);
    if (!match)
    {
        cerr << "scanner::pipeline<>-count-OR vector mismatch!" << endl;
        assert(0);
        exit(1);
    }

    bv_or.clear(true);
    str_sv.freeze();

    bm::sparse_vector_scanner<str_svect_type>::pipeline<scanner_custom_opt4> pipe5(str_sv);
    {
        bm::chrono_taker<> tt(cout, "scanner::pipeline find_eq_str()-count-OR (RO)", search_repeats);
        pipe5.set_or_target(&bv_or); // Assign OR aggregation target

        for (bvect::size_type i = 0; i < test_runs; ++i)
        {
            const string& str = str_test_coll[i];
            pipe5.add(str.c_str());
        }
        pipe5.complete(); // finish the pipeline construction with this call
        scanner.find_eq_str(pipe5); // run the search pipeline
    }

    match = bv_or.equal(bv_or_acc);
    if (!match)
    {
        cerr << "scanner::pipeline<>-count-OR vector mismatch (RO)!" << endl;
        assert(0);
        exit(1);
    }



    {
        auto& res_vect = pipe.get_bv_res_vector();
        auto& cnt_vect = pipe4.get_bv_count_vector();

        for (size_t i = 0; i < res_vect.size(); ++i)
        {
            const bvect* bv1 = res_vec1[i].get();
            auto c = cnt_vect[i];
            auto cnt = bv1->count();
            assert(cnt == c);
            if (cnt != c)
            {
                cerr << "Failed count check!" << endl;
                exit(1);
            }
        }
    }

}


static
void SparseVectorSerializationTest()
{
    const unsigned char* buf;
    bool eq;
    size_t sz1, sz2;

    sparse_vector_u32 sv1(bm::use_null);
    sparse_vector_u32 sv2(bm::use_null);
    sparse_vector_u32 sv3(bm::use_null);

    unsigned sv_size = g_perf_options.fast ? 1000000u : BSIZE;
    if constexpr (sizeof(void*) == 4)
    {
        sv_size = sv_size / 2;
    }

    generate_serialization_test_set(sv1, sv_size);

    bm::sparse_vector_serial_layout<sparse_vector_u32> sv_lay;

    bm::sparse_vector_serializer<sparse_vector_u32> sv_serializer;
    bm::sparse_vector_deserializer<sparse_vector_u32> sv_deserial;


    {
        {
            bm::chrono_taker<> tt(cout, "bm::sparse_vector<> serialization XOR disabled ", 1);

            sv_serializer.set_xor_ref(false); // disable XOR compression
            sv_serializer.serialize(sv1, sv_lay);
        }

        buf = sv_lay.buf();
        sz1 = sv_lay.size();

        sv_deserial.deserialize(sv2, buf);

        eq = sv1.equal(sv2);
        if (!eq)
        {
            cerr << "Error: SparseVectorSerializationTest() integrity failure! (1)" << endl;
            sparse_vector_u32::size_type pos;

            bool f = bm::sparse_vector_find_first_mismatch(sv1, sv2, pos);
            assert(f);
            cerr << "Mismatch at: " << pos << " " << f << endl;

            sv_deserial.deserialize(sv2, buf);

            exit(1);
        }
        sv2.resize(0);
    }

    {
        bm::chrono_taker<> tt(cout, "bm::sparse_vector<> serialization XOR enabled ", 1);
        sv_serializer.set_xor_ref(true); // enable XOR compression
        sv_serializer.serialize(sv1, sv_lay);
    }

    buf = sv_lay.buf();
    sz2 = sv_lay.size();
    sv_deserial.deserialize(sv3, buf);
    eq = sv1.equal(sv3);
    if (!eq)
    {
        cerr << "Error: SparseVectorSerializationTest() integrity failure! (2)" << endl;
        sparse_vector_u32::size_type pos;
        bool f = bm::sparse_vector_find_first_mismatch(sv1, sv3, pos);
        assert(f); (void)f;
        cerr << "Mismatch at: " << pos << endl;

        sv_deserial.deserialize(sv3, buf);

        exit(1);
    }

    if (sz2 >= sz1)
    {
        cerr << "XOR negative compression!" << endl;
        assert(0);
    }
    else
    {
        //cout << "sz1 = " << sz1 << " gain=" << (sz1 - sz2) << endl;
    }

}

static
void SparseVectorRangeDeserializationTest()
{
    std::vector<unsigned> vect;
    bvect bv_null;
    sparse_vector_u32 sv1(bm::use_null);
    sparse_vector_u32 sv2(bm::use_null);

    unsigned sv_size = g_perf_options.fast ? 1000000u : BSIZE;
    if (bm::conditional<sizeof(void*) == 4>::test())
    {
        sv_size = sv_size / 2;
    }
    generate_scanner_test_set(vect, bv_null, sv1, sv_size);

    bm::sparse_vector_deserializer<sparse_vector_u32> sv_deserial;
    bm::sparse_vector_serializer<sparse_vector_u32> sv_serializer;
    sv_serializer.set_bookmarks(true, 64);

    bm::sparse_vector_serial_layout<sparse_vector_u32> sv_lay;
    const unsigned char* buf;

    sv_serializer.serialize(sv1, sv_lay);

    buf = sv_lay.buf();
    
    {
        bm::chrono_taker<> tt(cout, "bm::sparse_vector<> Range Deserialization() - NO bookmarks ", 1);
        for (unsigned i = 0; i < 15; ++i)
        {
            sv_deserial.deserialize(sv2, buf, 0, 65536 * 2);
            sv_deserial.deserialize(sv2, buf, sv_size / 4, sv_size / 2);
            sv_deserial.deserialize(sv2, buf, sv_size / 2, (65536 * 2) + (sv_size / 2));
        }
    }

    assert(sv1.size() == sv2.size());
    // validation
    {
        sparse_vector_u32::size_type to = (65536 * 2) + (sv_size / 2);
        for (sparse_vector_u32::size_type from = sv_size / 2; from <= to; ++from)
        {
            auto v1 = sv1[from];
            auto v2 = sv2[from];
            if (v1 != v2)
            {
                cerr << "Range extraction failed!" << endl;
                exit(1);
            }
        }
    }


    // book-mark enabled serialization
    //
    sv_serializer.set_bookmarks(false);
    sv_serializer.serialize(sv1, sv_lay);

    buf = sv_lay.buf();

    {
        bm::chrono_taker<> tt(cout, "bm::sparse_vector<> Range Deserialization() - WITH bookmarks ", 1);
        for (unsigned i = 0; i < 15; ++i)
        {
            sv_deserial.deserialize_range(sv2, buf, 0, 65536 * 2);
            sv_deserial.deserialize_range(sv2, buf, sv_size / 4, sv_size / 2);
            sv_deserial.deserialize_range(sv2, buf, sv_size / 2, (65536 * 2) + (sv_size / 2));
        }
    }

    // validation
    //
    {
        sparse_vector_u32::size_type to = (65536 * 2) + (sv_size / 2);
        for (sparse_vector_u32::size_type from = sv_size / 2; from <= to; ++from)
        {
            auto v1 = sv1[from];
            auto v2 = sv2[from];
            if (v1 != v2)
            {
                cerr << "Bookmark Range extraction failed!" << endl;
                exit(1);
            }
        }
    }

}


/// @internal Generate sparse-vector content for AND-deserialization tests.
static
void generate_and_deserialization_test_set(sparse_vector_u32& sv,
                                           unsigned vector_max)
{
    std::mt19937 local_gen(11);
    std::uniform_int_distribution<unsigned> value_dist(0, 69999);
    std::uniform_int_distribution<unsigned> null_dist(0, 3);

    sparse_vector_u32::back_insert_iterator bi(sv.get_back_inserter());
    for (unsigned i = 0; i < vector_max; ++i)
    {
        if (null_dist(local_gen) == 0) // 25% NULLs
            bi.add_null();
        else
            *bi = value_dist(local_gen);
    }
    bi.flush();
    sv.optimize();
}

/// @internal Generate a mask for sparse-vector AND-deserialization tests.
static
void generate_and_deserialization_mask(bvect& mask_bv,
                                       unsigned vector_max,
                                       unsigned case_id)
{
    mask_bv.clear(true);
    switch (case_id)
    {
    case 0: // single point at known float/XOR debug mismatch location
        mask_bv.set(9980000);
        break;
    case 1: // one island in the middle
        mask_bv.set_range(vector_max / 2 - 20000, vector_max / 2 + 20000);
        break;
    case 2: // five sub-block islands, first one is a single point
        for (unsigned i = 0; i < 5; ++i)
        {
            unsigned from = (i == 0) ? bm::gap_max_bits * 2 + 7 :
                                        vector_max / 10 + i * (vector_max / 5);
            unsigned len = (i == 0) ? 1 : 2048 + i * 1379;
            BM_ASSERT(len < 10000);
            unsigned to = from + len - 1;
            if (to >= vector_max)
                to = vector_max - 1;
            mask_bv.set_range(from, to);
        }
        break;
    default:
        BM_ASSERT(0);
    }
    //mask_bv.optimize();
}

/// @internal Validate sparse-vector AND-deserialization results.
static
void validate_and_deserialization(const sparse_vector_u32& sv,
                                  const sparse_vector_u32& sv_out,
                                  const bvect& mask_bv,
                                  const char* name)
{
    sparse_vector_u32 sv_expected(sv);
    sv_expected.filter(mask_bv);

    bool eq = sv_expected.equal(sv_out);
    if (!eq)
    {
        sparse_vector_u32::size_type pos = 0;
        bool f = bm::sparse_vector_find_first_mismatch(sv_expected, sv_out, pos);
        cerr << "Error: sparse_vector AND deserialization validation failed: "
             << name << endl;
        if (f)
            cerr << "Mismatch at: " << pos << endl;
        assert(eq); exit(1);
    }
}

typedef bm::str_sparse_vector<char, bvect, 16> str_gather_svect_type;

/// @internal Return whether a generated string sparse-vector row is NULL.
static
bool is_str_gather_null(str_gather_svect_type::size_type idx)
{
    return (idx % 17 == 0) || ((idx & 0xFFFF) == 13);
}

/// @internal Build a deterministic string value for gather tests.
static
void make_str_gather_value(str_gather_svect_type::size_type idx, string& str)
{
    static const char* prefixes[] =
    {
        "az", "az", "bx", "cx", "gene", "rs", "tag", "nm"
    };
    const unsigned prefix_idx =
        unsigned((idx / 1024) % (sizeof(prefixes) / sizeof(prefixes[0])));
    str = prefixes[prefix_idx];
    str.append(to_string(idx));
    if ((idx & 7) == 0)
        str.append("A");
}

/// @internal Generate the string sparse-vector used by gather tests.
static
void generate_str_gather_test_set(str_gather_svect_type& str_sv,
                                  unsigned vector_max)
{
    string str;
    str_gather_svect_type::back_insert_iterator bi = str_sv.get_back_inserter();
    for (unsigned i = 0; i < vector_max; ++i)
    {
        if (is_str_gather_null(i))
            bi.add_null();
        else
        {
            make_str_gather_value(i, str);
            bi = str;
        }
    }
    bi.flush();
    str_sv.optimize();
}

/// @internal Generate masks for string gather-deserialization tests.
static
void generate_str_gather_deserialization_masks(std::vector<bvect>& mask_vect,
                                               unsigned vector_max,
                                               unsigned case_id,
                                               unsigned sample_count)
{
    mask_vect.clear();
    mask_vect.reserve(sample_count);

    std::mt19937 mask_gen(1717 + case_id * 191);
    const unsigned island_max = 40000;
    const unsigned island_limit = vector_max - island_max - 1;
    std::uniform_int_distribution<unsigned> point_dist(0, vector_max - 1);
    std::uniform_int_distribution<unsigned> island_from_dist(0, island_limit);
    std::uniform_int_distribution<unsigned> island_len_dist(256, island_max);

    for (unsigned i = 0; i < sample_count; ++i)
    {
        mask_vect.emplace_back();
        bvect& mask_bv = mask_vect.back();
        switch (case_id)
        {
        case 0:
            mask_bv.set(point_dist(mask_gen));
            break;
        case 1:
        {
            unsigned from = island_from_dist(mask_gen);
            unsigned len = island_len_dist(mask_gen);
            mask_bv.set_range(from, from + len - 1);
            break;
        }
        case 2:
            for (unsigned j = 0; j < 5; ++j)
            {
                unsigned from = island_from_dist(mask_gen);
                unsigned len = island_len_dist(mask_gen) / (j + 1);
                if (!len)
                    len = 1;
                mask_bv.set_range(from, from + len - 1);
            }
            break;
        default:
            BM_ASSERT(0);
        }
    }
    std::shuffle(mask_vect.begin(), mask_vect.end(), mask_gen);
}

/// @internal Print detailed string gather mismatch diagnostics.
static
void print_str_gather_value_mismatch(const str_gather_svect_type& str_sv,
                                     const str_gather_svect_type& str_out,
                                     str_gather_svect_type::size_type idx,
                                     const string& sv_str,
                                     const string& out_str,
                                     const char* variant_name,
                                     const char* mask_name)
{
    cerr << "Error: str_sparse_vector gather value mismatch: "
         << variant_name << ", " << mask_name
         << ", idx=" << idx
         << ", expected=" << sv_str
         << ", actual=" << out_str << endl;

    size_t len = sv_str.size() < out_str.size() ? sv_str.size() : out_str.size();
    for (size_t i = 0; i < len; ++i)
    {
        unsigned char ec = (unsigned char)sv_str[i];
        unsigned char ac = (unsigned char)out_str[i];
        if (ec == ac)
            continue;
        unsigned diff = unsigned(ec ^ ac);
        cerr << "  first byte mismatch: pos=" << i
             << ", expected_char=" << sv_str[i]
             << " (" << unsigned(ec) << ")"
             << ", actual_char=" << out_str[i]
             << " (" << unsigned(ac) << ")"
             << ", xor=" << diff << endl;
        for (unsigned bit = 0; bit < 8; ++bit)
        {
            if (!(diff & (1u << bit)))
                continue;
            unsigned plane = unsigned(i * 8 + bit);
            const bvect* src_bv = str_sv.get_bmatrix().get_row(plane);
            const bvect* out_bv = str_out.get_bmatrix().get_row(plane);
            bool src_bit = src_bv ? src_bv->test(idx) : false;
            bool out_bit = out_bv ? out_bv->test(idx) : false;
            cerr << "    candidate plane=" << plane
                 << ", bit=" << bit
                 << ", src_bit=" << src_bit
                 << ", out_bit=" << out_bit
                 << ", src_plane=" << (src_bv ? "present" : "null")
                 << ", out_plane=" << (out_bv ? "present" : "null")
                 << endl;
        }
        return;
    }
    if (sv_str.size() != out_str.size())
    {
        cerr << "  string length mismatch: expected_len=" << sv_str.size()
             << ", actual_len=" << out_str.size() << endl;
    }
}

/// @internal Diagnose one serialized plane in a string sparse-vector round trip.
static
void diagnose_str_plane_roundtrip(const str_gather_svect_type& str_sv,
                                  str_gather_svect_type::size_type idx,
                                  unsigned plane)
{
    const bvect* src_bv = str_sv.get_bmatrix().get_row(plane);
    if (!src_bv)
    {
        cerr << "  standalone plane roundtrip: plane=" << plane << " is null" << endl;
        return;
    }

    bm::serializer<bvect> bv_ser;
    typename bm::serializer<bvect>::buffer bv_buf;
    typename bvect::statistics st;
    src_bv->calc_stat(&st);
    bv_buf.resize(st.max_serialize_mem);
    size_t sz = bv_ser.serialize(*src_bv, bv_buf.data(), st.max_serialize_mem);
    bv_buf.resize(sz);

    bvect out_bv;
    bm::deserialize(out_bv, bv_buf.buf());

    bool src_bit = src_bv->test(idx);
    bool out_bit = out_bv.test(idx);
    bool eq = src_bv->equal(out_bv);
    cerr << "  standalone plane roundtrip: plane=" << plane
         << ", serialized_size=" << sz
         << ", equal=" << eq
         << ", src_bit=" << src_bit
         << ", out_bit=" << out_bit << endl;
}

/// @internal Diagnose full string sparse-vector deserialization mismatch.
static
void diagnose_str_full_deserialization_mismatch(const str_gather_svect_type& str_sv,
                                                const str_gather_svect_type& str_out)
{
    cerr << "  full structural state: src_size=" << str_sv.size()
         << ", out_size=" << str_out.size()
         << ", src_remap=" << str_sv.is_remap()
         << ", out_remap=" << str_out.is_remap()
         << ", src_nullable=" << str_sv.is_nullable()
         << ", out_nullable=" << str_out.is_nullable()
         << ", src_planes=" << str_sv.get_bmatrix().rows()
         << ", out_planes=" << str_out.get_bmatrix().rows()
         << endl;

    unsigned src_planes = unsigned(str_sv.get_bmatrix().rows());
    unsigned out_planes = unsigned(str_out.get_bmatrix().rows());
    unsigned max_planes = src_planes > out_planes ? src_planes : out_planes;
    for (unsigned plane = 0; plane < max_planes; ++plane)
    {
        const bvect* src_bv = plane < src_planes ? str_sv.get_bmatrix().get_row(plane) : 0;
        const bvect* out_bv = plane < out_planes ? str_out.get_bmatrix().get_row(plane) : 0;
        if (src_bv == out_bv)
            continue;
        if (!src_bv && out_bv)
        {
            if (!out_bv->any())
                continue;
            bvect::size_type pos = 0;
            out_bv->find(pos);
            cerr << "  first unequal plane=" << plane
                 << ", src_plane=null, out_plane=present, first_out_bit=" << pos
                 << endl;
            return;
        }
        if (src_bv && !out_bv)
        {
            if (!src_bv->any())
                continue;
            bvect::size_type pos = 0;
            src_bv->find(pos);
            cerr << "  first unequal plane=" << plane
                 << ", src_plane=present, out_plane=null, first_src_bit=" << pos
                 << endl;
            return;
        }
        bvect::size_type pos = 0;
        bool found = src_bv->find_first_mismatch(*out_bv, pos);
        if (found)
        {
            cerr << "  first unequal plane=" << plane
                 << ", mismatch_bit=" << pos
                 << ", src_bit=" << src_bv->test(pos)
                 << ", out_bit=" << out_bv->test(pos)
                 << endl;
            diagnose_str_plane_roundtrip(str_sv, pos, plane);
            break;
        }
    }

    string sv_str;
    string out_str;
    const str_gather_svect_type::size_type sv_size = str_sv.size();
    const str_gather_svect_type::size_type stride = 16u * 1024u * 1024u;
    for (str_gather_svect_type::size_type base = 0; base < sv_size; base += stride)
    {
        const str_gather_svect_type::size_type probes[] = { base, base + 1, base + 6, base + stride - 1 };
        for (unsigned i = 0; i < sizeof(probes)/sizeof(probes[0]); ++i)
        {
            str_gather_svect_type::size_type idx = probes[i];
            if (idx >= sv_size)
                continue;
            str_sv.get(idx, sv_str);
            str_out.get(idx, out_str);
            if (sv_str != out_str)
            {
                print_str_gather_value_mismatch(str_sv, str_out, idx, sv_str, out_str,
                                                "mmap-perf-full", "sample");
                diagnose_str_plane_roundtrip(str_sv, idx, 43);
                return;
            }
        }
    }
    cerr << "  full deserialize mismatch not found in sampled superblock probes" << endl;
}

/// @internal Validate selected string gather-deserialization values.
static
void validate_str_gather_deserialization(const str_gather_svect_type& str_sv,
                                         const str_gather_svect_type& str_out,
                                         const bvect& mask_bv,
                                         const char* variant_name,
                                         const char* mask_name)
{
    string sv_str;
    string out_str;

    bool size_ok = str_sv.size() == str_out.size();
    if (!size_ok)
    {
        cerr << "Error: str_sparse_vector gather deserialization size mismatch: "
             << variant_name << ", " << mask_name
             << ", expected=" << str_sv.size()
             << ", actual=" << str_out.size() << endl;
        assert(size_ok); exit(1);
    }

    bvect::enumerator en = mask_bv.first();
    for (; en.valid(); ++en)
    {
        str_gather_svect_type::size_type idx = *en;
        bool sv_null = str_sv.is_null(idx);
        bool out_null = str_out.is_null(idx);
        if (sv_null != out_null)
        {
            cerr << "Error: str_sparse_vector gather NULL mismatch: "
                 << variant_name << ", " << mask_name
                 << ", idx=" << idx
                 << ", expected_null=" << sv_null
                 << ", actual_null=" << out_null << endl;
            assert(sv_null == out_null); exit(1);
        }
        if (sv_null)
            continue;

        str_sv.get(idx, sv_str);
        str_out.get(idx, out_str);
        bool eq = sv_str == out_str;
        if (!eq)
        {
            print_str_gather_value_mismatch(str_sv, str_out, idx, sv_str, out_str,
                                            variant_name, mask_name);
            assert(eq); exit(1);
        }
    }
}

#ifndef _WIN32
/// @internal Resource counters used by mmap-backed perf diagnostics.
struct mmap_perf_resource_snapshot
{
    long max_rss;
    long min_faults;
    long maj_faults;
};

/// @internal Capture process RSS and page-fault counters.
static
mmap_perf_resource_snapshot mmap_perf_get_resource_snapshot()
{
    struct rusage ru;
    ::getrusage(RUSAGE_SELF, &ru);

    mmap_perf_resource_snapshot rs;
#if defined(__APPLE__)
    rs.max_rss = long(ru.ru_maxrss);
#else
    rs.max_rss = long(ru.ru_maxrss) * 1024L;
#endif
    rs.min_faults = long(ru.ru_minflt);
    rs.maj_faults = long(ru.ru_majflt);
    return rs;
}

/// @internal Print resource counters when memory diagnostics are enabled.
static
void mmap_perf_print_resource_snapshot(const char* label)
{
    if (!g_perf_options.print_space)
        return;
    mmap_perf_resource_snapshot rs = mmap_perf_get_resource_snapshot();
    cout << "  resource snapshot [" << label << "]: peak-rss="
         << (rs.max_rss / (1024 * 1024)) << " MB"
         << ", minor-faults=" << rs.min_faults
         << ", major-faults=" << rs.maj_faults << endl;
}

/// @internal Print resource-counter deltas when memory diagnostics are enabled.
static
void mmap_perf_print_resource_delta(const char* label,
                                    const mmap_perf_resource_snapshot& rs0,
                                    const mmap_perf_resource_snapshot& rs1)
{
    if (!g_perf_options.print_space)
        return;
    cout << "  resource delta [" << label << "]: peak-rss="
         << (rs1.max_rss / (1024 * 1024)) << " MB"
         << ", minor-faults=" << (rs1.min_faults - rs0.min_faults)
         << ", major-faults=" << (rs1.maj_faults - rs0.maj_faults) << endl;
}

/// @internal Ask the OS for random-access file behavior where supported.
static
void mmap_perf_advise_fd(int fd)
{
#ifdef F_NOCACHE
    int no_cache = 1;
    ::fcntl(fd, F_NOCACHE, no_cache);
#endif
#ifdef F_RDAHEAD
    int no_readahead = 0;
    ::fcntl(fd, F_RDAHEAD, no_readahead);
#endif
#ifdef POSIX_FADV_RANDOM
    ::posix_fadvise(fd, 0, 0, POSIX_FADV_RANDOM);
#endif
}

/// @internal Drop cached mmap/file pages where the platform exposes this hint.
static
void mmap_perf_drop_file_cache(int fd, const void* mapped_addr, size_t mapped_size)
{
#ifdef MADV_DONTNEED
    if (mapped_addr && mapped_size)
        ::madvise(const_cast<void*>(mapped_addr), mapped_size, MADV_DONTNEED);
#else
    (void)mapped_addr;
    (void)mapped_size;
#endif
#ifdef POSIX_FADV_DONTNEED
    ::posix_fadvise(fd, 0, 0, POSIX_FADV_DONTNEED);
#else
    (void)fd;
#endif
}

/// @internal Append a fixed-width hexadecimal representation.
static
void str_gather_mmap_append_hex32(string& str, unsigned v)
{
    static const char hex[] = "0123456789abcdef";
    for (int shift = 28; shift >= 0; shift -= 4)
        str.push_back(hex[(v >> shift) & 0xFu]);
}

/// @internal Build deterministic mmap gather string payload.
static
void str_gather_mmap_make_value(str_gather_svect_type::size_type idx, string& str)
{
    unsigned v = unsigned(idx * 2654435761u + 0x9E3779B9u);
    unsigned w = unsigned((idx >> 16) ^ (idx * 1597334677u) ^ 0x85EBCA6Bu);

    str.assign("svm_");
    str_gather_mmap_append_hex32(str, unsigned(idx));
    str.push_back('_');
    str_gather_mmap_append_hex32(str, v);
    str.push_back('_');
    str_gather_mmap_append_hex32(str, w);
    str.push_back('_');
    str_gather_mmap_append_hex32(str, v ^ (w << 7) ^ unsigned(idx >> 3));
    str.push_back('_');
    str_gather_mmap_append_hex32(str, (v << 11) ^ (w >> 5) ^ 0xC2B2AE35u);
}

/// @internal Build and freeze the mmap gather source vector.
static
void str_gather_mmap_make_source(str_gather_svect_type& str_sv,
                                 str_gather_svect_type::size_type sv_size)
{
    string str;
    str_gather_svect_type::back_insert_iterator bi = str_sv.get_back_inserter();
    for (str_gather_svect_type::size_type i = 0; i < sv_size; ++i)
    {
        str_gather_mmap_make_value(i, str);
        bi = str;
    }
    bi.flush();
    str_sv.optimize();
    str_sv.freeze();
}

/// @internal Generate randomized island starts within an address range.
static
void str_gather_mmap_make_island_starts_range(
        std::vector<str_gather_svect_type::size_type>& starts,
        str_gather_svect_type::size_type range_from,
        str_gather_svect_type::size_type range_to,
        unsigned island_len,
        unsigned seed,
        str_gather_svect_type::size_type target_count)
{
    typedef str_gather_svect_type::size_type size_type;

    starts.clear();
    if (range_from > range_to)
        return;
    if (!island_len)
        island_len = 1;

    size_type span = range_to - range_from + 1;
    if (span <= island_len)
    {
        starts.push_back(range_from);
        return;
    }

    size_type island_count = target_count / island_len;
    if (!island_count)
        island_count = 1;

    std::mt19937 island_gen(seed + island_len * 7919);
    std::uniform_int_distribution<size_type> dist(range_from,
                                                  range_to - island_len + 1);

    starts.reserve(size_t(island_count));
    for (size_type i = 0; i < island_count; ++i)
        starts.push_back(dist(island_gen));
    std::shuffle(starts.begin(), starts.end(), island_gen);
}

/// @internal Convert island starts into a gather mask.
static
void str_gather_mmap_set_islands_from_starts(
        bvect& mask_bv,
        const std::vector<str_gather_svect_type::size_type>& starts,
        str_gather_svect_type::size_type range_to,
        unsigned island_len)
{
    typedef str_gather_svect_type::size_type size_type;

    mask_bv.clear();
    if (!island_len)
        island_len = 1;

    for (size_t i = 0; i < starts.size(); ++i)
    {
        size_type from = starts[i];
        size_type to = from + island_len - 1;
        if (to > range_to)
            to = range_to;
        mask_bv.set_range(from, to);
    }
    mask_bv.optimize();
}

/// @internal Run the mmap gather cases selected for this worker.
/// @param selected_pattern 0 for global, 1 for tail, or 2 for both.
/// @param selected_island_len Run only this island length, or all when zero.
/// @param skipped_island_len Omit this island length, or none when zero.
static
void StrSparseVectorGatherMMapDeserializationPerfTest(unsigned selected_pattern = 2,
                                                     unsigned selected_island_len = 0,
                                                     unsigned skipped_island_len = 0)
{
    if (g_perf_options.print_space)
        cout << " ------------------------------ StrSparseVectorGatherMMapDeserializationPerfTest()" << endl;

    typedef bm::sparse_vector_serializer<str_gather_svect_type> sv_serializer_type;
    typedef bm::sparse_vector_deserializer<str_gather_svect_type> sv_deserializer_type;
    typedef sv_deserializer_type::deserialization_index_type deserialization_index_type;

    const str_gather_svect_type::size_type sv_size =
        g_perf_options.fast ? 8u * 1024u * 1024u : 128u * 1024u * 1024u;
    const str_gather_svect_type::size_type target_count =
        g_perf_options.fast ? 1024u : 128u * 1024u;
    const unsigned island_lens[] = { 1, 4, 256, 4096 };
    const unsigned island_len_count = unsigned(sizeof(island_lens) / sizeof(island_lens[0]));
    const unsigned repeats = 1;
    const bool profile_island_gather_only = false;
    const unsigned profile_island_len = 256;
    const char* fname = "bm_strsv_gather_mmap.tmp";

    mmap_perf_print_resource_snapshot("start");

    str_gather_svect_type str_sv(bm::no_null);
    RunTimed("bm::str_sparse_vector<> mmap perf source build", 1, [&]()
    {
        str_gather_mmap_make_source(str_sv, sv_size);
    });
    mmap_perf_print_resource_snapshot("after source build");

    sv_serializer_type sv_serializer;
    sv_serializer.set_bookmarks(true, 16);

    size_t serialized_blob_size = 0;
    RunTimed("bm::str_sparse_vector<> mmap perf file streaming serialization", 1, [&]()
    {
        ofstream fout(fname, ios::out | ios::binary | ios::trunc);
        if (!fout.good())
        {
            cerr << "Error: failed to create mmap perf temp file: " << fname << endl;
            assert(0); exit(1);
        }
        bm::streams_encoder output(fout);
        if (!sv_serializer.serialize(str_sv, output) || !output.finish())
        {
            cerr << "Error: failed to stream sparse vector BLOB to temp file: "
                 << fname << endl;
            assert(0); exit(1);
        }
        serialized_blob_size = output.size();
    });
    if (g_perf_options.print_space)
        cout << "  serialized BLOB size = " << serialized_blob_size
             << " bytes (" << (serialized_blob_size / (1024 * 1024)) << " MB)" << endl;
    mmap_perf_print_resource_snapshot("after serialization");

    int fd = ::open(fname, O_RDONLY);
    if (fd < 0)
    {
        cerr << "Error: failed to open mmap perf temp file: " << fname << endl;
        assert(0); exit(1);
    }
    if (::unlink(fname) != 0)
    {
        cerr << "Error: unlink(" << fname << ") failed: "
             << ::strerror(errno) << " (errno=" << errno << ")" << endl;
        ::close(fd);
        assert(0); exit(1);
    }
    mmap_perf_print_resource_snapshot("after temp file streaming");

    mmap_perf_advise_fd(fd);
    mmap_perf_drop_file_cache(fd, 0, 0);

    void* mapped = ::mmap(0, serialized_blob_size, PROT_READ, MAP_PRIVATE, fd, 0);
    if (mapped == MAP_FAILED)
    {
        cerr << "Error: mmap failed for temp file: " << fname << endl;
        ::close(fd);
        assert(0); exit(1);
    }
#ifdef MADV_RANDOM
    ::madvise(mapped, serialized_blob_size, MADV_RANDOM);
#endif
    const unsigned char* mapped_buf = static_cast<const unsigned char*>(mapped);
    mmap_perf_print_resource_snapshot("after mmap");

    if (!profile_island_gather_only)
    {
        str_gather_svect_type str_full(bm::no_null);
        sv_deserializer_type sv_deserial_full;
        sv_deserial_full.deserialize(str_full, mapped_buf);
        bool eq = str_sv.equal(str_full);
        if (!eq)
        {
            cerr << "Error: str_sparse_vector mmap perf full deserialize mismatch" << endl;
            diagnose_str_full_deserialization_mismatch(str_sv, str_full);
            assert(eq); exit(1);
        }
    }

    deserialization_index_type deserialization_index;
    RunTimed("bm::str_sparse_vector<> mmap perf deserialization index construction", 1, [&]()
    {
        sv_deserializer_type sv_deserial_map;
        sv_deserial_map.construct_deserialization_index(deserialization_index, mapped_buf);
    });
    if (g_perf_options.print_space)
        cout << "  deserialization index entries = " << deserialization_index.count_offsets()
             << ", bookmarks = " << deserialization_index.count_bookmarks()
             << ", memory before optimize = " << deserialization_index.memory_used();
    deserialization_index.optimize();
    if (g_perf_options.print_space)
        cout << ", memory after optimize = " << deserialization_index.memory_used() << endl;
    mmap_perf_print_resource_snapshot("after deserialization index");

    const char* island_patterns[] = { "global", "tail" };
    const unsigned island_pattern_count = unsigned(sizeof(island_patterns) /
                                                   sizeof(island_patterns[0]));
    const str_gather_svect_type::size_type tail_from = sv_size - (sv_size / 8);

    for (unsigned p = 0; p < island_pattern_count; ++p)
    {
        if (selected_pattern != 2 && selected_pattern != p)
            continue;
        const char* island_pattern = island_patterns[p];
        for (unsigned i = 0; i < island_len_count; ++i)
        {
            unsigned island_len = island_lens[i];
            if (selected_island_len && selected_island_len != island_len)
                continue;
            if (skipped_island_len == island_len)
                continue;
            if (profile_island_gather_only &&
                (p != 1 || island_len != profile_island_len))
                continue;
            bvect mask_bv;
            std::vector<str_gather_svect_type::size_type> island_starts;
            if (p == 0)
            {
                str_gather_mmap_make_island_starts_range(island_starts,
                                                         0, sv_size - 1,
                                                         island_len,
                                                         1171 + i * 101,
                                                         target_count);
            }
            else
            {
                str_gather_mmap_make_island_starts_range(island_starts,
                                                         tail_from, sv_size - 1,
                                                         island_len,
                                                         3137 + i * 101,
                                                         target_count);
            }
            str_gather_mmap_set_islands_from_starts(mask_bv, island_starts,
                                                    sv_size - 1, island_len);
            if (g_perf_options.print_space)
                cout << "  island pattern = " << island_pattern
                     << ", island length = " << island_len
                     << ", mask count = " << mask_bv.count() << endl;

            std::string validation_name("mmap-perf-");
            validation_name += island_pattern;

            if (!profile_island_gather_only)
            {
            {
                str_gather_svect_type str_check(bm::no_null);
                sv_deserializer_type sv_deserial_plain;
                sv_deserial_plain.deserialize(str_check, mapped_buf, mask_bv);
                validate_str_gather_deserialization(str_sv, str_check, mask_bv,
                                                    (validation_name + "-mmap-plain").c_str(),
                                                    "validation");
            }
            {
                str_gather_svect_type str_check(bm::no_null);
                sv_deserializer_type sv_deserial_assist;
                sv_deserial_assist.set_deserialization_index(&deserialization_index);
                sv_deserial_assist.set_deserialization_index_use(true);
                sv_deserial_assist.deserialize(str_check, mapped_buf, mask_bv);
                validate_str_gather_deserialization(str_sv, str_check, mask_bv,
                                                    (validation_name + "-mmap-bookmark-index").c_str(),
                                                    "validation");
            }
            }
            {
                mmap_perf_drop_file_cache(fd, mapped, serialized_blob_size);
                str_gather_svect_type str_out(bm::no_null);
                sv_deserializer_type sv_deserial_timed;
                sv_deserial_timed.set_deserialization_index(&deserialization_index);
                sv_deserial_timed.set_deserialization_index_use(true);

                mmap_perf_resource_snapshot rs0 = mmap_perf_get_resource_snapshot();
                std::string msg("bm::str_sparse_vector<> gather deserialization bookmark-index mmap BLOB - ");
                msg += island_pattern;
                msg += " island ";
                msg += to_string(island_len);
                RunTimed(msg.c_str(), repeats, [&]()
                {
                    for (unsigned j = 0; j < repeats; ++j)
                    {
                        sv_deserial_timed.deserialize(str_out, mapped_buf, mask_bv);
                        c_acc += str_out.size();
                        mmap_perf_drop_file_cache(fd, mapped, serialized_blob_size);
                    }
                });
                mmap_perf_resource_snapshot rs1 = mmap_perf_get_resource_snapshot();
                mmap_perf_print_resource_delta(msg.c_str(), rs0, rs1);
            }
        }
    }

    ::munmap(mapped, serialized_blob_size);
    ::close(fd);

    mmap_perf_print_resource_snapshot("finish");
    if (g_perf_options.print_space)
        cout << " ------------------------------ StrSparseVectorGatherMMapDeserializationPerfTest() OK" << endl;
}
#else
/// @internal Keep mmap group dispatch available on Windows.
/// @param First argument is the selected pattern (unused).
/// @param Second argument is the selected island length (unused).
/// @param Third argument is the skipped island length (unused).
static
void StrSparseVectorGatherMMapDeserializationPerfTest(unsigned = 2,
                                                     unsigned = 0,
                                                     unsigned = 0)
{
    if (!g_perf_options.silent)
        cout << " ------------------------------ StrSparseVectorGatherMMapDeserializationPerfTest() skipped on Windows" << endl;
}
#endif

static
void StrSparseVectorGatherDeserializationTest()
{
    cout << " ------------------------------ StrSparseVectorGatherDeserializationTest()" << endl;

    typedef bm::sparse_vector_serializer<str_gather_svect_type> sv_serializer_type;
    typedef bm::sparse_vector_deserializer<str_gather_svect_type> sv_deserializer_type;
    typedef bm::sparse_vector_serial_layout<str_gather_svect_type> sv_layout_type;
    typedef sv_deserializer_type::deserialization_index_type deserialization_index_type;

    const unsigned sv_size = 10000000;
    const unsigned case_repeats[] = { 500, 500, 50 };

    const char* mask_names[] =
    {
        "single point",
        "single island",
        "multiple islands"
    };

    cout << "  string source distribution: prefix-number vocabulary" << endl;
    str_gather_svect_type str_sv(bm::use_null);
    generate_str_gather_test_set(str_sv, sv_size);

    str_gather_svect_type str_sv_remap(bm::use_null);
    str_sv_remap.remap_from(str_sv);
    str_sv_remap.optimize();
    str_sv_remap.freeze();
    str_sv.freeze();

    struct variant_type
    {
        variant_type(const char* n, const str_gather_svect_type& s, bool x)
            : name(n), sv(s), use_xor(x)
        {}

        const char* name;
        const str_gather_svect_type& sv;
        bool use_xor;
        sv_layout_type layout;
        deserialization_index_type deserialization_index;
    };

    variant_type variants[] =
    {
        variant_type("plain", str_sv, false),
        variant_type("xor", str_sv, true),
        variant_type("remap", str_sv_remap, false),
        variant_type("remap+xor", str_sv_remap, true)
    };
    const unsigned variant_count = unsigned(sizeof(variants) / sizeof(variants[0]));

    for (unsigned i = 0; i < variant_count; ++i)
    {
        sv_serializer_type sv_serializer;
        sv_serializer.set_xor_ref(variants[i].use_xor);
        sv_serializer.set_bookmarks(true, 64);
        sv_serializer.serialize(variants[i].sv, variants[i].layout);

        str_gather_svect_type str_check(bm::use_null);
        sv_deserializer_type sv_deserial;
        sv_deserial.deserialize(str_check, variants[i].layout.buf());
        bool eq = variants[i].sv.equal(str_check);
        if (!eq)
        {
            cerr << "Error: str_sparse_vector non-masked deserialization validation failed: "
                 << variants[i].name << endl;
            assert(eq); exit(1);
        }
    }

    {
        bm::chrono_taker<> tt(cout,
            "bm::str_sparse_vector<> deserialization index construction - all variants", 1);
        for (unsigned i = 0; i < variant_count; ++i)
        {
            sv_deserializer_type sv_deserial_map;
            sv_deserial_map.construct_deserialization_index(variants[i].deserialization_index,
                                                            variants[i].layout.buf());
        }
    }

    for (unsigned i = 0; i < variant_count; ++i)
    {
        size_t index_entry_count = variants[i].deserialization_index.count_offsets();
        size_t index_memory_before = variants[i].deserialization_index.memory_used();
        variants[i].deserialization_index.optimize();
        size_t index_memory_after = variants[i].deserialization_index.memory_used();

        cout << "  deserialization index (" << variants[i].name << ") entries = "
             << index_entry_count << ", memory before optimize = " << index_memory_before
             << ", memory after optimize = " << index_memory_after << endl;
    }

    const unsigned mask_sample_count = 100;
    std::vector<bvect> mask_sets[3];
    for (unsigned case_id = 0; case_id < 3; ++case_id)
        generate_str_gather_deserialization_masks(mask_sets[case_id], sv_size,
                                                  case_id, mask_sample_count);

    for (unsigned case_id = 0; case_id < 3; ++case_id)
    {
        const std::vector<bvect>& masks = mask_sets[case_id];
        const unsigned mask_count = unsigned(masks.size());

        for (unsigned variant_id = 0; variant_id < variant_count; ++variant_id)
        {
            variant_type& variant = variants[variant_id];
            const unsigned char* buf = variant.layout.buf();

            for (unsigned mask_id = 0; mask_id < mask_count; ++mask_id)
            {
                const bvect& mask_bv = masks[mask_id];

                str_gather_svect_type str_check(bm::use_null);
                sv_deserializer_type sv_deserial;
                sv_deserial.deserialize(str_check, buf, mask_bv);
                validate_str_gather_deserialization(variant.sv, str_check,
                                                    mask_bv, variant.name,
                                                    mask_names[case_id]);

                str_gather_svect_type str_check_assist(bm::use_null);
                sv_deserializer_type sv_deserial_assist;
                sv_deserial_assist.set_deserialization_index(&variant.deserialization_index);
                sv_deserial_assist.set_deserialization_index_use(true);
                sv_deserial_assist.deserialize(str_check_assist, buf, mask_bv);
                validate_str_gather_deserialization(variant.sv, str_check_assist,
                                                    mask_bv, variant.name,
                                                    mask_names[case_id]);
                bool eq = str_check.equal(str_check_assist);
                if (!eq)
                {
                    cerr << "Error: str_sparse_vector deserialization-index assisted gather mismatch: "
                         << variant.name << ", " << mask_names[case_id]
                         << ", mask=" << mask_id << endl;
                    assert(eq); exit(1);
                }
            }
        }

        for (unsigned variant_id = 0; variant_id < variant_count; ++variant_id)
        {
            variant_type& variant = variants[variant_id];
            str_gather_svect_type str_out(bm::use_null);
            sv_deserializer_type sv_deserial_timed;
            std::string msg("bm::str_sparse_vector<> gather deserialization - ");
            msg += variant.name;
            msg += " - ";
            msg += mask_names[case_id];
            unsigned repeats = PerfRepeats(case_repeats[case_id]);
            bm::chrono_taker<> tt(cout, msg.c_str(), repeats);
            for (unsigned i = 0; i < repeats; ++i)
            {
                const bvect& mask_bv = masks[i % mask_count];
                sv_deserial_timed.deserialize(str_out, variant.layout.buf(), mask_bv);
                c_acc += str_out.size();
            }
        }
        for (unsigned variant_id = 0; variant_id < variant_count; ++variant_id)
        {
            variant_type& variant = variants[variant_id];
            str_gather_svect_type str_out(bm::use_null);
            sv_deserializer_type sv_deserial_timed;
            sv_deserial_timed.set_deserialization_index(&variant.deserialization_index);
            sv_deserial_timed.set_deserialization_index_use(true);
            std::string msg("bm::str_sparse_vector<> gather deserialization index-assist - ");
            msg += variant.name;
            msg += " - ";
            msg += mask_names[case_id];
            unsigned repeats = PerfRepeats(case_repeats[case_id]);
            bm::chrono_taker<> tt(cout, msg.c_str(), repeats);
            for (unsigned i = 0; i < repeats; ++i)
            {
                const bvect& mask_bv = masks[i % mask_count];
                sv_deserial_timed.deserialize(str_out, variant.layout.buf(), mask_bv);
                c_acc += str_out.size();
            }
        }
    }

    cout << " ------------------------------ StrSparseVectorGatherDeserializationTest() OK" << endl;
}

static
void SparseVectorANDDeserializationTest()
{
    cout << " ------------------------------ SparseVectorANDDeserializationTest()" << endl;

    const unsigned sv_size = 50000000;
    const unsigned repeats = PerfRepeats(100);

    sparse_vector_u32 sv1(bm::use_null);
    generate_and_deserialization_test_set(sv1, sv_size);

    bm::sparse_vector_serializer<sparse_vector_u32> sv_serializer;
    sv_serializer.set_xor_ref(true);
    sv_serializer.set_bookmarks(true, 64);

    bm::sparse_vector_serial_layout<sparse_vector_u32> sv_lay;
    sv_serializer.serialize(sv1, sv_lay);
    const unsigned char* buf = sv_lay.buf();

#if 1
    {
        sparse_vector_u32 sv_check(bm::use_null);
        bm::sparse_vector_deserializer<sparse_vector_u32> sv_deserial;
        sv_deserial.deserialize(sv_check, buf);
        bool eq = sv1.equal(sv_check);
        if (!eq)
        {
            cerr << "Error: sparse_vector non-masked deserialization validation failed" << endl;
            assert(eq); exit(1);
        }
    }
#endif

#if 1
    {
        sparse_vector_u32 sv2(bm::use_null);
        bm::sparse_vector_deserializer<sparse_vector_u32> sv_deserial_timed;
        bm::chrono_taker<> tt(cout, "bm::sparse_vector<> deserialization - full", repeats);
        for (unsigned i = 0; i < repeats; ++i)
        {
            sv_deserial_timed.deserialize(sv2, buf);
            c_acc += sv2.size();
        }
    }
#endif

    typedef bm::sparse_vector_deserializer<sparse_vector_u32> sv_deserializer_type;
    typedef sv_deserializer_type::deserialization_index_type deserialization_index_type;
    deserialization_index_type deserialization_index;
    {
        sv_deserializer_type sv_deserial_map;
        bm::chrono_taker<> tt(cout, "bm::sparse_vector<> deserialization index construction", 1);
        sv_deserial_map.construct_deserialization_index(deserialization_index, buf);
    }
    unsigned index_rows = 0;
    size_t index_entry_count = deserialization_index.count_offsets(&index_rows);
    size_t index_memory_before = deserialization_index.memory_used();
    deserialization_index.optimize();
    size_t index_memory_after = deserialization_index.memory_used();
    cout << "Deserialization index rows = " << deserialization_index.rows()
         << ", non-empty rows = " << index_rows
         << ", entries = " << index_entry_count
         << ", memory before optimize = " << index_memory_before
         << ", memory after optimize = " << index_memory_after << endl;

    const char* mask_names[] =
    {
        "single point",
        "single island",
        "multiple islands"
    };

    for (unsigned case_id = 0; case_id < 3; ++case_id)
    {
        bvect mask_bv;
        generate_and_deserialization_mask(mask_bv, sv_size, case_id);

        sparse_vector_u32 sv_check(bm::use_null);
        bm::sparse_vector_deserializer<sparse_vector_u32> sv_deserial;
        sv_deserial.deserialize(sv_check, buf, mask_bv);
        validate_and_deserialization(sv1, sv_check, mask_bv, mask_names[case_id]);

        sparse_vector_u32 sv_check_assist(bm::use_null);
        sv_deserializer_type sv_deserial_assist;
        sv_deserial_assist.set_deserialization_index(&deserialization_index);
        sv_deserial_assist.set_deserialization_index_use(true);
        sv_deserial_assist.deserialize(sv_check_assist, buf, mask_bv);
        validate_and_deserialization(sv1, sv_check_assist, mask_bv, mask_names[case_id]);
        bool eq = sv_check.equal(sv_check_assist);
        if (!eq)
        {
            cerr << "Error: sparse_vector deserialization-index assisted AND mismatch: "
                 << mask_names[case_id] << endl;
            assert(eq); exit(1);
        }

        {
            sparse_vector_u32 sv2(bm::use_null);
            bm::sparse_vector_deserializer<sparse_vector_u32> sv_deserial_timed;
            std::string msg("bm::sparse_vector<> AND deserialization - ");
            msg += mask_names[case_id];
            bm::chrono_taker<> tt(cout, msg.c_str(), repeats);
            for (unsigned i = 0; i < repeats; ++i)
            {
                sv_deserial_timed.deserialize(sv2, buf, mask_bv);
                c_acc += sv2.size();
            }
        }
        {
            sparse_vector_u32 sv2(bm::use_null);
            sv_deserializer_type sv_deserial_timed;
            sv_deserial_timed.set_deserialization_index(&deserialization_index);
            sv_deserial_timed.set_deserialization_index_use(true);
            std::string msg("bm::sparse_vector<> AND deserialization index-assist - ");
            msg += mask_names[case_id];
            bm::chrono_taker<> tt(cout, msg.c_str(), repeats);
            for (unsigned i = 0; i < repeats; ++i)
            {
                sv_deserial_timed.deserialize(sv2, buf, mask_bv);
                c_acc += sv2.size();
            }
        }
    }

    cout << " ------------------------------ SparseVectorANDDeserializationTest() OK" << endl;
}


static
void StrSparseVectorTest()
{
    unsigned max_coll = g_perf_options.fast ? 1000000u : 30000000u;
    if constexpr (sizeof(void*) == 4)
    {
        max_coll = max_coll / 2;
    }

   std::vector<string> str_coll;
   str_svect_type str_sv;

   GenerateTestStrCollection(str_coll, max_coll);

    // -----------------------------------------------

    {
       bm::chrono_taker<> tt(cout, "bm::str_sparse_vector<>::push_back() ", 1);
       for (auto str : str_coll)
       {
           str_sv.push_back(str);
       }
    }
    str_sv.optimize();

    {
       str_svect_type str_sv0;
       {
           bm::chrono_taker<> tt(cout, "bm::str_sparse_vector<>::back_insert_iterator ", 1);
           str_svect_type::back_insert_iterator bi = str_sv0.get_back_inserter();
           for (auto str : str_coll)
           {
               bi = str;
           }
           bi.flush();
       }
       bool eq = str_sv.equal(str_sv0);
       if (!eq)
       {
            cerr << "Bit-transposed str_sv comparison failed(1)!" << endl;
            exit(1);
       }

       str_svect_type str_sv1;
       {
           bm::chrono_taker<> tt(cout, "bm::str_sparse_vector<>::remap ", 1);
           str_sv1.remap_from(str_sv0);
       }
       str_sv1.optimize();

       {
            str_svect_type::const_iterator it = str_sv.begin();
            str_svect_type::const_iterator it_end = str_sv.end();
            str_svect_type::const_iterator it1 = str_sv1.begin();
            for (; it < it_end; ++it, ++it1)
            {
                assert(it1.valid());
                const char* s = *it;
                const char* s1 = *it1;
                int cmp = ::strcmp(s, s1);
                if (cmp != 0)
                {
                    cerr << "Bit-transposed(remap) str_sv comparison failed(2)!" << endl;
                    exit(1);
                }
            }
       }
    }

    {
    string str;

        bm::chrono_taker<> tt(cout, "bm::str_sparse_vector<> - random access ", 1);
        for (unsigned i = 0; i < str_sv.size(); ++i)
        {
            str_sv.get(i, str);
            const std::string& sc = str_coll[i];
            if (str != sc)
            {
                cerr << "String random access check failure!" << endl;
                exit(1);
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "bm::str_sparse_vector<>::const_iterator ", 1);
        str_svect_type::const_iterator it = str_sv.begin();
        str_svect_type::const_iterator it_end = str_sv.end();

        for (unsigned i=0; it < it_end; ++it, ++i)
        {
            const char* s = *it;
            const std::string& sc = str_coll[i];
            int cmp = ::strcmp(s, sc.c_str());
            if (cmp != 0)
            {
                cerr << "String random access check failure!" << endl;
                exit(1);
            }
        }
    }

    {
        bm::chrono_taker<> tt(cout, "bm::str_sparse_vector<>::const_iterator (remap)", 1);
        str_svect_type::const_iterator it = str_sv.begin();
        str_svect_type::const_iterator it_end = str_sv.end();

        for (unsigned i=0; it < it_end; ++it, ++i)
        {
            const char* s = *it;
            const std::string& sc = str_coll[i];
            int cmp = ::strcmp(s, sc.c_str());
            if (cmp != 0)
            {
                cerr << "String random access check failure!" << endl;
                exit(1);
            }
        }
    }




    // ---------
    // test on sorted collection

    std::vector<string> str_coll_test1;
    std::vector<string> str_coll_test2;

    std::sort(str_coll.begin(), str_coll.end());


    const unsigned pick_factor = 5;
    for (unsigned i = 0; i < unsigned(str_coll.size()); i+=pick_factor)
    {
        const string& s = str_coll[i];
        str_coll_test1.push_back(s);
        string s_imposs = s;

        if (rand() & 1)
            s_imposs.append("ATGCCCqz");
        else
            s_imposs = "1200ATGCCCqz";

        str_coll_test2.push_back(s_imposs);
    }
    std::random_device rd;
    std::mt19937 g(rd());

    std::shuffle(str_coll_test1.begin(), str_coll_test1.end(), g);


   str_svect_type str_sv_srt;

   {
       str_svect_type::back_insert_iterator bi = str_sv_srt.get_back_inserter();
       for (auto str : str_coll)
           bi = str;
       bi.flush();
   }
   str_sv_srt.remap();
   str_sv_srt.optimize();
   str_sv_srt.freeze();


    bm::id64_t  f_sum4_0{0}, f_sum1{0}, f_sum2_4{0}, f_sum2_8{0}, f_sum2_16{0},
                f_sum2_32{0}, f_sum2_64{0};

    unsigned pos2;

// ---------------------------------------

#if 1

    {
        bm::chrono_taker<> tt(cout, "std::lower_bound()", 1);

        for (unsigned i = 0; i < unsigned(str_coll_test1.size()); ++i)
        {
            const string& s = str_coll_test1[i];
            auto it = std::lower_bound(str_coll.begin(), str_coll.end(), s);
            assert(it != str_coll.end());
            auto pos1 = it - str_coll.begin();
            f_sum1 += (unsigned)pos1;
        }
    }

    {
    bm::sparse_vector_scanner<str_svect_type, 4> scanner_4;
        bm::chrono_taker<> tt(cout, "bm::sparse_vector_scanner<>::bfind_eq_str() [no-bind] [4] (sort/remap/ro)", 1);
        for (unsigned i = 0; i < unsigned(str_coll_test1.size()); ++i)
        {
            const string& s = str_coll_test1[i];
            bool found2 = scanner_4.bfind_eq_str(str_sv_srt, s.c_str(), pos2);
            if (!found2)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                cerr << s << endl;
                bm::file_save_svector(str_sv_srt, "perf.str_sv");
                cout << "debug dump created: " << "perf.str_sv" << endl;
                assert(0); exit(1);
            }
            f_sum4_0 += pos2;
        }
        assert(f_sum4_0 == f_sum1);
    }

    {
    bm::sparse_vector_scanner<str_svect_type, 4> scanner_4;
    scanner_4.bind(str_sv_srt, true); // bind sorted vector

        bm::chrono_taker<> tt(cout, "bm::sparse_vector_scanner<>::bfind_eq_str() [4] (sort/remap/ro)", 1);
        for (unsigned i = 0; i < unsigned(str_coll_test1.size()); ++i)
        {
            const string& s = str_coll_test1[i];
            bool found2 = scanner_4.bfind_eq_str(s.c_str(), pos2);
            if (!found2)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                found2 = scanner_4.bfind_eq_str(s.c_str(), pos2);
                cerr << found2 << endl;
                assert(0); exit(1);
            }
            f_sum2_4 += pos2;
        }
        assert(f_sum2_4 == f_sum1);
    }

    {
    bm::sparse_vector_scanner<str_svect_type, 8> scanner_8;
    scanner_8.bind(str_sv_srt, true); // bind sorted vector

        bm::chrono_taker<> tt(cout, "bm::sparse_vector_scanner<>::bfind_eq_str() [8] (sort/remap/ro)", 1);
        for (unsigned i = 0; i < unsigned(str_coll_test1.size()); ++i)
        {
            const string& s = str_coll_test1[i];
            bool found2 = scanner_8.bfind_eq_str(s.c_str(), pos2);
            if (!found2)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                assert(0); exit(1);
            }
            f_sum2_8 += pos2;
        }
        assert(f_sum2_8 == f_sum1);
    }

    {
    bm::sparse_vector_scanner<str_svect_type, 16> scanner_16;
    scanner_16.bind(str_sv_srt, true); // bind sorted vector

        bm::chrono_taker<> tt(cout, "bm::sparse_vector_scanner<>::bfind_eq_str() [16] (sort/remap/ro)", 1);
        for (unsigned i = 0; i < unsigned(str_coll_test1.size()); ++i)
        {
            const string& s = str_coll_test1[i];
            bool found2 = scanner_16.bfind_eq_str(s.c_str(), pos2);
            if (!found2)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                assert(0); exit(1);
            }
            f_sum2_16 += pos2;
        }
        assert(f_sum2_16 == f_sum1);
    }

    {
    bm::sparse_vector_scanner<str_svect_type, 32> scanner_32;
    scanner_32.bind(str_sv_srt, true); // bind sorted vector

        bm::chrono_taker<> tt(cout, "bm::sparse_vector_scanner<>::bfind_eq_str() [32] (sort/remap/ro)", 1);
        for (unsigned i = 0; i < unsigned(str_coll_test1.size()); ++i)
        {
            const string& s = str_coll_test1[i];
            bool found2 = scanner_32.bfind_eq_str(s.c_str(), pos2);
            if (!found2)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                assert(0); exit(1);
            }
            f_sum2_32 += pos2;
        }
        assert(f_sum2_32 == f_sum1);
    }

    {
    bm::sparse_vector_scanner<str_svect_type, 64> scanner_64;
    scanner_64.bind(str_sv_srt, true); // bind sorted vector

        bm::chrono_taker<> tt(cout, "bm::sparse_vector_scanner<>::bfind_eq_str() [64] (sort/remap/ro)", 1);
        for (unsigned i = 0; i < unsigned(str_coll_test1.size()); ++i)
        {
            const string& s = str_coll_test1[i];
            bool found2 = scanner_64.bfind_eq_str(s.c_str(), pos2);
            if (!found2)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                assert(0); exit(1);
            }
            f_sum2_64 += pos2;
        }
        assert(f_sum2_64 == f_sum1);
    }


    if (f_sum1 != f_sum4_0 || f_sum1 != f_sum2_4 || f_sum1 != f_sum2_8 ||
        f_sum1 != f_sum2_16 || f_sum1 != f_sum2_32 || f_sum1 != f_sum2_64)
    {
        cerr << "Search positions sum mismatch" << endl;
        assert(0); exit(1);
    }

    {
    bm::sparse_vector_scanner<str_svect_type, 16> scanner_16;
    scanner_16.bind(str_sv_srt, true); // bind sorted vector

        bm::chrono_taker<> tt(cout, "bm::bm::sparse_vector_scanner<>::bfind_eq_str() [16] (sort/remap/ro) (not-found)", 1);

        for (unsigned i = 0; i < unsigned(str_coll_test2.size()); ++i)
        {
            const string& s = str_coll_test2[i];
            bool found2 = scanner_16.bfind_eq_str(s.c_str(), pos2);
            if (found2)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                assert(0); exit(1);
            }
        }
    }
#endif

}

typedef bm::sparse_vector_float<bm::sparse_vector<unsigned int, bvect>> sparseVecFloat;
typedef bm::sparse_vector<unsigned int, bvect> sparse_vec_u32;
typedef bm::sparse_vector_float<bm::rsc_sparse_vector<unsigned int, sparse_vec_u32>> sparseVecFloatRSC;

/// @internal Find and report one float sparse-vector AND mismatch.
static
bool find_float_and_mismatch(const sparseVecFloat& sv,
                             const sparseVecFloat& sv_out,
                             const bvect& mask_bv,
                             sparseVecFloat::size_type& mismatch_idx)
{
    bvect::enumerator en = mask_bv.first();
    for (; en.valid(); ++en)
    {
        sparseVecFloat::size_type idx = *en;
        float sv_v = sv.get(idx);
        float out_v = sv_out.get(idx);
        if (sv_v != out_v)
        {
            mismatch_idx = idx;
            return false;
        }
    }
    return true;
}

/// @internal Validate float sparse-vector AND-deserialization output.
static
void validate_float_and_deserialization(const sparseVecFloat& sv,
                                        const sparseVecFloat& sv_out,
                                        const bvect& mask_bv,
                                        const char* data_name,
                                        const char* mask_name)
{
    sparseVecFloat::size_type mismatch_idx = 0;
    bool eq_flag = find_float_and_mismatch(sv, sv_out, mask_bv, mismatch_idx);
    if (!eq_flag)
    {
        float sv_v = sv.get(mismatch_idx);
        float out_v = sv_out.get(mismatch_idx);
        cerr << "Error: sparse_vector_float AND validation failed: "
             << data_name << ", " << mask_name << endl;
        cerr << "Mismatch at: " << mismatch_idx
             << ", expected=" << sv_v << ", actual=" << out_v << endl;
        assert(eq_flag); exit(1);
    }
}

static
void SparseVectorFloatANDDeserializationTest()
{
    cout << " ------------------------------ SparseVectorFloatANDDeserializationTest()" << endl;

    BM_DECLARE_TEMP_BLOCK(tb)

    typedef bm::sparse_vector_float_serializer<sparseVecFloat> svf_serializer_type;
    typedef bm::sparse_vector_float_deserializer<sparseVecFloat> svf_deserializer_type;
    typedef bm::sparse_vector_float_serial_layout<sparseVecFloat> svf_layout_type;
    typedef svf_deserializer_type::deserialization_index_type deserialization_index_type;

    struct source_case_type
    {
        source_case_type(const char* n) : name(n) {}
        const char* name;
        sparseVecFloat sv;
        svf_layout_type layout;
        deserialization_index_type deserialization_index;
    };

    const sparseVecFloat::size_type sv_size = 20000000;
    const unsigned case_repeats[] = { 500, 500, 50 };
    const float upper = 1000000.0f;
    const float lower = -1000000.0f;
    const float lin_scale = 0.00123f;
    const unsigned source_count = 3;

    const char* mask_names[] =
    {
        "single point",
        "single island",
        "multiple islands"
    };

    source_case_type source_cases[source_count] =
    {
        source_case_type("Linear Data"),
        source_case_type("Random Data"),
        source_case_type("Skewed Data")
    };

    svf_serializer_type sv_serializer;
    sv_serializer.set_xor_ref(true);
    sv_serializer.set_bookmarks(true, 64);

    auto prepare_case = [&](source_case_type& source_case,
                            const std::vector<float>& data)
    {
        cout << "  float source distribution: " << source_case.name << endl;

        source_case.sv.import(data.data(), (sparseVecFloat::size_type)data.size());
        source_case.sv.optimize(tb);
        sv_serializer.serialize(source_case.sv, source_case.layout);

        sparseVecFloat sv_check;
        svf_deserializer_type sv_deserial;
        sv_deserial.deserialize(sv_check, source_case.layout.buf());
        bool eq = source_case.sv.equal(sv_check);
        if (!eq)
        {
            cerr << "Error: sparse_vector_float non-masked deserialization validation failed: "
                 << source_case.name << endl;
            assert(eq); exit(1);
        }
    };

    std::uniform_real_distribution<float> dis(lower, upper);

    std::vector<float> data(sv_size);
    for (sparseVecFloat::size_type i = 0; i < sv_size / 2; ++i)
        data[i] = -1.0f * (float)i * lin_scale;
    for (sparseVecFloat::size_type i = 0; i < sv_size / 2; ++i)
        data[i + sv_size / 2] = (float)i * lin_scale;
    prepare_case(source_cases[0], data);

    for (sparseVecFloat::size_type i = 0; i < sv_size; ++i)
        data[i] = dis(gen);
    prepare_case(source_cases[1], data);

    std::fill(data.begin(), data.end(), 0.0f);
    for (sparseVecFloat::size_type i = sv_size - sv_size / 20; i < sv_size; ++i)
        data[i] = dis(gen);
    prepare_case(source_cases[2], data);
    data.clear();

    {
        bm::chrono_taker<> tt(cout,
            "bm::sparse_vector_float<> deserialization index construction - mixed distributions", 1);
        for (unsigned i = 0; i < source_count; ++i)
        {
            svf_deserializer_type sv_deserial_map;
            sv_deserial_map.construct_deserialization_index(source_cases[i].deserialization_index,
                                                         source_cases[i].layout.buf());
        }
    }

    for (unsigned i = 0; i < source_count; ++i)
    {
        deserialization_index_type& deserialization_index = source_cases[i].deserialization_index;
        size_t index_entry_count = deserialization_index.count_offsets();
        size_t index_memory_before = deserialization_index.memory_used();
        deserialization_index.optimize();
        size_t index_memory_after = deserialization_index.memory_used();

        cout << "  deserialization index (" << source_cases[i].name << ") entries = "
             << index_entry_count << ", memory before optimize = " << index_memory_before
             << ", memory after optimize = " << index_memory_after << endl;
    }

    bvect mask_bv[3];
    for (unsigned case_id = 0; case_id < 3; ++case_id)
        generate_and_deserialization_mask(mask_bv[case_id], (unsigned)sv_size, case_id);

    for (unsigned case_id = 0; case_id < 3; ++case_id)
    {
        for (unsigned source_id = 0; source_id < source_count; ++source_id)
        {
            source_case_type& source_case = source_cases[source_id];
            const unsigned char* buf = source_case.layout.buf();

            sparseVecFloat sv_check;
            svf_deserializer_type sv_deserial;
            sv_deserial.deserialize(sv_check, buf, mask_bv[case_id]);
            validate_float_and_deserialization(source_case.sv, sv_check,
                                               mask_bv[case_id], source_case.name,
                                               mask_names[case_id]);

            sparseVecFloat sv_check_assist;
            svf_deserializer_type sv_deserial_assist;
            sv_deserial_assist.set_deserialization_index(&source_case.deserialization_index);
            sv_deserial_assist.set_deserialization_index_use(true);
            sv_deserial_assist.deserialize(sv_check_assist, buf, mask_bv[case_id]);
            validate_float_and_deserialization(source_case.sv, sv_check_assist,
                                               mask_bv[case_id], source_case.name,
                                               mask_names[case_id]);
            bool eq = sv_check.equal(sv_check_assist);
            if (!eq)
            {
                cerr << "Error: sparse_vector_float deserialization-index assisted AND mismatch: "
                     << source_case.name << ", " << mask_names[case_id] << endl;
                assert(eq); exit(1);
            }
        }

        {
            sparseVecFloat sv2[source_count];
            svf_deserializer_type sv_deserial_timed[source_count];
            std::string msg("bm::sparse_vector_float<> AND deserialization - mixed distributions - ");
            msg += mask_names[case_id];
            unsigned repeats = PerfRepeats(case_repeats[case_id]);
            bm::chrono_taker<> tt(cout, msg.c_str(), repeats);
            for (unsigned i = 0; i < repeats; ++i)
            {
                for (unsigned source_id = 0; source_id < source_count; ++source_id)
                {
                    sv_deserial_timed[source_id].deserialize(
                        sv2[source_id], source_cases[source_id].layout.buf(),
                        mask_bv[case_id]);
                    c_acc += sv2[source_id].size();
                }
            }
        }
        {
            sparseVecFloat sv2[source_count];
            svf_deserializer_type sv_deserial_timed[source_count];
            for (unsigned source_id = 0; source_id < source_count; ++source_id)
            {
                sv_deserial_timed[source_id].set_deserialization_index(
                    &source_cases[source_id].deserialization_index);
                sv_deserial_timed[source_id].set_deserialization_index_use(true);
            }
            std::string msg("bm::sparse_vector_float<> AND deserialization index-assist - mixed distributions - ");
            msg += mask_names[case_id];
            unsigned repeats = PerfRepeats(case_repeats[case_id]);
            bm::chrono_taker<> tt(cout, msg.c_str(), repeats);
            for (unsigned i = 0; i < repeats; ++i)
            {
                for (unsigned source_id = 0; source_id < source_count; ++source_id)
                {
                    sv_deserial_timed[source_id].deserialize(
                        sv2[source_id], source_cases[source_id].layout.buf(),
                        mask_bv[case_id]);
                    c_acc += sv2[source_id].size();
                }
            }
        }
    }

    cout << " ------------------------------ SparseVectorFloatANDDeserializationTest() OK" << endl;
}

/// @internal Find and report one RSC float sparse-vector AND mismatch.
static
bool find_float_rsc_and_mismatch(const sparseVecFloatRSC& sv,
                                 const sparseVecFloatRSC& sv_out,
                                 const bvect& mask_bv,
                                 sparseVecFloatRSC::size_type& mismatch_idx)
{
    bvect::enumerator en = mask_bv.first();
    for (; en.valid(); ++en)
    {
        sparseVecFloatRSC::size_type idx = *en;
        float sv_v = sv.get(idx);
        float out_v = sv_out.get(idx);
        if (sv_v != out_v)
        {
            mismatch_idx = idx;
            return false;
        }
    }
    return true;
}

/// @internal Validate RSC float sparse-vector AND-deserialization output.
static
void validate_float_rsc_and_deserialization(const sparseVecFloatRSC& sv,
                                            sparseVecFloatRSC& sv_out,
                                            const bvect& mask_bv,
                                            const char* data_name,
                                            const char* mask_name)
{
    sv_out.sync(true, true);

    sparseVecFloatRSC::size_type mismatch_idx = 0;
    bool eq_flag = find_float_rsc_and_mismatch(sv, sv_out, mask_bv, mismatch_idx);
    if (!eq_flag)
    {
        float sv_v = sv.get(mismatch_idx);
        float out_v = sv_out.get(mismatch_idx);
        cerr << "Error: sparse_vector_float<RSC> AND validation failed: "
             << data_name << ", " << mask_name << endl;
        cerr << "Mismatch at: " << mismatch_idx
             << ", expected=" << sv_v << ", actual=" << out_v << endl;
        assert(eq_flag); exit(1);
    }
}

static
void SparseVectorFloatRSCANDDeserializationTest()
{
    cout << " ------------------------------ SparseVectorFloatRSCANDDeserializationTest()" << endl;

    BM_DECLARE_TEMP_BLOCK(tb)

    typedef bm::sparse_vector_float_serializer<sparseVecFloatRSC> svf_serializer_type;
    typedef bm::sparse_vector_float_deserializer<sparseVecFloatRSC> svf_deserializer_type;
    typedef bm::sparse_vector_float_serial_layout<sparseVecFloatRSC> svf_layout_type;
    typedef svf_deserializer_type::deserialization_index_type deserialization_index_type;

    struct source_case_type
    {
        source_case_type(const char* n) : name(n) {}
        const char* name;
        sparseVecFloatRSC sv;
        svf_layout_type layout;
        deserialization_index_type deserialization_index;
    };

    const sparseVecFloatRSC::size_type sv_size = 20000000;
    const unsigned case_repeats[] = { 500, 500, 50 };
    const float upper = 1000000.0f;
    const float lower = -1000000.0f;
    const float lin_scale = 0.00123f;
    const unsigned source_count = 3;

    const char* mask_names[] =
    {
        "single point",
        "single island",
        "multiple islands"
    };

    source_case_type source_cases[source_count] =
    {
        source_case_type("Linear Data"),
        source_case_type("Random Data"),
        source_case_type("Skewed Data")
    };

    svf_serializer_type sv_serializer;
    sv_serializer.set_xor_ref(true);
    sv_serializer.set_bookmarks(true, 64);

    auto prepare_case = [&](source_case_type& source_case,
                            const std::vector<float>& data)
    {
        cout << "  RSC float source distribution: " << source_case.name << endl;

        source_case.sv.import(data.data(), (sparseVecFloatRSC::size_type)data.size());
        source_case.sv.optimize(tb);
        source_case.sv.sync(true, true);
        source_case.sv.freeze();
        sv_serializer.serialize(source_case.sv, source_case.layout);

        sparseVecFloatRSC sv_check;
        svf_deserializer_type sv_deserial;
        sv_deserial.deserialize(sv_check, source_case.layout.buf());
        sv_check.sync(true, true);
        bool eq = source_case.sv.equal(sv_check);
        if (!eq)
        {
            cerr << "Error: sparse_vector_float<RSC> non-masked deserialization validation failed: "
                 << source_case.name << endl;
            assert(eq); exit(1);
        }
    };

    std::uniform_real_distribution<float> dis(lower, upper);

    std::vector<float> data(sv_size);
    for (sparseVecFloatRSC::size_type i = 0; i < sv_size / 2; ++i)
        data[i] = -1.0f * (float)i * lin_scale;
    for (sparseVecFloatRSC::size_type i = 0; i < sv_size / 2; ++i)
        data[i + sv_size / 2] = (float)i * lin_scale;
    prepare_case(source_cases[0], data);

    for (sparseVecFloatRSC::size_type i = 0; i < sv_size; ++i)
        data[i] = dis(gen);
    prepare_case(source_cases[1], data);

    std::fill(data.begin(), data.end(), 0.0f);
    for (sparseVecFloatRSC::size_type i = sv_size - sv_size / 20; i < sv_size; ++i)
        data[i] = dis(gen);
    prepare_case(source_cases[2], data);
    data.clear();

    {
        bm::chrono_taker<> tt(cout,
            "bm::sparse_vector_float<RSC> deserialization index construction - mixed distributions", 1);
        for (unsigned i = 0; i < source_count; ++i)
        {
            svf_deserializer_type sv_deserial_map;
            sv_deserial_map.construct_deserialization_index(source_cases[i].deserialization_index,
                                                          source_cases[i].layout.buf());
        }
    }

    for (unsigned i = 0; i < source_count; ++i)
    {
        deserialization_index_type& deserialization_index = source_cases[i].deserialization_index;
        size_t index_entry_count = deserialization_index.count_offsets();
        size_t index_memory_before = deserialization_index.memory_used();
        deserialization_index.optimize();
        size_t index_memory_after = deserialization_index.memory_used();

        cout << "  RSC deserialization index (" << source_cases[i].name << ") entries = "
             << index_entry_count << ", memory before optimize = " << index_memory_before
             << ", memory after optimize = " << index_memory_after << endl;
    }

    bvect mask_bv[3];
    for (unsigned case_id = 0; case_id < 3; ++case_id)
        generate_and_deserialization_mask(mask_bv[case_id], (unsigned)sv_size, case_id);

    for (unsigned case_id = 0; case_id < 3; ++case_id)
    {
        for (unsigned source_id = 0; source_id < source_count; ++source_id)
        {
            source_case_type& source_case = source_cases[source_id];
            const unsigned char* buf = source_case.layout.buf();

            sparseVecFloatRSC sv_check;
            svf_deserializer_type sv_deserial;
            sv_deserial.deserialize(sv_check, buf, mask_bv[case_id]);
            validate_float_rsc_and_deserialization(source_case.sv, sv_check,
                                                   mask_bv[case_id], source_case.name,
                                                   mask_names[case_id]);

            sparseVecFloatRSC sv_check_assist;
            svf_deserializer_type sv_deserial_assist;
            sv_deserial_assist.set_deserialization_index(&source_case.deserialization_index);
            sv_deserial_assist.set_deserialization_index_use(true);
            sv_deserial_assist.deserialize(sv_check_assist, buf, mask_bv[case_id]);
            validate_float_rsc_and_deserialization(source_case.sv, sv_check_assist,
                                                   mask_bv[case_id], source_case.name,
                                                   mask_names[case_id]);
            bool eq = sv_check.equal(sv_check_assist);
            if (!eq)
            {
                cerr << "Error: sparse_vector_float<RSC> deserialization-index assisted AND mismatch: "
                     << source_case.name << ", " << mask_names[case_id] << endl;
                assert(eq); exit(1);
            }
        }

        {
            sparseVecFloatRSC sv2[source_count];
            svf_deserializer_type sv_deserial_timed[source_count];
            std::string msg("bm::sparse_vector_float<RSC> AND deserialization - mixed distributions - ");
            msg += mask_names[case_id];
            unsigned repeats = PerfRepeats(case_repeats[case_id]);
            bm::chrono_taker<> tt(cout, msg.c_str(), repeats);
            for (unsigned i = 0; i < repeats; ++i)
            {
                for (unsigned source_id = 0; source_id < source_count; ++source_id)
                {
                    sv_deserial_timed[source_id].deserialize(
                        sv2[source_id], source_cases[source_id].layout.buf(),
                        mask_bv[case_id]);
                    c_acc += sv2[source_id].size();
                }
            }
        }
        {
            sparseVecFloatRSC sv2[source_count];
            svf_deserializer_type sv_deserial_timed[source_count];
            for (unsigned source_id = 0; source_id < source_count; ++source_id)
            {
                sv_deserial_timed[source_id].set_deserialization_index(
                    &source_cases[source_id].deserialization_index);
                sv_deserial_timed[source_id].set_deserialization_index_use(true);
            }
            std::string msg("bm::sparse_vector_float<RSC> AND deserialization index-assist - mixed distributions - ");
            msg += mask_names[case_id];
            unsigned repeats = PerfRepeats(case_repeats[case_id]);
            bm::chrono_taker<> tt(cout, msg.c_str(), repeats);
            for (unsigned i = 0; i < repeats; ++i)
            {
                for (unsigned source_id = 0; source_id < source_count; ++source_id)
                {
                    sv_deserial_timed[source_id].deserialize(
                        sv2[source_id], source_cases[source_id].layout.buf(),
                        mask_bv[case_id]);
                    c_acc += sv2[source_id].size();
                }
            }
        }
    }

    cout << " ------------------------------ SparseVectorFloatRSCANDDeserializationTest() OK" << endl;
}

//Finds all values in range [from, to] in a given std::vector<float> and flipts the corresponding bits in bv_out
/// @internal Search a plain float vector and return matching indexes.
inline
void in_range_vect(const std::vector<float>& fv, float from, float to, sparseVecFloat::bvector_type &bv_out)
{
    if(from > to) std::swap(from, to);
    for (sparseVecFloat::size_type i = 0; i < fv.size(); i++)
    {
        if (fv[i] >= from && fv[i] <= to)
            bv_out.set(i);
    } // for
}

//Finds all values in range [from, to] in a given sparse_vector_float using a const_iterator and flips the corresponding bits in bv_out
/// @internal Search a float sparse-vector through const access.
inline
void in_range_const(const sparseVecFloat& sv, float from, float to, sparseVecFloat::bvector_type& bv_out)
{
    sparseVecFloat::const_iterator ci = sv.begin();
    if (from > to) std::swap(from, to);
    for (; ci.valid(); ++ci)
    {
        if (auto v = ci.value(); (v >= from && v <= to))
            bv_out.set(ci.pos());
    }
}

/// @internal Visitor used by for_each_sparse() float range search.
struct svf_range_for_each_sparse_func
{
    typedef sparseVecFloat::size_type size_type;

    svf_range_for_each_sparse_func(float from, float to,
                                   sparseVecFloat::bvector_type& bv_out)
        : from_(from), to_(to), bv_out_(bv_out)
    {}

    int operator()(float v, bool is_null, size_type idx)
    {
        if (!is_null && v >= from_ && v <= to_)
            bv_out_.set(idx);
        return 0;
    }

    float from_;
    float to_;
    sparseVecFloat::bvector_type& bv_out_;
};

//Finds all values in range [from, to] using bm::for_each_sparse() decode visitor
/// @internal Search a float sparse-vector through for_each_sparse().
inline
void in_range_for_each_sparse(const sparseVecFloat& sv, float from, float to, sparseVecFloat::bvector_type& bv_out)
{
    if (from > to) std::swap(from, to);

    svf_range_for_each_sparse_func func(from, to, bv_out);
    bm::for_each_sparse(sv, func);
}

/// @internal Visitor used for filtered float sparse-vector scans.
struct svf_filtered_visit_func
{
    typedef sparseVecFloat::size_type size_type;

    svf_filtered_visit_func(float& acc, unsigned long long& cnt)
        : acc_(acc), cnt_(cnt)
    {}

    int operator()(float v, bool is_null, size_type)
    {
        if (!is_null)
        {
            acc_ += v;
            ++cnt_;
        }
        return 0;
    }

    float& acc_;
    unsigned long long& cnt_;
};

void TestSVFForEachSparseSearchResults()
{
    BM_DECLARE_TEMP_BLOCK(tb)

    typedef sparseVecFloat::bvector_type bvect_type;

    const sparseVecFloat::size_type N = 20000000;
    const unsigned int tests = PerfRepeats(1365);
    const float upper = 1000000.0f;
    const float lower = -1000000.0f;
    const float lin_scale = 0.00123f;

    std::uniform_real_distribution<float> dis(lower, upper);

    auto make_ranges = [&](float range_from, float range_to)
    {
        std::vector<pair<float, float> > test_ranges(tests);
        std::uniform_real_distribution<float> center_dis(range_from, range_to);
        float width = (range_to - range_from) / 64.0f;
        for (unsigned int i = 0; i < tests; ++i)
        {
            float center = center_dis(gen);
            float from = std::max(range_from, center - width * 0.5f);
            float to = std::min(range_to, center + width * 0.5f);
            test_ranges[i] = pair<float, float>(from, to);
        }
        return test_ranges;
    };

    auto run_case = [&](const char* name, const std::vector<float>& data,
                        const std::vector<pair<float, float> >& ranges)
    {
        sparseVecFloat sv;
        sv.import(data.data(), (sparseVecFloat::size_type)data.size());
        sv.optimize(tb);
        sv.freeze();

        bm::sparse_vector_scanner<sparseVecFloat> scan;
        std::vector<std::unique_ptr<bvect_type> > result_bv;
        result_bv.reserve(ranges.size());

        for (unsigned int i = 0; i < ranges.size(); ++i)
        {
            std::unique_ptr<bvect_type> bv(new bvect_type());
            scan.find_range_float(sv, ranges[i].first, ranges[i].second, *bv);
            bv->optimize(tb);
            bv->freeze();
            result_bv.push_back(std::move(bv));
        }

        if (!result_bv.empty())
        {
            // Validate the filtered visitor path against direct sparse vector access
            // for the first scanner result set. This catches cases where
            // bm::for_each_sparse() skips or includes the wrong elements.
            double sum_for_each = 0;
            double sum_direct = 0;
            auto sum_func = [&](float v, bool is_null, sparseVecFloat::size_type) -> int
            {
                if (!is_null)
                    sum_for_each += v;
                return 0;
            };
            bm::for_each_sparse(sv, *result_bv[0], sum_func);

            bvect_type::enumerator en = result_bv[0]->first();
            for (; en.valid(); ++en)
                sum_direct += sv.get(*en);

            // Float accumulation can differ slightly by traversal order, so use
            // a small absolute/relative tolerance instead of exact equality.
            double delta = std::fabs(sum_for_each - sum_direct);
            double tolerance = std::max(0.001, std::fabs(sum_direct) * 0.00001);
            if (delta > tolerance)
            {
                cerr << "SVF " << name
                     << " for_each_sparse filtered SUM mismatch" << endl;
                cerr << "sum_for_each=" << sum_for_each << endl;
                cerr << "sum_direct=" << sum_direct << endl;
                cerr << "delta=" << delta
                     << " tolerance=" << tolerance << endl;
                exit(1);
            }
        }

        float acc = 0;
        unsigned long long cnt = 0;
        {
            std::string msg("SVF ");
            msg += name;
            msg += " scanner result bvector visit with bm::for_each_sparse";
            bm::chrono_taker<> tt(cout, msg.c_str(), (unsigned)result_bv.size());
            for (unsigned int i = 0; i < result_bv.size(); ++i)
            {
                svf_filtered_visit_func func(acc, cnt);
                bm::for_each_sparse(sv, *result_bv[i], func);
            }
        }
        g_fl_cnt += acc;
        c_acc += cnt;
    };

    // Linear distribution: monotonically increasing negative half followed by positive half.
    std::vector<float> linData(N);
    for (sparseVecFloat::size_type i = 0; i < N / 2; ++i)
        linData[i] = -1.0f * (float)i * lin_scale;
    for (sparseVecFloat::size_type i = 0; i < N / 2; ++i)
        linData[i + N / 2] = (float)i * lin_scale;
    float lin_upper = (float)(N / 2) * lin_scale;
    run_case("with Linear Data", linData, make_ranges(-lin_upper, lin_upper));

    // Random distribution: every element gets an independent uniform float value.
    std::vector<float> randData(N);
    for (sparseVecFloat::size_type i = 0; i < N; ++i)
        randData[i] = dis(gen);
    run_case("with Random Data", randData, make_ranges(lower, upper));

    // Skewed distribution: sparse non-zero tail with the prefix left at default zero.
    std::vector<float> skewData(N);
    for (sparseVecFloat::size_type i = 19000000; i < N; ++i)
        skewData[i] = dis(gen);
    run_case("with Skewed Data", skewData, make_ranges(lower, upper));
}

/// @internal Visitor used for filtered RSC float sparse-vector scans.
struct svf_rsc_filtered_visit_func
{
    typedef sparseVecFloatRSC::size_type size_type;

    svf_rsc_filtered_visit_func(float& acc, unsigned long long& cnt)
        : acc_(acc), cnt_(cnt)
    {}

    int operator()(float v, bool is_null, size_type)
    {
        if (!is_null)
        {
            acc_ += v;
            ++cnt_;
        }
        return 0;
    }

    float& acc_;
    unsigned long long& cnt_;
};

void TestSVFRSCForEachSparseSearchResults()
{
    BM_DECLARE_TEMP_BLOCK(tb)

    typedef sparseVecFloatRSC::bvector_type bvect_type;

    const sparseVecFloatRSC::size_type N = 20000000;
    const unsigned int tests = PerfRepeats(1365);
    const float upper = 1000000.0f;
    const float lower = -1000000.0f;
    const float lin_scale = 0.00123f;

    std::uniform_real_distribution<float> dis(lower, upper);
    std::uniform_real_distribution<float> null_chance(0.0f, 1.0f);

    auto make_ranges = [&](float range_from, float range_to)
    {
        std::vector<pair<float, float> > test_ranges(tests);
        std::uniform_real_distribution<float> center_dis(range_from, range_to);
        float width = (range_to - range_from) / 64.0f;
        for (unsigned int i = 0; i < tests; ++i)
        {
            float center = center_dis(gen);
            float from = std::max(range_from, center - width * 0.5f);
            float to = std::min(range_to, center + width * 0.5f);
            test_ranges[i] = pair<float, float>(from, to);
        }
        return test_ranges;
    };

    auto set_value_or_null = [&](std::vector<float>& data,
                                 sparseVecFloatRSC::size_type idx,
                                 float value)
    {
        data[idx] = (null_chance(gen) >= 0.35f) ?
                    value : std::numeric_limits<float>::quiet_NaN();
    };

    auto run_case = [&](const char* name, const std::vector<float>& data,
                        const std::vector<pair<float, float> >& ranges)
    {
        sparseVecFloatRSC sv;
        sv.import(data.data(), (sparseVecFloatRSC::size_type)data.size());
        sv.optimize(tb);
        sv.sync(true, true);
        sv.freeze();

        bm::sparse_vector_scanner<sparseVecFloatRSC> scan;
        std::vector<std::unique_ptr<bvect_type> > result_bv;
        result_bv.reserve(ranges.size());

        for (unsigned int i = 0; i < ranges.size(); ++i)
        {
            std::unique_ptr<bvect_type> bv(new bvect_type());
            scan.find_range_float(sv, ranges[i].first, ranges[i].second, *bv);
            bv->optimize(tb);
            bv->freeze();
            result_bv.push_back(std::move(bv));
        }
/*
        if (!result_bv.empty())
        {
            double sum_for_each = 0;
            double sum_direct = 0;
            unsigned long long cnt_for_each = 0;
            unsigned long long cnt_direct = 0;
            bool null_in_result = false;
            auto sum_func = [&](float v, bool is_null, sparseVecFloatRSC::size_type) -> int
            {
                if (is_null)
                {
                    null_in_result = true;
                    return 0;
                }
                sum_for_each += v;
                ++cnt_for_each;
                return 0;
            };
            bm::for_each_sparse(sv, *result_bv[0], sum_func);

            const bvect_type* bv_null = sv.get_null_bvector();
            bvect_type::enumerator en = result_bv[0]->first();
            for (; en.valid(); ++en)
            {
                const sparseVecFloatRSC::size_type idx = *en;
                if (bv_null && !bv_null->test(idx))
                {
                    null_in_result = true;
                    continue;
                }
                sum_direct += sv.get(idx);
                ++cnt_direct;
            }

            double delta = std::fabs(sum_for_each - sum_direct);
            double tolerance = std::max(0.001, std::fabs(sum_direct) * 0.00001);
            if (null_in_result || cnt_for_each != cnt_direct || delta > tolerance)
            {
                cerr << "SVF RSC " << name
                     << " for_each_sparse filtered SUM mismatch" << endl;
                cerr << "sum_for_each=" << sum_for_each << endl;
                cerr << "sum_direct=" << sum_direct << endl;
                cerr << "cnt_for_each=" << cnt_for_each << endl;
                cerr << "cnt_direct=" << cnt_direct << endl;
                cerr << "delta=" << delta
                     << " tolerance=" << tolerance << endl;
                cerr << "null_in_result=" << null_in_result << endl;
                exit(1);
            }
        }
*/
        float acc = 0;
        unsigned long long cnt = 0;
        {
            std::string msg("SVF RSC ");
            msg += name;
            msg += " scanner result bvector visit with bm::for_each_sparse";
            bm::chrono_taker<> tt(cout, msg.c_str(), (unsigned)result_bv.size());
            for (unsigned int i = 0; i < result_bv.size(); ++i)
            {
                svf_rsc_filtered_visit_func func(acc, cnt);
                bm::for_each_sparse(sv, *result_bv[i], func);
            }
        }
        g_fl_cnt += acc;
        c_acc += cnt;
    };

    std::vector<float> linData(N);
    for (sparseVecFloatRSC::size_type i = 0; i < N / 2; ++i)
        set_value_or_null(linData, i, -1.0f * (float)i * lin_scale);
    for (sparseVecFloatRSC::size_type i = 0; i < N / 2; ++i)
        set_value_or_null(linData, i + N / 2, (float)i * lin_scale);
    float lin_upper = (float)(N / 2) * lin_scale;
    run_case("with Linear Data", linData, make_ranges(-lin_upper, lin_upper));

#if 0
    // Temporarily disabled for targeted RSC scanner profiling.
    std::vector<float> randData(N);
    for (sparseVecFloatRSC::size_type i = 0; i < N; ++i)
        set_value_or_null(randData, i, dis(gen));
    run_case("with Random Data", randData, make_ranges(lower, upper));

    std::vector<float> skewData(N, std::numeric_limits<float>::quiet_NaN());
    for (sparseVecFloatRSC::size_type i = 19000000; i < N; ++i)
        set_value_or_null(skewData, i, dis(gen));
    run_case("with Skewed Data", skewData, make_ranges(lower, upper));
#endif
}

void TestSVFScanner()
{
    BM_DECLARE_TEMP_BLOCK(tb)

    typedef sparseVecFloat::bvector_type bvect_type;
    typedef bvect_type::allocator_type::allocator_pool_type bvect_pool_type;
    bvect_pool_type bv_pool;

    sparseVecFloat::size_type N = 20000000;
    std::random_device rd;
    //std::mt19937 gen(rd());

    float upper = 1000000.0f;
    float lower = -1000000.0f;
    std::uniform_real_distribution<float> dis(lower, upper);

    std::vector<float> linData(N);

    for(sparseVecFloat::size_type i = 0; i < N/2; i++)
        linData[i] = -1.0f * (float)i * 0.00123f;
    for(sparseVecFloat::size_type i = 0; i < N/2; i++)
        linData[i+N/2] = (float)i * 0.00123f;

    sparseVecFloat testSVF;
    testSVF.import(linData.data(), N);
    testSVF.optimize(tb);

    unsigned int tests = PerfRepeats(200);

    {
        sparseVecFloat::bvector_type xorSV;
        sparseVecFloat::bvector_type xorVect;
        sparseVecFloat::bvector_type xorConst;
        sparseVecFloat::bvector_type xorForEachSparse;

        sparseVecFloat::bvector_type bv_range;
        sparseVecFloat::bvector_type::mem_pool_guard bv_range_guard(bv_pool, bv_range);

        std::vector<pair<float, float>> testRangesVector(tests);
        for (unsigned int i = 0; i < tests; i++)
        {
            float f1 = dis(gen);
            float f2 = dis(gen);
            pair<float, float> toAdd(f1, f2);
            testRangesVector[i] = toAdd;
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Linear Data find values in range with scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloat> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                scan.find_range_float(testSVF, from, to, bv_range);

                if(i < 1)
                    xorSV ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "std::vector<float> with Linear Data find values in range", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_vect(linData, from, to, bv_range);
                if(i < 1)
                    xorVect ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Linear Data find values in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_const(testSVF, from, to, bv_range);
                if(i < 1)
                    xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Linear Data find values in range with bm::for_each_sparse", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_for_each_sparse(testSVF, from, to, bv_range);
                if(i < 1)
                    xorForEachSparse ^= bv_range;
                bv_range.clear(true);
            }
        }

        bool range_eq_vector          = (xorSV == xorVect);
        bool range_eq_const           = (xorSV == xorConst);
        bool range_eq_for_each_sparse = (xorSV == xorForEachSparse);

        if (!range_eq_vector || !range_eq_const || !range_eq_for_each_sparse)
        {
            cerr << "Linear: MISMATCH" << endl;
            exit(1);
        }
    }

    testSVF.clear();
    std::vector<float> randData(N);

    for (sparseVecFloat::size_type i = 0; i < N; ++i)
    {
        randData[i] = dis(gen);
    }

    testSVF.import(randData.data(), N);
    testSVF.optimize(tb);

    {
        sparseVecFloat::bvector_type xorSV;
        sparseVecFloat::bvector_type xorVect;
        sparseVecFloat::bvector_type xorConst;
        sparseVecFloat::bvector_type xorForEachSparse;

        sparseVecFloat::bvector_type bv_range;
        sparseVecFloat::bvector_type::mem_pool_guard bv_range_guard(bv_pool, bv_range);

        std::vector<pair<float, float>> testRangesVector(tests);
        for (unsigned int i = 0; i < tests; i++)
        {
            float f1 = dis(gen);
            float f2 = dis(gen);
            pair<float, float> toAdd(f1, f2);
            testRangesVector[i] = toAdd;
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Random Data find values in range with scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloat> scan;

            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                scan.find_range_float(testSVF, from, to, bv_range);
                if(i < 1)
                    xorSV ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "std::vector<float> with Random Data find values in range", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_vect(randData, from, to, bv_range);
                if(i < 1)
                    xorVect ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Random Data find values in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_const(testSVF, from, to, bv_range);
                if(i < 1)
                    xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Random Data find values in range with bm::for_each_sparse", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_for_each_sparse(testSVF, from, to, bv_range);
                if(i < 1)
                    xorForEachSparse ^= bv_range;
                bv_range.clear(true);
            }
        }

        bool range_eq_vector          = (xorSV == xorVect);
        bool range_eq_const           = (xorSV == xorConst);
        bool range_eq_for_each_sparse = (xorSV == xorForEachSparse);

        if (!range_eq_vector || !range_eq_const || !range_eq_for_each_sparse)
        {
            cerr << "Random: MISMATCH" << endl;
            exit(1);
        }
    }

    testSVF.clear();
    std::vector<float> skewData(N);

    for (sparseVecFloat::size_type i = 19000000; i < N; ++i)
    {
        skewData[i] = dis(gen);
    }

    testSVF.import(skewData.data(), N);
    testSVF.optimize(tb);

    {
        sparseVecFloat::bvector_type xorSV;
        sparseVecFloat::bvector_type xorVect;
        sparseVecFloat::bvector_type xorConst;
        sparseVecFloat::bvector_type xorForEachSparse;

        sparseVecFloat::bvector_type bv_range;
        sparseVecFloat::bvector_type::mem_pool_guard bv_range_guard(bv_pool, bv_range);

        std::vector<pair<float, float>> testRangesVector(tests);
        for (unsigned int i = 0; i < tests; i++)
        {
            float f1 = dis(gen);
            float f2 = dis(gen);
            pair<float, float> toAdd(f1, f2);
            testRangesVector[i] = toAdd;
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Skewed Data find values in range with scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloat> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                scan.find_range_float(testSVF, from, to, bv_range);
                if(i < 1)
                    xorSV ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "std::vector<float> with Skewed Data find values in range", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_vect(skewData, from, to, bv_range);
                if(i < 1)
                    xorVect ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Skewed Data find values in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_const(testSVF, from, to, bv_range);
                if(i < 1)
                    xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Skewed Data find values in range with bm::for_each_sparse", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_for_each_sparse(testSVF, from, to, bv_range);
                if(i < 1)
                    xorForEachSparse ^= bv_range;
                bv_range.clear(true);
            }
        }

        bool range_eq_vector          = (xorSV == xorVect);
        bool range_eq_const           = (xorSV == xorConst);
        bool range_eq_for_each_sparse = (xorSV == xorForEachSparse);

        if (!range_eq_vector || !range_eq_const || !range_eq_for_each_sparse)
        {
            cerr << "Skewed: MISMATCH" << endl;
            exit(1);
        }
    }
}


//-----------------------------------------------------------------------------------------------


//Finds all values in range [from, to] in a given std::vector<float> and flipts the corresponding bits in bv_out
/// @internal Search a plain vector for RSC comparison baselines.
inline
void in_range_vect_rsc(const std::vector<float>& fv, float from, float to, sparseVecFloatRSC::bvector_type &bv_out)
{
    if (from > to) std::swap(from, to);
    for (sparseVecFloatRSC::size_type i = 0; i < fv.size(); i++)
    {
        if(fv[i] >= from && fv[i] <= to)
            bv_out.set(i);
    }
}

//Finds all values in range [from, to] in a given sparse_vector_float which uses a rsc sparse vector 
//using a const_iterator and flips the corresponding bits in bv_out
/// @internal Search an RSC float sparse-vector through const access.
inline
void in_range_const_rsc(const sparseVecFloatRSC& sv, float from, float to, sparseVecFloatRSC::bvector_type &bv_out)
{
    if (from > to) std::swap(from, to);
    sparseVecFloatRSC::const_iterator ci = sv.begin();
    for (; ci.valid(); ++ci)
    {
        if (auto v = ci.value(); v >= from && v <= to)
            bv_out.set(ci.pos());
    }
}

/// @internal Visitor used by RSC for_each_sparse() range search.
struct svf_rsc_range_for_each_sparse_func
{
    typedef sparseVecFloatRSC::size_type size_type;

    svf_rsc_range_for_each_sparse_func(float from, float to,
                                       sparseVecFloatRSC::bvector_type& bv_out)
        : from_(from), to_(to), bv_out_(bv_out)
    {}

    int operator()(float v, bool is_null, size_type idx)
    {
        if (!is_null && v >= from_ && v <= to_)
            bv_out_.set(idx);
        return 0;
    }

    float from_;
    float to_;
    sparseVecFloatRSC::bvector_type& bv_out_;
};

//Finds all values in range [from, to] using bm::for_each_sparse() decode visitor
/// @internal Search an RSC float sparse-vector through for_each_sparse().
inline
void in_range_for_each_sparse_rsc(const sparseVecFloatRSC& sv, float from, float to, sparseVecFloatRSC::bvector_type& bv_out)
{
    if (from > to) std::swap(from, to);

    svf_rsc_range_for_each_sparse_func func(from, to, bv_out);
    bm::for_each_sparse(sv, func);
}

// -------------------------------------------------------------------

void TestSVFScannerRSC()
{
    BM_DECLARE_TEMP_BLOCK(tb)

    typedef sparseVecFloatRSC::bvector_type bvect_type;
    typedef bvect_type::allocator_type::allocator_pool_type bvect_pool_type;
    bvect_pool_type bv_rsc_pool;

    sparseVecFloatRSC::size_type N = 20000000;
    std::random_device rd;

    float upper = 1000000.0f;
    float lower = -1000000.0f;
    std::uniform_real_distribution<float> dis(lower, upper);
    std::uniform_real_distribution<float> null_chance(0.0f, 1.0f);

    std::vector<float> linData(N);

    for(sparseVecFloatRSC::size_type i = 0; i < N/2; i++)
    {
        if (null_chance(gen) >= 0.35f)
        {
            linData[i] = -1.0f * (float)i * 0.00123f;
        }
        else
        {
            linData[i] = std::numeric_limits<float>::quiet_NaN();
        }
    }
    for(sparseVecFloatRSC::size_type i = 0; i < N/2; i++)
    {
        if (null_chance(gen) >= 0.35f)
        {
            linData[i+N/2] = (float)i * 0.00123f;
        }
        else
        {
            linData[i+N/2] = std::numeric_limits<float>::quiet_NaN();
        }
    }

    sparseVecFloatRSC testSVF;
    testSVF.import(linData.data(), N);
    testSVF.optimize(tb);
    testSVF.sync(true, true);

    unsigned int tests = PerfRepeats(200);

    {
        sparseVecFloatRSC::bvector_type xorRSC;
        sparseVecFloatRSC::bvector_type xorVect;
        sparseVecFloatRSC::bvector_type xorConst;
        sparseVecFloatRSC::bvector_type xorForEachSparse;

        sparseVecFloatRSC::bvector_type bv_range;
        sparseVecFloatRSC::bvector_type::mem_pool_guard bv_range_guard(bv_rsc_pool, bv_range);

        std::vector<pair<float, float>> testRangesVector(tests);
        for (unsigned int i = 0; i < tests; i++)
        {
            float f1 = dis(gen);
            float f2 = dis(gen);
            pair<float, float> toAdd(f1, f2);
            testRangesVector[i] = toAdd;
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Linear Data find values in range with scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloatRSC> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                scan.find_range_float(testSVF, from, to, bv_range);
                xorRSC ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "std::vector<float> with Linear Data find values in range", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_vect_rsc(linData, from, to, bv_range);
                xorVect ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Linear Data find values in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_const_rsc(testSVF, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Linear Data find values in range with bm::for_each_sparse", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_for_each_sparse_rsc(testSVF, from, to, bv_range);
                xorForEachSparse ^= bv_range;
                bv_range.clear(true);
            }
        }

        bool range_eq_vector          = (xorRSC == xorVect);
        bool range_eq_const           = (xorRSC == xorConst);
        bool range_eq_for_each_sparse = (xorRSC == xorForEachSparse);

        if (!range_eq_vector)
        {
            cerr << "LinearRSC: MISMATCH Vect" << endl;
        }
        if (!range_eq_const)
        {
            cerr << "LinearRSC: MISMATCH Const" << endl;
        }
        if (!range_eq_for_each_sparse)
        {
            cerr << "LinearRSC: MISMATCH for_each_sparse" << endl;
        }
        if (!range_eq_vector || !range_eq_const || !range_eq_for_each_sparse)
        {
            exit(1);
        }
    }

    testSVF.clear();
    std::vector<float> randData(N);

    for (sparseVecFloatRSC::size_type i = 0; i < N; ++i)
    {
        if (null_chance(gen) >= 0.35f)
        {
            randData[i] = dis(gen);
        }
        else
        {
            randData[i] = std::numeric_limits<float>::quiet_NaN();
        }
    }

    testSVF.import(randData.data(), N);
    testSVF.optimize(tb);
    testSVF.sync(true, true);

    //Using a completely random dataset

    {
        sparseVecFloatRSC::bvector_type xorRSC;
        sparseVecFloatRSC::bvector_type xorVect;
        sparseVecFloatRSC::bvector_type xorConst;
        sparseVecFloatRSC::bvector_type xorForEachSparse;

        sparseVecFloatRSC::bvector_type bv_range;
        sparseVecFloatRSC::bvector_type::mem_pool_guard bv_range_guard(bv_rsc_pool, bv_range);

        std::vector<pair<float, float>> testRangesVector(tests);
        for (unsigned int i = 0; i < tests; i++)
        {
            float f1 = dis(gen);
            float f2 = dis(gen);
            pair<float, float> toAdd(f1, f2);
            testRangesVector[i] = toAdd;
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Random Data find values in range with scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloatRSC> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                scan.find_range_float(testSVF, from, to, bv_range);
                xorRSC ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "std::vector<float> with Random Data find values in range", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_vect_rsc(randData, from, to, bv_range);
                xorVect ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Random Data find values in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_const_rsc(testSVF, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Random Data find values in range with bm::for_each_sparse", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_for_each_sparse_rsc(testSVF, from, to, bv_range);
                xorForEachSparse ^= bv_range;
                bv_range.clear(true);
            }
        }

        bool range_eq_vector          = (xorRSC == xorVect);
        bool range_eq_const           = (xorRSC == xorConst);
        bool range_eq_for_each_sparse = (xorRSC == xorForEachSparse);

        if (!range_eq_vector)
        {
            cerr << "RandomRSC: MISMATCH Vect" << endl;
        }
        if (!range_eq_const)
        {
            cerr << "RandomRSC: MISMATCH Const" << endl;
        }
        if (!range_eq_for_each_sparse)
        {
            cerr << "RandomRSC: MISMATCH for_each_sparse" << endl;
        }
        if (!range_eq_vector || !range_eq_const || !range_eq_for_each_sparse)
        {
            exit(1);
        }
    }

    testSVF.clear();
    std::vector<float> skewData(N);
    for (sparseVecFloatRSC::size_type i = 0; i < 19000000; ++i)
    {
        skewData[i] = std::numeric_limits<float>::quiet_NaN();
    }
    for (sparseVecFloatRSC::size_type i = 19000000; i < N; ++i)
    {
        if (null_chance(gen) >= 0.35f)
        {
            skewData[i] = dis(gen);
        }
        else
        {
            skewData[i] = std::numeric_limits<float>::quiet_NaN();
        }
    }

    testSVF.import(skewData.data(), N);
    testSVF.optimize(tb);
    testSVF.sync(true, true);

    {
        sparseVecFloatRSC::bvector_type xorRSC;
        sparseVecFloatRSC::bvector_type xorVect;
        sparseVecFloatRSC::bvector_type xorConst;
        sparseVecFloatRSC::bvector_type xorForEachSparse;

        sparseVecFloatRSC::bvector_type bv_range;
        sparseVecFloatRSC::bvector_type::mem_pool_guard bv_range_guard(bv_rsc_pool, bv_range);

        std::vector<pair<float, float>> testRangesVector(tests);
        for (unsigned int i = 0; i < tests; i++)
        {
            float f1 = dis(gen);
            float f2 = dis(gen);
            pair<float, float> toAdd(f1, f2);
            testRangesVector[i] = toAdd;
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Skewed Data find values in range with scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloatRSC> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                scan.find_range_float(testSVF, from, to, bv_range);
                xorRSC ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "std::vector<float> with Skewed Data find values in range", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_vect_rsc(skewData, from, to, bv_range);
                xorVect ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Skewed Data find values in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_const_rsc(testSVF, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF RSC with Skewed Data find values in range with bm::for_each_sparse", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_for_each_sparse_rsc(testSVF, from, to, bv_range);
                xorForEachSparse ^= bv_range;
                bv_range.clear(true);
            }
        }

        bool range_eq_vector          = (xorRSC == xorVect);
        bool range_eq_const           = (xorRSC == xorConst);
        bool range_eq_for_each_sparse = (xorRSC == xorForEachSparse);

        if (!range_eq_vector)
        {
            cerr << "SkewedRSC: MISMATCH Vect" << endl;
        }
        if (!range_eq_const)
        {
            cerr << "SkewedRSC: MISMATCH Const" << endl;
        }
        if (!range_eq_for_each_sparse)
        {
            cerr << "SkewedRSC: MISMATCH for_each_sparse" << endl;
        }
        if (!range_eq_vector || !range_eq_const || !range_eq_for_each_sparse)
        {
            exit(1);
        }
    }
}

/// Compare float range scanners and const iterators on selected vector forms.
/// @param run_plain Run the ordinary sparse vector comparisons.
/// @param run_rsc Run the rank-select compressed vector comparisons.
void TestSVFComparison(bool run_plain = true, bool run_rsc = true)
{
    BM_DECLARE_TEMP_BLOCK(tb)

    typedef sparseVecFloat::bvector_type bvect_type;
    typedef bvect_type::allocator_type::allocator_pool_type bvect_pool_type;
    bvect_pool_type bv_pool;

    typedef sparseVecFloatRSC::bvector_type bvect_rsc_type;
    typedef bvect_rsc_type::allocator_type::allocator_pool_type bvect_rsc_pool_type;
    bvect_rsc_pool_type bv_rsc_pool;
    
    sparseVecFloat::size_type N = 20000000;
    std::random_device rd;

    float upper = 15000.0f;
    float lower = -15000.0f;
    std::uniform_real_distribution<float> dis(lower, upper);
    std::uniform_real_distribution<float> null_chance(0.0f, 1.0f);
    
    std::vector<float> linData(N);

    for(sparseVecFloatRSC::size_type i = 0; i < N/2; i++)
    {
        if (null_chance(gen) >= 0.35f)
        {
            linData[i] = -1.0f * (float)i * 0.00123f;
        }
        else
        {
            linData[i] = std::numeric_limits<float>::quiet_NaN();
        }
    }
    for(sparseVecFloatRSC::size_type i = 0; i < N/2; i++)
    {
        if (null_chance(gen) >= 0.35f)
        {
            linData[i+N/2] = (float)i * 0.00123f;
        }
        else
        {
            linData[i+N/2] = std::numeric_limits<float>::quiet_NaN();
        }
    }
    unsigned int tests = PerfRepeats(200);
    std::vector<pair<float, float>> testRangesVector(tests);
    for (unsigned int i = 0; i < tests; i++)
    {
        float f1 = dis(gen);
        float f2 = dis(gen);
        pair<float, float> toAdd(f1, f2);
        testRangesVector[i] = toAdd;
    }
    
    if (run_plain)
    {
    sparseVecFloat svf(bm::use_null);
    svf.import(linData.data(), N);
    {
        sparseVecFloat::bvector_type xorSVF;
        sparseVecFloat::bvector_type xorConst;
        sparseVecFloat::bvector_type bv_range;
        sparseVecFloat::bvector_type::mem_pool_guard bv_range_guard(bv_pool, bv_range);
        
        {
            bm::chrono_taker<> tt(cout, "Unoptimized SVF with linear data in range with Scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloat> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                scan.find_range_float(svf, from, to, bv_range);
                xorSVF ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        {
            bm::chrono_taker<> tt(cout, "Unoptimized SVF with linear data in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                in_range_const(svf, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        if(xorSVF != xorConst){
            cerr << "SVF Non-optimized Scanner and Const Iterator do not match" << endl;
            exit(1);
        }
    }
    
    svf.optimize(tb);
    
    {
        sparseVecFloat::bvector_type xorSVF;
        sparseVecFloat::bvector_type xorConst;
        sparseVecFloat::bvector_type bv_range;
        sparseVecFloat::bvector_type::mem_pool_guard bv_range_guard(bv_pool, bv_range);
        
        {
            bm::chrono_taker<> tt(cout, "Optimized SVF with linear data in range with Scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloat> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                scan.find_range_float(svf, from, to, bv_range);
                xorSVF ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        {
            bm::chrono_taker<> tt(cout, "Optimized SVF with linear data in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                in_range_const(svf, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        if(xorSVF != xorConst){
            cerr << "SVF Optimized Scanner and Const Iterator do not match" << endl;
            exit(1);
        }
    }
    
    svf.freeze();
    {
        sparseVecFloat::bvector_type xorSVF;
        sparseVecFloat::bvector_type xorConst;
        sparseVecFloat::bvector_type bv_range;
        sparseVecFloat::bvector_type::mem_pool_guard bv_range_guard(bv_pool, bv_range);
        {
            bm::chrono_taker<> tt(cout, "Optimized and Frozen SVF with linear data in range with Scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloat> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                scan.find_range_float(svf, from, to, bv_range);
                xorSVF ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        {
            bm::chrono_taker<> tt(cout, "Optimized and Frozen SVF with linear data in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                in_range_const(svf, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        if(xorSVF != xorConst){
            cerr << "SVF Optimized and Frozen Scanner and Const Iterator do not match" << endl;
            exit(1);
        }
    }
    svf.clear();
    }
    
    if (run_rsc)
    {
    sparseVecFloatRSC rscSVF;
    rscSVF.import(linData.data(), N);
    rscSVF.sync(true, true);
    {
        sparseVecFloatRSC::bvector_type xorRSC;
        sparseVecFloatRSC::bvector_type xorConst;
        sparseVecFloatRSC::bvector_type bv_range;
        sparseVecFloatRSC::bvector_type::mem_pool_guard bv_range_guard(bv_rsc_pool, bv_range);
        
        {
            bm::chrono_taker<> tt(cout, "Unoptimized RSC SVF with linear data in range with Scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloatRSC> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                scan.find_range_float(rscSVF, from, to, bv_range);
                xorRSC ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        {
            bm::chrono_taker<> tt(cout, "Unoptimized RSC SVF with linear data in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                in_range_const_rsc(rscSVF, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        if(xorRSC != xorConst){
            cerr << "SVF RSC Non-Optimized Scanner and Const Iterator do not match" << endl;
            exit(1);
        }
    }
    
    rscSVF.optimize();
    rscSVF.sync(true, true);
    
    {
        sparseVecFloatRSC::bvector_type xorRSC;
        sparseVecFloatRSC::bvector_type xorConst;
        sparseVecFloatRSC::bvector_type bv_range;
        sparseVecFloatRSC::bvector_type::mem_pool_guard bv_range_guard(bv_rsc_pool, bv_range);
        
        {
            bm::chrono_taker<> tt(cout, "Optimized RSC SVF with linear data in range with Scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloatRSC> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                scan.find_range_float(rscSVF, from, to, bv_range);
                xorRSC ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        {
            bm::chrono_taker<> tt(cout, "Optimized RSC SVF with linear data in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                in_range_const_rsc(rscSVF, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        if(xorRSC != xorConst){
            cerr << "SVF RSC Optimized Scanner and Const Iterator do not match" << endl;
            exit(1);
        }
    }
    
    rscSVF.freeze();
    rscSVF.sync(true, true);
    
    {
        sparseVecFloatRSC::bvector_type xorRSC;
        sparseVecFloatRSC::bvector_type xorConst;
        sparseVecFloatRSC::bvector_type bv_range;
        sparseVecFloatRSC::bvector_type::mem_pool_guard bv_range_guard(bv_rsc_pool, bv_range);
        
        {
            bm::chrono_taker<> tt(cout, "Optimized and Frozen RSC SVF with linear data in range with Scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloatRSC> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                scan.find_range_float(rscSVF, from, to, bv_range);
                xorRSC ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        {
            bm::chrono_taker<> tt(cout, "Optimized and Frozen RSC SVF with linear data in range with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;
                
                in_range_const_rsc(rscSVF, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear(true);
            }
        }
        
        if(xorRSC != xorConst){
            cerr << "SVF RSC Optimized and Frozen Scanner and Const Iterator do not match" << endl;
            exit(1);
        }
    }
    }
}


void TestSVFScannerSpike()
{
    unsigned int N = 200000000;
    
    sparseVecFloat testSVF;
    
    float upper = 15.0f;
    float lower = 5.0f;
    std::uniform_real_distribution<float> flatDis(lower, upper);
    
    unsigned int u = 500000;
    unsigned int l = 100000;
    std::uniform_int_distribution<unsigned int> distDis(l, u);
    unsigned int distance = distDis(gen);
    unsigned int spikeDist = 1000;
    
    upper=1050.0f;
    lower=950.0f;
    std::uniform_real_distribution<float> spikeDis(lower, upper);
    
    sparseVecFloat::bvector_type correct;
    std::vector<float> testVect;
    
    for (sparseVecFloat::size_type i = 0; i < N; ++i)
    {
        if (spikeDist > 0) {
            float toAdd = spikeDis(gen);
            testSVF.push_back(toAdd);
            testVect.push_back(toAdd);
            
            spikeDist--;
            
            correct.set(i);
            
            if (spikeDist == 0) {
                distance = distDis(gen);
                testSVF.optimize();
            }
        }
        else if (distance > 0) {
            float toAdd = flatDis(gen);
            testSVF.push_back(toAdd);
            testVect.push_back(toAdd);
            distance--;
            
            if (distance == 0) {
                spikeDist = 1000;
            }
        }
    }
    testSVF.optimize();
    
    typedef sparseVecFloat::bvector_type bvect_type;
    typedef bvect_type::allocator_type::allocator_pool_type bvect_pool_type;
    bvect_pool_type bv_pool;

    sparseVecFloat::bvector_type scanResult;
    sparseVecFloat::bvector_type::mem_pool_guard scan_result_guard(bv_pool, scanResult);
    bm::sparse_vector_scanner<sparseVecFloat> scan;
    
    unsigned int numTests = PerfRepeats(1000);
    
    {
        bm::chrono_taker<> tt(cout, "Scanner time to find spikes", numTests);
        for(unsigned int i = 0; i < numTests; i++)
        {
            scan.find_gt_float(testSVF, 900.0f, scanResult);
        }
    }
    
    if(scanResult != correct)
    {
        std::cerr << "Incorrect vector" << std::endl;
        exit(0);
    }
}

//Finds all values in range [from, to] in a given std::vector<float> and flipts the corresponding bits in bv_out
/// @internal Search a plain vector with unbounded float range semantics.
inline
void in_range_vect_unbounded(const std::vector<float>& fv, float from, float to, sparseVecFloat::bvector_type &bv_out)
{
    if(from > to) std::swap(from, to);
    for (sparseVecFloat::size_type i = 0; i < fv.size(); i++)
    {
        if (fv[i] > from && fv[i] < to)
            bv_out.set(i);
    } // for
}

//Finds all values in range [from, to] in a given sparse_vector_float using a const_iterator and flips the corresponding bits in bv_out
/// @internal Search a float sparse-vector with unbounded range semantics.
inline
void in_range_const_unbounded(const sparseVecFloat& sv, float from, float to, sparseVecFloat::bvector_type& bv_out)
{
    sparseVecFloat::const_iterator ci = sv.begin();
    if (from > to) std::swap(from, to);
    for (; ci.valid(); ++ci)
    {
        if (auto v = ci.value(); (v > from && v < to))
            bv_out.set(ci.pos());
    }
}

void TestSVFScannerUnbounded()
{
    BM_DECLARE_TEMP_BLOCK(tb)

    sparseVecFloat::size_type N = 20000000;
    std::random_device rd;
    //std::mt19937 gen(rd());

    float upper = 12300.0f;
    float lower = -12300.0f;
    std::uniform_real_distribution<float> dis(lower, upper);

    std::vector<float> linData(N);

    for(sparseVecFloat::size_type i = 0; i < N/2; i++)
        linData[i] = -1.0f * (float)i * 0.00123f;
    for(sparseVecFloat::size_type i = 0; i < N/2; i++)
        linData[i+N/2] = (float)i * 0.00123f;

    sparseVecFloat testSVF;
    testSVF.import(linData.data(), N);
    testSVF.optimize(tb);

    unsigned int tests = PerfRepeats(200);

    {
        sparseVecFloat::bvector_type xorSV;
        sparseVecFloat::bvector_type xorVect;
        sparseVecFloat::bvector_type xorConst;

        sparseVecFloat::bvector_type bv_range;

        std::vector<pair<float, float>> testRangesVector(tests);
        for (unsigned int i = 0; i < tests; i++)
        {
            float f1 = dis(gen);
            float f2 = dis(gen);
            pair<float, float> toAdd(f1, f2);
            testRangesVector[i] = toAdd;
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Linear Data find values in range unbounded with scanner", tests);
            bm::sparse_vector_scanner<sparseVecFloat> scan;
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                scan.find_range_float_unbounded(testSVF, from, to, bv_range);

                xorSV ^= bv_range;
                bv_range.clear();
            }
        }

        {
            bm::chrono_taker<> tt(cout, "std::vector<float> with Linear Data find values in range unbounded", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_vect_unbounded(linData, from, to, bv_range);
                xorVect ^= bv_range;
                bv_range.clear();
            }
        }

        {
            bm::chrono_taker<> tt(cout, "SVF with Linear Data find values in range unbounded with Const Iterator", tests);
            for (unsigned int i = 0; i < tests; i++)
            {
                pair<float, float> t = testRangesVector[i];
                float from = t.first;
                float to   = t.second;

                in_range_const_unbounded(testSVF, from, to, bv_range);
                xorConst ^= bv_range;
                bv_range.clear();
            }
        }

        bool range_eq_vector = (xorSV == xorVect);
        bool range_eq_const  = (xorSV == xorConst);

        if (!range_eq_vector || !range_eq_const)
        {
            cerr << "Linear: MISMATCH" << endl;
            exit(1);
        }
    }
}




/// Random numbers test
/// @internal Generate linear input for interpolative coding microbenchmarks.
template<typename V>
unsigned generate_inter_test_linear(V* arr, unsigned inc, unsigned target_size)
{
    V maskFF = (V)~V(0u);
    if (inc < 2 || inc > 65535)
        inc = 1;

    unsigned start = 1;
    unsigned sz = 0;
    while (sz < target_size)
    {
        arr[sz++] = V(start);
        if (inc + start >= maskFF)
        {
            arr[sz++] = maskFF;
            break;
        }
        start += inc;
        if (start < arr[sz - 1])
            break;

    } // while
    return sz;
}

/// Random numbers test
/// @internal Generate non-linear input for interpolative coding microbenchmarks.
template<typename V>
unsigned generate_inter_test(V* arr, unsigned inc_factor, unsigned target_size)
{
    V maskFF = (V)~V(0u);

    if (inc_factor < 2)
        inc_factor = 65535;

    unsigned start = (unsigned)rand() % 256;
    if (!start)
        start = 1;
    unsigned sz = 0;
    while (sz < target_size)
    {
        arr[sz++] = V(start);

        unsigned inc = unsigned(rand()) % inc_factor;
        if (!inc)
            inc = 1;
        start += inc;
        if (start >= maskFF)
            break;
    } // while

    for (unsigned i = 1; i < sz; ++i)
    {
        if (arr[i - 1] >= arr[i])
        {
            return i;
        }
    }
    return sz;
}


static
void InterpolativeCodingTest()
{
    cout << "InterpolativeCodingTest() " << endl;

    unsigned char buf[1024 * 200] = { 0, };

    const unsigned code_repeats = PerfRepeats(500000);
    const unsigned test_size = 12000;

    vector<unsigned> sa; sa.resize(test_size);
    vector<unsigned> da; da.resize(test_size);

    //for (unsigned pass = 0; pass < 1000; ++pass)
    {
        bm::word_t* src_arr = &sa[0];
        bm::word_t* dst_arr = &da[0];
        unsigned sz;
        unsigned inc = (unsigned)rand() % (65536 * 256);
        sz = generate_inter_test_linear(src_arr, inc, test_size);
        assert(sz);
        assert(src_arr[0]);
        {
            bm::encoder enc(buf, sizeof(buf));
            bm::bit_out<bm::encoder> bout(enc);

            bout.bic_encode_u32_cm(src_arr, sz - 1, src_arr[0], src_arr[sz - 1]);
            bout.flush();
            auto ssz = enc.size();
            assert(ssz < sizeof(buf));
            (void)ssz;
        }

        {
            bm::chrono_taker<> tt(cout, "bic_decode_u32_cm() ", 1);

            for (unsigned k = 0; k < code_repeats; ++k)
            {
                bm::decoder dec(buf);
                bm::bit_in<bm::decoder> bin(dec);

                bin.bic_decode_u32_cm(&dst_arr[0], sz - 1, src_arr[0], src_arr[sz - 1]);
                dst_arr[sz - 1] = src_arr[sz - 1];
                for (unsigned i = 0; i < sz; ++i)
                {
                    assert(src_arr[i] == dst_arr[i]);
                    if (i)
                    {
                        assert(src_arr[i - 1] < src_arr[i]);
                    }
                }
            } // for k
        }
    } // for pass

    cout << "InterpolativeCodingTest() OK" << endl;
}

/// @internal Scratch comparison experiment kept out of the main perf sequence.
inline
void AS_test1()
{
    str_svect_type str_sv_srt1;
    str_svect_type::size_type pos2;

      bm::file_load_svector(str_sv_srt1, "/Users/anatoliykuznetsov/dev/git/BitMagic/tests/perf/0.0.batch.strsv");
        bm::sparse_vector_scanner<str_svect_type, 32> scanner_32;
        scanner_32.bind(str_sv_srt1, true); // bind sorted vector

        std::vector<std::pair<string, unsigned> > tsample_v;
        {
        std::string s;

        for (unsigned i = 0; i < str_sv_srt1.size(); i+= 7)
        {
            str_sv_srt1.get(i, s);
            tsample_v.push_back(std::make_pair(s, i));
        }
        }
    std::random_device rd;
    std::mt19937 g(rd());

    std::shuffle(tsample_v.begin(), tsample_v.end(), g);

        {
        bm::chrono_taker<> tt(cout, "Test Compare", 1);

        for (unsigned i = 0; i < tsample_v.size(); i++)
        {
            const std::pair<string, unsigned>& sp = tsample_v[i];
            auto cmp = str_sv_srt1.compare(sp.second, sp.first.c_str());
            if (cmp != 0)
            {
                cerr << "Compare failure!" << endl;
                assert(0); exit(1);
            }
        }
        }

        bm::id64_t s0 = 0;
        bm::id64_t s1 = 0;

        {
            bm::chrono_taker<> tt(cout, "Test AS-len", 1);
            str_svect_type::size_type pos = 0;
            for (unsigned i = 0; i < 1000000; ++i) {
                const std::pair<string, unsigned>& sp = tsample_v[i];
                bool f = scanner_32.bfind_eq_str(sp.first.c_str(), sp.first.size(), pos);
                assert(f); (void)f;
                assert(pos == i);
                s0+=pos;
            }
        }

        {
            bm::chrono_taker<> tt(cout, "Test AS-z", 1);
            str_svect_type::size_type pos = 0;
            for (unsigned i = 0; i < 1000000; ++i) {
                const std::pair<string, unsigned>& sp = tsample_v[i];
                bool f = scanner_32.bfind_eq_str(sp.first.c_str(), pos);
                s1+=pos;
                assert(f); (void)f;
                assert(pos == i);
            }
        }
        assert(s0 == s1);


        {
        bm::chrono_taker<> tt(cout, "Test Plus-32", 1);

        for (unsigned i = 0; i < tsample_v.size(); i++)
        {
            const std::pair<string, unsigned>& sp = tsample_v[i];

            bool found2 = scanner_32.bfind_eq_str(sp.first.c_str(), sp.first.size(), pos2);
            if (!found2 || pos2 != sp.second)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                assert(0); exit(1);
            }
        }
        }

        {
        bm::sparse_vector_scanner<str_svect_type, 64> scanner_64;
        scanner_64.bind(str_sv_srt1, true); // bind sorted vector
        {
        bm::chrono_taker<> tt(cout, "Test Plus-64", 1);

        for (unsigned i = 0; i < tsample_v.size(); i++)
        {
            const std::pair<string, unsigned>& sp = tsample_v[i];

            bool found2 = scanner_64.bfind_eq_str(sp.first.c_str(), sp.first.size(), pos2);
            if (!found2 || pos2 != sp.second)
            {
                cerr << "String bfind_eq_str() failure!" << endl;
                assert(0); exit(1);
            }
        }
        }
        }

        for (unsigned i = 0; i < tsample_v.size(); i++)
        {
            std::pair<string, unsigned>& sp = tsample_v[i];
            auto len = sp.first.length();
            if (len)
            {
                size_t idx = (unsigned)(rand()) % (len-1);
                if (!(idx < len))
                    idx = len/2;
                char ch = sp.first.at(idx);
                if (ch == '0')
                    ch = '6';
                else
                    ch = '0';
                sp.first[idx] = ch;
            }
        }

        {
        bm::chrono_taker<> tt(cout, "Test Minus-32", 1);

        for (unsigned i = 0; i < tsample_v.size(); i++)
        {
            const std::pair<string, unsigned>& sp = tsample_v[i];

            bool found2 = scanner_32.bfind_eq_str(sp.first.c_str(),sp.first.size(), pos2);
            if (found2)
            {
                auto cmp = str_sv_srt1.compare(pos2, sp.first.c_str());
                if (cmp != 0)
                {
                    cerr << "String bfind_eq_str() Minus failure!" << endl;
                    assert(0); exit(1);
                }
            }
        }
        }
}

/// @internal Scratch assignment-string experiment kept out of the main perf sequence.
inline
void AS_test2()
{
    str_sv_type::size_type pos2 = 0;
    cout << "Loading 1 " << endl;
    str_sv_type str_sv_srt1;
    bm::file_load_svector(str_sv_srt1, "/Users/anatoliykuznetsov/dev/git/BitMagic/tests/perf/0.0.batch");

    cout << "Loading 2 " << endl;
    str_sv_type str_sv_srt2;
    bm::file_load_svector(str_sv_srt2, "/Users/anatoliykuznetsov/dev/git/BitMagic/tests/perf/1.0.batch");

    cout << str_sv_srt1.size() << endl;
    cout << str_sv_srt2.size() << endl;

    cout << "sampling-shuffle..." << endl;
    std::vector<std::pair<string, unsigned> > tsample_v;
    {
    str_svect_type::const_iterator it = str_sv_srt2.begin();
    str_svect_type::const_iterator it_end = str_sv_srt2.end();

    for (unsigned i=0; it != it_end; ++it, ++i)
    {
        tsample_v.push_back(std::make_pair(*it, i));
    }

    }

    std::random_device rd;
    std::mt19937 g(rd());
    std::shuffle(tsample_v.begin(), tsample_v.end(), g);

    {
        bm::sparse_vector_scanner<str_sv_type, 32> scanner_32;
        scanner_32.bind(str_sv_srt1, true); // bind sorted vector

        {
        bm::chrono_taker<> tt(cout, "AS Test2 (scanner-32.bfind_eq_str()-len", 1);
        for (unsigned k = 0; k < 10; ++k)
            for (unsigned i = 0; i < tsample_v.size(); i++) {
                const std::pair<string, unsigned>& sp = tsample_v[i];
                const char* s = sp.first.c_str();
                auto len = sp.first.size();
                bool found2 = scanner_32.bfind_eq_str(s, len, pos2);
                if (found2) {
                    cerr << "String bfind_eq_str() failure!" << endl;
                    assert(0); exit(1);
                }
            }
        }
        {
        bm::chrono_taker<> tt(cout, "AS Test2 (scanner-32.bfind_eq_str()-z", 1);
        for (unsigned k = 0; k < 10; ++k)
            for (unsigned i = 0; i < tsample_v.size(); i++) {
                const std::pair<string, unsigned>& sp = tsample_v[i];
                bool found2 = scanner_32.bfind_eq_str(sp.first.c_str(), pos2);
                if (found2) {
                    cerr << "String bfind_eq_str() failure!" << endl;
                    assert(0); exit(1);
                }
            }
        }
    }
    return;
}


std::vector<std::string> t1(const std::string& str, char delim)
{
    (void)delim; (void)str;
    std::vector<std::string> items;
    items.reserve(10240);

    for (int i = 0; i < 2000000; ++i) {
        items.push_back("atgf1234567890");
    }
    return items;
}

/// @internal Split a string into items for scratch parser experiments.
void t2(const std::string& str, char delim, std::vector<std::string>& items)
{
    (void)delim;
    (void)str;
    for (int i = 0; i < 2000000; ++i) {
        items.push_back("atgf1234567890");
    }
}



/// @internal Scratch string-splitting benchmark kept out of the main perf sequence.
void test_ro()
{
    {
    bm::chrono_taker<> tt(cout, "DK T1 ", 1);
    std::vector<std::string> items = t1("test", '\n');
    cout << items.size() << endl;
    }

    {
    bm::chrono_taker<> tt(cout, "DK T2 ", 1);
    std::vector<std::string> items;
    items.reserve(10240);
    t2("test", '\n', items);
    cout << items.size() << endl;
    }
}


/** @internal Shared inputs, validated streams and reusable codec workspaces.
    All seven benchmarks borrow this arena for the duration of their call.
    Block storage is aligned for BitMagic block operations.
*/
struct BlockCodecArena
{
    static constexpr unsigned block_count = 16; ///< Shared corpus size.
    static constexpr unsigned block_bytes = bm::set_block_size * sizeof(bm::word_t); ///< Raw block bytes.
    std::vector<bm::bit_block_t> blocks{block_count}; ///< Deterministic inputs.
    std::vector<bm::bit_block_t> decoded{1}; ///< Reused decode destination.
    std::vector<std::vector<bm::gap_word_t> > positions{block_count}; ///< Sorted set-bit positions.
    std::vector<bm::gap_word_t> scratch = std::vector<bm::gap_word_t>(bm::gap_max_bits); ///< Extraction destination.
    std::vector<std::vector<unsigned char> > streams =
        std::vector<std::vector<unsigned char> >(block_count * 3,
            std::vector<unsigned char>(32768)); ///< BIC, byte and nibble streams.
    std::vector<unsigned char> output = std::vector<unsigned char>(32768); ///< Reused encode destination.
};

/** @internal Encode sorted positions with common BIC framing and bounds.
    @param dst Borrowed writable 32 KiB destination.
    @param pos Borrowed strictly increasing positions in [0, 65535].
    @param count Number of positions.
    @return Bytes written, including population and final padding.
*/
static
size_t EncodeBICBlock(unsigned char* dst, const bm::gap_word_t* pos, unsigned count)
{
    bm::encoder enc(dst, 32768);
    enc.put_32(count);
    bm::bit_out<bm::encoder> bits(enc);
    bits.bic_encode_u16(pos, count, 0, 65535);
    bits.flush();
    return enc.size();
}

/** @internal Decode BIC directly into a cleared bit-block.
    @param src Borrowed validated stream produced by EncodeBICBlock().
    @param block Borrowed aligned block, overwritten by this call.
*/
static
void DecodeBICBlock(const unsigned char* src, bm::word_t* block)
{
    bm::decoder dec(src);
    const unsigned count = dec.get_32();
    bm::bit_block_set(block, 0);
    bm::bit_in<bm::decoder> bits(dec);
    bits.bic_decode_u16_bitset(block, count, 0, 65535);
}

/** @internal Generate four distributions at four medium densities.
    @param arena Owned corpus and position arrays to populate, retained by caller.
*/
static
void GenerateBlockCodecInputs(BlockCodecArena& arena)
{
    std::mt19937 rng(1337);
    for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
    {
        bm::word_t* block = arena.blocks[k].begin();
        bm::bit_block_set(block, 0);
        const unsigned density = 20 + (k % 4) * 10;
        for (unsigned bit = 0; bit < bm::gap_max_bits; ++bit)
        {
            bool set = false;
            switch (k / 4)
            {
            case 0: // Jittered clusters within 256-bit regions.
                if (bit % 256 == 0)
                {
                    const unsigned length = density * 256 / 100;
                    const unsigned start = unsigned(rng()) % (257 - length);
                    for (unsigned j = start; j < start + length; ++j)
                    {
                        const unsigned pos = bit + j;
                        block[pos / 32] |= bm::word_t(1) << (pos % 32);
                    } // for j
                }
                break;
            case 1: // Small byte or independently paired nibble alphabets.
                if (bit % 8 == 0)
                {
                    unsigned value = 0;
                    const unsigned symbol_bits = (k % 4 < 2) ? 8 : 4;
                    for (unsigned j = 0; j < 8; j += symbol_bits)
                    {
                        const unsigned mask = (1u << symbol_bits) - 1;
                        const unsigned symbol = (unsigned(rng()) % 100 < density)
                                              ? mask : 0;
                        value |= symbol << j;
                    } // for j
                    block[bit / 32] |= bm::word_t(value) << (bit % 32);
                }
                break;
            case 2: // Alternating locally sparse and dense 512-bit patches.
                set = unsigned(rng()) % 100 < ((bit / 512) % 2 ? density * 2 - 5 : 5);
                break;
            case 3: // Independent random bits.
                set = unsigned(rng()) % 100 < density;
                break;
            default:
                throw std::runtime_error("Invalid block codec distribution");
            } // switch k / 4
            if (set)
            {
                block[bit / 32] |= bm::word_t(1) << (bit % 32);
            }
        } // for bit
        arena.positions[k].resize(bm::gap_max_bits);
        arena.positions[k].resize(bm::bit_block_convert_to_arr(arena.positions[k].data(), block, false));
    } // for k

}

/** @internal Validate all 48 round trips and both BIC encode paths.
    @param arena Generated inputs and reusable workspace. Saves the three
    validated streams per block for subsequent decode benchmarks.
    Throws std::runtime_error on any byte mismatch. Success is silent.
*/
static
void ValidateBlockCodecs(BlockCodecArena& arena)
{
    for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
    {
        const unsigned count = unsigned(arena.positions[k].size());
        const size_t size = EncodeBICBlock(arena.streams[k].data(), arena.positions[k].data(), count);
        const unsigned extracted = bm::bit_block_convert_to_arr(arena.scratch.data(), arena.blocks[k].begin(), false);
        const size_t extracted_size = EncodeBICBlock(arena.output.data(), arena.scratch.data(), extracted);
        if (size != extracted_size || std::memcmp(arena.output.data(), arena.streams[k].data(), size))
        {
            throw std::runtime_error("BIC extraction stream mismatch");
        }
        for (unsigned mode = 0; mode < 3; ++mode)
        {
            unsigned char* stream = arena.streams[mode * BlockCodecArena::block_count + k].data();
            if (mode == 0)
            {
                DecodeBICBlock(stream, arena.decoded[0].begin());
            }
            else
            {
                bm::encoder enc(stream, 32768);
                bm::arithmetic_block_encoder::encode(enc, arena.blocks[k].begin(), mode == 1);
                bm::decoder dec(stream);
                bm::arithmetic_block_decoder::decode(dec, arena.decoded[0].begin());
            }
            if (std::memcmp(arena.blocks[k].begin(), arena.decoded[0].begin(), BlockCodecArena::block_bytes))
            {
                throw std::runtime_error("Block codec round trip mismatch");
            }
        } // for mode
    } // for k
}

/** @internal Time BIC encoding of precomputed sorted positions, including framing and flush.
    @param arena Borrowed validated corpus and reusable buffers. Updates scratch
    output and the global optimizer accumulator without allocating per pass.
    @param repeats Number of complete corpus sweeps to time.
*/
static
void BICPositionsEncodeTest(BlockCodecArena& arena, unsigned repeats)
{
    bm::chrono_taker<> timer(cout, "BIC block encode (positions)", 1);
    for (unsigned pass = 0; pass < repeats; ++pass)
    {
        for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
        {
            const auto& positions = arena.positions[k];
            c_acc += EncodeBICBlock(arena.output.data(), positions.data(), unsigned(positions.size()));
        } // for k
    } // for pass
    timer.stop(!g_perf_options.print_timings);
}

/** @internal Time set-bit extraction followed by the same framed BIC encoding.
    @param arena Borrowed validated corpus and reusable buffers. Updates scratch
    output and the global optimizer accumulator without allocating per pass.
    @param repeats Number of complete corpus sweeps to time.
*/
static
void BICExtractionEncodeTest(BlockCodecArena& arena, unsigned repeats)
{
    bm::chrono_taker<> timer(cout, "BIC block encode (extraction)", 1);
    for (unsigned pass = 0; pass < repeats; ++pass)
    {
        for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
        {
            const unsigned count = bm::bit_block_convert_to_arr(
                arena.scratch.data(), arena.blocks[k].begin(), false);
            c_acc += EncodeBICBlock(arena.output.data(), arena.scratch.data(), count);
        } // for k
    } // for pass
    timer.stop(!g_perf_options.print_timings);
}

/** @internal Time BIC decoding into a bit-block, including destination clearing.
    @param arena Borrowed validated corpus and reusable buffers. Updates scratch
    output and the global optimizer accumulator without allocating per pass.
    @param repeats Number of complete corpus sweeps to time.
*/
static
void BICBlockDecodeTest(BlockCodecArena& arena, unsigned repeats)
{
    bm::chrono_taker<> timer(cout, "BIC block decode", 1);
    for (unsigned pass = 0; pass < repeats; ++pass)
    {
        for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
        {
            DecodeBICBlock(arena.streams[k].data(), arena.decoded[0].begin());
            c_acc += arena.decoded[0].begin()[k];
        } // for k
    } // for pass
    timer.stop(!g_perf_options.print_timings);
}

/** @internal Time adaptive byte arithmetic encoding, including per-block model reset.
    @param arena Borrowed validated corpus and reusable buffers. Updates scratch
    output and the global optimizer accumulator without allocating per pass.
    @param repeats Number of complete corpus sweeps to time.
*/
static
void ArithmeticByteEncodeTest(BlockCodecArena& arena, unsigned repeats)
{
    bm::chrono_taker<> timer(cout, "Arithmetic byte block encode", 1);
    for (unsigned pass = 0; pass < repeats; ++pass)
    {
        for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
        {
            bm::encoder enc(arena.output.data(), arena.output.size());
            c_acc += bm::arithmetic_block_encoder::encode(enc, arena.blocks[k].begin(), true);
        } // for k
    } // for pass
    timer.stop(!g_perf_options.print_timings);
}

/** @internal Time decoding the validated byte arithmetic streams into a bit-block.
    @param arena Borrowed validated corpus and reusable buffers. Updates scratch
    output and the global optimizer accumulator without allocating per pass.
    @param repeats Number of complete corpus sweeps to time.
*/
static
void ArithmeticByteDecodeTest(BlockCodecArena& arena, unsigned repeats)
{
    bm::chrono_taker<> timer(cout, "Arithmetic byte block decode", 1);
    for (unsigned pass = 0; pass < repeats; ++pass)
    {
        for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
        {
            bm::decoder dec(arena.streams[1 * BlockCodecArena::block_count + k].data());
            bm::arithmetic_block_decoder::decode(dec, arena.decoded[0].begin());
            c_acc += arena.decoded[0].begin()[k];
        } // for k
    } // for pass
    timer.stop(!g_perf_options.print_timings);
}

/** @internal Time adaptive nibble arithmetic encoding, including per-block model reset.
    @param arena Borrowed validated corpus and reusable buffers. Updates scratch
    output and the global optimizer accumulator without allocating per pass.
    @param repeats Number of complete corpus sweeps to time.
*/
static
void ArithmeticNibbleEncodeTest(BlockCodecArena& arena, unsigned repeats)
{
    bm::chrono_taker<> timer(cout, "Arithmetic nibble block encode", 1);
    for (unsigned pass = 0; pass < repeats; ++pass)
    {
        for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
        {
            bm::encoder enc(arena.output.data(), arena.output.size());
            c_acc += bm::arithmetic_block_encoder::encode(enc, arena.blocks[k].begin(), false);
        } // for k
    } // for pass
    timer.stop(!g_perf_options.print_timings);
}

/** @internal Time decoding the validated nibble arithmetic streams into a bit-block.
    @param arena Borrowed validated corpus and reusable buffers. Updates scratch
    output and the global optimizer accumulator without allocating per pass.
    @param repeats Number of complete corpus sweeps to time.
*/
static
void ArithmeticNibbleDecodeTest(BlockCodecArena& arena, unsigned repeats)
{
    bm::chrono_taker<> timer(cout, "Arithmetic nibble block decode", 1);
    for (unsigned pass = 0; pass < repeats; ++pass)
    {
        for (unsigned k = 0; k < BlockCodecArena::block_count; ++k)
        {
            bm::decoder dec(arena.streams[2 * BlockCodecArena::block_count + k].data());
            bm::arithmetic_block_decoder::decode(dec, arena.decoded[0].begin());
            c_acc += arena.decoded[0].begin()[k];
        } // for k
    } // for pass
    timer.stop(!g_perf_options.print_timings);
}

/** @internal Compare seven codec operations on the same 16 bit-blocks.
    Generates and validates inputs before timing. Each benchmark reuses the
    arena's buffers. Normal runs use 35,000 sweeps and --fast uses one.
*/
static
void BlockCodecTest()
{
    BlockCodecArena arena;
    GenerateBlockCodecInputs(arena);
    ValidateBlockCodecs(arena);
    const unsigned repeats = PerfRepeats(35000);
    BICPositionsEncodeTest(arena, repeats);
    BICExtractionEncodeTest(arena, repeats);
    BICBlockDecodeTest(arena, repeats);
    ArithmeticByteEncodeTest(arena, repeats);
    ArithmeticByteDecodeTest(arena, repeats);
    ArithmeticNibbleEncodeTest(arena, repeats);
    ArithmeticNibbleDecodeTest(arena, repeats);
}

/// @internal Run one independent half of the block codec comparison.
/// @param decode Select decode operations when true, encode operations otherwise.
static
void RunBlockCodecPart(bool decode)
{
    BlockCodecArena arena;
    GenerateBlockCodecInputs(arena);
    ValidateBlockCodecs(arena);
    const unsigned repeats = PerfRepeats(35000);
    if (decode)
    {
        BICBlockDecodeTest(arena, repeats);
        ArithmeticByteDecodeTest(arena, repeats);
        ArithmeticNibbleDecodeTest(arena, repeats);
    }
    else
    {
        BICPositionsEncodeTest(arena, repeats);
        BICExtractionEncodeTest(arena, repeats);
        ArithmeticByteEncodeTest(arena, repeats);
        ArithmeticNibbleEncodeTest(arena, repeats);
    }
}

int main(int argc, char* argv[])
{
//test_ro();
//return 0;

    if (!ParseCommandLine(argc, argv))
        return 0;
    g_perf_options.bench.repeats = PerfRepeats(g_perf_options.bench.repeats);

    //if (g_perf_options.print_space)
    {
        cout << bm::_copyright<true>::_p << endl;
        cout << "SIMD code = " << bm::simd_version() << endl;
        #if defined (BM64OPT)
            cout << " 64-bit optimizations: ON" << endl;
        #else
            cout << " 64-bit optimizations: OFF" << endl;
        #endif
    }

//    ptest();

    try
    {
        bm::chrono_taker<> tt(cout, "TOTAL", 1);

        if (g_perf_options.group && g_perf_options.bench.selected())
        {
            cerr << "--group cannot be combined with focused -bench options" << endl;
            return 1;
        }
        if (g_perf_options.bench.selected())
        {
            RunSIMDBenchmarks(g_perf_options.bench, g_perf_options.print_timings);
            return 0;
        }

        if (RunPerfGroup("bit-core"))
        {
            // Include the bounded dense kernel checks in an ordinary perf run.
            // One summary line keeps the established report easy to scan.
            simd_bench_options fast_bench;
            fast_bench.kernels = fast_bench.dense = fast_bench.gap = true;
            fast_bench.repeats = PerfRepeats(20000);
            cout << endl;
            if (g_perf_options.print_timings)
            {
                bm::chrono_taker<> simd_tt(cout, "SIMD fast kernels", 1);
                RunSIMDBenchmarks(fast_bench, true, false);
            }
            else
                RunSIMDBenchmarks(fast_bench, false, false);

            MemCpyTest();
            cout << endl;

            BitCountTest();
            cout << endl;

            BitCountSparseTest();
            cout << endl;

            BitTestSparseTest();
            cout << endl;
        }

        if (RunPerfGroup("bit-scan"))
        {
            BitForEachTest();
            cout << endl;

            WordSelectTest();
            cout << endl;

            BitSetConditionalTest();
            cout << endl;

            BitCompareTest();
            cout << endl;

            BitSwapTest();
            cout << endl;
        }

        if (RunPerfGroup("bit-shift"))
        {
            OptimizeTest();
            cout << endl;

            FindTest();
            cout << endl;

            BitBlockRotateTest();
            BitBlockShiftTest();
            cout << endl;

            InterpolativeCodingTest();
            cout << endl;
        }
        if (!g_perf_options.group)
        {
            BlockCodecTest();
            cout << endl;
        }
        else if (RunPerfGroup("codec-encode"))
        {
            RunBlockCodecPart(false);
        }
        else if (RunPerfGroup("codec-decode"))
        {
            RunBlockCodecPart(true);
        }

        if (RunPerfGroup("bit-enum"))
        {
            EnumeratorTest();
            EnumeratorTestGAP();
            EnumeratorGoToTest();
            cout << endl;
        }

        if (RunPerfGroup("bit-interval"))
        {
            BvectorShiftTest();
            cout << endl;

            RangeCopyTest();
            cout << endl;

            IntervalsTest();
            cout << endl;
        }

        if (RunPerfGroup("bit-logic"))
        {
            AggregatorTest();
            cout << endl;

            OrTest();
            AndTest();
            XorTest();
            SubTest();

            cout << endl;
            OrAndTest();
            cout << endl;

            XorCountTest();
            AndCountTest();
            TI_MetricTest();
            cout << endl;

            InvertTest();
            cout << endl;
        }

        if (RunPerfGroup("sparse-transform"))
        {
            Set2SetTransformTest();
            cout << endl;

            SerializationTest();
            cout << endl;
        }

        if (RunPerfGroup("sparse-access"))
        {
            SparseVectorAccessTest();
            cout << endl;
        }

        if (RunPerfGroup("sparse-access-signed"))
        {
            SparseVectorSignedAccessTest();
            cout << endl;
        }

        if (RunPerfGroup("sparse-bfind"))
        {
            auto run = [](auto value)
            {
                SparseVectorBFindTest<decltype(value), 4, 8, 16, 32, 64, 128, 256, 512>();
            };
            run(std::uint32_t{});
            run(std::int32_t{});
            run(std::uint64_t{});
            run(std::int64_t{});
        }

        if (RunPerfGroup("sparse-bfind-large"))
        {
            SparseVectorBFindLargeTest();
        }

        if (RunPerfGroup("sparse-scan"))
        {
            SparseVectorScannerTest();
            cout << endl;

            SparseVectorScannerCmpTest();
            cout << endl;
        }

        if (RunPerfGroup("sparse-scan-signed"))
        {
            SparseVectorScannerSignedCmpTest();
            cout << endl;
        }

        if (RunPerfGroup("sparse-scan-string"))
        {
            SparseVectorPipelineScannerTest();
            cout << endl;
        }

        if (RunPerfGroup("sparse-serial"))
        {
            SparseVectorSerializationTest();
            SparseVectorRangeDeserializationTest();
        }

        if (RunPerfGroup("sparse-gather"))
        {
            SparseVectorANDDeserializationTest();
            cout << endl;

            StrSparseVectorGatherDeserializationTest();
            cout << endl;
        }

        if (RunPerfGroup("float-serial"))
        {
            SparseVectorFloatANDDeserializationTest();
            cout << endl;
            SparseVectorFloatRSCANDDeserializationTest();
            cout << endl;
        }

        if (RunPerfGroup("rsc"))
        {
            RSC_SparseVectorFillTest();
            RSC_SparseVectorAccesTest();
            RSC_SparseVectorRandomAccesTest();
            cout << endl;
            RankCompressionTest();
            cout << endl;
        }

        if (RunPerfGroup("string"))
        {
            StrSparseVectorTest();
            cout << endl;
        }

        if (RunPerfGroup("float-plain-scan"))
        {
            TestSVFScanner();
            cout << endl;
        }
        if (RunPerfGroup("float-plain-results"))
        {
            TestSVFForEachSparseSearchResults();
            cout << endl;
        }

        if (RunPerfGroup("float-rsc-results"))
        {
            TestSVFRSCForEachSparseSearchResults();
            cout << endl;
        }
        if (RunPerfGroup("float-rsc-scan"))
        {
            TestSVFScannerRSC();
            cout << endl;
        }

        if (!g_perf_options.group)
        {
            TestSVFComparison();
        }
        else if (RunPerfGroup("float-compare-plain"))
        {
            TestSVFComparison(true, false);
        }
        else if (RunPerfGroup("float-compare-rsc"))
        {
            TestSVFComparison(false, true);
        }

        if (RunPerfGroup("float-compare-extra"))
        {
            cout << endl;
            TestSVFScannerSpike();
            cout << endl;
            TestSVFScannerUnbounded();
            cout << endl;
        }

        if (RunPerfGroup("float-serial"))
        {
            SparseVectorFloatANDDeserializationTest();
            cout << endl;
        }

        if (!g_perf_options.group)
        {
            StrSparseVectorGatherMMapDeserializationPerfTest();
            cout << endl;
        }
        else if (RunPerfGroup("mmap-global-1"))
        {
            StrSparseVectorGatherMMapDeserializationPerfTest(0, 1);
        }
        else if (RunPerfGroup("mmap-global-rest"))
        {
            StrSparseVectorGatherMMapDeserializationPerfTest(0, 0, 1);
        }
        else if (RunPerfGroup("mmap-tail"))
        {
            StrSparseVectorGatherMMapDeserializationPerfTest(1);
        }

        if (g_fl_cnt < 0 || c_acc) // ... to fool compiler optimizers not to exclude code
            cout << "" << "\r";

//        AS_test1();
//        AS_test2();

    }
    catch (std::exception& ex)
    {
        cerr << ex.what() << endl;
        exit(1);
    }
    return 0;
}


#ifdef _MSC_VER
#pragma warning( pop )
#endif
