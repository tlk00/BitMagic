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


/** @example svsample11.cpp
    Repeated exact lookups in a sorted integer sparse vector.
    @sa bm::sparse_vector_scanner::bind
    @sa bm::sparse_vector_scanner::bfind_eq
*/

#include <cstdint>
#include <iostream>

#include "bm.h"
#include "bmsparsevec.h"
#include "bmsparsevec_algo.h"
#include "bmundef.h"

/// Bind once and print the first position of each match. Return zero on success.
int main()
{
    using sv_type = bm::sparse_vector<std::int32_t, bm::bvector<> >;

    // Supply sorted values without NULLs. Duplicates are allowed.
    sv_type sv;
    for (std::int32_t key = -1024; key <= 1024; key += 2)
    {
        sv.push_back(key);
        if (key == -2)
        {
            sv.push_back(key); // Positions 511 and 512 span two intervals.
        }
    } // for key

    // Optional compression and freezing must happen before binding.
    sv.optimize();
    sv.freeze();

    // 128 samples per 65,536 rows gives 512 rows per interval.
    bm::sparse_vector_scanner<sv_type, 128> scanner;
    scanner.bind(sv, true); // true means the input is already sorted.

    // Keep sv alive and unchanged while the scanner uses its index.
    const std::int32_t queries[] = {-2, 0, 17, 1024};
    for (auto key : queries)
    {
        sv_type::size_type pos = 0;
        if (scanner.bfind_eq(key, pos))
        {
            std::cout << key << " first found at position " << pos << '\n';
        }
        else
        {
            // A miss leaves pos unchanged.
            std::cout << key << " not found\n";
        }
    } // for key
    return 0;
}
