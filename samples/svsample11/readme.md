# Find the first matching integer with `bfind_eq()`

Use a bound `bm::sparse_vector_scanner<>` for repeated exact lookups in a
sorted integer `bm::sparse_vector<>`. [svsample11.cpp](./svsample11.cpp)
builds a vector of even numbers, binds the scanner once and looks up four keys.

## Why bind a scanner?

Suppose you keep a sorted list of IDs and need to check thousands of incoming
IDs for membership. With `bind(sv, true)`, you pay once to build a small
index of sampled values. Each `bfind_eq()` call uses that index to narrow
the search to one interval, then checks many positions at once directly in
the compressed bit planes. A miss can finish as soon as no candidates remain.

This works best when the same vector serves many queries between updates.
For a one-off lookup, `bfind(sv, key, pos)` avoids the cost of building and
storing the index. It also gives you the insertion point on a miss.

## Build and run

From the repository root, with a C++17 compiler on macOS or Linux, run

```sh
cmake -S . -B build
cmake --build build --target svsample11
./build/bin/svsample11
```

Expected output

```text
-2 first found at position 511
0 first found at position 513
17 not found
1024 first found at position 1025
```

## How binding works

1. Supply signed or unsigned integers in nondecreasing order with no NULL
   entries. If you use `optimize()` or `freeze()`, do so before binding.
2. Call `scanner.bind(sv, true)` once. The flag tells the scanner that the
   values are already sorted. It builds an index and borrows the vector's
   bit-plane blocks. Keep the vector alive and unchanged while bound.
3. Call `scanner.bfind_eq(key, pos)` for each query. On success, `pos` is the
   first matching zero-based position. On a miss, the function returns
   `false` and leaves `pos` unchanged.

To edit a mutable vector, call `scanner.reset_binding()` first, then bind
again after the edits. A frozen vector is read-only.

## Choosing a sampling factor

The second template argument is the number of samples per 65,536 rows.
The default is **16**. This sample uses **128** so one interval fits in
a single 512-bit search window per plane.

```cpp
bm::sparse_vector_scanner<sv_type, 128> scanner;
scanner.bind(sv, true);
```

The scanner stores the last key in each 65,536-row block and in each sample
interval. It searches the block maxima first, then searches only the interval
maxima in the selected block. Both searches take the first maximum at least
as large as the key, so a duplicate run spanning blocks is found at its
first row. The scanner checks the selected interval's bit planes for the
exact match. In this example, `-2` occurs at positions 511 and 512.
The first interval ends at 511, so the scanner finds the earlier copy.

| Sampling factor | Rows per interval | Interval maxima + block maximum, bytes per full block for 32-bit keys |
|---:|---:|---:|
| 4 | 16,384 | 20 |
| 8 | 8,192 | 36 |
| 16 | 4,096 | 68 |
| 32 | 2,048 | 132 |
| 64 | 1,024 | 260 |
| 128 | 512 | 516 |
| 256 | 256 | 1,028 |
| 512 | 128 | 2,052 |

These are all supported integer factors. Double the sample bytes for 64-bit
keys. A partial block stores one block maximum and one maximum per occupied
interval. The table counts the stored maxima only. The scanner also keeps a
directory of plane pointers whose size is independent of the factor.

Smaller factors save memory and reduce the work at bind time. Larger factors
narrow the final scan but increase the sample array's cache footprint.
For frequent lookups, try **128** first. Consider **256** or **512** if
shorter scans justify the extra memory.

To compare factors on your CPU, run `perf --group sparse-bfind` for random
signed and unsigned keys, or `perf --group sparse-bfind-large` for
1,073,741,861 sorted `uint64_t` rows with repeated IDs. The large fixture
has 16,385 block maxima (128 KiB plus 8 bytes), with about 16 MiB of interval
maxima at factor 128 and 64 MiB at factor 512. Both groups report median
batch times for hits and in-range misses with the scanners already bound.
