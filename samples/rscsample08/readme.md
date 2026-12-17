# Parallel serialization of a rank-select compressed sparse vector

[rscsample08.cpp](rscsample08.cpp) uses four C++17 threads to compress one
`bm::rsc_sparse_vector<>`. It assembles the result in memory and saves it to
`ram.bm`. Then it repeats the work using temporary files and merges them
into `disk.bm`. The example checks that the files match byte for byte and
that reading `disk.bm` restores the original vector.

The example compares how much memory RSC and a regular `bm::sparse_vector<>`
use for the same values and missing rows. It also compares their serialized
sizes and measures how much space the XOR filter saves.

**BitMagic's XOR filter** saves space when data repeats. XOR stands for
*exclusive OR*. Comparing `1011` and `1001` with XOR gives `0010`, marking the one bit
that differs. BitMagic can refer to data it already has and compress just
the differences. An exact match needs only a reference. The reader
reconstructs the original values automatically.

## Build and run

From the repository root, use Make or CMake.

```sh
make -C samples rscsample08
./samples/rscsample08/rscsample08
```

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --target rscsample08
./build/bin/rscsample08 results
```

With a Visual Studio generator, the last command is typically
`build\bin\Release\rscsample08.exe results`. File comparison uses C++ binary
streams and `std::memcmp` in 64 KiB blocks, including the final short block.
No platform-specific comparison utility is needed.

With no argument the example uses a temporary directory and cleans up after
verification. Pass the name of a **new** directory to retain both final
files. The program refuses to reuse an existing directory. A failed run
reports an error and exits with a nonzero status.

For a quick check, skip the detailed statistics and look for these two
lines near the end of the output.

```text
"ram.bm" and "disk.bm" match byte for byte.
Round trip passed, including the NULL bitmap.
```

## How BitMagic stores the values

**RSC** stands for *rank-select compressed*. BitMagic packs the assigned
values together and uses a bitmap to remember which rows contain them.
For example, the rows `[5, NULL, 0, 7]` give the stored values `[5, 0, 7]`
and the bitmap `[1, 0, 1, 1]`. In the example's **NULL bitmap**, a 1 means
the row has a value, including zero. A 0 means the value is missing.

A **bit plane** holds one bit position across all stored values. For
`[5, 0, 7]`, the lowest bit of each value gives the plane `[1, 0, 1]`.
The XOR filter looks for repeated patterns across these planes.

The planner divides each plane into **chunks** that workers can compress
independently. A chunk is one task. The reader needs the complete assembled
vector, so the example puts the chunks back in plan order before decoding.

## Walk through the API

1. **Generate the source.** `generate()` appends 41,943,040 rows with a fixed
   random seed. The first 224 positions of each 256-row group normally carry
   a value. A random exception reverses that decision with probability 1/256.
   `sync()` prepares the index that maps row positions to packed values.
   `calc_stat()` estimates memory used by the source vector. The example
   checks that estimate against 5,000,000,000 bytes. Worker buffers, output,
   the comparison vector and the restored vector require additional memory.

2. **Measure the XOR filter's effect.** Each assigned row repeats a random
   four-bit value three times. For example, repeating `0101` produces
   `0101 0101 0101`. In about one row out of 64, the generator flips one bit
   in the leftmost group. This gives the filter both exact and near matches.
   L8 and L10 mean compression levels 8 and 10. The example uses L8 for
   values and asks BitMagic to try more compression methods at L10 for the
   NULL bitmap. With the filter off, `measure()` calculates the complete
   encoded size, including headers and tables. The example then calls
   `settings.set_xor_ref(true)` for both assembly passes, keeping the same
   compression levels.

3. **Plan and dispatch.** `bm::sv_serialization_plan<RSC>` searches once
   for similar data that the workers can use as references.
   `enumerate()` uses `build_plan(std::back_inserter(tasks))`. Each thread
   in `encode()` creates its own serializer, calls `plan.init_worker(worker)`
   once, then calls `worker.serialize_chunk(plan, tasks[i], buffer)` for its
   share of the indices. The input and plan remain immutable. Each result has
   one writer. Threads join before assembly or profiling. For a larger job
   the planner can also deliver bounded batches.

4. **Place chunks in RAM.** `assemble_ram()` keeps the compressed chunks.
   `layout()` calls `begin()`, `append_length()` for each task in order and
   `finalize()` on a `bm::sv_serialization_patches<RSC>` object. The assembler
   uses the compressed lengths to calculate where each chunk starts. It also
   records **patches**, the bytes to write at specific positions in the result.
   Allocate `patches.size()` bytes, copy each chunk to its position and call
   `patches.apply(out)` to fill in the header and the tables that tell the
   reader which planes are present and where they start.

5. **Measure the default sparse vector.** `compare_sizes()` creates a regular
   `bm::sparse_vector<>` with `bm::use_null`. Calling `source.load_to(sv)`
   puts the packed RSC values back in their original rows. The example calls
   `optimize()`, checks the row count, NULL bitmap and every value against the
   source, then uses `calc_stat()` to compare memory use. It serializes the
   entire vector in memory with a default-constructed
   `bm::sparse_vector_serializer`. The report shows the settings in effect
   and the actual byte count from `layout.size()`. This comparison needs
   no additional file.

6. **Assemble on disk.** `assemble_disk()` performs a fresh encoding pass.
   Each worker writes a separate file for each assigned task. After joining,
   the main thread reads one file at a time in plan order and calls
   `assembly.append()` with a `bm::streams_encoder`. Simply joining the
   files would leave out the header and tables. The assembler writes them
   for you and updates the header during `finalize()`. Call `finish()`
   to check for pending stream errors before closing the file.

7. **Check the result.** `files_equal()` compares lengths and contents of
   the closed files. `verify()` checks that decoding consumes exactly one
   record, then compares size, values and the NULL bitmap with the source.

## How much memory does each vector use?

Both runs used the same 41,943,040 rows, with 36,577,174 assigned values.
The example calls `calc_stat(&stat)` after optimizing each vector and reads
`stat.memory_used`. Both estimates include the NULL bitmap. The RSC estimate
also includes the index that maps row positions to packed values.

| BitMagic address mode | `sparse_vector` | `rsc_sparse_vector` | Memory saved by RSC |
|---|---:|---:|---:|
| 32-bit (default) | 64,634,080 bytes | 56,677,784 bytes | 12.31% |
| 64-bit (`BM64ADDR`) | 64,634,184 bytes | 56,680,972 bytes | 12.30% |

Each percentage uses the regular `sparse_vector` in the same row as its
baseline. These estimates cover one vector at a time. Peak process memory
also includes other live vectors, worker buffers and serialized output.

## How much space did serialization save?

Both runs produced 39 RSC chunks and the same serialized sizes. Each size
includes the NULL bitmap, header and tables.

| Representation and settings | Serialized size |
|---|---:|
| Default `sparse_vector` (L6 values, L6 NULL, XOR off) | 63,399,201 bytes |
| RSC (L8 values, L10 NULL, XOR off) | 55,251,397 bytes |
| RSC (L8 values, L10 NULL, XOR on) | 19,384,366 bytes |

- **69.42% smaller than the default `sparse_vector`.** This compares the
  final RSC file with the first row. It includes the effects of packing the
  values, changing the compression settings and using chunked serialization.
- **64.92% smaller than RSC without XOR.** This compares the last two rows.
  Only the XOR setting changes, so this measures the filter's contribution.

The duplicate planes are deliberate. Savings depend on how much data repeats
across planes. Builds that define `BMXORCOMP` enable XOR by default, which
can change the first comparison.

## Inside the opcode report (optional)

Curious how BitMagic compressed the data? The example prints internal
serialization statistics so you can see which encodings it chose and how
many bytes each used. You can skip this report when learning the chunk API.
Applications can also leave out the call to `report()`.

An **opcode** is a short code that tells the reader how to decode the next
part of the data. In the run above, opcode 35 (`bm::set_block_ref_eq`)
appeared 2,236 times. Each occurrence means BitMagic found an exact match
and could reuse a block of bits from another plane.

The `reference XOR` row shows how many bytes the references occupy.
For the filter's savings, look for `Reduction from RSC without XOR to RSC
with XOR` near the end of the output.

Three entries help explain the totals.

- `blobs=14` counts 12 value planes, the NULL bitmap and one small bitmap
  called the **digest**. The digest identifies which planes are stored.
  The NULL bitmap identifies which rows have values.
- `container_bytes` counts the outer header and the table of plane positions.
- `reconciled=1` means the record counts and byte totals add up. The separate
  round-trip check verifies the decoded values.

After the workers join, `report()` calls `bm::profile_sparse_vector<RSC>()`
on the assembled record. The main thread combines the per-plane statistics
with `bm::serialization_opcode_profile::add()`. Individual chunks can contain
only part of a plane, so the example profiles complete planes.

See the [assembly protocol](../../docs/sparse-vector-chunks.md) for external
transfers and deferred writes.
