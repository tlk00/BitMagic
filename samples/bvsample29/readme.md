# Parallel chunk serialization of one bit-vector

[bvsample29](sample29.cpp) uses three C++17 threads to compress a single
`bm::bvector<>` at level 8. Each thread writes one chunk to its own file.
The main thread appends the second and third files to the first and restores
the result with the ordinary BitMagic stream reader.

**Current limitation.** Workers can serialize chunks independently, but
BitMagic cannot yet deserialize an individual chunk from a multi-chunk plan.
Join all the chunks in plan order before reading the vector. This applies
to files and in-memory buffers alike.

## Build and run

Run either set of commands from the repository root.

### Make

```sh
make -C samples bvsample29
./samples/bvsample29/bvsample29
```

### CMake

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target bvsample29
./build/bin/bvsample29
```

The program takes no arguments. It creates a fresh directory under the
system temporary directory and removes its files on completion. A failed
write or comparison also triggers cleanup and a nonzero exit status.

## How the three files form one bit-vector

The sample sets random bits in a vector with about 50 million positions.
It uses a fixed seed so the data is reproducible, with more bits set in
each successive third. It then freezes the vector so the workers can
share it safely.

A **chunk** is a part of the vector that one worker can serialize independently.
`bm::bv_serialization_planner` chooses the boundaries and lists the chunks in
the order needed to reconstruct the vector. This input produces three chunks.
Other inputs may produce more or fewer. The sample checks that `build_plan()`
returned three entries and that `plan.back().last` marks the end of the plan.

| File | Contents before concatenation |
| --- | --- |
| `chunk0.bv` | Header for the whole vector and the first chunk's data |
| `chunk1.bv` | The second chunk's data |
| `chunk2.bv` | The last chunk's data and the end of the stream |

Each worker owns a `bm::serializer<bvector_type>` because the serializer
reuses its working memory. The worker selects level 8, calls `set_chunk()`,
then calls `serialize_and_finish()` with its own `bm::streams_encoder`.
The source vector stays immutable. All files are closed before copying.

**Append in plan order, regardless of which thread finishes first.** Copy
the bytes directly without adding lengths, separators or another header.
The sample checks the combined file's length against the sum of the three
file sizes and deletes the two copied files.

The reader verifies that it consumed the entire combined file. The sample
uses `restored.equal(source)` to check that exactly the same bits are set
and `size()` to check that both vectors have the same number of positions.

One example run produced the following output. Compressed sizes can change
as the codecs evolve.

```text
196144 set bits in 50331648 positions. Writing 3 chunks at L8.
"chunk0.bv" holds 43819 bytes
"chunk1.bv" holds 79337 bytes
"chunk2.bv" holds 112778 bytes
Combined file holds 235934 bytes
Round trip passed. bvector::equal() returned true and sizes match.
Temporary files removed.
```

## Alternatives to temporary files

**Keep chunks in RAM.** Give each worker a separate managed buffer.
The same plan and compression settings apply. The regular buffer overload
resizes each worker's output to the number of bytes it produced.

```cpp
// Allocate once in the calling thread, before starting the workers.
std::array<bm::serializer<bvector_type>::buffer, 3> parts;

// Each worker writes only its own element.
bm::serializer<bvector_type> writer;
writer.set_compression_level(8);
writer.set_chunk(plan[i]);
writer.serialize(source, parts[i]);
```

After joining the workers, concatenate their buffers in plan order.

```cpp
std::vector<unsigned char> bytes;
for (const auto& part : parts)
{
    bytes.insert(bytes.end(), part.data(), part.data() + part.size());
} // for part
bvector_type restored;
restored.resize(0);
bm::deserialize(restored, bytes.data());
```

You can also write those buffers directly to a single output stream.
For caller-allocated storage, each entry in the plan supplies
`max_serialize_mem`. Use the actual number of bytes returned by `serialize()`
when appending.

**Bound memory for larger vectors.** Call
`planner.build_plan(batch.begin(), batch.size())` repeatedly.
It resumes where the previous call stopped and
returns the number of valid entries, including a possible short final batch.
Write the completed buffers in order before reusing them. A worker can
reuse its serializer by calling `set_chunk()` again. Call `unset_chunk()`
to resume whole-vector serialization.

See also [RAM serialization](../bvsample04/readme.md) and
[buffered file I/O and indexed gather](../bvsample27/readme.md).
