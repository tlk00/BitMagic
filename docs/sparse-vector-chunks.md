# Sparse-vector chunk serialization

Use this API to encode a large vector in bounded batches or to place payloads
in application-managed storage. It works with `sparse_vector`, `rsc_sparse_vector`,
`str_sparse_vector` and `sparse_vector_float` with either integer backend.
Include `bm.h` (or `bm64.h`), your vector headers and `bmsparsevec_serial.h`.
For floats include `bmsparsevec_float_serial.h`. For stream I/O include `bmfio.h`.

**Only a complete, finalized record can be decoded.** Use the existing sparse
vector deserializers and build any deserialization index from the assembled
bytes. Chunk boundaries can change the encoding and bookmark placement.
Offsets and indexes from a different encoding cannot be reused.

## Encode and append

See [rscsample08](../samples/rscsample08/readme.md) for a complete threaded
example that verifies both assembly paths byte for byte.

The plan snapshots the configured serializer, prepares internal XOR models
once and borrows the input planes. The source, externally supplied XOR
references and model, and any replacement NULL bitmap must stay immutable
and alive during use. The original serializer can be reconfigured after plan
construction. Keep the plan alive until all workers and assemblers are done.

```cpp
template<class SV, class OUT>
bool write_chunks(const bm::sv_serialization_plan<SV>& plan, OUT& out)
{
    using Plan = bm::sv_serialization_plan<SV>;
    typename Plan::serializer_type worker;
    plan.init_worker(worker);

    bm::sv_serialization_planner<SV> planner(plan);
    bm::sv_serialization_assembler<SV> assembly(plan);
    bm::sv_serialization_chunk chunk;
    typename Plan::buffer_type bytes;

    if (!assembly.begin(out))
        return false;
    while (planner.next(chunk))
    {
        worker.serialize_chunk(plan, chunk, bytes);
        if (!assembly.append(out, chunk, bytes))
            return false;
    }
    return assembly.finalize(out);
}
```

For a populated vector `sv` of type `SV`, the same plan can produce both outputs.

```cpp
using Plan = bm::sv_serialization_plan<SV>;
typename Plan::serializer_type settings;
settings.set_compression_level(8);
settings.set_null_compression_level(10);
settings.set_xor_ref(true);
Plan plan(sv, settings);

typename Plan::buffer_type blob;
bm::sv_serialization_buffer<SV> ram(blob);
if (!write_chunks(plan, ram))
    return false;

std::ofstream file("values.bm", std::ios::binary);
bm::streams_encoder stream(file);
if (!write_chunks(plan, stream) || !stream.finish())
    return false;
```

The planner exposes only payload tasks. Use
`planner.build_plan(tasks.begin(), tasks.size())` with a fixed-size array or
`planner.build_plan(std::back_inserter(tasks), limit)` with an initially empty
container. Each call returns the number added and advances the same cursor.
`reset()` restarts enumeration. A task's `max_serialize_mem()` bounds the
output buffer, excluding encoder workspace. Use the actual byte count for
assembly. Tasks may be encoded in any order with independently initialized
workers. Append once per task in ascending ordinal order. Buffer storage can
be reused immediately after append. The API schedules no threads.

## Using a thread pool

Include `bmsparsevec_parallel.h` and `bmthreadpool.h` to execute a prepared
plan on a dedicated `bm::thread_pool`. With `settings.set_xor_ref(true)`, the
serializer searches for matching planes while preparing the plan. Workers
share the resulting read-only model. Each thread reuses a private serializer
and copies the plan's settings before encoding each chunk.

```cpp
template<class SV, class Pool, class OUT>
bool write_parallel(const bm::sv_serialization_plan<SV>& plan,
                    Pool& pool, OUT& out)
{
    using Builder = bm::sv_serialization_plan_builder<SV>;
    Builder builder(plan);
    typename Builder::task_batch batch;
    bm::sv_serialization_assembler<SV> assembly(plan);
    if (!assembly.begin(out))
    {
        return false;
    }
    while (builder.build_plan(batch, 8))
    {
        try
        {
            bm::thread_pool_executor<Pool>::run(pool, batch, true);
        }
        catch (const std::exception&)
        {
            // A submission failure can leave earlier tasks in the pool.
            pool.set_stop_mode(Pool::stop_when_done);
            pool.join();
            throw;
        }
        if (!batch.append_to(assembly, out))
        {
            return false;
        }
    } // while batch
    return assembly.finalize(out);
}
```

The example keeps at most eight chunk results in the batch. The caller writes
them in order as soon as that batch finishes. `append_to()` checks every
task before writing the first result. Discard the incomplete record on failure.
Call `finish()` on a stream after successful finalization.

Use at least one worker. Keep the pool running and the batch alive until
every submitted task has finished. If submission itself throws, drain the
already queued jobs before destroying the batch. See `chunk_test::Execute()`
in [ptest.cpp](../tests/test_threads/ptest.cpp) for a dedicated-pool example.

For separate files or external storage, pass a thread-safe callback to
`builder.build_plan(batch, 8, save)`. Each worker calls `save(chunk, bytes)`
with a temporary buffer. Consume the bytes before returning and return
`true` on success. Return `false` for an expected write failure. Workers
report exceptions derived from `std::exception` as task failures. Other C++
exceptions escaping the worker terminate the process. Catch any exceptions
used for local control flow inside `save`.

The batch retains only descriptors and lengths for the
results. Check `batch.success()` before using `batch.chunk(i)` and
`batch.length(i)`. The file example in `chunk_test::CheckFiles()` names
each part by its ordinal and enumerates the same plan again to merge the files.

## Assembly protocol

Use one assembler per record and the same channel throughout. A channel
provides three operations.

| Operation | Contract |
|---|---|
| `size()` | Current logical append position, including any prefix |
| `write(data, n)` | Consume or copy all bytes before returning true and advance by `n` |
| `patch(at, data, n)` | Replace an existing region at channel-relative `at`, preserving the append position |

The RAM adapter appends to the supplied buffer. Its data pointer can change
when it grows. The stream adapter starts at the stream's current position.
Use a seekable binary output stream opened without `ios::app`. The adapter
does not own the stream. `finalize()` completes one record and `finish()`
synchronizes the channel. Multiple records can share one channel.

1. `begin(out)` writes the initial framing. Call it even for an empty plan.
2. `append(out, chunk, bytes)` handles payload transfer and any intervening
   metadata. For application-managed transfers, call `begin_chunk(out, chunk)`,
   transfer exactly `n` bytes through the channel, then call
   `end_chunk(out, chunk, n)`. The channel must account for the transfer in
   `size()`. Do not bypass a `streams_encoder` by seeking its underlying stream.
3. `finalize(out)` verifies that every planned plane is complete, writes the
   remaining metadata and applies the final header patches.

Check every result. A false return or an exception leaves an incomplete
record. Discard or roll back that record before retrying with a new assembler.
The assembler checks sequence and lengths. The application is responsible for
matching each descriptor to the correct encoded bytes.

## Place payloads from lengths alone

`sv_serialization_patches<SV>` is a logical channel. It owns the metadata,
including dictionaries and offset tables, and keeps no payload bytes.
In this example `pieces` supplies descriptors and actual encoded lengths in
plan order. Each piece receives an offset relative to the new record.

```cpp
bm::sv_serialization_patches<SV> patches;
bm::sv_serialization_assembler<SV> assembly(plan);
if (!assembly.begin(patches))
    return false;
for (auto& piece : pieces)
{
    if (!assembly.append_length(patches, piece.chunk, piece.length, &piece.offset))
        return false;
}
if (!assembly.finalize(patches))
    return false;
```

Reserve `patches.size()` bytes starting at `origin` in the destination and
place each payload at `origin + piece.offset`. Once the destination channel's
logical size covers that region, call `patches.apply(out, origin)`. It returns
false on a range or I/O failure. A custom storage engine can instead iterate
from zero to `patches.count()`, writing `patches[i].size` bytes from
`patches.data(i)` to `origin + patches[i].offset`. Preserve this order because
a later patch can replace part of an earlier header. No fixed patch size is
assumed.

## Wire format and NULL ownership

Every present plane contributes one start offset, even if it takes many tasks.
An allocated empty plane still has a bvector record. An absent plane has no
record. A matrix closes with the optional string dictionary or marker, the
presence digest and the offset table. The assembler selects 32-bit BIC offsets
for four or more starts that all fit in 32 bits. Otherwise it writes raw
64-bit starts. Only the eight-byte digest position at byte 21 of the 41-byte
matrix header needs patching. All matrix offsets are relative to that header.

A `bf0` float record contains the sign bitmap, exponent matrix and mantissa
matrix. Each matrix closes independently. The final patch at byte 3 holds
the three native `size_t` component lengths. The shared presence bitmap is
carried by the exponent matrix.

An externally attached NULL plane is omitted from the tasks, digest and
internal XOR search by default. Attach the master NULL bitmap to the target
before decoding a dependent record. Select `set_serialize_external_null(true)`
before planning to include it. For an owned RSC bitmap, the optional third
plan argument `&wire_null` replaces the last plane and uses the NULL preset
outside XOR. This option requires an application-supplied inverse through
`deserialize_with_null()` and excludes an external XOR plan.
