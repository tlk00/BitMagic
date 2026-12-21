# TAgent

TAgent is a remote, unattended BitMagic build and correctness-test supervisor.
Implementation languages are Bash and Python (standard library only). Supported
initial targets are x86-64 Linux/WSL and Apple Silicon macOS, matching the current
`build_all.sh` scripts. Intel macOS and ARM Linux are not supported yet.

## Replay the WIN1 stress64 assignment failure

From the repository root on WIN1, use a clean checkout containing the replay
option. The usual TAgent checkout lock applies. Use a separate clone if the
regular agent is already running.

```sh
bash tests/tagent/run_tagent.sh --repeat-bvl1a 20 --no-sound --log-dir /mnt/d/TAgent-replays
```

This one-shot diagnostic builds only `stress64_release_sse42` on Linux x86-64
(`stress64_release_neon` on Apple Silicon). It runs the local HEAD with the
usual allocator detection and memory monitoring. It skips fetch, reference
preparation and normal scheduling, and leaves the suite success marker and
timing history unchanged. Use a positive count and omit `--fast`, `--pedantic`
and `--restart-on-update`.

With a rebuilt binary, the standalone equivalent is
`./stress64_release_sse42 --repeat-bvl1a 20 -silent` from its directory.
Run it in a writable working directory with several GiB free.

Each iteration reconstructs the first wide OR of `-bvl1a` trial zero on
commit `7ace7880`. The first operand has 98,304 blocks and 2,147,483,645 set
bits, including the singleton at 1,872,625,735. The second is the original
14-bit wide vector. Both levels are zero. The replay calls the original
operation with all its checks, including stream and RAM, range followed by
assignment, ordinary decode, chunked operation, aggregation and reverse OR.
It skips earlier randomized workloads, so allocation history may differ.
The original log omitted the bookmark and range choices. The replay logs
each pair, cycling through bookmarks off then intervals 4 through 255 and
independently through range divisors 1 through 4. The first 1,012 attempts
cover every pair. A failure stops the batch.

TAgent prints a new `bvl1a-<commit>-<suffix>` directory under the log root.
Follow `bvl1a.log` there for progress. Keep the log, manifest and any
`assignment-failure*/` directory. A first-assignment mismatch saves
`input.bv`, `source.bv` and `destination.bv` in that directory, about
2.25 GiB in total. Standalone runs save dumps under the current directory.

## Agreed requirements

- Start from an operator-cloned BitMagic repository. Watch its `origin/master`
  by default. Fetch periodically (default five minutes); any new commit,
  including documentation changes, triggers a complete cycle. Test the current
  tip on every manual startup by default, even if it was tested earlier. With
  `--startup changed`, test only when the commit or coverage settings differ from
  the last successful run. An automatic self-restart resumes its pending cycle.
  During perf/stress execution, check the remote at that
  interval without changing the checkout. If a new tip appears, finish the
  currently running perf processes or active stress groups, then fetch,
  fast-forward and start a fresh build/test cycle. Queued perf processes and
  stress groups are skipped while active jobs drain; remaining old-cycle builds
  and groups are skipped and intermediate commits may be skipped. No partial cycle is recorded
  as successful. Checks run at test process heartbeats (up to 10 seconds later).
- Update the containing checkout with fast-forward-only Git operations. Refuse
  tracked local modifications, divergent history, and conflicting untracked
  files; never reset, stash, or discard operator work.
- Put editable settings prominently at the top of `run_tagent.sh`; command-line
  options override them. Validate Python, tools/versions, platform, usable CPU
  features, writable storage and minimum free space before work. Recheck free
  space during operation. One instance may own a checkout at a time.
- Build through `tests/perf/build_all.sh` and `tests/stress/build_all.sh`. Build
  failures print a brief diagnostic and log location, signal distress and exit
  nonzero immediately.
- Default coverage runs supported perf variants and all release stress variants.
  Normal stress runs only generic debug and SSE4.2 debug (NEON on ARM), both
  in `--fast`. Pedantic skips all debug execution and expands release coverage.
  Debug binaries are still built. See below for the separate stress64 stage.
- Run perf first, with a shared worker limit; timing comparisons are not an
  acceptance criterion. Then run every stress build using the existing parallel
  runner, one build at a time. All scheduled tests must succeed. Stress variants
  share learned heavy-first timings across cycles in `TAgent-logs/stress-order.tsv`
  (or `stress-order.tsv` under a custom state directory); individual test logs
  remain in their cycle directories.
- Default workers: max(1, available logical CPUs minus two). CPU availability
  respects affinity and Linux cgroup quotas where detectable. Allow an explicit
  worker override. This limits processes, rather than pinning/reserving cores.
- Run binaries only when supported by the host CPU/OS. Log skipped instruction
  sets. AVX512 is opt-in. Record expected outputs explicitly; stale binaries
  cannot stand in for a missing build. Isolate test files per worker.
- On test failure, stop all remaining jobs, preserve logs, print the failing
  build, command and status, signal distress, and exit nonzero.
- If a remote Git check or fetch fails, the Engineer makes one priority radio
  call per outage when TTS is available. The log records the Git error and
  asks the operator to restore connectivity. Active tests and remaining stages
  continue with the current checkout. Retries use delays of 1, 2, 4, 8, and
  then 10 minutes until the remote responds. Other operational failures
  such as unavailable storage still exit nonzero.
- Detect changes under `tests/tagent` during updates and automatically restart
  through the launcher, preserving arguments and persistent state. If restart
  cannot proceed, exit with operator instructions. Local editable launcher
  settings should instead be supplied through environment/CLI when unattended
  self-updates are wanted, since tracked edits prevent safe updates.
- After success, persist the tested commit and coverage settings and wait for
  changes. Periodic terminal status overwrites one line and shows last successful
  fetch, attempt count, current commit, next action and free disk. Redirected
  output uses timestamped lines. Print progress during builds/tests too.
- Sound plays on the test machine; `--no-sound` disables it. Prefer local audio
  playback, with a local console-speaker fallback. Missing sound never prevents
  testing. Events: startup beep, build-success cha-cha, passing freight train,
  failure SOS three times, idle disappointment. Initial synthesized sounds are
  deliberately simple and can be refined later. Ctrl-C/termination stops all
  child process groups, preserves logs and releases the checkout lock.

## Operation

Requires Bash 3.2+, Python 3.9+, Git, make, and the C++ toolchain used by BitMagic.
No pip packages are required. Run on a dedicated clean checkout:

```sh
bash tests/tagent/run_tagent.sh --help
bash tests/tagent/run_tagent.sh --jobs 6
bash tests/tagent/run_tagent.sh --startup changed
bash tests/tagent/run_tagent.sh --pedantic --retry-minutes 60 --no-sound
```

Defaults are at the top of the launcher; environment variables of the same names
can override them. Logs, persistent state, generated sounds and isolated test
working directories default to `TAgent-logs/` at repository root (untracked; add
it to your local Git exclude file if desired). Each cycle has a timestamp/commit directory,
`manifest.json`, separate build/perf/stress logs, and stress-group logs.
`agent.log` records lifecycle events. Agent-created cycle folders older than seven
days are removed periodically, including failed and superseded cycles. Change
`LOG_RETENTION_DAYS` in the launcher or use `--log-retention-days N`; use a longer
retention if failure evidence must be kept. The active cycle, state, sound files,
other folders, and older `.tagent/` directories are never removed by cleanup.

`STARTUP` at the top of the launcher defaults to `build`; `--startup changed`
overrides it to reuse a previous successful result. `--force` still forces a
cycle even with `--startup changed`. `--once` performs the selected startup
policy and exits; with `changed` it can exit without testing. `--check` validates
local prerequisites without fetching, building or testing. If a fetch fails
at startup or between cycles, TAgent waits for the remote and retries without
exiting. `--retry-minutes` applies to waiting for a fix to a known failed
commit. Preview the Engineer's outage call with `--sound-preview repo-offline`.
Failure exit codes: 1 operational/build, 2 invalid
arguments, 3 test/recovery exhausted, 130 interrupted. Automatic self-update
restarts retain options. The running agent code is not hot-reloaded.

## Focused validation

```sh
python3 -m unittest discover -s tests/tagent -p 'test_*.py'
bash -n tests/tagent/run_tagent.sh tests/perf/build_all.sh
```

The supervisor tests use temporary local Git repositories, synthetic build/test
programs and the existing stress runner. They check recovery deadlines, saved
success state, fast-forward updates/self-restart dispatch, failure propagation,
worker isolation, process timeouts and Ctrl-C descendant cleanup. They do not
constitute a full BitMagic regression, native Linux/WSL validation, or an audio
quality check. First deployment should use `--check`, then an attended `--once`
cycle before unattended operation.

## Steampunk sounds

During steampunk build warm-up, a mechanical spark telegraph sends
**"New BitMagic updates, new BitMagic updates"** in Morse, including the comma,
over an independent steam hiss that gradually swells in volume. The dry metal
key track sounds only at contact closure/release; held marks have no sustained
tone or keyed hiss. Dot/dash lengths are the time between the two impacts.
Steam and key use independent synthesis and are mixed without shared compression,
so Morse never modulates the steam. Key strikes have brief inharmonic metal
resonances, with the main strike around 2 kHz and softer upper partials. The dot
lasts 105 ms; the full message lasts about 38.4 seconds, with playback waits allowing it to finish. This plays at
the start of each perf/stress build script, including the initial cycle; it is
not a separate notification for each fetched commit.

`steampunk` uses exhaust chuffs, steam, mechanical bells and a steam-whistle
chord. The sounds include a build-up, build-success cha-cha, descending idle sigh,
victory horn and Morse SOS repeated three times. All effects and the combined
demo are 44.1 kHz mono PCM and need no extra Python packages. The dispatch
message is a bundled mono voice/steam/wheel recording.

```sh
# Demo only: no Git checks, fetching, builds or tests. Ctrl-C stops playback.
bash tests/tagent/run_tagent.sh --sound-demo --sound-theme steampunk
# All effects plus the full depot and five-minute train backgrounds.
bash tests/tagent/run_tagent.sh --sound-preview

# One sound, or normal operation with a chosen theme and volume (0..1).
bash tests/tagent/run_tagent.sh --sound-preview depart --sound-theme steampunk
bash tests/tagent/run_tagent.sh --sound-preview depot --sound-theme steampunk
bash tests/tagent/run_tagent.sh --sound-preview train-ambient --sound-theme steampunk
bash tests/tagent/run_tagent.sh --sound-preview depart-perf --sound-theme steampunk
bash tests/tagent/run_tagent.sh --sound-preview depart-stress --sound-theme steampunk
bash tests/tagent/run_tagent.sh --sound-preview dispatch --sound-theme steampunk
bash tests/tagent/run_tagent.sh --sound-volume 0.25
```

`SOUND_THEME` and `SOUND_VOLUME` are editable launcher defaults with environment
and CLI overrides. `--no-sound` disables all playback. Audio targets the test
machine, trying afplay, PipeWire, PulseAudio and ALSA, then the local console bell.
Unavailable audio does not prevent testing. Generated WAVs remain in the `generated-audio` subdirectory of the state
directory for inspection.

During normal steampunk operation, a quiet depot ambience loops in the background.
When perf or stress tests start, it transitions to a five-minute mono moving-train
loop with recorded wheel sounds and occasional quiet tonal Morse for BITMAGIC.
At the end of the tests, the background returns to the depot.
It fades to 25% over about two seconds before each sound event, then returns
over about three seconds. On Linux, both backgrounds use a continuous PCM stream
to one player, including while foreground announcements play. Linux tries PipeWire, PulseAudio and ALSA in
that order. On macOS, playback uses one-second WAV chunks with short tapers at
the boundaries. The background is independent of builds and tests;
an unavailable player triggers another connection attempt every 30 seconds
without stopping work or blocking announcements. Restoration is logged and
the background fades back in. Set
`DEPOT_SOUND=no` in the launcher or use `--no-depot` to disable both backgrounds;
`--no-sound` disables all audio. The normal sound demo and individual previews
play their effects without the continuous depot layer.

The depot recording includes modified excerpts from [Sherman tank, rijden en
manoeuvreren](https://commons.wikimedia.org/wiki/File:Sherman_tank,_rijden_en_manoeuvreren_-_SoundCloud_-_Beeld_en_Geluid.ogg),
by Beeld en Geluid, licensed under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
The continuous excerpt was resampled, normalized and mixed with quiet workshop sounds;
the resulting `assets/depot.wav` is distributed under the same license. To
reproduce it, convert the source to 22050 Hz, 16-bit mono WAV and run
`python3 tests/tagent/generate_depot_ambient.py SHERMAN.wav`.
The rare 80-second `assets/varyag-train.wav` mixes recording 01, «Гибель
Варяга», performed by the choir of V. S. Varshavsky with O. I. Shirshov,
from the [Nizhny Novgorod State Museum collection](https://varyag.ngiamz.ru/),
with the train ambience described below. The museum dates the record to
1911–1919; permission for redistribution of this digitization has not been
confirmed. It plays only in steampunk test phases after a random 3–5 hours,
then at random 3–5 hour intervals while the cycle continues. Preview with
`./run_tagent.sh --sound-preview varyag`. The sound demo includes it.
The moving-train loop combines and modifies [Стук колёс поезда](https://commons.wikimedia.org/wiki/File:%D0%A1%D1%82%D1%83%D0%BA_%D0%BA%D0%BE%D0%BB%D1%91%D1%81_%D0%BF%D0%BE%D0%B5%D0%B7%D0%B4%D0%B0.ogg)
by Ural-66 and [Passenger Train on the run](https://freesound.org/people/ceejay/sounds/76078/)
by ceejay, plus [Railway Line & Signal Lights](https://freesound.org/people/dbache/sounds/351425/)
by dbache, all [CC0](https://creativecommons.org/publicdomain/zero/1.0/).
The Freesound sources are their publicly available compressed previews.
The sources were mixed to mono, resampled, normalized and crossfaded, with quiet
Morse added. To reproduce the mix, convert both source recordings to 22050 Hz,
16-bit mono WAV and run the mixer, which uses only Python's standard library:

```sh
python3 tests/tagent/generate_train_ambient.py WHEELS.wav BETWEEN_WAGONS.wav FREIGHT.wav
```

In steampunk mode, the perf and stress phases each get a prerecorded female
station announcement, with quiet radio static, followed by 40 seconds of Vasily
Agapkin's march "Farewell of Slavianka" through a station-speaker filter and the
existing 23-second departure: platform bell, steam whistle, then accelerating
chuffs and bogie knocks as the train pulls away. The train begins during the last 6.9 seconds of the march, with smooth crossfades. The march fades in over two seconds at increased volume,
and the departure is attenuated by 10%.
Each sequence lasts about 62 seconds and needs no TTS engine.
The departure fades over its last five, and a passing train fades over its last
two seconds. Testing starts without waiting for playback;
the announcements are played once per phase, not per worker or build.
The mono music excerpt is from the [United States Coast Guard Band recording](https://commons.wikimedia.org/wiki/File:Farewell_of_Slavianka_(USCGB).ogg),
identified there as a U.S. government public-domain performance, with the
composition also listed as public domain in the United States. The source audio
was truncated, resampled, filtered, faded and attenuated for this effect. The
extended departure doubles bell decay, whistle and acceleration timing while
preserving tonal pitch. During active tests, every five minutes TAgent
chooses independently with equal probability between the passing freight train
and the male dispatch message with quiet steam and wheels. The first plays about
five minutes after tests start (heartbeat granularity up to ten seconds).
The train clock spans perf and stress builds and stops when the cycle ends; no
passing trains play during builds, idle or recovery. Other sound events do not
reset that clock.
Steampunk clips last 10.5 seconds: a heavy freight train approaches, passes the listener, and recedes. Prominent layered cylinder chuffs and steam breaths lead the slower paired bogie knocks
and low rolling rumble of the carriages. Their cadence is separate from the
exhaust; mild pitch/cadence change and distance envelopes suggest the passing
train. This is a procedural impression, not a recording or physical simulation.
Clips
play in background threads and are queued to avoid overlapping sounds. On failure,
queued non-emergency sounds are discarded, and the distress signal follows the
clip currently playing. The demo includes both low and full
worker occupancy; use `--jobs 8` if demonstrating on a single-worker machine.

The steampunk demo includes both phase departures, two passing trains, the dispatch
message, remote update/no-update sounds, clear/caution build reports, and
successful/failed build summaries. Each successful fetch or remote check prints
the result. During tests a remote check detects commits without fetching or
changing the checkout until a safe boundary. Optional TTS announces new updates
or a clear line; without TTS, different short sound effects indicate each case.
After fetched changes are applied and a build is due, the dispatcher announces
that the freight train is diverted to the build depot. A check during active
tests only announces that updates were detected.
The random choice applies to periodic test sounds, not to demo previews.

```sh
bash tests/tagent/run_tagent.sh --sound-preview repo-new
bash tests/tagent/run_tagent.sh --sound-preview repo-build
bash tests/tagent/run_tagent.sh --sound-preview repo-unchanged
```

While perf variants run, every ten minutes TAgent prints the progress of every
active variant and announces one variant in rotation using the separate Piper
conductor voice or a female eSpeak fallback. Progress counts complete timing-result lines
ending in `ms`, `sec` or `min`; blank lines, headers, informational lines and
incomplete lines are excluded. These are observed benchmark results, not a
prediction of the total number of tests. Without TTS, a short neutral sound
plays and the exact count remains on the console. Preview a simulated report:

```sh
bash tests/tagent/run_tagent.sh --sound-preview perf-progress
```


## Build dispatcher

TAgent builds perf and stress concurrently when the worker budget is at least
two; with one worker it builds them sequentially. Each family keeps its own log.
If either build fails, TAgent waits for the other build to finish, reports the
combined diagnostics and exits without starting tests.

While builds run, TAgent prints a status report after 60 seconds, then after
another 70 seconds, 80 seconds, and so on. In steampunk mode the dispatcher
announces it too. `BUILD_REPORT_SECONDS` in the launcher or
`--build-report-seconds N` changes the initial interval; each later interval
still increases by 10 seconds, and a new build cycle resets it. Checks run at
subprocess heartbeats, so reports can be up to about 10 seconds later. Each
report shows the ready and pending expected perf and stress build targets;
ready means the executable has been produced. The report also counts complete
GCC/Clang-style `warning:` diagnostic lines across the current perf and stress
build logs so far; repeated warnings in separate variants count separately.
Compiler summary lines such as `3 warnings generated` are not counted. Other
warning formats may not be recognized; the currently unfinished line is counted
when it completes, or when its build ends. This is a count of log diagnostic
lines, not unique issues or a full code analysis.

With Piper or eSpeak NG, depot foreman Angus announces the exact warning and
build-target counts. At zero warnings, randomized reports mention workshop
and depot progress; above zero the foreman calls for caution.
The wording is railway-themed fiction, not a real dispatcher instruction.
At the end of the build, success or failure, TAgent prints the recognized
compiler/linker `error:` (including `fatal error:`) and `warning:` line totals
across both build logs. A failed build remains failed even if its failure produced
no recognized diagnostic lines. In steampunk mode, the dispatcher announces the
same totals. With TTS they are spoken dynamically; without TTS, prerecorded
fragments announce exact numbers digit by digit. Unrecognized formats are not
included. Build failures still propagate their original exit status.
When TTS is unavailable or disabled, bundled female-voice WAVs report either no
warnings or a generic caution; the fallback never invents a warning count. All
voice playback remains optional and follows the normal no-audio fallback. The
prerecorded progress fallback gives generic clear/caution audio rather than
inventing dynamic counts; the full counts remain visible on the console.

Preview either case without building (the warning preview uses a simulated 3):

```sh
bash tests/tagent/run_tagent.sh --sound-theme steampunk --sound-preview build-clear
bash tests/tagent/run_tagent.sh --sound-theme steampunk --sound-preview build-warning
bash tests/tagent/run_tagent.sh --sound-theme steampunk --sound-preview build-final-ok
bash tests/tagent/run_tagent.sh --sound-theme steampunk --sound-preview build-final-failed
```

## Optional local text-to-speech

`TTS_MODE=auto` (default) prefers local Piper, falls back to `espeak-ng`, then
to prerecorded audio or non-verbal effects if neither works. `TTS_MODE=off`
disables both engines. By default Piper uses `~/piper-demo/.venv/bin/python`
and keeps the dispatcher voice under `LOG_DIR/piper-voices/en_US-lessac-medium.onnx`
with its `.onnx.json` alongside. The conductor and engineer models are also
stored in `LOG_DIR/piper-voices`; configure them with `PIPER_CONDUCTOR_MODEL` /
`--piper-conductor-model` and `PIPER_ENGINEER_MODEL` / `--piper-engineer-model`.
Foreman Angus uses speaker 4 of [DataCraftsmanAustralia's Australian Piper voice](https://huggingface.co/DataCraftsmanAustralia/piper-en_AU-librivox-medium)
(CC BY 4.0; see its attribution file). TAgent downloads the verified model and
configuration into `LOG_DIR/piper-voices` in the background if needed, unless
downloads are disabled. Set `PIPER_FOREMAN_MODEL` or `--piper-foreman-model`
to use an existing compatible multispeaker model with Angus at speaker 4.
If Angus is unavailable, Joe's Piper voice and then eSpeak are used as fallback.
`LOG_DIR` means the selected `--log-dir` or the default `TAgent-logs`.
The conductor voice is prepared at startup, in the background during normal
operation. TAgent reports when the files are present or downloaded, and logs
which engine actually speaks the first conductor report (and any switch to the
fallback). A sound preview waits for voice preparation before playing.
Change `PIPER_PYTHON` and `PIPER_MODEL` in the launcher or environment, or use
`--piper-python` and `--piper-model`, to select another installation or voice.
When needed, TAgent creates the default user-local virtual environment and
installs `piper-tts` in the background; it does not use sudo or modify system
Python. An existing configured interpreter is only modified if it belongs to a
virtual environment. A missing named voice is downloaded into staging and
validated by generating a short WAV before installation. TAgent uses eSpeak or
the existing sound fallback until Piper is ready. Setup is bounded and failures
do not stop tests. A standalone sound preview waits for the setup attempt.
Set `PIPER_INSTALL=no` or pass `--no-piper-install` to disable engine installation;
set `PIPER_DOWNLOAD=no` or pass `--no-piper-download` to disable voice downloads.
`TTS_VOICE=en-us+m3` selects the
eSpeak voice. These settings can be
edited at the top of the launcher, set in the environment, or overridden by
`--tts auto|off` and `--tts-voice NAME`. Synthesis runs in the audio thread, has
a 15-second timeout, and needs no network. Missing/failing TTS is reported and
falls back to the WAV; missing/failing audio output is reported and tests continue
without further playback attempts. Restart TAgent after connecting an audio device.
Demos and previews still generate WAV files when no output device is available.
`--no-sound` disables both synthesized and prerecorded sound.

On Ubuntu, install `espeak-ng` and an audio player such as `pulseaudio-utils`,
then try a simulated six-worker announcement without starting tests:

```sh
bash tests/tagent/run_tagent.sh --sound-theme steampunk --jobs 6 --sound-preview dispatch
bash tests/tagent/run_tagent.sh --sound-theme steampunk --tts off --sound-preview dispatch
```

The preview count is the configured worker limit; during a test cycle it is the
number of perf processes or stress groups last observed by the runner. Like the
other periodic steampunk effect, live dispatch is selected by a coin toss every
five minutes. Neither missing eSpeak nor an unavailable sound device blocks tests.

The demo also exports `demo-steampunk.wav` in the state
directory, with short gaps between events. This allows listening later when the
current host has no audio device. Demo files include SOS at the end.

### Engineer Joe

During perf and stress testing, Joe offers a short original railway, office, or
BitMagic joke every randomly selected 10–20 minutes. His separate Piper voice is
`en_US-danny-low`, automatically provisioned under `LOG_DIR/piper-voices`. Missing
Piper falls back to the English male eSpeak voice; missing audio does not stop tests.
The usual ambient ducking applies. `--no-joker` disables the role; `--no-sound`
and `--tts off` also silence it.

The editable collection in `joker.txt` contains 240 original lines, including mild
adult double entendres, obscure C++ humor, standards committee jokes, and Git commits. All lines are shuffled without replacement across cycles
within one agent process: at least 40 hours before the deck repeats. Restarting
TAgent reshuffles it. Joe identifies himself as train engineer at each report.
Each test phase starts a fresh 10–20 minute timer; jokes wait until audio is idle.
Preview with `./run_tagent.sh --sound-preview joker`.

Perf progress estimates percentages from completed timed records (excluding the
`TOTAL` summary), starting with a
target of 299. Each successful perf process atomically saves its actual count in
`LOG_DIR/perf-test-targets.cache/` for the next run of the same binary and mode.
Filenames include both cycle mode and actual execution mode, for example
`perf_debug--normal-fast.json`. Failed, interrupted, empty, and incomplete
runs do not update the cache. Missing or invalid entries fall back to 299. This
is not an estimate of elapsed time; active runs are capped at 99%. When the count
exceeds its target, the conductor reports a delay and the actual count.

Spoken update reports identify dispatch; a TAgent self-update announces that the
launcher is restarting before it restarts. The prerecorded departure announcements
remain station announcements.

On a parallel stress failure, TAgent prints the variant, failed group and exit
status, diagnostic log path, its last 12 lines, and quoted copy commands. A compact
`TAgent-logs/last-test-failure.txt` preserves the report; recovery exhaustion points
to it so the original failure remains easy to find.

### Log storage on another drive

Use `--log-dir PATH` (also accepted as `--state-dir`) or set `LOG_DIR` at the
top of `run_tagent.sh`. The command-line option overrides the environment.
For Windows drive D under WSL, use the Linux mount path:

```sh
bash tests/tagent/run_tagent.sh --log-dir /mnt/d/TAgent-logs
```

TAgent creates missing directories and checks actual file creation, writing,
removal, and available space before starting work. `--min-free-gb` sets the reserve
(default 5 GB); periodic checks continue during operation. Startup prints the
resolved directory. Logs, test working files, saved success state and learned
stress timing history all use this location. Existing logs/state are not moved;
stop TAgent and copy them yourself if needed. The option survives self-restarts.

Stress release variants run before debug variants. Normal mode runs generic debug
and SSE4.2 debug on x86 (NEON on ARM), both with `--fast`; unsupported SIMD is
skipped. Pedantic mode skips all debug execution and runs releases with `--pedantic`.

After a played Joe announcement, Dispatch may reply after a random 3–7 second
pause, choosing from a shuffled deck of responses without repeats until the deck
is exhausted. Each joke has a 25% chance of receiving no reply. A failure,
shutdown, or phase change cancels a pending response. Preview the reply with `--sound-preview
joker-reply`; `--sound-preview joker` plays the exchange when local audio is available.

When the SOS signal plays, available TTS follows it with an engineer mayday and
a dispatcher confirmation that the emergency response team is on the way. Without
TTS the SOS remains available. Preview the sequence with `--sound-preview fail`.

SOS and both distress voices use 1.25 times the configured sound volume, capped
at 1.0. The radio exchange has short static bursts at transmission boundaries and
a brief pause before each call.

Synthesized crew radio messages and prerecorded build-report fallbacks use short
static bursts. Normal messages retain their configured volume; distress audio uses
1.25 times that volume, capped at 1.0.

`--restart-on-update` interrupts active build or test processes after a remote
check detects a new commit, then fetches, fast-forwards and restarts the launcher
for a fresh build and test cycle. Without it, active tests finish at their usual
safe boundary. In-flight logs are retained. Checks during active work occur at
subprocess heartbeats; Git/network recovery rules still apply.

TAgent also recompiles the sample programs selected by `samples/Makefile` during
the build phase. `xsample04b` is excluded. After compilation, TAgent obtains the
expanded target list from that Makefile and runs every non-`xsample*` example,
with at most the configured number of workers. Each example runs in its own
`samples/<target>/` cycle directory; `sample.log` and all files it creates there
are retained with the cycle logs. A nonzero exit or signal stops the other jobs
and the entire test cycle. No sample timeout is imposed. On an express-to-normal
upgrade the samples are not repeated because the builds are reused.
The shared CPU budget reserves up to three workers for perf, stress and inv_list builds and
uses the remaining workers for parallel sample compilation (at least one when
samples run). Output is saved in `build-samples.log`; sample warnings are included
in the combined diagnostics and live spoken reports. Any sample build failure
stops the cycle before tests.

`--fast` runs all supported release perf variants sequentially, with parallel groups within each variant,
budget, including generic, 64-bit and available SIMD builds. Stress runs the
scalar release and supported AVX2 (x86) or NEON (Apple ARM) release variants.
If that stress SIMD variant is unavailable or unsupported, the scalar release
runs and the skip is reported. Debug variants run in the subsequent normal cycle.
Perf uses one timed
repetition and smaller large fixtures; stress uses reduced checks. `--fast` and `--pedantic` are mutually exclusive; TAgent rejects
the combination at startup.
Fast runs have distinct saved success state so `--startup changed` does not
confuse them with normal runs.

At the start of each testing phase and at random 10–20 minute intervals while
tests are running, the conductor announces the next destination:
Performance Test Station or Stress Test Station. With `--fast`, each
announcement describes express service and the reduced workload for its phase.
Preview with `--sound-preview station-perf` or `--sound-preview station-stress`
(add `--fast` for the express announcement). Normal stress announces the regular
schedule; `--pedantic` announces extended inspections and potential delays. Reports
wait for foreground audio to finish and can be delayed by subprocess heartbeats.
When TTS is unavailable the phase
departure sound still plays.

Foreground audio is serialized. Repeated routine status messages coalesce while
queued; phase-specific messages are discarded if their test phase has ended,
and pending build-status reports are discarded when the build finishes. Repeated
failure signals do not interrupt an already queued or active SOS and distress
exchange. Before normal shutdown or launcher restart, TAgent closes the audio
queue to new messages and drains it; Ctrl-C still stops child processes promptly.

During foreground announcements the background ambience fades down to 25% of
its normal level, then fades back up. Linux keeps its continuous audio stream.

In normal cycles, every produced, supported perf debug binary runs with `--fast`.
Pedantic cycles skip all perf debug execution. Release perf uses `--fast` only when the TAgent
`--fast` option is supplied.

Perf variants run one at a time using `tests/perf/run_all_pl.sh` to run their
independent benchmark groups in parallel. `--perf-jobs` limits concurrent perf
groups (default 0 uses the full `--jobs` CPU budget). The launcher setting
`PERF_JOBS` supplies the default and the command line overrides it. This
limit can reduce overlapping memory peaks but does not guarantee that groups fit
in RAM; use a smaller value if memory pressure or swap rises.
TAgent currently runs only `mmap-global-1` from the mmap groups; it skips
`mmap-global-rest` and `mmap-tail` in all modes to reduce memory and disk load.
Standalone perf runner defaults still include all groups.
On Linux, when `/mnt/c/TAgent-cache` is available, writable and has the
configured `--min-free-gb` reserve, perf group working files use its `perf-work`
subdirectory; logs remain in the configured log directory. Otherwise group files
use the log directory. TAgent removes each scratch directory after the variant
finishes or is interrupted; a forced termination can leave abandoned directories.
The memory monitor reports pressure but does not throttle running groups.
During perf, each memory sample also records the RSS of observed group processes,
their variant and group names in `resources.jsonl`. Memory warning snapshots
print the largest sampled group. Linux samples also include each observed
process's resident high-water mark and swap where `/proc` provides them. RSS
includes shared resident pages, and short-lived processes can finish between samples.
Each variant has independent group logs under `perf-groups` and a
separate learned scheduling history in `perf-group-order`; fast runs do not
update timing history. Progress totals aggregate completed timed records across
the group logs. A failed group stops sibling jobs and reports its variant,
group and diagnostic log. Perf timings during concurrent testing are not
intended as isolated performance measurements.

After perf and before stress, Parallel Test Station runs the scalar release
and each supported SIMD release of `tests/test_threads`. SSE2, SSE4.2 and AVX2
are built on x86, with AVX-512 opt-in, and NEON is built on ARM. The existing
build script also produces a debug binary. Each release variant runs the full
`ptest` workload with `-j` set to TAgent's worker budget. Variants run one at a
time in every mode, including both legs of an express-to-normal cycle.
Dispatch announces departure and each passing variant over the train ambience.
The cycle retains `build-test_threads.log` and `test_threads/<variant>/ptest.log`
and records the stage and variants in the travel journal.

The 64-bit stress stage runs after ordinary stress in fast and normal modes.
The fast leg passes `--fast` to the 64-bit runner, and the normal leg reuses
the builds for the normal workload. TAgent builds the platform matrix, including
debug binaries, and runs all supported release variants in sequence.
Pedantic excludes the stage. `--suppress stress64` skips its build and execution.
On Linux, TAgent budgets 6 GiB of available RAM per concurrent stress64 group,
subject to the cgroup memory limit and the usual CPU worker limit. At least one
group runs. The stage keeps separate `stress64-order.tsv` timing history and
per-variant logs. The journal records each variant and the first
failure follows the ordinary stress stop and diagnostic path.

The steampunk stress64 background opens with Garratt 406 departing once per
stage, including a fresh departure on the normal leg after an express run.
It crossfades into a looping wooden carriage interior. Every 30–50 minutes
Garratt starts again and rolls past, with a smooth blend into and out of the
carriage recording. A due passage waits for the foreground audio queue to
clear. Announcements that arrive during a passage use the usual background
ducking. `--no-depot` disables this background along with the other loops.
`--sound-preview stress64-train` and `--sound-demo` demonstrate both transitions
and include the Conductor when TTS is available.

Source recordings, both listed as CC0 1.0 on 2026-11-26:

- [Steam Train Interior](https://freesound.org/people/allh/sounds/133099/) by
  allh. The public high-quality preview was converted to mono, level-matched,
  and crossfaded across the loop boundary for `assets/stress64-carriage.wav`.
- [South Australian Railways Garratt 406 starts off](https://commons.wikimedia.org/wiki/File:South_Australian_Railways_Garratt_406_starts_off.ogg)
  by SCHolar44. The first 167 seconds were level-matched and converted to mono
  for `assets/stress64-garratt.wav`.

In normal and pedantic stress cycles, the supported `stress_release_sse42`
variant runs first when present. Fast cycles retain their scalar and fastest
SIMD selection; the normal-cycle GCC release remains last and uses fast mode.

At startup TAgent logs its PID, parent PID, process group, session and terminal.
SIGINT, SIGTERM and SIGHUP are reported by name and number with current process
context and cycle before child cleanup. Python's standard signal handler does not
provide the sender identity; these fields do not identify who sent a signal.

On a catchable interrupt, TAgent stops child jobs first, then, if TTS and audio
are available, the engineer reports that emergency brakes are applied and
Dispatch acknowledges. This announces a stop; a signal does not itself restart
TAgent. Preview with `--sound-preview interrupt`. Without audio or TTS, shutdown
continues without the exchange.

The engineer's Piper voice is prepared even with `--no-joker`, because emergency
announcements also use it. The interrupt preview waits for voice setup. The first
engineer utterance logs the engine and model actually used, or the eSpeak fallback.

TAgent stores its generated audio, cycle logs, scratch files, and default Piper
voice models under the configured log directory. Child processes receive a
`TMPDIR`, `TMP`, and `TEMP` pointing to its `tmp` subdirectory. Voice models
are retained when old cycle logs are removed. Explicit Piper model paths remain
supported and may point elsewhere. The Piper virtual environment itself remains
user-local by default so WSL log drives need not support executable venvs. Existing
voices are not moved automatically; TAgent downloads missing models into the new
location, or you can copy the `.onnx` and `.onnx.json` files there.

Each build cycle also compiles `utils/inv_list` alongside perf, stress and
samples, within the shared worker budget. It builds scalar and platform SIMD
debug/release variants: NEON on Apple ARM; SSE2, SSE4.2 and AVX2 on x86 Linux,
plus AVX-512 with `--avx512`. The build log is `build-inv_list.log`; warnings
join the combined console and spoken build reports. TAgent reports completed and
pending utility binaries and stops before testing if this build fails. It does
not run the utility or download data.

The utility binaries are named `bminv_debug`, `bminv_release`, and
`bminv_{debug,release}_KERNEL`. Existing `bminv_reg` and `bminv_KERNEL` release
names remain available for callers using the previous interface.

### Optional jemalloc on Linux / WSL

At startup (including `--check`), TAgent looks for `libjemalloc.so.2` using
`ldconfig -p` and probes the library in a separate process. If usable, it adds
its path to `LD_PRELOAD` for inv_list, perf and stress tests in all modes.
The inv_list validation runner and stress runner pass it to their test binaries.
Existing `LD_PRELOAD` entries are preserved after jemalloc.
Builds, Git commands, and audio do not receive this additional preload.
The allocator path is recorded in the cycle manifest and startup log.
If unavailable or unusable, tests continue with the existing allocator settings.
macOS does not use this Linux preload mechanism. No packages are installed.
Jemalloc may change memory usage; it does not replace a suitable concurrency limit.

### Memory diagnostics

TAgent samples memory every five seconds into `resources.jsonl` in the log
directory (two rotating 2 MiB files). On Linux it records available RAM, swap,
pressure and cgroup v2 limits and OOM counters where accessible. A warning is
triggered below 15% or 2 GiB available, and critical below 5% or 768 MiB;
the higher threshold in each pair applies. Cgroup headroom is used when its
limit is smaller than system RAM. Escalation triggers an immediate snapshot;
continued pressure can produce another after five minutes. Snapshots are stored
in the active cycle's `diagnostics` directory, or in the log directory between
cycles, with at most 20 per directory. They contain recent samples, ranked
processes, swap, tracked jobs and available perf log paths.

Test failures and handled signals also request a snapshot. OOM counters are
evidence of a cgroup kill, not proof of which process was killed. On macOS
the monitor reports total RAM and marks other metrics unavailable. Monitoring
is best effort and does not stop or throttle tests. A sudden spike or OOM kill
may prevent the latest sample or snapshot from being written.

On startup, legacy generated steampunk WAVs in the log root are moved to
`generated-audio`. Existing destinations are never overwritten; conflicts and
migration failures are reported without stopping testing.

Use `--no-debug` to skip execution of debug perf and stress variants; debug
binaries are still built and checked. Debug execution is enabled by default in normal mode.
This option can be combined with `--fast` or `--pedantic`; pedantic always skips
debug execution and release coverage is still expanded. Changing this option triggers a new cycle
when using `--startup changed`.

### inv_list reference validation and stage selection

After building, TAgent runs inv_list, perf, then stress. The stage order is in
the `stages` tuple in `cycle()`. For inv_list, place the complete Gov2 reference
collection under `TAgent-logs/gov2-reference-*`, or specify
`--path-to-invref PATH`. Discovery checks the 20-case matrix and expected file
sizes of the streams required by the selected mode; pedantic mode additionally
requires `matrix.json`. Missing, incomplete,
or ambiguous references are startup errors. The runner performs its own checks.
On normal startup, after basic checkout and environment checks, TAgent fetches
and applies repository updates before discovering or copying reference data.
If TAgent itself changed, it restarts before reference preparation. `--check`
continues to validate locally without fetching.
After reference preparation, TAgent fetches again before building so commits
arriving during a long copy are applied first. An updated TAgent restarts its
launcher; the prepared cache can then be reused.

On Linux, an existing `/mnt/c/TAgent-cache` is used automatically for a local
reference copy. Select another existing writable directory with `--inv-cache-dir
PATH` or `INV_CACHE_DIR` in `run_tagent.sh`; `--no-inv-cache` reads the source
directly. TAgent reports the source, free space, each file's size and copy and
verification times. The first copy is SHA-256 checked before publication.
Verification failures log each mismatching field, both SHA-256 values, expected
and actual lengths, byte counts, and source modification timestamps in nanoseconds
with their difference. Final source-inventory changes identify affected filenames.
Later startups compare the source file inventory and metadata and cached file
sizes without rereading the file contents. Same-size cache corruption after
publication is therefore not detected by this startup check. Changed references
create a new cache; after successful verification and publication, TAgent removes
older recognized published copies. Unrecognized and quarantined copies are kept.
Enough free space for the new copy must be available before old copies are removed.
Missing space, permissions or copy errors fall back to the
original reference. Logs, temporary files and the inv_list hash cache remain in
the log directory. The first copy can take considerable time and storage.
During a new copy, the depot ambience plays and the depot foreman reports
loading and verification about every five minutes and on completion. These
announcements use Angus's voice and join the normal serialized audio queue.
After a successful build he calls for Engineer Joe, using rotating replies;
Joe then responds. Preview with `--sound-preview cache-progress` or
`--sound-preview foreman-build-reply`; both appear in the sound demo.

Use `--suppress perf,inv_list` (or repeat `--suppress`) to skip selected test
stages: `perf`, `inv_list`, `stress`. Builds still run. For example:

```bash
./run_tagent.sh --log-dir /mnt/d/TAgent-logs --fast --suppress perf,stress
```

Fast mode selects one supported release inv_list variant (AVX-512 when enabled
and supported, otherwise AVX2, SSE4.2, SSE2, or scalar; NEON on ARM). Normal
and pedantic modes run the generic release and one fastest supported SIMD
release (or the generic release alone if no SIMD build is supported). Each
runner uses the TAgent worker budget, `--silent`, and a fresh per-cycle output
directory. Progress is reported at ten-minute intervals from `summary.tsv`;
preflight checksum work is shown as preparation. Reference inputs are read only.


### Fatal workload failures

A failed build or test ends this TAgent invocation with a nonzero exit status.
For storage and build-log observations, transient `ENODATA` is retried up to
three times with short backoff; failures log the operation, path, errno and
source location. Warning counters roll back partial reads before retrying.
Other I/O errors and exhausted retries remain fatal; build processes and tests
are not restarted automatically by this retry mechanism.
The first workload error is retained while other jobs are terminated. A pending
repository update does not override an observed failure. Diagnostics include the
command, variant, termination signal or exit status, and log location.
Stress groups also publish a first-failure record for the supervisor.

The log directory contains `active-cycle.json` while a cycle is active. It records
the commit, cycle directory and current test stage. Successful completion removes
the marker. A later launch reports a remaining marker as evidence of an incomplete
cycle. A marker alone does not identify the cause of interruption.

Signal fault injection is opt-in because macOS may display crash dialogs.
Run `TAGENT_FAULT_SIGNALS=1 python3 -m unittest discover -s tests/tagent -p test_tagent.py`
to include deliberate SIGSEGV, SIGFPE and SIGABRT checks.


When started with `--fast`, TAgent runs the express cycle first. After a fresh
remote check finds no update, it announces the transition and reuses the builds
for one normal cycle. Perf and stress debug variants continue to use fast mode. A further remote
check follows normal testing. An update starts a new express cycle. The console
identifies the current mode as Fast!, Norm, or SloMo. The transition exchange and
departure play at 120% of the configured volume, capped at 1.0.


Normal testing uses `assets/train-normal-ambient.wav`, a five-minute mono
loop. It uses the same smooth ducking as the express train background. Preview
it with `./run_tagent.sh --sound-preview train-normal-ambient`. The sound demo
includes a 30-second excerpt. The full sound preview includes the entire loop.

The loop mixes CC0 or public-domain recordings from
[BigSoundBank steam locomotive 1](https://bigsoundbank.com/steam-locomotive-1-s3016.html),
[Wikimedia Steam engine](https://commons.wikimedia.org/wiki/File:Steam_engine.ogg),
and [Freesound Moor Street departure](https://freesound.org/people/keithpeter/sounds/125211/).
The Freesound source is its compressed public preview. Sources were normalized
to the express loop, crossfaded, and mixed with quiet Morse code spelling
“BITMAGIC NORMAL LEVEL TESTING IN PROGRESS”.


Normal-mode transitions between test stages and sequential inv_list and stress
variants include the CC0 [steam locomotive stop by Joseph Sardin](https://bigsoundbank.com/steam-locomotive-stop-s3015.html).
The mono recording has half-second fades and plays over the smoothly ducked
train ambience. Preview it with `./run_tagent.sh --sound-preview train-stop`;
the preview follows the stop with a sample conductor transition announcement.
The stop is also included in the sound demo.


Stress variants compile concurrently through the existing Makefile and platform
flags. TAgent passes its configured job count to the stress builder; this can
oversubscribe the machine while other build families are active.
Each variant has separate objects, dependencies, binary and build.log under the
cycle's stress-builds directory. Complete compiler diagnostics are forwarded
once to build-stress.log for the existing warning/error reports.
Final executable names appear atomically only after successful linking.
A build failure or interrupt terminates owned Make/compiler process groups;
the first failed variant, exit status, command and log are recorded in
stress-builds/failure.json.

Standalone usage is
`bash tests/stress/build_all.sh --jobs 4`, with optional
`--build-dir PATH` and x86 `--avx512`. The standalone default is one job.
Plain make and its debug/release flags retain their existing entry points.
An optional BUILD_ROOT Make variable isolates objects and dependency files;
the parallel builder also supplies a per-variant DESTINATION.


inv_list validation defaults to 70% of Linux MemAvailable before each variant,
with the upper bound set by host address limits. WSL uses RAM visible inside its Linux VM. A detected
cgroup memory limit also constrains the available amount. If Linux memory
sampling fails, TAgent reports it and uses 512 MiB. macOS keeps 8192 MiB.
Unix read-only mapping windows are enabled by default, including on WSL.
The batch budget is shared by the indexed reader rather than multiplied by the
worker count. The process also needs memory for decoded data and worker state.

Use `--read-memory-mib 2048` to lower the budget or `--no-read-mmap` to
select buffered reading. `--read-mmap` explicitly enables mapping.
The launcher settings are INV_READ_MEMORY_MIB (empty for automatic) and INV_READ_MMAP.
An explicit memory budget takes precedence over automatic sizing.
Reader settings apply to fast and normal validation, appear in startup-of-variant
messages, the cycle manifest and each variant's command.json, and are passed
through to the inv_list runner's test.json and command logs.

For example, on WIN1:
`./run_tagent.sh --fast --log-dir /mnt/d/TAgent-logs --read-memory-mib 16384 --read-mmap`.


Fast inv_list validation uses canonical-block SHA-256 verification, at levels
6, 8 and 9 for both datasets (6 cases). Level 6 is validated against raw IDs
when its hash cache is created. Caches persist under LOG_DIR/inv-hash-cache
and are reused across cycles and variants. Normal validates sorted only at levels 6–10 (5 cases per build). Pedantic
validates both datasets at levels 1–10 (20 cases per build). Both use the same
hash cache and level 6 as the golden reference. Normal uses in-memory round trips.
Pedantic adds reference audits and saved-stream verification. Progress reports show the corresponding selected case total.


During a long inv_list round-trip phase the target writes a progress heartbeat
about every 30 seconds while waiting for worker results. It reports vectors that
have completed all selected compression levels, the dataset's vector total and
elapsed seconds. TAgent includes the latest heartbeat in its existing ten-minute
console and conductor report. The count may remain zero while the first large
vectors are still being processed.


The conductor's inv_list progress report uses shorter speech and slower pacing;
full vector counts, percentage and elapsed seconds remain in the console log.
Audition the voice with `./run_tagent.sh --sound-preview inv-progress`.

### Station visits

A successful test stage may trigger a station visit, at most once per 30 minutes;
more frequent stage transitions receive a short conductor report instead. The
station bed fades in, the conductor speaks after eight seconds, and the bed is
reduced by 20% during speech. A missing TTS engine leaves the station ambience
playing without speech. Queued events use the normal serialized audio queue and
never delay test execution. Preview with `./run_tagent.sh --sound-preview station-visit`.
The sound demo includes the Toronto station recording, and `--sound-preview toronto` previews it directly. During active tests, an intermediate station is scheduled after a random 50–90 minutes. A stage-boundary station resets that interval, and intermediate visits share the 30-minute minimum spacing. The conductor names a fictional stop and says testing continues.

The station ambience uses one original: [Train station, ambience, annoucements,
VIA rail, TORONTO, 2011.wav](https://freesound.org/people/TRP/sounds/577322/)
by TRP, listed as [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)
on Freesound when checked on 2026-11-11. The publicly available compressed preview was used. It was cropped, converted to
mono and 44.1 kHz, attenuated and faded; the generated WAV is
`assets/station-ambience.wav`. Other recorded sources and their licenses are
listed above with their respective effects.

Between consecutive stress variants, the station ambience crossfades into an
excerpt of «On the Hills of Manchuria», followed by the conductor's transition
announcement. It uses the normal audio queue and does not delay test jobs.
Preview it with `./run_tagent.sh --sound-preview station-manchuria`; it is also
included in `--sound-demo`. The mono mix is `assets/station-manchuria.wav`.
The waltz is the 1909 recording by the orchestra of the 1st Grenadier Artillery
Brigade under V. F. Becker, from [Wikimedia Commons](https://commons.wikimedia.org/wiki/File:On_the_Hills_of_Manchuria_-_Zonophone_-_1909.ogg).
As checked on 2026-11-13, Commons marks the recording public domain in the US
and applies its Russian Empire public-domain tag; the file metadata also credits
© 2010 Russian-Records.com for the digitized source. The station source and
license are listed above.

At the start of compilation, Dispatch welcomes the train to Compilation Depot.
After all builds succeed and the update check clears, Dispatch announces that
the freight is cleared for testing. The arrival uses a short station ambience with the announcement after eight
seconds; the departure announcement uses the depot background. Both use the
standard serialized audio queue; the success announcement is
not issued after a failed or update-interrupted build. Preview the arrival with
`./run_tagent.sh --sound-preview compilation-depot`.

### Fireman Sam

During active tests Sam reports to Engineer Joe at random intervals of 15–30
minutes. On Linux, the average host CPU utilization between reports determines
whether the fire is easy, steady, or working hard on a grade. Available RAM at
or below 50% adds a coal warning; at or below 15% it adds an urgent warning.
During high CPU load Sam rotates remarks about the stoker, its reverse and his
crowbar; these are fictional railway colour, not hardware fault diagnostics.
A lower cgroup memory limit is accounted for. The imagery describes resource
conditions; it does not claim to measure actual steam or coal. If CPU or memory
metrics are unavailable (including on macOS), the corresponding statement is
neutral or omitted. The normal audio queue suppresses stale phase reports and
keeps the train background at 80% during Sam's transmission.

Sam uses the optional `en_US-ryan-medium` Piper model in `LOG_DIR/piper-voices`,
with eSpeak fallback and the existing optional download controls. Override it
with `PIPER_FIREMAN_MODEL` or `--piper-fireman-model`. Preview with
`./run_tagent.sh --sound-preview fireman`; the sound demo includes Sam too.

In normal cycles, `stress_release_gcc` runs last, after the debug stress variants,
and uses `--fast`. In pedantic cycles it retains pedantic mode and the existing
release-before-debug ordering.

### Travel journal

`travel-journal.txt` beside `agent.log` is an English voyage summary maintained
from in-memory events, without replaying logs. Its first version is published
after reference cache preparation. The file is atomically replaced every ten
minutes at supervisor heartbeats; every thirty minutes the regenerated table is
also printed to the console. No TTS announcement accompanies it.

The hierarchy includes compilation families and test variants grouped by Fast!,
Norm or SloMo mode. Samples occupy one aggregate row. Durations use monotonic
elapsed time; timestamps use local time. Parallel children overlap, so their
minutes should not be summed to obtain parent duration. A failure immediately
replaces the report with a DERAILED header, phase, diagnostics and log paths.
The final test snapshot is also saved immediately. A new voyage replaces the
previous report; the journal is not reconstructed across launcher restarts.

### XSample05 reference station

After ordinary samples and before inv_list, TAgent optionally validates every
saved xsample05 case (44: levels 0–10, plain/remapped, XOR off/on). It uses the
fresh default `samples/xsample05/xsample05` built by the samples Makefile, with
the configured worker budget and jemalloc when available. All modes validate the
full matrix; the express-to-normal upgrade does not repeat this station.

Copy the complete portable reference under `TAgent-logs/XSAMPLE05-REFERENCES*`,
or set `--path-to-xsample05-ref PATH`. No automatic match means SKIPPED; multiple
matches, an explicitly missing directory, incomplete data, checksum mismatch or
reader failure stops the voyage. `--suppress xsample05` disables this station.

The reference must contain `matrix.json`, `cases/` and matching prepared inputs
under `inputs/plain.sv` and `inputs/remap.sv`. See the xsample05 README for bundling
legacy references. Results live in the cycle's `xsample05/xsample05/` directory:
`xsample05.log`, `command.json`, `results/progress.json`, and per-case command and
validation logs. Successful logs are retained. The first failure terminates the
reader process groups, identifies the case, signal/exit code and log, and derails
TAgent immediately. The travel journal records the station and default reader;
case progress is printed from the runner's structured progress file, without TTS.
