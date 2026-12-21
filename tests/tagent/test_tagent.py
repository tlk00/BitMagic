#!/usr/bin/env python3
"""Focused supervisor checks using temporary checkouts and synthetic test jobs."""
import importlib.util
import errno
import hashlib
import io
import os
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import wave
from unittest.mock import patch

SPEC = importlib.util.spec_from_file_location('tagent', Path(__file__).with_name('tagent.py'))
ta = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ta)


class SupervisorTests(unittest.TestCase):
    """Exercise orchestration without compiling or running BitMagic workloads."""

    def setUp(self):
        """Create isolated agent state and a synthetic source tree."""
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        with patch.object(sys, 'argv', ['tagent', '--no-sound', '--min-free-gb', '0.001']):
            args = ta.arguments()
        args.state_dir = self.root / 'state'
        args.suppress.add('inv_list')
        self.agent = ta.Agent(args)
        self.agent.repo = self.root
        self.agent.arm = True
        self.agent.commit = 'abc123'
        self.agent.jobs = 2

    def tearDown(self):
        """Stop synthetic processes and remove temporary evidence."""
        self.agent.stop_children()
        self.temp.cleanup()

    def test_enodata_retries_with_operation_and_path(self):
        """Transient ENODATA retries safely and records the exact operation and path."""
        path = self.root / 'build.log'
        attempts = []
        def operation():
            attempts.append(1)
            if len(attempts) < 3:
                raise OSError(errno.ENODATA, 'No data available', str(path))
            return 'ok'
        with patch.object(self.agent.stopping, 'wait', return_value=False):
            self.assertEqual(self.agent.io_operation('read build diagnostics', path, operation), 'ok')
        self.assertEqual(len(attempts), 3)
        log = (self.agent.home / 'agent.log').read_text()
        self.assertIn('operation=read build diagnostics', log)
        self.assertIn('path=' + str(path), log)
        self.assertIn('errno={} (ENODATA)'.format(errno.ENODATA), log)
        self.assertIn('location=', log)

    def test_io_retry_exhaustion_and_other_errors(self):
        """Repeated ENODATA reports its origin; unrelated errors are not retried."""
        path = self.root / 'build.log'
        with patch.object(self.agent.stopping, 'wait', return_value=False):
            for code, expected in ((errno.ENODATA, 4), (errno.EACCES, 1)):
                action = unittest.mock.Mock(side_effect=OSError(code, 'failure', str(path)))
                with self.assertRaises(OSError) as caught:
                    self.agent.io_operation('read build diagnostics', path, action)
                self.assertEqual(action.call_count, expected)
                self.assertIn('operation=read build diagnostics', str(caught.exception))
                self.assertIn(str(path), str(caught.exception))

    def test_resource_check_retries_transient_disk_usage_failure(self):
        """A transient ENODATA in the storage probe identifies the affected path."""
        usage = unittest.mock.Mock(free=10**12)
        with patch.object(ta.shutil, 'disk_usage', side_effect=[
                OSError(errno.ENODATA, 'No data available'), usage, usage]) as disk, \
             patch.object(self.agent.stopping, 'wait', return_value=False):
            self.agent.resource_check()
        self.assertEqual(disk.call_count, 3)
        log = (self.agent.home / 'agent.log').read_text()
        self.assertIn('operation=disk usage path=' + str(self.agent.home), log)

    def test_warning_counter_rolls_back_after_partial_read_failure(self):
        """Retrying a partial read does not double-count warning lines."""
        path = self.root / 'build.log'
        path.write_bytes(b'file.cpp:1: warning: first\nfile.cpp:2: warning: second\n')
        counter = ta.WarningCounter()
        original = Path.open
        class FailingStream:
            def __init__(self, stream):
                self.stream = stream
                self.reads = 0
            def __enter__(self):
                return self
            def __exit__(self, *args):
                self.stream.close()
            def seek(self, *args):
                return self.stream.seek(*args)
            def tell(self):
                return self.stream.tell()
            def read(self, size):
                self.reads += 1
                if self.reads == 2:
                    raise OSError(errno.ENODATA, 'No data available')
                return self.stream.read(27)
        def open_file(file, *args, **kwargs):
            return FailingStream(original(file, *args, **kwargs))
        with patch.object(Path, 'open', open_file):
            with self.assertRaises(OSError):
                counter.observe(path)
        self.assertEqual((counter.count, counter.errors, counter.offsets, counter.partial), (0, 0, {}, {}))
        self.assertEqual(counter.observe(path), 2)

    def test_build_status_label(self):
        """Show actual build variants through wrappers and retain future suffixes."""
        cases = [
            (['bash', 'run_inv_test_pl.sh', '--bin', '/repo/bminv_release'],
             'inv_list/bminv_release/inv-runner.log', 'release'),
            (['bash', 'run_inv_test_pl.sh', '--bin', '/repo/bminv_release_avx2'],
             'inv_list/bminv_release_avx2/inv-runner.log', 'release AVX2'),
            (['bash', 'run.sh', '--bin', '/repo/bminv_debug_neon'],
             'inv_list/bminv_debug_neon/inv-runner.log', 'debug NEON'),
            (['bash', 'run_all_pl.sh'], 'stress_release_sse42/runner.log', 'release SSE4.2'),
            (['/repo/perf_release_avx512'], 'perf_release_avx512/perf.log', 'release AVX512'),
            (['bash', 'run.sh'], 'stress64_debug_64/runner.log', 'debug 64-bit'),
            (['bash', 'run.sh', '--bin', '/repo/bminv_release_future.exe'],
             'inv_list/results/inv-runner.log', 'release FUTURE'),
            (['bash', 'build.sh'], 'build-inv_list.log', ''),
        ]
        for argv, path, expected in cases:
            with self.subTest(argv=argv, path=path):
                self.assertEqual(ta.build_status_label(argv, Path(path)), expected)

    def test_jemalloc_detection_and_preload(self):
        """Select a loadable library and preserve caller preloads without mutation."""
        library = self.root / 'libjemalloc.so.2'
        library.touch()
        listing = subprocess.CompletedProcess([], 0, 'libjemalloc.so.2 (libc6) => ' + str(library), '')
        probe = subprocess.CompletedProcess([], 0, '', '')
        with patch.object(ta.platform, 'system', return_value='Linux'), \
                patch.object(ta.shutil, 'which', return_value='/sbin/ldconfig'), \
                patch.object(ta.subprocess, 'run', side_effect=[listing, probe]) as run:
            self.agent.detect_jemalloc()
        self.assertEqual(self.agent.jemalloc, str(library))
        self.assertTrue(run.call_args.kwargs['env']['LD_PRELOAD'].startswith(str(library)))
        original = {'LD_PRELOAD': '/existing.so'}
        self.assertEqual(self.agent.test_environment(original)['LD_PRELOAD'], str(library) + ':/existing.so')
        self.assertEqual(original, {'LD_PRELOAD': '/existing.so'})

    def test_jemalloc_loader_rejection_falls_back(self):
        """Loader warnings count as rejection even if the probe exits successfully."""
        library = self.root / 'libjemalloc.so.2'
        library.touch()
        with patch.object(ta.platform, 'system', return_value='Linux'), \
                patch.object(ta.shutil, 'which', return_value='/sbin/ldconfig'), \
                patch.object(ta.subprocess, 'run', side_effect=[
                    subprocess.CompletedProcess([], 0, 'libjemalloc.so.2 => ' + str(library), ''),
                    subprocess.CompletedProcess([], 0, '', 'wrong ELF class')]):
            self.agent.detect_jemalloc()
        self.assertIsNone(self.agent.jemalloc)

    def test_dispatch_reply_waits_for_busy_audio(self):
        """Dispatch joins the queue and runs after the active announcement."""
        entered = threading.Event()
        release = threading.Event()
        order = []
        def active():
            entered.set()
            release.wait(3)
            order.append('prior')
        previous = threading.Thread(target=active)
        previous.start()
        self.assertTrue(entered.wait(2))
        self.agent.audio_thread = previous
        with patch.object(ta.random, 'uniform', return_value=0), \
             patch.object(self.agent, 'play_sound', side_effect=lambda event, _: order.append(event) or True):
            self.agent.queue_joker_reply(self.agent.audio_epoch, self.agent.audio_phase_generation)
            reply = self.agent.audio_thread
            self.assertIsNot(reply, previous)
            self.assertEqual(order, [])
            release.set()
            reply.join(3)
        self.assertEqual(order, ['prior', 'joker-reply'])

    def test_audio_player_has_buffering_grace_period(self):
        """Short clips allow WSL audio startup and buffering time."""
        self.agent.audio_dir.mkdir()
        self.agent.args.tts = 'off'
        with patch.object(ta.soundtrack, 'render_dispatch', return_value=5), \
             patch.object(ta.shutil, 'which', side_effect=lambda x: '/fake/paplay' if x == 'paplay' else None), \
             patch.object(self.agent, 'command', return_value='') as command:
            self.assertTrue(self.agent.play_sound('dispatch', 1))
        self.assertEqual(command.call_args.kwargs['timeout'], 30)

    def test_audio_player_failure_is_logged_and_retried(self):
        """A transient player error does not disable later announcements."""
        self.agent.audio_dir.mkdir()
        self.agent.args.tts = 'off'
        with patch.object(ta.soundtrack, 'render_dispatch', return_value=1), \
             patch.object(ta.shutil, 'which', side_effect=lambda x: '/fake/paplay' if x == 'paplay' else None), \
             patch.object(self.agent, 'command', side_effect=[ta.CommandFailure('device busy'), '']), \
             patch('builtins.open', side_effect=self._deny_console):
            self.agent.play_sound('dispatch', 1)
            self.assertTrue(self.agent.audio_available)
            self.assertTrue(self.agent.play_sound('dispatch', 1))
        self.assertIn('AUDIO player paplay failed for dispatch: device busy', (self.agent.home / 'agent.log').read_text())

    @staticmethod
    def _deny_console(path, *args, **kwargs):
        import io
        if str(path) == '/dev/console':
            raise PermissionError('no console')
        return io.open(path, *args, **kwargs)

    def test_generated_audio_migration_and_conflict(self):
        """Move legacy files while preserving both copies of conflicting names."""
        old = self.agent.home / 'sound-steampunk-dispatch.wav'
        old.write_bytes(b'old')
        demo = self.agent.home / 'demo-steampunk.wav'
        demo.write_bytes(b'demo')
        conflict = self.agent.home / 'sound-steampunk-start.wav'
        conflict.write_bytes(b'legacy')
        self.agent.audio_dir.mkdir()
        (self.agent.audio_dir / conflict.name).write_bytes(b'existing')
        self.agent.prepare_generated_audio()
        self.assertFalse(old.exists())
        self.assertEqual((self.agent.audio_dir / old.name).read_bytes(), b'old')
        self.assertEqual((self.agent.audio_dir / demo.name).read_bytes(), b'demo')
        self.assertEqual(conflict.read_bytes(), b'legacy')
        self.assertEqual((self.agent.audio_dir / conflict.name).read_bytes(), b'existing')

    def test_generated_audio_directory_failure_falls_back(self):
        """Inaccessible audio directories do not stop the agent."""
        with patch.object(Path, 'mkdir', side_effect=PermissionError('denied')):
            self.agent.prepare_generated_audio()
        self.assertEqual(self.agent.audio_dir, self.agent.home)

    def fixture(self, fail=False, stress64=False):
        """Create build scripts that produce tiny executable jobs; fail selects perf failure."""
        poll = patch.object(self.agent, 'poll_remote')
        poll.start()
        self.addCleanup(poll.stop)
        if not stress64:
            self.agent.args.suppress.add('stress64')
        families = ('perf', 'stress', 'stress64') if stress64 else ('perf', 'stress')
        for family in families:
            directory = self.root / 'tests' / family
            directory.mkdir(parents=True)
            lines = ['#!/bin/bash', 'set -eu', 'cd "$(dirname "$0")"']
            for name in self.agent.builds(family):
                status = 7 if fail and name == 'perf_release' else 0
                lines += ["cat > " + name + " <<'JOB'", '#!/bin/bash',
                          'touch isolated-output', 'exit ' + str(status), 'JOB', 'chmod +x ' + name]
            (directory / 'build_all.sh').write_text('\n'.join(lines) + '\n')
            if family in ('stress', 'stress64'):
                (directory / 'run_all_pl.sh').write_text(
                    '#!/bin/bash\nset -eu\ncd "$(dirname "$0")"\n"$2" -ll\n"$2" -s\n')
            else:
                (directory / 'run_all_pl.sh').write_text(
                    '#!/bin/bash\nset -eu\nshift\n"$1"\n')

        threads = self.root / 'tests' / 'test_threads'
        threads.mkdir()
        lines = ['#!/bin/bash', 'set -eu', 'cd "$(dirname "$0")"']
        for name in self.agent.builds('test_threads'):
            lines += ["cat > " + name + " <<'JOB'", '#!/bin/sh',
                      'test "$1" = -j && test "$2" -gt 0', 'JOB', 'chmod +x ' + name]
        (threads / 'build_all.sh').write_text('\n'.join(lines) + '\n')

        inv = self.root / 'utils' / 'inv_list'
        inv.mkdir(parents=True)
        lines = ['#!/bin/bash', 'set -eu', 'cd "$(dirname "$0")"']
        for name in self.agent.inv_builds():
            lines += ['touch ' + name, 'chmod +x ' + name]
        (inv / 'build_all.sh').write_text('\n'.join(lines) + '\n')

        samples = self.root / 'samples'
        samples.mkdir()
        (samples / 'Makefile').write_text('all:\n\t@true\ntagent-list:\n\t@echo example\n')
        (samples / 'example').mkdir()
        example = samples / 'example' / 'example'
        example.write_text('#!/bin/sh\necho sample-output\ntouch sample-file\n')
        example.chmod(0o755)

    def test_stress_failure_operator_report(self):
        """Expose the failed group, its assertion, and quoted copy paths."""
        work = self.root / 'stress_debug'
        work.mkdir()
        diagnostic = work / 'group logs' / 'svser.log'
        diagnostic.parent.mkdir()
        diagnostic.write_text("Assertion allocator size failed\n")
        runner = work / 'runner.log'
        runner.write_text('START  -svser\nFAIL   -svser (exit 134, 00:00:13)\n'
                          '       Details: ' + str(diagnostic) + '\n')
        report = self.agent.stress_failure_details(runner)
        self.assertIn('Stress variant: stress_debug', report)
        self.assertIn('Failed group: -svser (exit 134', report)
        self.assertIn('Assertion allocator size failed', report)
        self.assertIn("COPY: cp -- '", report)
        self.assertIn('TAgent-stress_debug-svser.log', report)
        diagnostic.unlink()
        self.assertIn('Cannot read diagnostic log', self.agent.stress_failure_details(runner))
        runner.unlink()
        self.assertIn('Cannot read runner log', self.agent.stress_failure_details(runner))

    def test_external_log_storage(self):
        """Create nested storage and diagnose invalid, denied and full locations."""
        destination = self.root / 'external drive' / 'TAgent-logs'
        ta.prepare_log_directory(destination, 0)
        self.assertEqual(list(destination.iterdir()), [])
        with patch('sys.argv', ['tagent', '--log-dir', str(destination)]):
            self.assertEqual(ta.arguments().state_dir, destination)
        with patch.dict(os.environ, {'LOG_DIR': str(destination)}), patch('sys.argv', ['tagent']):
            self.assertEqual(ta.arguments().state_dir, destination)
        file = self.root / 'file'
        file.write_text('not a directory')
        with self.assertRaisesRegex(ta.Failure, 'Cannot create or write log directory'):
            ta.prepare_log_directory(file, 0)
        with patch.object(ta.shutil, 'disk_usage', return_value=type('Usage', (), {'free': 0})()):
            with self.assertRaisesRegex(ta.Failure, 'requires 5.00 GB'):
                ta.prepare_log_directory(destination, 5)
        with patch.object(ta.tempfile, 'TemporaryDirectory', side_effect=PermissionError('denied')):
            with self.assertRaisesRegex(ta.Failure, 'denied'):
                ta.prepare_log_directory(destination, 0)

    def test_inverted_list_build_script_variants_and_legacy_names(self):
        """Exercise the actual script's x86 and ARM matrices with a fake compiler."""
        root = self.root / 'inv-build'
        root.mkdir()
        script = root / 'build_all.sh'
        script.write_bytes((Path(__file__).resolve().parents[2] / 'utils/inv_list/build_all.sh').read_bytes())
        tools = root / 'tools'
        tools.mkdir()
        (tools / 'uname').write_text('#!/bin/sh\ncase "$1" in -s) echo "$MOCK_OS";; -m) echo "$MOCK_ARCH";; esac\n')
        (tools / 'make').write_text('#!/bin/sh\nprintf "%s\n" "$*" > bminv\n')
        for name in ('uname', 'make'):
            (tools / name).chmod(0o755)
        env = dict(os.environ, PATH=str(tools) + os.pathsep + os.environ['PATH'],
                   MOCK_OS='Linux', MOCK_ARCH='x86_64')
        subprocess.run(['bash', str(script), '--avx512'], env=env, check=True,
                       stdout=subprocess.DEVNULL)
        for suffix in ('sse2', 'sse42', 'avx2', 'avx512'):
            for mode in ('debug', 'release'):
                self.assertTrue((root / ('bminv_' + mode + '_' + suffix)).is_file())
            self.assertEqual((root / ('bminv_' + suffix)).read_bytes(),
                             (root / ('bminv_release_' + suffix)).read_bytes())
        self.assertEqual((root / 'bminv_reg').read_bytes(), (root / 'bminv_release').read_bytes())
        env.update(MOCK_OS='Darwin', MOCK_ARCH='arm64')
        subprocess.run(['bash', str(script)], env=env, check=True, stdout=subprocess.DEVNULL)
        self.assertTrue((root / 'bminv_debug_neon').is_file())
        self.assertEqual((root / 'bminv_neon').read_bytes(), (root / 'bminv_release_neon').read_bytes())
        result = subprocess.run(['bash', str(script), '--avx512'], env=env,
                                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.assertNotEqual(result.returncode, 0)

    def test_inverted_list_build_failure_and_matrix(self):
        """Track all variant binaries and stop before tests when the utility fails."""
        self.fixture()
        self.assertEqual(self.agent.inv_builds(), ['bminv_debug', 'bminv_release',
                         'bminv_debug_neon', 'bminv_release_neon'])
        (self.root / 'utils/inv_list/build_all.sh').write_text(
            '#!/bin/bash\necho "inv.cpp:1: warning: sample"\nexit 1\n')
        with self.assertRaises(ta.Failure) as error:
            self.agent.cycle()
        self.assertIn('build-inv_list.log', str(error.exception))
        self.assertEqual(self.agent.build_warnings.count, 1)
        run = next(self.agent.home.glob('*abc123'))
        self.assertIn('sample', (run / 'build-inv_list.log').read_text())
        self.assertFalse(list(run.glob('perf_*/perf.log')))
        self.agent.arm = False
        self.agent.args.avx512 = True
        for suffix in ('sse2', 'sse42', 'avx2', 'avx512'):
            for mode in ('debug', 'release'):
                self.assertIn('bminv_' + mode + '_' + suffix, self.agent.inv_builds())

    def test_samples_failure_and_warnings_stop_cycle(self):
        """Sample diagnostics are counted and a build failure prevents tests."""
        self.fixture()
        (self.root / 'samples' / 'Makefile').write_text(
            'all:\n\t@echo "sample.cpp:3: warning: sample warning"\n\t@false\n')
        with self.assertRaises(ta.Failure) as error:
            self.agent.cycle()
        self.assertIn('build-samples.log', str(error.exception))
        self.assertEqual(self.agent.sample_warnings.count, 1)
        self.assertEqual(self.agent.build_warnings.count, 1)
        run = next(self.agent.home.glob('*abc123'))
        self.assertIn('sample warning', (run / 'build-samples.log').read_text())
        self.assertFalse(list(run.glob('perf_*/perf.log')))

    def test_samples_discovery_isolation_and_xsample_exclusion(self):
        """New Makefile targets run in their own retained working directories."""
        self.fixture()
        samples = self.root / 'samples'
        (samples / 'Makefile').write_text('all:\n\t@true\ntagent-list:\n\t@printf "%s\\n" example newexample xsample01\n')
        new = samples / 'newexample' / 'newexample'
        new.parent.mkdir()
        new.write_text('#!/bin/sh\necho second\ntouch output-file\ntouch "$TMPDIR/temp-file"\n')
        new.chmod(0o755)
        run = self.root / 'run'
        run.mkdir()
        with patch.object(self.agent, 'sound') as sound:
            self.assertTrue(self.agent.test_samples_stage(run, {}))
        self.assertTrue((run / 'samples/example/sample-file').exists())
        self.assertTrue((run / 'samples/newexample/output-file').exists())
        self.assertTrue((run / 'samples/newexample/temp-file').exists())
        self.assertIn('second', (run / 'samples/newexample/sample.log').read_text())
        self.assertFalse((run / 'samples/xsample01').exists())
        self.assertEqual(sound.call_args.args[0], 'samples-announcement')

    def test_samples_signal_stops_cycle_with_exact_log_even_with_update(self):
        """A crashing example is a failure even when a remote update is pending."""
        self.fixture()
        self.agent.args.restart_on_update = False
        bad = self.root / 'samples/example/example'
        bad.write_text('#!/bin/sh\necho crashed\nkill -TERM $$\n')
        self.agent.pending_tip = 'd' * 40
        run = self.root / 'run'
        run.mkdir()
        with self.assertRaises(ta.CommandFailure) as error:
            self.agent.test_samples_stage(run, {})
        self.assertIn('SIGTERM', str(error.exception))
        self.assertIn('samples/example/sample.log', str(error.exception))
        self.assertIn('crashed', (run / 'samples/example/sample.log').read_text())

    def test_samples_nonzero_stops_parallel_sibling(self):
        """The first nonzero exit terminates other samples and retains the failing log."""
        self.fixture()
        samples = self.root / 'samples'
        (samples / 'Makefile').write_text('all:\n\t@true\ntagent-list:\n\t@printf "%s\\n" slow example\n')
        slow = samples / 'slow/slow'
        slow.parent.mkdir()
        slow.write_text('#!/bin/sh\necho running\nsleep 30\ntouch should-not-exist\n')
        slow.chmod(0o755)
        bad = samples / 'example/example'
        bad.write_text('#!/bin/sh\nsleep 1\necho failure details\nexit 7\n')
        run = self.root / 'run'
        run.mkdir()
        with self.assertRaises(ta.CommandFailure) as error:
            self.agent.test_samples_stage(run, {})
        self.assertIn('exit 7', str(error.exception))
        self.assertIn('samples/example/sample.log', str(error.exception))
        self.assertIn('failure details', (run / 'samples/example/sample.log').read_text())
        self.assertTrue((run / 'samples/slow/sample.log').exists())
        self.assertFalse((run / 'samples/slow/should-not-exist').exists())

    def test_samples_pending_update_prevents_launch_when_restart_requested(self):
        """A pending forced restart skips sample processes and requests an update."""
        self.fixture()
        self.agent.args.restart_on_update = True
        self.agent.pending_tip = 'd' * 40
        run = self.root / 'run'
        run.mkdir()
        self.assertEqual(self.agent.test_samples_stage(run, {}), 'updated')
        self.assertFalse((run / 'samples/example/sample-file').exists())

    def test_remote_checked_before_perf_after_build(self):
        """A new tip at the build boundary prevents any perf task from starting."""
        self.fixture()
        self.agent.next_remote_poll = float('inf')
        def check():
            self.assertEqual(self.agent.next_remote_poll, 0)
            self.agent.pending_tip = 'd' * 40
        self.agent.poll_remote.side_effect = check
        self.assertEqual(self.agent.cycle(), 'updated')
        run = next(self.agent.home.glob('*abc123'))
        self.assertFalse(list(run.glob('perf_*/perf.log')))
        self.assertTrue(self.agent.args.force)

    def test_success_and_isolation(self):
        """All expected builds run, including debug perf, with isolated stress files."""
        self.fixture()
        with patch.object(self.agent, 'start_test_sound', wraps=self.agent.start_test_sound) as departure, \
                patch.object(self.agent, 'sound') as sounds:
            self.assertTrue(self.agent.cycle())
            self.assertEqual([call.args[0] for call in departure.call_args_list],
                             ['perf', 'stress'])
            events = [call.args[0] for call in sounds.call_args_list]
            self.assertLess(events.index('compilation-depot-start'), events.index('compilation-depot-end'))
        self.assertEqual(self.agent.next_train_at, float('inf'))
        runs = list(self.agent.home.glob('*abc123'))
        self.assertEqual(len(runs), 1)
        self.assertTrue((runs[0] / 'perf_debug' / 'perf.log').exists())
        self.assertTrue((runs[0] / 'perf_debug_neon' / 'perf.log').exists())
        self.assertEqual(len(list(runs[0].glob('stress_*/job.*/isolated-output'))), 8)
        self.assertTrue((runs[0] / 'manifest.json').exists())

    def test_restart_on_update_interrupts_build_and_preserves_logs(self):
        """An update during a build returns to fetch without treating it as a failure."""
        self.fixture()
        self.agent.args.restart_on_update = True
        self.agent.pending_tip = 'd' * 40
        with patch.object(self.agent, 'command', return_value='skipped-update'):
            self.assertEqual(self.agent.cycle(), 'updated')
        self.assertTrue(list(self.agent.home.glob('*abc123/manifest.json')))
        self.assertFalse((self.agent.home / 'last-test-failure.txt').exists())

    def test_restart_on_update_stops_active_test(self):
        """A running process is terminated after a remote update heartbeat."""
        self.agent.args.restart_on_update = True
        def found_update():
            self.agent.pending_tip = 'd' * 40
        with patch.object(self.agent, 'poll_remote', side_effect=found_update):
            status = self.agent.command(['bash', '-c', 'sleep 30'], self.root / 'perf.log')
        self.assertEqual(status, 'skipped-update')
        self.assertFalse(self.agent.children)

    def test_restart_on_update_skips_new_work(self):
        """No new test or build process starts after a restart is requested."""
        self.agent.args.restart_on_update = True
        self.agent.pending_tip = 'd' * 40
        for name in ('perf.log', 'runner.log', 'build-perf.log'):
            log = self.root / name
            self.assertEqual(self.agent.command(['/definitely/not/a/program'], log), 'skipped-update')

    def test_pedantic_skips_all_debug_execution(self):
        """Pedantic builds debug binaries but executes only release perf and stress."""
        self.fixture(stress64=True)
        self.agent.args.pedantic = True
        calls = []
        original = self.agent.command
        def command(argv, *args, **kwargs):
            if '--order-file' in argv and len(args) and args[0] and args[0].name == 'runner.log':
                calls.append((Path(argv[1]).parent.name, list(argv)))
            return original(argv, *args, **kwargs)
        with patch.object(self.agent, 'command', side_effect=command):
            self.assertTrue(self.agent.cycle())
        names = [name for name, _ in calls]
        self.assertTrue(names)
        self.assertTrue(all('_debug' not in name for name in names))
        self.assertTrue(all('--pedantic' in argv and '--fast' not in argv for _, argv in calls))
        run = next(self.agent.home.glob('*abc123'))
        self.assertFalse(list(run.glob('perf_debug*/perf.log')))
        self.assertFalse(list(run.glob('stress_debug*/runner.log')))
        self.assertFalse((run / 'build-stress64.log').exists())
        self.assertFalse(list(run.glob('stress64_*')))

    def test_gcc_stress_is_fast_and_last_in_normal_cycles(self):
        """GCC goes last in normal mode; pedantic keeps its previous behavior."""
        self.fixture()
        manifest = {'builds': {'stress': ['stress_debug', 'stress_release_gcc',
                                           'stress_release', 'stress_debug_sse2', 'stress_release_avx2']}}
        for mode in ('normal', 'pedantic'):
            self.agent.args.pedantic = mode == 'pedantic'
            run = self.root / ('gcc-' + mode)
            run.mkdir()
            with patch.object(self.agent, 'supported', return_value=True), \
                 patch.object(self.agent, 'command', return_value='') as command, \
                 patch.object(self.agent, 'sound') as sound, \
                 patch.object(self.agent, 'update_waiting', return_value=False):
                self.assertTrue(self.agent.test_stress_stage(run, manifest))
            calls = [(Path(c.args[1]).parent.name, c.args[0]) for c in command.call_args_list]
            names = [name for name, _ in calls]
            gcc = next(argv for name, argv in calls if name == 'stress_release_gcc')
            if mode == 'normal':
                self.assertEqual(names[-1], 'stress_release_gcc')
                self.assertIn('--fast', gcc)
                self.assertNotIn('--pedantic', gcc)
                transition = next(c.kwargs['workers'] for c in sound.call_args_list
                                  if c.args[0] == 'stress-transition' and 'release gcc stress run is next' in c.kwargs['workers'])
                self.assertIn('next run is fast mode', transition)
            else:
                self.assertIn('--pedantic', gcc)
                self.assertNotIn('--fast', gcc)
                self.assertFalse(any('_debug' in name for name in names))

    def test_sse42_release_starts_first_when_selected_and_supported(self):
        """Prioritize SSE4.2 in normal and pedantic modes, preserving fast selection."""
        self.fixture()
        manifest = {'builds': {'stress': ['stress_debug', 'stress_release',
                     'stress_release_sse2', 'stress_release_sse42',
                     'stress_release_avx2', 'stress_debug_sse42', 'stress_release_gcc']}}
        self.agent.arm = False
        for mode, supported in (('normal', True), ('pedantic', True),
                                ('normal', False), ('fast', True)):
            with self.subTest(mode=mode, sse42=supported):
                self.agent.args.fast = mode == 'fast'
                self.agent.args.pedantic = mode == 'pedantic'
                run = self.root / (mode + '-' + str(supported))
                run.mkdir()
                def is_supported(name):
                    return supported or name != 'stress_release_sse42'
                with patch.object(self.agent, 'supported', side_effect=is_supported), \
                     patch.object(self.agent, 'command', return_value='') as command, \
                     patch.object(self.agent, 'sound'), \
                     patch.object(self.agent, 'update_waiting', return_value=False):
                    self.assertTrue(self.agent.test_stress_stage(run, manifest))
                calls = [(Path(call.args[1]).parent.name, call.args[0]) for call in command.call_args_list]
                names = [name for name, _ in calls]
                if mode == 'fast':
                    self.assertEqual(set(names), {'stress_release', 'stress_release_avx2'})
                elif supported:
                    self.assertEqual(names[0], 'stress_release_sse42')
                    self.assertEqual('--pedantic' in calls[0][1], mode == 'pedantic')
                else:
                    self.assertNotIn('stress_release_sse42', names)
                    self.assertEqual(names[0], 'stress_release')
                if mode == 'normal':
                    self.assertEqual(names[-1], 'stress_release_gcc')

    def test_stress_transition_announces_each_success_twice(self):
        """Transitions name actual consecutive runners, repeat, and finish cleanly."""
        self.fixture()
        self.agent.args.no_debug = True
        with patch.object(self.agent, 'sound') as sound:
            self.assertTrue(self.agent.cycle())
        messages = [c.kwargs['workers'] for c in sound.call_args_list if c.args[0] == 'stress-transition']
        self.assertEqual(len(messages), 3)
        self.assertIn('stress run is starting', messages[0])
        self.assertEqual(messages[1].count('stress run completed successfully.'), 2)
        self.assertEqual(messages[1].count('stress run is next.'), 2)
        events = [c.args[0] for c in sound.call_args_list]
        self.assertEqual(events.count('station-manchuria'), 1)
        self.assertEqual(events[events.index('station-manchuria') + 1], 'stress-transition')
        self.assertIn('All stress runs are complete.', messages[-1])
        self.assertEqual(messages[-1].count('stress run completed successfully.'), 2)

    def test_reference_discovery_rejects_partial_copy(self):
        """A manifest alone must not make a partial copy eligible."""
        import csv
        candidate = self.agent.home / 'gov2-reference-fixture'
        candidate.mkdir()
        rows = []
        for dataset in ('sorted', 'unsorted'):
            for level in range(1, 11):
                rows.append({'dataset': 'Gov2.' + dataset, 'compression_level': level,
                             'stream_file': 'gov2.{}.level-{:02d}.bv'.format(dataset, level),
                             'compressed_bytes': 1, 'index_bytes': 1, 'input_bytes': 1})
        with (candidate / 'references.tsv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
        self.assertFalse(ta.inv_reference.inspect_reference(candidate)[0])
        (candidate / 'Gov2Flat').mkdir()
        for dataset in ('sorted', 'unsorted'):
            (candidate / 'Gov2Flat' / ('gov2.' + dataset)).write_bytes(b'x')
        for row in rows:
            file = candidate / row['stream_file']
            file.write_bytes(b'x')
            file.with_suffix('.idx').write_bytes(b'x')
        self.assertTrue(ta.inv_reference.inspect_reference(candidate)[0])
        self.assertFalse(ta.inv_reference.inspect_reference(candidate, full=True)[0])
        (candidate / 'matrix.json').write_text('{}')
        self.assertTrue(ta.inv_reference.inspect_reference(candidate, full=True)[0])
        index = candidate / 'gov2.sorted.level-06.idx'
        index.write_bytes(b'bad')
        missing = candidate / 'gov2.sorted.level-07.idx'
        missing.unlink()
        valid, detail = ta.inv_reference.inspect_reference(candidate, required_levels=(6, 7),
                                                           required_datasets=('sorted',))
        self.assertFalse(valid)
        for expected in ('2 reference problem(s)', 'size mismatch', str(index),
                         'actual 3 bytes', 'expected 1 bytes', 'Gov2.sorted level 6',
                         'index_bytes', str(candidate / 'references.tsv'),
                         'missing file', str(missing), 'Gov2.sorted level 7'):
            self.assertIn(expected, detail)
        self.agent.args.path_to_invref = candidate
        self.agent.args.suppress.discard('inv_list')
        with patch.object(self.agent, 'say') as say, self.assertRaises(ta.Failure):
            self.agent.discover_inv_reference()
        reported = '\n'.join(call.args[0] for call in say.call_args_list)
        self.assertIn('actual 3 bytes', reported)
        self.assertIn('expected 1 bytes', reported)
        self.assertIn(str(index), reported)
        self.agent.args.path_to_invref = None
        self.agent.args.suppress.add('inv_list')
        index.write_bytes(b'x')
        missing.write_bytes(b'x')
        (candidate / 'gov2.sorted.level-01.bv').unlink()
        self.assertTrue(ta.inv_reference.inspect_reference(candidate, required_levels=(6,))[0])
        self.assertTrue(ta.inv_reference.inspect_reference(candidate, required_levels=range(6, 11))[0])
        self.assertFalse(ta.inv_reference.inspect_reference(candidate, full=True, required_levels=range(1, 11))[0])

    def test_xsample05_optional_reference_and_default_reader(self):
        """Optional references skip cleanly; discovered references use the fresh default binary."""
        run = self.root / 'voyage'
        run.mkdir()
        self.assertEqual(self.agent.test_xsample05_stage(run, {}), 'skipped')
        reference = self.agent.home / 'XSAMPLE05-REFERENCES-v1'
        reference.mkdir()
        with self.assertRaisesRegex(ta.CommandFailure, 'Incomplete xsample05'):
            self.agent.test_xsample05_stage(run, {})
        (reference / 'matrix.json').write_text('{}')
        (reference / 'cases').mkdir()
        with patch.object(self.agent, 'command', return_value='') as command, \
             patch.object(self.agent, 'update_waiting', return_value=False):
            self.assertTrue(self.agent.test_xsample05_stage(run, {}))
        argv = command.call_args.args[0]
        self.assertEqual(argv[argv.index('--bin')+1], str(self.root / 'samples/xsample05/xsample05'))
        self.assertEqual(argv[argv.index('-j')+1], str(self.agent.jobs))
        self.assertNotIn('--levels', argv)
        self.assertTrue(command.call_args.kwargs['test_allocator'])
        self.assertTrue(str(run) in argv[argv.index('--out')+1])

    def test_inv_fast_selects_one_best_supported_variant(self):
        """Fast mode uses one supported release binary and the CPU budget."""
        self.agent.args.fast = True
        self.agent.inv_reference = self.root / 'reference'
        self.agent.flags = {'sse2', 'sse4_2', 'avx2'}
        self.agent.arm = False
        self.agent.next_remote_poll = float('inf')
        manifest = {'builds': {'inv_list': self.agent.inv_builds()}}
        with patch.object(self.agent, 'command', return_value='') as command, \
             patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
            self.assertTrue(self.agent.test_inv_stage(self.root, manifest))
        args = command.call_args.args[0]
        self.assertEqual(Path(args[args.index('--bin') + 1]).name, 'bminv_release_avx2')
        self.assertIn('--fast', args)
        self.assertIn('--silent', args)
        self.assertEqual(args[args.index('--threads') + 1], '2')

    def test_reference_cache_fallback_and_selection(self):
        """Reference copy failures retain the original; successful copies are selected."""
        self.agent.args.suppress.discard('inv_list')
        source = self.root / 'reference'
        source.mkdir()
        self.agent.args.path_to_invref = source
        self.agent.args.inv_cache_dir = self.root / 'ssd'
        with patch.object(ta.inv_reference, 'inspect_reference', return_value=(True, 'valid')), \
             patch.object(ta.inv_cache, 'copy_reference', side_effect=OSError('disk full')):
            self.agent.discover_inv_reference()
        self.assertEqual(self.agent.inv_reference, source.resolve())
        self.assertIn('falling back', (self.agent.home / 'agent.log').read_text())
        cached = self.root / 'cached-reference'
        with patch.object(ta.inv_reference, 'inspect_reference', return_value=(True, 'valid')), \
             patch.object(ta.inv_cache, 'copy_reference', return_value=cached):
            self.agent.discover_inv_reference()
        self.assertEqual(self.agent.inv_reference, cached)
        self.agent.args.no_inv_cache = True
        with patch.object(ta.inv_reference, 'inspect_reference', return_value=(True, 'valid')), \
             patch.object(ta.inv_cache, 'copy_reference') as copier:
            self.agent.discover_inv_reference()
        copier.assert_not_called()
        self.assertEqual(self.agent.inv_reference, source.resolve())

    def test_reference_cache_foreman_reports_and_completion(self):
        """Cache reports are rate-limited and queued progress expires on completion."""
        self.agent.args.suppress.discard('inv_list')
        source = self.root / 'reference'
        source.mkdir()
        self.agent.args.path_to_invref = source
        self.agent.args.inv_cache_dir = self.root / 'ssd'
        def copy(source, cache, reserve, report, progress):
            progress('copying', 0, 10 * 1024**3, '')
            progress('verifying', 5 * 1024**3, 10 * 1024**3, 'input')
            progress('ready', 10 * 1024**3, 10 * 1024**3, '')
            return self.root / 'cached'
        generation = self.agent.audio_phase_generation
        with patch.object(ta.inv_reference, 'inspect_reference', return_value=(True, 'valid')), \
             patch.object(ta.inv_cache, 'copy_reference', side_effect=copy), \
             patch.object(self.agent, 'sound') as sound:
            self.agent.discover_inv_reference()
        calls = sound.call_args_list
        self.assertEqual([call.args[0] for call in calls], ['cache-progress', 'cache-complete'])
        self.assertIn('Depot foreman to Dispatch', calls[0].kwargs['workers'])
        self.assertEqual(self.agent.audio_phase_generation, generation + 1)

    def test_inv_pedantic_uses_generic_and_best_supported_simd(self):
        """Pedantic uses two releases even when debug and more SIMD builds exist."""
        self.agent.inv_reference = self.root / 'reference'
        self.agent.args.pedantic = True
        self.agent.args.avx512 = True
        self.agent.arm = False
        self.agent.flags = {'sse2', 'sse4_2', 'avx2', 'avx512f', 'avx512bw', 'avx512dq', 'avx512vl'}
        manifest = {'builds': {'inv_list': self.agent.inv_builds()}}
        with patch.object(self.agent, 'command', return_value='') as command, \
             patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
            self.assertTrue(self.agent.test_inv_stage(self.root, manifest))
        names = [Path(call.args[0][call.args[0].index('--bin') + 1]).name for call in command.call_args_list]
        self.assertEqual(names, ['bminv_release', 'bminv_release_avx512'])
        for call in command.call_args_list:
            self.assertIn('--pedantic', call.args[0])

    def test_inv_reader_settings_are_forwarded_and_logged(self):
        """Both validation modes receive the read budget and selected backend."""
        self.agent.inv_reference = self.root / 'reference'
        self.agent.flags = {'avx2'}
        manifest = {'builds': {'inv_list': ['bminv_release_avx2']}}
        for fast, mmap, budget in ((True, True, 8192), (False, False, 256)):
            self.agent.args.fast = fast
            self.agent.args.inv_read_mmap = mmap
            self.agent.args.inv_read_memory_mib = budget
            run = self.root / ('fast' if fast else 'normal')
            active = []
            def record_command(*args, **kwargs):
                active.append(self.agent.inv_active)
                return ''
            with patch.object(self.agent, 'command', side_effect=record_command) as command, \
                 patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
                self.assertTrue(self.agent.test_inv_stage(run, manifest))
            argv = command.call_args.args[0]
            self.assertTrue(command.call_args.kwargs['test_allocator'])
            self.assertEqual(argv[argv.index('--read-memory-mib') + 1], str(budget))
            self.assertEqual('--read-mmap' in argv, mmap)
            self.assertEqual('--fast' in argv, fast)
            self.assertEqual('--dataset' in argv, not fast)
            if not fast:
                self.assertEqual(argv[argv.index('--dataset') + 1], 'sorted')
            self.assertEqual(argv[argv.index('--start-level') + 1], '6')
            self.assertEqual(active[0][2], 6 if fast else 5)
            self.assertEqual('--levels' in argv, fast)
            if fast:
                self.assertEqual(argv[argv.index('--levels') + 1], '6,8,9')
            self.assertIn('--hash', argv)
            self.assertEqual(argv[argv.index('--hash-cache-dir') + 1], str(self.agent.home / 'inv-hash-cache'))
            self.assertEqual(argv[argv.index('--golden-level') + 1], '6')
            import json
            saved = json.loads((run / 'inv_list/bminv_release_avx2/command.json').read_text())
            self.assertEqual(saved, argv)

    def test_stress64_worker_limit(self):
        """Heavy stress64 groups fit host and cgroup RAM within the CPU budget."""
        self.agent.jobs = 22
        gib = 1024**3
        with patch.object(ta.platform, 'system', return_value='Linux'), \
             patch.object(ta.memory_monitor.MemoryMonitor, 'sample') as sample:
            for available, limit, current, expected in (
                    (23, None, 0, 3), (40, 18, 5, 2), (1, 2, 3, 1), (256, None, 0, 22)):
                sample.return_value = dict(available=available * gib, cgroup_current=current * gib,
                                           cgroup_limit=limit * gib if limit else None)
                self.assertEqual(self.agent.stress64_worker_limit(), expected)

    def test_inv_read_budget_uses_linux_available_ram(self):
        """Automatic sizing respects available RAM, cgroups, caps and explicit overrides."""
        self.agent.args.inv_read_memory_mib = None
        mib = 1024 * 1024
        with patch.object(ta.platform, 'system', return_value='Linux'), \
             patch.object(ta.memory_monitor.MemoryMonitor, 'sample') as sample:
            for memory, expected in (({'available': 4000 * mib}, 2800),
                                     ({'available': 24000 * mib}, 16800),
                                     ({'available': 16000 * mib, 'cgroup_limit': 8000 * mib,
                                       'cgroup_current': 6000 * mib}, 1400)):
                sample.return_value = memory
                self.assertEqual(self.agent.inv_read_budget(), expected)
            sample.side_effect = OSError('unavailable')
            self.assertEqual(self.agent.inv_read_budget(), 512)
            self.agent.args.inv_read_memory_mib = 1024
            self.assertEqual(self.agent.inv_read_budget(), 1024)
        self.agent.args.inv_read_memory_mib = None
        with patch.object(ta.platform, 'system', return_value='Darwin'):
            self.assertEqual(self.agent.inv_read_budget(), 8192)

    def test_station_visits_obey_cooldown_and_report_completed_stage(self):
        """A recent station visit becomes a short, truthful conductor report."""
        self.agent.args.no_sound = False
        self.agent.args.sound_volume = .35
        with patch.object(self.agent, 'sound') as sound, patch.object(ta.time, 'monotonic', return_value=10000):
            self.agent.station_visit('inv_list')
            self.assertEqual(sound.call_args.args[0], 'station-visit')
            self.assertIn('Validation Junction', sound.call_args.kwargs['workers'])
            self.agent.station_visit('perf')
            self.assertEqual(sound.call_args.args[0], 'inv-announcement')
            self.assertIn('Performance Terminal', sound.call_args.kwargs['workers'])
        with patch.object(self.agent, 'sound') as sound, patch.object(ta.time, 'monotonic', return_value=11801):
            self.agent.station_visit('stress', final=True)
            self.assertEqual(sound.call_args.args[0], 'station-visit')
            self.assertIn('All scheduled tests have passed', sound.call_args.kwargs['workers'])

    def test_intermediate_station_respects_timer_and_recent_visits(self):
        """Intermediate visits run only in active tests, rearm, and respect station stops."""
        self.agent.args.no_sound = False
        self.agent.args.sound_volume = .35
        self.agent.test_started_at = 1
        self.agent.next_intermediate_station = 10000
        with patch.object(self.agent, 'sound') as sound, \
                patch.object(ta.random, 'uniform', return_value=3000), \
                patch.object(ta.time, 'monotonic', return_value=9999):
            self.agent.report_intermediate_station()
            sound.assert_not_called()
        with patch.object(self.agent, 'sound') as sound, \
                patch.object(ta.random, 'uniform', return_value=3000), \
                patch.object(ta.time, 'monotonic', return_value=10000):
            self.agent.report_intermediate_station()
            sound.assert_called_once()
            self.assertEqual(sound.call_args.args[0], 'station-intermediate')
            self.assertIn('Testing continues', sound.call_args.kwargs['workers'])
            self.assertEqual(self.agent.next_intermediate_station, 13000)
            self.agent.report_intermediate_station()
            sound.assert_called_once()
        self.agent.next_intermediate_station = 10001
        with patch.object(self.agent, 'sound') as sound, patch.object(ta.time, 'monotonic', return_value=10001):
            self.agent.report_intermediate_station()
            sound.assert_not_called()
        self.agent.test_started_at = None
        with patch.object(self.agent, 'sound') as sound, patch.object(ta.time, 'monotonic', return_value=15000):
            self.agent.report_intermediate_station()
            sound.assert_not_called()

    def test_parallel_workers_schedule_one_intermediate_visit(self):
        """Concurrent test workers share one timer and cannot queue duplicate stations."""
        self.agent.args.no_sound = False
        self.agent.test_started_at = 1
        self.agent.next_intermediate_station = 10
        with patch.object(self.agent, 'sound') as sound, \
                patch.object(ta.time, 'monotonic', return_value=10), \
                patch.object(ta.random, 'uniform', return_value=3000):
            threads = [threading.Thread(target=self.agent.report_intermediate_station) for _ in range(8)]
            for thread in threads:
                thread.start()
            for thread in threads:
                thread.join()
            sound.assert_called_once()

    def test_inv_progress_uses_selected_case_count(self):
        """Progress and speech report the selected fast or normal case total."""
        output = self.root / 'results'
        output.mkdir()
        (output / 'summary.tsv').write_text('dataset\tlevel\tphase\tstatus\nGov2.sorted\t6\tverify\tpassed\n')
        for total in (8, 5, 20):
            self.agent.inv_progress_time = 0
            with patch.object(self.agent, 'say') as say, patch.object(self.agent, 'sound') as sound:
                self.agent.report_inv_progress(output, 'bminv_release', total)
            self.assertIn('1 of {} cases completed'.format(total), say.call_args.args[0])
            self.assertIn('1 of {} cases completed'.format(total), sound.call_args.kwargs['workers'])

    def test_inv_roundtrip_progress_reads_completed_vector_count(self):
        """Only successfully completed vectors appear in the console and TTS update."""
        output = self.root / 'results'
        phase = output / 'case' / 'roundtrip-levels.log'
        phase.parent.mkdir(parents=True)
        phase.write_text('Progress roundtrip completed=12 total=100 elapsed_s=30.2\n'
                         'Progress roundtrip completed=25 total=100 elapsed_s=60.4\n')
        (output / 'summary.tsv').write_text(
            'dataset\tlevel\tphase\tstatus\tlog\n'
            'Gov2.sorted\t1\troundtrip-levels\trunning\tcase/roundtrip-levels.log\n')
        self.agent.inv_progress_time = 0
        with patch.object(self.agent, 'say') as say, patch.object(self.agent, 'sound') as sound:
            self.agent.report_inv_progress(output, 'bminv_release', 20)
        self.assertIn('25 of 100 vectors, 25 percent', say.call_args.args[0])
        self.assertEqual(sound.call_args.args[0], 'inv-progress')
        spoken = sound.call_args.kwargs['workers']
        self.assertNotIn('vectors checked', spoken)
        self.assertIn('25 percent complete', spoken)
        self.assertNotIn('60.4', spoken)
        self.assertNotIn('of 100 vectors', spoken)
        self.assertNotIn('0 percent', spoken)
        self.assertNotIn('1107205', spoken)
        phase.write_text('Progress roundtrip completed=1 total=1000 elapsed_s=60.4\n')
        self.agent.inv_progress_time = 0
        with patch.object(self.agent, 'say'), patch.object(self.agent, 'sound') as sound:
            self.agent.report_inv_progress(output, 'bminv_release', 20)
        self.assertIn('climbing slowly', sound.call_args.kwargs['workers'])
        self.assertNotIn('0 percent', sound.call_args.kwargs['workers'])
        phase.write_text('Progress verify vectors=50 elapsed_s=120.5\n')
        (output / 'summary.tsv').write_text(
            'dataset\tlevel\tphase\tstatus\tlog\tvectors\n'
            'Gov2.sorted\t1\troundtrip-levels\trunning\tcase/roundtrip-levels.log\t100\n')
        self.agent.inv_progress_time = 0
        with patch.object(self.agent, 'say') as say, patch.object(self.agent, 'sound'):
            self.agent.report_inv_progress(output, 'bminv_release', 20)
        self.assertIn('50 of 100 vectors, 50 percent', say.call_args.args[0])

    def test_inv_progress_preview_uses_slower_conductor(self):
        """Progress uses the conductor voice at the slower radio pacing."""
        with patch.object(self.agent, 'synthesize_announcement', return_value=None) as speech:
            self.agent.play_sound('inv-progress', 'Conductor to Dispatch. Sorted round trip. 839 vectors checked.')
        self.assertTrue(speech.call_args.kwargs['conductor'])
        self.assertEqual(speech.call_args.kwargs['length_scale'], 1.18)

    def test_jemalloc_inherits_through_test_process_tree(self):
        """Test runners and their child binaries inherit jemalloc and existing preloads."""
        self.agent.jemalloc = '/synthetic/libjemalloc.so.2'
        log = self.root / 'preload.log'
        child_code = "import os; print(os.environ.get('LD_PRELOAD'))"
        code = ('import os, subprocess, sys; '
                'print(os.environ.get("LD_PRELOAD"), flush=True); '
                'subprocess.run([sys.executable, "-c", ' + repr(child_code) + '], check=True)')
        with patch.dict(os.environ, {'LD_PRELOAD': '/synthetic/existing.so'}):
            self.agent.command([sys.executable, '-c', code], log, test_allocator=True)
        lines = log.read_text().splitlines()
        expected = '/synthetic/libjemalloc.so.2:/synthetic/existing.so'
        self.assertEqual(sum(line == expected for line in lines), 2)

    def test_inv_allocator_enabled_for_pedantic_releases(self):
        """Pedantic scalar and SIMD inv_list variants receive allocator setup."""
        self.agent.inv_reference = self.root / 'reference'
        self.agent.args.pedantic = True
        self.agent.flags = {'avx2'}
        manifest = {'builds': {'inv_list': ['bminv_release', 'bminv_debug', 'bminv_release_avx2', 'bminv_debug_avx2']}}
        with patch.object(self.agent, 'command', return_value='') as command, \
             patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
            self.assertTrue(self.agent.test_inv_stage(self.root, manifest))
        self.assertEqual(len(command.call_args_list), 2)
        self.assertTrue(all(call.kwargs.get('test_allocator') is True for call in command.call_args_list))
        self.assertEqual([Path(call.args[0][call.args[0].index('--bin') + 1]).name
                          for call in command.call_args_list], ['bminv_release', 'bminv_release_avx2'])
        for call in command.call_args_list:
            argv = call.args[0]
            self.assertIn('--pedantic', argv)
            self.assertIn('--hash', argv)
            self.assertNotIn('--fast', argv)
            self.assertEqual(argv[argv.index('--start-level') + 1], '1')

    def test_thread_variants_are_serial_and_stop_on_failure(self):
        """Run supported SIMD in order and announce only successfully completed variants."""
        self.agent.arm = False
        self.agent.flags = {'sse2', 'sse4_2', 'avx2'}
        self.agent.args.avx512 = True
        binary_dir = self.root / 'tests/test_threads'
        binary_dir.mkdir(parents=True)
        variants = self.agent.builds('test_threads')
        for name in variants:
            binary = binary_dir / name
            binary.write_text('#!/bin/sh\nprintf "%s %s\\n" "$1" "$2"\nexit ' +
                              ('7' if name == 'ptest_release_sse42' else '0') + '\n')
            binary.chmod(0o755)
        run = self.root / 'thread-run'
        self.agent.journal_parent = self.agent.journal.start('test_threads')
        with patch.object(self.agent, 'update_waiting', return_value=False), \
             patch.object(self.agent, 'sound') as sound, \
             self.assertRaisesRegex(ta.CommandFailure, 'exit 7.*ptest_release_sse42'):
            self.agent.test_threads_stage(run, {'builds': {'test_threads': variants}})
        self.assertEqual(sorted(path.parent.name for path in run.glob('test_threads/*/ptest.log')),
                         ['ptest_release', 'ptest_release_sse2', 'ptest_release_sse42'])
        self.assertIn('-j ' + str(self.agent.jobs), (run / 'test_threads/ptest_release/ptest.log').read_text())
        announcements = [call.kwargs['workers'] for call in sound.call_args_list
                         if call.args[0] == 'parallel-test-announcement']
        self.assertEqual(len(announcements), 3)
        self.assertTrue(all(message.startswith('Dispatch to BitMagic.') for message in announcements))
        self.assertIn('Parallel Test Station', announcements[0])
        self.assertIn('S S E two', announcements[2])

    def test_bvl1a_replay_options(self):
        """A positive count selects the standalone workload and excludes reduced coverage."""
        with patch.object(sys, 'argv', ['tagent', '--repeat-bvl1a', '12']):
            self.assertEqual(ta.arguments().repeat_bvl1a, 12)
        for options in ([], ['0'], ['-1'], ['4294967296'], ['2', '--fast'],
                        ['2', '--pedantic'], ['2', '--suppress', 'stress64']):
            with self.subTest(options=options), patch.object(sys, 'stderr', io.StringIO()), \
                 patch.object(sys, 'argv', ['tagent', '--repeat-bvl1a', *options]):
                with self.assertRaises(SystemExit):
                    ta.arguments()

    def test_bvl1a_replay(self):
        """Build just SSE4.2, isolate captures and leave the normal cycle untouched."""
        agent = self.agent
        agent.arm = False
        agent.flags = {'sse4_2'}
        agent.args.repeat_bvl1a = 3
        directory = self.root / 'tests' / 'stress64'
        directory.mkdir(parents=True)
        state = agent.home / 'success.json'
        state.write_text('original')
        # A synthetic executable exercises actual subprocess handling and cwd.
        (directory / 'Makefile').write_text(
            'all:\n'
            '\ttest "$(BMOPTFLAGS)" = "-DBMSSE42OPT"\n'
            '\tcp replay.sh "$(DESTINATION)"\n'
            '\tchmod +x "$(DESTINATION)"\n')
        script = directory / 'replay.sh'
        script.write_text('#!/bin/sh\necho "$@"\n')
        with patch.object(agent, 'validate'), patch.object(agent, 'git', return_value='abc123'), \
             patch.object(agent, 'fetch', side_effect=AssertionError), \
             patch.object(agent, 'discover_inv_reference', side_effect=AssertionError), \
             patch.object(agent, 'test_environment', wraps=agent.test_environment) as allocator:
            self.assertEqual(agent.run(), 0)
            allocator.assert_called_once()
            first = agent.active_run
            self.assertEqual((first / 'bvl1a.log').read_text().strip(), '--repeat-bvl1a 3 -silent')
            self.assertTrue((first / 'stress64_release_sse42').is_file())
            script.write_text('#!/bin/sh\nmkdir assignment-failure\nexit 134\n')
            with self.assertRaisesRegex(ta.CommandFailure, 'exit 134'):
                agent.run()
            self.assertNotEqual(first, agent.active_run)
            self.assertTrue((agent.active_run / 'assignment-failure').is_dir())
            self.assertIn('FAILED', (agent.active_run / 'travel-journal.txt').read_text())
        self.assertEqual(state.read_text(), 'original')
        self.assertFalse((agent.home / 'active-cycle.json').exists())
        self.assertFalse((agent.home / 'stress64-order.tsv').exists())

    def test_stress_allocator_enabled_in_all_modes(self):
        """Every scheduled release/debug stress runner receives allocator setup."""
        self.fixture()
        manifest = {'builds': {'stress': ['stress_release', 'stress_release_neon',
                                           'stress_debug', 'stress_debug_neon']}}
        for mode in ('fast', 'normal', 'pedantic'):
            self.agent.args.fast = mode == 'fast'
            self.agent.args.pedantic = mode == 'pedantic'
            run = self.root / ('stress-' + mode)
            run.mkdir()
            with patch.object(self.agent, 'command', return_value='') as command, \
                 patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
                self.assertTrue(self.agent.test_stress_stage(run, manifest))
            self.assertTrue(command.call_args_list)
            self.assertTrue(all(call.kwargs.get('test_allocator') is True
                                for call in command.call_args_list))
            names = [Path(call.args[1]).parent.name for call in command.call_args_list]
            if mode in ('fast', 'pedantic'):
                self.assertEqual(names, ['stress_release', 'stress_release_neon'])
            else:
                self.assertEqual(names, ['stress_release', 'stress_release_neon',
                                         'stress_debug', 'stress_debug_neon'])

    def test_normal_x86_only_generic_and_sse42_debug_stress(self):
        """Schedule only generic and SSE4.2 debug in fast mode, after releases."""
        self.fixture()
        self.agent.arm = False
        names = ['stress_debug', 'stress_debug_sse2', 'stress_debug_sse42',
                 'stress_debug_avx2', 'stress_release', 'stress_release_sse42']
        run = self.root / 'x86-stress'
        run.mkdir()
        with patch.object(self.agent, 'supported', return_value=True), \
             patch.object(self.agent, 'command', return_value='') as command, \
             patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
            self.assertTrue(self.agent.test_stress_stage(run, {'builds': {'stress': names}}))
        calls = [(Path(c.args[1]).parent.name, c.args[0]) for c in command.call_args_list]
        self.assertEqual([name for name, _ in calls], ['stress_release_sse42', 'stress_release',
                                                       'stress_debug', 'stress_debug_sse42'])
        self.assertTrue(all('--fast' in argv and '--pedantic' not in argv
                            for name, argv in calls if '_debug' in name))

    def test_normal_debug_selection_respects_no_debug_and_cpu_support(self):
        """Never substitute another SIMD when SSE4.2 is unavailable or debug is disabled."""
        self.fixture()
        self.agent.arm = False
        manifest = {'builds': {'stress': ['stress_release', 'stress_debug',
                                          'stress_debug_sse2', 'stress_debug_sse42', 'stress_debug_avx2']}}
        for no_debug, unsupported, expected in ((False, True, ['stress_debug']),
                                                 (True, False, [])):
            self.agent.args.no_debug = no_debug
            run = self.root / ('no-debug-' + str(no_debug))
            run.mkdir()
            with patch.object(self.agent, 'supported', side_effect=lambda name: not (unsupported and name.endswith('sse42'))), \
                 patch.object(self.agent, 'command', return_value='') as command, \
                 patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
                self.assertTrue(self.agent.test_stress_stage(run, manifest))
            names = [Path(call.args[1]).parent.name for call in command.call_args_list]
            self.assertEqual([name for name in names if '_debug' in name], expected)

    def test_inv_reader_cli_validation(self):
        """Reader defaults, overrides and invalid budgets are resolved at startup."""
        with patch.dict(os.environ, {'INV_READ_MEMORY_MIB': '8192', 'INV_READ_MMAP': 'yes'}):
            with patch.object(sys, 'argv', ['tagent']):
                args = ta.arguments()
                self.assertEqual(args.inv_read_memory_mib, 8192)
                self.assertEqual(args.inv_read_mmap, os.name == 'posix')
            with patch.object(sys, 'argv', ['tagent', '--read-memory-mib', '1024', '--no-read-mmap']):
                args = ta.arguments()
                self.assertEqual(args.inv_read_memory_mib, 1024)
                self.assertFalse(args.inv_read_mmap)
            with patch.object(sys, 'argv', ['tagent', '--read-memory-mib', '16384']):
                self.assertEqual(ta.arguments().inv_read_memory_mib, 16384)
            for budget in ('0', str(sys.maxsize), '1.5'):
                with self.subTest(budget=budget), patch.object(sys, 'argv', ['tagent', '--read-memory-mib', budget]):
                    with self.assertRaises(SystemExit):
                        ta.arguments()

    def test_suppress_options_combine(self):
        with patch.object(sys, 'argv', ['tagent', '--suppress', 'perf,inv_list', '--suppress', 'stress']):
            self.assertEqual(ta.arguments().suppress, {'perf', 'inv_list', 'stress'})

    def test_no_debug_skips_execution_but_keeps_builds(self):
        """Pedantic release runs remain enabled while debug binaries are built."""
        self.fixture()
        self.agent.args.no_debug = True
        self.agent.args.pedantic = True
        self.assertTrue(self.agent.cycle())
        run = next(self.agent.home.glob('*abc123'))
        self.assertTrue((self.root / 'tests/perf/perf_debug').exists())
        self.assertTrue((self.root / 'tests/stress/stress_debug').exists())
        self.assertFalse((run / 'perf_debug').exists())
        self.assertFalse((run / 'stress_debug').exists())
        self.assertTrue((run / 'perf_release/perf.log').exists())
        self.assertTrue((run / 'stress_release/runner.log').exists())

    def test_fast_and_pedantic_are_rejected(self):
        """Conflicting workload modes fail before an agent starts."""
        with patch.object(sys, 'argv', ['tagent', '--fast', '--pedantic']):
            with self.assertRaises(SystemExit) as error:
                ta.arguments()
        self.assertEqual(error.exception.code, 2)

    def test_fast_applies_to_all_stress(self):
        """Express tests use fast mode; normal release tests reuse the builds."""
        self.fixture()
        self.agent.args.fast = True
        calls = []
        original = self.agent.command
        def command(argv, *args, **kwargs):
            calls.append((list(argv), args[0] if args else None))
            return original(argv, *args, **kwargs)
        with patch.object(self.agent, 'command', side_effect=command):
            self.assertTrue(self.agent.cycle())
        stress = [(argv, log) for argv, log in calls if log and log.name == 'runner.log']
        self.assertTrue(stress)
        fast_stress = [log.parent.name for _, log in stress if 'normal' not in log.parts]
        self.assertEqual(fast_stress, ['stress_release', 'stress_release_neon'])
        for argv, log in stress:
            normal = 'normal' in log.parts
            debug = '_debug' in log.parent.name
            self.assertEqual('--fast' in argv, not normal or debug)
            self.assertNotIn('--pedantic', argv)
        perf_runs = [(argv, log) for argv, log in calls if log and log.name == 'perf.log' and '_release' in log.parent.name]
        self.assertTrue(perf_runs)
        fast_perf = {log.parent.name for _, log in perf_runs if 'normal' not in log.parts}
        self.assertEqual(fast_perf, {'perf_release', 'perf_release_neon'})
        for argv, log in perf_runs:
            self.assertEqual('--fast' in argv, 'normal' not in log.parts)
        perf_builds = [argv for argv, _ in calls if len(argv) > 1 and str(argv[1]).endswith('/perf/build_all.sh')]
        self.assertEqual(len(perf_builds), 1)
        self.assertNotIn('--pedantic', perf_builds[0])
        self.assertNotIn('--fast', perf_builds[0])

    def test_fast_perf_runs_all_supported_releases(self):
        """Express perf schedules every supported release within its worker pool."""
        self.agent.args.fast = True
        self.agent.arm = False
        self.agent.flags = {'sse2', 'sse4_2', 'avx2'}
        self.agent.jobs = 2
        perf_dir = self.root / 'tests/perf'
        perf_dir.mkdir(parents=True)
        (perf_dir / 'run_all_pl.sh').write_text('#!/bin/bash\n')
        manifest = {'builds': {'perf': ['perf_debug', 'perf_release', 'perf_release_sse2',
                    'perf_release_sse42', 'perf_release_avx2', 'perf_release_avx512',
                    'perf_release_64', 'perf_debug_avx2']}}
        with patch.object(self.agent, 'command', return_value='') as command, \
             patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
            self.assertTrue(self.agent.test_perf_stage(self.root, manifest))
        calls = command.call_args_list
        names = {Path(call.args[0][call.args[0].index('--binary') + 1]).name for call in calls}
        self.assertEqual(names, {'perf_release', 'perf_release_sse2', 'perf_release_sse42',
                                 'perf_release_avx2', 'perf_release_64'})
        self.assertTrue(all('--fast' in call.args[0] for call in calls))
        self.assertTrue(all(call.args[0].count('--exclude-group') == 2 and
                            'mmap-global-rest' in call.args[0] and 'mmap-tail' in call.args[0]
                            for call in calls))
        self.assertTrue(all(call.kwargs['test_allocator'] for call in calls))
        self.assertEqual(set(self.agent.perf_completed), names)

    def test_grouped_perf_budget_and_progress(self):
        """Each sequential variant respects its perf cap and progress aggregates."""
        perf_dir = self.root / 'tests/perf'
        perf_dir.mkdir(parents=True)
        (perf_dir / 'run_all_pl.sh').write_text('#!/bin/bash\n')
        self.agent.jobs = 8
        names = ['perf_release', 'perf_release_sse2', 'perf_release_sse42']
        with patch.object(self.agent, 'supported', return_value=True), \
             patch.object(self.agent, 'command', return_value='') as command, \
             patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
            self.assertTrue(self.agent.test_perf_stage(self.root, {'builds': {'perf': names}}))
        jobs = [int(c.args[0][c.args[0].index('--jobs') + 1]) for c in command.call_args_list]
        self.assertEqual(jobs, [8, 8, 8])
        self.assertTrue(all(c.args[0].count('--exclude-group') == 2 for c in command.call_args_list))
        group_dir = self.root / 'perf_release/perf-groups/run.fixture'
        group_dir.mkdir(parents=True)
        (group_dir / 'a.log').write_text('header\nfirst; 1 sec\nTOTAL; 1 sec\n')
        (group_dir / 'b.log').write_text('second; 2 ms\npartial; 3 sec')
        self.assertEqual(ta.perf_log_progress(self.root / 'perf_release/perf.log')[0], 2)

    def test_perf_cache_scratch_cleanup_on_success_and_failure(self):
        """Scratch resides in the chosen cache and is removed even on failure."""
        perf_dir = self.root / 'tests/perf'
        perf_dir.mkdir(parents=True)
        (perf_dir / 'run_all_pl.sh').write_text('#!/bin/bash\n')
        cache = self.root / 'cache'
        cache.mkdir()
        scratch_paths = []
        def execute(argv, *args, **kwargs):
            scratch = Path(argv[argv.index('--work-dir') + 1])
            scratch_paths.append(scratch)
            self.assertTrue(scratch.is_dir())
            (scratch / 'temporary').write_text('fixture')
            if len(scratch_paths) == 2:
                raise ta.CommandFailure('fixture failure')
            return ''
        names = ['perf_release', 'perf_release_sse2']
        with patch.object(self.agent, 'perf_work_root', return_value=cache), \
             patch.object(self.agent, 'supported', return_value=True), \
             patch.object(self.agent, 'command', side_effect=execute), \
             patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=False):
            with self.assertRaises(ta.CommandFailure):
                self.agent.test_perf_stage(self.root, {'builds': {'perf': names}})
        self.assertEqual(len(scratch_paths), 2)
        self.assertTrue(all(not path.exists() for path in scratch_paths))

    def test_perf_work_root_rejects_insufficient_space(self):
        """An unusable cache falls back without creating a work directory."""
        cache = self.root / 'cache'
        cache.mkdir()
        with patch.object(ta.shutil, 'disk_usage', return_value=unittest.mock.Mock(free=0)):
            self.assertIsNone(self.agent.perf_work_root(cache))
        self.assertFalse((cache / 'perf-work').exists())

    def test_perf_runner_separates_group_work_from_logs(self):
        """The runner executes a group in scratch while keeping its log on the log root."""
        runner = self.root / 'run_all_pl.sh'
        shutil.copy2(Path(__file__).resolve().parents[1] / 'perf/run_all_pl.sh', runner)
        binary = self.root / 'binary'
        binary.write_text('#!/bin/bash\nif [ "$1" = --list-groups ]; then echo fixture; exit; fi\npwd; touch data\n')
        binary.chmod(0o755)
        logs, work = self.root / 'logs', self.root / 'work'
        result = subprocess.run(['bash', str(runner), '--binary', str(binary), '--fast',
                                 '--log-dir', str(logs), '--work-dir', str(work)],
                                capture_output=True, text=True, timeout=15)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue((work / 'fixture/data').exists())
        group_log = next(logs.glob('run.*/fixture.log'))
        self.assertIn(str(work / 'fixture'), group_log.read_text())

    def test_perf_runner_excludes_only_requested_groups(self):
        """TAgent exclusions keep one mmap group and retain other discovered groups."""
        runner = self.root / 'run_all_pl.sh'
        shutil.copy2(Path(__file__).resolve().parents[1] / 'perf/run_all_pl.sh', runner)
        binary = self.root / 'binary'
        binary.write_text('#!/bin/bash\nif [ "$1" = --list-groups ]; then '
                          'printf "mmap-global-1\\nmmap-global-rest\\nmmap-tail\\nnew-group\\n"; fi\n')
        binary.chmod(0o755)
        for name, excluded, expected in (('default', [], 4), ('tagent',
                ['--exclude-group', 'mmap-global-rest', '--exclude-group', 'mmap-tail'], 2)):
            logs = self.root / name
            result = subprocess.run(['bash', str(runner), '--binary', str(binary), '--fast',
                                     '--log-dir', str(logs), *excluded],
                                    capture_output=True, text=True, timeout=15)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            group_logs = {p.stem for p in logs.glob('run.*/*.log')}
            self.assertEqual(len(group_logs), expected)
            self.assertIn('mmap-global-1', group_logs)
            self.assertIn('new-group', group_logs)
            if excluded:
                self.assertTrue(group_logs.isdisjoint({'mmap-global-rest', 'mmap-tail'}))

    def test_perf_sequential_failure_and_worker_limit(self):
        """A failed variant prevents later launches; perf workers fit both limits."""
        perf_dir = self.root / 'tests/perf'
        perf_dir.mkdir(parents=True)
        (perf_dir / 'run_all_pl.sh').write_text('#!/bin/bash\n')
        self.agent.jobs = 2
        self.agent.args.perf_jobs = 4
        names = ['perf_release', 'perf_release_sse2']
        with patch.object(self.agent, 'supported', return_value=True), \
             patch.object(self.agent, 'command', side_effect=ta.CommandFailure('injected failure')) as command, \
             patch.object(self.agent, 'sound'):
            with self.assertRaises(ta.CommandFailure):
                self.agent.test_perf_stage(self.root, {'builds': {'perf': names}})
        self.assertEqual(command.call_count, 1)
        argv = command.call_args.args[0]
        self.assertEqual(argv[argv.index('--jobs') + 1], '2')
        self.assertFalse((self.root / names[1]).exists())

    def test_perf_jobs_cli(self):
        """Perf concurrency defaults to the CPU budget and accepts an explicit cap."""
        for value, expected in [('0', 0), ('3', 3)]:
            with patch.object(sys, 'argv', ['tagent', '--perf-jobs', value]):
                self.assertEqual(ta.arguments().perf_jobs, expected)
        with patch.object(sys, 'argv', ['tagent', '--perf-jobs', '-1']), \
             patch('sys.stderr', new_callable=io.StringIO):
            with self.assertRaises(SystemExit):
                ta.arguments()

    def test_perf_update_stops_before_next_variant(self):
        """An update observed at a variant boundary prevents the next launch."""
        perf_dir = self.root / 'tests/perf'
        perf_dir.mkdir(parents=True)
        (perf_dir / 'run_all_pl.sh').write_text('#!/bin/bash\n')
        names = ['perf_release', 'perf_release_sse2']
        with patch.object(self.agent, 'supported', return_value=True), \
             patch.object(self.agent, 'command', return_value='') as command, \
             patch.object(self.agent, 'sound'), patch.object(self.agent, 'update_waiting', return_value=True):
            self.assertEqual(self.agent.test_perf_stage(self.root, {'builds': {'perf': names}}), 'updated')
        self.assertEqual(command.call_count, 1)
        self.assertFalse((self.root / names[1]).exists())

    def test_perf_runner_stops_siblings_and_records_first_failure(self):
        """One failed perf group cancels siblings and retains the precise group log."""
        directory = self.root / 'perf-runner'
        directory.mkdir()
        runner = directory / 'run_all_pl.sh'
        shutil.copy2(Path(__file__).resolve().parents[1] / 'perf/run_all_pl.sh', runner)
        binary = directory / 'binary'
        binary.write_text('#!/bin/bash\nif [ "$1" = --list-groups ]; then printf "a-fail\\nb-slow\\n"; exit; fi\n'
                          'if [ "$2" = a-fail ]; then sleep 1; exit 17; fi\nsleep 30\n')
        binary.chmod(0o755)
        started = time.monotonic()
        result = subprocess.run(['bash', str(runner), '--binary', './binary', '--jobs', '2', '--fail-fast'],
                                cwd=directory, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=10)
        self.assertNotEqual(result.returncode, 0)
        self.assertLess(time.monotonic() - started, 10)
        self.assertIn('a-fail exit 17 log ', (directory / 'first-failure.txt').read_text())

    def test_group_failure_reaches_agent_with_variant_and_log(self):
        """A perf group failure terminates the stage and includes its diagnostic log."""
        perf_dir = self.root / 'tests/perf'
        perf_dir.mkdir(parents=True)
        shutil.copy2(Path(__file__).resolve().parents[1] / 'perf/run_all_pl.sh', perf_dir / 'run_all_pl.sh')
        binary = perf_dir / 'perf_release'
        binary.write_text('#!/bin/bash\nif [ "$1" = --list-groups ]; then printf "a-fail\\nb-slow\\n"; exit; fi\n'
                          'if [ "$2" = a-fail ]; then echo "injected error"; sleep 1; exit 17; fi\nsleep 30\n')
        binary.chmod(0o755)
        self.agent.jobs = 2
        with patch.object(self.agent, 'sound'), patch.object(self.agent, 'supported', return_value=True):
            with self.assertRaises(ta.CommandFailure) as caught:
                self.agent.test_perf_stage(self.root, {'builds': {'perf': ['perf_release']}})
        message = str(caught.exception)
        self.assertIn('Perf variant: perf_release', message)
        self.assertIn('a-fail exit 17', message)
        self.assertIn('a-fail.log', message)
        self.assertIn('injected error', message)

    def test_fast_variants_by_platform(self):
        """Fast selects baseline and supported SIMD, never debug or AVX-512."""
        names = ['perf_release', 'perf_debug', 'perf_release_neon',
                 'perf_release_sse2', 'perf_release_avx2', 'perf_release_avx512']
        self.agent.arm = True
        self.assertEqual(self.agent.fast_test_variants('perf', names),
                         ['perf_release', 'perf_release_neon'])
        self.agent.arm = False
        self.agent.flags = {'avx2', 'sse2', 'avx512f', 'avx512bw', 'avx512dq', 'avx512vl'}
        self.assertEqual(self.agent.fast_test_variants('perf', names),
                         ['perf_release', 'perf_release_avx2'])
        self.agent.flags = {'sse2'}
        self.assertEqual(self.agent.fast_test_variants('perf', names), ['perf_release'])
        with self.assertRaises(ta.Failure):
            self.agent.fast_test_variants('perf', ['perf_release_avx2'])

    def test_perf_debug_is_always_fast(self):
        """Regular runs use fast for every debug perf binary but not release."""
        self.fixture()
        calls = []
        original = self.agent.command
        def command(argv, *args, **kwargs):
            log = args[0] if args else kwargs.get('log')
            if log and log.name == 'perf.log':
                calls.append(list(argv))
            return original(argv, *args, **kwargs)
        with patch.object(self.agent, 'command', side_effect=command):
            self.assertTrue(self.agent.cycle())
        debug = [argv for argv in calls if '_debug' in Path(argv[argv.index('--binary') + 1]).name]
        release = [argv for argv in calls if '_release' in Path(argv[argv.index('--binary') + 1]).name]
        self.assertEqual(len(debug), 2)
        self.assertEqual(len(release), 2)
        self.assertTrue(all('--fast' in argv for argv in debug))
        self.assertTrue(all('--fast' not in argv for argv in release))

    def test_stress_variants_share_history_path_across_cycles(self):
        """Every isolated stress run receives the same persistent history path."""
        self.fixture()
        calls = []
        original = self.agent.command
        def command(argv, *args, **kwargs):
            if '--order-file' in argv and len(args) and args[0] and args[0].name == 'runner.log':
                calls.append(argv[argv.index('--order-file') + 1])
            return original(argv, *args, **kwargs)
        with patch.object(self.agent, 'command', side_effect=command):
            self.assertTrue(self.agent.cycle())
            self.assertTrue(self.agent.cycle())
        self.assertEqual(len(calls), 2 * len(self.agent.builds('stress')))
        self.assertEqual(set(calls), {str(self.agent.home / 'stress-order.tsv')})

    def test_stress_runner_reuses_explicit_history(self):
        """The real runner honors shared history in a separate script directory."""
        runner = Path(__file__).resolve().parents[1] / 'stress' / 'run_all_pl.sh'
        binary = self.root / 'worker.sh'
        binary.write_text('#!/bin/bash\nif [ "$1" = -s ]; then sleep 2; fi\nexit 0\n')
        binary.chmod(0o755)
        history = self.root / 'shared' / 'order.tsv'
        history.parent.mkdir()
        for index, expected in enumerate((['-ll', '-s'], ['-s', '-ll'])):
            isolated = self.root / ('isolated' + str(index))
            isolated.mkdir()
            copy = isolated / 'run_all_pl.sh'
            copy.write_bytes(runner.read_bytes())
            result = subprocess.run(['bash', str(copy), '--binary', str(binary), '--jobs', '1',
                                     '--order-file', str(history), '-ll', '-s'],
                                    text=True, capture_output=True, timeout=20)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            starts = [line for line in result.stdout.splitlines() if line.startswith('START  ')]
            self.assertEqual([line.split()[1] for line in starts], expected)
            self.assertFalse((isolated / 'logs/parallel/order.tsv').exists())
        self.assertIn('-s ', history.read_text())
        self.assertIn('-ll ', history.read_text())

    @unittest.skipUnless(os.environ.get("TAGENT_FAULT_SIGNALS") == "1", "opt-in signal faults can show OS crash dialogs")
    def test_fault_signals_stop_siblings(self):
        """Silent crashes preserve the signal and terminate a sibling job."""
        import signal
        for sig in (signal.SIGSEGV, signal.SIGFPE, signal.SIGABRT):
            with self.subTest(signal=sig):
                self.agent.stopping.clear()
                if hasattr(self.agent, 'first_workload_failure'):
                    del self.agent.first_workload_failure
                marker = self.root / ('survivor-' + str(sig))
                def sibling():
                    try:
                        self.agent.command(['bash', '-c', 'sleep 8; touch "$1"', 'worker', str(marker)],
                                           self.root / 'sibling.log')
                    except ta.Failure:
                        pass
                thread = threading.Thread(target=sibling)
                thread.start()
                time.sleep(.1)
                log = self.root / ('fault-' + str(sig) + '.log')
                with self.assertRaisesRegex(ta.CommandFailure, signal.Signals(sig).name):
                    self.agent.command([sys.executable, '-c',
                        'import os,resource; resource.setrlimit(resource.RLIMIT_CORE,(0,0)); os.kill(os.getpid(), ' + str(sig) + ')'], log)
                thread.join(timeout=6)
                self.assertFalse(thread.is_alive())
                self.assertFalse(marker.exists())
                self.assertEqual(log.read_text(), '')

    def test_main_exits_for_failure_with_pending_update(self):
        """A pending commit never turns a fatal workload result into a restart."""
        self.agent.pending_tip = 'new'
        with patch.object(sys, 'argv', ['tagent']), \
             patch.object(ta, 'Agent', return_value=self.agent), \
             patch.object(self.agent, 'run', side_effect=ta.CommandFailure('perf_release SIGFPE log /tmp/perf.log')):
            self.assertEqual(ta.main(), 1)
        self.assertIn('SIGFPE', (self.agent.home / 'agent.log').read_text())

    def test_stress_fail_fast_kills_unresponsive_sibling(self):
        """The standalone stress runner stops a TERM-ignoring sibling after exit 17."""
        import shutil
        runner = self.root / 'run_all_pl.sh'
        shutil.copy2(Path(__file__).resolve().parents[1] / 'stress/run_all_pl.sh', runner)
        worker = self.root / 'worker'
        worker.write_text('#!' + sys.executable + '\nimport sys,time,signal\n'
                          'if "-ll" in sys.argv: time.sleep(.3); sys.exit(17)\n'
                          'signal.signal(signal.SIGTERM, signal.SIG_IGN)\ntime.sleep(30)\n')
        worker.chmod(0o755)
        result = subprocess.run(['bash', str(runner), '--binary', './worker',
                                 '--jobs', '2', '--fail-fast', '-ll', '-s'],
                                cwd=self.root, capture_output=True, text=True, timeout=8)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn('-ll exit 17', (self.root / 'first-failure.txt').read_text())
        self.assertNotIn('All 2 test groups passed', result.stdout)

    def test_unwritable_workload_log_is_fatal(self):
        """A missing log parent enters fatal supervision instead of leaving jobs running."""
        log = self.root / 'missing-parent' / 'perf.log'
        with self.assertRaisesRegex(ta.CommandFailure, 'perf.log'):
            self.agent.command([sys.executable, '-c', 'pass'], log)
        self.assertTrue(self.agent.stopping.is_set())
        self.assertFalse(self.agent.children)

    def test_crash_wins_update_boundary(self):
        """A failed binary cannot be treated as update cancellation."""
        proc = subprocess.Popen([sys.executable, '-c', 'raise SystemExit(17)'])
        proc.wait()
        self.agent.pending_tip = 'new'
        with self.assertRaisesRegex(ta.CommandFailure, '17'):
            self.agent.check_update_failure(proc, self.root / 'perf.log')

    def test_ambience_tracks_test_mode(self):
        """Express and pedantic keep their train loop; normal selects the new loop."""
        from unittest.mock import Mock
        self.agent.depot = Mock()
        for fast, pedantic, expected in ((True, False, 'train'),
                                          (False, True, 'train'),
                                          (False, False, 'train-normal')):
            with self.subTest(fast=fast, pedantic=pedantic):
                self.agent.args.fast = fast
                self.agent.args.pedantic = pedantic
                self.agent.start_test_sound('stress')
                self.agent.depot.set_mode.assert_called_with(expected)

    def test_train_stop_preview_includes_conductor(self):
        """The stop preview queues the same kind of spoken transition as a run."""
        self.agent.args.sound_preview = 'train-stop'
        self.agent.args.no_sound = True
        with patch.object(self.agent, 'sound') as sound:
            self.assertEqual(self.agent.run(), 0)
        calls = sound.call_args_list
        self.assertEqual([call.args[0] for call in calls], ['train-stop', 'stress-transition'])
        self.assertIn('SSE two stress run completed successfully', calls[1].kwargs['workers'])
        self.assertIn('AVX two stress run is next', calls[1].kwargs['workers'])

    def test_sound_demo_includes_normal_ambience(self):
        """The show includes a short excerpt without requiring a sound device."""
        self.agent.args.sound_demo = True
        self.agent.args.no_sound = True
        with patch.object(self.agent, 'sound') as sound:
            self.assertEqual(self.agent.run(), 0)
        events = [call.args[0] for call in sound.call_args_list]
        self.assertIn('train-normal-demo', events)
        self.assertIn('stress64-train', events)
        self.assertIn('toronto', events)
        self.assertIn('train-stop', events)
        self.assertIn('station-manchuria', events)
        self.assertIn('varyag', events)
        self.assertIn('depart-perf', events)
        self.assertIn('fail', events)

    def test_varyag_easter_egg_is_rare_and_requires_active_tests(self):
        """The recording is scheduled once when due and not outside testing."""
        self.agent.args.no_sound = False
        self.agent.audio_available = True
        self.agent.test_started_at = 1
        self.agent.next_varyag_at = 100
        with patch.object(ta.time, 'monotonic', return_value=100), \
             patch.object(ta.random, 'uniform', return_value=10800), \
             patch.object(self.agent, 'sound') as sound:
            self.agent.report_varyag()
            self.agent.report_varyag()
            sound.assert_called_once_with('varyag')
            self.assertEqual(self.agent.next_varyag_at, 10900)
            self.agent.test_started_at = None
            self.agent.next_varyag_at = 0
            self.agent.report_varyag()
            sound.assert_called_once()

    def test_varyag_preview_renders_without_audio_device(self):
        """The individual preview produces its WAV on a headless host."""
        self.agent.audio_available = False
        self.agent.args.sound_preview = 'varyag'
        self.agent.audio_dir.mkdir(parents=True, exist_ok=True)
        self.agent.play_sound('varyag', 1)
        path = self.agent.audio_dir / 'sound-steampunk-varyag.wav'
        with wave.open(str(path), 'rb') as stream:
            self.assertEqual(stream.getnchannels(), 1)
            self.assertEqual(stream.getnframes(), 80 * 22050)
    def test_fast_cycle_upgrades_to_normal_without_rebuilding(self):
        """A clear remote check runs normal stages on the existing binaries."""
        self.fixture(stress64=True)
        self.agent.args.fast = True
        self.agent.depot = unittest.mock.Mock()
        observed = []
        def stage(run, manifest):
            observed.append((self.agent.args.fast, run.name))
            return True
        with patch.object(self.agent, 'test_perf_stage', side_effect=stage), \
             patch.object(self.agent, 'test_stress_stage', side_effect=stage), \
             patch.object(self.agent, 'update_waiting', return_value=False), \
             patch.object(self.agent, 'sound') as sound:
            self.assertTrue(self.agent.cycle())
        self.assertEqual([mode for mode, _ in observed], [True, True, False, False])
        self.assertEqual([name for _, name in observed[2:]], ['normal', 'normal'])
        self.assertTrue(self.agent.args.fast)
        run = next(self.agent.home.glob('*abc123'))
        self.assertTrue((run / 'samples/example/sample.log').exists())
        self.assertFalse((run / 'normal/samples').exists())
        events = [call.args[0] for call in sound.call_args_list]
        start = events.index('upgrade-dispatch')
        self.assertEqual(events[start:start + 4],
                         ['upgrade-dispatch', 'upgrade-conductor', 'upgrade-engineer', 'upgrade-depart'])
        self.assertEqual(events.count('train-stop'), 4)
        modes = [call.args[0] for call in self.agent.depot.set_mode.call_args_list]
        self.assertEqual(modes.count('train-stress64'), 2)
        for directory in (run, run / 'normal'):
            self.assertEqual(sorted(p.parent.name for p in directory.glob('stress64_*/runner.log')),
                             ['stress64_release', 'stress64_release_neon'])
            self.assertEqual(sorted(p.parent.name for p in directory.glob('test_threads/*/ptest.log')),
                             ['ptest_release', 'ptest_release_neon'])

    def test_fast_cycle_skips_normal_when_update_arrives(self):
        """An update at the upgrade boundary takes priority over normal testing."""
        self.fixture()
        self.agent.args.fast = True
        observed = []
        def stage(run, manifest):
            observed.append(self.agent.args.fast)
            return True
        with patch.object(self.agent, 'test_perf_stage', side_effect=stage), \
             patch.object(self.agent, 'test_stress_stage', side_effect=stage), \
             patch.object(self.agent, 'update_waiting', side_effect=[False, False, False, False, True]), \
             patch.object(self.agent, 'sound') as sound:
            self.assertEqual(self.agent.cycle(), 'updated')
        self.assertEqual(observed, [True, True])
        self.assertNotIn('upgrade-dispatch', [call.args[0] for call in sound.call_args_list])

    def test_test_failure_is_fatal(self):
        """A nonzero perf result returns failure with logs rather than passing."""
        self.fixture(fail=True)
        with self.assertRaises(ta.CommandFailure):
            self.agent.cycle()
        self.assertTrue(list(self.agent.home.glob('*abc123/perf_release/perf.log')))
        journal = (self.agent.home / 'travel-journal.txt').read_text()
        self.assertIn('DERAILED:', journal)
        self.assertIn('perf_release/perf.log', journal)
        self.assertIn('FAILED', journal)
        marker = self.agent.home / 'active-cycle.json'
        self.assertTrue(marker.exists())
        self.assertIn('perf', marker.read_text())

    def test_build_failure_is_fatal(self):
        """Build failure propagates instead of entering test recovery."""
        self.fixture()
        (self.root / 'tests/perf/build_all.sh').write_text(
            "echo 'a.cpp:1: warning: first'\necho 'a.cpp:2: error: bad'\nprintf 'b.cpp:1: fatal error: missing'\nexit 9\n")
        stress = self.root / 'tests/stress/build_all.sh'
        stress.write_text(stress.read_text() + "echo 'stress.cpp:1: warning: second'\n")
        self.agent.args.sound_theme = 'steampunk'
        with patch.object(self.agent, 'sound') as sound:
            with self.assertRaises(ta.CommandFailure):
                self.agent.cycle()
            sound.assert_any_call('build-final-failed', workers=(2, self.agent.build_warnings.count, False))
            self.assertNotIn('compilation-depot-end', [call.args[0] for call in sound.call_args_list])
        self.assertIn('BUILD FAILED | diagnostic errors: 2 | warnings:',
                      (self.agent.home / 'agent.log').read_text())

    def test_builds_overlap_and_combine_warnings(self):
        """Both builds reach a barrier together and contribute to the final count."""
        self.fixture()
        barrier = threading.Barrier(2, timeout=5)
        original = self.agent.command
        def command(argv, log=None, *args, **kwargs):
            """Hold both build jobs at the barrier before launching them."""
            if log and log.name in ('build-perf.log', 'build-stress.log'):
                barrier.wait()
            return original(argv, log, *args, **kwargs)
        for family in ('perf', 'stress'):
            script = self.root / 'tests' / family / 'build_all.sh'
            script.write_text(script.read_text() + "echo 'test.cpp:1: warning: synthetic'\n")
        with patch.object(self.agent, 'command', side_effect=command):
            self.assertTrue(self.agent.cycle())
        self.assertIn('BUILD COMPLETE | diagnostic errors: 0 | warnings: 2',
                      (self.agent.home / 'agent.log').read_text())

    def test_single_worker_serializes_builds(self):
        """A one-worker budget serializes all build families."""
        self.fixture()
        self.agent.jobs = 1
        active = [0, 0]
        mutex = threading.Lock()
        original = self.agent.command
        def command(argv, log=None, *args, **kwargs):
            """Record overlap while the synthetic builds run."""
            if not log or log.name not in ('build-perf.log', 'build-stress.log', 'build-inv_list.log', 'build-samples.log', 'build-test_threads.log'):
                return original(argv, log, *args, **kwargs)
            with mutex:
                active[0] += 1
                active[1] = max(active)
            try:
                time.sleep(.1)
                return original(argv, log, *args, **kwargs)
            finally:
                with mutex:
                    active[0] -= 1
        with patch.object(self.agent, 'command', side_effect=command):
            self.assertTrue(self.agent.cycle())
        self.assertEqual(active[1], 1)

    def test_recovery_deadline_without_new_commit(self):
        """Successful fetches with an unchanged tip do not reset the failure window."""
        self.agent.args.retry_minutes = 1
        clock = [0]
        delays = []
        def pause(seconds, label):
            """Advance fake monotonic time by the requested wait."""
            delays.append(seconds)
            clock[0] += seconds
        with patch.object(ta.time, 'monotonic', side_effect=lambda: clock[0]), \
             patch.object(self.agent, 'pause', side_effect=pause), \
             patch.object(self.agent, 'git', return_value='bad'):
            with self.assertRaisesRegex(ta.Failure, 'Recovery window exhausted'):
                self.agent.fetch('bad')
        self.assertEqual(delays, [60])

    def test_network_recovers(self):
        """An outage carries into fetch, which keeps waiting until connectivity returns."""
        self.agent.args.retry_minutes = 1
        clock = [100]
        delays = []
        def pause(seconds, label):
            """Advance the retry clock without sleeping."""
            self.assertEqual(label, 'GIT OFFLINE')
            delays.append(seconds)
            clock[0] += seconds
        offline = ta.CommandFailure('Could not resolve host')
        self.agent.next_remote_poll = 0
        with patch.object(ta.time, 'monotonic', side_effect=lambda: clock[0]), \
             patch.object(self.agent, 'git', side_effect=[offline, offline, offline, '', 'new']), \
             patch.object(self.agent, 'pause', side_effect=pause), \
             patch.object(self.agent, 'sound') as sound:
            self.agent.poll_remote()
            self.assertEqual(self.agent.fetch(), 'new')
        self.assertEqual(delays, [60, 120, 240])
        self.assertIsNone(self.agent.poll_failure_since)
        self.assertEqual(self.agent.poll_retry_delay, 60)
        sound.assert_called_once_with('repo-offline')
        self.assertIn('GIT ONLINE', (self.agent.home / 'agent.log').read_text())

    def test_local_git_failure_after_fetch_remains_fatal(self):
        """A failed local ref lookup is not retried as a network outage."""
        with patch.object(self.agent, 'git', side_effect=['', ta.CommandFailure('bad local ref')]), \
             patch.object(self.agent, 'pause') as pause:
            with self.assertRaisesRegex(ta.CommandFailure, 'bad local ref'):
                self.agent.fetch()
        pause.assert_not_called()

    def test_successful_fetch_reports_remote_status(self):
        """A fetch reports whether the remote tip matches the checked-out commit."""
        for tip, event, message in [('abc123', 'repo-unchanged', 'no new commits'),
                                    ('def456', None, 'new commit')]:
            with patch.object(self.agent, 'git', side_effect=['', tip]), \
                 patch.object(self.agent, 'sound') as sound:
                self.assertEqual(self.agent.fetch(), tip)
                if event:
                    sound.assert_called_once_with(event)
                else:
                    sound.assert_not_called()
            self.assertIn(message, (self.agent.home / 'agent.log').read_text())

    def test_remote_check_reports_no_changes(self):
        """A successful unchanged test-phase check prints and signals the result."""
        tip = 'a' * 40
        self.agent.commit = tip
        self.agent.next_remote_poll = 0
        with patch.object(self.agent, 'git', return_value=tip + '\trefs/heads/master'), \
             patch.object(self.agent, 'sound') as sound:
            self.agent.poll_remote()
            sound.assert_called_once_with('repo-unchanged')
        self.assertIn('REMOTE CHECK OK | no new commits', (self.agent.home / 'agent.log').read_text())

    def test_timeout_cleans_process_group(self):
        """Timeout kills and reaps the launched process and releases ownership."""
        with self.assertRaisesRegex(ta.Failure, 'timed out'):
            self.agent.command(['bash', '-c', 'sleep 60 & wait'], timeout=0.01)
        self.assertFalse(self.agent.children)

    def test_git_update_and_persistent_success(self):
        """Manual starts rebuild by default; changed-only and resume are distinct."""
        remote = self.root / 'remote'
        checkout = self.root / 'checkout'
        def git(directory, *args):
            """Run fixture Git without using the developer checkout."""
            return subprocess.check_output(['git', '-C', str(directory), *args],
                                           stderr=subprocess.DEVNULL, text=True).strip()
        remote.mkdir()
        git(remote, 'init', '-b', 'master')
        git(remote, 'config', 'user.name', 'Fixture')
        git(remote, 'config', 'user.email', 'fixture@example.invalid')
        (remote / 'source').write_text('one')
        git(remote, 'add', '.')
        git(remote, 'commit', '-m', 'first')
        subprocess.check_call(['git', 'clone', '-q', str(remote), str(checkout)])
        (remote / 'source').write_text('two')
        git(remote, 'commit', '-am', 'second')
        self.agent.repo = checkout
        self.agent.args.once = True
        with patch.object(self.agent, 'validate'), patch.object(self.agent, 'sound') as sound, \
             patch.object(self.agent, 'cycle', return_value=True) as cycle:
            self.assertEqual(self.agent.run(), 0)
            sound.assert_any_call('repo-build')
            self.assertEqual(git(checkout, 'rev-parse', 'HEAD'), git(remote, 'rev-parse', 'HEAD'))
            self.assertEqual(self.agent.run(), 0)
            self.assertEqual(cycle.call_count, 2)
            self.agent.args.startup = 'changed'
            self.assertEqual(self.agent.run(), 0)
            self.assertEqual(cycle.call_count, 2)
            self.agent.args.resume_cycle = True
            self.assertEqual(self.agent.run(), 0)
            self.assertEqual(cycle.call_count, 3)
            self.agent.args.resume_cycle = False
            self.agent.args.force = True
            self.assertEqual(self.agent.run(), 0)
            self.assertEqual(cycle.call_count, 4)
        (remote / 'tests/tagent').mkdir(parents=True)
        (remote / 'tests/tagent/version').write_text('new agent')
        git(remote, 'add', '.')
        git(remote, 'commit', '-m', 'agent update')
        self.agent.lock_file = (self.root / 'lock').open('a')
        with patch.object(self.agent, 'validate'), \
             patch.object(ta.os, 'execv', side_effect=RuntimeError('restart sentinel')) as restart:
            with self.assertRaisesRegex(RuntimeError, 'restart sentinel'):
                self.agent.run()
            self.assertEqual(restart.call_args.args[0], '/bin/bash')
            self.assertIn('run_tagent.sh', restart.call_args.args[1][1])
            self.assertIn('--resume-cycle', restart.call_args.args[1])


    def test_manual_start_builds_once_then_waits(self):
        """The default startup request is consumed and does not rebuild on every poll."""
        self.agent.args.once = False
        self.agent.commit = 'a' * 40
        with patch.object(self.agent, 'validate'), \
             patch.object(self.agent, 'fetch', return_value=self.agent.commit), \
             patch.object(self.agent, 'git', return_value=self.agent.commit), \
             patch.object(self.agent, 'cycle', return_value=True) as cycle, \
             patch.object(self.agent, 'pause', side_effect=[None, StopIteration]):
            with self.assertRaises(StopIteration):
                self.agent.run()
            self.assertEqual(cycle.call_count, 1)

    def test_interrupted_cycle_restarts_even_if_tip_returns_to_previous(self):
        """A partial cycle must be retried even when the watched tip reverts."""
        import json
        self.agent.args.once = True
        commit = 'a' * 40
        (self.agent.home / 'success.json').write_text(json.dumps(
            {'commit': commit, 'pedantic': False, 'avx512': False}))
        with patch.object(self.agent, 'validate'), \
             patch.object(self.agent, 'fetch', return_value=commit), \
             patch.object(self.agent, 'git', return_value=commit), \
             patch.object(self.agent, 'cycle', side_effect=['updated', True]) as cycle:
            self.assertEqual(self.agent.run(), 0)
            self.assertEqual(cycle.call_count, 2)

    def test_failed_initial_fetch_does_not_build(self):
        """Network recovery failure never silently tests a potentially stale checkout."""
        with patch.object(self.agent, 'validate'), \
             patch.object(self.agent, 'fetch', side_effect=ta.Failure('offline')), \
             patch.object(self.agent, 'cycle') as cycle, \
             patch.object(self.agent, 'discover_inv_reference') as discover:
            with self.assertRaisesRegex(ta.Failure, 'offline'):
                self.agent.run()
            cycle.assert_not_called()
            discover.assert_not_called()

    def test_startup_update_restarts_before_reference_copy(self):
        """An updated agent restarts before discovering or copying its reference."""
        self.agent.lock_file = (self.root / 'lock').open('a')
        old = 'a' * 40
        new = 'b' * 40
        def git(*args):
            if args[:2] == ('rev-parse', 'HEAD'):
                return old
            if args[:2] == ('status', '--porcelain'):
                return ''
            if args[:2] == ('diff', '--name-only'):
                return 'tests/tagent/tagent.py'
            if args[:2] == ('merge', '--ff-only'):
                return ''
            raise AssertionError(args)
        with patch.object(self.agent, 'validate'), \
             patch.object(self.agent, 'fetch', return_value=new), \
             patch.object(self.agent, 'git', side_effect=git), \
             patch.object(self.agent, 'discover_inv_reference') as discover, \
             patch.object(ta.os, 'execv', side_effect=RuntimeError('restart sentinel')):
            with self.assertRaisesRegex(RuntimeError, 'restart sentinel'):
                self.agent.run()
        discover.assert_not_called()

    def test_startup_fetch_precedes_reference_then_build(self):
        """Reference preparation happens after the first fetch and before testing."""
        self.agent.args.once = True
        commit = 'a' * 40
        events = []
        with patch.object(self.agent, 'validate', side_effect=lambda: events.append('validate')), \
             patch.object(self.agent, 'fetch', side_effect=lambda *_: events.append('fetch') or commit), \
             patch.object(self.agent, 'git', return_value=commit), \
             patch.object(self.agent, 'discover_inv_reference', side_effect=lambda: events.append('reference')), \
             patch.object(self.agent, 'cycle', side_effect=lambda: events.append('cycle') or True):
            self.assertEqual(self.agent.run(), 0)
        self.assertEqual(events, ['validate', 'fetch', 'reference', 'fetch', 'cycle'])

    def test_update_during_reference_preparation_applied_before_build(self):
        """An update after caching is merged before building without copying again."""
        self.agent.args.once = True
        old, new = 'a' * 40, 'b' * 40
        head = [old]
        events = []
        def git(*args):
            if args == ('rev-parse', 'HEAD'):
                return head[0]
            if args[:2] == ('status', '--porcelain'):
                return ''
            if args[:2] == ('diff', '--name-only'):
                return ''
            if args[:2] == ('merge', '--ff-only'):
                head[0] = args[2]
                events.append('merge')
                return ''
            raise AssertionError(args)
        with patch.object(self.agent, 'validate'), \
             patch.object(self.agent, 'fetch', side_effect=[old, new, new]), \
             patch.object(self.agent, 'git', side_effect=git), \
             patch.object(self.agent, 'discover_inv_reference', side_effect=lambda: events.append('reference')), \
             patch.object(self.agent, 'cycle', side_effect=lambda: events.append('cycle ' + self.agent.commit) or True):
            self.assertEqual(self.agent.run(), 0)
        self.assertEqual(events, ['reference', 'merge', 'cycle ' + new])

    def test_tagent_update_during_reference_preparation_restarts_before_build(self):
        """TAgent updates after caching restart the launcher before any build."""
        self.agent.lock_file = (self.root / 'lock').open('a')
        old, new = 'a' * 40, 'b' * 40
        def git(*args):
            if args == ('rev-parse', 'HEAD'):
                return old
            if args[:2] == ('status', '--porcelain'):
                return ''
            if args[:2] == ('diff', '--name-only'):
                return 'tests/tagent/tagent.py'
            if args[:2] == ('merge', '--ff-only'):
                return ''
            raise AssertionError(args)
        with patch.object(self.agent, 'validate'), \
             patch.object(self.agent, 'fetch', side_effect=[old, new, new]), \
             patch.object(self.agent, 'git', side_effect=git), \
             patch.object(self.agent, 'discover_inv_reference') as discover, \
             patch.object(self.agent, 'cycle') as cycle, \
             patch.object(ta.os, 'execv', side_effect=RuntimeError('restart sentinel')):
            with self.assertRaisesRegex(RuntimeError, 'restart sentinel'):
                self.agent.run()
        discover.assert_called_once()
        cycle.assert_not_called()

    def test_post_reference_fetch_failure_does_not_build(self):
        """A failed check after a long reference copy cannot start a stale build."""
        old = 'a' * 40
        with patch.object(self.agent, 'validate'), \
             patch.object(self.agent, 'fetch', side_effect=[old, ta.Failure('offline')]), \
             patch.object(self.agent, 'git', return_value=old), \
             patch.object(self.agent, 'discover_inv_reference') as discover, \
             patch.object(self.agent, 'cycle') as cycle:
            with self.assertRaisesRegex(ta.Failure, 'offline'):
                self.agent.run()
        discover.assert_called_once()
        cycle.assert_not_called()

    def test_post_reference_agent_update_executes_real_launcher(self):
        """A real exec replaces the process through the launcher and preserves options."""
        repo = self.root / 'repo'
        launcher_dir = repo / 'tests/tagent'
        launcher_dir.mkdir(parents=True)
        shutil.copy2(Path(__file__).with_name('run_tagent.sh'), launcher_dir / 'run_tagent.sh')
        fake_python = self.root / 'python-probe'
        result = self.root / 'launcher-result'
        fake_python.write_text('#!/bin/bash\nexec "$TAGENT_RESTART_PYTHON" "$@"\n')
        fake_python.chmod(0o755)
        (launcher_dir / 'tagent.py').write_text(
            'import os, sys\nfrom pathlib import Path\n'
            'Path(os.environ["TAGENT_RESTART_RESULT"]).write_text("\\n".join([str(os.getpid()), *sys.argv]))\n')
        initial_pid = self.root / 'initial-pid'
        script = self.root / 'exercise_restart.py'
        script.write_text('import os, sys\n'
            'from pathlib import Path\n'
            'sys.path.insert(0, ' + repr(str(Path(__file__).parent.resolve())) + ')\n'
            'import tagent\n'
            'sys.argv = ["tagent", "--no-sound", "--once", "--min-free-gb", "0.001", "--log-dir", ' + repr(str(self.root / 'child-state')) + ']\n'
            'a = tagent.Agent(tagent.arguments())\n'
            'a.repo = Path(' + repr(str(repo)) + ')\n'
            'a.lock_file = open(' + repr(str(self.root / 'child-lock')) + ', "w")\n'
            'a.validate = lambda: None\n'
            'a.discover_inv_reference = lambda: None\n'
            'tips = iter(["a" * 40, "b" * 40, "b" * 40])\n'
            'a.fetch = lambda *_: next(tips)\n'
            'def git(*args):\n'
            '    if args == ("rev-parse", "HEAD"): return "a" * 40\n'
            '    if args[:2] == ("diff", "--name-only"): return "tests/tagent/tagent.py"\n'
            '    return ""\n'
            'a.git = git\n'
            'Path(' + repr(str(initial_pid)) + ').write_text(str(os.getpid()))\n'
            'a.run()\n')
        env = dict(os.environ, PYTHON=str(fake_python), TAGENT_RESTART_PYTHON=sys.executable,
                   TAGENT_RESTART_RESULT=str(result))
        completed = subprocess.run([sys.executable, str(script)], env=env, text=True,
                                   capture_output=True, timeout=30)
        self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        lines = result.read_text().splitlines()
        self.assertEqual(lines[0], initial_pid.read_text())
        self.assertEqual(lines[1], str(launcher_dir / 'tagent.py'))
        self.assertIn('--once', lines)
        self.assertIn('--resume-cycle', lines)

    def test_check_validates_reference_without_fetch(self):
        """Local check keeps checking reference while remaining offline."""
        self.agent.args.check = True
        with patch.object(self.agent, 'validate') as validate, \
             patch.object(self.agent, 'fetch') as fetch, \
             patch.object(self.agent, 'discover_inv_reference') as discover:
            self.assertEqual(self.agent.run(), 0)
        validate.assert_called_once()
        discover.assert_called_once()
        fetch.assert_not_called()

    def test_update_stops_at_perf_boundary(self):
        """An update waits for the current perf variant, then skips remaining work."""
        self.fixture()
        with patch.object(self.agent, 'update_waiting', side_effect=[False, False, True]):
            self.assertEqual(self.agent.cycle(), 'updated')
        run = next(self.agent.home.glob('*abc123'))
        self.assertTrue((run / 'perf_debug/perf.log').exists())
        self.assertFalse((run / 'perf_release/perf.log').exists())
        self.assertFalse((run / 'perf_release_neon/perf.log').exists())
        self.assertFalse(list(run.glob('stress_*/runner.log')))
        self.assertIsNone(self.agent.active_run)

    def test_update_skips_queued_perf(self):
        """A pending update lets an active perf job finish but skips queued jobs."""
        self.fixture()
        self.agent.jobs = 1
        command = self.agent.command
        def wrapped(*args, **kwargs):
            """Signal an update immediately after the first perf job finishes."""
            result = command(*args, **kwargs)
            log = args[1] if len(args) > 1 else kwargs.get('log')
            if log and log.name == 'perf.log' and result != 'skipped-update':
                self.agent.pending_tip = 'c' * 40
            return result
        with patch.object(self.agent, 'command', side_effect=wrapped):
            self.assertEqual(self.agent.cycle(), 'updated')
        run = next(self.agent.home.glob('*abc123'))
        self.assertEqual(len(list(run.glob('perf_*/isolated-output'))), 1)
        self.assertTrue(self.agent.perf_skipped)
        self.assertTrue(self.agent.args.force)

    def test_remote_poll_and_recovery(self):
        """Test boundaries keep moving through outages, then honor a verified update."""
        tip = 'a' * 40
        self.agent.commit = 'b' * 40
        self.agent.args.retry_minutes = 1
        self.agent.next_remote_poll = 0
        self.agent.stress_stop_file = self.root / 'stop'
        now = [100.0]
        with patch.object(ta.time, 'monotonic', side_effect=lambda: now[0]), \
             patch.object(self.agent, 'git', side_effect=[ta.CommandFailure('offline')] * 3 + [
                 tip + '\trefs/heads/master']), \
             patch.object(self.agent, 'pause') as pause, patch.object(self.agent, 'sound') as sound:
            self.agent.poll_remote()
            self.assertEqual(self.agent.poll_failure_since, 100)
            now[0] = 159
            self.assertFalse(self.agent.update_waiting())
            self.assertEqual(self.agent.next_remote_poll, 160)
            now[0] = 160
            self.assertFalse(self.agent.update_waiting())
            self.assertEqual(self.agent.next_remote_poll, 280)
            now[0] = 280
            self.assertFalse(self.agent.update_waiting())
            self.assertFalse(self.agent.stress_stop_file.exists())
            self.assertEqual(self.agent.next_remote_poll, 520)
            now[0] = 520
            self.assertTrue(self.agent.update_waiting())
            self.assertIsNone(self.agent.poll_failure_since)
            self.assertEqual(self.agent.pending_tip, tip)
            self.assertTrue(self.agent.stress_stop_file.exists())
        pause.assert_not_called()
        self.assertEqual([call.args[0] for call in sound.call_args_list], ['repo-offline', 'repo-new'])

    def test_running_stress_job_survives_remote_outage(self):
        """DNS failure after the former deadline leaves a running stress job alone."""
        self.agent.args.restart_on_update = True
        self.agent.args.retry_minutes = 1
        self.agent.next_remote_poll = 0
        self.agent.poll_failure_since = time.monotonic() - 3601
        log = self.root / 'runner.log'
        with patch.object(self.agent, 'git', side_effect=ta.CommandFailure('Could not resolve host')) as git, \
             patch.object(self.agent, 'sound') as sound:
            self.agent.command(['bash', '-c', 'printf "%s\\n" "START  -ll"; sleep 11; '
                                'printf "%s\\n" "PASS   -ll"'], log)
        git.assert_called_once_with('ls-remote', '--exit-code', 'origin', 'refs/heads/master')
        self.assertIn('PASS   -ll', log.read_text())
        self.assertFalse(self.agent.stopping.is_set())
        self.assertFalse((self.agent.home / 'last-test-failure.txt').exists())
        self.assertNotIn('fail', [call.args[0] for call in sound.call_args_list])

    def test_fast_cycle_finishes_both_legs_offline(self):
        """The build boundary, normal upgrade and final check honor the outage backoff."""
        poll = self.agent.poll_remote
        self.fixture()
        self.agent.poll_remote.side_effect = poll
        self.agent.args.fast = True
        with patch.object(self.agent, 'git', side_effect=ta.CommandFailure('Could not resolve host')) as git, \
             patch.object(self.agent, 'pause') as pause, patch.object(self.agent, 'sound') as sound:
            self.assertTrue(self.agent.cycle())
        git.assert_called_once_with('ls-remote', '--exit-code', 'origin', 'refs/heads/master')
        pause.assert_not_called()
        events = [call.args[0] for call in sound.call_args_list]
        self.assertEqual(events.count('repo-offline'), 1)
        self.assertIn('upgrade-dispatch', events)
        self.assertNotIn('fail', events)
        self.assertGreater(self.agent.next_remote_poll, self.agent.poll_failure_since)
        run = next(self.agent.home.glob('*abc123'))
        self.assertTrue((run / 'stress_release/runner.log').exists())
        self.assertTrue((run / 'normal/stress_release/runner.log').exists())

    def test_git_stderr_is_preserved_without_corrupting_remote_tip(self):
        """Warnings on stderr cannot hide a valid tip; failures retain diagnostics."""
        fake_bin = self.root / 'bin'
        fake_bin.mkdir()
        git = fake_bin / 'git'
        tip = 'a' * 40
        git.write_text('#!/bin/sh\nprintf "%s\\n" "developer tool warning" >&2\n'
                       'printf "%s\\t%s\\n" "' + tip + '" "refs/heads/master"\n')
        git.chmod(0o755)
        self.agent.commit = 'b' * 40
        self.agent.next_remote_poll = 0
        with patch.dict(os.environ, {'PATH': str(fake_bin) + os.pathsep + os.environ['PATH']}):
            self.agent.poll_remote()
            self.assertEqual(self.agent.pending_tip, tip)
            self.assertIn('developer tool warning', (self.agent.home / 'agent.log').read_text())
            git.write_text('#!/bin/sh\nprintf "%s\\n" "remote unavailable" >&2\nexit 12\n')
            with self.assertRaises(ta.CommandFailure) as failure:
                self.agent.git('ls-remote', 'origin')
            self.assertIn('remote unavailable', str(failure.exception))
            self.assertIn('exit 12', str(failure.exception))

    def test_cleanup_preserves_unowned_and_active(self):
        """Retention removes only expired marked runs, not active or unowned paths."""
        import datetime
        import json
        old = (datetime.datetime.now() - datetime.timedelta(days=8)).strftime('%Y%m%d-%H%M%S-%f')
        fresh = datetime.datetime.now().strftime('%Y%m%d-%H%M%S-%f')
        paths = [self.agent.home / (old + '-' + suffix) for suffix in ('aaaaaa', 'bbbbbb', 'cccccc')]
        for path in paths:
            path.mkdir()
        for path in paths[:2]:
            (path / 'manifest.json').write_text(json.dumps({'tagent_run': 1}))
        recent = self.agent.home / (fresh + '-dddddd')
        recent.mkdir()
        (recent / 'manifest.json').write_text(json.dumps({'tagent_run': 1}))
        self.agent.active_run = paths[1]
        self.agent.cleanup_logs()
        self.assertFalse(paths[0].exists())
        self.assertTrue(paths[1].exists())
        self.assertTrue(paths[2].exists())
        self.assertTrue(recent.exists())

    def test_running_build_reports_warning_count(self):
        """A long real subprocess reports accumulated warnings while still running."""
        self.agent.args.sound_theme = 'steampunk'
        self.agent.next_build_report = 0
        log = self.root / 'build-perf.log'
        with patch.object(self.agent, 'sound') as sound:
            self.agent.command(['bash', '-c',
                "printf 'a.cpp:1:2: warning: first\\n'; sleep 11; printf 'b.cpp:3: warning: second\\n'"], log)
            sound.assert_called_once_with('build-warning', workers=(1, 0, 0, 0, 0))
        self.assertEqual(self.agent.build_warnings.observe(log), 2)

    def test_joe_replies_after_first_completed_family(self):
        """Queue Dispatch before one Joe reply and avoid repeats later in the cycle."""
        log = self.root / 'build-perf.log'
        log.write_text('')
        target = self.root / 'perf'
        target.write_text('ready')
        target.chmod(0o755)
        self.agent.build_targets = {'perf': [target], 'stress': [self.root / 'pending']}
        self.agent.next_build_report = 0
        with patch.object(self.agent, 'sound') as sound:
            self.agent.build_progress(log)
            self.assertEqual([x.args[0] for x in sound.call_args_list], ['build-first-clear', 'engineer-build-reply'])
            self.agent.next_build_report = 0
            self.agent.build_progress(log)
            self.agent.finish_build(True)
            self.assertEqual(sum(x.args[0] == 'engineer-build-reply' for x in sound.call_args_list), 2)

    def test_engineer_replies_follow_successful_build_without_repeats(self):
        """The foreman calls for Joe after a successful build; failure is distinct."""
        with patch.object(self.agent, 'sound') as sound:
            for _ in ta.ENGINEER_BUILD_REPLIES:
                self.agent.finish_build(True)
            calls = sound.call_args_list
            self.assertEqual([c.args[0] for c in calls[::3]], ['build-final-ok'] * len(ta.ENGINEER_BUILD_REPLIES))
            self.assertEqual([c.args[0] for c in calls[1::3]], ['foreman-build-reply'] * len(ta.ENGINEER_BUILD_REPLIES))
            replies = [c.kwargs['workers'] for c in calls[2::3]]
            self.assertEqual(set(replies), set(ta.ENGINEER_BUILD_REPLIES))
            sound.reset_mock()
            self.agent.finish_build(False)
            sound.assert_called_once()
            self.assertEqual(sound.call_args.args[0], 'build-final-failed')

    def test_foreman_uses_angus_and_falls_back_to_engineer(self):
        """Foreman selects speaker four and retains the existing fallback on failure."""
        self.agent.foreman_available = True
        self.agent.joker_available = True
        self.agent.args.tts = 'auto'
        commands = []
        def synth(argv, **kwargs):
            commands.append(argv)
            if str(self.agent.foreman_model) in argv:
                raise ta.Failure('temporary Angus failure')
            with wave.open(argv[argv.index('-f') + 1], 'wb') as stream:
                stream.setparams((1, 2, 22050, 0, 'NONE', 'not compressed'))
                stream.writeframes(b'\x10\x10' * 2205)
        with patch.object(self.agent, 'command', side_effect=synth):
            self.assertIsNotNone(self.agent.synthesize_announcement(self.root / 'voice.wav',
                'Depot foreman reporting.', lambda: 'en-us+m3', 40, foreman=True))
        self.assertEqual(commands[0][commands[0].index('-s') + 1], '4')
        self.assertIn(str(self.agent.joker_model), commands[1])
        self.assertTrue(self.agent.foreman_failed)

    def test_foreman_download_is_verified_and_uses_speaker_four(self):
        """Provision both pinned voice files, then probe the intended speaker."""
        model = b'model fixture'
        config = b'{"num_speakers": 10}'
        files = {'en_AU-librivox-medium.onnx': model,
                 'en_AU-librivox-medium.onnx.json': config}
        hashes = {name: hashlib.sha256(data).hexdigest() for name, data in files.items()}
        calls = []
        def download(url, timeout):
            return io.BytesIO(files[url.rsplit('/', 1)[-1]])
        def command(argv, **kwargs):
            calls.append(argv)
            with wave.open(argv[argv.index('-f') + 1], 'wb') as stream:
                stream.setparams((1, 2, 22050, 0, 'NONE', 'not compressed'))
                stream.writeframes(b'\x10\x10' * 100)
        with patch.object(ta, 'FOREMAN_VOICE_FILES', hashes), \
             patch.object(ta.urllib.request, 'urlopen', side_effect=download), \
             patch.object(self.agent, 'ensure_piper_engine'), \
             patch.object(self.agent, 'command', side_effect=command):
            self.agent.prepare_foreman_voice()
        self.assertTrue(self.agent.foreman_available)
        self.assertEqual(self.agent.foreman_model.read_bytes(), model)
        self.assertEqual(calls[0][calls[0].index('-s') + 1], '4')

    def test_foreman_bad_download_falls_back_without_publishing(self):
        """Checksum failure keeps Angus unavailable and never publishes bad files."""
        with patch.object(ta.urllib.request, 'urlopen', return_value=io.BytesIO(b'wrong')), \
             patch.object(self.agent, 'ensure_piper_engine'):
            self.agent.prepare_foreman_voice()
        self.assertFalse(self.agent.foreman_available)
        self.assertFalse(self.agent.foreman_model.exists())
        self.assertIn('checksum mismatch', (self.agent.home / 'agent.log').read_text())

    def test_samples_spoken_completion_and_global_warnings(self):
        """Sample completion is explicit; warnings aggregate across all families."""
        logs = []
        for family in ('perf', 'stress', 'inv_list', 'samples'):
            path = self.root / ('build-' + family + '.log')
            path.write_text('file.cpp:1: warning: example\n')
            logs.append(path)
        self.agent.build_logs = logs
        self.agent.build_targets = {'perf': [], 'stress': [], 'inv_list': [], 'samples': []}
        self.agent.next_build_report = 0
        self.agent.samples_complete = True
        with patch.object(self.agent, 'sound') as sound:
            self.agent.build_progress(logs[0])
        report = sound.call_args_list[0].kwargs['workers']
        self.assertEqual(report[0], 4)
        self.assertEqual(self.agent.sample_warnings.count, 1)
        self.assertIn('Sample build is complete.', ta.build_report_text(report[0], report[1:]))
        self.agent.samples_complete = False
        self.agent.next_build_report = 0
        with patch.object(self.agent, 'sound') as sound:
            self.agent.build_progress(logs[0])
        report = sound.call_args.kwargs['workers']
        self.assertIn('Sample build is in progress.', ta.build_report_text(report[0], report[1:]))
        self.assertEqual(report[0], 4)

    def test_spoken_build_completion_and_pending(self):
        """Completed targets use concise speech while in-progress counts remain."""
        text = ta.build_report_text(0, (6, 0, 2, 3, 0, 8, 0))
        self.assertIn('Performance build is complete.', text)
        self.assertIn('Stress builds: 2 ready, 3 pending.', text)
        self.assertIn('Inverted list build is complete.', text)
        self.assertIn('Performance builds: 0 ready, 0 pending.', ta.build_report_text(0, (0, 0, 1, 1)))

    def test_final_debug_uses_successful_release_reference(self):
        """Use matching release counts and issue the mode disclaimer once."""
        debug = self.root / 'perf_debug_avx2' / 'perf.log'
        release = self.root / 'perf_release_avx2' / 'perf.log'
        debug.parent.mkdir()
        release.parent.mkdir()
        debug.write_text('header\na; 1 sec\n')
        release.write_text('a; 1 sec\nb; 2 sec\n')
        self.agent.perf_logs = {1: debug}
        self.agent.perf_pending = {'perf_debug_avx2'}
        self.agent.perf_completed = {'perf_release_avx2': release}
        with patch.object(self.agent, 'sound') as sound:
            self.agent.next_perf_report = 0
            self.agent.report_perf_progress()
            report = sound.call_args.kwargs['workers']
            self.assertEqual(report, ('perf_debug_avx2', 1, 'perf_release_avx2', 2, True, True, 299))
            self.agent.next_perf_report = 0
            debug.write_text('a; 1 sec\nb; 2 sec\nc; 3 sec\n')
            self.agent.report_perf_progress()
            self.assertEqual(sound.call_args.kwargs['workers'], ('perf_debug_avx2', 3, 'perf_release_avx2', 2, False, False, 299))
            with patch.object(self.agent, 'synthesize_announcement', return_value=1) as speak:
                self.agent.render_perf_progress(self.root / 'out.wav', sound.call_args.kwargs['workers'])
                self.assertIn('Approximately 1 percent', speak.call_args.args[1])

    def test_perf_targets_only_learn_from_successful_processes(self):
        """An update-interrupted or failed process cannot overwrite its target."""
        self.agent.args.no_sound = True
        perf_dir = self.root / 'tests/perf'
        perf_dir.mkdir(parents=True)
        (perf_dir / 'run_all_pl.sh').write_text('#!/bin/bash\n')
        manifest = {'builds': {'perf': ['perf_release']}}
        run = self.root / 'case'
        run.mkdir()
        def success(argv, log, *args, **kwargs):
            log.write_text('one; 1 sec\ntwo; 2 ms\n')
            return ''
        with patch.object(self.agent, 'command', side_effect=success), patch.object(self.agent, 'update_waiting', return_value=False):
            self.assertTrue(self.agent.test_perf_stage(run, manifest))
        self.assertEqual(self.agent.perf_target('perf_release'), 2)
        def skipped(argv, log, *args, **kwargs):
            log.write_text('one; 1 sec\n')
            return 'skipped-update'
        run2 = self.root / 'case2'
        run2.mkdir()
        with patch.object(self.agent, 'command', side_effect=skipped), patch.object(self.agent, 'update_waiting', return_value=False):
            self.agent.test_perf_stage(run2, manifest)
        self.assertEqual(self.agent.perf_target('perf_release'), 2)
        run3 = self.root / 'case3'
        run3.mkdir()
        with patch.object(self.agent, 'command', side_effect=ta.CommandFailure('crash')), patch.object(self.agent, 'stop_children'):
            with self.assertRaises(ta.CommandFailure):
                self.agent.test_perf_stage(run3, manifest)
        self.assertEqual(self.agent.perf_target('perf_release'), 2)

    def test_perf_targets_persist_per_variant_and_mode(self):
        """Successful result counts persist separately across actual execution modes."""
        log = self.root / 'perf.log'
        log.write_text('a; 1 sec\nb; 2 ms\nTOTAL; 65.23 min\npartial; 3 sec')
        self.assertEqual(self.agent.perf_target('perf_release_avx2'), 299)
        self.agent.save_perf_target('perf_release_avx2', log)
        self.assertEqual(self.agent.perf_target('perf_release_avx2'), 2)
        self.assertEqual(self.agent.perf_target('perf_debug_avx2'), 299)
        self.assertTrue((self.agent.home / 'perf-test-targets.cache' / 'perf_release_avx2--normal-normal.json').exists())
        self.agent.args.pedantic = True
        self.assertEqual(self.agent.perf_target('perf_release_avx2'), 299)
        self.agent.save_perf_target('perf_debug_avx2', log)
        self.assertTrue((self.agent.home / 'perf-test-targets.cache' / 'perf_debug_avx2--pedantic-fast.json').exists())
        log.write_text('header only\n')
        self.agent.save_perf_target('perf_debug_avx2', log)
        self.assertEqual(self.agent.perf_target('perf_debug_avx2'), 2)
        self.agent.perf_target_path('perf_debug_avx2').write_text('broken')
        self.assertEqual(self.agent.perf_target('perf_debug_avx2'), 299)

    def test_perf_progress_ignores_blank_and_rotates(self):
        """Only completed timing lines count, and reports rotate across active variants."""
        for name in ('perf_release', 'perf_release_avx2'):
            directory = self.root / name
            directory.mkdir()
            (directory / 'perf.log').write_text(
                'BitMagic Library\n\nSIMD code = 8\n\nfirst; 4.924 sec\n\n'
                'InterpolativeCodingTest() OK\nsecond ; 1 min\nTOTAL; 65.23 min\nunfinished; 2 sec')
        self.agent.perf_logs = {1: self.root / 'perf_release' / 'perf.log',
                                2: self.root / 'perf_release_avx2' / 'perf.log'}
        self.agent.next_perf_report = 0
        with patch.object(ta.time, 'monotonic', return_value=100), \
             patch.object(self.agent, 'sound') as sound:
            self.agent.report_perf_progress()
            sound.assert_called_once_with('perf-progress', workers=('perf_release', 2, 'target', 299))
            self.agent.report_perf_progress()
            self.assertEqual(sound.call_count, 1)
            self.agent.next_perf_report = 0
            self.agent.report_perf_progress()
            sound.assert_called_with('perf-progress', workers=('perf_release_avx2', 2, 'target', 299))
        output = (self.agent.home / 'agent.log').read_text()
        self.assertIn('perf_release | 2 completed | approximately 1% of test elements | target 299 | last: second ; 1 min', output)
        self.assertNotIn('unfinished; 2 sec', output)

    def test_build_progress_counts_both_logs_once(self):
        """Concurrent heartbeat reports observe both logs without double counting."""
        logs = [self.root / 'build-perf.log', self.root / 'build-stress.log']
        for path in logs:
            path.write_text('x.cpp:1: warning: synthetic\n')
        self.agent.build_logs = logs
        self.agent.args.sound_theme = 'steampunk'
        self.agent.next_build_report = 0
        with patch.object(self.agent, 'sound') as sound:
            self.agent.build_progress(logs[0])
            self.agent.build_progress(logs[1])
            sound.assert_called_once_with('build-warning', workers=(2, 0, 0, 0, 0))
        self.assertEqual(self.agent.build_warnings.count, 2)

    def test_build_progress_tracks_targets_and_increases_interval(self):
        """Snapshots count completed files and each report adds ten seconds."""
        log = self.root / 'build-perf.log'
        log.write_text('')
        perf = [self.root / 'perf1', self.root / 'perf2']
        stress = [self.root / 'stress1', self.root / 'stress2', self.root / 'stress3']
        for path in (perf[0], stress[0], stress[1]):
            path.write_text('ready')
            path.chmod(0o755)
        self.agent.build_targets = {'perf': perf, 'stress': stress}
        self.agent.args.sound_theme = 'steampunk'
        self.agent.next_build_report = 60
        with patch.object(self.agent, 'sound') as sound, \
             patch.object(ta.time, 'monotonic') as clock:
            clock.return_value = 60
            self.agent.build_progress(log)
            sound.assert_called_with('build-clear', workers=(0, 1, 1, 2, 1))
            self.assertEqual(self.agent.next_build_report, 130)
            clock.return_value = 129
            self.agent.build_progress(log)
            self.assertEqual(sound.call_count, 1)
            clock.return_value = 130
            self.agent.build_progress(log)
            self.assertEqual(self.agent.next_build_report, 210)
        self.assertIn('perf: 1 ready, 1 pending | stress: 2 ready, 1 pending',
                      (self.agent.home / 'agent.log').read_text())

    def test_running_job_polls_real_remote(self):
        """A commit arriving during a long job is detected without changing its checkout."""
        import threading
        import time
        remote = self.root / 'origin'
        checkout = self.root / 'checkout'
        remote.mkdir()
        def git(directory, *args):
            """Execute Git in a temporary repository."""
            return subprocess.check_output(['git', '-C', str(directory), *args],
                                           stderr=subprocess.DEVNULL, text=True).strip()
        git(remote, 'init', '-b', 'master')
        git(remote, 'config', 'user.name', 'Fixture')
        git(remote, 'config', 'user.email', 'fixture@example.invalid')
        (remote / 'source').write_text('one')
        git(remote, 'add', '.')
        git(remote, 'commit', '-m', 'first')
        subprocess.check_call(['git', 'clone', '-q', str(remote), str(checkout)])
        self.agent.repo = checkout
        self.agent.commit = git(checkout, 'rev-parse', 'HEAD')
        self.agent.args.poll_minutes = .001
        self.agent.next_remote_poll = 0
        self.agent.stress_stop_file = self.root / 'stop'
        ready = self.root / 'ready'
        def publish():
            """Advance the remote after the running job has started."""
            deadline = time.monotonic() + 5
            while not ready.exists() and time.monotonic() < deadline:
                time.sleep(.01)
            if ready.exists():
                (remote / 'source').write_text('two')
                git(remote, 'commit', '-am', 'second')
        publisher = threading.Thread(target=publish)
        publisher.start()
        try:
            self.agent.command(['bash', '-c', 'echo START  -ll; touch "$1"; sleep 11; echo PASS   -ll',
                                'job', str(ready)], self.root / 'runner.log')
            publisher.join(timeout=5)
            self.assertEqual(self.agent.pending_tip, git(remote, 'rev-parse', 'HEAD'))
            self.assertEqual(git(checkout, 'rev-parse', 'HEAD'), self.agent.commit)
            self.assertTrue(self.agent.stress_stop_file.exists())
        finally:
            publisher.join(timeout=5)

    def test_runner_drains_active_group_on_update(self):
        """A stop request prevents queued groups starting and lets the active one finish."""
        import shutil
        import time
        runner = self.root / 'run_all_pl.sh'
        shutil.copy2(Path(__file__).resolve().parents[1] / 'stress/run_all_pl.sh', runner)
        worker = self.root / 'worker.sh'
        worker.write_text('#!/bin/bash\necho "$1" >> started\nsleep 1\necho "$1" >> finished\n')
        worker.chmod(0o755)
        stop = self.root / 'stop'
        proc = subprocess.Popen(['bash', str(runner), '--binary', './worker.sh',
                                 '--jobs', '1', '--stop-file', str(stop), '-ll', '-s'],
                                cwd=self.root, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        try:
            deadline = time.monotonic() + 5
            while not (self.root / 'started').exists() and time.monotonic() < deadline:
                time.sleep(.01)
            self.assertTrue((self.root / 'started').exists())
            stop.touch()
            _, stderr = proc.communicate(timeout=10)
            self.assertEqual(proc.returncode, 75, stderr.decode())
            started = (self.root / 'started').read_text().splitlines()
            self.assertEqual(len(started), 1)
            self.assertEqual((self.root / 'finished').read_text().splitlines(), started)
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait()

    def test_existing_runner(self):
        """The real stress runner accepts the wrapper interface and records group logs."""
        import shutil
        runner = self.root / 'run_all_pl.sh'
        shutil.copy2(Path(__file__).resolve().parents[1] / 'stress/run_all_pl.sh', runner)
        worker = self.root / 'worker.sh'
        worker.write_text('#!/bin/bash\nexit 0\n')
        worker.chmod(0o755)
        self.agent.command(['bash', str(runner), '--binary', './worker.sh',
                            '--jobs', '2', '--fail-fast', '-ll', '-s'],
                           self.root / 'runner.log')
        self.assertEqual(len(list(self.root.glob('logs/parallel/worker.sh/*.log'))), 2)

    def test_interrupt_stops_children(self):
        """SIGINT exits 130 and prevents a descendant from completing its work."""
        import signal
        import time
        marker = self.root / 'survived'
        ready = self.root / 'ready'
        code = (
            'import sys; sys.path.insert(0, ' + repr(str(Path(__file__).parent.resolve())) + '); '
            'import tagent; '
            'sys.argv=["tagent", "--no-sound", "--state-dir", ' + repr(str(self.root / 'interrupt-state')) + ']; '
            'tagent.Agent.run=lambda self: self.command(["bash", "-c", '
            + repr('touch ' + str(ready) + '; (sleep 2; touch ' + str(marker) + ') & wait') + ']); '
            'sys.exit(tagent.main())')
        proc = subprocess.Popen([sys.executable, '-c', code], stdout=subprocess.DEVNULL)
        try:
            deadline = time.monotonic() + 5
            while not ready.exists() and time.monotonic() < deadline:
                time.sleep(0.01)
            self.assertTrue(ready.exists())
            proc.send_signal(signal.SIGINT)
            self.assertEqual(proc.wait(timeout=10), 130)
            self.assertFalse(marker.exists())
            log = (self.root / 'interrupt-state' / 'agent.log').read_text()
            self.assertIn('SIGNAL SIGINT (2) received', log)
            self.assertIn('sender unavailable', log)
            self.assertIn('pid=', log)
            self.assertIn('ppid=', log)
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait()

    def test_termination_signals_are_reported(self):
        """SIGTERM and SIGHUP retain their identity and conventional exit codes."""
        import signal
        for sig in (signal.SIGTERM, signal.SIGHUP):
            state = self.root / sig.name
            ready = self.root / (sig.name + '.ready')
            code = (
                'import sys,time; sys.path.insert(0, ' + repr(str(Path(__file__).parent.resolve())) + '); '
                'import tagent; '
                'sys.argv=["tagent", "--no-sound", "--state-dir", ' + repr(str(state)) + ']; '
                'tagent.Agent.run=lambda self: (open(' + repr(str(ready)) + ', "w").close(), time.sleep(30)); '
                'sys.exit(tagent.main())')
            proc = subprocess.Popen([sys.executable, '-c', code], stdout=subprocess.DEVNULL)
            try:
                deadline = time.monotonic() + 5
                while not ready.exists() and time.monotonic() < deadline:
                    time.sleep(.01)
                self.assertTrue(ready.exists())
                proc.send_signal(sig)
                self.assertEqual(proc.wait(timeout=10), 128 + sig)
                self.assertIn('SIGNAL ' + sig.name, (state / 'agent.log').read_text())
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()

    def test_concurrent_log_entries_remain_intact(self):
        """Concurrent workers cannot interleave lines in the shared agent log."""
        def write(worker):
            for number in range(30):
                self.agent.say('worker={} entry={}'.format(worker, number))
        threads = [threading.Thread(target=write, args=(n,)) for n in range(8)]
        with patch('builtins.print'):
            for thread in threads:
                thread.start()
            for thread in threads:
                thread.join()
        lines = (self.agent.home / 'agent.log').read_text().splitlines()
        self.assertEqual(len(lines), 240)
        self.assertEqual(len(set(line[20:] for line in lines)), 240)

    def test_pedantic_matrix(self):
        """x86 pedantic perf includes debug/release for every SIMD suffix."""
        self.agent.arm = False
        self.agent.args.pedantic = True
        for suffix in ('sse2', 'sse42', 'avx2', '64'):
            for mode in ('debug', 'release'):
                self.assertIn('perf_' + mode + '_' + suffix, self.agent.builds('perf'))


if __name__ == '__main__':
    unittest.main()
