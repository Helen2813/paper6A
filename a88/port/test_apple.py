"""Assembly and fallback tests. The actual macOS build also runs two native load checks."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import apple
from configure import write_exe


class Toolchain(unittest.TestCase):
    def setUp(self):
        self.cfg = dict(source='active', strategy='sdk', compiler='/SDK tools/clang++',
                        developer='', sdk='/SDKs/Mac OS.sdk', version='test', headers='')

    def test_replace_legacy_sysroots(self):
        args = apple.args_for(['-isysroot', 'old', '--sysroot=other', '-isysroot/ancient',
                               '-march=native', '-std=c++17', '-shared', 'direct.cpp'], self.cfg)
        self.assertEqual(args[:3], ['-isysroot', self.cfg['sdk'], '-stdlib=libc++'])
        self.assertEqual(args.count('-isysroot'), 1)
        self.assertTrue(all(a not in args for a in ['old','-march=native','-shared']))
        self.assertIn('-dynamiclib', args)
        self.assertIn('functional', args)
        self.assertIn('-std=c++17', args)

    def test_wheel_link(self):
        tail = ['-bundle','-undefined','dynamic_lookup','direct.o','-o','_direct.so']
        args = apple.args_for(tail, dict(self.cfg,headers='/sdk/h'))
        self.assertEqual(args[3:],tail)
        self.assertNotIn('-dynamiclib', args)

    def test_explicit_headers(self):
        c = dict(self.cfg, headers='/sdk/libcxx')
        args = apple.args_for(['-c','input.cpp'],c)
        self.assertIn('-nostdinc++',args)
        self.assertEqual(args[args.index('-isystem')+1],c['headers'])

    def test_fail_closed_and_recover(self):
        bad = subprocess.CalledProcessError(1, 'clang++', stderr="'functional' file not found")
        good = dict(self.cfg, headers='/SDK tools/c++/v1', strategy='sdk-libcxx')
        with tempfile.TemporaryDirectory() as d:
            b = Path(d)
            with patch.object(apple,'probe',side_effect=[bad,None,bad]),patch('builtins.print'):
                apple.install_apple(b, '/probe', write_exe, [self.cfg,good])
                self.assertEqual(json.loads((b/'apple.json').read_text()),dict(good, available=['test'], attempts=[['active','test','sdk','headers']]))
                self.assertTrue((b/'g++').exists())
                with self.assertRaises(SystemExit):
                    apple.install_apple(b, '/probe', write_exe, [self.cfg])
                self.assertFalse((b/'g++').exists())
                self.assertEqual(json.loads((b/'apple.json').read_text())['failed'][0][-1],'headers')


    def test_numeric_inventory_resolved_aliases(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for v in ['26.5','26.10','27.0','15.1','26.0']:
                lib = root/('MacOSX'+v+'.sdk')/'usr/lib'
                lib.mkdir(parents=True)
                (lib/'libSystem.tbd').touch()
                if v != '26.0':
                    (lib/'libc++.tbd').touch()
            (root/'MacOSX.sdk').symlink_to('MacOSX27.0.sdk', target_is_directory=True)
            (root/'MacOSX26.sdk').symlink_to('MacOSX26.5.sdk',target_is_directory=True)
            (root/'MacOSX15.sdk').symlink_to('missing',target_is_directory=True)
            inv = apple.sdk_inventory([root], root/'MacOSX.sdk', '27.0', 26)
            self.assertEqual([v for _,v in inv], ['26.10','26.5','15.1','27.0'])
            self.assertEqual(apple.sdk_inventory([root], host_major=27)[0][1],'27.0')

    def test_sdk_pinned_for_bundle_and_dylib(self):
        c = dict(self.cfg, linker='/dev tools/bin/ld')
        flags = ['-Wl,-syslibroot,/obsolete', '-Xlinker', '-syslibroot', '-Xlinker', '/old']
        for mode in ('-bundle', '-shared'):
            a = apple.args_for(flags+[mode, 'input.o'], c)
            self.assertIn('-B/dev tools/bin', a)
            self.assertIn('-Wl,-syslibroot,' + c['sdk'], a)
            self.assertNotIn('obsolete', str(a))
            self.assertNotIn('/old', str(a))
            self.assertEqual(apple.environment(c)['SDKROOT'],c['sdk'])
            self.assertIn('-dynamiclib' if mode=='-shared' else mode,a)

    def test_tapi_does_not_retry_headers_on_same_pair(self):
        err = subprocess.CalledProcessError(1, 'ld', stderr=(
            'ld: multiple errors: tapi error: malformed file\nlibSystem.B.tbd:4:20: '
            'error: unknown architecture arm64e.x1-macos, arm64e.x1-maccatalyst'))
        active = dict(self.cfg, version='27.0')
        fallback = dict(active, version='26.5', sdk='/other.sdk')
        alt = dict(active, headers='/SDK tools/c++/v1', strategy='sdk-libcxx')
        with tempfile.TemporaryDirectory() as d, patch('builtins.print'):
            root = Path(d)
            with patch.object(apple, 'probe', side_effect=[err,None]) as probe:
                apple.install_apple(root,'/probe',write_exe,[active,alt,fallback])
                self.assertEqual(probe.call_count,2)
            info=json.loads((root/'apple.json').read_text())
            self.assertEqual(info['available'],['27.0','26.5'])
            self.assertEqual(info['attempts'][0][-1],'tapi_arch')
            self.assertEqual(info['version'],'26.5')
            with patch.object(apple,'probe',side_effect=err):
                with self.assertRaises(SystemExit):
                    apple.install_apple(root,'/probe',write_exe,[active,alt])
            self.assertFalse((root/'g++').exists())
            info=json.loads((root/'apple.json').read_text())
            self.assertEqual(len(info['failed']),1)
            self.assertNotIn('compiler',info)


if __name__=='__main__':
    unittest.main()
