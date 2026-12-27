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
                self.assertEqual(json.loads((b/'apple.json').read_text()),good)
                self.assertTrue((b/'g++').exists())
                with self.assertRaises(SystemExit):
                    apple.install_apple(b, '/probe', write_exe, [self.cfg])
                self.assertFalse((b/'g++').exists())
                self.assertEqual(json.loads((b/'apple.json').read_text())['failed'][0][-1],'headers')


if __name__=='__main__':
    unittest.main()
