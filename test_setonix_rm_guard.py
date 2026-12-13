"""Run with python3 -I -S -B test_setonix_rm_guard.py. All targets are disposable."""

from contextlib import redirect_stdout
from io import StringIO
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch, mock_open

sys.path.insert(0, str(Path(__file__).absolute().parent))
import setonix_rm_guard as guard


class GuardTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        self.home = self.base / "rhuang"
        self.home.mkdir()
        home = patch.dict(os.environ, HOME=str(self.home))
        home.start()
        self.addCleanup(home.stop)
        self.tree = self.home / "working files"
        self.tree.mkdir()
        self.data = self.tree / "-object.fits"
        self.data.write_bytes(b"abc")
        self.out = StringIO()
        execute = patch.object(guard.os, "execv")
        self.execute = execute.start()
        self.addCleanup(execute.stop)

    def confirm(self, answer, *args):
        with patch("builtins.open", mock_open()) as opened, patch.object(guard.termios, "tcflush"):
            opened.return_value.readline.side_effect = answer
            return guard.run(list(args), False, self.out)

    def test_pawsey_roots_and_ancestors(self):
        paths = guard.protected_paths()
        for tree in ("mauve", "mauve_backup", "mauve_backupp"):
            root = "/scratch/pawsey1308/" + tree
            self.assertIn(root, paths)
            self.assertIn(root + "/products", paths)
            self.assertNotIn(root + "/products/one_run", paths)
        for project in ("pawsey0807", "pawsey1308"):
            for prefix in ("/scratch/", "/software/projects/"):
                self.assertIn(prefix + project, paths)
                self.assertIn(prefix + project + "/rhuang", paths)
        self.assertIn(str(self.home), paths)

    def test_protected_and_mixed_selection_stop_before_walk(self):
        alias = self.base / "alias"
        alias.symlink_to(self.base)
        with patch.object(guard, "scan") as scan:
            for name in (self.home, self.base, alias / "rhuang", self.tree / ".." / ".." / "rhuang"):
                with self.assertRaisesRegex(ValueError, "Protected Setonix path"):
                    guard.run(["-rf", str(self.data), str(name) + "/"], False, self.out)
            scan.assert_not_called()
        self.execute.assert_not_called()

    def test_recursive_preview_includes_groups_and_does_not_follow_links(self):
        group = self.tree / "run"
        group.mkdir()
        (group / "image").write_bytes(b"a" * 1024)
        (group / "link").symlink_to(self.home)
        (self.tree / "broken").symlink_to(self.base / "missing")
        with patch("builtins.open", side_effect=AssertionError("unexpected prompt")):
            self.assertEqual(guard.run(["-rf", "--", str(self.tree)], True, self.out), 0)
        for expected in ("Files: 2   Directories: 2   Symlinks: 2", "1,027 bytes",
                         "1,024 bytes)  'run/'", "3 B  '(direct entries)'", "Nothing deleted"):
            self.assertIn(expected, self.out.getvalue())
        self.execute.assert_not_called()

    def test_invalid_ambiguous_or_overlapping_paths(self):
        link = self.home / "link"
        link.symlink_to(self.tree)
        for args in (["-rf", "/"], ["-rf", "."], ["-rf", ".."], ["-r", str(link) + "/"],
                     ["--no-preserve-root", str(self.data)], [str(self.data), "-f"],
                     ["-rf", str(self.tree), str(self.data)], ["-d", str(self.tree)],
                     [str(self.tree)], ["-r", str(self.home / "missing")]):
            with self.subTest(args=args), self.assertRaises((ValueError, FileNotFoundError)):
                guard.run(args, False, self.out)
        self.execute.assert_not_called()

    def test_exact_terminal_line_required_even_when_forced(self):
        for bad in (b"", b"\n", b"yes\n", b"suresuresure \n", b"suresuresure"):
            self.assertEqual(self.confirm([bad], "-rf", str(self.tree)), 1)
        self.execute.assert_not_called()

    def test_only_checked_operands_are_passed_to_rm(self):
        missing = self.tree / "missing"
        link = self.home / "link"
        link.symlink_to(self.tree)
        def approve():
            missing.touch()
            return b"suresuresure\n"
        self.confirm(approve, "-f", "--", str(missing), str(self.data),
                     str(link / self.data.name), str(link))
        self.execute.assert_called_once_with("/bin/rm", ["rm", "-f", "--", str(self.data), str(link)])

    def test_change_during_prompt_cancels(self):
        def change():
            self.data.write_bytes(b"changed")
            return b"suresuresure\n"
        with self.assertRaisesRegex(ValueError, "Targets changed"):
            self.confirm(change, "-rf", str(self.tree))
        self.execute.assert_not_called()

    def test_parent_link_retargeted_during_prompt_cancels(self):
        link = self.home / "link"
        link.symlink_to(self.tree)
        (self.home / self.data.name).write_bytes(b"abc")
        def move_link():
            link.unlink()
            link.symlink_to(self.home)
            return b"suresuresure\n"
        with self.assertRaisesRegex(ValueError, "resolves elsewhere"):
            self.confirm(move_link, "-f", str(link / self.data.name))
        self.execute.assert_not_called()

    def test_install_backup_reinstall_and_remove_preserves_later_edits(self):
        rc = self.home / ".bashrc"
        old = b"# original with no final newline"
        rc.write_bytes(old)
        rc.chmod(0o640)
        with redirect_stdout(self.out):
            guard.install()
            guard.install()
        installed = self.home / ".local/share/setonix-rm-guard/guard.py"
        self.assertEqual(installed.read_bytes(), Path(guard.__file__).read_bytes())
        self.assertEqual(stat.S_IMODE(installed.stat().st_mode), 0o600)
        self.assertEqual(stat.S_IMODE(rc.stat().st_mode), 0o640)
        self.assertEqual(rc.read_bytes(), old + guard.BASH_BLOCK)
        backups = list(self.home.glob(".bashrc.before-setonix-rm-guard.*"))
        self.assertEqual(len(backups), 1)
        self.assertEqual(backups[0].read_bytes(), old)
        self.assertEqual(stat.S_IMODE(backups[0].stat().st_mode), 0o600)
        for flags, expected in (("-ic", b"function\nfunction\n"), ("-c", b"file\n")):
            result = subprocess.run(["/bin/bash", "--noprofile", "--norc", flags,
                                     'source "$HOME/.bashrc"; type -t rm; type -t rm_preview || :'],
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
            self.assertEqual(result.stdout, expected)
        extra = b"\n# later change\n"
        rc.write_bytes(rc.read_bytes() + extra)
        with redirect_stdout(self.out):
            guard.install(remove=True)
        self.assertEqual(rc.read_bytes(), old + extra)

    def test_installer_refuses_conflicts(self):
        rc = self.home / ".bashrc"
        rc.symlink_to(self.data)
        with self.assertRaises(SystemExit):
            guard.install()
        rc.unlink()
        for bad in (guard.BASH_BLOCK * 2, guard.BASH_BLOCK.replace(b"preview", b"changed")):
            rc.write_bytes(bad)
            with self.assertRaises(SystemExit):
                guard.install()
            self.assertEqual(rc.read_bytes(), bad)
        rc.write_bytes(b"# unchanged\n")
        dest = self.home / ".local/share/setonix-rm-guard/guard.py"
        dest.parent.mkdir(parents=True)
        dest.write_bytes(b"other")
        with self.assertRaises(SystemExit):
            guard.install()
        self.assertEqual(rc.read_bytes(), b"# unchanged\n")
        self.assertEqual(dest.read_bytes(), b"other")


if __name__ == "__main__":
    unittest.main(verbosity=2)
