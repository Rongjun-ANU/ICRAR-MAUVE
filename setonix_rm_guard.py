#!/usr/bin/env python3
"""Interactive Bash rm guard for Setonix. Based on canfar_rm_guard.py.

Run /usr/bin/python3 -I -S ~/setonix_rm_guard.py --install once.
In a new login, 'type -t rm' and 'type -t rm_preview' should print 'function'.
Use rm_preview -rf -- path to check a selection. Only rm can delete, after
the exact line suresuresure on /dev/tty and a second metadata check.
Use --uninstall to remove just this Bash block, then start a fresh login.

The guard covers interactive Bash only. Scripts, Slurm jobs, external tools
and direct calls to /bin/rm bypass it. Shared trees can change even after
the second scan. Avoid removing trees while jobs are writing to them.
"""

import hashlib
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import termios
import time

BASH_BLOCK = b"""
# >>> Setonix interactive rm guard >>>
if [[ $- == *i* ]]; then
    unalias rm rm_preview 2>/dev/null || :
    function rm {
        command /usr/bin/python3 -I -S "$HOME/.local/share/setonix-rm-guard/guard.py" confirm "$@"
    }
    function rm_preview {
        command /usr/bin/python3 -I -S "$HOME/.local/share/setonix-rm-guard/guard.py" preview "$@"
    }
fi
# <<< Setonix interactive rm guard <<<
"""

PHRASE = b"suresuresure\n"


def protected_paths():
    """Block these directory operands and their ancestors, before any walk."""
    home = Path.home().resolve()
    roots = [home]
    for project in ("pawsey1308", "pawsey0807"):
        roots.extend([Path("/scratch") / project / home.name,
                      Path("/software/projects") / project / home.name])
    for tree in ("mauve", "mauve_backup", "mauve_backupp"):
        roots.append(Path("/scratch/pawsey1308") / tree / "products")
    return {str(p) for root in roots for p in (root, *root.parents)}


def install(remove=False):
    """Keep an exact backup. Refuse ambiguous edits and replace the rc atomically."""
    home = Path.home()
    rc = home / ".bashrc"
    meta = rc.lstat()
    if (not stat.S_ISREG(meta.st_mode) or meta.st_nlink != 1 or
            meta.st_uid != os.getuid()):
        sys.exit("Expected a regular ~/.bashrc owned by you with no other links.")
    old = rc.read_bytes()
    installed = BASH_BLOCK in old
    if old.count(b"Setonix interactive rm guard") != (2 if installed else 0):
        sys.exit("Unexpected or duplicate guard markers. Review ~/.bashrc.")
    if remove:
        updated = old.replace(BASH_BLOCK, b"")
    else:
        updated = old if installed else old + BASH_BLOCK
    subprocess.run(["/bin/bash", "--noprofile", "--norc", "-n"],
                   input=updated, env={}, check=True)
    if not remove:
        dest = home / ".local/share/setonix-rm-guard/guard.py"
        code = Path(__file__).read_bytes()
        dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        if dest.parent.is_symlink() or dest.is_symlink():
            sys.exit("Refusing a symlink in the guard installation.")
        if dest.exists():
            if not dest.is_file() or dest.read_bytes() != code:
                sys.exit("A different guard already exists at " + str(dest))
        else:
            with dest.open("xb") as out:
                os.fchmod(out.fileno(), 0o600)
                out.write(code)
    if updated == old:
        print("Guard block already absent." if remove else "Already installed.")
        return
    prefix = ".bashrc.before-setonix-rm-guard." + time.strftime("%Y%m%d-%H%M%S.")
    with tempfile.NamedTemporaryFile(dir=str(home), prefix=prefix, delete=False) as backup:
        backup.write(old)
    print("Original .bashrc saved as", backup.name)
    with tempfile.NamedTemporaryFile(dir=str(home), prefix=".bashrc.stage.", delete=False) as tmp:
        tmp.write(updated)
        os.fchmod(tmp.fileno(), stat.S_IMODE(meta.st_mode))
    now = rc.lstat()
    if (now.st_ino != meta.st_ino or now.st_ctime_ns != meta.st_ctime_ns or
            rc.read_bytes() != old):
        sys.exit("Your .bashrc changed during installation. Left it unchanged.")
    os.replace(tmp.name, str(rc))
    print("Guard block removed." if remove else "Installed.")
    print("Start a new interactive Bash and check 'type -t rm' and 'type -t rm_preview'.")


def parse(args):
    # Accept common GNU rm options. Put an explicit -- before all file names.
    aliases = {"--recursive": "r", "--force": "f", "--dir": "d",
               "--verbose": "v", "--interactive": "i",
               "--interactive=always": "i", "--interactive=once": "I",
               "--interactive=never": "", "--preserve-root": "",
               "--one-file-system": ""}
    flags, paths, letters = [], [], ""
    end = False
    for word in args:
        if end:
            paths.append(word)
        elif word == "--":
            end = True
        elif word.startswith("-") and word != "-":
            if paths:
                raise ValueError("Put options first. Use -- before dash-prefixed names.")
            if word in aliases:
                letters += aliases[word]
            elif all(ch in "firdRIv" for ch in word[1:]):
                letters += word[1:]
            else:
                raise ValueError("Unsupported option " + ascii(word) +
                                 ". Use -- before a file name starting with a dash.")
            flags.append(word)
        else:
            paths.append(word)
    force = False
    for ch in letters:
        if ch in "fiI":
            force = ch == "f"
    if not paths and not force:
        raise ValueError("Missing operand. Example: rm_preview -rf -- my_directory")
    return flags, paths, "r" in letters or "R" in letters, "d" in letters, force


def human(n):
    if n < 1024:
        return "{:,} B".format(n)
    size = float(n)
    for unit in ("KiB", "MiB", "GiB", "TiB", "PiB", "EiB"):
        size /= 1024
        if size < 1024:
            break
    return "{:,.2f} {} ({:,} bytes)".format(size, unit, n)


def resolve(name, parents):
    # Resolve parent symlinks, not the last entry (rm unlinks a final symlink).
    p = name.rstrip("/")
    parent, leaf = os.path.split(p)
    if leaf in ("", ".", ".."):
        raise ValueError("Refusing root, empty name, . or ..: " + ascii(name))
    st = os.lstat(p)
    if name.endswith("/") and not stat.S_ISDIR(st.st_mode):
        raise ValueError("Trailing slash on a symlink or non-directory: " + ascii(name))
    # Thousands of FITS files often share a parent. Cache its resolution
    # within this pass only, so the confirmation check starts from scratch.
    if parent not in parents:
        parents[parent] = str(Path(parent or ".").resolve(strict=True))
    return os.path.join(parents[parent], leaf), st


def targets_for(names, force, out):
    targets, parents = {}, {}
    protected = protected_paths()
    for name in names:
        try:
            full, _ = resolve(name, parents)
        except FileNotFoundError:
            if not force:
                raise
            continue  # Never pass a missing target to rm, even under -f.
        if full in protected:
            raise ValueError("Protected Setonix path: " + ascii(full) +
                             ". Select specific entries inside it instead.")
        targets.setdefault(full, name)
    if len(targets) < len(names):
        print("Skipped {:,} missing or duplicate arguments.".format(
            len(names) - len(targets)), file=out)
    # Refuse overlapping directory operands to avoid counting a subtree twice.
    for full in targets:
        parent = os.path.dirname(full)
        while parent != "/":
            if parent in targets:
                raise ValueError("Overlapping targets: " + ascii(parent) + " and " + ascii(full))
            parent = os.path.dirname(parent)
    return targets


def show_paths(targets, preview, out):
    paths = list(targets)
    n = len(paths)
    print("Existing top-level targets after expansion: {:,}".format(n), file=out)
    if n > 1:
        base = os.path.commonpath(paths)
        buckets = {}
        for p in paths:
            parts = os.path.relpath(p, base).split(os.sep, 1)
            key = parts[0] + "/" if len(parts) == 2 else "(direct entries)"
            buckets[key] = buckets.get(key, 0) + 1
        if len(buckets) > 1:
            print("Target counts under " + ascii(base), file=out)
            for key, count in sorted(buckets.items(), key=lambda x: -x[1])[:12]:
                print("  {:>9,}  {}".format(count, ascii(key)), file=out)
            if len(buckets) > 12:
                print("  ... {} more groups".format(len(buckets) - 12), file=out)
    print("Target paths (absolute, with parent symlinks resolved)", file=out)
    for i, p in enumerate(paths):
        if not preview and n > 16 and 8 <= i < n - 8:
            if i == 8:
                print("  ... {:,} omitted. Use rm_preview to list all.".format(n - 16), file=out)
            continue
        print("  " + ascii(p), file=out)


def show_breakdown(groups, preview, out):
    if not groups:
        return
    print("Immediate subdirectories and direct entries (including descendants)", file=out)
    rows = sorted(groups.items(), key=lambda item: (-item[1][1], item[0]))
    for name, (entries, size) in (rows if preview else rows[:12]):
        print("  {:>9,} entries  {}  {}".format(entries, human(size), ascii(name)), file=out)
    if not preview and len(rows) > 12:
        print("  ... {:,} more groups. Use rm_preview for all.".format(len(rows) - 12), file=out)


def scan(targets, recursive, empty_dirs, groups=None):
    # A stable order lets us compare each entry's identity and metadata again
    # after confirmation. No file contents are read. Never descend into links.
    digest = hashlib.sha256()
    parents = {}
    files = dirs = links = other = total = 0
    for full, name in targets.items():
        current, root_stat = resolve(name, parents)
        if current != full:
            raise ValueError("A target now resolves elsewhere: " + ascii(name))
        # Use the same absolute paths for traversal and exec. If a parent
        # symlink changes later, it cannot redirect the final rm command.
        root = full
        if not os.path.samestat(root_stat, os.lstat(root)):
            raise ValueError("A target changed while resolving: " + ascii(name))
        stack = [(root, None)]
        while stack:
            p, group = stack.pop()
            st = root_stat if p == root else os.lstat(p)
            if st.st_dev != root_stat.st_dev:
                raise ValueError("Refusing to cross a filesystem boundary: " + ascii(p))
            if groups is not None and p != root:
                if group is None:
                    group = os.path.basename(p) + "/" if stat.S_ISDIR(st.st_mode) else "(direct entries)"
                row = groups.setdefault(group, [0, 0])
                row[0] += 1
                if stat.S_ISREG(st.st_mode):
                    row[1] += st.st_size
            digest.update(ascii((p, st.st_dev, st.st_ino, st.st_mode, st.st_size,
                                 st.st_mtime_ns, st.st_ctime_ns)).encode("ascii"))
            if stat.S_ISREG(st.st_mode):
                files += 1
                total += st.st_size
            elif stat.S_ISLNK(st.st_mode):
                links += 1
            elif stat.S_ISDIR(st.st_mode):
                if not recursive and not empty_dirs:
                    raise ValueError("Directory without -r or -d: " + ascii(p))
                dirs += 1
                children = os.listdir(p)
                if not recursive and children:
                    raise ValueError("Directory is not empty: " + ascii(p))
                stack.extend((os.path.join(p, c), group) for c in sorted(children, reverse=True))
            else:
                other += 1
    return digest.digest(), files, dirs, links, other, total


def run(args, preview, out):
    flags, names, recursive, empty_dirs, force = parse(args)
    print("\n" + ("PREVIEW ONLY" if preview else "WARNING: PERMANENT DELETION") +
          "   rm " + " ".join(flags), file=out)
    print("Working directory: " + ascii(os.getcwd()), file=out)
    print("Checking {:,} path arguments ...".format(len(names)), file=out, flush=True)
    targets = targets_for(names, force, out)
    if not targets:
        print("No existing targets. Nothing to remove.", file=out)
        return 0
    show_paths(targets, preview, out)
    print("Scanning metadata ... Ctrl-C cancels.", file=out, flush=True)
    groups = {} if len(targets) == 1 and recursive else None
    before = scan(targets, recursive, empty_dirs, groups)
    show_breakdown(groups, preview, out)
    _, files, dirs, links, other, total = before
    print("Files: {:,}   Directories: {:,}   Symlinks: {:,}   Other: {:,}".format(
        files, dirs, links, other), file=out)
    print("Logical file size: " + human(total), file=out)
    if preview:
        print("Preview complete. Nothing deleted.", file=out)
        return 0
    with open("/dev/tty", "rb", buffering=0) as tty:
        # Discard input queued during the scan. A pipe cannot supply approval.
        termios.tcflush(tty.fileno(), termios.TCIFLUSH)
        print("Type suresuresure to delete, or press Enter to cancel: ",
              end="", file=out, flush=True)
        if tty.readline() != PHRASE:
            print("Cancelled. Nothing deleted.", file=out)
            return 1
    print("Checking for changes before deletion ...", file=out, flush=True)
    if scan(targets, recursive, empty_dirs) != before:
        raise ValueError("Targets changed during confirmation. Run a new preview.")
    # The only deletion call. Skip vanished -f operands even if recreated.
    os.execv("/bin/rm", ["rm"] + flags + ["--"] + list(targets))


def main():
    if sys.argv[1:] in (["--install"], ["--uninstall"]):
        install(remove=sys.argv[1] == "--uninstall")
        return 0
    if len(sys.argv) < 2 or sys.argv[1] not in ("preview", "confirm"):
        sys.exit("Use --install or --uninstall, or call rm / rm_preview from interactive Bash.")
    try:
        if sys.argv[1] == "preview":
            return run(sys.argv[2:], True, sys.stdout)
        with open("/dev/tty", "w", encoding="ascii", errors="backslashreplace") as out:
            return run(sys.argv[2:], False, out)
    except KeyboardInterrupt:
        print("\nCancelled. Nothing deleted.", file=sys.stderr)
        return 130
    except (OSError, ValueError, termios.error) as exc:
        print("rm guard stopped: {}\nNothing deleted.".format(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
