#!/usr/bin/env python3
"""Interactive rm guard for Linux, Bash and Python 3.6+ (standard library).

Upload to CANFAR. Run python3 -I -S canfar_rm_guard.py --install once.
Open a new interactive Bash and check that 'type -t rm' prints 'function'.
rm_preview prints all explicit targets and NEVER runs rm. Normal rm shows a
sample for large lists, then asks for the exact line suresuresure on /dev/tty.

This is an accident guard, not access control or a backup. External programs,
other shells, scripts and explicit paths to rm can bypass the Bash functions.
The metadata check cannot lock a shared filesystem against concurrent writes.
"""

import hashlib
import os
from pathlib import Path
import stat
import sys
import termios
import time

BASH_BLOCK = """
# >>> CANFAR interactive rm guard >>>
if [[ $- == *i* ]]; then
    unalias rm rm_preview 2>/dev/null || :
    function rm {
        command python3 -I -S "$HOME/.local/share/canfar-rm-guard/guard.py" confirm "$@"
    }
    function rm_preview {
        command python3 -I -S "$HOME/.local/share/canfar-rm-guard/guard.py" preview "$@"
    }
fi
# <<< CANFAR interactive rm guard <<<
"""

PHRASE = b"suresuresure\n"


def install():
    """Append only. Never replace an existing guard or truncate .bashrc."""
    home = Path.home()
    rc = home / ".bashrc"
    old = rc.read_bytes()
    block = BASH_BLOCK.encode("ascii")
    dest = home / ".local/share/canfar-rm-guard/guard.py"
    code = Path(__file__).read_bytes()
    if b"# >>> CANFAR interactive rm guard >>>" in old and block not in old:
        sys.exit("Existing guard block differs. Review ~/.bashrc before installing.")
    if dest.exists() and dest.read_bytes() != code:
        sys.exit("A different guard already exists at " + str(dest))
    if block in old and dest.exists():
        print("Already installed. Open a new Bash and run: type -t rm")
        return
    if block not in old:
        backup = home / (".bashrc.before-rm-guard." + time.strftime("%Y%m%d-%H%M%S"))
        with backup.open("xb") as out:
            os.fchmod(out.fileno(), 0o600)
            out.write(old)
        print("Original .bashrc saved as", backup)
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    if not dest.exists():
        with dest.open("xb") as out:
            os.fchmod(out.fileno(), 0o600)
            out.write(code)
    if block not in old:
        if rc.read_bytes() != old:
            sys.exit("Your .bashrc changed during installation. No block appended.")
        with rc.open("ab") as out:
            out.write(block)
    print("Installed. Open a new interactive Bash and run: type -t rm")
    print("The result should be 'function'.")


def parse(args):
    # Accept common GNU rm options. Put an explicit -- before all file names.
    aliases = {"--recursive": "r", "--force": "f", "--dir": "d",
               "--verbose": "v", "--interactive": "i",
               "--interactive=always": "i", "--interactive=once": "I",
               "--interactive=never": "", "--preserve-root": ""}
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
        parents[parent] = os.path.realpath(parent or ".")
    return os.path.join(parents[parent], leaf), st


def targets_for(names, force, out):
    targets, parents = {}, {}
    for name in names:
        try:
            full, _ = resolve(name, parents)
        except FileNotFoundError:
            if not force:
                raise
            continue  # Never pass a missing target to rm, even under -f.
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


def scan(targets, recursive, empty_dirs):
    # A stable order lets us compare each entry's identity and metadata again
    # after confirmation. No file contents are read. Never descend into links.
    digest = hashlib.sha256()
    parents = {}
    files = dirs = links = other = total = 0
    for full, name in targets.items():
        current, root_stat = resolve(name, parents)
        if current != full:
            raise ValueError("A target now resolves elsewhere: " + ascii(name))
        root = name.rstrip("/")
        stack = [root]
        while stack:
            p = stack.pop()
            st = root_stat if p == root else os.lstat(p)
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
                stack.extend(os.path.join(p, c) for c in sorted(children, reverse=True))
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
    before = scan(targets, recursive, empty_dirs)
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
    # The only deletion call. These are the same shell-expanded arguments.
    binary = "/bin/rm" if os.path.isfile("/bin/rm") else "/usr/bin/rm"
    os.execv(binary, ["rm"] + flags + ["--"] + list(targets.values()))


def main():
    if sys.argv[1:] == ["--install"]:
        install()
        return 0
    if len(sys.argv) < 2 or sys.argv[1] not in ("preview", "confirm"):
        sys.exit("Use --install, or call rm / rm_preview from interactive Bash.")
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
