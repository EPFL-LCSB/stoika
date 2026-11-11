"""Shared runner for the STRATA paper figure and table scripts.

Every ``fig*.py`` and ``table*.py`` script in this folder names the producer
chain that drew the version printed in the paper and calls :func:`main`. The
runner never solves an optimization problem; it only redraws from recorded
results.

How a script runs
-----------------
1. A private work tree is created under ``<out-dir>/_work``. Its ``scripts/``
   folder holds a fresh copy of this folder (the figure scripts and ``_lib/``,
   which holds all drawing code); ``results/``,
   ``data/``, ``models/`` come from ``--data-root`` (by default ``data/archive/``,
   where the Zenodo data archive is unpacked); ``src/``, ``configs/``, ``docs/`` and
   ``thesis/`` come from the code checkout. ``figures/`` starts empty, so every
   drawing is regenerated from recorded results rather than copied.
2. Linked folders are copy-on-write: an audit hook replaces a link by a private
   copy before anything is written through it and refuses any write that would
   land outside the work tree or the temporary folder. The data root is never
   modified.
3. Each producer in the chain runs in its own interpreter, in order, after
   :func:`_lib.style.pin_fonts` has fixed which installed Liberation Sans release
   draws each face (see ``_lib/style.py``).
4. The requested product is copied to ``--out-dir`` under its paper name, and
   its SHA-256 is printed. ``--reference`` compares it with a published image.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

CODE_ROOT = Path(__file__).resolve().parents[3]
FROM_DATA = ("results", "data", "models")
FROM_CODE = ("src", "configs", "docs", "thesis", "tests")
FIGURES = Path(__file__).resolve().parent
THREAD_ENV = {k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                               "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")}


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build_parser(doc: str, default_out: str) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=doc,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", type=Path, default=CODE_ROOT / "data/archive",
                        help="folder holding results/, data/ and models/ "
                             "(default: data/archive, where the Zenodo data archive is "
                             "unpacked; pass . for records re-run in this checkout)")
    parser.add_argument("--out-dir", type=Path, default=CODE_ROOT / default_out,
                        help=f"where the product is written (default: {default_out})")
    parser.add_argument("--reference", type=Path, default=None,
                        help="optional published file to compare the product with")
    parser.add_argument("--uniform-fonts", action="store_true",
                        help="draw every Liberation Sans face from the liberation2 release "
                             "instead of the per-figure choice that reproduces the published "
                             "images byte for byte (see _lib/style.py)")
    parser.add_argument("--keep-work", action="store_true",
                        help="keep the private work tree for inspection")
    return parser


def _work_tree(data_root: Path, work: Path) -> Path:
    root = work / "root"
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True)
    for name in FROM_DATA:
        mine, code = data_root / name, CODE_ROOT / name
        if mine.is_dir() and code.is_dir() and mine.resolve() != code.resolve():
            # Both hold this folder (e.g. the archive's data/strata next to the
            # checkout's data/media): link the checkout's entries, then the data
            # root's, which win on a name clash.
            (root / name).mkdir()
            for base in (code, mine):
                for child in sorted(base.iterdir()):
                    link = root / name / child.name
                    if link.is_symlink():
                        link.unlink()
                    link.symlink_to(child.resolve())
            continue
        src = mine if mine.exists() else code
        if src.exists():
            (root / name).symlink_to(src.resolve())
    for name in FROM_CODE:
        if (CODE_ROOT / name).exists():
            (root / name).symlink_to((CODE_ROOT / name).resolve())
    shutil.copytree(FIGURES, root / "scripts/strata/figures",
                    ignore=shutil.ignore_patterns("__pycache__"))
    (root / "figures").mkdir()
    _link_recorded_paths(root)
    return root


def _link_recorded_paths(root: Path) -> None:
    """Link the paths the recorded results name to the files of this checkout.

    The measurement records name their inputs by the paths they had when they
    were measured. When ``_lib/recorded_paths.json`` maps such a path to a file
    of this checkout at another path, the private work tree gets a link at the
    recorded path, so that recorded input digests are checked against the same
    bytes. Nothing outside the work tree changes; without the file, nothing is
    linked.
    """
    spec = FIGURES / "_lib" / "recorded_paths.json"
    if not spec.is_file():
        return
    table = json.loads(spec.read_text())
    pairs = list(table.get("files", {}).items())
    pairs += [(old.rstrip("/"), new.rstrip("/")) for old, new in table.get("prefixes", {}).items()]
    for old, new in pairs:
        target = root / new
        if not target.exists() or (root / old).exists():
            continue
        _own(root, str(Path(old).parent))
        (root / old).symlink_to(target.resolve())


def _own(root: Path, rel: str) -> None:
    """Replace each linked folder on the way to ``root/rel`` by a private folder."""
    cur = root
    for part in Path(rel).parts:
        nxt = cur / part
        if nxt.is_symlink() and nxt.is_dir():
            target = nxt.resolve()
            nxt.unlink()
            nxt.mkdir()
            for child in target.iterdir():
                (nxt / child.name).symlink_to(child)
        elif not nxt.exists():
            nxt.mkdir()
        cur = nxt


def run_chain(chain, data_root: Path, work: Path, uniform_fonts: bool = False) -> Path:
    """Run each ``(producer, args)`` of ``chain`` inside a fresh work tree."""
    root = _work_tree(data_root.resolve(), work)
    for i, (producer, args) in enumerate(chain):
        if producer == "private":  # ("private", [folder, ...]): full private copies, for
            for rel in args:       # producers that resolve() input files and then ask
                _own(root, str(Path(rel).parent))  # for their path inside the tree
                link = root / rel
                if not link.exists():
                    raise SystemExit(f"input folder {rel} is missing under --data-root "
                                     f"{data_root}: unpack the data archive there "
                                     "(data/archive/README.md) or pass the folder that "
                                     "holds it")
                source = link.resolve()
                link.unlink()
                shutil.copytree(source, link)
            continue
        if producer == "own":  # ("own", [folder, ...]): private copies of linked folders,
            for rel in args:   # for producers that resolve() an output path given on
                _own(root, rel)  # the command line
            continue
        if producer == "copy":  # ("copy", [source, destination]) inside the tree
            (root / args[1]).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / args[0], root / args[1])
            continue
        env = {**os.environ, **THREAD_ENV, "MPLCONFIGDIR": str(work / "mpl"),
               "PYTHONHASHSEED": "0", "PYTHONPATH": str(CODE_ROOT / "src"),
               "STRATA_UNIFORM_FONTS": "1" if uniform_fonts else ""}
        cmd = [sys.executable, str(Path(__file__).resolve()), "--bootstrap",
               str(root), producer, *args]
        print("running", producer, " ".join(args), flush=True)
        done = subprocess.run(cmd, cwd=root, env=env, capture_output=True, text=True)
        if done.returncode:
            sys.stderr.write(done.stdout[-3000:] + done.stderr[-6000:])
            raise SystemExit(f"{producer} failed (exit {done.returncode})")
        for line in done.stdout.splitlines():  # frozen_policy.py: a redaction stood in
            if line.startswith("redacted policy verified"):
                print(line, flush=True)
    return root


def compare(product: Path, reference: Path) -> str:
    """Return 'identical', 'pixel-identical' or a short description of the difference."""
    if sha256(product) == sha256(reference):
        return "identical"
    try:
        import numpy as np
        from PIL import Image
    except ImportError:
        return "differs (bytes; Pillow not installed for a pixel comparison)"
    Image.MAX_IMAGE_PIXELS = None
    a = np.asarray(Image.open(product).convert("RGBA"), dtype=np.int16)
    b = np.asarray(Image.open(reference).convert("RGBA"), dtype=np.int16)
    if a.shape != b.shape:
        return f"differs (size {a.shape[1]}x{a.shape[0]} vs {b.shape[1]}x{b.shape[0]})"
    diff = np.abs(a - b).max(axis=2)
    if not diff.any():
        return "pixel-identical"
    return (f"differs ({int((diff > 0).sum())} of {diff.size} pixels, "
            f"max channel difference {int(diff.max())})")


def main(doc: str, chain, products: dict[str, str], default_out: str = "figures/strata/paper"):
    """Command line of one figure or table script.

    ``products`` maps a path inside the work tree (relative, with extension) to
    the file name written into ``--out-dir``.
    """
    args = build_parser(doc, default_out).parse_args()
    out = args.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="_work_", dir=out))
    try:
        root = run_chain(chain, args.data_root, work, args.uniform_fonts)
        for inner, name in products.items():
            target = out / name
            shutil.copyfile(root / inner, target)
            line = f"{name} sha256={sha256(target)}"
            if args.reference is not None and target.suffix == args.reference.suffix:
                line += " " + compare(target, args.reference)
            print(line)
    finally:
        if not args.keep_work:
            shutil.rmtree(work, ignore_errors=True)


# ---------------------------------------------------------------------------
# Child side: run one producer with copy-on-write protection.

def _bootstrap(root: str, producer: str, args: list[str]) -> None:
    import runpy
    import threading

    sandbox = os.path.realpath(root)
    allowed = [sandbox, os.path.realpath(tempfile.gettempdir())]
    busy = threading.local()
    #: STRATA_READ_LOG=<file>: append every file read from results/, data/ or
    #: models/ (paths relative to the work tree), to list a figure's inputs.
    read_log = os.environ.get("STRATA_READ_LOG")

    def inside(path: str, bases) -> bool:
        return any(path == b or path.startswith(b + os.sep) for b in bases)

    def materialize(path: str) -> None:
        """Turn linked folders on the way to ``path`` into private folders."""
        if not inside(path, [sandbox]):
            return
        cur = sandbox
        parts = os.path.relpath(path, sandbox).split(os.sep)
        for part in parts[:-1]:
            nxt = os.path.join(cur, part)
            if os.path.islink(nxt) and os.path.isdir(nxt):
                target = os.path.realpath(nxt)
                os.unlink(nxt)
                os.mkdir(nxt)
                for child in os.listdir(target):
                    os.symlink(os.path.join(target, child), os.path.join(nxt, child))
            cur = nxt
        last = os.path.join(cur, parts[-1])
        if os.path.islink(last) and not os.path.isdir(last):
            target = os.path.realpath(last)
            os.unlink(last)
            shutil.copy2(target, last)

    def guard(path, writing: bool) -> None:
        if not writing or isinstance(path, int) or path is None:
            return
        p = os.path.abspath(os.fsdecode(path))
        materialize(p)
        real = os.path.realpath(p)
        if real == os.devnull:  # subprocess and ctypes.util open it for writing
            return
        if not inside(real, allowed):
            raise PermissionError(f"refused write outside the work tree: {p}")

    def hook(event, args_):
        if getattr(busy, "on", False):
            return
        busy.on = True
        try:
            if event == "open":
                path, mode, flags = args_
                if isinstance(mode, str):
                    writing = any(c in mode for c in "wax+")
                else:
                    writing = bool((flags or 0) & (os.O_WRONLY | os.O_RDWR | os.O_CREAT
                                                   | os.O_APPEND | os.O_TRUNC))
                guard(path, writing)
                if not writing and read_log and isinstance(path, (str, bytes, os.PathLike)):
                    rel = os.path.relpath(os.path.abspath(os.fsdecode(path)), sandbox)
                    if rel.split(os.sep, 1)[0] in FROM_DATA:
                        with open(read_log, "a", encoding="utf-8") as fh:
                            fh.write(rel + "\n")
            elif event in ("os.remove", "os.rmdir", "os.mkdir", "os.chmod",
                           "os.utime", "shutil.rmtree", "os.truncate"):
                guard(args_[0], True)
            elif event in ("os.rename", "os.symlink", "os.link"):
                guard(args_[0], event == "os.rename")
                guard(args_[1], True)
            elif event == "subprocess.Popen":
                for item in args_[1] or ():
                    if isinstance(item, (str, bytes, os.PathLike)):
                        s = os.fsdecode(item)
                        if os.path.isabs(s) and inside(os.path.abspath(s), [sandbox]):
                            materialize(s)
        finally:
            busy.on = False

    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "_strata_figure_fonts", os.path.join(sandbox, "scripts/strata/figures/_lib/style.py"))
    fonts = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fonts)
    fonts.pin_for(Path(producer).stem, uniform=bool(os.environ.get("STRATA_UNIFORM_FONTS")))
    sys.addaudithook(hook)
    script = os.path.join(sandbox, producer)
    sys.argv = [script, *args]
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path[:] = [os.path.dirname(script)] + [p for p in sys.path if os.path.abspath(p or ".") != here]
    runpy.run_path(script, run_name="__main__")


if __name__ == "__main__" and len(sys.argv) > 3 and sys.argv[1] == "--bootstrap":
    _bootstrap(sys.argv[2], sys.argv[3], sys.argv[4:])
