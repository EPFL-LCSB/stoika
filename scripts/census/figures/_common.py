"""Shared runner for the CENSUS paper figure and table scripts.

Every ``fig*.py`` and ``table*.py`` script in this folder names the figure (by
its registry key in ``_lib/figures.yaml``) or the table it reproduces and
calls :func:`figure_main` or :func:`table_main`. The runner never solves an
optimization problem; it only redraws from recorded results.

How a script runs
-----------------
1. ``--data-root`` names the folder holding ``results/census/`` (this checkout
   by default, or the unpacked data archive). Every input the drawing code
   needs is checked first; a missing one stops the script with a message that
   names it, before anything is drawn.
2. The fonts are pinned (:mod:`_lib.style`), so the drawn pixels do not depend
   on the order of matplotlib's font cache.
3. The composite is drawn into a private work folder under ``--out-dir`` and
   the product is copied out under its paper name (``Fig1.png``,
   ``FigA.pdf``, ``TableA.tsv``, ...). ``--out-dir`` may not lie under
   ``thesis/``.
4. Every file read under the data root is logged with its SHA-256 in
   ``<name>.inputs.tsv`` next to the product.
5. ``--reference`` compares the PNG (or TSV) with a published file and prints
   ``identical``, ``pixel-identical`` or the difference.
"""

from __future__ import annotations

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")
os.environ.setdefault("PYTHONHASHSEED", "0")

import argparse  # noqa: E402
import hashlib  # noqa: E402
import importlib  # noqa: E402
from pathlib import Path  # noqa: E402
import shutil  # noqa: E402
import sys  # noqa: E402
import tempfile  # noqa: E402

CODE_ROOT = Path(__file__).resolve().parents[3]
FIGURES = Path(__file__).resolve().parent
LAYOUTS = FIGURES / "_lib" / "figures.yaml"


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build_parser(doc: str, default_out: str = "figures/census/paper") -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=doc,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", type=Path, default=CODE_ROOT,
                        help="folder holding results/census/ (default: this checkout; "
                             "or the unpacked data archive)")
    parser.add_argument("--out-dir", type=Path, default=CODE_ROOT / default_out,
                        help=f"where the product is written (default: {default_out})")
    parser.add_argument("--reference", type=Path, default=None,
                        help="optional published file to compare the product with")
    parser.add_argument("--uniform-fonts", action="store_true",
                        help="draw every Liberation Sans face from the liberation2 release "
                             "instead of the choice that reproduces the published images")
    parser.add_argument("--keep-work", action="store_true",
                        help="keep the private work folder for inspection")
    return parser


def _refuse_thesis(out: Path, data_root: Path) -> None:
    for root in {CODE_ROOT, data_root}:
        thesis = Path(os.path.abspath(root / "thesis"))
        if out == thesis or thesis in out.parents:
            raise SystemExit(f"refusing to write under {thesis}: the manuscript folder is "
                             "never a figure output; pass another --out-dir")


class ReadLog:
    """Record every file opened for reading under the data root."""

    def __init__(self, data_root: Path):
        self.root = str(Path(os.path.abspath(data_root)))
        self.prefixes = tuple(os.path.join(self.root, d) + os.sep for d in ("results", "data", "models"))
        self.paths: list[str] = []
        self.active = False
        sys.addaudithook(self._hook)

    def _hook(self, event: str, args) -> None:
        if not self.active or event != "open" or not args:
            return
        path, mode = args[0], (args[1] if len(args) > 1 else "r")
        if not isinstance(path, (str, os.PathLike)) or (mode and any(c in str(mode) for c in "wax+")):
            return
        p = os.path.abspath(os.fspath(path))
        if p.startswith(self.prefixes) and p not in self.paths:
            self.paths.append(p)

    def write(self, target: Path) -> None:
        self.active = False
        lines = ["path\tbytes\tsha256"]
        for p in self.paths:
            if os.path.isfile(p):
                rel = os.path.relpath(p, self.root)
                lines.append(f"{rel}\t{os.path.getsize(p)}\t{sha256(Path(p))}")
        target.write_text("\n".join(lines) + "\n")


def _missing(paths, data_root: Path) -> SystemExit:
    names = "\n  ".join(os.path.relpath(os.path.abspath(p), data_root) for p in paths)
    return SystemExit(f"input(s) missing under --data-root {data_root}:\n  {names}\n"
                      "These are recorded CENSUS results. Unpack the CENSUS data archive "
                      "and pass its folder as --data-root; nothing was drawn.")


def compare(product: Path, reference: Path) -> str:
    """Return 'identical', 'pixel-identical' or a short description of the difference."""
    if sha256(product) == sha256(reference):
        return "identical"
    if product.suffix != ".png":
        return "differs (bytes)"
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


def _setup(doc: str):
    args = build_parser(doc).parse_args()
    data_root = Path(os.path.abspath(args.data_root))
    out = Path(os.path.abspath(args.out_dir))
    _refuse_thesis(out, data_root)
    if not (data_root / "results" / "census").is_dir():
        raise _missing([data_root / "results" / "census"], data_root)
    out.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="_work_", dir=out))
    os.environ["CENSUS_DATA_ROOT"] = str(data_root)
    os.environ["CENSUS_FIGURE_WORK"] = str(work)
    os.environ["MPLCONFIGDIR"] = str(work / "mpl")
    if str(FIGURES) not in sys.path:
        sys.path.insert(0, str(FIGURES))
    return args, data_root, out, work


def _finish(args, work: Path, products: dict[Path, Path], log: ReadLog, name: str, out: Path):
    log.write(out / f"{name}.inputs.tsv")
    for src, dst in products.items():
        shutil.copyfile(src, dst)
        line = f"{dst.name} sha256={sha256(dst)}"
        if args.reference is not None and dst.suffix == args.reference.suffix:
            line += " " + compare(dst, args.reference)
        print(line)
    if not args.keep_work:
        shutil.rmtree(work, ignore_errors=True)


def figure_main(doc: str, key: str, name: str) -> None:
    """Draw registry figure ``key`` and write it as ``<name>.png`` / ``<name>.pdf``."""
    import yaml

    args, data_root, out, work = _setup(doc)
    from _lib.style import pin_for

    layouts = yaml.safe_load(LAYOUTS.read_text())
    entry = layouts["main"][key]
    spec = layouts["builders"][entry["builder"]]
    shutil.copyfile(LAYOUTS, work / "manifest.yaml")  # the composer reads the declared canvas
    log = ReadLog(data_root)
    log.active = True
    mod = importlib.import_module(f"_lib.{Path(spec['script']).stem}")
    from _lib import kit

    absent = [s for s in mod.SOURCES if not Path(s).exists()]
    if absent:
        raise _missing(absent, data_root)
    pin_for(key, args.uniform_fonts)
    try:
        data = mod.load()
    except FileNotFoundError as exc:
        raise _missing([exc.filename or str(exc)], data_root) from None
    layout = dict(entry.get("layout") or {})
    cells = list(layout.get("cells") or [])
    if any(c.get("pending") for c in cells):
        raise SystemExit(f"{key}: the layout still has pending panels; nothing to reproduce")
    stem = work / key
    kit.compose(out_stem=stem, panels=mod.PANELS, layout=layout, data=data,
                sources=[Path(s) for s in mod.SOURCES], builder=entry["builder"],
                figure_key=key, claim=str(spec.get("claim") or "").strip(),
                source_map=kit.SourceMap())
    products = {stem.with_suffix(".png"): out / f"{name}.png",
                stem.with_suffix(".pdf"): out / f"{name}.pdf",
                stem.with_name(f"{key}_source_map.tsv"): out / f"{name}_source_map.tsv"}
    _finish(args, work, products, log, name, out)


def table_main(doc: str, name: str, build) -> None:
    """Write table ``name`` as TSV; ``build(data_root)`` returns its rows (lists of str)."""
    args, data_root, out, work = _setup(doc)
    log = ReadLog(data_root)
    log.active = True
    try:
        rows = build(data_root)
    except FileNotFoundError as exc:
        raise _missing([exc.filename or str(exc)], data_root) from None
    tsv = work / f"{name}.tsv"
    tsv.write_text("\n".join("\t".join(r) for r in rows) + "\n")
    _finish(args, work, {tsv: out / f"{name}.tsv"}, log, name, out)
