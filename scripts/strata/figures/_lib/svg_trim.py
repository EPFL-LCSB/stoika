"""Remove only selected explanatory SVG text; retain all scientific geometry.

Original figures remain immutable. System librsvg/cairo produce vector PDF;
Poppler produces the companion PNG. No optimization or data analysis runs.
"""
from __future__ import annotations

from copy import deepcopy
import ctypes as C
import ctypes.util
import hashlib
import json
from pathlib import Path
import re
import subprocess

from lxml import etree as E

ROOT = Path(__file__).resolve().parents[4]


def _recorded_names():
    """(folder here, folder as recorded) from recorded_paths.json, longest first."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), "recorded_paths.json")
    with open(spec, encoding="utf-8") as handle:
        prefixes = json.load(handle)["prefixes"]
    pairs = [(new.rstrip("/"), old.rstrip("/")) for old, new in prefixes.items()
             if old.startswith(("results/", "configs/", "data/"))]
    return sorted(pairs, key=lambda pair: -len(pair[0]))


_RECORDED_NAMES = _recorded_names()


def recorded_name(rel):
    """Name a path of this layout as the measurement records name it (the
    working layout they were measured in); other paths are returned unchanged."""
    for new, old in _RECORDED_NAMES:
        if rel == new or rel.startswith(new + "/"):
            return old + rel[len(new):]
    return rel

OUT = ROOT / "figures/strata/figure_manifests/workflow"
RES = ROOT / "results/strata/figure_manifests/workflow"
OLD = ROOT / "figures/strata/cohort"
NS = {"s": "http://www.w3.org/2000/svg"}
REMOVALS = {
    "figS13_guardrails": [
        "Update checks run before the solver model is changed; unsupported edits require rebuilding.",
        "Synthetic checks; no solver started; no optimization solves.",
    ],
    "figS14_PPP_projection": [
        "Source: Schuetz et al. (2007), Supplementary Table II.",
        "Glucose-normalized entry flux; not a carbon-atom partition.",
    ],
    "figS16_historical_query_budget": [
        "11.05–66.08 s saved versus the faster tested COBRApy strategy",
    ],
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def geometry_signature(root):
    tags = {"path", "rect", "circle", "ellipse", "line", "polyline", "polygon", "use", "image", "clipPath", "pattern"}
    records = []
    for node in root.iter():
        if isinstance(node.tag, str) and E.QName(node).localname in tags:
            records.append((E.QName(node).localname, sorted(node.attrib.items())))
    return hashlib.sha256(json.dumps(records, sort_keys=True).encode()).hexdigest(), len(records)


class Rectangle(C.Structure):
    _fields_ = [(key, C.c_double) for key in ("x", "y", "width", "height")]


def svg_to_vector_pdf(svg, pdf, width, height):
    rsvg = C.CDLL(ctypes.util.find_library("rsvg-2"))
    cairo = C.CDLL(ctypes.util.find_library("cairo"))
    gobject = C.CDLL(ctypes.util.find_library("gobject-2.0"))
    rsvg.rsvg_handle_new_from_data.argtypes = [C.c_char_p, C.c_size_t, C.POINTER(C.c_void_p)]
    rsvg.rsvg_handle_new_from_data.restype = C.c_void_p
    rsvg.rsvg_handle_set_dpi.argtypes = [C.c_void_p, C.c_double]
    rsvg.rsvg_handle_render_document.argtypes = [C.c_void_p, C.c_void_p, C.POINTER(Rectangle), C.POINTER(C.c_void_p)]
    rsvg.rsvg_handle_render_document.restype = C.c_int
    cairo.cairo_pdf_surface_create.argtypes = [C.c_char_p, C.c_double, C.c_double]
    cairo.cairo_pdf_surface_create.restype = C.c_void_p
    cairo.cairo_create.argtypes = [C.c_void_p]
    cairo.cairo_create.restype = C.c_void_p
    for name in ("cairo_status", "cairo_surface_status"):
        getattr(cairo, name).argtypes = [C.c_void_p]
        getattr(cairo, name).restype = C.c_int
    for name in ("cairo_show_page", "cairo_destroy", "cairo_surface_finish", "cairo_surface_destroy"):
        getattr(cairo, name).argtypes = [C.c_void_p]
    gobject.g_object_unref.argtypes = [C.c_void_p]
    data = svg.read_bytes()
    error = C.c_void_p()
    handle = rsvg.rsvg_handle_new_from_data(data, len(data), C.byref(error))
    assert handle and not error.value, "librsvg rejected the edited SVG"
    rsvg.rsvg_handle_set_dpi(handle, 72.0)
    surface = cairo.cairo_pdf_surface_create(str(pdf).encode(), width, height)
    cr = cairo.cairo_create(surface)
    assert not cairo.cairo_status(cr)
    viewport = Rectangle(0, 0, width, height)
    ok = rsvg.rsvg_handle_render_document(handle, cr, C.byref(viewport), C.byref(error))
    assert ok and not error.value
    cairo.cairo_show_page(cr)
    cairo.cairo_destroy(cr)
    cairo.cairo_surface_finish(surface)
    assert not cairo.cairo_surface_status(surface)
    cairo.cairo_surface_destroy(surface)
    gobject.g_object_unref(handle)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)
    source_manifest_path = ROOT / "results/strata/figure_manifests/complete/figure_manifest_complete.json"
    source_manifest = json.loads(source_manifest_path.read_text())
    inputs = {recorded_name(str(source_manifest_path.relative_to(ROOT))): sha(source_manifest_path)}
    entries = {}
    for stem, removals in REMOVALS.items():
        for ext in ("svg", "pdf", "png"):
            path = OLD / (stem + "." + ext)
            inputs[recorded_name(str(path.relative_to(ROOT)))] = sha(path)
        source = OLD / (stem + ".svg")
        document = E.parse(str(source))
        original_root = document.getroot()
        before_geometry, geometry_count = geometry_signature(original_root)
        original_text = ["".join(n.itertext()) for n in original_root.findall(".//s:text", NS)]
        removed = []
        for text in removals:
            nodes = [n for n in original_root.findall(".//s:text", NS) if "".join(n.itertext()) == text]
            assert len(nodes) == 1, (stem, text, len(nodes))
            nodes[0].getparent().remove(nodes[0])
            removed.append(text)
        after_geometry, after_count = geometry_signature(original_root)
        remaining = ["".join(n.itertext()) for n in original_root.findall(".//s:text", NS)]
        assert before_geometry == after_geometry and geometry_count == after_count
        expected = list(original_text)
        for text in removals:
            expected.remove(text)
        assert remaining == expected
        svg = OUT / (stem + ".svg")
        document.write(str(svg), encoding="utf-8", xml_declaration=True)
        viewbox = [float(x) for x in original_root.attrib["viewBox"].split()]
        width, height = viewbox[2:]
        pdf = OUT / (stem + ".pdf")
        svg_to_vector_pdf(svg, pdf, width, height)
        subprocess.run(["pdftoppm", "-r", "450", "-singlefile", "-png", str(pdf), str(OUT / stem)],
                       check=True, capture_output=True)
        images = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True)
        assert len(images.strip().splitlines()) == 2, "Unexpected raster image in vector PDF"
        entry = deepcopy(source_manifest["figures"][stem])
        entry["pdf"] = recorded_name(str(pdf.relative_to(ROOT)))
        entry["formats"] = {ext: {"path": recorded_name(str((OUT / (stem + "." + ext)).relative_to(ROOT))),
                                  "sha256": sha(OUT / (stem + "." + ext))}
                            for ext in ("pdf", "svg", "png")}
        entry["output_sha256"] = sha(pdf)
        entry["text_trim"] = dict(removed_exact_text=removed, preserved_text_nodes=len(remaining),
                                  scientific_geometry_sha256=after_geometry, preserved_geometry_elements=geometry_count,
                                  viewbox_unchanged=True, all_other_text_nodes_unchanged=True,
                                  vector_pdf_raster_images=0, renderer="system librsvg/cairo; 72dpi SVG coordinates; Poppler450dpiPNG",
                                  information_location="Current supplementary figure caption; experimental results unchanged.")
        entries[stem] = entry
    assert all(sha(ROOT / p) == digest for p, digest in inputs.items())
    manifest = dict(status="rendered_awaiting_independent_review", producer=recorded_name(str(Path(__file__).relative_to(ROOT))),
                    producer_sha256=sha(__file__), input_sha256=inputs, new_solver_calls=0,
                    historical_sources_modified=False, edited_only_selected_svg_text_nodes=True,
                    figures=entries)
    target = RES / "manifest_supplementary_trims.json"
    target.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(dict(figures=list(entries), historical_sources_modified=False,
                         new_solver_calls=0, vector_pdf_raster_images=0)))


if __name__ == "__main__":
    main()
