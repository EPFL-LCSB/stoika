"""STRATA Figure 4: editing routes and record persistence.

Draw a scientific schematic with editable SVG text, an embedded-font PDF and a
600 dpi PNG. The drawing code is the generator of the printed Figure 4
(generate_figure4.py of the v3 manuscript figures), unchanged; this module adds
the command line, writes into --out-dir instead of beside itself, and first
checks the facts the schematic shows against the recorded editing-route report
(results/strata/edit_routes/edit_routes/edit_routes_report.json, measured by
scripts/strata/benchmark/run_edit_routes.py). No solver is called.

Dependencies: Python 3, matplotlib. Nimbus Sans is preferred (on Debian and
Ubuntu it comes with the fonts-urw-base35 package; fontconfig makes it visible to
matplotlib). A genuine installed Helvetica or Arial face, then Liberation Sans,
are supported alternatives; only Nimbus Sans reproduces the printed image. The
export audit records the actual font selected; a substitute is never called
Helvetica. Optionally set STRATA_FIGURE_FONT_FAMILY to a supported installed font
family, or STRATA_FIGURE_FONT_DIR to a directory containing the regular, bold and
italic NimbusSans OTF files before running. No font file is shipped.
"""
from pathlib import Path
import argparse
import json
import os
import hashlib
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch, Circle, PathPatch
from matplotlib.path import Path as MplPath

ROOT = Path(__file__).resolve().parents[4]
OUT = ROOT / 'figures/strata/editing_routes'
REPORT = 'results/strata/edit_routes/edit_routes/edit_routes_report.json'
W, H = 504.0, 511.2  # 7.0 by 7.1 inches
INK = '#202020'
MUTED = '#666666'
RULE = '#b8b8b8'
GREEN = '#008f74'
GOLD = '#cf9100'
RED = '#a52a3a'


def select_font():
    override_dir = os.environ.get('STRATA_FIGURE_FONT_DIR')
    if override_dir:
        root = Path(override_dir).expanduser()
        for name in ['NimbusSans-Regular.otf', 'NimbusSans-Bold.otf', 'NimbusSans-Italic.otf']:
            path = root / name
            if not path.is_file():
                raise FileNotFoundError(f'Required Nimbus Sans font not found: {path}')
            font_manager.fontManager.addfont(str(path))
    requested = os.environ.get('STRATA_FIGURE_FONT_FAMILY')
    candidates = [requested] if requested else ['Nimbus Sans', 'Helvetica', 'Arial', 'Liberation Sans']
    for family in candidates:
        try:
            resolved = {
                'regular': font_manager.findfont(font_manager.FontProperties(family=family), fallback_to_default=False),
                'bold': font_manager.findfont(font_manager.FontProperties(family=family, weight='bold'), fallback_to_default=False),
                'italic': font_manager.findfont(font_manager.FontProperties(family=family, style='italic'), fallback_to_default=False),
            }
            return family, resolved
        except ValueError:
            continue
    raise FileNotFoundError(
        'No requested scientific-figure font is installed. Install Nimbus Sans, '
        'Helvetica, Arial or Liberation Sans, or set STRATA_FIGURE_FONT_DIR to '
        'the directory containing NimbusSans Regular/Bold/Italic OTF files.'
    )


def generate_figure4(output_dir=None):
    out = Path(output_dir) if output_dir is not None else OUT
    out.mkdir(parents=True, exist_ok=True)
    family, font_paths = select_font()
    matplotlib.rcParams.update({
        'font.family': [family],
        'font.sans-serif': [family],
        'font.size': 8.6,
        'mathtext.fontset': 'custom',
        'mathtext.rm': family,
        'mathtext.it': f'{family}:italic',
        'mathtext.bf': f'{family}:bold',
        'mathtext.cal': f'{family}:italic',
        'mathtext.sf': family,
        'mathtext.tt': family,
        'svg.fonttype': 'none',
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })
    fig = plt.figure(figsize=(W / 72, H / 72), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis('off')

    def text(x, y, value, size=8.6, color=INK, ha='left', va='center', weight='normal', **kwargs):
        return ax.text(x, y, value, fontsize=size, color=color, ha=ha, va=va,
                       fontweight=weight, linespacing=1.13, **kwargs)

    def line(x1, y1, x2, y2, color=INK, lw=0.65, **kwargs):
        ax.plot([x1, x2], [y1, y2], color=color, linewidth=lw,
                solid_capstyle='round', **kwargs)

    def arrow(x1, y1, x2, y2, color=INK, lw=0.75):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                                    mutation_scale=6.5, linewidth=lw, color=color,
                                    shrinkA=0, shrinkB=0))

    def rounded(x, y, width, height, radius=3.5, edge=INK, lw=0.65, fill='white'):
        ax.add_patch(FancyBboxPatch((x, y), width, height,
                     boxstyle=f'round,pad=0,rounding_size={radius}',
                     edgecolor=edge, facecolor=fill, linewidth=lw))

    def panel(letter, title, y, bottom):
        rounded(12, y, 480, bottom - y, radius=5, lw=.65)
        # A small white inset makes the title part of the enclosing line, as in
        # the scientific schematic supplied as the user's visual reference.
        t = text(24, y, f'{letter}   {title}', size=10.2, weight='bold',
                 bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 3.0})
        return t

    def network_icon(cx, cy):
        rounded(cx - 34, cy - 18, 68, 36, radius=10, edge=INK, lw=.65)
        nodes = [(-24, 7), (-12, -7), (3, 5), (20, -8)]
        for a, b in [(0, 1), (1, 2), (2, 3)]:
            col = GREEN if (a, b) == (1, 2) else INK
            line(cx + nodes[a][0], cy + nodes[a][1], cx + nodes[b][0], cy + nodes[b][1], color=col, lw=.9)
        for dx, dy in nodes:
            ax.add_patch(Circle((cx + dx, cy + dy), 2.6, facecolor='white', edgecolor=INK, linewidth=.65))
        text(cx + 1, cy - 10, 'PGI', 6.8, GREEN, ha='center')

    def document_icon(cx, cy, present=False, small=False):
        width, height = (24, 27) if small else (28, 35)
        left, top = cx - width/2, cy - height/2
        folded = 5.0
        vertices = [(left, top), (left + width - folded, top), (left + width, top + folded),
                    (left + width, top + height), (left, top + height), (left, top)]
        path = MplPath(vertices, [MplPath.MOVETO] + [MplPath.LINETO] * 4 + [MplPath.CLOSEPOLY])
        ax.add_patch(PathPatch(path, facecolor='white', edgecolor=INK, linewidth=.65, joinstyle='round'))
        line(left + width - folded, top, left + width - folded, top + folded, lw=.6)
        line(left + width - folded, top + folded, left + width, top + folded, lw=.6)
        for i, yy in enumerate([top + height * .36, top + height * .54, top + height * .72]):
            line(left + 5, yy, left + width - 5, yy, color=GREEN if present and i == 2 else '#929292', lw=1 if present and i == 2 else .65)

    def matrix_icon(cx, cy, present=False, small=False):
        pitch = 7.0 if small else 8.5
        side = 4.3 if small else 5.5
        cells = [[1, 0, 1], [0, 1, 0], [1, 0, 1]]
        left = cx - pitch
        top = cy - pitch
        for row in range(3):
            for col in range(3):
                fill = GREEN if present and row == 2 else (INK if cells[row][col] else '#d9d9d9')
                ax.add_patch(Rectangle((left + col*pitch - side/2, top + row*pitch - side/2),
                                      side, side, facecolor=fill, edgecolor='none'))
        bx = pitch + side/2 + 5
        by = pitch + side/2 + 2
        for sign in [-1, 1]:
            line(cx + sign*bx, cy - by, cx + sign*bx, cy + by, lw=.75)
            line(cx + sign*bx, cy - by, cx + sign*(bx - 3), cy - by, lw=.75)
            line(cx + sign*bx, cy + by, cx + sign*(bx - 3), cy + by, lw=.75)

    # (A) Three separate entry points; connectors show required operations.
    panel('A', 'Restore PGI', 16, 168)
    for x in [172, 332]:
        line(x, 30, x, 155, color=RULE, lw=.45)
    colx = [92, 252, 412]
    text(colx[0], 35, 'θ = biological model', 8.6, ha='center')
    text(colx[1], 35, 'P = stored optimization problem', 8.3, ha='center')
    text(colx[2], 35, 'N = solver model', 8.6, ha='center')
    network_icon(colx[0], 66)
    document_icon(colx[1], 66)
    matrix_icon(colx[2], 66)
    text(colx[0], 104, 'Restore reaction and\nbiological records', 8.8, ha='center')
    text(colx[1], 104, 'Add flux variable and\nstoichiometric coefficients', 8.8, ha='center')
    text(colx[2], 104, 'Edit solver model directly:\nadd flux variable and\nstoichiometric coefficients', 8.6, ha='center')
    text(34, 143, 'θ', 10.5, ha='center')
    text(92, 143, 'P', 10.5, ha='center')
    text(150, 143, 'N', 10.5, ha='center')
    arrow(44, 143, 81, 143, GREEN)
    arrow(102, 143, 139, 143, GOLD)
    text(62.5, 132, 'Formulate', 7.8, ha='center')
    text(120.5, 132, 'Construct', 7.8, ha='center')
    text(220, 143, 'P', 10.5, ha='center')
    text(284, 143, 'N', 10.5, ha='center')
    arrow(230, 143, 273, 143, GOLD)
    text(251.5, 132, 'Construct', 7.8, ha='center')
    text(412, 143, 'Current N is edited', 8.6, ha='center', color=MUTED)

    # (B) Explicit representation-presence table, not flux measurements.
    panel('B', 'Retained PGI records', 182, 288)
    text(26, 200, 'Restored representation', 8.4, color=MUTED)
    table_cols = [286, 366, 446]
    for x, label in zip(table_cols, ['θ route', 'P route', 'N route']):
        text(x, 200, label, 8.8, ha='center', weight='bold')
    line(26, 209, 478, 209, lw=.55)
    rows = [
        (220, 'Biological reaction in θ', ['Yes', 'No', 'No']),
        (239, 'Stored problem entries in P', ['Yes', 'Yes', 'No']),
        (258, 'Solver entries in N', ['Yes', 'Yes', 'Yes']),
    ]
    for i, (y, label, vals) in enumerate(rows):
        text(26, y, label, 8.8)
        for x, val in zip(table_cols, vals):
            text(x, y, val, 9.0, ha='center', weight='bold' if val == 'Yes' else 'normal',
                 color=INK if val == 'Yes' else MUTED)
        if i < 2:
            line(26, y + 9, 478, y + 9, color='#d3d3d3', lw=.4)
    text(26, 278, 'Biological annotations and the PGI gene–reaction association are restored only through θ.', 7.8, color=MUTED)

    # (C) The same stored condition survives only the indicated transfer route.
    panel('C', 'Persistence of an added relation', 301, 440)
    text(26, 319, 'Software-test condition', 8.3, color=MUTED)
    text(327, 319, r'$v_{\mathrm{G6PDH2r}}\;\geq\;0.8\,v_{\mathrm{GLCpts}}$', 10.2, ha='center')
    object_x = [145, 287, 438]
    for cy, entry, names, kinds, states in [
        (355, 'Edit P', ['P', 'Reloaded P', 'New N'], ['P', 'P', 'N'], [True, True, True]),
        (410, 'Edit N', ['Current N', 'Unchanged P', 'New N'], ['N', 'P', 'N'], [True, False, False]),
    ]:
        text(26, cy, entry, 9.0, weight='bold')
        for x, name, kind, state in zip(object_x, names, kinds, states):
            text(x, cy - 20, name, 8.6, ha='center')
            (document_icon if kind == 'P' else matrix_icon)(x, cy, present=state, small=True)
            text(x, cy + 20, 'present' if state else 'absent', 8.1,
                 color=GREEN if state else MUTED, ha='center')
        if entry == 'Edit P':
            arrow(172, cy, 260, cy)
            text(216, cy - 10, 'Save / load P', 8.0, ha='center')
        arrow(316, cy, 406, cy, GOLD)
        text(361, cy - 10, 'Construct N', 8.0, ha='center')

    # (D) A mismatch stops optimization. The caption records that the check is
    # separately invoked and that this is a controlled feasibility-tolerance test.
    panel('D', 'Solver-setting check', 453, 500)
    rounded(27, 468, 118, 22, radius=2.0, lw=.6)
    text(86, 479, 'Requested settings', 8.7, ha='center')
    arrow(151, 479, 184, 479)
    rounded(190, 468, 118, 22, radius=2.0, lw=.6)
    text(249, 479, 'Read-back settings', 8.7, ha='center')
    arrow(314, 479, 340, 479)
    rounded(347, 465, 131, 28, radius=2.0, lw=.6)
    text(412.5, 474, 'Mismatch detected', 8.5, color=RED, ha='center')
    text(412.5, 485, '→ optimization stopped', 8.5, color=RED, ha='center')

    basename = 'Figure_4_editing_routes'
    for ext in ['pdf', 'svg', 'png']:
        kwargs = {'dpi': 600, 'facecolor': 'white'}
        if ext == 'pdf':
            kwargs['metadata'] = {'Title': 'STRATA Figure 4: editing routes preserve different records',
                                  'Creator': 'STRATA generate_figure4.py'}
        fig.savefig(out / f'{basename}.{ext}', **kwargs)
        if ext == 'svg':
            # Keep the selected face for this export while providing ordinary
            # editable-text fallbacks when the SVG is opened on another system.
            svg_path = out / f'{basename}.svg'
            svg = svg_path.read_text()
            svg = re.sub(r"font-family: '[^']+'", 
                         f"font-family: '{family}', 'Helvetica', 'Arial', sans-serif", svg)
            svg_path.write_text(svg)
    plt.close(fig)
    audit = {
        'figure': 4,
        'style': 'White scientific schematic, thin near-black frames, restrained green/ochre operation accents.',
        'size_inches': [W/72, H/72],
        'png_dpi': 600,
        'font_family_actual': family,
        'font_files': font_paths,
        'font_note': 'Nimbus Sans is a Helvetica-compatible substitute; it is not branded Helvetica.',
        'scientific_content': {
            'A': 'Three PGI restoration routes; θ requires formulation then construction; P requires construction; N is edited directly.',
            'B': {'rows': ['Biological reaction in θ', 'Stored problem entries in P', 'Solver entries in N'],
                  'columns': ['θ route', 'P route', 'N route'],
                  'values': [['Yes','No','No'], ['Yes','Yes','No'], ['Yes','Yes','Yes']]},
            'C': 'Same test condition v_G6PDH2r ≥ 0.8 v_GLCpts. P edit persists after save/load P and construction. N-only edit is absent from unchanged P and new N.',
            'D': 'Requested versus read-back solver settings; mismatch detected and optimization stopped.',
            'caption_retains': ['The table records presence, not flux values or automatic synchronization.',
                                'Biological annotations and PGI GPR require the biological-model route.',
                                '0.8 is deliberately chosen for a software test.',
                                'Saving N itself can preserve an N-only edit.',
                                'The solver-settings comparison is separately invoked.'],
        },
        'outputs_sha256': {ext: hashlib.sha256((out / f'{basename}.{ext}').read_bytes()).hexdigest()
                           for ext in ['png','pdf','svg']},
    }
    (out / 'figure4_style_audit.json').write_text(json.dumps(audit, ensure_ascii=False, indent=2) + '\n')
    return audit


def check_report(path):
    """Check the facts the schematic draws against the recorded report.

    Returns the report's SHA-256 and the checked facts; raises when a drawn fact
    is not what the report recorded.
    """
    if not path.is_file():
        raise SystemExit(f'editing_routes_schematic.py: {path.relative_to(ROOT)} missing under --data-root')
    raw = path.read_bytes()
    report = json.loads(raw)
    routes = {r['route']: r for r in report['PGI_restoration_routes']}
    custom = report['custom_constraint']
    rejection = report['profile_rejection_before_solve']
    facts = {
        # (A, B) theta restores PGI in theta and P; P adds it to P only; N only in N.
        'theta route: PGI in P': routes['biological']['P_has_PGI'] is True,
        'P route: PGI in P, not in theta': (routes['mathematical']['P_has_PGI'] is True
                                            and routes['mathematical']['biological_state']['PGI_present'] is False),
        'N route: PGI in N only': (routes['native_only_advanced']['N_has_PGI'] is True
                                   and routes['native_only_advanced']['P_has_PGI'] is False
                                   and routes['native_only_advanced']['biological_state']['PGI_present'] is False),
        # (C) v_G6PDH2r >= 0.8 v_GLCpts persists through P, not through an N-only edit.
        'condition G6PDH2r - 0.8 GLCpts': custom['expression'] == {'G6PDH2r': 1.0, 'GLCpts': -0.8},
        'P edit kept after save/load and construction': (
            custom['saved_P_mathematical_identity_preserved'] is True
            and custom['saved_P_then_reload']['status'] == 'optimal'
            and custom['P_edit_then_reconstruct']['status'] == 'optimal'),
        'N-only edit absent from unchanged P and new N': (
            custom['N_only_edit_present_in_unchanged_P'] is False
            and custom['N_only_edit_dropped_by_unchanged_P_reconstruction'] is True),
        # (D) a settings mismatch is detected and no optimization runs while it holds.
        'mismatch detected, optimization stopped': (
            report['counts']['rejected_profile_checks'] == 1
            and rejection['optimizations_while_mismatched'] == 0),
    }
    failed = [k for k, ok in facts.items() if not ok]
    if failed:
        raise SystemExit(f'editing_routes_schematic.py: the report does not record {failed}')
    return {'report': REPORT, 'sha256': hashlib.sha256(raw).hexdigest(), 'checked': sorted(facts)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--out-dir', type=Path, default=OUT.relative_to(ROOT),
                    help='folder for the PDF, SVG, PNG and figure4_style_audit.json '
                         '(relative paths are taken from the repository root)')
    out = ROOT / ap.parse_args().out_dir
    checked = check_report(ROOT / REPORT)
    audit = generate_figure4(out)
    audit['report_check'] = checked
    (out / 'figure4_style_audit.json').write_text(json.dumps(audit, ensure_ascii=False, indent=2) + '\n')
    print(f'Figure 4 exported with {audit["font_family_actual"]}: 7 × 7.1 inches.')


if __name__ == '__main__':
    main()
