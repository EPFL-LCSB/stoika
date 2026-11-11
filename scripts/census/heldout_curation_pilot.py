#!/usr/bin/env python
"""CENSUS model-curation pilot: HELD-OUT EVALUATION (phase curation_pilot/heldout).

Protocol: docs/census/curation_pilot_protocol.md, section 5 step 6 (held-out evaluation),
section 7 (decision rule) and section 9.4 (blind versus previewed held-out sets).

What this script does
---------------------
Data (no model involved):
  manifest        sha256, size, URL, licence and retrieval time of every downloaded file
  extract-feba    Keio (E. coli BW25113) and Putida (P. putida KT2440) experiments, genes and
                  gene fitness from the October 2026 Fitness Browser SQLite release
  labels          E. coli: Tong et al. 2020 calls (+ RB-TnSeq and Monk 2017 as corroborating
                  sources); P. putida: RB-TnSeq calls per condition, Nogales 2020 Table S7
Model, label-free:
  conditions      condition -> exchange settings; uncorrected wild-type growth per condition
  timing          runtime of one full single-gene scan per organism
Plan:
  plan            writes evaluation_plan.json (refuses to overwrite)
Validation (previewed and synthetic data only):
  validate        unit checks + reproduction of the 13 Nogales 2020 glucose false positives
Evaluation (BLIND sets are refused without --unblind):
  scan / evaluate / random-control

BLINDING.  Every function that joins model predictions with labels checks the stratum of the
condition.  Blind strata are refused unless ``--unblind <sha256 of frozen_protocol.json>`` is
given, the file exists with that sha256, and the plan's sha256 is unchanged.  Previewed strata
(P. putida glucose, acetate, p-coumarate; the design-phase case tests) are always allowed.

Solver.  Gurobi in spawn-started worker processes only (never fork), Presolve 0, one thread per
worker, at most 8 workers.  Every LP is a floating-point computation: everything this script
reports is NUMERICAL, not a certificate.

Untrusted inputs.  Downloaded files are parsed as data only.  Run with ``python -I`` (isolated mode).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import multiprocessing
import os
import random
import re
import sqlite3
import time
import zipfile
import zlib
from collections import Counter, defaultdict  # noqa: F401
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from xml.etree import ElementTree as ET

REPO = Path(__file__).resolve().parents[2]
PHASE = 'census_curation_pilot_20261103_heldout'
OUT = REPO / 'results/census/curation_pilot/heldout'
DL = OUT / 'downloads'
DATA = OUT / 'data'
CACHE = OUT / 'cache'
LOGS = OUT / 'logs'
PLAN = OUT / 'evaluation_plan.json'
FROZEN = REPO / 'results/census/curation_pilot/frozen_protocol.json'
DESIGN = REPO / 'results/census/curation_pilot_design'

ECOLI_MODEL = REPO / 'models/e_coli/iML1515/model.json'
ECOLI_MEDIUM = REPO / 'data/media/e_coli/m9_glucose.json'
PUTIDA_BUNDLE = REPO / 'results/census/maintenance_application/frozen/maintenance_full_fba.json.gz'
PUTIDA_SBML = REPO / 'models/pseudomonas/iJN1462/model.xml'

FEBA_DB = DL / 'feba_2026_10/feba.db'
TONG_DIR = DL / 'tong2020/x'
MONK_DS11 = DESIGN / 'literature/lit_A/monk_supp/DS11.xlsx'
NOGALES_S7 = DESIGN / 'putida/downloads/nogales2020/x/EMI-22-255-s010.xlsx'

MAX_WORKERS = 8
CAP = 100.0
ZERO = 1e-12            # |v| <= ZERO counts as zero flux for the exact shortcuts
NO_GROWTH_ABS = 1e-6    # a wild type below this cannot be scored on that condition
LETHAL_FRACTION = 0.1   # mutant growth < 0.1 x wild-type growth (same model, same condition) = lethal
SENSITIVITY_FRACTIONS = (0.01, 0.3)
C_PER_GLUCOSE = 60.0    # carbon-matched uptake: 60 mmol C gDW-1 h-1 = 10 mmol glucose
# Method 0 (primal simplex, warm-started from the previous deletion's basis): 2.8x fewer seconds than
# dual simplex on the deletions that change the optimum, identical optima to 1e-11 (timing probe 2026-11-03)
LP_PARAMS = {'Threads': 1, 'Presolve': 0, 'Method': 0, 'FeasibilityTol': 1e-9,
             'OptimalityTol': 1e-9, 'Seed': 0, 'OutputFlag': 0}

# ------------------------------------------------------------------ provenance of downloads

DOWNLOADS = {
    'tong2020_supplement': {
        'path': 'tong2020/PMC7527729_supplementaryFiles.zip',
        'url': 'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7527729/supplementaryFiles',
        'citation': 'Tong M, French S, El Zahed SS, Ong WK, Karp PD, Brown ED. Gene dispensability in '
                    'Escherichia coli grown in thirty different carbon environments. mBio 11:e02259-20 (2020). '
                    'doi:10.1128/mBio.02259-20',
        'licence': 'CC BY 4.0 (article and supplementary files: "This content is distributed under the terms '
                   'of the Creative Commons Attribution 4.0 International license"; Europe PMC record '
                   'license="cc by")',
        'retrieval_file': 'tong2020/retrieval_utc.txt'},
    'tong2020_europepmc_record': {
        'path': 'tong2020/europepmc_record.json',
        'url': 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.1128/mBio.02259-20'
               '&format=json&resultType=core',
        'citation': 'Europe PMC metadata record for PMC7527729', 'licence': 'metadata (CC0, Europe PMC)',
        'retrieval_file': 'tong2020/retrieval_utc.txt'},
    'fitness_browser_2026_10_db': {
        'path': 'feba_2026_10/feba.db.gz',
        'url': 'https://ndownloader.figshare.com/files/70472373',
        'citation': 'RB-TnSeq Fitness Browser, October 2026 release. figshare doi:10.6084/m9.figshare.34741677.v1 '
                    '(Deutschbauer and Arkin labs; data papers: Price et al. 2018 Nature 557:503; Wetmore et al. '
                    '2015 mBio; Schmidt et al. 2022 AEM 88:e02430-21; Thompson et al. 2019 mBio, 2020 AEM; '
                    'Incha et al. 2020; Rand et al. 2017; Price et al. 2021; others per Experiment.pubId)',
        'licence': 'CC BY 4.0 (figshare record 34741677)',
        'md5_expected': '8f0a294b5f76c69530a1a88b0d44041f',
        'retrieval_file': 'feba_2026_10/retrieval_completed_utc.txt'},
    'fitness_browser_2026_10_metadata': {
        'path': 'feba_2026_10/figshare_34741677_metadata.json',
        'url': 'https://api.figshare.com/v2/articles/34741677',
        'citation': 'figshare API record', 'licence': 'metadata',
        'retrieval_file': 'feba_2026_10/retrieval_started_utc.txt'},
}
# Design-phase downloads re-used read-only (not re-downloaded; hashed in the manifest).
REUSED = {
    'nogales2020_tableS7': {
        'path': str(NOGALES_S7.relative_to(REPO)),
        'citation': 'Nogales J et al. 2020. High-quality genome-scale metabolic modelling of Pseudomonas putida '
                    'highlights its broad metabolic capabilities. Environ Microbiol 22:255. doi:10.1111/1462-2920.14843, '
                    'Table S7 (BarSeq analysis)',
        'licence': 'CC BY-NC (Europe PMC record); used for evaluation only, not redistributed',
        'role': 'PREVIEWED labels (glucose, acetate, p-coumarate); validation target (13 glucose FPV genes)'},
    'monk2017_DS11': {
        'path': str(MONK_DS11.relative_to(REPO)),
        'citation': 'Monk JM et al. 2017. iML1515, a knowledgebase that computes Escherichia coli traits. '
                    'Nat Biotechnol 35:904. doi:10.1038/nbt.3956, Supplementary Data 11 (Table 2: Keio colony '
                    'growth on 16 carbon sources)',
        'licence': 'not open access; no data licence found. Used for evaluation only (corroborating source for '
                   'robust labels); raw file is not redistributed',
        'role': 'corroborating source for E. coli robust labels'},
}
FIGSHARE_OTHER = {
    '5134840': 'June 2017 release (fitbrowser_June2017_main.tar.gz, 1.93 GB): superseded by the October 2026 '
               'release, which contains all KT2440 and Keio experiments; not downloaded',
    '25236931': 'February 2024 release (feba.db.gz, 2.30 GB): superseded by the October 2026 release; not downloaded',
    '34741677': 'October 2026 release: feba.db.gz downloaded and used',
}


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def md5(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f'.tmp{os.getpid()}')
    tmp.write_text(json.dumps(obj, indent=1, sort_keys=False, default=str))
    tmp.replace(path)


def ledger(event, **kw):
    """Per-process ledger: one JSON line per event in logs/ledger_<pid>.jsonl."""
    LOGS.mkdir(parents=True, exist_ok=True)
    rec = {'t': time.strftime('%Y-%m-%dT%H:%M:%S'), 'pid': os.getpid(), 'event': event, **kw}
    with open(LOGS / f'ledger_{os.getpid()}.jsonl', 'a') as f:
        f.write(json.dumps(rec, default=str) + '\n')


# ------------------------------------------------------------------ manifest

def cmd_manifest(_args):
    rows = {}
    for key, d in DOWNLOADS.items():
        p = DL / d['path']
        rec = dict(d)
        rec['path'] = str(p.relative_to(REPO))
        rec['exists'] = p.exists()
        if p.exists():
            rec['size_bytes'] = p.stat().st_size
            rec['sha256'] = sha256(p)
            if 'md5_expected' in d:
                rec['md5'] = md5(p)
                rec['md5_matches_figshare'] = rec['md5'] == d['md5_expected']
        rf = DL / d['retrieval_file']
        rec['retrieved_utc'] = rf.read_text().strip() if rf.exists() else None
        rows[key] = rec
    # derived files from the downloads
    derived = {}
    db = FEBA_DB
    if db.exists():
        ck = db.parent / 'checksum_db.txt'
        derived['fitness_browser_2026_10_db_decompressed'] = {
            'path': str(db.relative_to(REPO)), 'size_bytes': db.stat().st_size,
            'sha256': ck.read_text().split()[0] if ck.exists() and ck.read_text().strip() else sha256(db),
            'note': 'gunzip -k of feba.db.gz; opened read-only (mode=ro, immutable=1)'}
    for p in sorted(TONG_DIR.glob('*.xlsx')):
        derived['tong2020_' + p.stem] = {'path': str(p.relative_to(REPO)), 'size_bytes': p.stat().st_size,
                                         'sha256': sha256(p), 'note': 'member of the supplementary zip'}
    reused = {}
    for key, d in REUSED.items():
        p = REPO / d['path']
        reused[key] = {**d, 'size_bytes': p.stat().st_size, 'sha256': sha256(p)}
    for p in sorted(DATA.glob('*')):
        if p.is_file():
            derived['extract_' + p.name] = {'path': str(p.relative_to(REPO)), 'size_bytes': p.stat().st_size,
                                            'sha256': sha256(p), 'note': 'written by this script'}
    disk = os.statvfs(str(OUT))
    out = {'phase': PHASE, 'written_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
           'downloads': rows, 'reused_design_phase_files': reused, 'derived': derived,
           'figshare_releases_considered': FIGSHARE_OTHER,
           'models': {'iML1515': {'path': str(ECOLI_MODEL.relative_to(REPO)), 'sha256': sha256(ECOLI_MODEL)},
                      'ecoli_medium': {'path': str(ECOLI_MEDIUM.relative_to(REPO)), 'sha256': sha256(ECOLI_MEDIUM)},
                      'iJN1462_sbml': {'path': str(PUTIDA_SBML.relative_to(REPO)), 'sha256': sha256(PUTIDA_SBML)},
                      'putida_bundle': {'path': str(PUTIDA_BUNDLE.relative_to(REPO)),
                                        'sha256': sha256(PUTIDA_BUNDLE)}},
           'disk_free_gb_after': round(disk.f_bavail * disk.f_frsize / 1e9, 1)}
    write_json(OUT / 'data_manifest.json', out)
    print(json.dumps({k: (v.get('sha256'), v.get('size_bytes')) for k, v in rows.items()}, indent=1))


# ------------------------------------------------------------------ Fitness Browser extraction

FEBA_ORGS = ('Keio', 'Putida')


def feba_connect():
    return sqlite3.connect(f'file:{FEBA_DB}?mode=ro&immutable=1', uri=True)


def cmd_extract_feba(_args):
    con = feba_connect()
    cur = con.cursor()
    DATA.mkdir(parents=True, exist_ok=True)
    for org in FEBA_ORGS:
        cols = [r[1] for r in cur.execute('pragma table_info(Experiment)')]
        erows = cur.execute('select * from Experiment where orgId=?', (org,)).fetchall()
        with gzip.open(DATA / f'feba_{org}_experiments.tsv.gz', 'wt', newline='') as f:
            w = csv.writer(f, delimiter='\t')
            w.writerow(cols)
            w.writerows(erows)
        grows = cur.execute('select locusId, sysName, gene, desc, type from Gene where orgId=?', (org,)).fetchall()
        with gzip.open(DATA / f'feba_{org}_genes.tsv.gz', 'wt', newline='') as f:
            w = csv.writer(f, delimiter='\t')
            w.writerow(['locusId', 'sysName', 'gene', 'desc', 'type'])
            w.writerows(grows)
        n = 0
        with gzip.open(DATA / f'feba_{org}_fitness.tsv.gz', 'wt', newline='') as f:
            w = csv.writer(f, delimiter='\t')
            w.writerow(['locusId', 'expName', 'fit', 't'])
            for r in cur.execute('select locusId, expName, fit, t from GeneFitness where orgId=?', (org,)):
                w.writerow(r)
                n += 1
        print(org, 'experiments', len(erows), 'genes', len(grows), 'fitness rows', n)
    pubs = cur.execute('select * from Publication').fetchall() if 'Publication' in [
        r[0] for r in cur.execute("select name from sqlite_master where type='table'")] else []
    pcols = [r[1] for r in cur.execute('pragma table_info(Publication)')]
    write_json(DATA / 'feba_publications.json', [dict(zip(pcols, p)) for p in pubs])
    ledger('extract_feba', orgs=FEBA_ORGS)


def read_tsv_gz(path):
    with gzip.open(path, 'rt', newline='') as f:
        r = csv.reader(f, delimiter='\t')
        head = next(r)
        return [dict(zip(head, row)) for row in r]


# ------------------------------------------------------------------ xlsx reading (robust)

def _xlsx_members(path):
    """Return {member name: bytes}. Tolerates archives with bytes prepended before the first local
    header (Tong Table S1 has 287,824 such bytes; Python's zipfile then reports 'Bad magic number').
    The central directory is read with zipfile; each member is located by scanning for its local
    header signature followed by its file name, and inflated with zlib."""
    raw = Path(path).read_bytes()
    try:
        z = zipfile.ZipFile(io.BytesIO(raw))
        return {i.filename: z.read(i.filename) for i in z.infolist()}
    except zipfile.BadZipFile:
        pass
    z = zipfile.ZipFile(io.BytesIO(raw))
    out = {}
    for info in z.infolist():
        name = info.filename.encode()
        pos = 0
        while True:
            pos = raw.find(b'PK\x03\x04', pos)
            if pos < 0:
                raise RuntimeError(f'{path}: local header for {info.filename} not found')
            nlen = int.from_bytes(raw[pos + 26:pos + 28], 'little')
            xlen = int.from_bytes(raw[pos + 28:pos + 30], 'little')
            if raw[pos + 30:pos + 30 + nlen] == name:
                break
            pos += 4
        start = pos + 30 + nlen + xlen
        comp = raw[start:start + info.compress_size]
        if info.compress_type == zipfile.ZIP_DEFLATED:
            data = zlib.decompressobj(-15).decompress(comp)
        elif info.compress_type == zipfile.ZIP_STORED:
            data = comp
        else:
            raise RuntimeError(f'{path}: unsupported compression {info.compress_type}')
        if zlib.crc32(data) & 0xffffffff != info.CRC:
            raise RuntimeError(f'{path}: CRC mismatch for {info.filename}')
        out[info.filename] = data
    return out


_NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
       'r': 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}


def _col_index(ref):
    letters = re.match(r'([A-Z]+)', ref).group(1)
    n = 0
    for ch in letters:
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def read_xlsx(path):
    """{sheet name: list of rows (lists of str/float/None)} using only zipfile + ElementTree."""
    mem = _xlsx_members(path)
    shared = []
    if 'xl/sharedStrings.xml' in mem:
        root = ET.fromstring(mem['xl/sharedStrings.xml'])
        for si in root.findall('m:si', _NS):
            shared.append(''.join(t.text or '' for t in si.iter('{%s}t' % _NS['m'])))
    wb = ET.fromstring(mem['xl/workbook.xml'])
    rels = ET.fromstring(mem['xl/_rels/workbook.xml.rels'])
    target = {r.get('Id'): r.get('Target') for r in rels}
    sheets = {}
    for s in wb.find('m:sheets', _NS):
        rid = s.get('{%s}id' % _NS['r'])
        t = target[rid]
        t = t.lstrip('/')
        name = t if t.startswith('xl/') else 'xl/' + t
        root = ET.fromstring(mem[name])
        rows = []
        for row in root.iter('{%s}row' % _NS['m']):
            vals = {}
            for c in row.findall('m:c', _NS):
                ref, typ = c.get('r'), c.get('t')
                v = c.find('m:v', _NS)
                if typ == 's' and v is not None:
                    val = shared[int(v.text)]
                elif typ == 'inlineStr':
                    val = ''.join(t.text or '' for t in c.iter('{%s}t' % _NS['m']))
                elif v is not None and v.text is not None:
                    try:
                        val = float(v.text)
                    except ValueError:
                        val = v.text
                else:
                    val = None
                vals[_col_index(ref)] = val
            if vals:
                rows.append([vals.get(i) for i in range(max(vals) + 1)])
            else:
                rows.append([])
        sheets[s.get('name')] = rows
    return sheets


# ------------------------------------------------------------------ E. coli conditions (Tong 2020)

# Tong carbon source -> (iML1515 exchange(s), carbon atoms per molecule). Uptake bound of each
# listed exchange = C_PER_GLUCOSE / carbon atoms / number of exchanges (carbon-matched, as Tong:
# "Concentrations were picked so that all carbon sources resulted in the same amount of carbon added").
TONG_CARBON = {
    'Galactose': (['EX_gal_e'], 6), 'L-alanine': (['EX_ala__L_e'], 3), 'D-alanine': (['EX_ala__D_e'], 3),
    'Mannose': (['EX_man_e'], 6), 'Glucosamine': (['EX_gam_e'], 6), 'Thymidine': (['EX_thymd_e'], 10),
    'Adenosine': (['EX_adn_e'], 10), 'Saccharate': (['EX_glcr_e'], 6), 'Acetate': (['EX_ac_e'], 2),
    'α-ketoglutarate': (['EX_akg_e'], 5), 'Malate': (['EX_mal__L_e'], 4), 'Succinate': (['EX_succ_e'], 4),
    'Fumarate': (['EX_fum_e'], 4), 'Ribose': (['EX_rib__D_e'], 5), 'Fucose': (['EX_fuc__L_e'], 6),
    'Glycerol': (['EX_glyc_e'], 3),
    # isomer not stated in the paper (CarPE conditions tab is not machine-readable): DL-lactate,
    # both exchanges open, each at half the carbon-matched bound
    'Lactate': (['EX_lac__D_e', 'EX_lac__L_e'], 3),
    'Oxaloacetate': (None, 4),  # no exchange or transport for oxaloacetate in iML1515
    'Pyruvate': (['EX_pyr_e'], 3), 'Galacturonate': (['EX_galur_e'], 6), 'Maltose': (['EX_malt_e'], 12),
    'Fructose': (['EX_fru_e'], 6), 'Trehalose': (['EX_tre_e'], 12), 'Mannitol': (['EX_mnl_e'], 6),
    'Sorbitol': (['EX_sbt__D_e'], 6), 'Glucuronate': (['EX_glcur_e'], 6), 'Gluconate': (['EX_glcn_e'], 6),
    'Xylose': (['EX_xyl__D_e'], 5), 'Glucose': (['EX_glc__D_e'], 6), 'N-acetyl Glucosamine': (['EX_acgam_e'], 8),
}
# Table S4/S5/S6 column spelling -> Table S1A spelling
TONG_S4_TO_S1 = {'alphaKG': 'α-ketoglutarate', 'D.alanine': 'D-alanine', 'L.alanine': 'L-alanine',
                 'NacetylGlucosamine': 'N-acetyl Glucosamine'}
# Tong carbon source -> RB-TnSeq Keio condition_1 (carbon-source experiments in defined minimal media)
TONG_TO_RBTNSEQ = {
    'Galactose': ['D-Galactose'], 'Mannose': ['D-Mannose'], 'Glucosamine': ['D-Glucosamine Hydrochloride'],
    'Acetate': ['Potassium acetate'], 'α-ketoglutarate': ['a-Ketoglutaric acid disodium salt hydrate'],
    'Malate': ['L-Malic acid disodium salt monohydrate'], 'Succinate': ['Sodium succinate dibasic hexahydrate'],
    'Ribose': ['D-Ribose'], 'Fucose': ['L-Fucose'], 'Glycerol': ['Glycerol'], 'Lactate': ['Sodium D,L-Lactate'],
    'Pyruvate': ['Sodium pyruvate'], 'Galacturonate': ['D-Galacturonic Acid monohydrate'],
    'Maltose': ['D-Maltose monohydrate'], 'Fructose': ['D-Fructose'], 'Trehalose': ['D-Trehalose dihydrate'],
    'Mannitol': ['D-Mannitol'], 'Sorbitol': ['D-Sorbitol'], 'Glucuronate': ['D-Glucuronic Acid'],
    'Gluconate': ['D-Gluconic Acid sodium salt'], 'Xylose': ['D-Xylose'], 'Glucose': ['D-Glucose'],
    'N-acetyl Glucosamine': ['N-Acetyl-D-Glucosamine'],
}
RBTNSEQ_DEFINED_MEDIA_ECOLI = {'M9 minimal media_noCarbon', 'MOPS minimal media_noCarbon', 'RCH2_defined_noCarbon'}
MONK_TO_TONG = {'Acetate': 'Acetate', 'Galactose': 'Galactose', 'Gluconate': 'Gluconate', 'Glucose': 'Glucose',
                'Glycerol': 'Glycerol', 'L-Alanine': 'L-alanine', 'Lactate': 'Lactate', 'Maltose': 'Maltose',
                'Mannitol': 'Mannitol', 'N-acetyl-glucosamine': 'N-acetyl Glucosamine',
                'Oxoglutarate': 'α-ketoglutarate', 'Pyruvate': 'Pyruvate', 'Ribose': 'Ribose',
                'Sorbitol': 'Sorbitol', 'Succinate': 'Succinate', 'Xylose': 'Xylose'}
# BW25113: F- Delta(araD-araB)567 lacZ4787(del)::rrnB-3 LAM- rph-1 Delta(rhaD-rhaB)568 hsdR514
# (Tong 2020 Methods; Datsenko & Wanner 2000; Baba et al. 2006). Metabolic genes in iML1515:
BW25113_DELETED = ['b0061', 'b0062', 'b0063', 'b0344', 'b3902', 'b3903', 'b3904']
# Labels consulted at design time (protocol section 3, row C cites Tong 2020 for carA/carB):
# these Tong pairs are NOT blind and are excluded from the blind analysis.
ECOLI_CONSULTED_GENES = ['b0032', 'b0033']


def tong_tables():
    s1 = read_xlsx(TONG_DIR / 'mBio.02259-20-st001.xlsx')
    s1a = s1['S1A - Endpoint Biomass']
    head = s1a[0]
    conds = head[2:]
    values = {}
    dup = []
    for row in s1a[1:]:
        if not row or not row[0]:
            continue
        b = str(row[0]).strip()
        vals = {c: (float(v) if isinstance(v, float) else None) for c, v in zip(conds, row[2:])}
        if b in values:
            dup.append(b)
        values[b] = {'gene': row[1], 'values': vals}
    s4 = read_xlsx(TONG_DIR / 'mBio.02259-20-st004.xlsx')['Sheet1']
    h4 = [TONG_S4_TO_S1.get(c, c) for c in s4[0]]
    s4calls = {}
    for row in s4[1:]:
        if not row or not row[0]:
            continue
        s4calls[str(row[0]).strip()] = {c: v for c, v in zip(h4[2:], row[2:]) if v is not None}
    s2 = read_xlsx(TONG_DIR / 'mBio.02259-20-st002.xlsx')
    s2a = {str(r[0]).strip() for r in s2['S2A - Genes with phenotype'][1:] if r and r[0]}
    s2c = {str(r[0]).strip() for r in s2['S2C - Essential 27 conditions'][1:] if r and r[0]}
    return conds, values, dup, s4calls, s2a, s2c


def tong_cutoff(values, s2a):
    """Tong's rule: 'a cutoff that was 3 standard deviations below the mean of the data set'. Recomputed
    over Table S1A (mean - 3 SD = 0.385) it reproduces only 315 of the 342 genes of Table S2A, so the
    published values were normalised on a slightly different data set. The cutoff used here is the one
    that reproduces Table S2A exactly: every S2A gene has a value below it and no other gene does. The
    admissible interval is (max over S2A genes of their minimum value, min over the other genes of
    their minimum value); its midpoint is used."""
    allv = [v for rec in values.values() for v in rec['values'].values() if v is not None]
    mu = sum(allv) / len(allv)
    sd = math.sqrt(sum((v - mu) ** 2 for v in allv) / (len(allv) - 1))
    mins = {b: min(v for v in rec['values'].values() if v is not None) for b, rec in values.items()}
    hi_in = max(mins[b] for b in s2a if b in mins)
    lo_out = min(mins[b] for b in mins if b not in s2a)
    if not hi_in < lo_out:
        raise RuntimeError('no single cutoff reproduces Tong Table S2A')
    return {'mean': mu, 'sd': sd, 'mean_minus_3sd': mu - 3 * sd, 'n_values': len(allv),
            'n_genes_low_at_mean_minus_3sd': sum(1 for v in mins.values() if v < mu - 3 * sd),
            's2a_interval': [hi_in, lo_out], 'cutoff_used': (hi_in + lo_out) / 2}


def labels_ecoli():
    conds, values, dup, s4calls, s2a, s2c = tong_tables()
    cinfo = tong_cutoff(values, s2a)
    cut = cinfo['cutoff_used']
    low_any = {b for b, rec in values.items() if any(v is not None and v < cut for v in rec['values'].values())}
    # S4 implied experimental call: TP/FN = growth, TN/FP = no growth (Tong's comparison with EcoCyc)
    agree = Counter()
    for b, calls in s4calls.items():
        if b not in values:
            agree['s4_gene_not_in_s1a'] += 1
            continue
        for c, lab in calls.items():
            v = values[b]['values'].get(c)
            if v is None:
                agree['s1a_missing'] += 1
                continue
            s1_growth = v >= cut
            s4_growth = lab in ('TP', 'FN')
            agree['agree' if s1_growth == s4_growth else 'disagree'] += 1
    # RB-TnSeq Keio (corroborating source)
    exps = read_tsv_gz(DATA / 'feba_Keio_experiments.tsv.gz')
    genes = {r['locusId']: r['sysName'] for r in read_tsv_gz(DATA / 'feba_Keio_genes.tsv.gz')}
    rb_exps = defaultdict(list)
    excluded_exps = []
    for e in exps:
        if e['expGroup'] != 'carbon source':
            continue
        for tc, names in TONG_TO_RBTNSEQ.items():
            if e['condition_1'] in names and e['media'] in RBTNSEQ_DEFINED_MEDIA_ECOLI and not e['condition_2']:
                if e['condition_1'] in ('D-Mannitol', 'Sucrose') and e['pubId'] != 'Price21b':
                    excluded_exps.append((e['expName'], 'mannitol/sucrose stock problem (figshare note 2021-09-10)'))
                    continue
                rb_exps[tc].append(e['expName'])
    want = {x for v in rb_exps.values() for x in v}
    fit = defaultdict(dict)
    for r in read_tsv_gz(DATA / 'feba_Keio_fitness.tsv.gz'):
        if r['expName'] in want:
            b = genes.get(r['locusId'])
            if b:
                fit[b][r['expName']] = float(r['fit'])
    # Monk 2017 DS11 Table 2 (measured growth, Keio, Colony-live)
    monk = {}
    ds11 = read_xlsx(MONK_DS11)
    t2 = ds11[' Table 2'] if ' Table 2' in ds11 else ds11['Table 2']
    h = t2[0]
    ig, im, ic, ids = h.index('Gene'), h.index('Measured_growth'), h.index('Condition'), h.index('Dataset')
    icut = h.index('Growth_cutoff')
    for row in t2[1:]:
        if not row or row[ig] is None or row[ids] != 'Monk 2015':
            continue          # 'LB_essential' rows are LB essentiality, not a carbon-source measurement
        tc = MONK_TO_TONG.get(row[ic])
        if tc is None or row[im] is None:
            continue
        # Measured_growth is a normalised colony size; growth when >= the table's Growth_cutoff (0.5)
        monk[(str(row[ig]).strip(), tc)] = 1 if float(row[im]) >= float(row[icut]) else 0
    labels = {}
    for b, rec in values.items():
        for c in conds:
            v = rec['values'].get(c)
            if v is None:
                continue
            tong = 'V' if v >= cut else 'L'
            srcs = {'tong': tong}
            rb = [fit[b][e] for e in rb_exps.get(c, []) if e in fit.get(b, {})]
            rb_call = None
            if rb:
                mf = sum(rb) / len(rb)
                rb_call = 'L' if mf < -2.0 else ('V' if mf > -1.0 else 'A')
                srcs['rbtnseq'] = rb_call
            mk = monk.get((b, c))
            if mk is not None:
                srcs['monk2017'] = 'V' if mk == 1 else 'L'
            others = [x for k, x in srcs.items() if k != 'tong' and x in ('L', 'V')]
            robust = bool(others) and all(x == tong for x in others)
            discordant = any(x != tong for x in others)
            labels[f'{b}|{c}'] = {'gene': b, 'condition': f'tong:{c}', 'label': tong, 'tong_value': v,
                                  'sources': srcs, 'rb_mean_fit': (sum(rb) / len(rb)) if rb else None,
                                  'rb_n': len(rb), 'robust': robust, 'discordant': discordant,
                                  'consulted_at_design': b in ECOLI_CONSULTED_GENES}
    disc = Counter()
    for x in labels.values():
        for k, v in x['sources'].items():
            if k != 'tong' and v in ('L', 'V'):
                disc[(k, x['label'], v)] += 1
    summary = {'tong_conditions': conds, 'n_strains_s1a': len(values), 'duplicate_bnumbers_s1a': dup,
               'cutoff': {**cinfo, 'n_genes_with_any_low_growth': len(low_any), 'paper_reports': 342,
                          'n_table_s2a': len(s2a), 'overlap_with_s2a': len(low_any & s2a)},
               's1a_vs_s4_implied_calls': dict(agree),
               'source_agreement_tong_vs_other': {f'{k}|tong={a}|other={b}': n for (k, a, b), n in sorted(disc.items())},
               'rbtnseq_experiments_per_tong_condition': {k: v for k, v in rb_exps.items()},
               'rbtnseq_excluded_experiments': excluded_exps,
               'monk_pairs': len(monk),
               'n_labelled_pairs': len(labels),
               'n_robust': sum(1 for x in labels.values() if x['robust']),
               'n_discordant': sum(1 for x in labels.values() if x['discordant']),
               'label_counts': dict(Counter(x['label'] for x in labels.values()))}
    return labels, summary


# ------------------------------------------------------------------ P. putida conditions (RB-TnSeq)

# condition_1 name -> (iJN1462 exchange, carbon atoms or None). None exchange = not expressible.
PUTIDA_COMPOUND = {
    'D-Glucose': ('EX_glc__D_e', 6), 'Potassium acetate': ('EX_ac_e', 2), 'p-Coumaric acid': ('EX_T4hcinnm_e', 9),
    '1,2-Propanediol': (None, 3), '1,3-Butandiol': (None, 4), '1,4-Butanediol': (None, 4),
    '1,5-Pentanediol': (None, 5), '1-Pentanol': (None, 5), '2-Piperidinone': (None, 5),
    '2-methyl-1-butanol': (None, 5), '3-Methyl-2-Oxobutanoic Acid': (None, 5), '3-methyl-1-butanol': (None, 5),
    '3-methyl-2-oxopentanoic acid': (None, 6), '3-methyl-3-butenol': (None, 5),
    '4-Aminobutyric acid': ('EX_4abut_e', 4), '4-Hydroxybenzoic Acid': ('EX_4hbz_e', 7),
    '4-Methyl-2-oxovaleric acid': (None, 6), '5-Aminovaleric acid': ('EX_5aptn_e', 5), 'Butanol': (None, 4),
    'Butyl stearate': (None, 22), 'D-Galacturonic Acid monohydrate': ('EX_galur_e', 6),
    'D-Glucuronic Acid': ('EX_glcur_e', 6), 'D-Lysine': ('EX_lys__D_e', 6), 'Decanoic acid': ('EX_dca_e', 10),
    'Ethanol': ('EX_etoh_e', 2), 'Ferulic Acid': ('EX_fer_e', 10), 'Heptanoic acid': ('EX_hpta_e', 7),
    'Hexanoic acid': ('EX_hxa_e', 6), 'Hydroxy-L-Proline': ('EX_4hpro_LT_e', 5), 'L-Arginine': ('EX_arg__L_e', 6),
    'L-Glutamic acid monopotassium salt monohydrate': ('EX_glu__L_e', 5), 'L-Histidine': ('EX_his__L_e', 6),
    'L-Isoleucine': ('EX_ile__L_e', 6), 'L-Leucine': ('EX_leu__L_e', 6), 'L-Lysine': ('EX_lys__L_e', 6),
    'L-Valine': ('EX_val__L_e', 5), 'Lauric acid': ('EX_ddca_e', 12), 'Myristic acid': ('EX_ttdca_e', 14),
    'Nonanoic acid': ('EX_nona_e', 9), 'Octanoic acid': ('EX_octa_e', 8), 'Oleic acid': ('EX_ocdcea_e', 18),
    'Phenylacetic acid': ('EX_pac_e', 8), 'Protocatechuic Acid': ('EX_34dhbz_e', 7),
    'Sodium butyrate': (None, 4), 'Sodium propionate': ('EX_ppa_e', 3),
    'Sodium succinate dibasic hexahydrate': ('EX_succ_e', 4), 'Tween 20': (None, None),
    'Valeric acid': ('EX_pta_e', 5), 'Vanillic Acid': ('EX_vanlt_e', 8), 'Vanillin': ('EX_vanln_e', 8),
    'a-Ketoglutaric acid disodium salt hydrate': ('EX_akg_e', 5), 'benzoic acid': ('EX_bz_e', 7),
    '4-Hydroxyvalerate': ('EX_4hptn_e', 5), 'Levulinic Acid': ('EX_4oxptn_e', 5),
    # nitrogen sources (glucose 10 mM carbon)
    '1,6-Hexanediamine': (None, 6), '3-aminobutyric acid': (None, 4), '4-Guanidinobutyric acid': (None, 5),
    'Adenine hydrochloride hydrate': ('EX_ade_e', 5), 'Ammonium chloride': ('EX_nh4_e', 0),
    'Beta-alanine': ('EX_ala_B_e', 3), 'Betaine': ('EX_glyb_e', 5), 'Butyrolactam': (None, 4),
    'Cadaverine': ('EX_15dap_e', 5), 'Caprolactam': (None, 6), 'Carnitine Hydrochloride': ('EX_crn_e', 7),
    'Choline chloride': ('EX_chol_e', 5), 'Cytosine': ('EX_csn_e', 4), 'D-Alanine': ('EX_ala__D_e', 3),
    'DL-2-Aminobutyric acid': (None, 4), 'DL-3-Aminoisobutyric acid': (None, 4), 'Ethanolamine': ('EX_etha_e', 2),
    'Glycine': ('EX_gly_e', 2), 'Hydantoin': (None, 3), 'L-Alanine': ('EX_ala__L_e', 3),
    'L-Asparagine': ('EX_asn__L_e', 4), 'L-Aspartate': ('EX_asp__L_e', 4), 'L-Cysteine': ('EX_cys__L_e', 3),
    'L-Glutamine': ('EX_gln__L_e', 5), 'L-Methionine': ('EX_met__L_e', 5), 'L-Ornithine': ('EX_orn_e', 5),
    'L-Phenylalanine': ('EX_phe__L_e', 9), 'L-Pipecolic Acid': (None, 6), 'L-Proline': ('EX_pro__L_e', 5),
    'L-Pyroglutamic acid': ('EX_5oxpro_e', 5), 'L-Serine': ('EX_ser__L_e', 3), 'L-Threonine': ('EX_thr__L_e', 4),
    'Nicotinic Acid': ('EX_nac_e', 6), 'Propandiamine': ('EX_13dampp_e', 3),
    'Putrescine Dihydrochloride': ('EX_ptrc_e', 4), 'Sodium nitrate': ('EX_no3_e', 0),
    'Sodium nitrite': ('EX_no2_e', 0), 'Uracil': ('EX_ura_e', 4), 'Urea': ('EX_urea_e', 1),
    'e-Amino-N-Caproic Acid': (None, 6), 'spermidine': ('EX_spmd_e', 7),
}
AA20 = {'Ala': 'EX_ala__L_e', 'Arg': 'EX_arg__L_e', 'Asn': 'EX_asn__L_e', 'Asp': 'EX_asp__L_e',
        'Cys': 'EX_cys__L_e', 'Gln': 'EX_gln__L_e', 'Glu': 'EX_glu__L_e', 'Gly': 'EX_gly_e',
        'His': 'EX_his__L_e', 'Ile': 'EX_ile__L_e', 'Leu': 'EX_leu__L_e', 'Lys': 'EX_lys__L_e',
        'Met': 'EX_met__L_e', 'Phe': 'EX_phe__L_e', 'Pro': 'EX_pro__L_e', 'Ser': 'EX_ser__L_e',
        'Thr': 'EX_thr__L_e', 'Trp': 'EX_trp__L_e', 'Tyr': 'EX_tyr__L_e', 'Val': 'EX_val__L_e'}
AA_SUPPLEMENT_UPTAKE = 0.25     # 20AA mix at 0.5x (0.25 mM each) next to 10 mM glucose (10 mmol gDW-1 h-1)
N_SOURCE_UPTAKE = 10.0          # nitrogen-source compound, 10 mM, next to 10 mM glucose
VITAMIN_TRACE = 1e-4            # Wolfe's vitamin mix of RCH2_defined medium, where an exchange exists
RCH2_VITAMIN_EXCHANGES = ['EX_btn_e', 'EX_pnto__R_e', 'EX_nac_e', 'EX_cbl1_e']  # biotin, pantothenate,
# nicotinate, cobalamin; pyridoxine, 4-aminobenzoate, lipoate, riboflavin, thiamine and folate have no
# exchange in iJN1462 (recorded in conditions_putida.json)
PREVIEWED_PUTIDA_CARBON = {'D-Glucose', 'Potassium acetate', 'p-Coumaric acid'}
PUTIDA_DEFINED_MEDIA = {'MOPS minimal media_noCarbon', 'MOPS minimal media_Glucose_noNitrogen',
                        'RCH2_defined_noCarbon'}


def putida_condition_key(e):
    """Map one KT2440 experiment to (condition key, spec) or (None, reason)."""
    grp, med, c1, c2 = e['expGroup'], e['media'], e['condition_1'], e['condition_2']
    if med not in PUTIDA_DEFINED_MEDIA:
        return None, f'not a defined minimal medium ({med})'
    if grp not in ('carbon source', 'nitrogen source'):
        return None, f'experiment group {grp}'
    vit = med == 'RCH2_defined_noCarbon'
    extra = c2 if c2 and c2 != 'Dimethyl Sulfoxide' else ''
    if grp == 'carbon source':
        if extra.startswith('20AA_mix'):
            if c1 != 'D-Glucose':
                return None, f'amino-acid mix with carbon source {c1}'
            missing = extra.replace('20AA_mix', '').replace('_minus_', '')
            key = 'supp:glucose+20AA' + (f'-{missing}' if missing else '')
            return key, {'kind': 'supplement', 'carbon': 'D-Glucose', 'aa_minus': missing or None, 'vitamins': vit}
        if extra:
            return None, f'second component {extra}'
        if c1 not in PUTIDA_COMPOUND:
            return None, f'compound {c1} not in the mapping table'
        return ('C:' + c1 + ('+vit' if vit else '')), {'kind': 'carbon', 'carbon': c1, 'vitamins': vit}
    # nitrogen source: glucose carbon, ammonium replaced
    if extra:
        return None, f'second component {extra}'
    if c1 not in PUTIDA_COMPOUND:
        return None, f'compound {c1} not in the mapping table'
    return 'N:' + c1, {'kind': 'nitrogen', 'nitrogen': c1, 'carbon': 'D-Glucose', 'vitamins': vit}


def putida_stratum(key, spec):
    if spec['kind'] == 'carbon' and spec['carbon'] in PREVIEWED_PUTIDA_CARBON:
        return 'previewed'
    if spec['kind'] == 'nitrogen' and spec['nitrogen'] == 'Ammonium chloride':
        return 'previewed'      # glucose + ammonium = the previewed glucose condition
    return {'carbon': 'blind_carbon', 'nitrogen': 'blind_nitrogen', 'supplement': 'blind_supplement'}[spec['kind']]


def labels_putida():
    exps = read_tsv_gz(DATA / 'feba_Putida_experiments.tsv.gz')
    by_cond = defaultdict(list)
    specs = {}
    excluded = []
    for e in exps:
        key, spec = putida_condition_key(e)
        if key is None:
            excluded.append({'expName': e['expName'], 'expDesc': e['expDesc'], 'reason': spec})
            continue
        by_cond[key].append(e['expName'])
        specs[key] = spec
    want = {x for v in by_cond.values() for x in v}
    fit = defaultdict(dict)
    for r in read_tsv_gz(DATA / 'feba_Putida_fitness.tsv.gz'):
        if r['expName'] in want:
            fit[r['locusId']][r['expName']] = float(r['fit'])
    labels = {}
    for key, ex in by_cond.items():
        stratum = putida_stratum(key, specs[key])
        for g, fe in fit.items():
            vals = [fe[x] for x in ex if x in fe]
            if not vals:
                continue
            mf = sum(vals) / len(vals)
            lab = 'L' if mf < -2.0 else ('V' if mf > -1.0 else 'A')
            per = ['L' if v < -2.0 else ('V' if v > -1.0 else 'A') for v in vals]
            robust = lab in ('L', 'V') and len(vals) >= 2 and all(p == lab for p in per)
            labels[f'{g}|{key}'] = {'gene': g, 'condition': key, 'label': lab, 'mean_fit': mf, 'n_rep': len(vals),
                                    'replicate_calls': per, 'robust': robust, 'stratum': stratum}
    # Nogales 2020 Table S7 (previewed; the design probes reproduced its 13 glucose FPV genes)
    s7 = read_xlsx(NOGALES_S7)['Sheet1']
    nog = {}
    for row in s7[1:]:
        if not row or not row[0]:
            continue
        nog[str(row[0]).strip()] = {'glucose': (float(row[1]), row[2]), 'acetate': (float(row[3]), row[4]),
                                    'p-coumarate': (float(row[5]), row[6])}
    summary = {'n_experiments': len(exps), 'n_used': len(want), 'conditions': {
        k: {'experiments': v, 'spec': specs[k], 'stratum': putida_stratum(k, specs[k])} for k, v in sorted(by_cond.items())},
        'excluded_experiments': excluded, 'n_labelled_pairs': len(labels),
        'label_counts_by_stratum': {s: dict(Counter(x['label'] for x in labels.values() if x['stratum'] == s))
                                    for s in sorted({x['stratum'] for x in labels.values()})},
        'robust_by_stratum': {s: sum(1 for x in labels.values() if x['stratum'] == s and x['robust'])
                              for s in sorted({x['stratum'] for x in labels.values()})},
        'nogales_s7_genes': len(nog)}
    return labels, nog, summary


def cmd_labels(_args):
    lab, summ = labels_ecoli()
    write_json(DATA / 'labels_ecoli.json', {'phase': PHASE, 'summary': summ, 'labels': lab})
    print('E. coli', json.dumps({k: v for k, v in summ.items() if k not in (
        'rbtnseq_experiments_per_tong_condition',)}, default=str)[:3000])
    lab, nog, summ = labels_putida()
    write_json(DATA / 'labels_putida.json', {'phase': PHASE, 'summary': summ, 'labels': lab, 'nogales_s7': nog})
    print('P. putida', json.dumps({k: v for k, v in summ.items() if k not in ('conditions', 'excluded_experiments')},
                                  default=str)[:3000])
    ledger('labels')


# ------------------------------------------------------------------ models -> generic LP

class LP:
    """Generic LP: max c.x s.t. row_lb <= A x <= row_ub, lb <= x <= ub (picklable)."""

    def __init__(self, name, rxns, lb, ub, rows, objective, gpr, genes, background_off, meta):
        self.name, self.rxns, self.lb, self.ub = name, rxns, lb, ub
        self.rows = rows                  # list of (dict idx->coef, lo, hi)
        self.objective = objective        # reaction id
        self.gpr = gpr                    # reaction id -> rule string ('' = no rule)
        self.genes = genes                # gene ids that can be deleted
        self.background_off = background_off   # genes deleted in every genotype (strain background)
        self.meta = meta
        self.index = {r: i for i, r in enumerate(rxns)}


def gpr_alive(rule, off):
    if not rule or not rule.strip():
        return True
    toks = []
    for t in rule.replace('(', ' ( ').replace(')', ' ) ').split():
        tl = t.lower()
        if tl in ('and', 'or'):
            toks.append(tl)
        elif t in ('(', ')'):
            toks.append(t)
        else:
            toks.append('False' if t in off else 'True')
    return bool(eval(' '.join(toks), {'__builtins__': {}}, {}))  # only True/False/and/or/() reach eval


def dead_reactions(lp, off_genes, gpr_override=None):
    gpr = dict(lp.gpr)
    if gpr_override:
        gpr.update(gpr_override)
    off = set(off_genes)
    return sorted(r for r, rule in gpr.items() if rule and any(g in off for g in _rule_genes(rule))
                  and not gpr_alive(rule, off))


_RULE_CACHE = {}
_DEAD_CACHE = {}


def gene_dead_map(lp, gpr_override=None):
    """gene -> indices of the reactions whose rule becomes false when the gene and the strain
    background genes are deleted (reactions killed by the background alone are already fixed at 0).
    Cached per process. Same result as dead_reactions() for every gene (checked in validate)."""
    key = (lp.name, tuple(sorted((gpr_override or {}).items())))
    if key in _DEAD_CACHE:
        return _DEAD_CACHE[key]
    gpr = dict(lp.gpr)
    gpr.update(gpr_override or {})
    by_gene = defaultdict(list)
    for r, rule in gpr.items():
        if rule:
            for g in _rule_genes(rule):
                by_gene[g].append(r)
    bg = set(lp.background_off)
    bg_dead = {r for r, rule in gpr.items() if rule and bg and not gpr_alive(rule, bg)}
    out = {}
    for g in lp.genes:
        off = bg | {g}
        out[g] = sorted(lp.index[r] for r in by_gene.get(g, []) if r not in bg_dead and not gpr_alive(gpr[r], off))
    _DEAD_CACHE[key] = out
    return out


def _rule_genes(rule):
    s = _RULE_CACHE.get(rule)
    if s is None:
        s = {t for t in rule.replace('(', ' ').replace(')', ' ').split() if t.lower() not in ('and', 'or')}
        _RULE_CACHE[rule] = s
    return s


def build_ecoli(variant='archived'):
    """iML1515 on the archived CENSUS M9 medium exactly as pilot_probe.load() of the design phase
    (every bound clamped to [-100, 100]; exchanges closed for uptake; medium components opened at the
    file bounds; glucose uptake 10; biotin/cobalamin/thiamine uptake 1e-4 ('archived') or 0 ('novit')),
    biomass: BIOMASS_Ec_iML1515_core_75p37M free [0, 100], other biomass fixed 0; GLCDpp blocked (the
    paper's PQQ correction for K-12, protocol section 4); BW25113 background genes deleted."""
    import cobra
    m = cobra.io.load_json_model(str(ECOLI_MODEL))
    entries = {e['reaction_id']: e for e in json.loads(ECOLI_MEDIUM.read_text())['exchange_constraints']}
    lb, ub = [], []
    rxns = [r.id for r in m.reactions]
    for r in m.reactions:
        lo, hi = max(-CAP, r.lower_bound), min(CAP, r.upper_bound)
        if r.id.startswith('EX_'):
            lo, hi = 0.0, min(CAP, max(0.0, r.upper_bound))
            if r.id in entries and r.id != 'EX_glc__D_e':
                e = entries[r.id]
                lo, hi = max(-CAP, e['lower_bound']), min(CAP, e['upper_bound'])
                if r.id in ('EX_btn_e', 'EX_cbl1_e', 'EX_thm_e'):
                    lo = -1e-4 if variant == 'archived' else 0.0
        lb.append(lo)
        ub.append(hi)
    idx = {r: i for i, r in enumerate(rxns)}
    lb[idx['EX_glc__D_e']] = -10.0
    core = 'BIOMASS_Ec_iML1515_core_75p37M'
    for r in rxns:
        if 'biomass' in r.lower():
            lb[idx[r]], ub[idx[r]] = 0.0, 0.0
    lb[idx[core]], ub[idx[core]] = 0.0, CAP
    lb[idx['GLCDpp']], ub[idx['GLCDpp']] = 0.0, 0.0
    rows = []
    for met in m.metabolites:
        rows.append(({idx[r.id]: float(c) for r, c in ((r, r.metabolites[met]) for r in met.reactions)}, 0.0, 0.0))
    gpr = {r.id: r.gene_reaction_rule for r in m.reactions}
    genes = sorted(g.id for g in m.genes if g.id != 's0001')
    lp = LP('ecoli_' + variant, rxns, lb, ub, rows, core, gpr, genes, list(BW25113_DELETED),
            {'model_sha256': sha256(ECOLI_MODEL), 'medium_sha256': sha256(ECOLI_MEDIUM), 'variant': variant,
             'compartment': {r.id: sorted({mm.compartment for mm in r.metabolites}) for r in m.reactions}})
    for r in dead_reactions(lp, BW25113_DELETED):
        lp.lb[idx[r]], lp.ub[idx[r]] = 0.0, 0.0
    lp.meta['background_reactions_off'] = dead_reactions(lp, BW25113_DELETED)
    return lp


def putida_gpr():
    import libsbml
    doc = libsbml.readSBML(str(PUTIDA_SBML))
    model = doc.getModel()
    fbc = model.getPlugin('fbc')
    genes = [fbc.getGeneProduct(i).getLabel() for i in range(fbc.getNumGeneProducts())]
    gpr, comp = {}, {}
    for i in range(model.getNumReactions()):
        r = model.getReaction(i)
        ga = r.getPlugin('fbc').getGeneProductAssociation()
        gpr[r.getId()[2:]] = ga.getAssociation().toInfix() if ga else ''
        sp = [model.getSpecies(r.getReactant(k).getSpecies()) for k in range(r.getNumReactants())] + \
             [model.getSpecies(r.getProduct(k).getSpecies()) for k in range(r.getNumProducts())]
        comp[r.getId()[2:]] = sorted({s.getCompartment() for s in sp if s is not None})
    return genes, gpr, comp


def build_putida(variant='model'):
    """iJN1462 as the frozen CENSUS problem (original_data of maintenance_full_fba.json.gz: archived
    glucose medium, glucose uptake 10, ATPM 0.92, flux cap 100), BiomassKT2440_Core2 freed to
    [0, 100] (as the design-phase scans). variant 'model': all genes of the reconstruction present;
    'kt2440': the 17 pWW0 (TOL plasmid) genes deleted in every genotype."""
    bundle = json.load(gzip.open(PUTIDA_BUNDLE))
    base = bundle['original_data']
    rxns = [v['name'] for v in base['variables']]
    lb = [float(v['lb']) for v in base['variables']]
    ub = [float(v['ub']) for v in base['variables']]
    idx = {r: i for i, r in enumerate(rxns)}
    lb[idx['BiomassKT2440_Core2']], ub[idx['BiomassKT2440_Core2']] = 0.0, CAP
    rows = []
    for c in base['constraints']:
        lo = c['lb'] if c['lb'] is not None else -math.inf
        hi = c['ub'] if c['ub'] is not None else math.inf
        rows.append(({idx[j]: float(a) for j, a in c['expression'].items()}, lo, hi))
    genes, gpr, comp = putida_gpr()
    if set(gpr) != set(rxns):
        raise RuntimeError('SBML reactions do not match the frozen bundle')
    plasmid = sorted(g for g in genes if not g.startswith('PP_'))
    background = plasmid if variant == 'kt2440' else []
    lp = LP('putida_' + variant, rxns, lb, ub, rows, 'BiomassKT2440_Core2', gpr, sorted(genes), background,
            {'bundle_sha256': sha256(PUTIDA_BUNDLE), 'sbml_sha256': sha256(PUTIDA_SBML), 'variant': variant,
             'compartment': comp, 'plasmid_genes': plasmid})
    for r in dead_reactions(lp, background):
        lp.lb[idx[r]], lp.ub[idx[r]] = 0.0, 0.0
    lp.meta['background_reactions_off'] = dead_reactions(lp, background) if background else []
    return lp


def load_lp(key):
    """key = 'ecoli:archived' | 'ecoli:novit' | 'putida:model' | 'putida:kt2440' (cached pickle)."""
    import pickle
    CACHE.mkdir(parents=True, exist_ok=True)
    org, variant = key.split(':')
    if org == 'toy':
        return _lp_from_state(pickle.loads((CACHE / 'lp_toy_toy.pkl').read_bytes()))
    src = sha256(ECOLI_MODEL)[:12] + sha256(ECOLI_MEDIUM)[:12] if org == 'ecoli' else \
        sha256(PUTIDA_BUNDLE)[:12] + sha256(PUTIDA_SBML)[:12]
    code = hashlib.sha256((inspect_source(build_ecoli) + inspect_source(build_putida)).encode()).hexdigest()[:12]
    p = CACHE / f'lp_{org}_{variant}_{src}_{code}.pkl'
    if p.exists():
        return _lp_from_state(pickle.loads(p.read_bytes()))
    if (org, variant) == ('ecoli', 'frozen'):
        lp = build_ecoli_frozen()       # case-specific tests: the frozen growth setting, no strain background
    else:
        lp = build_ecoli(variant) if org == 'ecoli' else build_putida(variant)
    tmp = p.with_suffix(f'.tmp{os.getpid()}')
    tmp.write_bytes(pickle.dumps(dict(vars(lp))))     # plain dict: loadable from any __main__
    tmp.replace(p)
    return lp


def _lp_from_state(state):
    if isinstance(state, LP):
        return state
    obj = LP.__new__(LP)
    obj.__dict__.update(state)
    return obj


def inspect_source(fn):
    import inspect
    return inspect.getsource(fn)


# ------------------------------------------------------------------ conditions -> bounds

def ecoli_conditions():
    out = []
    for c, (exs, nc) in TONG_CARBON.items():
        rec = {'id': f'tong:{c}', 'source': 'Tong2020', 'carbon_source': c, 'stratum': 'blind',
               'tags': [f'C:{c}']}
        if exs is None:
            rec.update({'expressible': False, 'reason': 'no exchange or transport reaction in iML1515'})
        else:
            per = C_PER_GLUCOSE / nc / len(exs)
            bounds = {'EX_glc__D_e': [0.0, None]}
            for ex in exs:
                bounds[ex] = [-per, None]
            rec.update({'expressible': True, 'bounds': bounds, 'uptake_mmol_gdw_h': per,
                        'note': 'carbon-matched (60 mmol C gDW-1 h-1); None = keep the base upper bound'})
        out.append(rec)
    return out


def putida_conditions(summary):
    out = []
    for key, d in summary['conditions'].items():
        spec, stratum = d['spec'], d['stratum']
        rec = {'id': key, 'source': 'RB-TnSeq (Fitness Browser 2026-10)', 'spec': spec, 'stratum': stratum,
               'experiments': d['experiments'], 'tags': []}
        bounds = {}
        missing = []
        if spec['kind'] == 'carbon':
            ex, nc = PUTIDA_COMPOUND[spec['carbon']]
            rec['tags'].append('C:' + spec['carbon'])
            if ex is None or nc is None:
                rec.update({'expressible': False, 'reason': f"no exchange for {spec['carbon']} in iJN1462"})
                out.append(rec)
                continue
            if spec['carbon'] != 'D-Glucose':
                bounds['EX_glc__D_e'] = [0.0, None]
            bounds[ex] = [-C_PER_GLUCOSE / nc, None]
        elif spec['kind'] == 'nitrogen':
            ex, _ = PUTIDA_COMPOUND[spec['nitrogen']]
            rec['tags'] += ['C:D-Glucose', 'N:' + spec['nitrogen']]
            if ex is None:
                rec.update({'expressible': False, 'reason': f"no exchange for {spec['nitrogen']} in iJN1462"})
                out.append(rec)
                continue
            if ex != 'EX_nh4_e':
                bounds['EX_nh4_e'] = [0.0, None]
                bounds[ex] = [-N_SOURCE_UPTAKE, None]
        else:   # glucose + 20AA mix (optionally minus one)
            rec['tags'] += ['C:D-Glucose', 'supp:20AA']
            for aa, ex in AA20.items():
                if aa != spec['aa_minus']:
                    bounds[ex] = [-AA_SUPPLEMENT_UPTAKE, None]
        if spec.get('vitamins'):
            rec['tags'].append('vitamins:RCH2')
            for ex in RCH2_VITAMIN_EXCHANGES:
                bounds[ex] = [-VITAMIN_TRACE, None]
            missing = ['pyridoxine', '4-aminobenzoate', 'lipoate', 'riboflavin', 'thiamine', 'folate']
        rec.update({'expressible': True, 'bounds': bounds, 'vitamins_without_exchange': missing})
        out.append(rec)
    return out


def condition_bounds(lp, cond):
    """Full lb/ub vectors of the base LP with the condition's exchange settings applied."""
    lb, ub = list(lp.lb), list(lp.ub)
    for ex, (lo, hi) in cond.get('bounds', {}).items():
        i = lp.index[ex]
        if lo is not None:
            lb[i] = lo
        if hi is not None:
            ub[i] = hi
    return lb, ub


# ------------------------------------------------------------------ edits (corrections, random controls)

def edit_applies(edit, cond):
    scope = edit.get('when_tags_any')
    if not scope:
        return True
    return any(t in cond.get('tags', []) for t in scope)


def apply_edits(lp, lb, ub, edits, cond):
    """Edits: {'reaction', 'type': 'remove' | 'restrict_forward_only' | 'restrict_reverse_only' |
    'bounds', 'bounds': [lo, hi], 'when_tags_any': [...]} (pure bound restrictions), or
    {'type': 'gpr', 'reaction', 'rule'} (returned as a GPR override). Returns (lb, ub, gpr_override,
    widened) where widened is True if any bound was relaxed (disables the stored-optimum shortcut)."""
    lb, ub = list(lb), list(ub)
    gpr_override = {}
    widened = False
    for e in edits:
        if not edit_applies(e, cond):
            continue
        if e['type'] == 'gpr':
            gpr_override[e['reaction']] = e['rule']
            widened = True
            continue
        i = lp.index[e['reaction']]
        lo, hi = lb[i], ub[i]
        if e['type'] == 'remove':
            nlo, nhi = 0.0, 0.0
        elif e['type'] == 'restrict_forward_only':
            nlo, nhi = max(lo, 0.0), hi
        elif e['type'] == 'restrict_reverse_only':
            nlo, nhi = lo, min(hi, 0.0)
        elif e['type'] == 'intersect':
            # frozen-protocol semantics: "intersection with the current bounds (a correction never widens a bound)"
            nlo, nhi = max(lo, e['bounds'][0]), min(hi, e['bounds'][1])
            if nlo > nhi:
                nlo = nhi = 0.0 if nlo <= 0.0 <= nhi else nlo
        elif e['type'] == 'bounds':
            nlo, nhi = e['bounds']
            if nlo < lo or nhi > hi:
                widened = True
        else:
            raise ValueError(f"unknown edit type {e['type']}")
        lb[i], ub[i] = nlo, nhi
    return lb, ub, gpr_override, widened


# ------------------------------------------------------------------ Gurobi scan engine (worker side)

_W = {}   # per-worker cache: lp key -> (gurobi env, model, vars, LP)


def _worker_init():
    os.environ.setdefault('OMP_NUM_THREADS', '1')


def _gurobi(key):
    if key in _W:
        return _W[key]
    import gurobipy as gp
    from gurobipy import GRB
    lp = load_lp(key)
    env = gp.Env(empty=True)
    env.setParam('OutputFlag', 0)
    env.start()
    m = gp.Model(lp.name, env=env)
    for k, v in LP_PARAMS.items():
        m.setParam(k, v)
    x = m.addVars(len(lp.rxns), lb=lp.lb, ub=lp.ub, name=[f'v{i}' for i in range(len(lp.rxns))])
    xs = [x[i] for i in range(len(lp.rxns))]
    for k, (coefs, lo, hi) in enumerate(lp.rows):
        expr = gp.LinExpr(list(coefs.values()), [xs[i] for i in coefs])
        if lo == hi:
            m.addLConstr(expr, GRB.EQUAL, lo)
        else:
            if lo is not None and lo > -math.inf:
                m.addLConstr(expr, GRB.GREATER_EQUAL, lo)
            if hi is not None and hi < math.inf:
                m.addLConstr(expr, GRB.LESS_EQUAL, hi)
    m.setObjective(xs[lp.index[lp.objective]], GRB.MAXIMIZE)
    m.update()
    _W[key] = (env, m, xs, lp)
    return _W[key]


def _solve(m, xs, want_x=True):
    from gurobipy import GRB
    m.optimize()
    st = m.Status
    if st == GRB.OPTIMAL:
        return m.ObjVal, (m.getAttr('X', xs) if want_x else None), 'optimal'
    if st == GRB.INFEASIBLE:
        return 0.0, None, 'infeasible'
    # numerical trouble: one retry from scratch with the other simplex (dual) and NumericFocus 3
    m.reset()
    m.setParam('NumericFocus', 3)
    m.setParam('Method', 1)
    m.optimize()
    st2 = m.Status
    m.setParam('NumericFocus', 0)
    m.setParam('Method', LP_PARAMS['Method'])
    if st2 == GRB.OPTIMAL:
        return m.ObjVal, (m.getAttr('X', xs) if want_x else None), 'optimal_retry'
    if st2 == GRB.INFEASIBLE:
        return 0.0, None, 'infeasible_retry'
    return None, None, f'unresolved_{st}_{st2}'


def _set_bounds(xs, lb, ub, m=None):
    if m is not None:
        m.setAttr('LB', xs, list(lb))
        m.setAttr('UB', xs, list(ub))
        return
    for v, lo, hi in zip(xs, lb, ub):
        v.LB = lo
        v.UB = hi


def _support(vals):
    pos = [i for i, v in enumerate(vals) if v > ZERO]
    neg = [i for i, v in enumerate(vals) if v < -ZERO]
    return pos, neg


def scan_task(task):
    """One condition x one edit set. task keys: lp_key, cond, edits, genes (None = all), mode
    ('full' = solve every deletion; 'fast' = exact shortcuts), baseline (optional stored optima:
    {'wt_support': (pos, neg), 'gene_support': {g: (pos, neg)}, 'growth': {g: value}} of the
    UNEDITED model on the same condition), keep_support (store optimum supports for later reuse)."""
    tb = time.time()
    env, m, xs, lp = _gurobi(task['lp_key'])
    t0 = time.time()
    cond = task['cond']
    blb, bub = condition_bounds(lp, cond)
    lb, ub, gpr_override, widened = apply_edits(lp, blb, bub, task.get('edits') or [], cond)
    _set_bounds(xs, lb, ub, m)
    wt, wx, wst = _solve(m, xs)
    res = {'cond': cond['id'], 'edit_set': task.get('edit_set_id'), 'wt_growth': wt, 'wt_status': wst,
           'growth': {}, 'status': {}, 'n_lp': 1, 'n_fast_wt': 0, 'n_reuse': 0, 'mode': task['mode'],
           'sec_build': t0 - tb}
    keep = task.get('keep_support', False)
    if keep and wx is not None:
        res['wt_support'] = _support(wx)
        res['gene_support'] = {}
    if wt is None or wx is None:
        # the (edited) wild type cannot be solved or is infeasible: every mutant is infeasible too
        for g in (lp.genes if task.get('genes') is None else task['genes']):
            res['growth'][g] = 0.0 if wst.startswith('infeasible') else None
            res['status'][g] = 'wt_' + wst
        res['sec'] = time.time() - t0
        return res
    baseline = task.get('baseline')
    if baseline is None and task.get('baseline_path'):
        b = _baseline(task['baseline_path'])
        baseline = {'wt_support': b['wt_support'], 'gene_support': b['gene_support'], 'growth': b['growth'],
                    'sets': b.get('sets')}
    use_reuse = baseline is not None and not widened and task['mode'] == 'fast' and \
        baseline.get('wt_support') is not None
    if use_reuse:
        # reaction bounds tightened by the edits relative to the unedited condition
        tight_pos = {i for i in range(len(xs)) if ub[i] < bub[i] and ub[i] <= ZERO}
        tight_neg = {i for i in range(len(xs)) if lb[i] > blb[i] and lb[i] >= -ZERO}
        other_change = any((ub[i] < bub[i] and ub[i] > ZERO) or (lb[i] > blb[i] and lb[i] < -ZERO)
                           for i in range(len(xs)))
        if other_change:
            use_reuse = False
    genes = (lp.genes if task.get('genes') is None else task['genes'])
    dmap = gene_dead_map(lp, gpr_override)
    for g in genes:
        di = dmap[g]
        if task['mode'] == 'fast' and all(abs(wx[i]) <= ZERO for i in di):
            # the wild-type optimum is feasible for the mutant: mutant optimum = wild-type optimum
            res['growth'][g] = wt
            res['status'][g] = 'fast_wt'
            res['n_fast_wt'] += 1
            continue
        if use_reuse:
            sets_ = baseline.get('sets')
            if sets_ is not None:
                pos, neg = sets_['genes'].get(g, sets_['wt'])
            else:
                pos, neg = (frozenset(x) for x in baseline['gene_support'].get(g, baseline['wt_support']))
            if not any(i in pos for i in tight_pos) and not any(i in neg for i in tight_neg) \
                    and g in baseline['growth'] and baseline['growth'][g] is not None:
                # the unedited mutant optimum survives every edit: it stays optimal
                res['growth'][g] = baseline['growth'][g]
                res['status'][g] = 'reuse_baseline'
                res['n_reuse'] += 1
                continue
        # never read LB/UB back from Gurobi here: with lazy updates a pending restore would be read as
        # the deleted value and deletions would silently accumulate. Restore from the lb/ub arrays.
        for i in di:
            xs[i].LB = 0.0
            xs[i].UB = 0.0
        val, vx, st = _solve(m, xs, want_x=keep)
        res['n_lp'] += 1
        res['growth'][g] = val
        res['status'][g] = st
        if keep and vx is not None:
            res['gene_support'][g] = _support(vx)
        for i in di:
            xs[i].LB = lb[i]
            xs[i].UB = ub[i]
    res['sec'] = time.time() - t0
    return res


def run_tasks(tasks, workers=MAX_WORKERS, fn=None):
    if not tasks:
        return []
    workers = max(1, min(workers, MAX_WORKERS, len(tasks)))
    ctx = multiprocessing.get_context('spawn')
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_worker_init) as ex:
        return list(ex.map(fn or scan_task, tasks))


def _baseline(path):
    """Worker-side cache of a stored baseline scan (pickle written by write_baseline)."""
    import pickle
    k = ('baseline', str(path))
    if k not in _W:
        b = pickle.loads(Path(path).read_bytes())
        if b.get('wt_support') is not None:
            b['sets'] = {'wt': tuple(frozenset(x) for x in b['wt_support']),
                         'genes': {g: tuple(frozenset(x) for x in sup) for g, sup in b['gene_support'].items()}}
        _W[k] = b
    return _W[k]


def safe_name(s):
    return re.sub(r'[^A-Za-z0-9_.+-]+', '_', s)


def write_baseline(path, cond, scan):
    """Baseline = the UNEDITED model's scan on one condition, with optimum supports for reuse."""
    import pickle
    rec = {'cond_id': cond['id'], 'wt_growth': scan['wt_growth'], 'growth': scan['growth'],
           'status': scan['status'], 'wt_support': scan.get('wt_support'),
           'gene_support': scan.get('gene_support', {}),
           'calls': {f: calls_from_scan(scan, f) for f in (LETHAL_FRACTION,) + SENSITIVITY_FRACTIONS}}
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(path) + f'.tmp{os.getpid()}')
    tmp.write_bytes(pickle.dumps(rec))
    tmp.replace(path)
    return rec


def edited_task(task):
    """One edit set over several conditions, reusing stored baselines; returns only the calls that
    differ from the baseline calls (per threshold), plus the edited wild-type growth per condition.
    task: lp_key, edits, edit_set_id, conds (list), baseline_dir, genes (None = all)."""
    out = {'edit_set': task['edit_set_id'], 'conds': {}, 'n_lp': 0, 'n_fast_wt': 0, 'n_reuse': 0, 'sec': 0.0,
           'pid': os.getpid(), 'first_in_worker': ('seen', task['lp_key']) not in _W}
    _W[('seen', task['lp_key'])] = True
    for cond in task['conds']:
        base = _baseline(Path(task['baseline_dir']) / (safe_name(cond['id']) + '.pkl'))
        r = scan_task({'lp_key': task['lp_key'], 'cond': cond, 'edits': task['edits'], 'mode': 'fast',
                       'baseline': {'wt_support': base['wt_support'], 'gene_support': base['gene_support'],
                                    'growth': base['growth'], 'sets': base.get('sets')},
                       'genes': task.get('genes'), 'edit_set_id': task['edit_set_id']})
        rec = {'wt_growth': r['wt_growth'], 'wt_status': r['wt_status'], 'changed': {}}
        for f in (LETHAL_FRACTION,) + SENSITIVITY_FRACTIONS:
            new = calls_from_scan(r, f)
            old = base['calls'][f]
            rec['changed'][f] = {g: c for g, c in new.items() if old.get(g) != c}
        if task.get('return_growth'):
            rec['growth'] = r['growth']
            rec['status'] = r['status']
        out['conds'][cond['id']] = rec
        for k in ('n_lp', 'n_fast_wt', 'n_reuse'):
            out[k] += r[k]
        out['sec'] += r['sec']
    return out


def fva_task(task):
    """Flux range of each listed reaction on one condition (uncorrected model, biomass >= 0 free)."""
    from gurobipy import GRB
    env, m, xs, lp = _gurobi(task['lp_key'])
    cond = task['cond']
    blb, bub = condition_bounds(lp, cond)
    lb, ub, _, _ = apply_edits(lp, blb, bub, task.get('edits') or [], cond)
    _set_bounds(xs, lb, ub, m)
    out = {}
    obj = xs[lp.index[lp.objective]]
    for r in task['reactions']:
        v = xs[lp.index[r]]
        rng = []
        for sense in (GRB.MINIMIZE, GRB.MAXIMIZE):
            m.setObjective(v, sense)
            m.optimize()
            rng.append(m.ObjVal if m.Status == GRB.OPTIMAL else None)
        out[r] = rng
    m.setObjective(obj, GRB.MAXIMIZE)
    m.update()
    return out


# ------------------------------------------------------------------ calls and metrics

def calls_from_scan(scan, fraction=LETHAL_FRACTION):
    """gene -> 'V' (viable) | 'L' (lethal) | None (unresolved / wild type unscorable)."""
    wt = scan['wt_growth']
    out = {}
    for g, v in scan['growth'].items():
        if v is None:
            out[g] = None
        elif wt is None or wt <= NO_GROWTH_ABS:
            out[g] = 'L'          # the (edited) wild type does not grow: every mutant is lethal
        else:
            out[g] = 'V' if v >= fraction * wt else 'L'
    return out


def mcc(tp, tn, fp, fn):
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / den if den else 0.0


def confusion(pairs):
    """pairs: iterable of (label, call) with label/call in {'V','L'}. Positive class = viable."""
    tp = sum(1 for l, c in pairs if l == 'V' and c == 'V')
    tn = sum(1 for l, c in pairs if l == 'L' and c == 'L')
    fp = sum(1 for l, c in pairs if l == 'L' and c == 'V')   # false-positive viability (FPV)
    fn = sum(1 for l, c in pairs if l == 'V' and c == 'L')   # false lethal
    return {'TP': tp, 'TN': tn, 'FPV': fp, 'FN_false_lethal': fn, 'MCC': mcc(tp, tn, fp, fn), 'n': tp + tn + fp + fn}


def binom_upper(k, n):
    """P(X >= k), X ~ Bin(n, 1/2), exact."""
    if n == 0:
        return 1.0
    return sum(math.comb(n, i) for i in range(k, n + 1)) / 2 ** n


def compare(labels, before, after):
    """labels: key -> {'gene','condition','label','robust'}; before/after: (gene, cond) -> call.
    Returns the predeclared metrics."""
    used = [(k, l) for k, l in labels.items() if l['label'] in ('V', 'L')
            and before.get((l['gene'], l['condition'])) in ('V', 'L')
            and after.get((l['gene'], l['condition'])) in ('V', 'L')]
    b = [(l['label'], before[(l['gene'], l['condition'])]) for _, l in used]
    a = [(l['label'], after[(l['gene'], l['condition'])]) for _, l in used]
    cb, ca = confusion(b), confusion(a)
    fixed = [k for k, l in used if l['label'] == 'L' and before[(l['gene'], l['condition'])] == 'V'
             and after[(l['gene'], l['condition'])] == 'L']
    new_fl = [k for k, l in used if l['label'] == 'V' and before[(l['gene'], l['condition'])] == 'V'
              and after[(l['gene'], l['condition'])] == 'L']
    new_fl_robust = [k for k in new_fl if labels[k].get('robust')]
    broke_tn = [k for k, l in used if l['label'] == 'L' and before[(l['gene'], l['condition'])] == 'L'
                and after[(l['gene'], l['condition'])] == 'V']
    fixed_fn = [k for k, l in used if l['label'] == 'V' and before[(l['gene'], l['condition'])] == 'L'
                and after[(l['gene'], l['condition'])] == 'V']
    per_gene = defaultdict(int)
    for k, l in used:
        cb_ok = before[(l['gene'], l['condition'])] == l['label']
        ca_ok = after[(l['gene'], l['condition'])] == l['label']
        per_gene[l['gene']] += int(ca_ok) - int(cb_ok)
    npos = sum(1 for d in per_gene.values() if d > 0)
    nneg = sum(1 for d in per_gene.values() if d < 0)
    bpair, cpair = len(fixed) + len(fixed_fn), len(new_fl) + len(broke_tn)
    return {'n_pairs': len(used), 'before': cb, 'after': ca, 'delta_MCC': ca['MCC'] - cb['MCC'],
            'FPV_fixed': len(fixed), 'FPV_fixed_pairs': fixed,
            'new_false_lethals_all': len(new_fl), 'new_false_lethals_robust': len(new_fl_robust),
            'new_false_lethal_pairs': new_fl, 'new_false_lethal_pairs_robust': new_fl_robust,
            'correct_lethal_turned_viable': len(broke_tn), 'false_lethal_turned_viable': len(fixed_fn),
            'sign_test_gene': {'n_improved': npos, 'n_worsened': nneg,
                               'p_one_sided': binom_upper(npos, npos + nneg),
                               'min_attainable_p': 0.5 ** (npos + nneg) if npos + nneg else 1.0},
            'mcnemar_pairs': {'b_improved': bpair, 'c_worsened': cpair,
                              'p_one_sided': binom_upper(bpair, bpair + cpair)}}


# ------------------------------------------------------------------ blinding guard

def assert_unblinded(args, strata):
    blind = [s for s in strata if s.startswith('blind')]
    if not blind:
        return {'blind': False}
    token = getattr(args, 'unblind', None)
    if not token:
        raise SystemExit(f'REFUSED: strata {blind} are BLIND. Pass --unblind <sha256 of {FROZEN}> after the '
                         'frozen protocol has been committed and pushed.')
    if not FROZEN.exists():
        raise SystemExit(f'REFUSED: {FROZEN} does not exist')
    if sha256(FROZEN) != token:
        raise SystemExit('REFUSED: --unblind does not match the sha256 of the frozen protocol')
    proto = REPO / 'docs/census/curation_pilot_protocol.md'
    if token not in proto.read_text():
        raise SystemExit('REFUSED: the frozen protocol sha256 is not recorded in the (tracked) protocol document')
    plan_ok = (OUT / 'evaluation_plan.sha256').exists() and \
        (OUT / 'evaluation_plan.sha256').read_text().split()[0] == sha256(PLAN)
    if not plan_ok:
        raise SystemExit('REFUSED: evaluation_plan.json changed after it was written')
    ledger('unblind', frozen_sha256=token, strata=blind)
    return {'blind': True, 'frozen_sha256': token}


# ------------------------------------------------------------------ corrections from the frozen protocol

SCOPE_TAGS = {'glucose': ['C:Glucose', 'C:D-Glucose']}   # glucose present as a carbon source
SCOPE_ALWAYS = {'aerobic'}                                # every held-out experiment is aerobic


def parse_scope(kind):
    """Frozen-protocol edit 'kind' text -> condition tags (None = every condition). The frozen protocol
    states condition specificity only in prose, e.g. 'remove (condition-specific: glucose)'."""
    m = re.search(r'condition-specific:\s*([A-Za-z0-9 _-]+)', kind or '')
    if not m:
        return None
    key = m.group(1).strip().lower()
    if key in SCOPE_ALWAYS:
        return None
    if key in SCOPE_TAGS:
        return list(SCOPE_TAGS[key])
    raise SystemExit(f'unmapped condition scope {key!r} in {kind!r}: amend the plan before evaluating')


def corrections_from_frozen(path=FROZEN):
    """{case: {'organism', 'genes', 'corrections': {name: {'role', 'run_by_default', 'edits'}}}} from the
    frozen protocol (results/census/curation_pilot/frozen_protocol.json, sha256 ac46b87e...):
    cases.<case>.corrections.<name>.edits.<reaction> = {'bounds': [lo, hi], 'base_bounds', 'kind',
    'application': 'intersection with the current bounds'}; role 'primary' is the one the section 7
    decision uses."""
    d = json.loads(Path(path).read_text())
    out = {}
    for case, c in d['cases'].items():
        corr = {}
        for name, cc in c['corrections'].items():
            edits = []
            for rxn, e in sorted(cc['edits'].items()):
                ed = {'reaction': rxn, 'type': 'intersect', 'bounds': list(e['bounds']),
                      'base_bounds': e.get('base_bounds'), 'kind': e.get('kind')}
                scope = parse_scope(e.get('kind', ''))
                if scope:
                    ed['when_tags_any'] = scope
                edits.append(ed)
            corr[name] = {'role': cc.get('role'), 'run_by_default': cc.get('run_by_default'), 'edits': edits}
        prim = [n for n, v in corr.items() if v['role'] == 'primary']
        if len(prim) != 1:
            raise SystemExit(f'{case}: expected exactly one primary correction, found {prim}')
        out[case] = {'organism': c['organism'], 'genes': sorted(c['genes']), 'corrections': corr,
                     'primary': prim[0], 'novelty_class': c.get('novelty_class')}
    return out


def counterfactual_edits(path):
    """Naive first-found-bypass fixes (protocol sec. 5.3), computed by the CENSUS driver in stage 2.
    Accepted file: {case: [reaction ids removed]} or {case: {'B': [...]}}; each reaction fixed to 0."""
    if not path:
        return {}
    d = json.loads(Path(path).read_text())
    out = {}
    for case, v in d.items():
        rx = v.get('B') if isinstance(v, dict) else v
        out[case] = [{'reaction': r, 'type': 'intersect', 'bounds': [0.0, 0.0], 'kind': 'remove (counterfactual)'}
                     for r in rx]
    return out


# Design-phase corrections, copied ONLY to exercise the code on PREVIEWED data (putida glucose,
# acetate, p-coumarate) and on synthetic checks. The evaluation itself reads the frozen protocol.
DESIGN_PREVIEW_CORRECTIONS_PUTIDA = {
    'carAB': [{'reaction': 'CBMKr', 'type': 'restrict_reverse_only'}],     # design: CBMKr ub 0
    'proB': [{'reaction': 'ORNCD', 'type': 'remove'}],                    # design: ORNCD both 0
}


# ------------------------------------------------------------------ random-edit control

def counted_pool(lp):
    """Protocol section 4: single-compartment, non-exchange reactions (no EX_/DM_/sink_, no biomass)."""
    comp = lp.meta['compartment']
    pool = []
    for r in lp.rxns:
        if r.startswith(('EX_', 'DM_', 'sink_', 'SK_')) or 'biomass' in r.lower() or r == lp.objective:
            continue
        if len(comp.get(r, [])) == 1:
            pool.append(r)
    return pool


FVA_TOL = 1e-9


def edit_kind(e):
    t = e['type']
    if t == 'remove' or (t in ('bounds', 'intersect') and list(e['bounds']) == [0.0, 0.0]):
        return 'remove'
    if t in ('restrict_forward_only', 'restrict_reverse_only'):
        return 'restrict'
    if t == 'intersect' and e.get('base_bounds'):
        (blo, bhi), (lo, hi) = e['base_bounds'], e['bounds']
        if blo < 0.0 < bhi and ((lo == 0.0 and hi == bhi) or (hi == 0.0 and lo == blo)):
            return 'restrict'
    raise SystemExit(f'no predeclared random counterpart for edit {e}: amend the plan before evaluating')


def draw_matched(orig_edits, elig_remove, elig_restrict, rng, exclude=()):
    """One random edit set matched to orig_edits edit by edit: same type (removal or direction
    restriction), same condition scope, distinct reactions, none of them edited by the correction.
    elig_remove: sorted list; elig_restrict: {reaction: [removable directions]}."""
    used = set(exclude)
    out = []
    rkeys = sorted(elig_restrict)
    for e in orig_edits:
        if edit_kind(e) == 'remove':
            cand = [r for r in elig_remove if r not in used]
            r = rng.choice(cand)
            ne = {'reaction': r, 'type': 'remove'}
        else:
            cand = [r for r in rkeys if r not in used]
            r = rng.choice(cand)
            d = rng.choice(sorted(elig_restrict[r]))
            ne = {'reaction': r, 'type': 'restrict_reverse_only' if d == 'forward' else 'restrict_forward_only'}
        if e.get('when_tags_any'):
            ne['when_tags_any'] = list(e['when_tags_any'])
        used.add(r)
        out.append(ne)
    return out


def eligibility(lp_key, dev_cond, exclude, workers):
    """Random-edit pools on the development condition, uncorrected wild type, biomass free (>= 0):
    removal-eligible = counted reactions (section 4 rule) that are not blocked (FVA min < -1e-9 or
    max > 1e-9); restriction-eligible = reversible counted reactions with the removed direction not
    blocked. Reactions with fixed bounds (lb == ub) and the correction's own reactions are excluded."""
    lp = load_lp(lp_key)
    pool = [r for r in counted_pool(lp) if r not in exclude and lp.lb[lp.index[r]] != lp.ub[lp.index[r]]]
    n = max(1, min(workers, MAX_WORKERS))
    chunks = [pool[i::n] for i in range(n)]
    res = run_tasks([{'lp_key': lp_key, 'cond': dev_cond, 'reactions': ch} for ch in chunks if ch], n, fva_task)
    rng = {}
    for r in res:
        rng.update(r)
    elig_remove = sorted(r for r in pool if rng[r][0] is not None and rng[r][1] is not None
                         and (rng[r][0] < -FVA_TOL or rng[r][1] > FVA_TOL))
    elig_restrict = {}
    for r in pool:
        i = lp.index[r]
        if not (lp.lb[i] < 0.0 < lp.ub[i]) or rng[r][0] is None or rng[r][1] is None:
            continue
        dirs = [d for d, ok in (('forward', rng[r][1] > FVA_TOL), ('reverse', rng[r][0] < -FVA_TOL)) if ok]
        if dirs:
            elig_restrict[r] = dirs
    return {'pool_size': len(pool), 'eligible_remove': elig_remove, 'eligible_restrict': elig_restrict,
            'fva': rng}


def draw_random_edits(n_remove, n_restrict, eligible_remove, eligible_restrict, rng, scope=None):
    """eligible_restrict: list of (reaction, direction_removed) with direction in {'forward','reverse'}."""
    rem = rng.sample(eligible_remove, n_remove) if n_remove else []
    taken = set(rem)
    cand = [x for x in eligible_restrict if x[0] not in taken]
    res = rng.sample(cand, n_restrict) if n_restrict else []
    edits = [{'reaction': r, 'type': 'remove'} for r in rem]
    for r, d in res:
        edits.append({'reaction': r, 'type': 'restrict_reverse_only' if d == 'forward' else 'restrict_forward_only'})
    if scope:
        for e in edits:
            e['when_tags_any'] = scope
    return edits


# ------------------------------------------------------------------ commands: conditions, timing

def cmd_conditions(args):
    lab = json.loads((DATA / 'labels_putida.json').read_text())
    sets = {'ecoli': ecoli_conditions(), 'putida': putida_conditions(lab['summary'])}
    variants = {'ecoli': ['ecoli:archived', 'ecoli:novit'], 'putida': ['putida:model', 'putida:kt2440']}
    tasks = []
    for org, conds in sets.items():
        for key in variants[org]:
            for c in conds:
                if c['expressible']:
                    tasks.append({'lp_key': key, 'cond': c, 'edits': [], 'genes': [], 'mode': 'fast'})
    res = run_tasks(tasks, args.workers)
    wt = defaultdict(dict)
    for t, r in zip(tasks, res):
        wt[t['cond']['id']][t['lp_key']] = r['wt_growth']
    for org, conds in sets.items():
        for c in conds:
            c['wt_growth_uncorrected'] = wt.get(c['id'], {})
            prim = variants[org][0]
            g = c['wt_growth_uncorrected'].get(prim)
            c['scorable_primary'] = bool(c['expressible'] and g is not None and g > NO_GROWTH_ABS)
            if c['expressible'] and not c['scorable_primary']:
                c['reason'] = f'uncorrected wild type does not grow in {prim} (growth {g})'
        write_json(DATA / f'conditions_{org}.json', {'phase': PHASE, 'label': 'NUMERICAL (model only, no labels)',
                                                     'lp_params': LP_PARAMS, 'conditions': conds})
        n = Counter((c['stratum'], c['expressible'], c['scorable_primary']) for c in conds)
        print(org, dict(n))
    ledger('conditions')


def cmd_timing(args):
    """Runtime on the DEVELOPMENT condition (glucose), model only, no labels joined:
    (1) one single-gene scan in 'full' mode (every deletion solved) and in 'fast' mode (exact
    shortcuts; the mode every evaluation uses), one worker; (2) random edit sets of the predeclared
    kind (one removal + one direction restriction, eligible pool, fast mode with stored-optimum
    reuse), 8 workers; (3) FVA eligibility. Then extrapolates to the predeclared evaluation."""
    out = {'label': 'NUMERICAL (model only, no labels)', 'lp_params': LP_PARAMS, 'rows': [], 'random_sets': {}}
    n_cond = {}
    for org in ('ecoli', 'putida'):
        d = json.loads((DATA / f'conditions_{org}.json').read_text())['conditions']
        n_cond[org] = {s: sum(1 for c in d if c['stratum'] == s and c.get('scorable_primary'))
                       for s in sorted({c['stratum'] for c in d})}
    for org in ('ecoli', 'putida'):
        key, cond = PRIMARY_LP[org], DEV_COND[org]
        scans = {}
        for mode in ('full', 'fast'):
            t0 = time.time()
            r = run_tasks([{'lp_key': key, 'cond': cond, 'edits': [], 'mode': mode, 'keep_support': True}], 1)[0]
            wall = time.time() - t0
            row = {'lp_key': key, 'mode': mode, 'n_genes': len(r['growth']), 'n_lp': r['n_lp'],
                   'n_fast_wt': r['n_fast_wt'], 'scan_sec_in_worker': round(r['sec'], 2),
                   'wall_sec_including_spawn_and_build': round(wall, 2), 'wt_growth': r['wt_growth']}
            out['rows'].append(row)
            scans[mode] = r
            print(row, flush=True)
        a, b = scans['full']['growth'], scans['fast']['growth']
        out.setdefault('fast_vs_full', {})[key] = {
            'max_abs_growth_diff': max(abs((a[g] or 0) - (b[g] or 0)) for g in a),
            'calls_identical': calls_from_scan(scans['full']) == calls_from_scan(scans['fast']), 'n_genes': len(a)}
        bdir = OUT / f'timing/baseline_{org}'
        write_baseline(bdir / (safe_name(cond['id']) + '.pkl'), cond, scans['fast'])
        t0 = time.time()
        el = eligibility(key, cond, set(), args.workers)
        t_el = time.time() - t0
        rng = random.Random(RANDOM_SEED)
        proto = [{'reaction': 'x', 'type': 'remove'}, {'reaction': 'y', 'type': 'restrict_forward_only'}]
        sets = [draw_matched(proto, el['eligible_remove'], el['eligible_restrict'], rng) for _ in range(args.n_random or 32)]
        t0 = time.time()
        res = run_tasks([{'lp_key': key, 'edits': e, 'edit_set_id': f't{k}', 'conds': [cond],
                          'baseline_dir': str(bdir)} for k, e in enumerate(sets)], args.workers, edited_task)
        wall = time.time() - t0
        per = [r['sec'] for r in res]
        steady = [r['sec'] for r in res if not r['first_in_worker']] or per
        out['random_sets'][org] = {'n_sets': len(sets), 'wall_sec_8_workers': round(wall, 2),
                                   'worker_sec_per_set_condition_mean': sum(steady) / len(steady),
                                   'worker_sec_per_set_condition_mean_incl_first_solve': sum(per) / len(per),
                                   'worker_sec_per_set_condition_median': sorted(per)[len(per) // 2],
                                   'worker_sec_per_set_condition_max': max(per),
                                   'n_lp_mean': sum(r['n_lp'] for r in res) / len(res),
                                   'eligibility_sec': round(t_el, 1), 'pool_size': el['pool_size'],
                                   'n_eligible_remove': len(el['eligible_remove']),
                                   'n_eligible_restrict': len(el['eligible_restrict'])}
        print(org, out['random_sets'][org], flush=True)
    # extrapolation to the predeclared evaluation (primary model, 8 workers)
    est = {}
    cases = {'ecoli': 4, 'putida': 2}      # gpsA, folD, prs, carA/carB control; carAB, proB
    for org in ('ecoli', 'putida'):
        nb = sum(v for s, v in n_cond[org].items() if s.startswith('blind'))
        fast = next(r for r in out['rows'] if r['lp_key'] == PRIMARY_LP[org] and r['mode'] == 'fast')
        full = next(r for r in out['rows'] if r['lp_key'] == PRIMARY_LP[org] and r['mode'] == 'full')
        rs = out['random_sets'][org]
        w = MAX_WORKERS
        base_h = nb * fast['scan_sec_in_worker'] / w / 3600
        corr_h = cases[org] * 2 * nb * rs['worker_sec_per_set_condition_mean'] / w / 3600
        rand_h = cases[org] * N_RANDOM * nb * rs['worker_sec_per_set_condition_mean'] / w / 3600
        elig_h = cases[org] * (rs['eligibility_sec'] + 30) / 3600
        est[org] = {'blind_conditions': nb, 'conditions_by_stratum': n_cond[org],
                    'one_full_scan_sec_1worker_full_mode': full['scan_sec_in_worker'],
                    'one_full_scan_sec_1worker_fast_mode': fast['scan_sec_in_worker'],
                    'full_scan_all_blind_conditions_h_8workers_fast': round(base_h, 3),
                    'corrections_and_naive_h_8workers': round(corr_h, 3),
                    'random_control_h_8workers': round(rand_h, 2),
                    'eligibility_h': round(elig_h, 3),
                    'total_h_8workers_primary_model': round(base_h + corr_h + rand_h + elig_h, 2),
                    'sensitivity_model_without_random_control_h': round(base_h + corr_h, 3),
                    'note': 'random-edit cost varies with the edits drawn (an edit on a reaction used by the '
                            'wild-type optimum forces many re-solves); mean over the timing draws'}
    out['estimate'] = est
    write_json(OUT / 'timing/timing_dev_glucose.json', out)
    print(json.dumps(out['fast_vs_full']))
    print(json.dumps(est, indent=1))


# ------------------------------------------------------------------ validation (previewed + synthetic)

def unit_checks():
    res = []

    def check(name, ok, detail=''):
        res.append({'check': name, 'ok': bool(ok), 'detail': detail})

    # GPR evaluation
    check('gpr_or', gpr_alive('a or b', {'a'}) is True)
    check('gpr_and', gpr_alive('a and b', {'a'}) is False)
    check('gpr_nested', gpr_alive('(a and b) or (c and d)', {'a', 'c'}) is False)
    check('gpr_nested_alive', gpr_alive('(a and b) or (c and d)', {'a'}) is True)
    check('gpr_empty', gpr_alive('', {'a'}) is True)
    # MCC and sign test
    check('mcc_perfect', abs(mcc(5, 5, 0, 0) - 1.0) < 1e-12)
    check('mcc_inverse', abs(mcc(0, 0, 5, 5) + 1.0) < 1e-12)
    check('mcc_symmetric_classes', abs(mcc(7, 3, 2, 1) - mcc(3, 7, 1, 2)) < 1e-12)
    check('binom_5_of_5', abs(binom_upper(5, 5) - 1 / 32) < 1e-12)
    check('binom_0_of_0', binom_upper(0, 0) == 1.0)
    hp = holm({'a': 0.01, 'b': 0.04, 'c': 0.03, 'd': 0.5, 'e': 0.001})
    check('holm', all(abs(hp[k] - v) < 1e-12 for k, v in
                      {'e': 0.005, 'a': 0.04, 'c': 0.09, 'b': 0.09, 'd': 0.5}.items()), hp)
    # compare(): synthetic labels and calls with known answer
    labels = {
        'g1|c': {'gene': 'g1', 'condition': 'c', 'label': 'L', 'robust': True},    # FPV fixed
        'g2|c': {'gene': 'g2', 'condition': 'c', 'label': 'V', 'robust': True},    # new false lethal (robust)
        'g3|c': {'gene': 'g3', 'condition': 'c', 'label': 'V', 'robust': False},   # new false lethal (single)
        'g4|c': {'gene': 'g4', 'condition': 'c', 'label': 'V', 'robust': True},    # unchanged TP
        'g5|c': {'gene': 'g5', 'condition': 'c', 'label': 'L', 'robust': True},    # unchanged FPV
        'g6|c': {'gene': 'g6', 'condition': 'c', 'label': 'A', 'robust': False},   # ambiguous: excluded
    }
    before = {('g1', 'c'): 'V', ('g2', 'c'): 'V', ('g3', 'c'): 'V', ('g4', 'c'): 'V', ('g5', 'c'): 'V',
              ('g6', 'c'): 'V'}
    after = dict(before)
    after.update({('g1', 'c'): 'L', ('g2', 'c'): 'L', ('g3', 'c'): 'L', ('g6', 'c'): 'L'})
    cmp_ = compare(labels, before, after)
    check('compare_fixed', cmp_['FPV_fixed'] == 1, cmp_['FPV_fixed'])
    check('compare_new_fl_all', cmp_['new_false_lethals_all'] == 2)
    check('compare_new_fl_robust', cmp_['new_false_lethals_robust'] == 1)
    check('compare_n_pairs', cmp_['n_pairs'] == 5)
    check('compare_sign', cmp_['sign_test_gene']['n_improved'] == 1 and cmp_['sign_test_gene']['n_worsened'] == 2)
    # calls with a relative threshold
    sc = {'wt_growth': 1.0, 'growth': {'a': 0.5, 'b': 0.09, 'c': 0.1, 'd': None}}
    cl = calls_from_scan(sc)
    check('calls_threshold', cl == {'a': 'V', 'b': 'L', 'c': 'V', 'd': None}, cl)
    sc2 = {'wt_growth': 0.0, 'growth': {'a': 0.0}}
    check('calls_dead_wt', calls_from_scan(sc2) == {'a': 'L'})
    # edits and scopes
    lp = LP('toy', ['A', 'B'], [-10.0, 0.0], [10.0, 10.0], [], 'B', {'A': '', 'B': ''}, [], [], {})
    lb, ub, _, w = apply_edits(lp, lp.lb, lp.ub, [{'reaction': 'A', 'type': 'restrict_forward_only'}], {'tags': []})
    check('edit_forward_only', lb[0] == 0.0 and ub[0] == 10.0 and not w)
    lb, ub, _, w = apply_edits(lp, lp.lb, lp.ub, [{'reaction': 'A', 'type': 'remove', 'when_tags_any': ['C:x']}],
                               {'tags': ['C:y']})
    check('edit_scope_skips', lb[0] == -10.0 and ub[0] == 10.0)
    lb, ub, _, w = apply_edits(lp, lp.lb, lp.ub, [{'reaction': 'A', 'type': 'remove', 'when_tags_any': ['C:x']}],
                               {'tags': ['C:x']})
    check('edit_scope_applies', lb[0] == 0.0 and ub[0] == 0.0)
    # random draws are reproducible with a fixed seed and match the correction edit by edit
    pool = [f'R{i}' for i in range(50)]
    rpool = {f'R{i}': (['forward'] if i % 3 else ['forward', 'reverse']) for i in range(50)}
    proto = [{'reaction': 'X', 'type': 'intersect', 'bounds': [0.0, 0.0], 'base_bounds': [0.0, 100.0]},
             {'reaction': 'Y', 'type': 'intersect', 'bounds': [-100.0, 0.0], 'base_bounds': [-100.0, 100.0],
              'when_tags_any': ['C:Glucose']},
             {'reaction': 'Z', 'type': 'intersect', 'bounds': [0.0, 0.0], 'base_bounds': [-100.0, 100.0]}]
    e1 = draw_matched(proto, pool, rpool, random.Random(20261103), {'R1'})
    e2 = draw_matched(proto, pool, rpool, random.Random(20261103), {'R1'})
    check('random_reproducible', e1 == e2, e1)
    check('random_types_matched', [edit_kind(e) for e in e1] == ['remove', 'restrict', 'remove'], e1)
    check('random_scope_matched', e1[1].get('when_tags_any') == ['C:Glucose'] and 'when_tags_any' not in e1[0])
    check('random_distinct_and_excluded', len({e['reaction'] for e in e1}) == 3 and 'R1' not in
          {e['reaction'] for e in e1})
    check('edit_kind_restrict_forward', edit_kind({'type': 'intersect', 'bounds': [0.0, 100.0],
                                                   'base_bounds': [-100.0, 100.0]}) == 'restrict')
    check('scope_glucose', parse_scope('remove (condition-specific: glucose)') == ['C:Glucose', 'C:D-Glucose'])
    check('scope_aerobic', parse_scope('remove (condition-specific: aerobic)') is None)
    check('scope_none', parse_scope('remove (gene-less)') is None)
    lp2 = LP('toy', ['A'], [-100.0], [100.0], [], 'A', {'A': ''}, [], [], {})
    lb2, ub2, _, w2 = apply_edits(lp2, lp2.lb, lp2.ub, [{'reaction': 'A', 'type': 'intersect',
                                                          'bounds': [-100.0, 0.0]}], {'tags': []})
    check('intersect_never_widens', lb2 == [-100.0] and ub2 == [0.0] and not w2)
    # xlsx reader on the malformed Tong Table S1 (prepended bytes)
    try:
        s = read_xlsx(TONG_DIR / 'mBio.02259-20-st001.xlsx')
        check('xlsx_prepended_bytes', 'S1A - Endpoint Biomass' in s and len(s['S1A - Endpoint Biomass']) == 3797,
              len(s.get('S1A - Endpoint Biomass', [])))
    except Exception as exc:   # noqa: BLE001
        check('xlsx_prepended_bytes', False, repr(exc))
    return res


def build_toy_lp():
    rxns = ['EX_S', 'R1', 'R2', 'R3', 'R4', 'BIO']
    lb = [-10.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    ub = [CAP, CAP, CAP, CAP, CAP, CAP]
    # metabolites: S, A, B, C   (EX_S: -> S  written as  S + EX_S = 0 convention: EX_S negative = uptake)
    rows = [({0: -1.0, 1: -1.0}, 0.0, 0.0),            # S: uptake (EX_S < 0) produces S; R1 consumes
            ({1: 1.0, 2: -1.0, 3: -1.0}, 0.0, 0.0),    # A
            ({2: 1.0, 4: 1.0, 5: -1.0}, 0.0, 0.0),     # B
            ({3: 1.0, 4: -1.0}, 0.0, 0.0)]             # C
    gpr = {'EX_S': '', 'R1': 'g1', 'R2': 'g2 or g3', 'R3': 'g4', 'R4': 'g5', 'BIO': ''}
    return LP('toy', rxns, lb, ub, rows, 'BIO', gpr, ['g1', 'g2', 'g3', 'g4', 'g5'], [],
              {'compartment': {r: ['c'] for r in rxns}})


def _toy_task(edits, mode, genes=None, gene_sets=None):
    import pickle
    p = CACHE / 'lp_toy_toy.pkl'
    CACHE.mkdir(parents=True, exist_ok=True)
    p.write_bytes(pickle.dumps(dict(vars(build_toy_lp()))))
    return {'lp_key': 'toy:toy', 'cond': {'id': 'toy', 'tags': [], 'bounds': {}}, 'edits': edits, 'mode': mode,
            'keep_support': True}


def cmd_validate(args):
    import pickle
    report = {'phase': PHASE, 'label': 'NUMERICAL', 'unit_checks': unit_checks()}
    # synthetic network through the real engine (spawned worker)
    CACHE.mkdir(parents=True, exist_ok=True)
    (CACHE / 'lp_toy_toy.pkl').write_bytes(pickle.dumps(dict(vars(build_toy_lp()))))
    toy = run_tasks([_toy_task([], 'full'), _toy_task([], 'fast'),
                     _toy_task([{'reaction': 'R3', 'type': 'remove'}], 'full'),
                     _toy_task([{'reaction': 'R2', 'type': 'remove'}], 'full')], 4)
    exp = [{'g1': 0.0, 'g2': 10.0, 'g3': 10.0, 'g4': 10.0, 'g5': 10.0},
           {'g1': 0.0, 'g2': 10.0, 'g3': 10.0, 'g4': 10.0, 'g5': 10.0},
           {'g1': 0.0, 'g2': 10.0, 'g3': 10.0, 'g4': 10.0, 'g5': 10.0},
           {'g1': 0.0, 'g2': 10.0, 'g3': 10.0, 'g4': 0.0, 'g5': 0.0}]
    for name, r, e in zip(['toy_full', 'toy_fast', 'toy_remove_R3', 'toy_remove_R2'], toy, exp):
        got = {g: round(v, 9) for g, v in r['growth'].items()}
        report['unit_checks'].append({'check': name, 'ok': got == e and abs(r['wt_growth'] - 10.0) < 1e-9,
                                      'detail': {'got': got, 'wt': r['wt_growth'], 'n_lp': r['n_lp']}})
    # P. putida glucose (PREVIEWED): reproduce Nogales 2020 Table S7's 13 glucose FPV genes
    lab = json.loads((DATA / 'labels_putida.json').read_text())
    nog = lab['nogales_s7']
    cond = {'id': 'previewed:glucose', 'tags': ['C:D-Glucose'], 'bounds': {}}
    carbon = {'glucose': cond,
              'acetate': {'id': 'previewed:acetate', 'tags': ['C:Potassium acetate'],
                          'bounds': {'EX_glc__D_e': [0.0, None], 'EX_ac_e': [-30.0, None]}},
              'p-coumarate': {'id': 'previewed:p-coumarate', 'tags': ['C:p-Coumaric acid'],
                              'bounds': {'EX_glc__D_e': [0.0, None], 'EX_T4hcinnm_e': [-60.0 / 9, None]}}}
    tasks = []
    for cname, c in carbon.items():
        tasks.append({'lp_key': 'putida:model', 'cond': c, 'edits': [], 'mode': 'full', 'keep_support': True,
                      'edit_set_id': 'none'})
        tasks.append({'lp_key': 'putida:model', 'cond': c, 'edits': [], 'mode': 'fast', 'keep_support': True,
                      'edit_set_id': 'none_fast'})
    for corr, edits in DESIGN_PREVIEW_CORRECTIONS_PUTIDA.items():
        for cname, c in carbon.items():
            tasks.append({'lp_key': 'putida:model', 'cond': c, 'edits': edits, 'mode': 'full',
                          'edit_set_id': corr})
    t0 = time.time()
    scans = run_tasks(tasks, args.workers)
    report['putida_previewed_scan_wall_sec'] = round(time.time() - t0, 1)
    byk = {(t['cond']['id'], t['edit_set_id']): s for t, s in zip(tasks, scans)}
    design_summary = json.loads((DESIGN / 'putida/probes/scan_summary.json').read_text())
    target13 = sorted(g for g, v in nog.items() if v['glucose'][1] == 'FP')
    rows = []
    for cname, c in carbon.items():
        base_full = byk[(c['id'], 'none')]
        base_fast = byk[(c['id'], 'none_fast')]
        # design-phase rule (absolute no-growth 1e-6, Nogales cut -2.7) and predeclared rule (0.1 x WT)
        for rule in ('design_abs_1e-6', 'predeclared_0.1xWT'):
            def call(scan, g):
                v = scan['growth'].get(g)
                if v is None:
                    return None
                if rule == 'design_abs_1e-6':
                    return 'V' if v > 1e-6 else 'L'
                return 'V' if v >= LETHAL_FRACTION * scan['wt_growth'] else 'L'
            fpv = sorted(g for g, v in nog.items() if g in base_full['growth'] and call(base_full, g) == 'V'
                         and v[cname][0] <= -2.7)
            pairs = [('L' if v[cname][0] <= -2.7 else 'V', call(base_full, g)) for g, v in nog.items()
                     if g in base_full['growth']]
            conf = confusion(pairs)
            row = {'carbon': cname, 'rule': rule, 'FPV_genes': fpv, **conf}
            if cname == 'glucose':
                row['reproduces_13_nogales_FPV'] = fpv == target13
            drow = next(r for r in design_summary['rows'] if r['correction'] == 'none' and r['carbon'] == cname)
            row['design_scan_summary'] = {k: drow[k] for k in ('TP_growth_ok', 'FP_growth_but_essential', 'TN',
                                                               'FN_nogrowth_but_dispensable', 'MCC')}
            rows.append(row)
        fast_eq = all((base_full['growth'][g] is None) == (base_fast['growth'][g] is None) and
                      abs((base_full['growth'][g] or 0) - (base_fast['growth'][g] or 0)) <= 1e-7
                      for g in base_full['growth'])
        report['unit_checks'].append({'check': f'putida_{cname}_fast_equals_full', 'ok': fast_eq,
                                      'detail': {'n_lp_full': base_full['n_lp'], 'n_lp_fast': base_fast['n_lp'],
                                                 'n_fast_wt': base_fast['n_fast_wt']}})
        # design-phase scans as a second reference (growth values per gene)
        dscan = json.loads((DESIGN / f'putida/probes/scan_none_{cname}.json').read_text())['growth']
        mism = [g for g in dscan if g in base_full['growth'] and
                ((dscan[g] is None or dscan[g] <= 1e-6) != (base_full['growth'][g] is None or
                                                            base_full['growth'][g] <= 1e-6))]
        report['unit_checks'].append({'check': f'putida_{cname}_matches_design_scan_calls', 'ok': not mism,
                                      'detail': mism[:20]})
    report['putida_previewed_rows'] = rows
    # corrected previewed scans versus the design-phase correction scans (same edits)
    crow = []
    for corr in DESIGN_PREVIEW_CORRECTIONS_PUTIDA:
        for cname, c in carbon.items():
            s = byk[(c['id'], corr)]
            b = byk[(c['id'], 'none')]
            labels = {f'{g}|{c["id"]}': {'gene': g, 'condition': c['id'],
                                         'label': 'L' if v[cname][0] <= -2.7 else 'V', 'robust': False}
                      for g, v in nog.items() if g in b['growth']}
            before = {(g, c['id']): ('V' if (b['growth'][g] or 0) > 1e-6 else 'L') for g in b['growth']}
            after = {(g, c['id']): ('V' if (s['growth'][g] or 0) > 1e-6 else 'L') for g in s['growth']}
            cm = compare(labels, before, after)
            drow = next(r for r in design_summary['rows'] if r['correction'] == corr and r['carbon'] == cname)
            ok = (cm['after']['FPV'] == drow['FP_growth_but_essential'] and cm['after']['TP'] == drow['TP_growth_ok']
                  and cm['after']['TN'] == drow['TN'] and abs(cm['after']['MCC'] - drow['MCC']) < 1e-9)
            crow.append({'correction': corr, 'carbon': cname, 'after': cm['after'], 'FPV_fixed': cm['FPV_fixed'],
                         'new_false_lethals_all': cm['new_false_lethals_all'],
                         'design': {k: drow[k] for k in ('TP_growth_ok', 'FP_growth_but_essential', 'TN', 'MCC')},
                         'matches_design': ok})
            report['unit_checks'].append({'check': f'putida_corr_{corr}_{cname}_matches_design', 'ok': ok})
    report['putida_previewed_corrections'] = crow
    # exact shortcuts under edits: fast mode with stored-optimum reuse == full solves (previewed glucose)
    import pickle
    bdir = OUT / 'validation/baseline_putida_model'
    for cname, c in carbon.items():
        write_baseline(bdir / (safe_name(c['id']) + '.pkl'), c, byk[(c['id'], 'none')])
    lpp = load_lp('putida:model')
    el_pool = sorted(counted_pool(lpp))
    rr = random.Random(RANDOM_SEED)
    rand_sets = [[{'reaction': r, 'type': 'remove'} for r in rr.sample(el_pool, 2)] for _ in range(4)]
    rand_sets += [[{'reaction': r, 'type': 'restrict_forward_only'} for r in rr.sample(
        [x for x in el_pool if lpp.lb[lpp.index[x]] < 0 < lpp.ub[lpp.index[x]]], 2)] for _ in range(2)]
    sets = list(DESIGN_PREVIEW_CORRECTIONS_PUTIDA.values()) + rand_sets
    t_full = [{'lp_key': 'putida:model', 'cond': carbon['glucose'], 'edits': e, 'mode': 'full',
               'edit_set_id': f'set{k}'} for k, e in enumerate(sets)]
    t_fast = [{'lp_key': 'putida:model', 'edits': e, 'edit_set_id': f'set{k}', 'conds': [carbon['glucose']],
               'baseline_dir': str(bdir), 'return_growth': True} for k, e in enumerate(sets)]
    t0 = time.time()
    rf = run_tasks(t_full, args.workers)
    t1 = time.time()
    rq = run_tasks(t_fast, args.workers, edited_task)
    t2 = time.time()
    base_g = byk[(carbon['glucose']['id'], 'none')]
    base_calls = calls_from_scan(base_g)
    for k, (a, b) in enumerate(zip(rf, rq)):
        bg = b['conds'][carbon['glucose']['id']]
        same = all((a['growth'][g] is None) == (bg['growth'][g] is None) and
                   abs((a['growth'][g] or 0) - (bg['growth'][g] or 0)) <= 1e-7 for g in a['growth'])
        calls_full = calls_from_scan(a)
        ch = {g: cl for g, cl in calls_full.items() if base_calls.get(g) != cl}
        same_changes = ch == bg['changed'][LETHAL_FRACTION]
        report['unit_checks'].append({'check': f'reuse_equals_full_set{k}', 'ok': same and same_changes,
                                      'detail': {'edits': sets[k], 'n_lp_fast': b['n_lp'], 'n_reuse': b['n_reuse'],
                                                 'n_fast_wt': b['n_fast_wt'], 'n_changed': len(ch)}})
        # delta_mcc_fast == compare() on the same pairs
        labels = {f'{g}|{carbon["glucose"]["id"]}': {'gene': g, 'condition': carbon['glucose']['id'],
                                                     'label': 'L' if v['glucose'][0] <= -2.7 else 'V',
                                                     'robust': (hash(g) % 2 == 0)}
                  for g, v in nog.items() if g in base_g['growth']}
        before = {(g, carbon['glucose']['id']): cl for g, cl in base_calls.items()}
        after = {(g, carbon['glucose']['id']): cl for g, cl in calls_full.items()}
        cm = compare(labels, before, after)
        lab_idx = {(l['gene'], l['condition']): (l['label'], l['robust']) for l in labels.values()}
        conf = confusion([(l['label'], before[(l['gene'], l['condition'])]) for l in labels.values()
                          if before.get((l['gene'], l['condition'])) in ('V', 'L')])
        dm = delta_mcc_fast(lab_idx, before, (conf['TP'], conf['TN'], conf['FPV'], conf['FN_false_lethal']),
                            {(g, carbon['glucose']['id']): cl for g, cl in ch.items()})
        okd = (abs(dm['delta_MCC'] - cm['delta_MCC']) < 1e-12 and dm['FPV_fixed'] == cm['FPV_fixed'] and
               dm['new_false_lethals_all'] == cm['new_false_lethals_all'] and
               dm['new_false_lethals_robust'] == cm['new_false_lethals_robust'])
        report['unit_checks'].append({'check': f'delta_mcc_fast_equals_compare_set{k}', 'ok': okd,
                                      'detail': {'fast': dm, 'compare_dMCC': cm['delta_MCC']}})
    report['timing_edit_sets_glucose'] = {'n_sets': len(sets), 'full_wall_sec': round(t1 - t0, 1),
                                          'fast_reuse_wall_sec': round(t2 - t1, 1)}
    # E. coli LP == frozen base problem with the frozen growth edits (bounds and rows), background aside
    fp = json.loads(FROZEN.read_text()) if FROZEN.exists() else None
    if fp:
        bnd = json.load(gzip.open(REPO / fp['organisms']['ecoli']['base_bundle']))['problem']
        V = {v['name']: (v['lb'], v['ub']) for v in bnd['variables']}
        V.update({k: tuple(v) for k, v in fp['organisms']['ecoli']['growth']['edits'].items()})
        lpe = load_lp('ecoli:archived')
        bg = set(lpe.meta['background_reactions_off'])
        bdiff = [r for r in lpe.rxns if r not in bg and (lpe.lb[lpe.index[r]], lpe.ub[lpe.index[r]]) != V.get(r)]
        rdiff = sum(1 for (coefs, lo, hi), c in zip(lpe.rows, bnd['constraints'])
                    if {lpe.index[k]: v for k, v in c['expression'].items()} != coefs or (c['lb'], c['ub']) != (lo, hi))
        report['unit_checks'].append({'check': 'ecoli_lp_equals_frozen_base_problem', 'ok': not bdiff and not rdiff,
                                      'detail': {'bound_diffs': bdiff[:10], 'row_diffs': rdiff,
                                                 'background_reactions_off': sorted(bg)}})
        lpp_ = load_lp('putida:model')
        pb = json.load(gzip.open(REPO / fp['organisms']['putida']['base_bundle']))['original_data']
        PV = {v['name']: (v['lb'], v['ub']) for v in pb['variables']}
        PV.update({k: tuple(v) for k, v in fp['organisms']['putida']['growth']['edits'].items()})
        pdiff = [r for r in lpp_.rxns if (lpp_.lb[lpp_.index[r]], lpp_.ub[lpp_.index[r]]) != PV.get(r)]
        report['unit_checks'].append({'check': 'putida_lp_equals_frozen_base_problem', 'ok': not pdiff,
                                      'detail': pdiff[:10]})
        cf = corrections_from_frozen()
        bb = []
        for case, c in cf.items():
            lpx = lpe if c['organism'] == 'ecoli' else lpp_
            for name, cs in c['corrections'].items():
                for e in cs['edits']:
                    i = lpx.index[e['reaction']]
                    if e.get('base_bounds') and [lpx.lb[i], lpx.ub[i]] != list(e['base_bounds']):
                        bb.append((case, name, e['reaction'], [lpx.lb[i], lpx.ub[i]], e['base_bounds']))
                    edit_kind(e)        # every frozen edit has a predeclared random counterpart
        report['unit_checks'].append({'check': 'frozen_correction_base_bounds_match_lp', 'ok': not bb, 'detail': bb})
        report['frozen_corrections_parsed'] = {c: {n: v['edits'] for n, v in x['corrections'].items()}
                                               for c, x in cf.items()}
    for key in ('putida:model', 'putida:kt2440', 'ecoli:archived'):
        lpx = load_lp(key)
        dm_ = gene_dead_map(lpx)
        bad = [g for g in lpx.genes if dm_[g] != sorted(lpx.index[r] for r in dead_reactions(
            lpx, set(lpx.background_off) | {g}) if r not in set(lpx.meta.get('background_reactions_off', [])))]
        report['unit_checks'].append({'check': f'gene_dead_map_{key}', 'ok': not bad, 'detail': bad[:10]})
    report['all_ok'] = all(c['ok'] for c in report['unit_checks'])
    write_json(OUT / 'validation/validation_report.json', report)
    for c in report['unit_checks']:
        print(('OK  ' if c['ok'] else 'FAIL'), c['check'], '' if c['ok'] else c.get('detail'))
    for r in rows:
        print(r['carbon'], r['rule'], 'FPV', r['FPV'], 'TN', r['TN'], 'TP', r['TP'], 'FN', r['FN_false_lethal'],
              'MCC', round(r['MCC'], 4), r.get('reproduces_13_nogales_FPV', ''))
    print('ALL OK' if report['all_ok'] else 'SOME CHECKS FAILED')


# ------------------------------------------------------------------ evaluation (guarded)

PRIMARY_LP = {'ecoli': 'ecoli:archived', 'putida': 'putida:model'}
SENSITIVITY_LP = {'ecoli': 'ecoli:novit', 'putida': 'putida:kt2440'}
BLIND_STRATA = {'ecoli': ['blind'], 'putida': ['blind_carbon', 'blind_nitrogen', 'blind_supplement']}
DEV_COND = {'ecoli': {'id': 'dev:glucose', 'tags': ['C:Glucose'], 'bounds': {}},
            'putida': {'id': 'dev:glucose', 'tags': ['C:D-Glucose'], 'bounds': {}}}
N_RANDOM = 1000
RANDOM_SEED = 20261103


def load_plan_checked():
    if not PLAN.exists():
        raise SystemExit('REFUSED: evaluation_plan.json does not exist (write it with the plan command first)')
    rec = (OUT / 'evaluation_plan.sha256').read_text().split()[0]
    if rec != sha256(PLAN):
        raise SystemExit('REFUSED: evaluation_plan.json does not match its recorded sha256')
    plan = json.loads(PLAN.read_text())
    k = plan['constants']
    mine = plan_constants()
    if k != mine:
        diff = {x: (k.get(x), mine.get(x)) for x in set(k) | set(mine) if k.get(x) != mine.get(x)}
        raise SystemExit(f'REFUSED: script constants differ from the predeclared plan: {diff}')
    return plan


def eval_labels(org, cond_ids, lp, synthetic=False):
    """Labelled pairs used by the evaluation: label V or L, condition in cond_ids, gene a deletable
    model gene that is not a background gene, not a pair consulted at design time."""
    if synthetic:
        rng = random.Random(RANDOM_SEED)
        out = {}
        for c in sorted(cond_ids):
            for g in lp.genes:
                lab = 'L' if rng.random() < 0.05 else 'V'
                out[f'{g}|{c}'] = {'gene': g, 'condition': c, 'label': lab, 'robust': rng.random() < 0.7,
                                   'stratum': 'synthetic'}
        return out
    d = json.loads((DATA / f'labels_{org}.json').read_text())['labels']
    genes = set(lp.genes) - set(lp.background_off) - (set(BW25113_DELETED) if org == 'ecoli' else set())
    out = {}
    for k, l in d.items():
        if l['condition'] not in cond_ids or l['gene'] not in genes or l['label'] not in ('V', 'L'):
            continue
        if l.get('consulted_at_design'):
            continue
        out[k] = l
    return out


def overlay(base_calls, changed):
    a = dict(base_calls)
    a.update(changed)
    return a


def case_metrics(labels, base, after_by_cond, strata_of, case_genes):
    """Predeclared metrics for one edit set at every threshold; pooled, per stratum, case genes."""
    out = {}
    for f in (LETHAL_FRACTION,) + SENSITIVITY_FRACTIONS:
        before = {(g, c): call for c, b in base.items() for g, call in b['calls'][f].items()}
        after = {(g, c): call for c, a in after_by_cond.items() for g, call in a[f].items()}
        rec = {'pooled': compare(labels, before, after)}
        for s in sorted(set(strata_of.values())):
            sub = {k: l for k, l in labels.items() if strata_of[l['condition']] == s}
            rec[f'stratum:{s}'] = compare(sub, before, after)
        if case_genes:
            sub = {k: l for k, l in labels.items() if l['gene'] in case_genes}
            rec['case_genes'] = compare(sub, before, after)
        robust = {k: l for k, l in labels.items() if l.get('robust')}
        rec['robust_only'] = compare(robust, before, after)
        out[str(f)] = rec
    return out


def delta_mcc_fast(labels_idx, base_before, base_conf, changes):
    """MCC change of an edit set from the changed calls only (equals compare() on the same pairs;
    checked in validate). labels_idx: (g, c) -> (label, robust); base_before: (g, c) -> call."""
    tp, tn, fp, fn = base_conf
    btp, btn, bfp, bfn = base_conf
    fixed = newfl = newfl_rob = 0
    for p, new in changes.items():
        lab = labels_idx.get(p)
        old = base_before.get(p)
        if lab is None or old not in ('V', 'L'):
            continue
        label, robust = lab
        # remove the pair's old contribution from 'after'
        if label == 'V':
            if old == 'V':
                tp -= 1
            else:
                fn -= 1
        else:
            if old == 'V':
                fp -= 1
            else:
                tn -= 1
        if new not in ('V', 'L'):
            # unresolved after the edit: the pair leaves both confusions
            if label == 'V':
                if old == 'V':
                    btp -= 1
                else:
                    bfn -= 1
            else:
                if old == 'V':
                    bfp -= 1
                else:
                    btn -= 1
            continue
        if label == 'V':
            if new == 'V':
                tp += 1
            else:
                fn += 1
        else:
            if new == 'V':
                fp += 1
            else:
                tn += 1
        if label == 'L' and old == 'V' and new == 'L':
            fixed += 1
        if label == 'V' and old == 'V' and new == 'L':
            newfl += 1
            newfl_rob += int(bool(robust))
    return {'delta_MCC': mcc(tp, tn, fp, fn) - mcc(btp, btn, bfp, bfn), 'FPV_fixed': fixed,
            'new_false_lethals_all': newfl, 'new_false_lethals_robust': newfl_rob}


def holm(pvals):
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items)
    adj, run = {}, 0.0
    for i, (k, p) in enumerate(items):
        run = max(run, min(1.0, (m - i) * p))
        adj[k] = run
    return adj


def cmd_evaluate(args):
    org = args.organism
    test_run = bool(args.synthetic_labels) or bool(args.strata and not any(
        s.startswith('blind') for s in args.strata.split(',')))
    if PLAN.exists() or not test_run:
        load_plan_checked()       # blind evaluation always requires the predeclared, unchanged plan
    lp_key = args.lp_key or PRIMARY_LP[org]
    lp = load_lp(lp_key)
    conds_all = json.loads((DATA / f'conditions_{org}.json').read_text())['conditions']
    strata = args.strata.split(',') if args.strata else BLIND_STRATA[org]
    synthetic = bool(args.synthetic_labels)
    guard = {'blind': False, 'synthetic_labels': True} if synthetic else assert_unblinded(args, strata)
    if args.test_corrections:
        if any(s.startswith('blind') for s in strata) and not synthetic:
            raise SystemExit('REFUSED: test corrections are for previewed strata or synthetic labels only')
        if args.test_corrections == 'design_preview_putida':
            cases = {k: {'organism': 'putida', 'genes': [], 'primary': 'design',
                         'corrections': {'design': {'role': 'primary', 'run_by_default': True, 'edits': v}}}
                     for k, v in DESIGN_PREVIEW_CORRECTIONS_PUTIDA.items()}
        elif args.test_corrections == 'frozen':
            cases = {k: v for k, v in corrections_from_frozen().items() if v['organism'] == org}
        elif args.test_corrections == 'synthetic_random':
            pool = sorted(counted_pool(lp))
            cases = {'synthetic': {'organism': org, 'genes': [], 'primary': 'random_removal',
                                   'corrections': {'random_removal': {
                                       'role': 'primary', 'run_by_default': True,
                                       'edits': [{'reaction': random.Random(RANDOM_SEED).choice(pool),
                                                  'type': 'remove'}]}}}}
        else:
            raise SystemExit('unknown --test-corrections')
    else:
        cases = {k: v for k, v in corrections_from_frozen().items() if v['organism'] == org}
    for case, edits in counterfactual_edits(args.counterfactual).items():
        if case in cases:
            cases[case]['corrections']['counterfactual_first_found'] = {
                'role': 'counterfactual', 'run_by_default': True, 'edits': edits}
    conds = [c for c in conds_all if c['stratum'] in strata and c['expressible']
             and (c['wt_growth_uncorrected'].get(lp_key) or 0.0) > NO_GROWTH_ABS]
    if args.conditions:
        keep = set(args.conditions.split(','))
        conds = [c for c in conds if c['id'] in keep]
    strata_of = {c['id']: c['stratum'] for c in conds}
    tag = args.tag or ('blind' if guard.get('blind') else 'run')
    run_dir = OUT / 'eval' / f'{org}_{lp_key.split(":")[1]}_{tag}'
    if (run_dir / 'manifest.json').exists():
        print('manifest exists, skipping:', run_dir)
        return
    run_dir.mkdir(parents=True, exist_ok=True)
    ledger('evaluate_start', org=org, lp_key=lp_key, strata=strata, n_conds=len(conds), tag=tag, guard=guard)
    labels = eval_labels(org, {c['id'] for c in conds}, lp, synthetic)
    t0 = time.time()
    # 1. baselines (unedited model) with optimum supports
    scans = run_tasks([{'lp_key': lp_key, 'cond': c, 'edits': [], 'mode': 'fast', 'keep_support': True}
                       for c in conds], args.workers)
    base = {}
    unresolved_base = 0
    for c, sc in zip(conds, scans):
        base[c['id']] = write_baseline(run_dir / 'baseline' / (safe_name(c['id']) + '.pkl'), c, sc)
        unresolved_base += sum(1 for v in sc['growth'].values() if v is None)
    write_json(run_dir / 'baseline_growth.json', {c: {'wt_growth': b['wt_growth'], 'growth': b['growth'],
                                                       'status': b['status']} for c, b in base.items()})
    t_base = time.time() - t0
    results = {'phase': PHASE, 'label': 'NUMERICAL', 'organism': org, 'lp_key': lp_key, 'strata': strata,
               'guard': guard, 'plan_sha256': sha256(PLAN) if PLAN.exists() else None,
               'frozen_sha256': sha256(FROZEN) if FROZEN.exists() else None, 'n_conditions': len(conds),
               'conditions': [c['id'] for c in conds], 'n_labelled_pairs': len(labels),
               'n_unresolved_baseline_lps': unresolved_base, 'baseline_sec': round(t_base, 1), 'cases': {}}
    bdir = run_dir / 'baseline'
    which_run = (lambda v: True) if args.all_corrections else (lambda v: v['run_by_default'])
    for case, spec in sorted(cases.items()):
        crec = {'genes': spec['genes'], 'primary': spec['primary'], 'novelty_class': spec.get('novelty_class'),
                'edit_sets': {}}
        for name, cs in sorted(spec['corrections'].items()):
            if not which_run(cs) and name != spec['primary']:
                crec['edit_sets'][name] = {'role': cs['role'], 'skipped': 'run_by_default false'}
                continue
            t1 = time.time()
            res = run_tasks([{'lp_key': lp_key, 'edits': cs['edits'], 'edit_set_id': f'{case}:{name}', 'conds': [c],
                              'baseline_dir': str(bdir), 'return_growth': True} for c in conds],
                            args.workers, edited_task)
            after, wt_after, growth_after = {}, {}, {}
            for c, r in zip(conds, res):
                rc = r['conds'][c['id']]
                after[c['id']] = {f: overlay(base[c['id']]['calls'][f], rc['changed'][f])
                                  for f in (LETHAL_FRACTION,) + SENSITIVITY_FRACTIONS}
                wt_after[c['id']] = rc['wt_growth']
                growth_after[c['id']] = {g: rc['growth'][g] for g in spec['genes'] if g in rc['growth']}
            crec['edit_sets'][name] = {
                'role': cs['role'], 'edits': cs['edits'],
                'metrics': case_metrics(labels, base, after, strata_of, set(spec['genes'])),
                'wt_growth_after': wt_after, 'wt_growth_before': {c: base[c]['wt_growth'] for c in base},
                'case_gene_growth_after': growth_after,
                'case_gene_growth_before': {c: {g: base[c]['growth'].get(g) for g in spec['genes']} for c in base},
                'sec': round(time.time() - t1, 1), 'n_lp': sum(r['n_lp'] for r in res),
                'n_reuse': sum(r['n_reuse'] for r in res), 'n_fast_wt': sum(r['n_fast_wt'] for r in res)}
        results['cases'][case] = crec
    # 2. random-edit control (primary correction of every case)
    n_random = args.n_random if args.n_random is not None else (N_RANDOM if args.cmd == 'random-control' else 0)
    if n_random:
        dev = DEV_COND[org]
        wt_dev = run_tasks([{'lp_key': lp_key, 'cond': dev, 'edits': [], 'genes': [], 'mode': 'fast'}], 1)[0]['wt_growth']
        f0 = LETHAL_FRACTION
        lab_idx = {(l['gene'], l['condition']): (l['label'], l.get('robust')) for l in labels.values()}
        before = {(g, c): call for c, b in base.items() for g, call in b['calls'][f0].items()}
        pairs = [(lab_idx[p][0], before.get(p)) for p in lab_idx if before.get(p) in ('V', 'L')]
        bc = confusion(pairs)
        base_conf = (bc['TP'], bc['TN'], bc['FPV'], bc['FN_false_lethal'])
        for ci, (case, spec) in enumerate(sorted(cases.items())):
            edits = spec['corrections'][spec['primary']]['edits']
            excl = {e['reaction'] for e in edits}
            el = eligibility(lp_key, dev, excl, args.workers)
            rng = random.Random(RANDOM_SEED + ci)
            accepted, drawn = [], 0
            while len(accepted) < n_random and drawn < 20 * n_random:
                batch = [draw_matched(edits, el['eligible_remove'], el['eligible_restrict'], rng, excl)
                         for _ in range(max(8, 2 * (n_random - len(accepted))))]
                drawn += len(batch)
                wts = run_tasks([{'lp_key': lp_key, 'cond': dev, 'edits': b, 'genes': [], 'mode': 'fast'}
                                 for b in batch], args.workers)
                for b, w in zip(batch, wts):
                    if len(accepted) < n_random and w['wt_growth'] is not None and \
                            w['wt_growth'] >= LETHAL_FRACTION * wt_dev:
                        accepted.append(b)
            t2 = time.time()
            res = run_tasks([{'lp_key': lp_key, 'edits': b, 'edit_set_id': f'{case}:random{k}', 'conds': conds,
                              'baseline_dir': str(bdir)} for k, b in enumerate(accepted)], args.workers, edited_task)
            null = []
            for b, r in zip(accepted, res):
                changes = {(g, c): call for c, rc in r['conds'].items() for g, call in rc['changed'][f0].items()}
                null.append({'edits': b, **delta_mcc_fast(lab_idx, before, base_conf, changes),
                             'n_lp': r['n_lp'], 'sec': round(r['sec'], 2)})
            obs = results['cases'][case]['edit_sets'][spec['primary']]['metrics'][str(f0)]['pooled']
            ge = sum(1 for x in null if x['delta_MCC'] >= obs['delta_MCC'])
            results['cases'][case]['random_control'] = {
                'correction': spec['primary'], 'n_requested': n_random, 'n_accepted': len(accepted),
                'n_drawn': drawn, 'pool_size': el['pool_size'], 'n_eligible_remove': len(el['eligible_remove']),
                'n_eligible_restrict': len(el['eligible_restrict']), 'seed': RANDOM_SEED + ci,
                'wt_dev_growth': wt_dev, 'observed_delta_MCC': obs['delta_MCC'], 'n_random_ge_observed': ge,
                'p_empirical': (1 + ge) / (1 + len(null)),
                'random_delta_MCC_quantiles': quantiles([x['delta_MCC'] for x in null]),
                'random_FPV_fixed_quantiles': quantiles([x['FPV_fixed'] for x in null]),
                'random_new_false_lethals_robust_quantiles': quantiles([x['new_false_lethals_robust'] for x in null]),
                'random_new_false_lethals_all_quantiles': quantiles([x['new_false_lethals_all'] for x in null]),
                'sec': round(time.time() - t2, 1), 'null': null}
    # 3. provisional condition 4 (unadjusted p); the decide command applies the Holm adjustment
    for case, r in results['cases'].items():
        m = r['edit_sets'][r['primary']]['metrics'][str(LETHAL_FRACTION)]['pooled']
        rc = r.get('random_control', {})
        r['condition4_provisional'] = {
            'improves': m['delta_MCC'] > 0 and m['FPV_fixed'] >= 1,
            'zero_new_false_lethals_robust': m['new_false_lethals_robust'] == 0,
            'p_empirical_unadjusted': rc.get('p_empirical')}
    results['wall_sec'] = round(time.time() - t0, 1)
    write_json(run_dir / 'results.json', results)
    write_json(run_dir / 'manifest.json', {'phase': PHASE, 'written_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ',
                                                                                      time.gmtime()),
                                           'results_sha256': sha256(run_dir / 'results.json'),
                                           'plan_sha256': sha256(PLAN) if PLAN.exists() else None,
                                           'guard': guard})
    ledger('evaluate_done', run_dir=str(run_dir), wall=results['wall_sec'])
    for case, r in results['cases'].items():
        for name, es in r['edit_sets'].items():
            if 'metrics' not in es:
                continue
            m = es['metrics'][str(LETHAL_FRACTION)]['pooled']
            print(case, name, es['role'], 'dMCC', round(m['delta_MCC'], 5), 'FPV fixed', m['FPV_fixed'],
                  'new FL robust', m['new_false_lethals_robust'], 'all', m['new_false_lethals_all'])
        if 'random_control' in r:
            print('   random control p', r['random_control']['p_empirical'])
    print('wall', results['wall_sec'], 's ->', run_dir)


PANEL_FAMILY = ['ec_folD', 'ec_gpsA', 'ec_prs', 'pp_carAB', 'pp_proB']   # the carA/carB control is outside


def cmd_summary(args):
    """One table per case and edit set from the blind random-control runs (primary models), the decision
    file, the sensitivity runs and the case tests: eval/summary_blind.json."""
    runs = [Path(x) for x in args.runs.split(',')]
    dec = json.loads((OUT / 'eval/decision_condition4.json').read_text())
    sens = {'ecoli': OUT / 'eval/ecoli_novit_blind_eval_sensitivity', 'putida': OUT / 'eval/putida_kt2440_blind_eval_sensitivity'}
    rows = []
    for r in runs:
        res = json.loads((r / 'results.json').read_text())
        sres = json.loads((sens[res['organism']] / 'results.json').read_text()) if (sens[res['organism']] / 'results.json').exists() else None
        for case, v in res['cases'].items():
            rc = v.get('random_control', {})
            for name, es in v['edit_sets'].items():
                if 'metrics' not in es:
                    continue
                m = es['metrics'][str(LETHAL_FRACTION)]
                p = m['pooled']
                row = {'organism': res['organism'], 'case': case, 'edit_set': name, 'role': es['role'],
                       'section7_eligible': es['role'] == 'primary' and case in PANEL_FAMILY,
                       'n_pairs': p['n_pairs'], 'FPV_fixed': p['FPV_fixed'],
                       'new_false_lethals_robust': p['new_false_lethals_robust'],
                       'new_false_lethals_all': p['new_false_lethals_all'], 'delta_MCC': p['delta_MCC'],
                       'MCC_before': p['before']['MCC'], 'MCC_after': p['after']['MCC'],
                       'sign_test_gene': p['sign_test_gene'], 'mcnemar_pairs': p['mcnemar_pairs'],
                       'per_stratum': {k[8:]: {'dMCC': x['delta_MCC'], 'FPV_fixed': x['FPV_fixed'],
                                               'newFL_robust': x['new_false_lethals_robust'],
                                               'newFL_all': x['new_false_lethals_all']}
                                       for k, x in m.items() if k.startswith('stratum:')},
                       'sensitivity_thresholds': {f: {'dMCC': es['metrics'][f]['pooled']['delta_MCC'],
                                                      'FPV_fixed': es['metrics'][f]['pooled']['FPV_fixed'],
                                                      'newFL_robust': es['metrics'][f]['pooled']['new_false_lethals_robust']}
                                                  for f in ('0.01', '0.3')}}
                if sres and name in sres['cases'].get(case, {}).get('edit_sets', {}) and \
                        'metrics' in sres['cases'][case]['edit_sets'][name]:
                    sp = sres['cases'][case]['edit_sets'][name]['metrics'][str(LETHAL_FRACTION)]['pooled']
                    row['sensitivity_model'] = {'lp_key': sres['lp_key'], 'dMCC': sp['delta_MCC'],
                                                'FPV_fixed': sp['FPV_fixed'],
                                                'newFL_robust': sp['new_false_lethals_robust'],
                                                'newFL_all': sp['new_false_lethals_all']}
                if name == v['primary'] and rc:
                    null = [x['delta_MCC'] for x in rc['null']]
                    row['random_control'] = {
                        'n': rc['n_accepted'], 'n_drawn': rc['n_drawn'],
                        'percentile_of_observed': 100.0 * sum(1 for x in null if x < p['delta_MCC']) / len(null),
                        'n_random_ge_observed': rc['n_random_ge_observed'], 'p_empirical': rc['p_empirical'],
                        'p_holm': dec['p_holm'].get(case), 'random_dMCC_quantiles': rc['random_delta_MCC_quantiles'],
                        'random_FPV_fixed_quantiles': rc['random_FPV_fixed_quantiles'],
                        'random_newFL_robust_quantiles': rc['random_new_false_lethals_robust_quantiles'],
                        'sec': rc['sec']}
                    row['condition4'] = dec['cases'].get(case)
                rows.append(row)
    write_json(OUT / 'eval/summary_blind.json', {'phase': PHASE, 'runs': [str(r) for r in runs], 'rows': rows,
                                                 'decision': dec})
    for row in rows:
        rc = row.get('random_control', {})
        print(f"{row['case']:12s} {row['edit_set']:38s} {row['role']:26s} fixed {row['FPV_fixed']:4d} "
              f"newFL {row['new_false_lethals_robust']}/{row['new_false_lethals_all']} dMCC {row['delta_MCC']:+.5f} "
              f"pct {rc.get('percentile_of_observed', '')} p {rc.get('p_empirical', '')} holm {rc.get('p_holm', '')}")


# ------------------------------------------------------------------ case-specific tests (protocol sec. 3)

P05 = 'PREVIEWED (design probe 05)'
LIT = 'NOT PREVIEWED numerically; literature known at design time (not blind)'
SUPP_UPTAKE_P05 = 1.0      # probe 05 convention: every supplement opened to -1 mmol gDW-1 h-1
PRS5 = ['gsn', 'uri', 'his__L', 'trp__L', 'nmn']
PRS5_NAD = ['gsn', 'uri', 'his__L', 'trp__L', 'nad']
# (test id, case, genes deleted, supplements, glucose closed?, genotype tweak, expected growth, status, source)
ECOLI_CASE_TESTS = [
    ('gpsA_glc', 'ec_gpsA', ['b3608'], [], False, None, False, P05, 'Bell 1974'),
    ('gpsA_glc+glyc', 'ec_gpsA', ['b3608'], ['glyc'], False, None, False, P05, 'Bell 1974'),
    ('gpsA_glc+glyc3p', 'ec_gpsA', ['b3608'], ['glyc3p'], False, None, True, P05, 'Bell 1974'),
    ('gpsA_glycerol_sole_C', 'ec_gpsA', ['b3608'], ['glyc'], True, None, True, P05, 'Hsu & Fox 1970'),
    ('gpsA_glpK_FBPinsensitive_glc+glyc', 'ec_gpsA', ['b3608'], ['glyc'], False, 'not_expressible', True, LIT,
     'Cronan & Bell 1974'),
    ('folD_glc', 'ec_folD', ['b0529'], [], False, None, False, P05, 'Sah 2015'),
    ('folD+fhs_glc', 'ec_folD', ['b0529'], [], False, 'fhs', False, P05, 'Sah 2015'),
    ('folD+fhs_ade_gly', 'ec_folD', ['b0529'], ['ade', 'gly'], False, 'fhs', True, P05, 'Sah 2015'),
    ('folD+fhs_for_gly', 'ec_folD', ['b0529'], ['for', 'gly'], False, 'fhs', True, P05, 'Sah 2015'),
    ('folD+fhs_ade', 'ec_folD', ['b0529'], ['ade'], False, 'fhs', False, P05, 'Sah 2015'),
    ('folD+fhs_gly', 'ec_folD', ['b0529'], ['gly'], False, 'fhs', False, P05, 'Sah 2015'),
    ('prs_glc', 'ec_prs', ['b1207'], [], False, None, False, P05, 'Hove-Jensen 1989'),
    ('prs_5supp_nmn', 'ec_prs', ['b1207'], PRS5, False, None, True, P05, 'Hove-Jensen 1989 (probe 05 used NMN)'),
    *[(f'prs_5supp_nmn_minus_{s}', 'ec_prs', ['b1207'], [x for x in PRS5 if x != s], False, None, False, P05,
       'Hove-Jensen 1989') for s in PRS5],
    ('prs_5supp_nad', 'ec_prs', ['b1207'], PRS5_NAD, False, None, True, LIT,
     'Hove-Jensen 1996 (local source lists NAD; amendment A1.5)'),
    ('adk_glc', 'ec_prs', ['b0474'], [], False, None, False, P05, 'Keio essential (non-metabolic cause, sec. 2)'),
    ('prs_pst_or_phoU', 'ec_prs', ['b1207'], [], False, 'not_expressible', None, LIT, 'Hove-Jensen 2003'),
    ('carA_glc', 'ec_carAcarB', ['b0032'], [], False, None, False, P05, 'Patrick 2007'),
    ('carA_arg_ura', 'ec_carAcarB', ['b0032'], ['arg__L', 'ura'], False, None, True, P05, 'Alcantara 2000'),
    ('carA_arg', 'ec_carAcarB', ['b0032'], ['arg__L'], False, None, False, P05, 'Alcantara 2000'),
    ('carA_ura', 'ec_carAcarB', ['b0032'], ['ura'], False, None, False, P05, 'Alcantara 2000'),
]
NOT_EXPRESSIBLE_REASON = {
    'gpsA_glpK_FBPinsensitive_glc+glyc': 'the frozen protocol defines no model expression for the FBP-insensitive '
                                         'glpK allele',
    'prs_pst_or_phoU': 'the frozen protocol defines no model expression for Pho derepression (pst/phoU)'}


def build_ecoli_frozen():
    """The frozen E. coli growth setting itself (no BW25113 background), as design probe 05 used it."""
    lp = build_ecoli('archived')
    fp = json.loads(FROZEN.read_text())
    bnd = json.load(gzip.open(REPO / fp['organisms']['ecoli']['base_bundle']))['problem']
    V = {v['name']: (v['lb'], v['ub']) for v in bnd['variables']}
    V.update({k: tuple(v) for k, v in fp['organisms']['ecoli']['growth']['edits'].items()})
    for r in lp.meta['background_reactions_off']:
        lp.lb[lp.index[r]], lp.ub[lp.index[r]] = V[r]
    lp.name = 'ecoli_frozen'
    lp.background_off = []
    lp.meta['background_reactions_off'] = []
    lp.meta['variant'] = 'frozen growth setting, no strain background'
    return lp


def case_test_task(t):
    """One case test: wild type and mutant growth under one edit set on one supplemented medium."""
    r = scan_task({'lp_key': 'ecoli:frozen', 'cond': t['cond'], 'edits': t['edits'], 'genes': t['genes'],
                   'mode': 'full'})
    return {'wt': r['wt_growth'], 'growth': r['growth'], 'status': r['status']}


def cmd_case_tests(args):
    """Protocol sec. 3 case-specific tests (all PREVIEWED or literature-known; none blind), run with the
    uncorrected model and every frozen correction of the case. Calls: the predeclared rule (mutant growth
    >= 0.1 x wild-type growth of the same model on the same medium) and the probe 05 rule (growth > 1e-6)."""
    load_plan_checked()
    cf = corrections_from_frozen()
    tasks, meta = [], []
    for tid, case, genes, supp, no_glc, tweak, expected, status, source in ECOLI_CASE_TESTS:
        sets = {'uncorrected': {'role': 'baseline', 'edits': []}}
        sets.update({n: {'role': v['role'], 'edits': v['edits']} for n, v in cf[case]['corrections'].items()})
        for name, es in sets.items():
            row = {'test': tid, 'case': case, 'genes': genes, 'supplements': supp, 'glucose_closed': no_glc,
                   'genotype_tweak': tweak, 'expected_growth': expected, 'status': status, 'source': source,
                   'edit_set': name, 'role': es['role']}
            if tweak == 'not_expressible' or any(s == 'nad' for s in supp):
                row['expressible'] = False
                row['reason'] = NOT_EXPRESSIBLE_REASON.get(tid, 'iML1515 has no NAD exchange (EX_nad_e); NAD '
                                                                 'uptake cannot be expressed')
                meta.append(row)
                continue
            edits = [e for e in es['edits'] if not (tweak == 'fhs' and e['reaction'] == 'FTHFLi')]
            bounds = {f'EX_{s}_e': [-SUPP_UPTAKE_P05, None] for s in supp}
            tags = []
            if no_glc:
                bounds['EX_glc__D_e'] = [0.0, None]
            else:
                tags.append('C:Glucose')
            tags += [f'supp:{s}' for s in supp]
            row['expressible'] = True
            row['edits_applied'] = edits
            meta.append(row)
            tasks.append({'cond': {'id': tid, 'tags': tags, 'bounds': bounds}, 'edits': edits, 'genes': genes})
    t0 = time.time()
    res = run_tasks(tasks, max(1, min(args.workers, 2)), case_test_task)
    it = iter(res)
    for row in meta:
        if not row['expressible']:
            continue
        r = next(it)
        g = row['genes'][0]
        wt, mu = r['wt'], r['growth'][g]
        row.update({'wt_growth': wt, 'mutant_growth': mu, 'lp_status': r['status'][g],
                    'grows_predeclared': (mu is not None and wt is not None and wt > NO_GROWTH_ABS
                                          and mu >= LETHAL_FRACTION * wt),
                    'grows_probe05_rule': mu is not None and mu > 1e-6})
        if row['expected_growth'] is not None:
            row['agrees_predeclared'] = row['grows_predeclared'] == row['expected_growth']
            row['agrees_probe05_rule'] = row['grows_probe05_rule'] == row['expected_growth']
    # P. putida case genes: previewed BarSeq (Nogales S7, cut -2.7) and the blind RB-TnSeq subset
    pp = putida_case_gene_tables(cf)
    out = {'phase': PHASE, 'label': 'NUMERICAL', 'frozen_sha256': sha256(FROZEN), 'plan_sha256': sha256(PLAN),
           'ecoli_model': 'frozen growth setting (frozen base problem + growth edits), no strain background, '
                          'as design probe 05', 'supplement_uptake': SUPP_UPTAKE_P05,
           'ecoli_tests': meta, 'putida_case_genes': pp, 'sec': round(time.time() - t0, 1)}
    write_json(OUT / 'case_tests/case_tests.json', out)
    summ = defaultdict(lambda: [0, 0])
    for row in meta:
        if row.get('expressible') and row['expected_growth'] is not None:
            summ[(row['case'], row['edit_set'])][0] += int(row['agrees_predeclared'])
            summ[(row['case'], row['edit_set'])][1] += 1
    for (case, name), (a, n) in sorted(summ.items()):
        print(f'{case:12s} {name:40s} {a}/{n} agree (predeclared call)')
    print('wall', out['sec'], 's')


def putida_case_gene_tables(cf):
    """Case genes of the P. putida cases: previewed (Nogales S7 labels, the previewed RB-TnSeq run with the
    frozen corrections) and blind (RB-TnSeq labels with the blind evaluation run), per condition."""
    out = {}
    lab = json.loads((DATA / 'labels_putida.json').read_text())
    nog = lab['nogales_s7']
    labels = lab['labels']
    runs = {'previewed': OUT / 'eval/putida_model_test_previewed_frozencorr',
            'blind': OUT / 'eval/putida_model_blind_eval'}
    for case in ('pp_carAB', 'pp_proB'):
        genes = cf[case]['genes']
        rec = {'genes': genes, 'nogales_s7_previewed': {g: nog.get(g) for g in genes}}
        for stratum, rd in runs.items():
            if not (rd / 'results.json').exists():
                rec[stratum] = 'run missing'
                continue
            res = json.loads((rd / 'results.json').read_text())
            base = json.loads((rd / 'baseline_growth.json').read_text())
            rows = []
            for name, es in res['cases'][case]['edit_sets'].items():
                if 'metrics' not in es:
                    continue
                for c in res['conditions']:
                    for g in genes:
                        lb = labels.get(f'{g}|{c}')
                        b, a = base[c]['growth'].get(g), es['case_gene_growth_after'].get(c, {}).get(g)
                        wb, wa = es['wt_growth_before'][c], es['wt_growth_after'][c]
                        rows.append({'edit_set': name, 'role': es['role'], 'condition': c, 'gene': g,
                                     'label': lb['label'] if lb else None,
                                     'mean_fit': lb['mean_fit'] if lb else None,
                                     'robust': lb['robust'] if lb else None,
                                     'call_before': None if b is None else ('V' if b >= LETHAL_FRACTION * wb else 'L'),
                                     'call_after': None if a is None else ('V' if a >= LETHAL_FRACTION * wa else 'L')})
            rec[stratum] = rows
        out[case] = rec
    return out


def cmd_decide(args):
    """Combine the blind primary-model results of both organisms: Holm adjustment over the five panel
    cases, then protocol section 7 condition 4 per case."""
    load_plan_checked()
    runs = [Path(x) for x in args.runs.split(',')]
    cases = {}
    for r in runs:
        res = json.loads((r / 'results.json').read_text())
        if not res['guard'].get('blind'):
            raise SystemExit(f'{r}: not a blind run; section 7 uses blind sets only')
        if res['lp_key'] != PRIMARY_LP[res['organism']]:
            raise SystemExit(f'{r}: not the primary model')
        for c, v in res['cases'].items():
            cases[c] = v
    ps = {c: cases[c]['random_control']['p_empirical'] for c in PANEL_FAMILY if c in cases
          and 'random_control' in cases[c]}
    adj = holm(ps)
    out = {'phase': PHASE, 'runs': [str(r) for r in runs], 'family': PANEL_FAMILY, 'p_unadjusted': ps,
           'p_holm': adj, 'cases': {}}
    for c, v in cases.items():
        m = v['edit_sets'][v['primary']]['metrics'][str(LETHAL_FRACTION)]['pooled']
        rec = {'primary': v['primary'], 'improves': m['delta_MCC'] > 0 and m['FPV_fixed'] >= 1,
               'zero_new_false_lethals_robust': m['new_false_lethals_robust'] == 0,
               'p_holm': adj.get(c), 'in_family': c in PANEL_FAMILY,
               'delta_MCC': m['delta_MCC'], 'FPV_fixed': m['FPV_fixed'],
               'new_false_lethals_robust': m['new_false_lethals_robust'],
               'new_false_lethals_all': m['new_false_lethals_all'], 'sign_test_gene': m['sign_test_gene']}
        rec['beats_random_control'] = rec['p_holm'] is not None and rec['p_holm'] <= 0.05
        rec['condition4_met'] = rec['in_family'] and rec['improves'] and rec['zero_new_false_lethals_robust'] \
            and rec['beats_random_control']
        out['cases'][c] = rec
    write_json(OUT / 'eval/decision_condition4.json', out)
    print(json.dumps(out['cases'], indent=1))


def quantiles(xs):
    if not xs:
        return {}
    s = sorted(xs)

    def q(p):
        return s[min(len(s) - 1, int(round(p * (len(s) - 1))))]
    return {'min': s[0], 'q05': q(0.05), 'q50': q(0.5), 'q95': q(0.95), 'max': s[-1], 'mean': sum(s) / len(s)}


# ------------------------------------------------------------------ the predeclared plan

def plan_constants():
    return {'LETHAL_FRACTION': LETHAL_FRACTION, 'SENSITIVITY_FRACTIONS': list(SENSITIVITY_FRACTIONS),
            'NO_GROWTH_ABS': NO_GROWTH_ABS, 'C_PER_GLUCOSE': C_PER_GLUCOSE, 'CAP': CAP, 'ZERO': ZERO,
            'FVA_TOL': FVA_TOL, 'AA_SUPPLEMENT_UPTAKE': AA_SUPPLEMENT_UPTAKE, 'N_SOURCE_UPTAKE': N_SOURCE_UPTAKE,
            'VITAMIN_TRACE': VITAMIN_TRACE, 'RCH2_VITAMIN_EXCHANGES': RCH2_VITAMIN_EXCHANGES,
            'LP_PARAMS': LP_PARAMS, 'N_RANDOM': N_RANDOM, 'RANDOM_SEED': RANDOM_SEED,
            'PRIMARY_LP': PRIMARY_LP, 'SENSITIVITY_LP': SENSITIVITY_LP, 'BLIND_STRATA': BLIND_STRATA,
            'BW25113_DELETED': BW25113_DELETED, 'ECOLI_CONSULTED_GENES': ECOLI_CONSULTED_GENES,
            'TONG_CARBON': {k: list(v) if v else v for k, v in
                            ((k, (v[0], v[1])) for k, v in TONG_CARBON.items())},
            'TONG_TO_RBTNSEQ': TONG_TO_RBTNSEQ, 'MONK_TO_TONG': MONK_TO_TONG,
            'PUTIDA_COMPOUND': {k: list(v) for k, v in PUTIDA_COMPOUND.items()},
            'PREVIEWED_PUTIDA_CARBON': sorted(PREVIEWED_PUTIDA_CARBON),
            'RBTNSEQ_LETHAL_BELOW': -2.0, 'RBTNSEQ_VIABLE_ABOVE': -1.0, 'NOGALES_CUT': -2.7,
            'SCOPE_TAGS': SCOPE_TAGS, 'SCOPE_ALWAYS': sorted(SCOPE_ALWAYS), 'PANEL_FAMILY': PANEL_FAMILY,
            'DEV_COND': DEV_COND}


def cmd_plan(args):
    if PLAN.exists():
        raise SystemExit(f'REFUSED: {PLAN} exists. The plan is predeclared once; changes are dated amendments '
                         '(write evaluation_plan_amendment_<date>.json with a reason).')
    for f in ('labels_ecoli.json', 'labels_putida.json', 'conditions_ecoli.json', 'conditions_putida.json'):
        if not (DATA / f).exists():
            raise SystemExit(f'run the labels and conditions commands first ({f} missing)')
    le = json.loads((DATA / 'labels_ecoli.json').read_text())['summary']
    lpu = json.loads((DATA / 'labels_putida.json').read_text())['summary']
    ce = json.loads((DATA / 'conditions_ecoli.json').read_text())['conditions']
    cp = json.loads((DATA / 'conditions_putida.json').read_text())['conditions']
    timing = OUT / 'timing/timing_dev_glucose.json'
    proto = REPO / 'docs/census/curation_pilot_protocol.md'

    def cond_table(conds, lp_key):
        return [{'id': c['id'], 'stratum': c['stratum'], 'expressible': c['expressible'],
                 'scored': bool(c['expressible'] and (c.get('wt_growth_uncorrected', {}).get(lp_key) or 0) > NO_GROWTH_ABS),
                 'bounds': c.get('bounds'), 'tags': c.get('tags'),
                 'excluded_reason': None if (c['expressible'] and (c.get('wt_growth_uncorrected', {}).get(lp_key) or 0)
                                             > NO_GROWTH_ABS) else c.get('reason', 'uncorrected wild type does not grow'),
                 'experiments': c.get('experiments')} for c in conds]

    plan = {
        'phase': PHASE,
        'title': 'CENSUS curation pilot: predeclared held-out evaluation plan',
        'written_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'status': 'PREDECLARED. Written before any blind computation: no correction and no uncorrected '
                  'model has been scored against any blind label. Validation used only previewed data '
                  '(P. putida glucose, acetate, p-coumarate; the frozen corrections were run there) and synthetic '
                  'checks (synthetic labels on two E. coli conditions with a random edit).',
        'supersedes': ({'path': 'evaluation_plan_v0_superseded.json',
                        'sha256': sha256(OUT / 'evaluation_plan_v0_superseded.json'),
                        'reason': 'written seconds earlier without the disclosure section below; superseded before '
                                  'any blind computation; no other content changed'}
                       if (OUT / 'evaluation_plan_v0_superseded.json').exists() else None),
        'disclosure_model_only_computations_on_blind_conditions': [
            'wild-type growth of the uncorrected models on every condition (conditions command; needed for the '
            'predeclared exclusion rule)',
            'one run of the conditions command, by a bug since fixed, also computed uncorrected single-gene '
            'predictions on every condition; they were neither written nor joined with any label',
            'uncorrected single-gene predictions on tong:Glucose and tong:Acetate in the synthetic-label dry run '
            '(eval/ecoli_archived_test_synthetic_labels; synthetic labels only)',
            'uncorrected single-gene predictions on the development condition (glucose) for timing'],
        'protocol': {'path': str(proto.relative_to(REPO)), 'sha256': sha256(proto),
                     'sections': ['3 panel', '5 step 6 held-out evaluation', '7 decision rule', '9.4 blind vs previewed']},
        'frozen_protocol': {'path': str(FROZEN.relative_to(REPO)), 'exists_when_plan_written': FROZEN.exists(),
                            'sha256_when_plan_written': sha256(FROZEN) if FROZEN.exists() else None,
                            'amendment': 'protocol section 10, A1 (P. putida as distributed is primary; plasmid-free '
                                         'secondary; prs supplements NAD not NMN; folD label contested)',
                            'role': 'source of every correction evaluated (corrections_from_frozen): per case, the '
                                    'correction with role "primary" enters the decision; every correction with '
                                    'run_by_default true (published single fix, contradicted alternative) is '
                                    'evaluated and reported; run_by_default false only with --all-corrections '
                                    '(reported, secondary). The naive first-found-bypass fix (FBA tracing, frozen '
                                    'stage_rules.counterfactual) is computed by the CENSUS driver in stage 2 and '
                                    'passed with --counterfactual; reported, not part of the decision.',
                            'edit_semantics': 'frozen "application": intersection with the current bounds (never '
                                              'widens); every edit applies to the wild type and every mutant',
                            'condition_scope': {'rule': 'the frozen edit "kind" text "condition-specific: X" sets '
                                                        'the scope; mapping predeclared here',
                                                'mapping': {**{k: v for k, v in SCOPE_TAGS.items()},
                                                            **{k: 'every condition (all held-out experiments are '
                                                                  'aerobic)' for k in SCOPE_ALWAYS}},
                                                'meaning_glucose': 'glucose present as a carbon source: E. coli '
                                                                   'tong:Glucose; P. putida glucose carbon-source, '
                                                                   'nitrogen-source and amino-acid-mix conditions',
                                                'unmapped': 'any other scope stops the evaluator (amendment needed)'}},
        'script': {'path': 'scripts/census/heldout_curation_pilot.py',
                   'sha256_when_plan_written': sha256(Path(__file__).resolve()),
                   'note': 'the evaluator refuses to run if any constant listed under "constants" differs from '
                           'the script, or if this file no longer matches evaluation_plan.sha256'},
        'constants': plan_constants(),
        'blinding': {
            'blind_sets': {
                'ecoli': 'genome-wide single-gene scan against Tong et al. 2020 (all 30 carbon sources; '
                         'Oxaloacetate not expressible). Corroborating sources for robust labels (RB-TnSeq Keio, '
                         'Monk 2017 DS11) are used only through the Tong pairs.',
                'putida': 'KT2440 RB-TnSeq (Fitness Browser 2026-10) conditions other than glucose, acetate and '
                          'p-coumarate: strata blind_carbon, blind_nitrogen (glucose carbon, non-ammonium nitrogen), '
                          'blind_supplement (glucose + 20 amino-acid mix, complete or minus one).'},
            'previewed_sets': {
                'putida': 'glucose, acetate and p-coumarate (Nogales 2020 Table S7 and the RB-TnSeq experiments '
                          'with these sole carbon sources, and glucose + ammonium nitrogen-source experiments)',
                'ecoli': 'the case-specific tests of design probe 05 (listed under case_specific_tests)'},
            'not_blind_consulted_at_design': {'ecoli_tong_pairs_of': ECOLI_CONSULTED_GENES,
                                              'reason': 'protocol section 3 row C cites Tong 2020 for carA/carB'},
            'guard': 'evaluate/random-control refuse blind strata without --unblind <sha256 of '
                     'frozen_protocol.json>; the file must exist and this plan must match evaluation_plan.sha256. '
                     'The unblinding is written to the per-process ledger.',
            'decision_uses': 'protocol section 7 condition 4 uses only the blind sets'},
        'models': {
            'ecoli': {'primary': PRIMARY_LP['ecoli'], 'sensitivity': SENSITIVITY_LP['ecoli'],
                      'definition': 'iML1515 (models/e_coli/iML1515/model.json) on the archived CENSUS M9 medium '
                                    '(data/media/e_coli/m9_glucose.json applied as design pilot_probe.load()), biomass '
                                    'BIOMASS_Ec_iML1515_core_75p37M free [0, 100], other biomass fixed 0, native ATPM '
                                    '[6.86, 100], GLCDpp blocked (protocol section 4, PQQ correction for K-12). This '
                                    'is identical, bound for bound and row for row, to the frozen base problem with '
                                    'the frozen "growth" edits (checked in validate). Held-out addition: the Keio '
                                    'parent BW25113 genotype (Delta(araD-araB)567, lacZ4787, Delta(rhaD-rhaB)568) as '
                                    f'background genes {BW25113_DELETED} deleted in every genotype, removing ARAI, '
                                    'LACZ, LYXI, RBK_L1, RMI, RMK, RMPA (none needed on the Tong carbon sources); the '
                                    'background genes are not scored. archived: biotin/cobalamin/thiamine uptake '
                                    '1e-4 (as frozen); novit (sensitivity): closed, as in Tong\'s MOPS medium.',
                      'carbon_substitution': 'glucose uptake closed; the condition carbon source opened at '
                                             f'{C_PER_GLUCOSE:g} mmol C gDW-1 h-1 / carbon atoms (carbon-matched as '
                                             'Tong); DL-lactate: both isomers, each half'},
            'putida': {'primary': PRIMARY_LP['putida'], 'sensitivity': SENSITIVITY_LP['putida'],
                       'definition': 'iJN1462 frozen CENSUS problem (original_data of maintenance_full_fba.json.gz; '
                                     'glucose 10, ATPM 0.92, flux cap 100), BiomassKT2440_Core2 free [0, 100] = the '
                                     'frozen "growth" setting (checked in validate) and the problem the design scans '
                                     'used (they reproduced Nogales 2020). As distributed (amendment A1.4, primary); '
                                     'kt2440 (secondary): the 17 pWW0 genes deleted.',
                       'carbon_substitution': f'carbon-matched {C_PER_GLUCOSE:g} mmol C gDW-1 h-1 / carbon atoms',
                       'nitrogen_substitution': f'glucose 10; ammonium closed; nitrogen compound uptake {N_SOURCE_UPTAKE:g}',
                       'amino_acid_mix': f'glucose 10 + each amino acid of the 20AA mix at {AA_SUPPLEMENT_UPTAKE:g} '
                                         '(0.5x mix = 0.25 mM each, next to 10 mM glucose); the omitted one closed',
                       'rch2_vitamins': f'RCH2_defined experiments: {RCH2_VITAMIN_EXCHANGES} at {VITAMIN_TRACE:g}; '
                                        'vitamins without an exchange are listed per condition'},
            'baseline': 'B0 = the uncorrected model above. Every correction is compared with B0 on identical '
                        'conditions, genes and labels.'},
        'conditions': {
            'rule': 'a condition is scored when it is expressible in the model and the uncorrected wild type grows '
                    f'(> {NO_GROWTH_ABS:g} h-1) in the primary model; otherwise it is excluded with the reason below',
            'replicates': 'RB-TnSeq experiments with the same nutrient composition are pooled into one condition '
                          '(base medium MOPS or RCH2 does not split a condition except through the RCH2 vitamins); '
                          'DMSO solvent ignored',
            'ecoli': cond_table(ce, PRIMARY_LP['ecoli']),
            'putida': cond_table(cp, PRIMARY_LP['putida'])},
        'growth_call': {
            'rule': f'lethal if mutant growth < {LETHAL_FRACTION} x wild-type growth of the same model (corrected '
                    'model: corrected wild type) on the same condition; an infeasible LP = growth 0; if the (edited) '
                    'wild type does not grow, every mutant is lethal on that condition',
            'mutant': 'Boolean GPR evaluation with the deleted gene and the strain background genes false; every '
                      'reaction whose rule becomes false is fixed to 0',
            'sensitivity': [f'{x} x wild type' for x in SENSITIVITY_FRACTIONS],
            'unresolved': 'an LP that is neither optimal nor infeasible after one retry (from scratch, dual '
                          'simplex, NumericFocus 3) gives no call; the pair is dropped from before and after and counted'},
        'labels': {
            'ecoli_tong': 'Tong Table S1A normalised 24 h endpoint; low growth (L) if below the cutoff that '
                          'reproduces Table S2A exactly (Tong rule: mean - 3 SD); else viable (V). Reproduction: '
                          f"{le['cutoff']}; agreement with the calls implied by Table S4: {le['s1a_vs_s4_implied_calls']}",
            'ecoli_corroborating': 'RB-TnSeq Keio carbon-source experiments in defined minimal media (mean gene '
                                   'fitness over replicates: < -2 L, > -1 V, else ambiguous); Monk 2017 DS11 Table 2 '
                                   '(Dataset Monk 2015; Measured_growth >= Growth_cutoff 0.5 = V)',
            'ecoli_robust': 'robust = at least one corroborating source has a non-ambiguous call and every '
                            'non-ambiguous corroborating call equals the Tong call. Discordant pairs keep the Tong '
                            'label for all-label metrics and are not robust',
            'ecoli_counts': {k: le[k] for k in ('n_labelled_pairs', 'n_robust', 'n_discordant', 'label_counts',
                                                'source_agreement_tong_vs_other')},
            'putida_rbtnseq': 'mean gene fitness over the replicate experiments of a condition: < -2 lethal-like (L), '
                              '> -1 viable (V), otherwise ambiguous (excluded). Robust = at least 2 replicate '
                              'experiments and every replicate individually in the same class (single source, '
                              'replicate agreement)',
            'putida_counts': {k: lpu[k] for k in ('n_labelled_pairs', 'label_counts_by_stratum', 'robust_by_stratum')},
            'putida_previewed_nogales': 'Nogales 2020 Table S7, cut -2.7 (previewed; reported only)',
            'pairs': 'evaluated pairs: label V or L, gene a deletable model gene (not a strain background gene; '
                     'not s0001), condition scored; E. coli carA/carB Tong pairs excluded (consulted at design)'},
        'metrics': {
            'positive_class': 'viable (MCC is symmetric in the class choice)',
            'FPV_fixed': 'pairs labelled L that B0 calls viable and the corrected model calls lethal',
            'new_false_lethals': 'pairs labelled V that B0 calls viable and the corrected model calls lethal; '
                                 'counted among robust labels (primary, must be 0) and among all labels (reported)',
            'delta_MCC': 'MCC(corrected) - MCC(B0) over the same pairs, pooled over the organism blind set '
                         '(primary); per stratum, robust-only and case-gene subsets reported',
            'also_reported': ['correct lethal calls turned viable', 'false lethals turned viable',
                              'wild-type growth before and after per condition']},
        'tests': {
            'sign_test_gene': 'per gene, d = (correct calls after) - (correct calls before) over its blind pairs; '
                              'n+ genes with d > 0, n- with d < 0; exact one-sided binomial P(X >= n+ | n+ + n-, 1/2). '
                              'Reported for every case; not a gate, because a single-gene correction changes few '
                              'genes (minimum attainable p = 0.5^(n+ + n-); p < 0.05 needs at least 5 changed genes)',
            'mcnemar_pairs': 'exact one-sided binomial on discordant pairs (b improved, c worsened); reported, '
                             'not a gate (pairs of one gene are correlated)',
            'random_edit_control': {
                'n': N_RANDOM, 'seed': f'{RANDOM_SEED} + case index (cases sorted by id)',
                'matching': 'edit by edit: same type (reaction removal or direction restriction), same condition '
                            'scope, distinct reactions, none of the correction\'s own reactions',
                'eligible': 'counted reactions under protocol section 4 (single compartment, not EX_/DM_/sink_, not '
                            'biomass), bounds not fixed, not blocked on the development condition (glucose, '
                            'uncorrected wild type, biomass free; FVA min < -1e-9 or max > 1e-9); for a direction '
                            'restriction, a reversible reaction whose removed direction is not blocked; reaction '
                            'drawn uniformly, then the removed direction uniformly among the unblocked ones',
                'admissibility': f'the edited wild type must grow >= {LETHAL_FRACTION} x the uncorrected wild type '
                                 'on the development condition (the same standard as protocol section 5 step 5); '
                                 'rejected draws are redrawn from the same seeded stream',
                'statistic': 'delta_MCC on the pooled blind pairs; one-sided empirical p = (1 + #{random delta_MCC '
                             '>= observed}) / (N + 1); FPV fixed and new false lethals of the random sets reported '
                             'as quantiles',
                'multiplicity': 'Holm adjustment over the panel cases of the organism-pooled family (the five '
                                'panel cases; the carA/carB positive control is reported without entering the '
                                'family) at family alpha 0.05'},
            'computation_shortcuts': 'exact in exact arithmetic and checked against full solves in validate: (i) '
                                     'a deletion whose dead reactions carry zero flux in the wild-type optimum has '
                                     'the wild-type growth; (ii) under bound-tightening edits, an unedited mutant '
                                     'optimum that satisfies the edits remains optimal'},
        'decision_condition_4': {
            'per_case': ['improves: delta_MCC > 0 and FPV_fixed >= 1 on the pooled blind pairs (primary threshold)',
                         'zero new false lethals among robust-labelled blind pairs',
                         'beats the random-edit control: Holm-adjusted empirical p <= 0.05'],
            'reported_not_gating': ['sign test per gene', 'McNemar on pairs', 'sensitivity thresholds',
                                    'sensitivity models (ecoli:novit, putida:kt2440)', 'per-stratum results',
                                    'robust-only delta_MCC'],
            'blind_only': True,
            'positive_control': 'carA/carB (E. coli) is reported but cannot satisfy condition 2 (prior work) and '
                                'its Tong pairs are not blind'},
        'evaluated_edit_sets_per_case': ['the primary correction (frozen role "primary"): decision',
                                         'every other run_by_default correction (published single fix, contradicted '
                                         'alternative): reported',
                                         'the naive first-found-bypass fix of stage 2 (--counterfactual): reported',
                                         'corrections with run_by_default false (--all-corrections): reported, '
                                         'secondary'],
        'decide': {'command': 'decide --runs <blind ecoli run>,<blind putida run>',
                   'family': PANEL_FAMILY, 'adjustment': 'Holm over the family of the five panel cases',
                   'output': 'eval/decision_condition4.json'},
        'case_specific_tests': case_specific_tests(),
        'solver': {'gurobi_params': LP_PARAMS, 'processes': 'spawn-started worker processes only (never fork), at '
                                                            f'most {MAX_WORKERS} workers x 1 thread',
                   'label': 'every growth value is NUMERICAL (floating-point LP)'},
        'runtime_estimate': json.loads(timing.read_text())['estimate'] if timing.exists() and 'estimate' in
        json.loads(timing.read_text()) else 'see timing/timing_dev_glucose.json',
        'outputs': 'results/census/curation_pilot/heldout/eval/<organism>_<variant>_<tag>/ with '
                   'manifest.json (manifest-skip), results.json, baseline/*.pkl; per-process ledgers in logs/',
    }
    write_json(PLAN, plan)
    h = sha256(PLAN)
    (OUT / 'evaluation_plan.sha256').write_text(f'{h}  evaluation_plan.json\n')
    ledger('plan_written', sha256=h)
    print('evaluation_plan.json', h)


def case_specific_tests():
    P = 'PREVIEWED (design probe 05, results/census/curation_pilot_design/ecoli/probes/probe_05_heldout.json)'
    PP = 'PREVIEWED (design scans, results/census/curation_pilot_design/putida/probes/)'
    K = 'NOT PREVIEWED numerically; phenotype known from the literature at design time (not blind)'
    B = 'BLIND (subset of the genome-wide blind set; reported per case, decided only through the pooled metrics)'
    return [
        {'case': 'gpsA', 'genes': ['b3608'], 'tests': [
            {'id': 'gpsA_glc', 'condition': 'glucose M9', 'expected': 'no growth', 'source': 'Bell 1974', 'status': P},
            {'id': 'gpsA_glc+glycerol', 'condition': 'glucose + glycerol', 'expected': 'no growth',
             'source': 'Bell 1974 (GlpK inhibited by FBP)', 'status': P},
            {'id': 'gpsA_glc+G3P', 'condition': 'glucose + glycerol 3-phosphate', 'expected': 'growth',
             'source': 'Bell 1974', 'status': P},
            {'id': 'gpsA_glycerol', 'condition': 'glycerol sole carbon', 'expected': 'growth',
             'source': 'Hsu & Fox 1970', 'status': P},
            {'id': 'gpsA_glpK_FBPinsensitive_glc+glycerol', 'condition': 'glucose + glycerol, FBP-insensitive glpK',
             'expected': 'growth', 'source': 'Cronan & Bell 1974',
             'model': 'the glucose-scoped GlpK edit is lifted for this genotype', 'status': K}]},
        {'case': 'folD', 'genes': ['b0529'], 'label_note': 'folD lethality label contested (GrowMatch records '
                                                            'delta-folD as growing; amendment A1.5)', 'tests': [
            {'id': 'folD_glc', 'expected': 'no growth', 'source': 'Sah 2015', 'status': P},
            {'id': 'folD+fhs_glc', 'expected': 'no growth', 'source': 'Sah 2015', 'status': P},
            {'id': 'folD+fhs_ade_gly', 'expected': 'growth', 'source': 'Sah 2015', 'status': P},
            {'id': 'folD+fhs_for_gly', 'expected': 'growth', 'source': 'Sah 2015', 'status': P},
            {'id': 'folD+fhs_ade', 'expected': 'no growth', 'source': 'Sah 2015', 'status': P},
            {'id': 'folD+fhs_gly', 'expected': 'no growth', 'source': 'Sah 2015', 'status': P}]},
        {'case': 'prs', 'genes': ['b1207'], 'tests': [
            {'id': 'prs_glc', 'expected': 'no growth', 'source': 'Hove-Jensen 1989', 'status': P},
            {'id': 'prs_5supp', 'condition': 'guanosine, uridine, histidine, tryptophan, NMN (probe 05); the '
                                             'local Hove-Jensen 1996 source lists NAD, not NMN (amendment A1.5): '
                                             'report both', 'expected': 'growth', 'source': 'Hove-Jensen 1989/1996',
             'status': P},
            *[{'id': f'prs_5supp_minus_{s}', 'expected': 'no growth', 'source': 'Hove-Jensen 1989', 'status': P}
              for s in ('gsn', 'uri', 'his__L', 'trp__L', 'nmn or nad')],
            {'id': 'adk_glc', 'genes': ['b0474'], 'expected': 'no growth', 'source': 'Keio essential', 'status': P},
            {'id': 'prs_pst_or_phoU', 'expected': 'as stated in the frozen protocol (Pho-derepressed background)',
             'source': 'Hove-Jensen 2003', 'model': 'requires the Pho-state edit declared in the frozen protocol',
             'status': K}]},
        {'case': 'carA/carB (positive control)', 'genes': ['b0032', 'b0033'], 'tests': [
            {'id': 'carA_glc', 'expected': 'no growth', 'source': 'Patrick 2007', 'status': P},
            {'id': 'carA_arg_ura', 'expected': 'growth', 'source': 'Alcantara 2000', 'status': P},
            {'id': 'carA_arg', 'expected': 'no growth', 'source': 'Alcantara 2000', 'status': P},
            {'id': 'carA_ura', 'expected': 'no growth', 'source': 'Alcantara 2000', 'status': P},
            {'id': 'carAB_tong_30', 'expected': 'Tong labels', 'source': 'Tong 2020',
             'status': 'CONSULTED at design (protocol section 3 row C); reported, not blind'}]},
        {'case': 'carAB (P. putida)', 'genes': ['PP_4723', 'PP_4724'], 'tests': [
            {'id': 'carAB_glucose', 'expected': 'lethal-like', 'source': 'Nogales 2020 Table S7', 'status': PP},
            {'id': 'carAB_acetate', 'expected': 'lethal-like', 'source': 'Nogales 2020 Table S7', 'status': PP},
            {'id': 'carAB_p-coumarate', 'expected': 'lethal-like', 'source': 'Nogales 2020 Table S7', 'status': PP},
            {'id': 'carAB_blind_rbtnseq', 'expected': 'RB-TnSeq label per condition (e.g. glucose + 20AA mix, '
                                                         'which lacks a pyrimidine; uracil or arginine as nitrogen '
                                                         'source)', 'source': 'Fitness Browser 2026-10', 'status': B}]},
        {'case': 'proB (P. putida)', 'genes': ['PP_0691'], 'tests': [
            {'id': 'proB_glucose', 'expected': 'lethal-like', 'source': 'Nogales 2020 Table S7', 'status': PP},
            {'id': 'proB_acetate', 'expected': 'lethal-like', 'source': 'Nogales 2020 Table S7', 'status': PP},
            {'id': 'proB_p-coumarate', 'expected': 'lethal-like', 'source': 'Nogales 2020 Table S7', 'status': PP},
            {'id': 'proB_blind_rbtnseq', 'expected': 'RB-TnSeq label per condition (glucose + 20AA mix with and '
                                                      'without proline; L-proline as nitrogen source)',
             'source': 'Fitness Browser 2026-10 (Schmidt 2022)', 'status': B}]},
    ]


# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cmd', choices=['manifest', 'extract-feba', 'labels', 'conditions', 'timing', 'plan',
                                    'validate', 'evaluate', 'random-control', 'decide', 'case-tests', 'summary'])
    ap.add_argument('--workers', type=int, default=MAX_WORKERS)
    ap.add_argument('--unblind', default=None, help='sha256 of the committed and pushed frozen_protocol.json')
    ap.add_argument('--organism', choices=['ecoli', 'putida'])
    ap.add_argument('--lp-key', default=None, help='model variant (default: primary of the organism)')
    ap.add_argument('--strata', default=None, help='comma list (default: the blind strata of the organism)')
    ap.add_argument('--conditions', default=None, help='comma list of condition ids (subset; code checks)')
    ap.add_argument('--tag', default=None)
    ap.add_argument('--n-random', type=int, default=None)
    ap.add_argument('--test-corrections', default=None,
                    help="'design_preview_putida' or 'frozen' (previewed strata only), 'synthetic_random' "
                         "(with --synthetic-labels)")
    ap.add_argument('--counterfactual', default=None, help='JSON {case: [reactions]} of the naive first-found fixes')
    ap.add_argument('--all-corrections', action='store_true', help='also run corrections with run_by_default false')
    ap.add_argument('--runs', default=None, help='decide: comma list of blind primary-model run directories')
    ap.add_argument('--synthetic-labels', action='store_true',
                    help='replace labels by seeded random labels (code checks; reads no label file)')
    args = ap.parse_args()
    args.workers = max(1, min(args.workers, MAX_WORKERS, os.cpu_count() or 1))
    if args.cmd == 'manifest':
        cmd_manifest(args)
    elif args.cmd == 'extract-feba':
        cmd_extract_feba(args)
    elif args.cmd == 'labels':
        cmd_labels(args)
    elif args.cmd == 'conditions':
        cmd_conditions(args)
    elif args.cmd == 'timing':
        cmd_timing(args)
    elif args.cmd == 'plan':
        cmd_plan(args)
    elif args.cmd == 'validate':
        cmd_validate(args)
    elif args.cmd in ('evaluate', 'random-control'):
        cmd_evaluate(args)
    elif args.cmd == 'decide':
        cmd_decide(args)
    elif args.cmd == 'case-tests':
        cmd_case_tests(args)
    elif args.cmd == 'summary':
        cmd_summary(args)


if __name__ == '__main__':
    main()
