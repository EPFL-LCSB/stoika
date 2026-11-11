#!/usr/bin/env python
"""CENSUS model-curation pilot driver (phase census_curation_pilot_20261103).

Approved protocol: docs/census/curation_pilot_protocol.md (approved 3 Nov 2026;
sections 3-9 binding). The machine-readable freeze is
results/census/curation_pilot/frozen_protocol.json; every stage except `freeze`
refuses to run unless that file's sha256 equals PINNED_PROTOCOL_SHA256 below, and every
stage reads its case, family, correction and limit definitions FROM the frozen file (the
DECLARATIONS block in this script is read only by `freeze`).

Stages (one OS process per invocation; one case per invocation unless stated):
  freeze               write frozen_protocol.json + frozen_protocol.sha256 (once; refuses to change them)
  build                exact families of a case: mutant / wildtype x {uncorrected, each correction}:
                       archived native rows + declared bound edits + uncounted task reaction,
                       exact zero elimination (census_zero_elimination.derive), numerical FVA hint
                       (Gurobi child process, Presolve=0) recorded as UNCERTIFIED zeros
  certify-elimination  sec. 9.1: one residual refutation per family certifying the counted
                       FVA-zero set at the task floor ("some j in Z has |v_j| >= eps" UNSAT with
                       z3 + cvc5 + Ethos); certified zeros are fixed and re-derived, otherwise kept
  minimum              exact k*: numerical MILP hint -> exact witness at k (support inside the
                       hint) -> qualified refutation at k-1 (repeats downward on exact positives)
  union                for C = k*, k*+1, k*+2: discovery (Gurobi hint + exactification, else an
                       exact residual query) until a qualified residual refutation closes A(C);
                       at most 64 exact discovery queries per union
  corrected            per predeclared correction of the mutant: base-task refutation without
                       budget (plus an optional exact Farkas certificate), else per-C
                       refutations, else the exact residual witness
  counterfactual       the declared FBA-tracing "first-found fix" (pFBA difference rule, Gurobi
                       child), then the same ladder as `corrected`
  wildtype             corrected wild type: exact task witness; numerical FBA growth (Gurobi)
                       plus an exact rational growth lower bound
  comparator           sec. 5.7 benchmark record: Gurobi (indicator and linear activity) on
                       every recorded exact query of the case, eps 1e-3, numerical only
  summarize            solver-free collection into summarize/summary.json
  smoke                stage-1 smoke tests: archived_putida_C10 | ec_gpsA | pp_carAB

Child entry points (never invoked by hand): smt-child (one z3/cvc5 worker through the
unchanged census_validation_worker.smt, cvc5 option override 'nocheck' of sec. 9.2),
gurobi-child (one numerical helper; the parent never imports gurobipy, so nothing is forked
from a process holding Gurobi).

Outputs: results/census/curation_pilot/<stage>/<case>/ only. Each invocation writes
its own ledger file (per-process ledger). Nothing is written into earlier phases and no
existing script is modified.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
from datetime import datetime, timezone
from fractions import Fraction
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import shutil
import signal
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[2]
PHASE = 'census_curation_pilot_20261103'
OUT = REPO / 'results/census/curation_pilot'
PROTOCOL_PATH = OUT / 'frozen_protocol.json'
PROTOCOL_SHA_PATH = OUT / 'frozen_protocol.sha256'
PINNED_PROTOCOL_SHA256 = 'ac46b87e3fb0692d79e6933d5c491a9212f15e1e2c89be8c1d2ab95291374891'  # frozen 2026-11-03
DRIVER = Path(__file__).resolve()
WORKER = REPO / 'scripts/census/census_validation_worker.py'
GB = 1024 ** 3
SOLVER_STAGES = ('build', 'certify-elimination', 'minimum', 'union', 'corrected', 'counterfactual',
                 'wildtype', 'comparator')

# ====================================================================== declarations (freeze only)

ENGINE_MODULES = ['census_boolean_cardinality.py', 'census_mixed_exact.py', 'census_rational_smt_reduced.py',
                  'census_rational_smt.py', 'census_process_queries.py', 'census_validation_worker.py',
                  'census_smt_audit_fast.py', 'census_lpx_union.py', 'census_zero_elimination.py',
                  'census_ledger.py', 'census_linear_certificate.py', 'census_union_thermo.py']

DESIGN_SOURCES = ['docs/census/curation_pilot_protocol.md',
                  'results/census/curation_pilot_design/prior_work_and_data.md',
                  'results/census/curation_pilot_design/ecoli/pilot_probe.py',
                  'results/census/curation_pilot_design/ecoli/probe_05_heldout.py',
                  'results/census/curation_pilot_design/ecoli/probes/probe_05_heldout.json',
                  'results/census/curation_pilot_design/putida/candidates.json',
                  'results/census/curation_pilot_design/putida/prepared.json',
                  'results/census/curation_pilot_design/putida/probes/correction_preview.json',
                  'results/census/curation_pilot_design/putida/probes/scan_summary.json',
                  'scripts/census/pilot_design_putida.py']

PROOF_TOOLS_SOURCE = 'results/census/boolean_validation_qualification/proof_tools'
QUALIFICATION_PHASES = ['results/census/boolean_validation_qualification/verification.json']
TOOLCHAIN_PATHS = ['/tmp/census-exact-deps', str(Path.home() / '.local/share/census-toolchain-20261008/census-exact-deps')]

ORGANISMS = {
    'ecoli': {
        'model_id': 'iML1515', 'strain': 'E. coli K-12 MG1655 reconstruction (iML1515)',
        'model_file': 'models/e_coli/iML1515/model.json', 'model_format': 'cobra-json',
        'medium_file': 'data/media/e_coli/m9_glucose.json',
        'base_bundle': 'results/census/participation_linear/frozen/tasks_iML1515_glucose_atp_fba.json.gz',
        'base_key': 'problem', 'base_digest_convention': 'census_union_thermo.digest',
        'base_description': ('Archived CENSUS glucose medium exactly as census_publication_models.task_problem built it '
                             'for iML1515 (the paper evidence chain; identical to atp_full original_data): every '
                             'exchange first closed for uptake (lb 0, ub min(100, ub)); listed M9 components opened '
                             'at the file bounds; glucose uptake <= 10; biotin, cobalamin and thiamine uptake <= 1e-4; '
                             'all bounds clamped to [-100, 100]; both biomass reactions [0, 0]. The archived ATP task '
                             'bound ATPM >= 8.39 is replaced (below).'),
        'base_edits': {'ATPM': [0.0, 100.0], 'GLCDpp': [0.0, 0.0]},
        'base_edits_reason': {'ATPM': 'precursor tasks: ATPM lower bound 0 (design probes atpm=zero)',
                              'GLCDpp': 'GLCDpp blocked: the paper PQQ correction for K-12 (protocol sec. 4)'},
        'growth': {'objective': 'BIOMASS_Ec_iML1515_core_75p37M',
                   'edits': {'BIOMASS_Ec_iML1515_core_75p37M': [0.0, 100.0], 'ATPM': [6.86, 100.0], 'GLCDpp': [0.0, 0.0]},
                   'note': 'archived medium, core biomass freed to [0, 100], native ATPM [6.86, 100], GLCDpp blocked, no task reaction'},
    },
    'putida': {
        'model_id': 'iJN1462', 'strain': 'P. putida KT2440 reconstruction (iJN1462, as distributed: the 17 '
                                         'TOL-plasmid pWW0 genes are present; protocol sec. 8 risk)',
        'model_file': 'models/pseudomonas/iJN1462/model.xml', 'model_format': 'sbml-fbc',
        'medium_file': None,
        'base_bundle': 'results/census/maintenance_application/frozen/maintenance_full_fba.json.gz',
        'base_key': 'original_data', 'base_digest_convention': 'census_rational_smt.digest',
        'base_description': ('Archived CENSUS P. putida medium of the paper (plos_application_20261005 '
                             'maintenance_full_fba original_data): glucose uptake <= 10, CO2 and HCO3- uptake closed, '
                             'ATPM fixed [0.92, 0.92], both biomass reactions [0, 0], flux cap 100, all other frozen '
                             'medium bounds unchanged.'),
        'base_edits': {},
        'base_edits_reason': {},
        'growth': {'objective': 'BiomassKT2440_Core2',
                   'edits': {'BiomassKT2440_Core2': [0.0, 100.0]},
                   'note': 'archived medium (ATPM fixed 0.92), BiomassKT2440_Core2 freed to [0, 100], no task reaction '
                           '(design probe growth variant core2)'},
    },
}

TASK_UB = 100.0
TASK_LB = 0.1

# Literature basis: verbatim quotes extracted from the local design-phase literature
# (results/census/curation_pilot_design/literature/, putida/candidates.json, models/),
# stored as a freeze input and re-verified against the local files by `freeze`.
LITERATURE_FILE = 'results/census/curation_pilot/freeze/literature_basis.json'
LITERATURE_ROOT = 'results/census/curation_pilot_design'
LITERATURE_NOTE = ('Each quote is checked by `freeze` against its local file: exact substring, or substring after '
                   'joining line breaks and line-end hyphens (OCR page scans, table cells), or substring of the '
                   'right-hand column of a two-column PDF text dump. File paths are relative to '
                   'results/census/curation_pilot_design/ unless they start with models/. A quote copied from '
                   'putida/candidates.json is a design-report quote whose source text is not local (stated per item).')

CASES = {}       # filled below

HELDOUT = {}     # filled below


def _declare():
    """Case, correction and held-out declarations (approved protocol sec. 3, 5, 9)."""
    cases = {
        'ec_gpsA': {
            'evidence_notes': ['GAPP in iML1515 is glyceraldehyde-3-phosphate phosphatase (g3p + h2o -> glyald + pi; b1727 yniC); the bypass is g3p -GAPP-> glyald -ALCD19-> glycerol -GLYK-> glyc3p.', 'YniC activity on 3-phosphoglyceraldehyde is supported in vitro only by Kuznetsova 2006 Fig. 1 (read from the figure image, not from text), so removing GAPP has no biochemical basis; it is also contradicted by Bell 1974 (glycerol + glucose does not rescue).', 'Bell 1974 strains derive from E. coli strain 8 (glpD-, glpK constitutive), not BW25113.', "Hsu & Fox 1970 (GR-1) says the mutant fails on glucose 'unless glycerol is present', which read literally conflicts with Bell 1974; no glucose + glycerol experiment is shown in the local pages."],
            'organism': 'ecoli', 'gene_label': 'gpsA', 'genes': {'b3608': 'gpsA'},
            'task': {'id': 'CENSUS_DM_glyc3p_c', 'stoichiometry': {'glyc3p_c': -1.0},
                     'meaning': 'net synthesis of sn-glycerol-3-phosphate (demand glyc3p_c ->)'},
            'phenotype': 'Bell 1974; Hsu & Fox 1970: G3P auxotroph (K-12 lab strains, glucose minimal)',
            'prior_diagnosis': 'None found; Monk 2017 SD12 only "alternative pathways may not be active"',
            'novelty_class': 'novel',
            'design_preview': {'label': 'NUMERICAL (design probes, Gurobi, DM_ counted)', 'k_star_mutant': 9, 'k_star_wildtype': 8,
                               'bypass': 'GAPP (YniC, no EC number) -> ALCD19 -> GLYK'},
            'corrections': {
                'GLYK_off_on_glucose': {
                    'role': 'primary', 'run_by_default': True,
                    'hypothesis': 'Glycerol kinase GlpK (GLYK) is inactive during growth on glucose: allosteric '
                                  'inhibition by fructose-1,6-bisphosphate, the dominant control (Holtman 2001; '
                                  'IIA-Glc inhibition is not required for glucose control).',
                    'edits': {'GLYK': {'bounds': [0.0, 0.0], 'kind': 'remove (condition-specific: glucose)'}},
                    'literature': 'gpsA'},
                'GAPP_removed': {
                    'role': 'contradicted_alternative', 'run_by_default': True,
                    'hypothesis': 'Remove the glyceraldehyde-3-phosphate phosphatase GAPP (YniC). Listed as the '
                                  'contradicted alternative: with GlpK active, glycerol + glucose would rescue the '
                                  'gpsA auxotroph, which Bell 1974 reports it does not. Certified for comparison only; '
                                  'not eligible for the sec. 7 decision.',
                    'edits': {'GAPP': {'bounds': [0.0, 0.0], 'kind': 'remove'}},
                    'literature': 'gpsA_contradicted_GAPP'},
            },
        },
        'ec_folD': {
            'evidence_notes': ['GrowMatch 2009 classed delta-folD as NGG (model no growth, mutant grows) on iAF1260/Keio data, at odds with Sah 2015 and Goodall 2018.', 'Oxygen sensitivity of PFL is supported locally only through modelling papers (Cai 2025, Corrao 2025) and a reference-list title (Zhang 2001); OBTFL has no local primary source.', 'Weaver 2014 states the in vivo reversibility of PurN is uncertain.'],
            'organism': 'ecoli', 'gene_label': 'folD', 'genes': {'b0529': 'folD'},
            'task': {'id': 'CENSUS_TASK_formyl_10fthf', 'stoichiometry': {'10fthf_c': -1.0, 'thf_c': 1.0},
                     'meaning': 'formyl transfer 10fthf_c -> thf_c (one C1 unit removed from 10-formyl-THF)'},
            'phenotype': 'Sah 2015 (TG1, M9-glc; folD rescued only by heterologous fhs); Goodall 2018 essential',
            'prior_diagnosis': 'Partial: Weaver 2014 (PurN reversal); no paper names FTHFLi with aerobic PFL/OBTFL',
            'novelty_class': 'partly known',
            'design_preview': {'label': 'NUMERICAL (design probes, Gurobi, DM_ counted)', 'k_star_mutant': 9, 'k_star_wildtype': 9,
                               'bypass': '>= 2 families: gene-less FTHFLi fed by aerobic PFL/OBTFL formate; GARFT reversed with PurT'},
            'corrections': {
                'FTHFLi_off_GARFT_forward': {
                    'role': 'primary', 'run_by_default': True,
                    'hypothesis': 'Remove the gene-less formate-tetrahydrofolate ligase FTHFLi (E. coli has no fhs) and '
                                  'restrict GAR transformylase PurN (GARFT) to its forward (formyl-consuming) direction.',
                    'edits': {'FTHFLi': {'bounds': [0.0, 0.0], 'kind': 'remove (gene-less)'},
                              'GARFT': {'bounds': [0.0, 100.0], 'kind': 'forward direction only'}},
                    'literature': 'folD'},
                'FTHFLi_off_GARFT_forward_PFL_OBTFL_off': {
                    'role': 'recorded_question_variant', 'run_by_default': False,
                    'hypothesis': 'The recorded aerobic PFL/OBTFL question: primary correction plus pyruvate '
                                  'formate-lyase PFL and 2-oxobutanoate formate-lyase OBTFL removed (oxygen-sensitive, '
                                  'anaerobic enzymes). Declared so that it can be certified without an amendment; not '
                                  'run by default and not eligible for the sec. 7 decision.',
                    'edits': {'FTHFLi': {'bounds': [0.0, 0.0], 'kind': 'remove (gene-less)'},
                              'GARFT': {'bounds': [0.0, 100.0], 'kind': 'forward direction only'},
                              'PFL': {'bounds': [0.0, 0.0], 'kind': 'remove (condition-specific: aerobic)'},
                              'OBTFL': {'bounds': [0.0, 0.0], 'kind': 'remove (condition-specific: aerobic)'}},
                    'literature': 'folD_PFL_OBTFL_question'},
            },
        },
        'ec_prs': {
            'evidence_notes': ['The local Hove-Jensen 1996 abstract lists NAD (not NMN) among the delta-prs requirements; Hove-Jensen 1989 is not local.', "The phrase 'remains to be identified' (protocol sec. 3) is not in the local copy of Hove-Jensen 2003 (abstract only); the local text names a ribose 1-phosphokinase step without a gene, and Weaver 2014 calls it 'putative'.", 'The PRPP-independent route was found in Pho-derepressed (pst/phoU) suppressors (Hove-Jensen 1996, 2003).'],
            'organism': 'ecoli', 'gene_label': 'prs', 'genes': {'b1207': 'prs'},
            'task': {'id': 'CENSUS_DM_prpp_c', 'stoichiometry': {'prpp_c': -1.0},
                     'meaning': 'net synthesis of 5-phospho-alpha-D-ribose 1-diphosphate (demand prpp_c ->)'},
            'phenotype': 'Hove-Jensen 1989 (K-12 delta-prs, glucose minimal); Goodall essential',
            'prior_diagnosis': 'Known in older models (GrowMatch 2009 Table 3; Weaver 2014); unrepaired in iML1515',
            'novelty_class': 'unrepaired in the current model',
            'design_preview': {'label': 'NUMERICAL (design probes, Gurobi, DM_ counted)', 'k_star_mutant': 10, 'k_star_wildtype': 9,
                               'bypass': 'PPM -> R1PK (gene-less) -> R15BPK (PhnN, Pho-repressed)'},
            'corrections': {
                'R1PK_off': {
                    'role': 'primary', 'run_by_default': True,
                    'hypothesis': 'Remove the gene-less ribose-1-phosphokinase R1PK (activity "remains to be identified").',
                    'edits': {'R1PK': {'bounds': [0.0, 0.0], 'kind': 'remove (gene-less)'}},
                    'literature': 'prs'},
            },
        },
        'ec_carAcarB': {
            'evidence_notes': ['In iML1515 the only CBMKr gene is b0521 (ybcF/allK), a catabolic, ATP-forming carbamate kinase of anaerobic allantoin degradation (Kim & Kim 2022); OXAMTC is encoded by allFGH (b0518-b0520) in the same anaerobic pathway (Kim & Kim 2024) although the model lists it without a gene.', 'Alcantara 2000: an overexpressed heterologous carbamate kinase can replace CPS in vivo when ammonia and bicarbonate are present, so the direction restriction rests on native regulation and expression, not on an absolute thermodynamic block; Haedicke 2018 finds the synthesis direction infeasible within their concentration ranges.'],
            'organism': 'ecoli', 'gene_label': 'carA/carB (positive control)', 'genes': {'b0032': 'carA'},
            'equivalent_genotypes': {'b0033': 'carB'},
            'task': {'id': 'CENSUS_DM_cbp_c', 'stoichiometry': {'cbp_c': -1.0},
                     'meaning': 'net synthesis of carbamoyl phosphate (demand cbp_c ->)'},
            'phenotype': 'Patrick 2007 (Keio, M9-glc); Tong 2020 (no growth 28-30/30 conditions)',
            'prior_diagnosis': 'Known (GrowMatch suppressed both; Orth & Palsson 2012 CBMKr)',
            'novelty_class': 'positive control',
            'design_preview': {'label': 'NUMERICAL (design probes, Gurobi, DM_ counted)', 'k_star_mutant': 6, 'k_star_wildtype': 6,
                               'bypass': '2 families: CBMKr; OXAMTC (gene-less, anaerobic)'},
            'not_implemented': 'Protocol sec. 3 row C also mentions a strict-TFA test of CBMKr; this FBA driver has no TFA arm (see report).',
            'corrections': {
                'CBMKr_catabolic_OXAMTC_off': {
                    'role': 'primary', 'run_by_default': True,
                    'hypothesis': 'Carbamate kinase CBMKr only in its ATP-forming (catabolic) direction, and the '
                                  'gene-less anaerobic oxamate transcarbamoylase OXAMTC removed.',
                    'edits': {'CBMKr': {'bounds': [-100.0, 0.0], 'kind': 'ATP-forming direction only (reverse of the model orientation)'},
                              'OXAMTC': {'bounds': [0.0, 0.0], 'kind': 'remove (gene-less, anaerobic)'}},
                    'literature': 'carA_carB'},
                'CBMKr_catabolic_only': {
                    'role': 'published_single_fix', 'run_by_default': True,
                    'hypothesis': 'The classical single correction (Orth & Palsson 2012): CBMKr ATP-forming direction '
                                  'only, OXAMTC left in place. Certified to test whether a residual family remains.',
                    'edits': {'CBMKr': {'bounds': [-100.0, 0.0], 'kind': 'ATP-forming direction only'}},
                    'literature': 'carA_carB'},
            },
        },
        'pp_carAB': {
            'evidence_notes': ['Source texts for the P. aeruginosa arcABC, P. aeruginosa car and P. syringae carA quotes are not local; the quotes are copied from putida/candidates.json (Baur 1989 DOI confirmed through the Shi 2018 reference list).', 'No KT2440 arginine + uracil rescue was found (candidates.json).'],
            'organism': 'putida', 'gene_label': 'carAB', 'genes': {'PP_4723': 'carB', 'PP_4724': 'carA'},
            'task': {'id': 'CENSUS_DM_cbp_c', 'stoichiometry': {'cbp_c': -1.0},
                     'meaning': 'net synthesis of carbamoyl phosphate (demand cbp_c ->)'},
            'phenotype': 'Nogales 2020 BarSeq (KT2440, glucose / acetate / p-coumarate; fitness -3.4 to -4.2 for both subunits)',
            'prior_diagnosis': 'Same error known in E. coli models (Orth & Palsson 2012; GrowMatch; Haedicke 2018); none found for iJN1462',
            'novelty_class': 'unrepaired in the current model',
            'design_preview': {'label': 'NUMERICAL (design probe ecrule, model background)', 'k_star_mutant': 12, 'k_star_wildtype': 12,
                               'bypass': 'CBMKr (carbamate kinase) in the synthesis direction'},
            'corrections': {
                'CBMKr_catabolic': {
                    'role': 'primary', 'run_by_default': True,
                    'hypothesis': 'Carbamate kinase (arcC) CBMKr only in its ATP-forming (catabolic) direction.',
                    'edits': {'CBMKr': {'bounds': [-100.0, 0.0], 'kind': 'ATP-forming direction only (reverse of the model orientation)'}},
                    'literature': 'putida_carAB'},
            },
        },
        'pp_proB': {
            'evidence_notes': ['The ornithine cyclodeaminase induction quote is copied from putida/candidates.json; the source text is not local.', 'NACODA (PP_5186, ArgE) has confidence 2 and no citation in Nogales 2020 Table S1; the E. coli precedent (Orth & Palsson 2012; GrowMatch 2009) flags the same NACODA bypass of proB.'],
            'organism': 'putida', 'gene_label': 'proB', 'genes': {'PP_0691': 'proB'},
            'task': {'id': 'CENSUS_DM_pro__L_c', 'stoichiometry': {'pro__L_c': -1.0},
                     'meaning': 'net synthesis of L-proline (demand pro__L_c ->)'},
            'phenotype': 'BarSeq (fitness -4.4 to -6.1); Molina-Henares 2010 proline auxotrophs (exact gene not verified)',
            'prior_diagnosis': 'None found',
            'novelty_class': 'unrepaired in the current model',
            'design_preview': {'label': 'NUMERICAL (design probe ecrule, model background)', 'k_star_mutant': 22, 'k_star_wildtype': 19,
                               'bypass': '2 families: argA/B/C + NACODA (argE) deacetylation; ORNCD'},
            'corrections': {
                'ORNCD_off': {
                    'role': 'primary', 'run_by_default': True,
                    'hypothesis': 'Ornithine cyclodeaminase ORNCD off on glucose (catabolic, inducible). The design '
                                  'preview says this obvious fix leaves the NACODA family.',
                    'edits': {'ORNCD': {'bounds': [0.0, 0.0], 'kind': 'remove (condition-specific: glucose)'}},
                    'literature': 'putida_proB'},
                'ORNCD_off_NACODA_off': {
                    'role': 'uncited_design_extension', 'run_by_default': False,
                    'hypothesis': 'Design-phase proposal (candidates.json): ORNCD off and NACODA (argE) off. NACODA has '
                                  'confidence score 2 and no citation in Nogales 2020 Table S1; recorded, not run by '
                                  'default, not eligible for the sec. 7 decision.',
                    'edits': {'ORNCD': {'bounds': [0.0, 0.0], 'kind': 'remove'}, 'NACODA': {'bounds': [0.0, 0.0], 'kind': 'remove'}},
                    'literature': 'putida_proB'},
            },
        },
    }
    heldout = {
        'evaluation_owner': 'a separate agent evaluates the held-out sets; this driver only records the definitions',
        'section_7_decision_uses': 'blind sets only (protocol sec. 9.4)',
        'blind': {
            'ecoli_genome_wide_tong2020': {
                'definition': 'Genome-wide single-gene deletion scan of iML1515 (uncorrected vs corrected) against Tong et al. 2020 '
                              '(mBio 11:e02259-20, doi 10.1128/mBio.02259-20; 3,796 single-gene deletion mutants in 30 carbon '
                              'sources; CC BY 4.0).',
                'metrics': 'false-positive viability fixed; new false lethals on robust labels (must be 0); change in MCC '
                           '(protocol sec. 5.6b); 1,000 random edits matched in number and type as control (sec. 5.6c)'},
            'putida_rbtnseq_other_conditions': {
                'definition': 'KT2440 RB-TnSeq conditions other than glucose, acetate and p-coumarate from the Price/Thompson/'
                              'Schmidt figshare releases (10.6084/m9.figshare.5134840, .25236931, .34741677). If they cannot be '
                              'obtained, P. putida has no blind genome-wide set, and that is stated.',
                'metrics': 'as for E. coli'},
        },
        'previewed': {
            'putida_barseq_glucose_acetate_pcoumarate': {
                'definition': 'Genome-wide BarSeq scans on glucose, acetate and p-coumarate (Nogales 2020 Table S7, cut-off -2.7)',
                'previewed_in': ['results/census/curation_pilot_design/putida/probes/scan_*.json',
                                 'results/census/curation_pilot_design/putida/probes/correction_preview.json'],
                'label': 'previewed (not blind)'},
            'ecoli_case_specific_probe05': {
                'definition': 'E. coli case-specific preview tests of probe_05: gpsA three tests (glycerol + glucose no growth; '
                              'G3P + glucose growth; glycerol alone growth); prs 7/7 (base, corrected, 5 supplements, 5 '
                              'leave-one-out); folD 3/6 (fhs-complemented +/- purines, glycine, formate); carA (Arg + uracil, '
                              'Arg only, uracil only); serine group',
                'previewed_in': ['results/census/curation_pilot_design/ecoli/probes/probe_05_heldout.json'],
                'label': 'previewed (not blind)'},
        },
        'case_specific_tests_sec3': {
            'ec_gpsA': 'glycerol + glucose (no growth), G3P + glucose (growth), glycerol alone (growth); FBP-insensitive glpK '
                       'allele (Cronan & Bell 1974). Discriminate "GlpK off on glucose" (supported) from "GAPP removed" (contradicted).',
            'ec_folD': "Sah's fhs-complemented delta-folD +/- purines, glycine, formate (6 conditions).",
            'ec_prs': '5 leave-one-out supplement conditions, delta-adk, Pho-derepressed (pst/phoU) delta-prs.',
            'pp_carAB': 'acetate and p-coumarate BarSeq (held-out carbon sources); genome-wide BarSeq scan.',
            'pp_proB': 'acetate and p-coumarate BarSeq; genome-wide scan.',
            'ec_carAcarB': 'Arg only, uracil only, Arg + uracil; Tong 2020 30 conditions.',
        },
    }
    return cases, heldout


CASES, HELDOUT = _declare()

COUNTERFACTUAL_RULE = {
    'name': 'FBA-tracing first-found fix (declared before any CENSUS run; computed in stage 2 by `counterfactual`)',
    'procedure': [
        'pFBA_mut: uncorrected mutant family LP (native rows and bounds of the family, no activity floor); task flux fixed '
        'to exactly the requirement (lb = ub = 0.1); minimise the sum of |v_j| over every reaction variable except the task '
        '(t_j >= v_j, t_j >= -v_j); Gurobi LP, Presolve 0, Method 1 (dual simplex), Threads 1, Seed 0, NumericFocus 3, '
        'FeasibilityTol = OptimalityTol = 1e-9; one separate OS process.',
        'pFBA_wt: the same LP for the uncorrected wild-type family.',
        'flux-carrying: |v_j| > tau with tau = 1e-6.',
        'B = counted reactions that carry flux in pFBA_mut and do not carry flux in pFBA_wt (bypass-specific).',
        'If B is empty (the wild-type optimum already uses the bypass), B = counted reactions carrying flux in pFBA_mut '
        'that are net producers of a task-consumed metabolite (coefficient sign times flux > 0 in a row the task '
        'consumes).',
        'Counterfactual family = uncorrected mutant with every reaction of B fixed to [0, 0]; certified with the '
        '`corrected` ladder (base-task refutation, else per-C refutation for C in {k*, k*+1, k*+2}, else the exact '
        'residual witness).'],
    'tau': 1e-6,
    'role': 'counterfactual for protocol sec. 5.3 and the sec. 7 condition 3; not a correction proposal',
}

LIMITS = {
    'solver_sec_per_query': 1800, 'checker_sec_per_proof': 3600,
    'process_margin_sec': 900,
    'process_margin_note': 'hard process deadline = solver limit + margin, for cvc5 proof export after UNSAT',
    'max_discovery_queries_per_union': 64,
    'pilot_wall_hours': 48, 'pilot_max_cores': 32,
    'slots': 8, 'cores_per_slot': 4,
    'slot_note': 'at most 8 driver processes hold a slot at once; each runs at most z3 + cvc5 (2 cores) or one Ethos '
                 'check (1 core) or one Gurobi helper (4 threads) at a time, so at most 32 cores',
    'pilot_clock': 'starts at the first invocation of a solver stage (not freeze, smoke or summarize)',
    'timeout_semantics': 'a timeout leaves the item unresolved and it is reported as such (protocol sec. 6)',
    'worker_address_space_gb': 40, 'checker_address_space_gb': 48,
    'min_free_disk_gb': 40, 'proof_size_cap_gb': 20, 'min_mem_available_gb': 12,
    'gurobi': {'version_required': '12.0.3', 'presolve': 0, 'numeric_focus': 3, 'feasibility_tol': 1e-9,
               'optimality_tol': 1e-9, 'int_feas_tol': 1e-9, 'integrality_focus': 1, 'mip_gap': 0.0, 'seed': 0,
               'threads': 4, 'hint_time_limit_sec': 300, 'fva_time_limit_sec': 1800,
               'comparator_time_limit_sec': 1800,
               'process_model': 'one separate OS process per call (subprocess.Popen of this driver); the parent never '
                                'imports gurobipy; never fork'},
}


# ====================================================================== io helpers

def load(path):
    path = Path(path)
    if path.name.endswith('.gz'):
        with gzip.open(path, 'rt') as stream: return json.load(stream)
    return json.loads(path.read_text())


def save(path, value, *, indent=1):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(value, indent=indent, sort_keys=True, default=str) + '\n').encode()
    temp = path.with_name(path.name + '.tmp')
    if path.name.endswith('.gz'):
        with temp.open('wb') as stream, gzip.GzipFile(filename='', fileobj=stream, mode='wb', mtime=0) as gz:
            gz.write(raw)
    else:
        temp.write_bytes(raw)
    temp.replace(path)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b''): h.update(chunk)
    return h.hexdigest()


def now_local():
    return datetime.now().strftime('%Y-%m-%dT%H:%M:%S')


def now_utc():
    return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def rel(path):
    path = Path(path).resolve()
    try: return str(path.relative_to(REPO))
    except ValueError: return str(path)


def compact_digest(value):
    from census_rational_smt import digest
    return digest(value)


def redigest(data):
    data.pop('sha256', None)
    data['sha256'] = compact_digest(data)
    return data


def gzip_file(path):
    """Deterministic gzip of an artifact; returns (sha256 of the plain bytes, plain size)."""
    path = Path(path)
    if not path.exists(): return None
    digest, size = sha(path), path.stat().st_size
    target = path.with_name(path.name + '.gz')
    with path.open('rb') as src, target.open('wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as gz:
        shutil.copyfileobj(src, gz, 1 << 20)
    path.unlink()
    return {'file': rel(target), 'plain_sha256': digest, 'plain_bytes': size}


# ====================================================================== model facts (freeze)

def gpr_alive(rule, off):
    """Boolean GPR evaluation with the listed genes false; empty rule = always alive."""
    if not rule or not rule.strip(): return True
    out = []
    for t in rule.replace('(', ' ( ').replace(')', ' ) ').split():
        low = t.lower()
        if low in ('and', 'or'): out.append(low)
        elif t in ('(', ')'): out.append(t)
        else:
            if not all(ch.isalnum() or ch in '_.' for ch in t): raise ValueError('Unexpected GPR token ' + t)
            out.append('False' if t in off else 'True')
    return bool(eval(' '.join(out), {'__builtins__': {}}, {}))


def model_facts(org):
    path = REPO / org['model_file']
    if org['model_format'] == 'cobra-json':
        m = json.loads(path.read_text())
        gpr = {r['id']: r.get('gene_reaction_rule', '') or '' for r in m['reactions']}
        stoich = {r['id']: {k: float(v) for k, v in r['metabolites'].items()} for r in m['reactions']}
        comp = {x['id']: x['compartment'] for x in m['metabolites']}
        genes = {g['id']: g.get('name', '') for g in m['genes']}
        return {'gpr': gpr, 'stoich': stoich, 'comp': comp, 'genes': genes, 'boundary_species': [],
                'compartment_from_suffix': []}
    import libsbml
    doc = libsbml.readSBML(str(path))
    model = doc.getModel()
    fbc = model.getPlugin('fbc')
    genes = {fbc.getGeneProduct(i).getLabel(): fbc.getGeneProduct(i).getName() for i in range(fbc.getNumGeneProducts())}
    species = {s.getId(): s for s in model.getListOfSpecies()}
    boundary = sorted(k[2:] for k, s in species.items() if s.getBoundaryCondition())
    comp = {k[2:]: s.getCompartment() for k, s in species.items()}
    suffix_to_comp = {}
    for m, c in comp.items():
        if c: suffix_to_comp.setdefault(m.rsplit('_', 1)[-1], set()).add(c)
    if any(len(v) != 1 for v in suffix_to_comp.values()): raise RuntimeError('SBML compartments disagree with id suffixes')
    missing = sorted(m for m, c in comp.items() if not c)
    for m in missing: comp[m] = next(iter(suffix_to_comp[m.rsplit('_', 1)[-1]]))
    gpr, stoich = {}, {}
    for i in range(model.getNumReactions()):
        r = model.getReaction(i)
        rid = r.getId()[2:]
        ga = r.getPlugin('fbc').getGeneProductAssociation()
        gpr[rid] = ga.getAssociation().toInfix() if ga else ''
        s = {}
        for sr in r.getListOfReactants():
            if species[sr.getSpecies()].getBoundaryCondition(): continue
            s[sr.getSpecies()[2:]] = s.get(sr.getSpecies()[2:], 0.0) - float(sr.getStoichiometry())
        for sr in r.getListOfProducts():
            if species[sr.getSpecies()].getBoundaryCondition(): continue
            s[sr.getSpecies()[2:]] = s.get(sr.getSpecies()[2:], 0.0) + float(sr.getStoichiometry())
        stoich[rid] = {k: v for k, v in s.items() if v}
    return {'gpr': gpr, 'stoich': stoich, 'comp': comp, 'genes': genes, 'boundary_species': boundary,
            'compartment_from_suffix': missing}


def row_incidence(data):
    inc = {}
    for row in data['constraints']:
        if not row['name'].startswith('stoich_'): raise ValueError('Unexpected native row ' + row['name'])
        met = row['name'][len('stoich_'):]
        for j, c in row['expression'].items():
            if c: inc.setdefault(j, {})[met] = c
    return inc


def load_base(org):
    from census_union_thermo import digest as frozen_digest
    bundle = load(REPO / org['base_bundle'])
    data = deepcopy(bundle[org['base_key']])
    convention = {'census_union_thermo.digest': frozen_digest,
                  'census_rational_smt.digest': compact_digest}[org['base_digest_convention']]
    if convention({k: v for k, v in data.items() if k != 'sha256'}) != data['sha256']:
        raise RuntimeError('Archived base digest mismatch: ' + org['base_bundle'])
    if data.get('indicators'): raise RuntimeError('Base must be a continuous FBA problem')
    return data


def set_bounds(data, changes, *, mode='assign'):
    """mode assign: replace bounds; mode restrict: intersect with current bounds (never widen)."""
    out = deepcopy(data)
    names = {v['name'] for v in out['variables']}
    unknown = set(changes) - names
    if unknown: raise ValueError('Unknown bound identities: ' + ','.join(sorted(unknown)))
    for v in out['variables']:
        if v['name'] not in changes: continue
        lb, ub = changes[v['name']]
        if mode == 'restrict':
            lb = lb if v['lb'] is None else (v['lb'] if lb is None else max(v['lb'], lb))
            ub = ub if v['ub'] is None else (v['ub'] if ub is None else min(v['ub'], ub))
            if lb is not None and ub is not None and lb > ub: raise ValueError('Empty bound intersection: ' + v['name'])
        v['lb'], v['ub'] = (None if lb is None else float(lb)), (None if ub is None else float(ub))
    return redigest(out)


def counting_rule(data, comp, task_ids):
    inc = row_incidence(data)
    result = {'counted': [], 'excluded': {'exchange_demand_sink': [], 'biomass': [], 'task': [],
                                          'multi_compartment_uncounted': [], 'no_metabolites': []}}
    for v in data['variables']:
        j = v['name']
        comps = {comp[m] for m in inc.get(j, {})}
        if j in task_ids: result['excluded']['task'].append(j)
        elif j.startswith(('EX_', 'DM_', 'sink_', 'SK_')): result['excluded']['exchange_demand_sink'].append(j)
        elif 'biomass' in j.lower(): result['excluded']['biomass'].append(j)
        elif not comps: result['excluded']['no_metabolites'].append(j)
        elif len(comps) == 1: result['counted'].append(j)
        else: result['excluded']['multi_compartment_uncounted'].append(j)
    for k in result['excluded']: result['excluded'][k].sort()
    result['counted'].sort()
    return result


def toolchain_tree_sha256(path):
    files = sorted(p for p in Path(path).rglob('*') if p.is_file() and (p.suffix == '.py' or '.so' in p.name))
    return hashlib.sha256(''.join(f'{sha(p)}  ./{p.relative_to(path)}\n' for p in files).encode()).hexdigest()


def toolchain_versions():
    for p in reversed(TOOLCHAIN_PATHS):
        if Path(p).exists(): sys.path.insert(0, p)
    import z3
    import cvc5
    trees = {p: toolchain_tree_sha256(p) for p in TOOLCHAIN_PATHS if Path(p).exists()}
    if len(set(trees.values())) != 1: raise RuntimeError('Toolchain copies differ: ' + json.dumps(trees))
    return {'z3': z3.get_version_string(), 'cvc5': cvc5.__version__, 'z3_module': z3.__file__, 'cvc5_module': cvc5.__file__,
            'toolchain_tree_sha256': trees,
            'toolchain_note': 'z3/cvc5 python packages; the copies in /tmp and ~/.local are byte-identical (same tree '
                              'digest); census_validation_worker prefers /tmp when it exists'}


def gurobi_version_child():
    out = subprocess.run([sys.executable, '-c', 'import gurobipy;print(".".join(map(str, gurobipy.gurobi.version())))'],
                         capture_output=True, text=True, cwd=REPO, check=True)
    return out.stdout.strip()


def _right_column(text):
    import re
    parts = [re.split(r' {6,}', line.rstrip()) for line in text.splitlines()]
    return '\n'.join(p[-1] for p in parts if len(p) >= 2)


def verify_quote(text, quote):
    import re
    def joined(t):
        return re.sub(r'\s+', ' ', re.sub(r'-\s*\n\s*', '', t))
    if quote in text: return 'exact'
    q = re.sub(r'\s+', ' ', quote)
    if q in joined(text) or q in re.sub(r'\s+', ' ', text): return 'line_breaks_joined'
    if q in joined(_right_column(text)): return 'two_column_right_joined'
    return 'NOT_VERIFIED'


def verified_literature():
    lit = load(REPO / LITERATURE_FILE)
    counts = {}
    for key, items in lit.items():
        for it in items:
            path = REPO / it['file'] if it['file'].startswith('models/') else REPO / LITERATURE_ROOT / it['file']
            status = verify_quote(path.read_text(errors='replace'), it['quote']) if path.exists() else 'NOT_VERIFIED'
            if status == 'NOT_VERIFIED': raise RuntimeError(f'Literature quote not found locally: {key}: {it["quote"][:60]}')
            it['verification'] = status
            it['file_sha256'] = sha(path)
            counts[status] = counts.get(status, 0) + 1
    return lit, {'quotes': sum(counts.values()), 'by_method': counts}


def freeze():
    if PROTOCOL_PATH.exists():
        print('frozen protocol exists:', rel(PROTOCOL_PATH), sha(PROTOCOL_PATH))
        if PINNED_PROTOCOL_SHA256 and sha(PROTOCOL_PATH) != PINNED_PROTOCOL_SHA256:
            raise SystemExit('Frozen protocol differs from the pinned sha256')
        return
    from census_rational_smt import rat
    tools = REPO / PROOF_TOOLS_SOURCE
    for q in QUALIFICATION_PHASES:
        if not load(REPO / q)['qualification_passed']: raise RuntimeError('Exact backend not qualified: ' + q)
    organisms = {}
    facts = {}
    for key, org in ORGANISMS.items():
        f = model_facts(org)
        facts[key] = f
        base = load_base(org)
        names = [v['name'] for v in base['variables']]
        if set(names) != set(f['stoich']): raise RuntimeError('Model reactions differ from the archived base: ' + key)
        inc = row_incidence(base)
        mismatches = sorted(j for j in names if {m: c for m, c in inc.get(j, {}).items()} != f['stoich'][j])
        if mismatches: raise RuntimeError(f'{key}: archived rows differ from the model stoichiometry: {mismatches[:5]}')
        pilot_base = set_bounds(base, org['base_edits']) if org['base_edits'] else redigest(deepcopy(base))
        rule = counting_rule(pilot_base, f['comp'], set())
        organisms[key] = {
            **{k: v for k, v in org.items() if k not in ('growth',)},
            'model_sha256': sha(REPO / org['model_file']),
            'medium_sha256': sha(REPO / org['medium_file']) if org['medium_file'] else None,
            'base_bundle_sha256': sha(REPO / org['base_bundle']),
            'base_problem_sha256_recorded': base['sha256'],
            'base_counts': {'variables': len(base['variables']), 'rows': len(base['constraints'])},
            'base_matches_model_stoichiometry': True,
            'base_bounds_of_edited': {j: [v['lb'], v['ub']] for v in base['variables'] for j in [v['name']]
                                      if j in org['base_edits'] or j in org['growth']['edits']},
            'pilot_base_sha256_compact': pilot_base['sha256'],
            'growth': org['growth'],
            'compartment_source': 'model JSON metabolite compartment' if org['model_format'] == 'cobra-json'
                                  else ('SBML species compartment (agrees with the _c/_e/_p id suffix wherever set); '
                                        'species without an SBML compartment take the compartment of their id suffix'),
            'species_compartment_from_id_suffix': f['compartment_from_suffix'],
            'counted_set': rule['counted'], 'counted_size': len(rule['counted']),
            'counted_set_sha256': compact_digest(rule['counted']),
            'uncounted': rule['excluded'],
            'uncounted_sizes': {k: len(v) for k, v in rule['excluded'].items()},
            'atpm_counted': 'ATPM' in rule['counted'],
            'atpm_bounds_in_tasks': [v for v in pilot_base['variables'] if v['name'] == 'ATPM'][0],
            'exchange_bounds_in_tasks': {v['name']: [v['lb'], v['ub']] for v in pilot_base['variables']
                                         if v['name'].startswith('EX_')},
            'uptake_open_in_tasks': sorted(v['name'] for v in pilot_base['variables']
                                           if v['name'].startswith('EX_') and v['lb'] is not None and v['lb'] < 0),
            'biomass_bounds_in_tasks': {v['name']: [v['lb'], v['ub']] for v in pilot_base['variables']
                                        if 'biomass' in v['name'].lower()},
        }
    literature, lit_check = verified_literature()
    cases = {}
    for cid, c in CASES.items():
        org = organisms[c['organism']]
        f = facts[c['organism']]
        base = load_base(ORGANISMS[c['organism']])
        bounds = {v['name']: [v['lb'], v['ub']] for v in base['variables']}
        rows = {r['name'] for r in base['constraints']}
        for g in c['genes']:
            if g not in f['genes']: raise RuntimeError(f'{cid}: gene {g} absent from the model')
        off = sorted(j for j, rule in f['gpr'].items() if not gpr_alive(rule, set(c['genes'])))
        entry = deepcopy(c)
        entry['gene_names_in_model'] = {g: f['genes'][g] for g in c['genes']}
        entry['mutant_reactions_removed'] = off
        entry['mutant_gpr'] = {j: f['gpr'][j] for j in off}
        entry['mutant_definition'] = ('Boolean GPR evaluation of the model rules with the listed genes false; every '
                                      'reaction whose rule evaluates false is fixed to [0, 0]; empty rules stay active')
        for g in c.get('equivalent_genotypes', {}):
            alt = sorted(j for j, rule in f['gpr'].items() if not gpr_alive(rule, {g}))
            if alt != off: raise RuntimeError(f'{cid}: {g} does not remove the same reactions')
            entry.setdefault('equivalent_genotypes_checked', {})[g] = alt
        for met in c['task']['stoichiometry']:
            if 'stoich_' + met not in rows: raise RuntimeError(f'{cid}: task metabolite row stoich_{met} absent')
        if c['task']['id'] in bounds: raise RuntimeError('Task identity collides with a model reaction')
        entry['task'] = {**c['task'], 'bounds': [TASK_LB, TASK_UB], 'counted': False,
                         'lower_bound_exact': str(rat(TASK_LB)),
                         'rule': 'added uncounted reaction; lower bound 0.1 (the binary rational of the IEEE double 0.1)'}
        for corr_id, corr in entry['corrections'].items():
            corr['literature_basis'] = literature[corr['literature']]
            for j, e in corr['edits'].items():
                if j not in bounds: raise RuntimeError(f'{cid}/{corr_id}: unknown reaction {j}')
                e['base_bounds'] = bounds[j]
                e['stoichiometry'] = f['stoich'][j]
                e['gpr'] = f['gpr'][j]
                e['application'] = 'intersection with the current bounds (a correction never widens a bound)'
        entry['budgets'] = 'C in {k*, k*+1, k*+2}; k* = exact qualified minimum of the uncorrected mutant family (stage 2)'
        cases[cid] = entry
    import census_rational_smt as v3
    toolchain = toolchain_versions()
    toolchain.update({'ethos_sha256': sha(tools / 'ethos'), 'proof_tools_source': PROOF_TOOLS_SOURCE,
                      'proof_tools_sha256': {str(p.relative_to(tools)): sha(p) for p in sorted(tools.rglob('*')) if p.is_file()},
                      'toolchain_paths': TOOLCHAIN_PATHS, 'gurobi': gurobi_version_child(), 'python': sys.version.split()[0]})
    eps = 1e-3
    protocol = {
        'phase': PHASE,
        'approval': 'docs/census/curation_pilot_protocol.md, APPROVED by the author on 3 November 2026 '
                    '(sections 3-9 binding, sec. 9 clarifications included)',
        'design_sources_sha256': {p: sha(REPO / p) for p in DESIGN_SOURCES},
        'statement': 'Frozen before any CENSUS run of this phase. Every later change is an amendment with a date and a reason.',
        'floor': {'epsilon_float': eps, 'epsilon_exact': str(rat(eps)),
                  'rule': 'the binary rational nearest to 10^-3 (the IEEE double 0.001); counted reactions are either '
                          'exactly 0 or |v| >= epsilon; uncounted reactions have no floor',
                  'sensitivity': '10^-7 only where cheap (protocol sec. 4); not part of the default stage list'},
        'task_requirement': {'float': TASK_LB, 'exact': str(rat(TASK_LB)), 'flux_cap': TASK_UB},
        'counting_rule': {
            'rule': 'Count every reaction whose metabolites all lie in ONE compartment, excluding exchanges (EX_), demands '
                    '(DM_), sinks (sink_, SK_), biomass reactions (id contains "biomass") and the added task reaction. '
                    'Transports and every reaction spanning two compartments (respiration, ATP synthase included) stay '
                    'fully constrained but uncounted. Excluded boundary reactions keep their frozen bounds and stay '
                    'active but uncounted. ATPM is single-compartment (cytosol) and therefore COUNTED in both organisms '
                    '(in P. putida it is fixed at 0.92 >= epsilon, so it is active in every network and counts 1). No '
                    'candidate-pool restriction.',
            'note_vs_design_probes': 'The E. coli design probes (pilot_probe.py "metabolic" flag) counted the six '
                                     'single-compartment DM_ reactions of iML1515; this frozen rule does not (it is the '
                                     'P. putida ecrule rule, protocol sec. 4 "same for both organisms").'},
        'budgets': 'C = k*, k*+1, k*+2 for every case (protocol sec. 4); k* exact and qualified (stage minimum)',
        'elimination_rule': {
            'exact_zero_elimination': 'census_zero_elimination.derive: literal zero bounds and homogeneous native rows '
                                      'only (replayable certificate); always applied',
            'certified_fva_zeros': 'Numerical FVA (Gurobi, Presolve 0) proposes the counted reactions with zero range on the '
                                   'task polytope (no floor). They are fixed to zero only if ONE residual refutation '
                                   '"some reaction in the set has |v| >= epsilon" is UNSAT with z3 + cvc5 + Ethos at the '
                                   'task floor (protocol sec. 9.1). If that query returns an exact positive, its support is '
                                   'removed from the candidate set and the query is re-posed (at most 3 attempts; only the '
                                   'final query certifies). Otherwise nothing is fixed.',
            'uncounted_fva_zeros': 'never fixed: an uncounted reaction has no floor, so |v| >= epsilon being impossible does '
                                   'not certify v = 0; they stay in the family (protocol sec. 9.1 "else keep them")',
            'scope': 'per family (case x genotype x correction); eliminations only save time and change no conclusion'},
        'exact_engine': {
            'encoding': 'census_boolean_cardinality.prepare: exact binary-rational native rows and bounds, activity floor '
                        'on counted reactions, equivalent prefix unary Boolean counter for the budget, optional unseen '
                        'disjunction and fixed_support; constant folding of census_rational_smt_reduced',
            'workers': 'census_validation_worker.smt in separate OS processes (z3 and cvc5 concurrently), parent-owned '
                       'per-process ledger, address-space limit, disk and memory guards',
            'cvc5_options_override': {'check-proofs': 'false', 'check-proofs-complete': 'false'},
            'cvc5_note': 'protocol sec. 9.2: internal proof checking off; full strict proofs still produced '
                         '(proof-mode full-proof-strict, granularity dsl-rewrite, proof-allow-trust false)',
            'negative_gate': 'census_rational_smt.negative_qualified: z3 UNSAT, cvc5 UNSAT, same query sha256, and a '
                             'complete Ethos check (--require-proof-of-false) of the CPC proof bound to the saved query',
            'positive_gate': 'every exact point audited with Fraction arithmetic (census_mixed_exact.audit_point) against '
                             'the query data, the derived family and the native family rows',
            'module_sha256': {m: sha(REPO / 'scripts/census' / m) for m in ENGINE_MODULES},
            'proof_artifacts': 'after the Ethos check the CPC proof, the raw cvc5 proof and both SMT-LIB files are gzip '
                               'compressed (mtime 0); plain sha256 and size are recorded'},
        'toolchain': toolchain,
        'limits': LIMITS,
        'stage_rules': {
            'minimum': 'numerical MILP hint (linear activity, Gurobi child, min sum z) proposes a support S; exact witness '
                       'with support inside S (fixed_support, which implies size <= |S|); qualified refutation at k-1 '
                       'where k is the exact witness size; an exact positive at k-1 lowers k and repeats (at most 8 '
                       'rounds). Fallback without a hint: exact witness at ceiling 64.',
            'union': 'A(C) starts from the exact witnesses of size <= C; loop: numerical hint (sum z <= C, at least one '
                     'unseen, maximise unseen coverage) -> exact witness inside the hint support; otherwise the exact '
                     'residual query (sum z <= C, some unseen active); closed iff the residual query is a qualified '
                     'negative or nothing is unseen. At most 64 exact discovery queries per union. First-participation '
                     'budget of j = the smallest declared C whose closed A(C) contains j.',
            'corrected': 'base-task refutation without budget and without floor (pure exact LRA: task infeasible '
                         'outright implies no network at every C; optional exact Farkas certificate from a Gurobi '
                         'FarkasDual checked with census_linear_certificate.verify_farkas); else per-C qualified '
                         'refutation for C = k*+2, k*+1, k* (a qualified negative at C implies all smaller C; an exact '
                         'witness of size s implies nonempty for all C >= s); else the exact residual witness',
            'counterfactual': COUNTERFACTUAL_RULE,
            'wildtype': 'for the uncorrected and every corrected wild type: exact task witness (floor semantics, no '
                        'budget); numerical FBA growth (Gurobi LP, organism growth setting) and an exact rational point '
                        'with growth >= floor(0.9999 * mu * 10^6) / 10^6 (audited with Fraction arithmetic)',
            'comparator': 'protocol sec. 5.7: every recorded exact cardinality query re-posed to Gurobi at eps 1e-3 with '
                          'the indicator formulation (z = f + b, f -> v >= eps, b -> v <= -eps, z = 0 -> v = 0) and the '
                          'linear formulation (v >= eps f + lb b, v <= ub f - eps b, f + b <= 1); status, runtime, '
                          'agreement with the exact verdict; numerical only',
        },
        'decision_rule': 'protocol sec. 7 (unchanged): report the pilot as a main application only if at least one case meets '
                         'all four conditions (biochemically supported; not previously reported; completeness changes '
                         'the decision; blind held-out accuracy improves with zero new false lethals and beats the '
                         'random-edit control); otherwise report it within the existing paper',
        'organisms': organisms,
        'cases': cases,
        'literature_note': LITERATURE_NOTE,
        'literature_file': {'path': LITERATURE_FILE, 'sha256': sha(REPO / LITERATURE_FILE), 'verification': lit_check},
        'heldout': HELDOUT,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(protocol, indent=1, sort_keys=True) + '\n'
    PROTOCOL_PATH.write_text(raw)
    digest = hashlib.sha256(raw.encode()).hexdigest()
    PROTOCOL_SHA_PATH.write_text(f'{digest}  frozen_protocol.json\n')
    print('frozen', rel(PROTOCOL_PATH), digest)


# ====================================================================== amendment A1 (secondary)

AMENDMENT_A1_PATH = OUT / 'freeze' / 'amendment_A1_secondary.json'
A1_CASES = ('pp_carAB', 'pp_proB')


def amend_a1():
    """A1 item 4 (docs sec. 10, 3 Nov 2026): plasmid-free KT2440 sensitivity cases for carAB and proB.

    Secondary analysis outside the sec. 7 decision. Derived mechanically from the frozen cases: the 17
    pWW0 plasmid genes (gene labels not starting with PP_) are set false in BOTH genotypes and every
    reaction whose GPR then evaluates false is fixed to [0, 0]; everything else is the frozen case.
    """
    P = protocol(with_amendments=False)
    org = ORGANISMS['putida']
    if sha(REPO / org['model_file']) != P['organisms']['putida']['model_sha256']: raise RuntimeError('Model changed')
    f = model_facts(org)
    plasmid = sorted(g for g in f['genes'] if not g.startswith('PP_'))
    background = sorted(j for j, rule in f['gpr'].items() if not gpr_alive(rule, set(plasmid)))
    cases = {}
    for cid in A1_CASES:
        c = deepcopy(P['cases'][cid])
        loci = set(c['genes'])
        mutant = sorted(j for j, rule in f['gpr'].items() if not gpr_alive(rule, loci | set(plasmid)))
        c.update(background='KT2440 plasmid-free (pWW0 genes false)', background_genes=plasmid,
                 background_removed=background, mutant_reactions_removed=mutant,
                 role='SECONDARY sensitivity (amendment A1 item 4); not used in the sec. 7 decision',
                 derived_from=cid)
        cases[cid + '_kt2440'] = c
    out = {'amendment': 'A1 item 4, docs/census/curation_pilot_protocol.md sec. 10 (3 November 2026)',
           'frozen_protocol_sha256': P['_sha256'], 'plasmid_genes': plasmid, 'background_reactions_removed': background,
           'cases': cases}
    raw = json.dumps(out, indent=1, sort_keys=True) + '\n'
    if AMENDMENT_A1_PATH.exists():
        if AMENDMENT_A1_PATH.read_text() != raw: raise SystemExit('Amendment A1 file exists and differs')
        print('amendment A1 file exists:', rel(AMENDMENT_A1_PATH), sha(AMENDMENT_A1_PATH)); return
    AMENDMENT_A1_PATH.write_text(raw)
    print('amendment A1 written', rel(AMENDMENT_A1_PATH), sha(AMENDMENT_A1_PATH), 'background removes', len(background))


# ====================================================================== amendment A2

AMENDMENT_A2_PATH = OUT / 'freeze' / 'amendment_A2.json'
Z3_ONLY_LABEL = 'z3-decided, not proof-checked'
EXIT_PILOT_DEADLINE = 75
A2_PARAMETERS = {
    'amendment': 'A2, docs/census/curation_pilot_protocol.md sec. 11 (3 November 2026, 17:45)',
    'scope': 'method-level and outcome-neutral; questions, panel, corrections, held-out plan and the sec. 7 rule unchanged',
    'item1_absolute_budgets': {
        'rule': 'if minimum.json has no qualified k*, the budgets are absolute: C = U, U+1, U+2 with U = the exact-witness '
                'upper bound (k_star_upper_exact_witness); k* is reported as the bracket [qualified lower bound, U]; if k* '
                'is qualified the frozen relative budgets k*, k*+1, k*+2 apply (same numbers when k* = U)',
        'z3_only_label': Z3_ONLY_LABEL,
        'z3_only_rule': 'a z3 UNSAT without a cvc5 UNSAT and a complete Ethos check is reported with this label and is '
                        'never used as a qualified negative'},
    'item2_stage_independence': {
        'corrected_and_counterfactual_order': [
            'exact Farkas certificate on the native family rows (Gurobi FarkasDual, Presolve 0, checked exactly by '
            'census_linear_certificate.verify_farkas; both signs tried)',
            'task refutation with NO budget and no floor (pure exact LRA on the exactly-derived family rows; z3 + cvc5 + '
            'Ethos). A qualified refutation OR a valid exact Farkas certificate (protocol sec. 9.3: either one) means the '
            'correction removes every network of any size',
            'otherwise an exact residual-witness search without budget: numerical MILP hint (min sum z) made exact with '
            'support inside the hint; fallback: exact floor-semantics witness without budget (a qualified refutation of '
            'that query means no network of any size under the floor)',
            'then per-budget refutations at the item-1 budgets, skipping budgets already decided (a residual witness of '
            'size s decides every C >= s; a qualified negative at C decides every smaller C)'],
        'union': 'unions run at the item-1 budgets: exact discovery (numerical hint made exact, else exact residual '
                 'query); the residual refutation is attempted within the frozen limits; an unclosed union is reported '
                 'as the bracket A-(C) <= A(C) <= possible set'},
    'item3_wildtype_growth': {
        'method': 'edd_growth_check_20261008 (exact_fba_signfixed): numerical LP maximum mu (Gurobi, Presolve 0); '
                  'parsimonious point minimising the sum of |v| over internal reactions (not EX_/DM_/sink_/SK_, not '
                  'biomass) at objective >= mu (1 - 1e-9); every variable except the objective whose bounds admit 0 is '
                  'restricted to the sign of that point (|v| <= 1e-9 -> fixed 0); z3 + cvc5 search the RESTRICTED problem '
                  'with objective >= level; the point is audited with zero tolerance (Fraction arithmetic) against the '
                  'UNRESTRICTED growth problem with objective >= level',
        'sign_tol': 1e-9,
        'level_primary': 'floor(0.9999 * mu * 10^6) / 10^6 (the frozen wildtype rule)',
        'level_fallback': 'floor(0.9 * mu * 10^6) / 10^6 (the edd_growth_check_20261008 level), only if the primary level '
                          'is not exact SAT; reported as such'},
    'item4_extended_minimum_retry': {
        'solver_sec': 21600, 'checker_sec': 10800, 'process_margin_sec': 900, 'max_concurrent': 3,
        'max_concurrent_reason': 'memory: at most 3 six-hour proof-producing cvc5 runs at once (40 GB address space each, '
                                 '125 GB machine); a retry waits for a retry token in slots/retry_*',
        'rule': 'once per case: the k*-1 = U-1 refutation re-posed with the same encoding (new key) to z3 and cvc5 with a '
                '6 h solver limit and a 3 h Ethos limit; starts only after every primary case pipeline has finished its '
                'items 1-3 chain (terminal line in pipeline/<case>/pipeline.log), inside the 48 h clock; outcome reported '
                'whether or not it qualifies'},
    'item5_clock': 'unchanged: started 2026-11-03T15:18:06, ends 2026-11-05T15:18:06; stopped time not restored',
    'pipeline_exit_codes': {'0': 'stage completed (its records may contain documented unresolved items)',
                            str(EXIT_PILOT_DEADLINE): 'pilot wall limit reached (documented unresolved); the chain stops',
                            'other': 'unexpected; the wrapper stops the case chain and writes pipeline/<case>/CHAIN_STOPPED.json'},
}


def amend_a2():
    P = protocol(with_amendments=False)
    out = {**A2_PARAMETERS, 'frozen_protocol_sha256': P['_sha256'],
           'amendment_a1_sha256': sha(AMENDMENT_A1_PATH) if AMENDMENT_A1_PATH.exists() else None}
    raw = json.dumps(out, indent=1, sort_keys=True) + '\n'
    if AMENDMENT_A2_PATH.exists():
        if AMENDMENT_A2_PATH.read_text() != raw: raise SystemExit('Amendment A2 file exists and differs')
        print('amendment A2 file exists:', rel(AMENDMENT_A2_PATH), sha(AMENDMENT_A2_PATH)); return
    AMENDMENT_A2_PATH.write_text(raw)
    digest = sha(AMENDMENT_A2_PATH)
    AMENDMENT_A2_PATH.with_suffix('.sha256').write_text(f'{digest}  amendment_A2.json\n')
    print('amendment A2 written', rel(AMENDMENT_A2_PATH), digest)


# ====================================================================== protocol access

def protocol(with_amendments=True):
    if not PROTOCOL_PATH.exists(): raise SystemExit('No frozen protocol; run --stage freeze first')
    digest = sha(PROTOCOL_PATH)
    if PINNED_PROTOCOL_SHA256 is None: raise SystemExit('PINNED_PROTOCOL_SHA256 is not set in the driver')
    if digest != PINNED_PROTOCOL_SHA256: raise SystemExit(f'Frozen protocol sha256 {digest} != pinned {PINNED_PROTOCOL_SHA256}')
    recorded = PROTOCOL_SHA_PATH.read_text().split()[0]
    if recorded != digest: raise SystemExit('frozen_protocol.sha256 does not match the file')
    P = json.loads(PROTOCOL_PATH.read_text())
    P['_sha256'] = digest
    if with_amendments and AMENDMENT_A1_PATH.exists():
        a1 = json.loads(AMENDMENT_A1_PATH.read_text())
        if a1['frozen_protocol_sha256'] != digest: raise SystemExit('Amendment A1 refers to another protocol')
        P['cases'].update(a1['cases'])
        P['_amendment_a1_sha256'] = sha(AMENDMENT_A1_PATH)
    if with_amendments and AMENDMENT_A2_PATH.exists():
        a2 = json.loads(AMENDMENT_A2_PATH.read_text())
        if a2['frozen_protocol_sha256'] != digest: raise SystemExit('Amendment A2 refers to another protocol')
        P['a2'] = a2
        P['_amendment_a2_sha256'] = sha(AMENDMENT_A2_PATH)
    return P


def corrections_of(P, case_id, include_optional=False, only=None):
    corr = P['cases'][case_id]['corrections']
    ids = [c for c, d in corr.items() if include_optional or d['run_by_default']]
    if only: ids = [c for c in ids if c in only] + [c for c in only if c not in ids and c in corr]
    return ids


def family_name(genotype, corrections=(), counterfactual=False):
    name = genotype
    for c in corrections: name += '+' + c
    if counterfactual: name += '+counterfactual'
    return name


def parse_family(P, case_id, family):
    parts = family.split('+')
    genotype, rest = parts[0], parts[1:]
    if genotype not in ('mutant', 'wildtype'): raise ValueError('Unknown genotype in ' + family)
    cf = bool(rest and rest[-1] == 'counterfactual')
    if cf: rest = rest[:-1]
    for c in rest:
        if c not in P['cases'][case_id]['corrections']: raise ValueError('Unknown correction ' + c)
    return genotype, rest, cf


def native_family(P, case_id, genotype, corrections=(), extra_zero=(), growth=False):
    """Native family rows: archived base + organism edits + task (or growth setting) + genotype + corrections."""
    case = P['cases'][case_id]
    org_key = case['organism']
    org = P['organisms'][org_key]
    base = load_base(ORGANISMS[org_key])
    if base['sha256'] != org['base_problem_sha256_recorded']: raise RuntimeError('Base problem changed')
    data = set_bounds(base, org['base_edits']) if org['base_edits'] else redigest(deepcopy(base))
    if growth:
        data = set_bounds(data, org['growth']['edits'])
    else:
        task = case['task']
        data['variables'].append({'name': task['id'], 'lb': float(task['bounds'][0]), 'ub': float(task['bounds'][1]),
                                  'type': 'continuous'})
        rows = {r['name']: r for r in data['constraints']}
        for met, coef in task['stoichiometry'].items():
            rows['stoich_' + met]['expression'][task['id']] = float(coef)
        redigest(data)
    if case.get('background_removed'):  # amendment A1 secondary background (both genotypes)
        data = set_bounds(data, {j: [0.0, 0.0] for j in case['background_removed']})
    if genotype == 'mutant':
        data = set_bounds(data, {j: [0.0, 0.0] for j in case['mutant_reactions_removed']})
    for c in corrections:
        edits = case['corrections'][c]['edits']
        data = set_bounds(data, {j: e['bounds'] for j, e in edits.items()}, mode='restrict')
    if extra_zero:
        data = set_bounds(data, {j: [0.0, 0.0] for j in extra_zero})
    data['name'] = f'{PHASE}:{case_id}:{family_name(genotype, corrections, bool(extra_zero))}' + (':growth' if growth else '')
    return redigest(data)


# ====================================================================== stage context

class PilotDeadline(RuntimeError):
    pass


class Context:
    def __init__(self, P, stage, case, *, need_proof_tools=True, take_slot=True, start_clock=True):
        from census_ledger import CensusLedger
        self.P, self.stage, self.case = P, stage, case
        self.folder = OUT / stage / case
        self.folder.mkdir(parents=True, exist_ok=True)
        for sub in ['raw', 'requests', 'logs', 'artifacts', 'queries']:
            (self.folder / sub).mkdir(exist_ok=True)
        self.lock = self.folder / 'stage.lock'
        self._take_lock()
        self.slot = self._take_slot() if take_slot else None
        if need_proof_tools: self._proof_tools()
        if start_clock and stage in SOLVER_STAGES: self._clock()
        self.limits = P['limits']
        tag = datetime.now().strftime('%Y%m%dT%H%M%S') + f'_{os.getpid()}'
        self.ledger = CensusLedger.open(self.folder / f'ledger_{tag}.jsonl', phase_id=f'{PHASE}_{stage}_{case}_{tag}',
                                        call_cap=2000, wall_cap_sec=self.limits['pilot_wall_hours'] * 3600)
        self.note_pid(os.getpid(), 'driver', stage)
        self.t0 = time.time()

    # -- guards
    def _take_lock(self):
        for _ in range(2):
            try:
                fd = os.open(self.lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                os.write(fd, f'{os.getpid()}\n'.encode()); os.close(fd)
                return
            except FileExistsError:
                pid = int((self.lock.read_text().split() or ['0'])[0])
                if pid and Path(f'/proc/{pid}').exists():
                    raise SystemExit(f'{self.stage}/{self.case} is already running in pid {pid}')
                self.lock.unlink()
        raise SystemExit('Could not take the stage lock')

    def _take_slot(self):
        slots = OUT / 'slots'
        slots.mkdir(exist_ok=True)
        waited = 0
        while True:
            for i in range(self.P['limits']['slots']):
                path = slots / f'slot_{i:02d}'
                try:
                    fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                    os.write(fd, f'{os.getpid()} {self.stage} {self.case} {now_local()}\n'.encode()); os.close(fd)
                    return path
                except FileExistsError:
                    try: pid = int((path.read_text().split() or ['0'])[0])
                    except (ValueError, FileNotFoundError): pid = 0
                    if pid and not Path(f'/proc/{pid}').exists():
                        try: path.unlink()
                        except FileNotFoundError: pass
            if waited % 300 == 0: print(now_local(), 'waiting for a compute slot', flush=True)
            time.sleep(10); waited += 10

    def _proof_tools(self):
        src = REPO / PROOF_TOOLS_SOURCE
        dst = self.folder / 'proof_tools'
        if not dst.exists(): shutil.copytree(src, dst)
        expected = self.P['toolchain']['proof_tools_sha256']
        for name, digest in expected.items():
            if sha(dst / name) != digest: raise RuntimeError('Copied proof tool differs: ' + name)

    def _clock(self):
        clock = OUT / 'pilot_clock.json'
        if not clock.exists():
            save(clock, {'started_local': now_local(), 'started_epoch': time.time(), 'first_stage': self.stage,
                         'first_case': self.case, 'pilot_wall_hours': self.P['limits']['pilot_wall_hours']})

    def remaining(self):
        clock = OUT / 'pilot_clock.json'
        if not clock.exists(): return float('inf')
        return load(clock)['started_epoch'] + self.P['limits']['pilot_wall_hours'] * 3600 - time.time()

    def solver_limit(self, wanted=None):
        wanted = wanted or self.limits['solver_sec_per_query']
        left = self.remaining() - self.limits['process_margin_sec'] - 300
        if wanted > self.limits['solver_sec_per_query']:
            left -= (self.P.get('a2') or {}).get('item4_extended_minimum_retry', {}).get('checker_sec', 0)
        if left < 120: raise PilotDeadline('pilot wall limit reached')
        return int(min(wanted, left))

    def disk_free_gb(self):
        return shutil.disk_usage(OUT).free / GB

    def check_disk(self):
        if self.disk_free_gb() < self.limits['min_free_disk_gb']:
            raise SystemExit(f'Less than {self.limits["min_free_disk_gb"]} GB free disk; stopping')

    def note_pid(self, pid, role, key):
        try: pgid = os.getpgid(pid)
        except ProcessLookupError: pgid = -1
        with (self.folder / 'pids.txt').open('a') as stream:
            stream.write(f'{pid}\t{pgid}\t{role}\t{key}\t{now_local()}\n')

    def close(self):
        try: self.ledger.close()
        finally:
            for p in [self.slot, self.lock]:
                if p is not None and p.exists():
                    try: p.unlink()
                    except FileNotFoundError: pass


def mem_available_gb():
    for line in Path('/proc/meminfo').read_text().splitlines():
        if line.startswith('MemAvailable:'): return int(line.split()[1]) / 1024 ** 2
    return float('inf')


def limit_memory(gb):
    def apply():
        limit = int(gb * GB)
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    return apply


# ====================================================================== exact queries

def prepare_spec(data, counted, epsilon, *, ceiling=None, unseen=None, fixed_support=None):
    from census_boolean_cardinality import prepare
    return prepare(data, counted, epsilon, ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)


def run_engines(ctx, spec, data, key, *, mode='concurrent', solver_sec=None, margin_sec=None):
    """z3 and cvc5 worker processes (cvc5 with the sec. 9.2 'nocheck' override); parent owns the ledger."""
    L = ctx.limits
    solver_sec = ctx.solver_limit(solver_sec)
    hard_sec = solver_sec + (margin_sec or L['process_margin_sec'])
    overrides = ctx.P['exact_engine']['cvc5_options_override']
    engines = ['z3', 'cvc5']
    children = {}

    def launch(engine):
        output = ctx.folder / 'raw' / f'{key}_{engine}_worker.json.gz'
        if output.exists():
            children[engine] = {'done': True, 'result': load(output)}
            return
        ctx.check_disk()
        request = {'kind': 'smt', 'spec': spec, 'data': data, 'engine': engine, 'seed': 0, 'folder': str(ctx.folder),
                   'key': key, 'limit_sec': solver_sec,
                   'marker': str(ctx.folder / 'requests' / f'{key}_{engine}_started.json'), 'output': str(output),
                   'checkpoint': str(ctx.folder / 'raw' / f'{key}_{engine}_points.jsonl'),
                   'cvc5_overrides': overrides if engine == 'cvc5' else {}, 'toolchain_paths': TOOLCHAIN_PATHS,
                   'expected_versions': {'z3': ctx.P['toolchain']['z3'], 'cvc5': ctx.P['toolchain']['cvc5']}}
        inp = ctx.folder / 'requests' / f'{key}_{engine}.json.gz'
        save(inp, request, indent=None)
        record = ctx.ledger.reserve(stage='exact_' + engine, kind='smt',
                                    detail={'key': key, 'query_sha256': spec['sha256'], 'ceiling': spec['query']['ceiling'],
                                            'unseen_size': None if spec['query']['unseen'] is None else len(spec['query']['unseen']),
                                            'fixed_support_size': None if spec['query']['fixed_support'] is None else len(spec['query']['fixed_support']),
                                            'solver_limit_sec': solver_sec, 'hard_process_deadline_sec': hard_sec,
                                            'mode': mode, 'cvc5_overrides': overrides if engine == 'cvc5' else None,
                                            'address_space_gb': L['worker_address_space_gb']})
        log = (ctx.folder / 'logs' / f'{key}_{engine}.log').open('w')
        child = subprocess.Popen([sys.executable, str(DRIVER), '--stage', 'smt-child', '--request', str(inp)], cwd=REPO,
                                 stdout=log, stderr=subprocess.STDOUT, start_new_session=True,
                                 preexec_fn=limit_memory(L['worker_address_space_gb']))
        ctx.note_pid(child.pid, 'smt_' + engine, key)
        children[engine] = {'done': False, 'child': child, 'record': record, 'log': log, 'inp': inp, 'output': output,
                            'killed': False, 'kill_reason': None, 't0': time.time()}

    def finish(engine):
        c = children[engine]
        c['child'].wait(); c['log'].close()
        if c['output'].exists():
            result = load(c['output'])
        else:
            result = {'status': 'process_timeout' if c['kill_reason'] == 'hard_deadline' else (c['kill_reason'] or 'worker_error'),
                      'engine': engine, 'point': None, 'audit': None, 'proof_file': None, 'query_sha256': spec['sha256']}
        sizes = {p.name: p.stat().st_size for p in (ctx.folder / 'artifacts').glob(f'{key}_{engine}*') if p.is_file()}
        result.update(process_wall_sec=time.time() - c['t0'], hard_process_deadline_sec=hard_sec, solver_limit_sec=solver_sec,
                      killed=c['killed'], kill_reason=c['kill_reason'], returncode=c['child'].returncode,
                      native_api_started=(ctx.folder / 'requests' / f'{key}_{engine}_started.json').exists(),
                      artifact_bytes=sizes, worker_input=rel(c['inp']),
                      worker_log=rel(ctx.folder / 'logs' / f'{key}_{engine}.log'))
        save(c['output'], result, indent=None)
        c['record'].done(status=result['status'], runtime_sec=result['process_wall_sec'], native_sec=result.get('native_sec'),
                         killed=c['killed'], kill_reason=c['kill_reason'], artifact_bytes=sizes)
        c.update(done=True, result=result)
        print(now_local(), key, engine, result['status'], 'native_sec', result.get('native_sec'), 'kill', c['kill_reason'],
              flush=True)

    def kill(engine, reason):
        c = children[engine]
        c['killed'], c['kill_reason'] = True, reason
        try: os.killpg(c['child'].pid, signal.SIGKILL)
        except ProcessLookupError: pass
        finish(engine)

    def positive(r):
        return bool(r.get('point') and (r.get('audit') or {}).get('valid'))

    def wait_all():
        deadline = time.time() + hard_sec
        last_guard = 0.
        while not all(c['done'] for c in children.values()):
            for engine, c in list(children.items()):
                if not c['done'] and c['child'].poll() is not None: finish(engine)
            hit = any(c['done'] and positive(c['result']) for c in children.values())
            for engine, c in list(children.items()):
                if c['done']: continue
                if hit: kill(engine, 'cancelled_after_audited_positive')
                elif time.time() > deadline: kill(engine, 'hard_deadline')
            if time.time() - last_guard > 20:
                last_guard = time.time()
                free = ctx.disk_free_gb()
                for engine, c in list(children.items()):
                    if c['done']: continue
                    biggest = max([p.stat().st_size for p in (ctx.folder / 'artifacts').glob(f'{key}_{engine}*') if p.is_file()]
                                  + [0]) / GB
                    if biggest > L['proof_size_cap_gb']: kill(engine, 'disk_guard_proof_size')
                    elif free < L['min_free_disk_gb']: kill(engine, 'disk_guard_free_space')
                if mem_available_gb() < L['min_mem_available_gb']:
                    alive = [e for e, c in children.items() if not c['done']]
                    if alive:
                        def rss(e):
                            try: return int(Path(f'/proc/{children[e]["child"].pid}/statm').read_text().split()[1])
                            except (FileNotFoundError, ProcessLookupError): return 0
                        kill(max(alive, key=rss), 'memory_guard')
            time.sleep(1)

    try:
        if mode == 'sequential':
            launch('z3'); wait_all()
            if not positive(children['z3']['result']):
                launch('cvc5'); wait_all()
            else:
                children['cvc5'] = {'done': True, 'result': {'status': 'not_run_z3_positive', 'engine': 'cvc5', 'point': None,
                                                             'audit': None, 'proof_file': None, 'query_sha256': spec['sha256']}}
        else:
            for engine in engines: launch(engine)
            wait_all()
    except BaseException:
        for c in children.values():
            if not c.get('done'):
                try: os.killpg(c['child'].pid, signal.SIGKILL)
                except ProcessLookupError: pass
                c['record'].interrupted('parent interrupted')
        raise
    return {engine: children[engine]['result'] for engine in engines}


def ethos(ctx, second, key, limit_sec=None):
    from census_rational_smt import check_proof
    L = ctx.limits
    remaining = ctx.remaining() - 120
    if remaining < 120: return {'qualified': False, 'status': 'not_started_pilot_wall_limit'}
    limit = min(limit_sec or L['checker_sec_per_proof'], remaining)
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    resource.setrlimit(resource.RLIMIT_AS, (int(L['checker_address_space_gb'] * GB), hard))
    try:
        proof = check_proof(second, ctx.ledger, folder=ctx.folder, key=key, limit_sec=limit)
    finally:
        resource.setrlimit(resource.RLIMIT_AS, (soft, hard))
    proof['proof_bytes'] = (ctx.folder / second['proof_file']).stat().st_size
    proof['checker_limit_sec'] = limit
    return proof


ARTIFACT_SUFFIXES = ('_z3.smt2', '_cvc5.smt2', '_cvc5.raw.cpc', '_cvc5.proof.cpc')


def compress_artifacts(ctx, key):
    out = {}
    for suffix in ARTIFACT_SUFFIXES:
        p = ctx.folder / 'artifacts' / (key + suffix)
        if p.is_file(): out[p.name] = gzip_file(p)
    return out


def ensure_plain(ctx, key):
    """Resume safety: restore compressed artifacts of `key` before an Ethos check."""
    for suffix in ARTIFACT_SUFFIXES:
        p = ctx.folder / 'artifacts' / (key + suffix)
        z = p.with_name(p.name + '.gz')
        if not p.exists() and z.exists():
            with gzip.open(z, 'rb') as src, p.open('wb') as dst: shutil.copyfileobj(src, dst, 1 << 20)


def checked_point(bundle, point, q):
    """Exact Fraction audits of a solver point against every data layer of the family."""
    from census_mixed_exact import audit_point
    eps = Fraction(q['epsilon'])
    audits = {}
    for label in ('data', 'derived_data', 'original_data'):
        if label not in bundle: continue
        d = bundle[label]
        x = {v['name']: point[v['name']] for v in d['variables']}
        audits[label] = audit_point(d, x, q['counted'], eps, ceiling=q['ceiling'], unseen=q['unseen'],
                                    fixed_support=q['fixed_support'])
    if not all(a['valid'] for a in audits.values()):
        raise RuntimeError('Exact positive does not lift to every family layer: ' +
                           json.dumps({k: a['failures'][:3] for k, a in audits.items()}))
    family = audit_point(bundle['original_data'], {v['name']: point[v['name']] for v in bundle['original_data']['variables']},
                         bundle['counted'], eps)
    support = audits['data']['support']
    return {'point': point, 'support': support, 'size': len(support),
            'family_floor_audit': {'valid': family['valid'], 'support': family.get('support'),
                                   'size': len(family.get('support') or []), 'failures': family['failures'][:5]},
            'audits': {k: {'valid': a['valid'], 'rows_checked': a.get('rows_checked'), 'variables_checked': a.get('variables_checked')}
                       for k, a in audits.items()},
            'active_fluxes': {j: point[j] for j in support}}


def exact_query(ctx, bundle, key, *, counted=None, ceiling=None, unseen=None, fixed_support=None, data_label='data',
                mode='concurrent', epsilon=None, solver_sec=None, checker_sec=None, margin_sec=None):
    """One exact query (z3 + cvc5 [+ Ethos]); cached by key under <stage>/<case>/queries/."""
    from census_rational_smt import negative_qualified
    dest = ctx.folder / 'queries' / f'{key}.json.gz'
    if dest.exists(): return load(dest)
    data = bundle[data_label]
    counted = bundle['counted'] if counted is None else counted
    eps = ctx.P['floor']['epsilon_float'] if epsilon is None else epsilon
    t0 = time.time()
    spec = prepare_spec(data, counted, eps, ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)
    prep_sec = time.time() - t0
    print(now_local(), key, 'query', spec['sha256'][:16], 'ceiling', ceiling, 'unseen', None if unseen is None else len(unseen),
          'fixed', None if fixed_support is None else len(fixed_support), 'booleans', len(spec['active_names']),
          'assertions', len(spec['assertions']), flush=True)
    results = run_engines(ctx, spec, data, key, mode=mode, solver_sec=solver_sec, margin_sec=margin_sec)
    first, second = results['z3'], results['cvc5']
    proof = None
    if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
        ensure_plain(ctx, key)
        print(now_local(), key, 'both UNSAT; Ethos on', (ctx.folder / second['proof_file']).stat().st_size, 'bytes', flush=True)
        proof = ethos(ctx, second, key, limit_sec=checker_sec)
    positives = []
    q = {'counted': list(counted), 'epsilon': spec['query']['epsilon'], 'ceiling': ceiling, 'unseen': unseen,
         'fixed_support': fixed_support}
    for r in (first, second):
        if r.get('point') and (r.get('audit') or {}).get('valid'):
            w = checked_point(bundle, r['point'], q)
            w['engine'] = r['engine']
            positives.append(w)
    qualified = bool(proof and negative_qualified(first, second, proof))
    compressed = compress_artifacts(ctx, key)
    verdict = 'sat' if positives else ('qualified_unsat' if qualified else 'unresolved')
    z3_only = Z3_ONLY_LABEL if (not positives and not qualified and first.get('status') == 'unsat') else None
    strip = ('point', 'audit')
    report = {'key': key, 'stage': ctx.stage, 'case': ctx.case, 'family': bundle.get('family'), 'data_label': data_label,
              'data_sha256': data['sha256'], 'query_sha256': spec['sha256'], 'query': spec['query'],
              'cardinality_encoding': {k: v for k, v in spec.get('cardinality_encoding', {}).items() if k != 'counted_activity_bits'},
              'n_booleans': len(spec['active_names']), 'n_reals': len(spec['real_names']), 'n_assertions': len(spec['assertions']),
              'counted_size': len(counted), 'mode': mode, 'verdict': verdict, 'qualified_negative': qualified,
              'z3_unsat_label': z3_only,
              'z3': {k: v for k, v in first.items() if k not in strip}, 'cvc5': {k: v for k, v in second.items() if k not in strip},
              'proof_check': proof, 'positives': positives, 'compressed_artifacts': compressed,
              'prepare_sec': prep_sec, 'wall_sec': time.time() - t0, 'completed_local': now_local()}
    save(dest, report, indent=None)
    print(now_local(), key, 'verdict', verdict, 'z3', first['status'], 'cvc5', second['status'],
          'ethos', (proof or {}).get('status'), 'supports', [w['size'] for w in positives], flush=True)
    return report


def query_summary(r):
    return {'key': r['key'], 'verdict': r['verdict'], 'query_sha256': r['query_sha256'], 'ceiling': r['query']['ceiling'],
            'unseen_size': None if r['query']['unseen'] is None else len(r['query']['unseen']),
            'fixed_support_size': None if r['query']['fixed_support'] is None else len(r['query']['fixed_support']),
            'z3': r['z3'].get('status'), 'z3_native_sec': r['z3'].get('native_sec'), 'z3_kill': r['z3'].get('kill_reason'),
            'cvc5': r['cvc5'].get('status'), 'cvc5_native_sec': r['cvc5'].get('native_sec'), 'cvc5_kill': r['cvc5'].get('kill_reason'),
            'ethos': (r.get('proof_check') or {}).get('status'), 'ethos_wall_sec': (r.get('proof_check') or {}).get('wall_sec'),
            'proof_bytes': (r.get('proof_check') or {}).get('proof_bytes'), 'positive_sizes': [w['size'] for w in r['positives']],
            'z3_unsat_label': r.get('z3_unsat_label'), 'wall_sec': r['wall_sec']}


# ====================================================================== numerical helpers (Gurobi child)

def run_gurobi(ctx, key, request, *, limit=None):
    out = ctx.folder / 'raw' / f'{key}_gurobi.json.gz'
    if out.exists(): return load(out)
    G = ctx.limits['gurobi']
    limit = limit or G['hint_time_limit_sec']
    if ctx.remaining() < 660: raise PilotDeadline('pilot wall limit reached (numerical helper not started)')
    limit = int(min(limit, ctx.remaining() - 600))
    request = {**request, 'output': str(out), 'time_limit': limit, 'gurobi': G,
               'log_file': str(ctx.folder / 'logs' / f'{key}_gurobi.log')}
    inp = ctx.folder / 'requests' / f'{key}_gurobi.json.gz'
    save(inp, request, indent=None)
    t0 = time.time()
    hard = t0 + limit + 600
    with ctx.ledger.call(stage='gurobi_' + request['kind'], kind='numerical',
                         detail={'key': key, 'time_limit': limit, 'threads': request.get('threads', G['threads']),
                                 'presolve': 0, 'separate_os_process': True}) as record:
        with (ctx.folder / 'logs' / f'{key}_gurobi_child.log').open('w') as log:
            child = subprocess.Popen([sys.executable, str(DRIVER), '--stage', 'gurobi-child', '--request', str(inp)],
                                     cwd=REPO, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
            ctx.note_pid(child.pid, 'gurobi_' + request['kind'], key)
            killed = False
            while child.poll() is None:
                if time.time() > hard:
                    os.killpg(child.pid, signal.SIGKILL); child.wait(); killed = True; break
                time.sleep(1)
        result = load(out) if out.exists() else {'status': 'process_killed' if killed else 'child_error'}
        result.update(process_wall_sec=time.time() - t0, killed=killed, returncode=child.returncode,
                      label='NUMERICAL (Gurobi, Presolve 0); never a certificate')
        record.done(status=result['status'], runtime_sec=result.get('runtime_sec'), killed=killed)
    save(out, result, indent=None)
    print(now_local(), key, 'gurobi', request['kind'], result['status'], 'runtime', result.get('runtime_sec'), flush=True)
    return result


def _gp_params(model, G, request, mip):
    p = model.Params
    p.OutputFlag = 0
    p.Presolve = G['presolve']
    p.NumericFocus = G['numeric_focus']
    p.FeasibilityTol = G['feasibility_tol']
    p.OptimalityTol = G['optimality_tol']
    p.Seed = G['seed']
    p.Threads = request.get('threads', G['threads'])
    p.TimeLimit = request['time_limit']
    p.LogFile = request['log_file']
    if mip:
        p.IntegralityFocus = G['integrality_focus']
        p.IntFeasTol = G['int_feas_tol']
        p.MIPGap = G['mip_gap']
        p.MIPGapAbs = 0.0
    if p.Presolve != 0: raise RuntimeError('Presolve must be 0')


def _gp_build(gp, env, data):
    from gurobipy import GRB
    m = gp.Model(env=env)
    x = {}
    for i, v in enumerate(data['variables']):
        x[v['name']] = m.addVar(lb=-GRB.INFINITY if v['lb'] is None else v['lb'],
                                ub=GRB.INFINITY if v['ub'] is None else v['ub'], name=f'x{i}')
    rows = []
    for r in data['constraints']:
        expr = gp.LinExpr([(c, x[j]) for j, c in r['expression'].items() if c])
        if r['lb'] is not None and r['lb'] == r['ub']:
            rows.append((m.addLConstr(expr, GRB.EQUAL, r['lb']), {'name': r['name'], 'sense': '=', 'rhs': r['lb'], 'expression': r['expression']}))
        else:
            if r['lb'] is not None:
                rows.append((m.addLConstr(expr, GRB.GREATER_EQUAL, r['lb']), {'name': r['name'] + '_lb', 'sense': '>', 'rhs': r['lb'], 'expression': r['expression']}))
            if r['ub'] is not None:
                rows.append((m.addLConstr(expr, GRB.LESS_EQUAL, r['ub']), {'name': r['name'] + '_ub', 'sense': '<', 'rhs': r['ub'], 'expression': r['expression']}))
    m.update()
    return m, x, rows


def _activity(gp, m, x, counted, eps, formulation):
    from gurobipy import GRB
    z = {}
    for j in counted:
        v = x[j]
        lb, ub = v.LB, v.UB
        if lb == 0.0 and ub == 0.0: continue
        f = m.addVar(vtype=GRB.BINARY) if ub > 0 else None
        b = m.addVar(vtype=GRB.BINARY) if lb < 0 else None
        if formulation == 'linear':
            fe = f if f is not None else 0.0
            be = b if b is not None else 0.0
            m.addLConstr(v - eps * fe - (lb * be if b is not None else 0.0), GRB.GREATER_EQUAL, 0.0)
            m.addLConstr(v - (ub * fe if f is not None else 0.0) + eps * be, GRB.LESS_EQUAL, 0.0)
            if f is not None and b is not None: m.addLConstr(f + b, GRB.LESS_EQUAL, 1.0)
            z[j] = gp.LinExpr([(1.0, t) for t in (f, b) if t is not None])
        else:
            zz = m.addVar(vtype=GRB.BINARY)
            m.addLConstr(zz - gp.quicksum(t for t in (f, b) if t is not None), GRB.EQUAL, 0.0)
            if f is not None: m.addGenConstrIndicator(f, True, v >= eps)
            if b is not None: m.addGenConstrIndicator(b, True, v <= -eps)
            m.addGenConstrIndicator(zz, False, v == 0.0)
            z[j] = gp.LinExpr([(1.0, zz)])
    return z


def gurobi_child(request_path):
    import gurobipy as gp
    from gurobipy import GRB
    req = load(request_path)
    G = req['gurobi']
    data = req['data']
    status_name = {GRB.OPTIMAL: 'optimal', GRB.INFEASIBLE: 'infeasible', GRB.TIME_LIMIT: 'time_limit',
                   GRB.INF_OR_UNBD: 'inf_or_unbd', GRB.UNBOUNDED: 'unbounded', GRB.SUBOPTIMAL: 'suboptimal',
                   GRB.NUMERIC: 'numeric'}
    t0 = time.perf_counter()
    result = {'kind': req['kind'], 'gurobi_version': '.'.join(map(str, gp.gurobi.version()))}
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.start()
        m, x, rows = _gp_build(gp, env, data)
        kind = req['kind']
        if kind == 'fva':
            _gp_params(m, G, req, False)
            m.Params.Method = 1
            tol = req['tol']
            m.setObjective(0.0)
            m.optimize()
            result['initial_status'] = status_name.get(m.Status, str(m.Status))
            if m.Status != GRB.OPTIMAL:
                result.update(status='task_lp_' + result['initial_status'], zeros=None)
            else:
                seen, ranges, n_lp = set(), {}, 1
                def harvest():
                    for j, v in x.items():
                        if abs(v.X) > tol: seen.add(j)
                harvest()
                deadline = time.time() + req['time_limit']
                complete = True
                for j, v in x.items():
                    if v.LB == 0.0 and v.UB == 0.0: ranges[j] = [0.0, 0.0]; continue
                    if j in seen: continue
                    if time.time() > deadline: complete = False; break
                    lo = hi = 0.0
                    for sense in (GRB.MAXIMIZE, GRB.MINIMIZE):
                        if (sense == GRB.MAXIMIZE and v.UB <= 0) or (sense == GRB.MINIMIZE and v.LB >= 0): continue
                        m.setObjective(v, sense); m.optimize(); n_lp += 1
                        if m.Status != GRB.OPTIMAL:
                            complete = False; hi = lo = float('nan'); break
                        if sense == GRB.MAXIMIZE: hi = m.ObjVal
                        else: lo = m.ObjVal
                        if abs(m.ObjVal) > tol: harvest(); break
                    if j not in seen: ranges[j] = [lo, hi]
                zeros = sorted(j for j, (lo, hi) in ranges.items() if abs(lo) <= tol and abs(hi) <= tol and j not in seen)
                result.update(status='complete' if complete else 'incomplete', zeros=zeros, n_lp=n_lp, tol=tol,
                              n_seen_nonzero=len(seen))
        elif kind in ('milp', 'comparator'):
            _gp_params(m, G, req, True)
            z = _activity(gp, m, x, req['counted'], req['epsilon'], req.get('formulation', 'linear'))
            if req.get('fixed_support') is not None:
                for j in z:
                    if j not in set(req['fixed_support']): m.addLConstr(z[j], GRB.EQUAL, 0.0)
            if req.get('ceiling') is not None:
                m.addLConstr(gp.quicksum(z.values()), GRB.LESS_EQUAL, req['ceiling'])
            unseen = [j for j in (req.get('unseen') or []) if j in z]
            if req.get('unseen') is not None:
                m.addLConstr(gp.quicksum(z[j] for j in unseen), GRB.GREATER_EQUAL, 1.0)
            obj = req.get('objective', 'feasibility')
            if obj == 'min_support': m.setObjective(gp.quicksum(z.values()), GRB.MINIMIZE)
            elif obj == 'max_unseen': m.setObjective(gp.quicksum(z[j] for j in unseen), GRB.MAXIMIZE)
            else: m.setObjective(0.0)
            m.Params.DualReductions = 0
            m.optimize()
            st = status_name.get(m.Status, str(m.Status))
            result.update(status=st, runtime_sec=m.Runtime, node_count=m.NodeCount, sol_count=m.SolCount,
                          n_binary=m.NumBinVars, n_general=m.NumGenConstrs,
                          formulation=req.get('formulation', 'linear'), objective_kind=obj)
            try: result['best_bound'] = float(m.ObjBound)
            except (AttributeError, gp.GurobiError): result['best_bound'] = None
            if m.SolCount:
                result['objective'] = m.ObjVal
                support = sorted(j for j, e in z.items() if e.getValue() > 0.5)
                flux = {j: x[j].X for j in support}
                inactive = max((abs(x[j].X) for j in z if j not in set(support)), default=0.0)
                active = min((abs(x[j].X) for j in support), default=None)
                result.update(support=support, size=len(support), flux=flux,
                              float_audit={'max_abs_inactive_counted_flux': inactive, 'min_abs_active_counted_flux': active})
        elif kind == 'pfba':
            _gp_params(m, G, req, False)
            m.Params.Method = 1
            m.Params.Threads = 1
            task = x[req['task']]
            task.LB = task.UB = req['requirement']
            t = {}
            for j, v in x.items():
                if j == req['task']: continue
                tj = m.addVar(lb=0.0)
                m.addLConstr(tj - v, GRB.GREATER_EQUAL, 0.0); m.addLConstr(tj + v, GRB.GREATER_EQUAL, 0.0)
                t[j] = tj
            m.setObjective(gp.quicksum(t.values()), GRB.MINIMIZE)
            m.optimize()
            st = status_name.get(m.Status, str(m.Status))
            result.update(status=st, runtime_sec=m.Runtime)
            if m.Status == GRB.OPTIMAL:
                result.update(objective=m.ObjVal, flux={j: v.X for j, v in x.items() if abs(v.X) > 0.0})
        elif kind == 'pfba_growth':
            _gp_params(m, G, req, False)
            obj = x[req['objective']]
            m.setObjective(obj, GRB.MAXIMIZE)
            m.optimize()
            st = status_name.get(m.Status, str(m.Status))
            result.update(status=st, runtime_sec=m.Runtime)
            if m.Status == GRB.OPTIMAL:
                mu = m.ObjVal
                result['mu'] = mu
                if mu > 0:
                    obj.LB = mu * (1 - 1e-9)
                    terms = []
                    for j in req['internal']:
                        v = x[j]
                        if v.LB >= 0: terms.append(v)
                        elif v.UB <= 0: terms.append(-v)
                        else:
                            a = m.addVar(lb=0.0)
                            m.addLConstr(a - v, GRB.GREATER_EQUAL, 0.0); m.addLConstr(a + v, GRB.GREATER_EQUAL, 0.0)
                            terms.append(a)
                    m.setObjective(gp.quicksum(terms), GRB.MINIMIZE)
                    m.optimize()
                    result['pfba_status'] = status_name.get(m.Status, str(m.Status))
                    if m.Status == GRB.OPTIMAL:
                        result.update(pfba_total_internal_abs_flux=m.ObjVal, pfba_objective_value=obj.X,
                                      point_nonzero={j: v.X for j, v in x.items() if v.X != 0.0})
        elif kind == 'lp_max':
            _gp_params(m, G, req, False)
            m.setObjective(x[req['objective']], GRB.MAXIMIZE)
            m.optimize()
            st = status_name.get(m.Status, str(m.Status))
            result.update(status=st, runtime_sec=m.Runtime)
            if m.Status == GRB.OPTIMAL: result.update(objective=m.ObjVal)
        elif kind == 'farkas':
            _gp_params(m, G, req, False)
            m.Params.InfUnbdInfo = 1
            m.Params.DualReductions = 0
            m.setObjective(0.0)
            m.optimize()
            st = status_name.get(m.Status, str(m.Status))
            result.update(status=st, runtime_sec=m.Runtime)
            if m.Status == GRB.INFEASIBLE:
                try:
                    result['multipliers'] = [c.FarkasDual for c, _ in rows]
                    result['rows'] = [r for _, r in rows]
                    result['farkas_proof'] = m.FarkasProof
                except (AttributeError, gp.GurobiError) as exc:
                    result['farkas_error'] = str(exc)
        else:
            raise ValueError(kind)
        m.dispose()
    result['wall_sec'] = time.perf_counter() - t0
    save(req['output'], result, indent=None)


def verify_farkas_exact(data, rows, multipliers):
    """Exact check of Gurobi Farkas multipliers against the family rows and bounds (both signs tried)."""
    from census_linear_certificate import verify_farkas
    variables = [{'name': v['name'], 'lb': v['lb'], 'ub': v['ub'], 'type': 'C'} for v in data['variables']]
    expected = []
    for r in data['constraints']:
        if r['lb'] is not None and r['lb'] == r['ub']: expected.append((r['name'], '='))
        else:
            if r['lb'] is not None: expected.append((r['name'] + '_lb', '>'))
            if r['ub'] is not None: expected.append((r['name'] + '_ub', '<'))
    if [(r['name'], r['sense']) for r in rows] != expected: raise RuntimeError('Farkas rows do not match the family rows')
    for r, (name, _) in zip(rows, expected):
        base = r['name'][:-3] if r['name'].endswith(('_lb', '_ub')) else r['name']
        orig = next(c for c in data['constraints'] if c['name'] == base)
        if r['expression'] != orig['expression']: raise RuntimeError('Farkas row coefficients differ: ' + r['name'])
    attempts = {}
    for sign in (1, -1):
        attempts[str(sign)] = verify_farkas(rows, variables, [sign * float(v) for v in multipliers])
        if attempts[str(sign)]['valid']: return {'valid': True, 'sign': sign, **attempts[str(sign)]}
    return {'valid': False, 'attempts': attempts}


# ====================================================================== families

def built_path(case_id, family):
    stage = 'counterfactual' if family.endswith('+counterfactual') else 'build'
    return OUT / stage / case_id / f'{family}.json.gz'


def family_path(case_id, family, source='auto'):
    built = built_path(case_id, family)
    certified = OUT / 'certify-elimination' / case_id / f'{family}.json.gz'
    if source == 'build': return built
    if source == 'certified': return certified
    return certified if certified.exists() else built


def load_family(case_id, family, source='auto', path=None):
    path = Path(path) if path else family_path(case_id, family, source)
    if not path.exists(): raise SystemExit(f'Family {case_id}/{family} not built ({rel(path)}); run the build stage')
    b = load(path)
    b['_path'] = rel(path)
    b['_file_sha256'] = sha(path)
    return b


def possible_set(bundle, label='data'):
    counted = set(bundle['counted'])
    return sorted(v['name'] for v in bundle[label]['variables']
                  if v['name'] in counted and (v['lb'], v['ub']) != (0.0, 0.0))


def build_family(ctx, case_id, family, *, fva=True, dest=None):
    from census_zero_elimination import derive
    P = ctx.P
    dest = Path(dest) if dest else built_path(case_id, family)
    if dest.exists(): return load(dest)
    genotype, corrections, cf = parse_family(P, case_id, family)
    extra = []
    if cf:
        cfd = load(OUT / 'counterfactual' / case_id / 'counterfactual_definition.json')
        extra = cfd['blocked']
    t0 = time.time()
    original = native_family(P, case_id, genotype, corrections, extra_zero=extra)
    derived, certificate = derive(original)
    counted = P['organisms'][P['cases'][case_id]['organism']]['counted_set']
    bundle = {'phase': PHASE, 'protocol_sha256': P['_sha256'], 'context': f'{case_id}:{family}', 'case': case_id,
              'family': family, 'genotype': genotype, 'corrections': corrections, 'counterfactual_blocked': extra,
              'task': P['cases'][case_id]['task'], 'counted': counted, 'original_data': original,
              'derived_data': derived, 'data': derived, 'data_source': 'build (exact zero elimination only)',
              'zero_certificate': certificate}
    bundle['possible'] = possible_set(bundle)
    fixed_native = sorted(v['name'] for v in original['variables'] if v['name'] in set(counted) and v['lb'] == v['ub'] == 0.0)
    report = {'counted_size': len(counted), 'possible_after_exact_elimination': len(bundle['possible']),
              'counted_fixed_by_native_bounds': len(fixed_native),
              'counted_fixed_by_homogeneous_rows': len(set(s['variable'] for s in certificate['steps']) & set(counted)),
              'exact_elimination_steps': len(certificate['steps']), 'build_sec': time.time() - t0}
    if fva:
        r = run_gurobi(ctx, f'fva_{family}', {'kind': 'fva', 'data': derived, 'tol': 1e-9},
                       limit=P['limits']['gurobi']['fva_time_limit_sec'])
        zeros = r.get('zeros')
        report['fva_hint'] = {'status': r['status'], 'runtime_wall_sec': r.get('wall_sec'), 'n_lp': r.get('n_lp'),
                              'label': 'NUMERICAL, UNCERTIFIED (protocol sec. 9.1)'}
        if zeros is not None:
            possible = set(bundle['possible'])
            report['fva_hint'].update(n_zero_all=len(zeros), n_zero_counted_possible=len(possible & set(zeros)),
                                      n_zero_uncounted=len(set(zeros) - set(counted)),
                                      possible_if_certified=len(possible - set(zeros)))
            bundle['fva_hint'] = {'zeros': zeros, 'status': r['status'], 'tol': 1e-9,
                                  'counted_candidates': sorted(possible & set(zeros))}
        else:
            bundle['fva_hint'] = {'zeros': None, 'status': r['status']}
    bundle['build_report'] = report
    save(dest, bundle)
    print(now_local(), 'built', case_id, family, json.dumps(report), flush=True)
    return bundle


# ====================================================================== stages

def default_families(P, case_id, include_optional=False):
    fams = ['mutant', 'wildtype']
    for c in corrections_of(P, case_id, include_optional):
        fams += [family_name('mutant', [c]), family_name('wildtype', [c])]
    return fams


def stage_build(ctx, families):
    out = {}
    for fam in families:
        b = build_family(ctx, ctx.case, fam)
        out[fam] = b['build_report']
    save(ctx.folder / 'build_report.json', {'case': ctx.case, 'families': out, 'protocol_sha256': ctx.P['_sha256'],
                                            'amendment_a1_sha256': ctx.P.get('_amendment_a1_sha256'),
                                            'driver_sha256': sha(DRIVER), 'completed_local': now_local()})


def stage_certify(ctx, families):
    from census_zero_elimination import derive
    summary = {}
    for fam in families:
        dest = ctx.folder / f'{fam}.json.gz'
        record = ctx.folder / f'{fam}_certification.json'
        if record.exists(): summary[fam] = load(record); continue
        b = load_family(ctx.case, fam, 'build')
        hint = b.get('fva_hint') or {}
        if not hint.get('zeros'):
            res = {'family': fam, 'outcome': 'nothing_to_certify', 'reason': hint.get('status')}
            save(record, res); summary[fam] = res; continue
        candidates = list(hint['counted_candidates'])
        attempts = []
        outcome = 'not_certified'
        for attempt in range(3):
            if not candidates: outcome = 'nothing_to_certify'; break
            key = f'elim_{fam}_attempt{attempt}'
            r = exact_query(ctx, b, key, counted=candidates, unseen=candidates, data_label='derived_data')
            attempts.append(query_summary(r) | {'candidates': len(candidates)})
            if r['qualified_negative']: outcome = 'certified'; break
            if r['positives']:
                used = set().union(*(set(w['support']) for w in r['positives']))
                candidates = [j for j in candidates if j not in used]
                attempts[-1]['removed_from_candidates'] = sorted(used)
                continue
            break
        res = {'family': fam, 'outcome': outcome, 'attempts': attempts,
               'uncounted_fva_zeros_kept': len(set(hint['zeros']) - set(b['counted'])),
               'label': 'certified by one residual refutation (protocol sec. 9.1)' if outcome == 'certified' else
                        'not certified: every FVA zero kept in the family'}
        if outcome == 'certified':
            fixed = set_bounds(b['derived_data'], {j: [0.0, 0.0] for j in candidates})
            certified, cert2 = derive(fixed)
            nb = dict(b)
            nb.pop('_path', None); nb.pop('_file_sha256', None)
            nb.update(data=certified, data_source='certify-elimination (exact zero elimination + certified FVA zeros)',
                      certified_elimination={'zeros': candidates, 'query_key': attempts[-1]['key'],
                                             'query_sha256': attempts[-1]['query_sha256'],
                                             'refuted_on': 'derived_data', 'second_zero_certificate': cert2,
                                             'fixed_input_sha256': fixed['sha256']})
            nb['possible'] = possible_set(nb)
            save(dest, nb)
            res.update(certified_zeros=len(candidates), possible_after=len(nb['possible']))
        save(record, res)
        summary[fam] = res
        print(now_local(), 'certify-elimination', ctx.case, fam, outcome, flush=True)
    report_path = ctx.folder / 'certify_report.json'
    merged = load(report_path)['families'] if report_path.exists() else {}
    merged.update(summary)
    save(report_path, {'case': ctx.case, 'families': merged, 'driver_sha256': sha(DRIVER), 'completed_local': now_local()})


def hint_and_exactify(ctx, b, key, *, ceiling=None, unseen=None, objective='min_support', budget_label=''):
    G = ctx.limits['gurobi']
    h = run_gurobi(ctx, key + '_hint', {'kind': 'milp', 'data': b['data'], 'counted': b['counted'],
                                         'epsilon': ctx.P['floor']['epsilon_float'], 'formulation': 'linear',
                                         'objective': objective, 'ceiling': ceiling, 'unseen': unseen},
                   limit=G['hint_time_limit_sec'])
    if not h.get('support'): return h, None
    S = h['support']
    new = sorted(set(S) & set(unseen)) if unseen is not None else None
    if unseen is not None and not new: return h, None
    # support inside S (fixed_support) already implies |support| <= |S|; no counter is needed
    r = exact_query(ctx, b, key + '_exactify', ceiling=None, unseen=new, fixed_support=S)
    return h, r


def stage_minimum(ctx):
    dest = ctx.folder / 'minimum.json'
    if dest.exists(): print('done already', rel(dest)); return
    b = load_family(ctx.case, 'mutant')
    witnesses, records = [], []
    h, r = hint_and_exactify(ctx, b, 'min_hint0')
    hint = {k: h.get(k) for k in ('status', 'objective', 'best_bound', 'size', 'runtime_sec', 'support')}
    if r: records.append(query_summary(r)); witnesses += r['positives']
    if not witnesses:
        r = exact_query(ctx, b, 'min_fallback_C64', ceiling=64)
        records.append(query_summary(r)); witnesses += r['positives']
    k = min((w['size'] for w in witnesses), default=None)
    lower, decisive = 0, None
    for rnd in range(8):
        if k is None or k == 0: break
        r = exact_query(ctx, b, f'min_refute_C{k - 1}', ceiling=k - 1)
        records.append(query_summary(r))
        if r['positives']:
            witnesses += r['positives']; k = min(w['size'] for w in witnesses); continue
        if r['qualified_negative']: lower, decisive = k, r['key']
        break
    witnesses.sort(key=lambda w: (w['size'], w['support']))
    out = {'case': ctx.case, 'family': 'mutant', 'family_file': b['_path'], 'family_file_sha256': b['_file_sha256'],
           'data_source': b['data_source'], 'data_sha256': b['data']['sha256'], 'numerical_hint': hint,
           'k_star_upper_exact_witness': k, 'k_star_lower_qualified': lower or None,
           'k_star_exact': k if (decisive and lower == k) else None, 'decisive_negative_query': decisive,
           'budgets': [k, k + 1, k + 2] if (decisive and lower == k) else None, 'queries': records,
           'witnesses': witnesses, 'driver_sha256': sha(DRIVER), 'protocol_sha256': ctx.P['_sha256'],
           'completed_local': now_local()}
    save(dest, out)
    print(now_local(), 'minimum', ctx.case, 'k* =', out['k_star_exact'], 'interval', lower, k, flush=True)


def budgets_for(case_id, P=None):
    """Frozen relative budgets when k* is qualified; A2 item 1 absolute budgets U, U+1, U+2 otherwise."""
    path = OUT / 'minimum' / case_id / 'minimum.json'
    if not path.exists(): return None
    m = load(path)
    retry = OUT / 'minimum-retry' / case_id / 'minimum_retry.json'
    k_exact = m['k_star_exact']
    if k_exact is None and retry.exists(): k_exact = load(retry).get('k_star_exact')
    if k_exact is not None:
        return {'budgets': [k_exact, k_exact + 1, k_exact + 2], 'kind': 'relative to the qualified k* (frozen rule)',
                'k_star': k_exact, 'k_star_bracket': [k_exact, k_exact]}
    U = m['k_star_upper_exact_witness']
    if U is None: return None
    if P is not None and not P.get('a2'): raise SystemExit('k* is not exact and amendment A2 is not loaded')
    return {'budgets': [U, U + 1, U + 2], 'kind': 'absolute (amendment A2 item 1): U = exact-witness upper bound',
            'k_star': None, 'k_star_bracket': [m['k_star_lower_qualified'], U]}


def union_closure(ctx, b, C, seeds, *, hints=True, mode='concurrent', key_prefix='union', max_queries=None,
                  epsilon=None, counted=None):
    """Exact union A(C) of the family; seeds are exact points (re-audited at C)."""
    max_queries = max_queries or ctx.limits['max_discovery_queries_per_union']
    q = {'counted': b['counted'] if counted is None else counted,
         'epsilon': str(Fraction.from_float(epsilon if epsilon is not None else ctx.P['floor']['epsilon_float'])),
         'ceiling': C, 'unseen': None, 'fixed_support': None}
    witnesses, known = [], set()
    for point in seeds:
        try: w = checked_point(b, point, q)
        except (RuntimeError, KeyError): continue
        if not set(w['support']) <= known: witnesses.append(w); known |= set(w['support'])
    possible = set(possible_set(b))
    queries, decisive, n_exact, hint_ok = [], None, 0, hints
    while n_exact < max_queries:
        unseen = sorted(possible - known)
        if not unseen: break
        idx = len(queries)
        found = []
        if hint_ok:
            h, r = hint_and_exactify(ctx, b, f'{key_prefix}_C{C}_{idx}', ceiling=C, unseen=unseen, objective='max_unseen')
            entry = {'index': idx, 'kind': 'hint', 'unseen_size': len(unseen), 'hint_status': h.get('status'),
                     'hint_size': h.get('size')}
            if r is not None:
                n_exact += 1
                entry['exactify'] = query_summary(r)
                found = [w for w in r['positives'] if set(w['support']) & set(unseen) and w['size'] <= C]
            if not found: hint_ok = False
            queries.append(entry)
        if not found:
            r = exact_query(ctx, b, f'{key_prefix}_C{C}_residual_{idx}', ceiling=C, unseen=unseen, mode=mode,
                            epsilon=epsilon, counted=counted)
            n_exact += 1
            queries.append({'index': idx, 'kind': 'residual', **query_summary(r)})
            found = r['positives']
            if r['qualified_negative']: decisive = r['key']; break
            if not found: break
        extended = False
        for w in found:  # z3 and cvc5 may both return a point; keep each one that adds a participant
            if set(w['support']) - known:
                witnesses.append(w); known |= set(w['support']); extended = True
        if not extended: raise RuntimeError('Residual positive does not extend the union')
    closed = decisive is not None or known == possible
    return {'ceiling': C, 'a_minus': sorted(known), 'a_plus_size': len(known) if closed else len(possible),
            'union_closed': closed, 'decisive_negative_query': decisive,
            'closure_label': 'exact (z3 + cvc5 UNSAT, Ethos-checked)' if decisive else
                             ('exact (every possible reaction witnessed)' if closed else 'open (unresolved)'),
            'exact_discovery_queries': n_exact, 'queries': queries, 'witnesses': witnesses,
            'possible_size': len(possible)}


def stage_union(ctx, binfo):
    if binfo is None: raise SystemExit('No minimum.json: the union budgets cannot be formed')
    budgets = binfo['budgets']
    b = load_family(ctx.case, 'mutant')
    m = load(OUT / 'minimum' / ctx.case / 'minimum.json')
    seeds = [w['point'] for w in m['witnesses']]
    results = {}
    for C in sorted(budgets):
        dest = ctx.folder / f'union_C{C}.json.gz'
        if dest.exists():
            r = load(dest)
        else:
            r = union_closure(ctx, b, C, seeds)
            r.update(case=ctx.case, family='mutant', family_file=b['_path'], family_file_sha256=b['_file_sha256'],
                     data_sha256=b['data']['sha256'], driver_sha256=sha(DRIVER), completed_local=now_local(),
                     budget_kind=binfo['kind'], k_star_bracket=binfo['k_star_bracket'],
                     bracket={'a_minus_size': len(r['a_minus']), 'a_plus_size': r['a_plus_size'],
                              'label': 'closed' if r['union_closed'] else 'unclosed: A-(C) <= A(C) <= possible set'})
            save(dest, r)
        seeds += [w['point'] for w in r['witnesses']]
        results[C] = {k: v for k, v in r.items() if k not in ('witnesses', 'queries')}
        print(now_local(), 'union', ctx.case, 'C', C, 'size', len(r['a_minus']), 'closed', r['union_closed'], flush=True)
    save(ctx.folder / 'union_report.json', {'case': ctx.case, 'budgets': budgets, 'budget_kind': binfo['kind'],
                                            'k_star_bracket': binfo['k_star_bracket'], 'unions': results,
                                            'completed_local': now_local()})


def certify_family_ladder(ctx, fam, binfo):
    """Corrected / counterfactual mutant family (protocol sec. 5.4, 9.3; amendment A2 item 2).

    Independent of k*: exact Farkas certificate and no-budget task refutation, then an exact residual-witness
    search without budget; only then per-budget refutations at the budgets of A2 item 1 (if available).
    """
    dest = ctx.folder / f'{fam}_ladder.json'
    if dest.exists(): return load(dest)
    b = load_family(ctx.case, fam)
    budgets = binfo['budgets'] if binfo else None
    out = {'case': ctx.case, 'family': fam, 'family_file': b['_path'], 'family_file_sha256': b['_file_sha256'],
           'data_source': b['data_source'], 'budgets': budgets, 'budget_kind': binfo and binfo['kind'],
           'k_star_bracket': binfo and binfo['k_star_bracket'], 'per_C': {}, 'amendment': 'A2 item 2'}
    # 1. exact Farkas certificate on the native rows (cheap; protocol sec. 9.3 "either one")
    f = run_gurobi(ctx, f'{fam}_farkas', {'kind': 'farkas', 'data': b['original_data']})
    cert = None
    if f.get('multipliers') is not None:
        cert = verify_farkas_exact(b['original_data'], f['rows'], f['multipliers'])
        save(ctx.folder / 'raw' / f'{fam}_farkas_certificate.json.gz', {'multipliers': f['multipliers'], 'check': cert})
    out['farkas'] = {'gurobi_status': f['status'], 'exact_check': cert,
                     'label': 'exact rational Farkas certificate on the native family rows (Gurobi multipliers checked '
                              'with Fraction arithmetic)'}
    farkas_ok = bool(cert and cert.get('valid'))
    # 2. checked no-budget task refutation (pure exact LRA, no floor)
    base = exact_query(ctx, b, f'{fam}_base_task_nobudget', counted=[], data_label='derived_data')
    out['base_task'] = query_summary(base)
    if base['qualified_negative'] or farkas_ok:
        out['outcome'] = 'task_infeasible_at_every_budget'
        out['certificates'] = [c for c, ok in [('checked no-budget task refutation (z3 + cvc5 + Ethos)', base['qualified_negative']),
                                               ('exact rational Farkas certificate', farkas_ok)] if ok]
        out['meaning'] = 'the correction removes every network of any size (protocol sec. 9.3; A2 item 2)'
        for C in budgets or []: out['per_C'][str(C)] = {'verdict': 'qualified_unsat', 'implied_by': 'no-budget certificate'}
    else:
        # 3. exact residual-witness search without budget
        witnesses = []
        h, r = hint_and_exactify(ctx, b, f'{fam}_residual')
        out['residual_hint'] = {k: h.get(k) for k in ('status', 'objective', 'best_bound', 'size', 'runtime_sec')}
        if r is not None:
            out['residual_exactify'] = query_summary(r); witnesses += r['positives']
        if not witnesses:
            r = exact_query(ctx, b, f'{fam}_residual_witness_nobudget')
            out['residual_nobudget'] = query_summary(r); witnesses += r['positives']
            if r['qualified_negative']:
                out['outcome'] = 'no_network_at_any_size_under_the_floor'
                out['meaning'] = 'qualified refutation of the floor-semantics task without budget'
        if witnesses:
            out['residual_witnesses'] = witnesses
            out['residual_witness_size'] = min(w['size'] for w in witnesses)
        # 4. per-budget refutations at the A2 item-1 budgets
        if 'outcome' not in out and budgets:
            sizes = [w['size'] for w in witnesses]
            empty_from = None
            for C in sorted(budgets, reverse=True):
                if empty_from is not None:
                    out['per_C'][str(C)] = {'verdict': 'qualified_unsat', 'implied_by': empty_from}; continue
                if any(z <= C for z in sizes):
                    out['per_C'][str(C)] = {'verdict': 'sat', 'implied_by': 'exact residual witness of size ' + str(min(sizes))}; continue
                r = exact_query(ctx, b, f'{fam}_C{C}', ceiling=C)
                out['per_C'][str(C)] = query_summary(r)
                if r['positives']:
                    sizes += [w['size'] for w in r['positives']]
                    out.setdefault('residual_witnesses', []).extend(r['positives'])
                    out['residual_witness_size'] = min(sizes)
                elif r['qualified_negative']:
                    empty_from = r['key']
        if 'outcome' not in out:
            verdicts = [v['verdict'] for v in out['per_C'].values()]
            s_min = out.get('residual_witness_size')
            if verdicts and any(v == 'sat' for v in verdicts):
                out['outcome'] = 'residual_bypass_within_budget'
            elif verdicts and all(v == 'qualified_unsat' for v in verdicts):
                out['outcome'] = 'no_network_at_declared_budgets' + ('' if s_min is None else '; residual witness beyond them')
            elif not budgets:
                out['outcome'] = 'residual_witness_found_budgets_unavailable' if s_min is not None else 'unresolved'
            else:
                out['outcome'] = 'unresolved_at_some_budget' + ('' if s_min is None else '; residual witness of size %d' % s_min)
    out['driver_sha256'] = sha(DRIVER)
    out['completed_local'] = now_local()
    save(dest, out)
    print(now_local(), ctx.stage, ctx.case, fam, out['outcome'], flush=True)
    return out


def stage_corrected(ctx, corrections, binfo):
    for c in corrections:
        certify_family_ladder(ctx, family_name('mutant', [c]), binfo)


def stage_counterfactual(ctx, binfo, define_only=False):
    P = ctx.P
    case = P['cases'][ctx.case]
    defn_path = ctx.folder / 'counterfactual_definition.json'
    if not defn_path.exists():
        rule = P['stage_rules']['counterfactual']
        tau = rule['tau']
        req = case['task']
        res = {}
        for genotype in ('mutant', 'wildtype'):
            data = native_family(P, ctx.case, genotype)
            res[genotype] = run_gurobi(ctx, f'pfba_{genotype}', {'kind': 'pfba', 'data': data, 'task': req['id'],
                                                                  'requirement': req['bounds'][0], 'threads': 1})
            if res[genotype]['status'] != 'optimal': raise SystemExit(f'pFBA {genotype} not optimal: {res[genotype]["status"]}')
        counted = set(P['organisms'][case['organism']]['counted_set'])
        mut = {j: v for j, v in res['mutant']['flux'].items() if abs(v) > tau and j in counted}
        wt = {j for j, v in res['wildtype']['flux'].items() if abs(v) > tau}
        B = sorted(set(mut) - wt)
        rule_used = 'bypass-specific (mutant pFBA support minus wild-type pFBA support)'
        if not B:
            data = native_family(P, ctx.case, 'mutant')
            consumed = {m for m, c in req['stoichiometry'].items() if c < 0}
            rows = {r['name'][len('stoich_'):]: r for r in data['constraints']}
            B = sorted(j for j, v in mut.items() if any(rows[m]['expression'].get(j, 0.0) * v > 0 for m in consumed))
            rule_used = 'fallback: counted net producers of a task-consumed metabolite in the mutant pFBA'
        defn = {'case': ctx.case, 'blocked': B, 'rule_used': rule_used, 'tau': tau,
                'mutant_pfba_counted_support': sorted(mut), 'wildtype_pfba_support_size': len(wt),
                'pfba_objectives': {g: res[g].get('objective') for g in res},
                'label': 'NUMERICAL definition of the declared counterfactual (FBA tracing); the family is then exact',
                'gurobi_version': res['mutant'].get('gurobi_version'), 'completed_local': now_local()}
        save(defn_path, defn)
        print(now_local(), 'counterfactual', ctx.case, 'blocked', B, rule_used, flush=True)
    fam = family_name('mutant', counterfactual=True)
    build_family(ctx, ctx.case, fam)
    if define_only:
        print('counterfactual family defined and built; certify-elimination --family', fam, 'may run before the ladder')
        return
    certify_family_ladder(ctx, fam, binfo)


def growth_signfixed(ctx, fam, growth, objective):
    """A2 item 3: exact growth witness by sign-pattern restricted search, audited against the unrestricted problem."""
    a2 = ctx.P['a2']['item3_wildtype_growth']
    tol = a2['sign_tol']
    internal = [v['name'] for v in growth['variables']
                if not v['name'].startswith(('EX_', 'DM_', 'sink_', 'SK_')) and 'biomass' not in v['name'].lower()]
    g = run_gurobi(ctx, f'{fam}_growth_pfba', {'kind': 'pfba_growth', 'data': growth, 'objective': objective,
                                               'internal': internal})
    res = {'numerical': {'status': g['status'], 'mu': g.get('mu'), 'pfba_status': g.get('pfba_status'),
                         'pfba_objective_value': g.get('pfba_objective_value'),
                         'label': 'NUMERICAL (Gurobi LP, Presolve 0)'},
           'method': 'A2 item 3 (edd_growth_check_20261008 sign-fixed exact search)', 'attempts': []}
    mu = g.get('mu')
    if not mu or mu <= 0 or not g.get('point_nonzero'):
        res['outcome'] = 'no positive numerical growth (no exact growth claim attempted)'
        return res
    pattern = g['point_nonzero']
    for level_name, fraction in (('primary', 0.9999), ('fallback', 0.9)):
        lb = math.floor(fraction * mu * 1e6) / 1e6
        claim = set_bounds(growth, {objective: [lb, None]}, mode='restrict')
        changes = {}
        for v in claim['variables']:
            name, lo, hi = v['name'], v['lb'], v['ub']
            if name == objective or not ((lo is None or lo <= 0.0) and (hi is None or hi >= 0.0)): continue
            value = pattern.get(name, 0.0)
            bounds = ([0.0, 0.0] if abs(value) <= tol else
                      [0.0 if lo is None else max(lo, 0.0), hi] if value > 0 else [lo, 0.0 if hi is None else min(hi, 0.0)])
            if bounds != [lo, hi]: changes[name] = bounds
        restricted = set_bounds(claim, changes)
        gb = {'family': fam + ':growth', 'data': restricted, 'original_data': claim, 'counted': []}
        r = exact_query(ctx, gb, f'{fam}_growth_signfixed_{level_name}', counted=[])
        attempt = {'level': level_name, 'fraction': fraction, 'lower_bound': lb, 'lower_bound_exact': str(Fraction.from_float(lb)),
                   'reactions_fixed_zero': sum(1 for b in changes.values() if b == [0.0, 0.0]),
                   'reactions_sign_restricted': len(changes), 'claim_sha256': claim['sha256'],
                   'audited_against': 'UNRESTRICTED growth problem with objective >= lower bound (zero tolerance)',
                   'query': query_summary(r), 'verdict': r['verdict']}
        if r['positives']:
            w = r['positives'][0]
            attempt.update(exact_growth_value=w['point'][objective],
                           exact_growth_float=float(Fraction(w['point'][objective])),
                           audit_valid=all(a['valid'] for a in w['audits'].values()), audit_layers=w['audits'])
            res['attempts'].append(attempt)
            res['outcome'] = 'exact growth >= %s (%s level)' % (lb, level_name)
            res['exact_growth_lower_bound'] = attempt['lower_bound_exact']
            return res
        res['attempts'].append(attempt)
    res['outcome'] = 'unresolved (no exact point at either level)'
    return res


def stage_wildtype(ctx, corrections):
    P = ctx.P
    org = P['organisms'][P['cases'][ctx.case]['organism']]
    out_path = ctx.folder / 'wildtype.json'
    out = load(out_path) if out_path.exists() else {'case': ctx.case, 'families': {}}
    for corr in [None] + list(corrections):
        fam = family_name('wildtype', [corr] if corr else [])
        entry = out['families'].setdefault(fam, {})
        if 'growth_exact' in entry:  # pre-A2 unrestricted attempt, kept for the record
            entry['growth_exact_unrestricted_pre_A2'] = entry.pop('growth_exact')
        if 'task_witness' not in entry:
            b = load_family(ctx.case, fam)
            task = exact_query(ctx, b, f'{fam}_task_witness')
            entry.update(task_witness=query_summary(task), task_feasible_exact=bool(task['positives']),
                         task_infeasible_qualified=task['qualified_negative'])
            save(out_path, out)
        if 'growth_exact_signfixed' not in entry:
            growth = native_family(P, ctx.case, 'wildtype', [corr] if corr else [], growth=True)
            gres = growth_signfixed(ctx, fam, growth, org['growth']['objective'])
            entry['growth_exact_signfixed'] = gres
            entry['growth_numerical'] = gres['numerical']
            save(out_path, out)
        print(now_local(), 'wildtype', ctx.case, fam, entry.get('task_feasible_exact'),
              entry['growth_exact_signfixed'].get('outcome'), flush=True)
    ref = out['families'].get('wildtype', {}).get('growth_numerical', {}).get('mu')
    for fam, e in out['families'].items():
        mu = e.get('growth_numerical', {}).get('mu')
        e['growth_ratio_to_uncorrected_numerical'] = (mu / ref) if (mu is not None and ref) else None
    out['completed_local'] = now_local()
    out['driver_sha256'] = sha(DRIVER)
    save(out_path, out)


def take_token(prefix, n, note):
    """O_EXCL token file under OUT/slots (stale tokens of dead PIDs are removed); waits until one is free."""
    slots = OUT / 'slots'
    slots.mkdir(exist_ok=True)
    while True:
        for i in range(n):
            path = slots / f'{prefix}_{i:02d}'
            try:
                fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                os.write(fd, f'{os.getpid()} {note} {now_local()}\n'.encode()); os.close(fd)
                return path
            except FileExistsError:
                try: pid = int((path.read_text().split() or ['0'])[0])
                except (ValueError, FileNotFoundError): pid = 0
                if pid and not Path(f'/proc/{pid}').exists():
                    try: path.unlink()
                    except FileNotFoundError: pass
        time.sleep(30)


def primary_chains_done(P):
    pending = []
    for cid, e in P['cases'].items():
        if e.get('derived_from'): continue
        log = OUT / 'pipeline' / cid / 'pipeline.log'
        text = log.read_text() if log.exists() else ''
        if not any(m in text for m in ('A2_ITEMS_1_3_DONE', 'CHAIN STOPPED', 'UNRESOLVED')): pending.append(cid)
    return pending


def stage_minimum_retry(ctx):
    """A2 item 4: one extended attempt at the k*-1 refutation (same encoding, longer limits)."""
    dest = ctx.folder / 'minimum_retry.json'
    if dest.exists(): print('done already', rel(dest)); return
    m = load(OUT / 'minimum' / ctx.case / 'minimum.json')
    if m['k_star_exact'] is not None:
        save(dest, {'case': ctx.case, 'skipped': 'k* already qualified', 'k_star_exact': m['k_star_exact']}); return
    U = m['k_star_upper_exact_witness']
    b = load_family(ctx.case, 'mutant')
    original = load(OUT / 'minimum' / ctx.case / 'queries' / f'min_refute_C{U - 1}.json.gz')
    R = ctx.P['a2']['item4_extended_minimum_retry']
    r = exact_query(ctx, b, f'min_refute_C{U - 1}_retry', ceiling=U - 1, solver_sec=R['solver_sec'],
                    checker_sec=R['checker_sec'], margin_sec=R['process_margin_sec'])
    out = {'case': ctx.case, 'U': U, 'query': query_summary(r), 'same_query_as_minimum_stage':
               r['query_sha256'] == original['query_sha256'], 'original_query_sha256': original['query_sha256'],
           'limits': R, 'qualified_negative': r['qualified_negative'],
           'k_star_exact': U if r['qualified_negative'] else None,
           'k_star_bracket': [U, U] if r['qualified_negative'] else [m['k_star_lower_qualified'], U],
           'z3_unsat_label': r.get('z3_unsat_label'), 'positives_below_U': [w['support'] for w in r['positives']],
           'driver_sha256': sha(DRIVER), 'completed_local': now_local()}
    if r['positives']:
        out['note'] = ('an exact point of size < U exists although z3 reported UNSAT on the same query earlier; '
                       'the z3-only verdict was wrong (it was never used as a qualified negative)')
    save(dest, out)
    print(now_local(), 'minimum-retry', ctx.case, 'qualified', r['qualified_negative'], flush=True)


def stage_comparator(ctx):
    """sec. 5.7: Gurobi indicator and linear formulations on every recorded exact query of the case."""
    out_path = ctx.folder / 'comparator.json'
    out = load(out_path) if out_path.exists() else {'case': ctx.case, 'queries': {}}
    G = ctx.limits['gurobi']
    for stage in ('certify-elimination', 'minimum', 'union', 'corrected', 'counterfactual', 'wildtype'):
        folder = OUT / stage / ctx.case / 'queries'
        if not folder.exists(): continue
        for qpath in sorted(folder.glob('*.json.gz')):
            r = load(qpath)
            tag = f'{stage}:{r["key"]}'
            if tag in out['queries']: continue
            fam = r.get('family')
            if not fam or not r['query']['counted']: continue
            data = None
            for source in ('certified', 'build'):
                path = family_path(ctx.case, fam, source)
                if not path.exists(): continue
                fb = load(path)
                data = next((fb[l] for l in ('data', 'derived_data', 'original_data') if fb.get(l, {}).get('sha256') == r['data_sha256']), None)
                if data is not None: break
            if data is None: out['queries'][tag] = {'skipped': 'query data not found'}; continue
            entry = {'exact_verdict': r['verdict'], 'query_sha256': r['query_sha256']}
            for formulation in ('indicator', 'linear'):
                key = f'cmp_{stage}_{r["key"]}_{formulation}'.replace(':', '_')
                g = run_gurobi(ctx, key, {'kind': 'comparator', 'data': data, 'counted': r['query']['counted'],
                                          'epsilon': float(Fraction(r['query']['epsilon'])), 'formulation': formulation,
                                          'objective': 'feasibility', 'ceiling': r['query']['ceiling'],
                                          'unseen': r['query']['unseen'], 'fixed_support': r['query']['fixed_support']},
                               limit=G['comparator_time_limit_sec'])
                feasible = g['status'] in ('optimal', 'suboptimal') or bool(g.get('support'))
                entry[formulation] = {'status': g['status'], 'runtime_sec': g.get('runtime_sec'), 'node_count': g.get('node_count'),
                                      'support_size': g.get('size'), 'float_audit': g.get('float_audit'),
                                      'agrees_with_exact': (None if r['verdict'] == 'unresolved' else
                                                            (feasible if r['verdict'] == 'sat' else
                                                             (g['status'] == 'infeasible')))}
            out['queries'][tag] = entry
            save(out_path, out)
    out['completed_local'] = now_local()
    save(out_path, out)


def stage_summarize(P):
    """Solver-free: collects stage outputs into summarize/summary.json."""
    summary = {'phase': PHASE, 'protocol_sha256': P['_sha256'], 'amendment_a1_sha256': P.get('_amendment_a1_sha256'),
               'generated_local': now_local(), 'cases': {}, 'driver_sha256': sha(DRIVER),
               'secondary_cases': sorted(c for c, e in P['cases'].items() if e.get('derived_from'))}
    for cid in P['cases']:
        e = {}
        br = OUT / 'build' / cid / 'build_report.json'
        if br.exists(): e['build'] = load(br)['families']
        cr = OUT / 'certify-elimination' / cid / 'certify_report.json'
        if cr.exists(): e['certify_elimination'] = {f: {k: v for k, v in d.items() if k != 'attempts'} for f, d in load(cr)['families'].items()}
        mp = OUT / 'minimum' / cid / 'minimum.json'
        if mp.exists():
            m = load(mp)
            e['minimum'] = {k: m[k] for k in ('k_star_exact', 'k_star_lower_qualified', 'k_star_upper_exact_witness',
                                              'decisive_negative_query', 'budgets')}
            e['minimum']['minimum_supports'] = sorted({tuple(w['support']) for w in m['witnesses']
                                                       if w['size'] == m['k_star_upper_exact_witness']})
            e['minimum']['k_star_bracket'] = [m['k_star_lower_qualified'], m['k_star_upper_exact_witness']]
            refute = [q for q in m['queries'] if q['key'].startswith('min_refute')]
            if refute and refute[-1]['verdict'] == 'unresolved' and refute[-1]['z3'] == 'unsat':
                e['minimum']['z3_decided'] = 'k* = %s is %s (z3 UNSAT at %s; cvc5 %s)' % (
                    m['k_star_upper_exact_witness'], Z3_ONLY_LABEL, refute[-1]['ceiling'], refute[-1]['cvc5'])
        rt = OUT / 'minimum-retry' / cid / 'minimum_retry.json'
        if rt.exists(): e['minimum_retry'] = load(rt)
        e['budgets'] = budgets_for(cid)
        unions = {}
        for p in sorted((OUT / 'union' / cid).glob('union_C*.json.gz')) if (OUT / 'union' / cid).exists() else []:
            u = load(p)
            unions[u['ceiling']] = {k: u.get(k) for k in ('a_minus', 'union_closed', 'closure_label', 'exact_discovery_queries',
                                                          'a_plus_size', 'possible_size', 'budget_kind', 'bracket')}
            unions[u['ceiling']]['z3_only_residuals'] = [q['key'] for q in u['queries'] if q.get('z3_unsat_label')]
            unions[u['ceiling']]['witness_supports'] = [w['support'] for w in u['witnesses']]
        if unions:
            e['unions'] = unions
            closed = sorted(C for C, u in unions.items() if u['union_closed'])
            first = {}
            for C in closed:
                for j in unions[C]['a_minus']: first.setdefault(j, C)
            e['first_participation_budget'] = first
        for stage in ('corrected', 'counterfactual'):
            folder = OUT / stage / cid
            if folder.exists():
                e[stage] = {p.name[:-len('_ladder.json')]: {k: v for k, v in load(p).items() if k not in ('residual_witnesses',)}
                            for p in sorted(folder.glob('*_ladder.json'))}
                for fam, d in e[stage].items():
                    w = load(folder / f'{fam}_ladder.json').get('residual_witnesses') or []
                    d['residual_supports'] = [x['support'] for x in w]
        cf = OUT / 'counterfactual' / cid / 'counterfactual_definition.json'
        if cf.exists(): e['counterfactual_definition'] = load(cf)
        wt = OUT / 'wildtype' / cid / 'wildtype.json'
        if wt.exists(): e['wildtype'] = load(wt)['families']
        cp = OUT / 'comparator' / cid / 'comparator.json'
        if cp.exists(): e['comparator'] = load(cp)['queries']
        # sec. 7 condition 3 indicators (computed, not decided here)
        ind = {}
        for fam, d in (e.get('counterfactual') or {}).items():
            ind['first_found_fix_leaves_certified_residual'] = d.get('outcome') == 'residual_bypass_within_budget'
        for fam, d in (e.get('corrected') or {}).items():
            ind.setdefault('corrections', {})[fam] = d.get('outcome')
        e['decision_indicators'] = ind
        ledgers = []
        for p in OUT.glob(f'*/{cid}/ledger_*.jsonl'):
            n = sum(1 for line in p.read_text().splitlines() if '"event": "reserved"' in line)
            ledgers.append({'file': rel(p), 'reserved_calls': n})
        e['ledgers'] = ledgers
        summary['cases'][cid] = e
    save(OUT / 'summarize' / 'summary.json', summary)
    print('summary written', rel(OUT / 'summarize' / 'summary.json'))


# ====================================================================== smoke tests (stage 1)

def smoke_archived_putida(ctx):
    """Smoke (a): the archived P. putida maintenance FBA C10 union, 125-candidate pool, eps 1e-7."""
    arch = REPO / 'results/census/maintenance_application'
    bundle = load(arch / 'frozen/maintenance_fba.json.gz')
    union = load(arch / 'unions/maintenance_fba_C10.json.gz')
    minima = load(arch / 'minima/maintenance_fba.json')
    archived_keys = union['queries']
    archived = {k: load(arch / 'queries' / f'{k}.json.gz') for k in archived_keys}
    b = {'family': 'archived:maintenance_fba', 'data': bundle['data'], 'derived_data': bundle['untightened_data'],
         'original_data': bundle['original_data'], 'counted': bundle['counted']}
    eps = 1e-7
    t0 = time.time()
    r = union_closure(ctx, b, 10, [w['point'] for w in minima['witnesses']], hints=False, mode='sequential',
                      key_prefix='archived_maintenance_fba', epsilon=eps)
    ours = [q for q in r['queries'] if q['kind'] == 'residual']
    comparison = []
    for i, q in enumerate(ours):
        a = archived[archived_keys[i]] if i < len(archived_keys) else None
        comparison.append({'index': i, 'our_query_sha256': q['query_sha256'],
                           'archived_query_sha256': a and a['spec']['sha256'],
                           'digest_match': bool(a and a['spec']['sha256'] == q['query_sha256']),
                           'our_verdict': q['verdict'], 'archived_qualified_negative': a and a['qualified_negative'],
                           'our_unseen': q['unseen_size'], 'archived_unseen': a and len(a['spec']['query']['unseen'])})
    out = {'smoke': 'a', 'label': 'SMOKE TEST (archived setting, not a pilot case)', 'setting':
           'plos_application_20261005 maintenance_fba (125-candidate pool), eps 1e-7, C 10, Boolean counter',
           'archived_union_size': len(union['a_minus']), 'union_size': len(r['a_minus']), 'union': r['a_minus'],
           'union_equals_archive': r['a_minus'] == union['a_minus'], 'union_closed': r['union_closed'],
           'closure_label': r['closure_label'], 'queries': r['queries'], 'digest_comparison': comparison,
           'all_digests_match': all(c['digest_match'] for c in comparison) and len(ours) == len(archived_keys),
           'wall_sec': time.time() - t0, 'driver_sha256': sha(DRIVER), 'completed_local': now_local()}
    save(ctx.folder / 'smoke_a.json', out)
    print(json.dumps({k: v for k, v in out.items() if k not in ('queries', 'union')}, indent=1))


def smoke_build(ctx, case_id):
    """Smokes (b) and (c): mutant family build under the counting rule, eliminations, one exact witness."""
    t0 = time.time()
    dest = ctx.folder / 'mutant.json.gz'
    build_family(ctx, case_id, 'mutant', dest=dest)
    tb = time.time() - t0
    b = load_family(case_id, 'mutant', path=dest)
    t1 = time.time()
    r = exact_query(ctx, b, f'smoke_{case_id}_mutant_task_witness')
    tw = time.time() - t1
    t2 = time.time()
    h, rs = hint_and_exactify(ctx, b, f'smoke_{case_id}_mutant_small')
    ts = time.time() - t2
    ws = rs['positives'][0] if (rs and rs['positives']) else None
    rep = b['build_report']
    w = r['positives'][0] if r['positives'] else None
    out = {'smoke': 'b' if case_id.startswith('ec_') else 'c', 'label': 'SMOKE TEST (build + one exact witness; no refutation)',
           'case': case_id, 'family': 'mutant', 'counted_set_size': rep['counted_size'],
           'possible_after_exact_elimination': rep['possible_after_exact_elimination'],
           'eliminations': {'certified_exact': {'counted_fixed_by_native_bounds': rep['counted_fixed_by_native_bounds'],
                                                'counted_fixed_by_homogeneous_rows': rep['counted_fixed_by_homogeneous_rows'],
                                                'exact_elimination_steps': rep['exact_elimination_steps']},
                            'uncertified_numerical_fva': rep.get('fva_hint')},
           'witness': {'verdict': r['verdict'], 'engine': w and w['engine'], 'support_size': w and w['size'],
                       'support': w and w['support'], 'query': query_summary(r),
                       'task_flux': w and w['point'][b['task']['id']]},
           'small_witness': {'numerical_hint': {k: h.get(k) for k in ('status', 'objective', 'best_bound', 'size', 'runtime_sec')},
                             'label': 'numerical MILP hint (Gurobi, Presolve 0, uncertified family) made exact; NOT a minimum claim',
                             'verdict': rs and rs['verdict'], 'engine': ws and ws['engine'], 'support_size': ws and ws['size'],
                             'support': ws and ws['support'], 'active_fluxes': ws and ws['active_fluxes'],
                             'query': rs and query_summary(rs)},
           'times_sec': {'build_including_fva': tb, 'witness_query': tw, 'small_witness_hint_and_exact': ts},
           'driver_sha256': sha(DRIVER),
           'completed_local': now_local()}
    save(ctx.folder / 'smoke.json', out)
    print(json.dumps({k: v for k, v in out.items() if k not in ('witness', 'small_witness')}, indent=1))
    print('witness', json.dumps({k: v for k, v in out['witness'].items() if k not in ('query', 'support')}))
    print('small witness', json.dumps({k: v for k, v in out['small_witness'].items() if k != 'query'}))


# ====================================================================== child entry points

def smt_child(request_path):
    req = load(request_path)
    for p in reversed(req.get('toolchain_paths') or []):
        if Path(p).exists(): sys.path.insert(0, p)
    import census_validation_worker as worker
    import z3
    import cvc5
    versions = {'z3': z3.get_version_string(), 'cvc5': cvc5.__version__, 'z3_module': z3.__file__, 'cvc5_module': cvc5.__file__}
    expected = req.get('expected_versions') or {}
    overrides = req.get('cvc5_overrides') or {}
    applied = {}
    if req['engine'] == 'cvc5' and overrides:
        base = cvc5.Solver

        class VariantSolver(base):
            def setOption(self, name, value):
                if name in overrides:
                    if overrides[name] is None: return None
                    value = overrides[name]
                applied[name] = value
                return super().setOption(name, value)
        cvc5.Solver = VariantSolver
    try:
        if any(expected.get(k) and expected[k] != versions[k] for k in ('z3', 'cvc5')):
            raise RuntimeError('Toolchain version differs from the frozen protocol: ' + json.dumps(versions))
        result = worker.smt(req)
    except Exception as exc:
        import traceback
        result = {'status': 'error', 'error': repr(exc), 'traceback': traceback.format_exc(), 'point': None,
                  'audit': None, 'proof_file': None, 'engine': req['engine']}
    result['cvc5_overrides'] = overrides if req['engine'] == 'cvc5' else None
    result['cvc5_options_applied'] = applied if req['engine'] == 'cvc5' else None
    result['settings_note'] = ('worker v4 records the options it requested in "settings"; the values passed to cvc5 '
                               'after the sec. 9.2 override are in "cvc5_options_applied"')
    result['toolchain'] = versions
    worker.save(req['output'], result)


# ====================================================================== main

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--stage', required=True,
                        choices=['freeze', 'amend-a1', 'amend-a2', 'minimum-retry', 'build', 'certify-elimination', 'minimum', 'union', 'corrected', 'counterfactual',
                                 'wildtype', 'comparator', 'summarize', 'smoke', 'smt-child', 'gurobi-child'])
    parser.add_argument('--case')
    parser.add_argument('--family', action='append', help='family name(s), e.g. mutant, mutant+R1PK_off')
    parser.add_argument('--correction', action='append', help='restrict to these correction ids')
    parser.add_argument('--include-optional', action='store_true', help='also non-default corrections')
    parser.add_argument('--define-only', action='store_true', help='counterfactual: define and build the family only')
    parser.add_argument('--no-wait', action='store_true', help='minimum-retry: do not wait for the primary chains (tests only)')
    parser.add_argument('--request')
    args = parser.parse_args()
    if args.stage == 'smt-child': smt_child(args.request); return
    if args.stage == 'gurobi-child': gurobi_child(args.request); return
    if args.stage == 'freeze': freeze(); return
    if args.stage == 'amend-a1': amend_a1(); return
    if args.stage == 'amend-a2': amend_a2(); return
    P = protocol()
    if args.stage == 'summarize': stage_summarize(P); return
    if not args.case: raise SystemExit('--case is required')
    if args.stage == 'smoke':
        valid = ['archived_putida_C10', 'ec_gpsA', 'pp_carAB']
        if args.case not in valid: raise SystemExit('smoke cases: ' + ', '.join(valid))
        ctx = Context(P, 'smoke', args.case, start_clock=False)
        try:
            if args.case == 'archived_putida_C10': smoke_archived_putida(ctx)
            else: smoke_build(ctx, args.case)
        finally:
            ctx.close()
        return
    if args.case not in P['cases']: raise SystemExit('Unknown case; one of ' + ', '.join(P['cases']))
    if args.stage == 'minimum-retry':  # A2 item 4: only after every primary items 1-3 chain, without holding a slot
        if not P.get('a2'): raise SystemExit('minimum-retry needs amendment A2')
        while True:
            pending = primary_chains_done(P)
            if not pending or args.no_wait: break
            clock = OUT / 'pilot_clock.json'
            if clock.exists() and load(clock)['started_epoch'] + P['limits']['pilot_wall_hours'] * 3600 - time.time() < 1200:
                print('pilot wall limit reached while waiting'); sys.exit(EXIT_PILOT_DEADLINE)
            print(now_local(), 'minimum-retry waits for primary chains:', ','.join(pending), flush=True)
            time.sleep(120)
    token = None
    if args.stage == 'minimum-retry':
        print(now_local(), 'minimum-retry waits for a retry token', flush=True)
        token = take_token('retry', P['a2']['item4_extended_minimum_retry']['max_concurrent'], args.case)
    try:
        run_stage(P, args, corrections_of(P, args.case, args.include_optional, args.correction))
    finally:
        if token is not None and token.exists(): token.unlink()


def run_stage(P, args, corrections):
    ctx = Context(P, args.stage, args.case, need_proof_tools=args.stage != 'build')
    try:
        if args.stage == 'build':
            stage_build(ctx, args.family or default_families(P, args.case, args.include_optional))
        elif args.stage == 'certify-elimination':
            stage_certify(ctx, args.family or ['mutant'] + [family_name('mutant', [c]) for c in corrections])
        elif args.stage == 'minimum':
            stage_minimum(ctx)
        elif args.stage == 'union':
            stage_union(ctx, budgets_for(args.case, P))
        elif args.stage == 'corrected':
            stage_corrected(ctx, corrections, budgets_for(args.case, P))
        elif args.stage == 'counterfactual':
            stage_counterfactual(ctx, None if args.define_only else budgets_for(args.case, P), args.define_only)
        elif args.stage == 'minimum-retry':
            stage_minimum_retry(ctx)
        elif args.stage == 'wildtype':
            stage_wildtype(ctx, corrections)
        elif args.stage == 'comparator':
            stage_comparator(ctx)
    except PilotDeadline as exc:
        save(ctx.folder / f'unresolved_{datetime.now().strftime("%Y%m%dT%H%M%S")}.json',
             {'stage': args.stage, 'case': args.case, 'reason': str(exc), 'label': 'unresolved (protocol sec. 6)'})
        print('UNRESOLVED:', exc, flush=True)
        sys.exit(EXIT_PILOT_DEADLINE)  # the finally clause releases the slot, lock and ledger
    finally:
        ctx.close()


if __name__ == '__main__':
    main()
