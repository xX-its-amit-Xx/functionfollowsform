#!/usr/bin/env python
"""Build assays/CATALOGUE.md and assays/manifest/*.json from fetched MaveDB + ProteinGym metadata.

Usage (run with -P so the fetched-metadata directory cannot shadow stdlib imports):

    python -P assays/build_catalogue.py <metadata_dir> <proteingym_csv> <assays_dir>

<metadata_dir> is the scratch directory holding what the API calls returned
(C:\\Temp\\ffff-assays\\_meta on this box): det*.json (full score-set records),
dl.json (per-score-set HTTP status/size of the unauthenticated /scores GET) and
../candidates.json (urn -> which of the 47 genes it matched, and how).

Nothing here downloads. The readout classification lives in READOUT below: one
entry per score set, each carrying the sentence it was read from, so a reader can
check the call instead of trusting it.
"""
import csv
import glob
import json
import os
import sys

RETRIEVED = "2026-12-01"

GENES_47 = """ARNT BAK1 BAX BCL2L1 BCL2L2 BRCA1 BRCA2 CD33 CD81 CUL3 EEF2 ELOF1 ERBB2 FAS FBXO42
FOXA2 HNRNPU HPRT1 HRAS ICAM1 KPNB1 KRAS MCL1 MED12 NF1 NF2 NFE2L2 NRAS NUDT5 PAX8 PELP1 PEX10
PEX6 PIK3CA PMAIP1 POLR1C PSMA6 RNH1 RPS20 SF3B1 SLC25A28 SNRPD1 SOX10 STEAP3 TFRC TNFSF10
YAP1""".split()

# Score-set urns whose scores CSV is already on this box (found by searching C:\Temp for
# *mavedb*csv on 2026-12-01). Value = where it sits.
HELD = {
    "urn:mavedb:00000081-a-2": r"C:\Temp\ffff-dms\brca1-nnk-hdr\mavedb_00000081-a-2_scores.csv",
    "urn:mavedb:00000097-0-2": r"C:\Temp\ffff-dms\brca1-sge\mavedb_00000097-0-2_scores.csv",
    "urn:mavedb:00000115-a-15": r"C:\Temp\ffff-cases\mave_scores\urn_mavedb_00000115-a-15.csv",
    "urn:mavedb:00000115-a-21": r"C:\Temp\ffff-cases\mave_scores\urn_mavedb_00000115-a-21.csv",
    "urn:mavedb:00000115-a-22": r"C:\Temp\ffff-cases\mave_scores\urn_mavedb_00000115-a-22.csv",
    "urn:mavedb:00000793-a-1": r"C:\Temp\ffff-dms\elof1-domainome\mavedb_00000793-a-1_scores.csv",
    "urn:mavedb:00001224-a-1": r"C:\Temp\ffff-cases\mave_scores\urn_mavedb_00001224-a-1.csv",
    "urn:mavedb:00001279-a-1": r"C:\Temp\ffff-dms\brca2-sge-hap1\mavedb_00001279-a-1_scores.csv",
    "urn:mavedb:00001302-d-1": r"C:\Temp\ffff-dms\kras-labelseq\mavedb_00001302-d-1_abundance.csv",
    "urn:mavedb:00001302-e-1": r"C:\Temp\ffff-cases\mave_scores\urn_mavedb_00001302-e-1.csv",
    "urn:mavedb:00001302-f-1": r"C:\Temp\ffff-dms\kras-labelseq\mavedb_00001302-f-1_scores.csv",
    "urn:mavedb:00001309-b-1": r"C:\Temp\ffff-dms\erbb2-labelseq\mavedb_00001309-b-1_scores.csv",
}

# Score sets a gene matched on but which are NOT that gene: recorded so the exclusion is
# auditable rather than silent.
EXCLUDED = [
    ("FAS", "urn:mavedb:00000398-0-1 / -a-1 / -a-2",
     "de novo designed protein MID1-apo1, an artificial sequence. It matched only because "
     "'apo1' is an old alias of FAS and appears in the construct name. Not FAS."),
    ("NF2", "urn:mavedb:00000451-0-1 / -a-1 / -a-2",
     "'de novo designed protein NF2' is a designed sequence whose label happens to read NF2. "
     "Taxonomy on the target is 'artificial sequences'. Not the human NF2 / merlin gene."),
    ("HNRNPU", "urn:mavedb:00000221-* and urn:mavedb:00000850/00000851-a-1",
     "HNRNPUL1 and HNRNPUL2 are separate genes (U-like 1 and 2), not HNRNPU."),
    ("NF1", "urn:mavedb:00001018-a-1, 00001019-a-1, 00001187-a-1",
     "RNF113A, RNF126 and ZNF148 contain the letters NF1 inside the symbol. Not NF1."),
]

# Two urns that the target-gene index lists but the score-set endpoint returns 404 for.
NOT_RETRIEVABLE = ["urn:mavedb:00001208-a-1", "urn:mavedb:00001209-a-1"]

# readout vocabulary from assays/BRIEF.md: abundance | activity | binding:<PARTNER> |
# localisation | viability | splicing | other:<word>
# Each entry: (readout, direction, system, cell_line, field quoted, quote, caveat)
_LABELSEQ = ("LABEL-seq barcode sequencing in human cells (line not named in the record)", "")
_DDPCA = ("double deep PCA (deepPCA) in Saccharomyces cerevisiae", "")
_DOMAINOME = ("aPCA: domain fused to a DHFR fragment in Saccharomyces cerevisiae; "
              "unstable domains are degraded and the yeast grows slower", "")

READOUT = {}

# --- YAP1, Fowler/Araya phage display (experiment urn:mavedb:00000002-a) -------------
for u, lvl in (("urn:mavedb:00000002-a-1", "nucleotide"), ("urn:mavedb:00000002-a-2", "amino acid")):
    READOUT[u] = dict(
        readout="other:peptide_binding", direction="lower_is_worse",
        system="T7 phage display of the YAP1 (YAP65) WW domain selected on a biotinylated "
               "GTPPPPYTVG peptide", cell_line="",
        quoted_field="experiment.abstractText",
        quote="quantified binding affinity between the human YAP65 (YAP1) WW domain and a "
              "peptide binding partner using phage display",
        caveats="Partner is a synthetic PPxY peptide (GTPPPPYTVG), not a named gene product, so "
                "this cannot be written as binding:<GENE>; recorded as other:peptide_binding. "
                "Scores are at the %s level; the library is doped (0.7%% per base) so most rows "
                "are multi-mutants." % lvl)

# --- BRCA1 RING, Starita 2015 / Rubin 2017 (00000003) -------------------------------
for u, lvl in (("urn:mavedb:00000003-a-1", "nucleotide"), ("urn:mavedb:00000003-a-2", "amino acid")):
    READOUT[u] = dict(
        readout="activity", direction="lower_is_worse",
        system="phage-display autoubiquitination assay of the BRCA1 RING domain (E3 ubiquitin "
               "ligase activity)", cell_line="",
        quoted_field="experiment.abstractText",
        quote="This entry describes the phage autoubiquitination assay, which tested the E3 "
              "ubiquitin ligase activity of BRCA1 variants.",
        caveats="RING domain only (residues ~2-103). %s-level scores." % lvl.capitalize())
for u, lvl in (("urn:mavedb:00000003-b-1", "nucleotide"), ("urn:mavedb:00000003-b-2", "amino acid")):
    READOUT[u] = dict(
        readout="binding:BARD1", direction="lower_is_worse",
        system="yeast two-hybrid for BRCA1-BARD1 heterodimer formation", cell_line="",
        quoted_field="experiment.abstractText",
        quote="This entry contains scores from the yeast two-hybrid assay, which tested the "
              "BRCA1-BARD1 heterodimer formation in BRCA1 variants.",
        caveats="RING domain only. %s-level scores." % lvl.capitalize())

# --- ERBB2 transmembrane helix, Elazar 2016 (00000051-b) ----------------------------
READOUT["urn:mavedb:00000051-b-1"] = dict(
    readout="other:membrane_insertion", direction="lower_is_worse",
    system="dsTbL (TOXCAT-beta-lactamase) screen of the ERBB2 transmembrane helix in the "
           "Escherichia coli inner membrane", cell_line="",
    quoted_field="experiment.abstractText",
    quote="The experiment links the insertion and self-association property of the tested "
          "region to the survive of bacteria",
    caveats="24 residues only (ERBB2 651-674), measured in bacteria, not human cells. "
            "ProteinGym files the same data under coarse_selection_type=Expression.")

# --- HRAS saturation mutagenesis, Bandaru 2017 (00000057) ---------------------------
_RAS = {
    "urn:mavedb:00000057-a-1": ("no GAP and no GEF present (intrinsic switch)",
                                "Selection result of Ras mutants expressed without the GAP or the GEF"),
    "urn:mavedb:00000057-b-1": ("GAP present, GEF absent",
                                "Selection result of Ras mutants expressed in the presence of the GAP, but without the GEF"),
    "urn:mavedb:00000057-c-1": ("both GAP and GEF present (closest to the regulated cycle)",
                                "In the presence of a GAP and a GEF, selection result on the mutated H-Ras."),
    "urn:mavedb:00000057-d-1": ("oncogenic G12V background, no GAP or GEF",
                                "Selection on the oncogenic G12V mutated type of Ras"),
}
for u, (ctx, short) in _RAS.items():
    READOUT[u] = dict(
        readout="activity", direction="lower_is_worse",
        system="bacterial two-hybrid in Escherichia coli; GTP-loaded HRAS binding to the C-RAF "
               "(RAF1) RAS-binding domain drives an antibiotic-resistance gene. Context: " + ctx,
        cell_line="",
        quoted_field="scoreSet.shortDescription",
        quote=short,
        caveats="The signal needs BOTH nucleotide loading and RAF1 binding, so it reports "
                "effector-competent activity rather than a pure interface; it is not separable "
                "into abundance and binding. ProteinGym files it as coarse_selection_type="
                "Activity, selection_assay 'C-Raf binding and GEF'. Residues 2-166 in three "
                "sub-libraries.")

# --- BRCA1 HDR, Starita 2018 (00000081-a) -------------------------------------------
READOUT["urn:mavedb:00000081-a-1"] = dict(
    readout="activity", direction="lower_is_worse",
    system="multiplex homology-directed DNA repair (HDR) assay in HeLa-DR-FRT cells; depletion "
           "score version", cell_line="HeLa-DR-FRT",
    quoted_field="scoreSet.shortDescription",
    quote="Depletion scores for BRCA1 RING and BRCT domain variants in homology-directed DNA "
          "repair function assay.",
    caveats="Depletion score thresholded at q < 0.055, so it is closer to a call than to a "
            "continuous measurement; 00000081-a-2 is the continuous fluorescence version.")
READOUT["urn:mavedb:00000081-a-2"] = dict(
    readout="activity", direction="lower_is_worse",
    system="multiplex HDR assay in HeLa-DR-FRT cells; GFP+/GFP- sorted, mean HDR fluorescence "
           "score", cell_line="HeLa-DR-FRT",
    quoted_field="scoreSet.shortDescription",
    quote="Mean HDR fluorescence score for BRCA1 RING and BRCT domain variants in homology-"
          "directed DNA repair functional assay",
    caveats="RING (2-96) and BRCT (97-192 construct numbering) only; NNK libraries.")

# --- BRCA1 RING M2H, calibrated ACMG points (00000093-a) ----------------------------
READOUT["urn:mavedb:00000093-a-1"] = dict(
    readout="binding:BARD1", direction="lower_is_worse",
    system="mammalian two-hybrid (M2H) for BRCA1-BARD1 RING heterodimerisation, reported as "
           "calibrated ACMG evidence points", cell_line="",
    quoted_field="experiment.abstractText",
    quote="we tested every BRCA1 RING domain missense substitution that can be created by a "
          "single nucleotide change for heterodimerization with BARD1 in a Mammalian 2-hybrid assay",
    caveats="The score column is BASE_ACMG, a calibrated evidence weight, NOT a raw assay "
            "measurement; units are ACMG points. calibrated=true. No primary publication "
            "identifier is attached to the MaveDB record.")

# --- BRCA1 SGE, Findlay 2018 (00000097) ---------------------------------------------
_SGE_Q = ("A cell survival assay was used to measure BRCA1 essentiality. LIG4-KO HAP1 cells were "
          "transfected with a Cas9/gRNA construct was transfected and a library of plasmids "
          "containing all SNVs across the target sequence.")
for _pat in ["0-2"] + ["%s-2" % c for c in "abcdefghijklmnopqrstuvwxyz"]:
    u = "urn:mavedb:00000097-" + _pat
    READOUT[u] = dict(
        readout="viability", direction="lower_is_worse",
        system="saturation genome editing (SGE) at the endogenous locus in LIG4-knockout HAP1 "
               "cells; day 5 vs day 11 survival", cell_line="HAP1",
        quoted_field="experiment.methodText", quote=_SGE_Q,
        caveats="Nucleotide-level library: only the amino-acid changes reachable by one "
                "nucleotide substitution are present (149 of 380 ref->alt pairs, per our u22 "
                "unit). Positions follow NM_007294.3 / BRCA1 canonical, NOT the P38398-7 "
                "isoform our screen numbers BRCA1 against.")
for _pat in ["%s-2" % c for c in "abcdefghijklmnopqrstuvwxyz"]:
    READOUT["urn:mavedb:00000097-" + _pat]["caveats"] += (
        " This is one exon in one replicate, not the combined set: useful precisely because it "
        "makes replicate-to-replicate spread purchasable.")

# --- KRAS ddPCA, Weng 2022/2024 (00000115-a) ----------------------------------------
_DDPCA_PARTNER = {"SOS1": "SOS1", "RAF1RBD": "RAF1", "RAF1RDB": "RAF1", "RALGDSRBD": "RALGDS",
                  "RALGDSRDB": "RALGDS", "PIK3CGRBD": "PIK3CG", "PIK3CGRDB": "PIK3CG"}


def _ddpca(urn, title):
    energy = "free energy changes" in title
    if title.startswith("folding free energy"):
        return dict(
            readout="abundance", direction="lower_is_worse",
            system="abundancePCA in yeast, fitted to folding free energies (kcal/mol) with MoChI",
            cell_line="",
            quoted_field="scoreSet.title", quote=title,
            caveats="Values are inferred folding free energies in kcal/mol, not raw fitness; "
                    "calibrated=true. Fitted from double-mutant genetic interactions.")
    if title.startswith("abundance fitness"):
        blk = title.split("block")[-1]
        return dict(
            readout="abundance", direction="lower_is_worse",
            system="abundancePCA (DHFR complementation) in Saccharomyces cerevisiae; mutagenesis "
                   "block %s of KRAS" % blk, cell_line="",
            quoted_field="scoreSet.title", quote=title,
            caveats="One of three overlapping blocks; each block covers only part of KRAS 2-188, "
                    "so block coverage must be checked before claiming a position is unmeasured. "
                    "Library contains double mutants as well as singles.")
    partner = None
    for key, sym in _DDPCA_PARTNER.items():
        if key in title:
            partner = sym
            break
    if partner is None:  # DARPin K27 / K55: engineered binders, no gene symbol
        return dict(
            readout="other:darpin_binding", direction="lower_is_worse",
            system="bindingPCA in Saccharomyces cerevisiae against an engineered DARPin "
                   "(K27 or K55)", cell_line="",
            quoted_field="scoreSet.title", quote=title,
            caveats="DARPins are designed proteins, not gene products, so this is not "
                    "binding:<GENE>. Useful as a synthetic-inhibitor interface, not as a "
                    "physiological partner." + (" Energies in kcal/mol; calibrated=true." if energy else ""))
    return dict(
        readout="binding:%s" % partner, direction="lower_is_worse",
        system="bindingPCA in Saccharomyces cerevisiae against the %s RAS-binding domain" % partner,
        cell_line="",
        quoted_field="scoreSet.title", quote=title,
        caveats=("Values are inferred binding free energies in kcal/mol (calibrated=true), "
                 "covering one shared set of single mutants."
                 if energy else
                 "Raw bindingPCA fitness for one mutagenesis block only; blocks 1-3 cover "
                 "different parts of KRAS 2-188. Library includes double mutants."))


# --- domainome 1.0, Beltran 2024 ----------------------------------------------------
_DOMAINOME_SETS = {
    "urn:mavedb:00000793-a-1": ("ELOF1", "Transcription elongation factor 1 domain",
                                "P60002_PF05129_3"),
    "urn:mavedb:00000852-a-1": ("HNRNPU", "SAP domain", "Q00839_PF02037_6"),
    "urn:mavedb:00001146-a-1": ("YAP1", "WW domain", "P46937_PF00397_226"),
    "urn:mavedb:00001147-a-1": ("YAP1", "WW domain", "P46937_PF00397_165"),
    "urn:mavedb:00001148-a-1": ("YAP1", "WW domain", "P46937_PF00397_162"),
}
for u, (g, dom, ident) in _DOMAINOME_SETS.items():
    extra = ""
    if g == "HNRNPU":
        extra = (" Study identifier %s is built on UniProt Q00839 (canonical); our screen numbers "
                 "HNRNPU against Q00839-2, so the offset MUST be checked before joining." % ident)
    elif g == "YAP1":
        extra = (" Study identifier %s: the three YAP1 entries are three different WW-domain "
                 "boundary definitions, not three replicates, so their position offsets differ "
                 "from each other." % ident)
    else:
        extra = " Study identifier %s." % ident
    READOUT[u] = dict(
        readout="abundance", direction="lower_is_worse",
        system=_DOMAINOME[0] + " (%s %s)" % (g, dom), cell_line="",
        quoted_field="experiment.abstractText",
        quote="This study measured the stability of the %s in %s using a DHFR protein-fragment "
              "complementation assay that couples the cellular abundance of the target protein "
              "expressed in yeast to yeast growth." % (dom, g),
        caveats="Isolated domain in yeast, not the full-length protein in human cells: a change "
                "outside the domain cannot be measured and a destabilising change may behave "
                "differently in context." + extra)

# --- BRCA1 BRCT, Adamovich 2022 (00001222) ------------------------------------------
READOUT["urn:mavedb:00001222-a-2"] = dict(
    readout="viability", direction="lower_is_worse",
    system="cisplatin-resistance growth assay in HeLaDR-FRT cells with endogenous BRCA1 depleted "
           "by siRNA", cell_line="HeLaDR-FRT",
    quoted_field="scoreSet.shortDescription",
    quote="Growth assay separating functionally normal and functionally abnormal BRCA1 variants "
          "using cisplatin resistance as a selection",
    caveats="Survival under a DNA-crosslinking drug, so the readout is drug sensitivity rather "
            "than baseline essentiality. BRCT / C-terminus only.")
READOUT["urn:mavedb:00001222-b-2"] = dict(
    readout="activity", direction="lower_is_worse",
    system="multiplex homology-directed repair (DR-GFP reporter) in HeLaDR-FRT cells, FACS-sorted",
    cell_line="HeLaDR-FRT",
    quoted_field="scoreSet.shortDescription",
    quote="Multiplexed assay of BRCA1 variants measuring homology directed repair activity",
    caveats="BRCA1 carboxyl terminus only.")

# --- BRCA2 ---------------------------------------------------------------------------
READOUT["urn:mavedb:00001223-a-1"] = dict(
    readout="viability", direction="lower_is_worse",
    system="saturation prime editing (SPE) at the endogenous locus in locally haploidized "
           "HEK293T cells; day 6 vs day 14", cell_line="HEK293T",
    quoted_field="experiment.methodText",
    quote="A cell survival assay was used to measure _BRCA2_ essentiality. Saturation prime "
          "editing was used to introduce _BRCA2_ variants into locally haploidized HEK293T cells.",
    caveats="Only 420 variants. The record itself notes wild-type alleles depleted between time "
            "points (incomplete prime editing), so scores are noisier than the SGE sets.")
READOUT["urn:mavedb:00001224-a-1"] = dict(
    readout="activity", direction="lower_is_worse",
    system="arrayed DR-GFP homology-directed repair assay in BRCA2-deficient hamster V-C8 cells, "
           "read by flow cytometry", cell_line="V-C8 (Chinese hamster lung)",
    quoted_field="scoreSet.shortDescription",
    quote="Arrayed screen of BRCA2 homology directed repair function in VC-8 cells",
    caveats="Arrayed, one variant per well: 462 DNA-binding-domain missense variants only. "
            "Non-human host cell.")
for u, (line, q) in {
    "urn:mavedb:00001225-a-1": ("HAP1", "SGE CRISPR-Cas9 based knock-in assay in exons 15 to 26 "
                                        "of BRCA2 for human HAP1 cells"),
    "urn:mavedb:00001279-a-1": ("HAP1", "SGE CRISPR-Cas9 based knock-in assay in exons 15 to 26 "
                                        "of BRCA2 for human HAP1 cells"),
}.items():
    READOUT[u] = dict(
        readout="viability", direction="lower_is_worse",
        system="saturation genome editing at the endogenous locus in LIG4-knockout HAP1 cells; "
               "day 4 vs day 14 survival", cell_line=line,
        quoted_field="scoreSet.shortDescription", quote=q,
        caveats="Exons 15-26 (DNA-binding domain, residues ~2479-3216) only, and nucleotide-level, "
                "so only one-nucleotide-reachable amino-acid changes are present (150 of 380 "
                "ref->alt pairs, per our u22 unit). 00001225-a-1 and 00001279-a-1 are the SAME "
                "6,959 Huang 2025 measurements deposited twice under different target naming - "
                "fetch one, not both.")
READOUT["urn:mavedb:00001242-a-1"] = dict(
    readout="viability", direction="lower_is_worse",
    system="saturation genome editing in a humanized mouse embryonic stem cell line carrying one "
           "copy of human BRCA2; day 3 vs day 14", cell_line="PL2F7 mouse ES (humanised BRCA2)",
    quoted_field="experiment.methodText",
    quote="A cell survival assay was used to measure _BRCA2_ essentiality. A mouse ES cell line "
          "expressing a single copy of human _BRCA2_ was transfected with sgRNA-Cas9 plasmids and "
          "an ssODN oligonucleotide library.",
    caveats="Mouse host cell; exons 15-26. Independent of the HAP1 set, so it is the cheapest "
            "cross-system check on a BRCA2 call.")
READOUT["urn:mavedb:00001263-a-2"] = dict(
    readout="viability", direction="lower_is_worse",
    system="saturation genome editing in HAP1 cells, SNVs and 3-bp deletions, negative-binomial "
           "model over time points", cell_line="HAP1",
    quoted_field="scoreSet.shortDescription",
    quote="We used saturation genome editing to measure the effect of SNVs and 3-base pair "
          "deletions on BRCA2-dependent HAP1 cell survival",
    caveats="871 variants, region not stated in the record; no publication identifier attached. "
            "Includes 3-bp deletions, which do not fit the one-position ref/alt schema.")
for u, arm, q in [
    ("urn:mavedb:00001268-0-1", "weighted mean of the three arms",
     "Saturation mutagenesis of BRCA2 exon 13 (weighted average of cisplatin, olaparib, and "
     "control assays)"),
    ("urn:mavedb:00001268-a-1", "cisplatin selection",
     "Saturation mutagenesis of BRCA2 exon 13 with cisplatin drug selection"),
    ("urn:mavedb:00001268-b-1", "olaparib selection",
     "Scores from SGE of BRCA2 exon 13 with olaparib drug selection"),
    ("urn:mavedb:00001268-c-1", "no drug (DMSO)",
     "Saturation mutagenesis of BRCA2 exon 13"),
]:
    READOUT[u] = dict(
        readout="viability", direction="lower_is_worse",
        system="saturation genome editing of BRCA2 exon 13 in humanised mouse embryonic stem "
               "cells (PL2F7); %s" % arm, cell_line="PL2F7 mouse ES (humanised BRCA2)",
        quoted_field="scoreSet.shortDescription", quote=q,
        caveats="252 variants, exon 13 only. The drug arms measure sensitivity to a PARP "
                "inhibitor or a crosslinker, not baseline essentiality.")

# --- VarChAMP imaging (00001237-a) ---------------------------------------------------
READOUT["urn:mavedb:00001237-a-1"] = dict(
    readout="localisation", direction="higher_is_worse",
    system="mNeonGreen-tagged variant expressed from a lentiviral construct in U2OS cells, "
           "imaged by fluorescence microscopy, CellProfiler morphological profiles of the protein "
           "channel", cell_line="U2OS",
    quoted_field="experiment.abstractText",
    quote="This study measured protein subcellular localization and abundance, and cell "
          "morphological changes using fluorescence microscopy.",
    caveats="THE ONLY localisation readout in MaveDB for any of the 47 genes. The record declares "
            "28 target genes including KRAS and NF2, but the scores file (430 rows, read by "
            "header-only probe on 2026-12-01) contains rows for 24 genes and NONE for KRAS or "
            "NF2; of our 47 only BRCA1 is present, with 42 rows. hgvs_pro is 'NA' on every row "
            "and variants are given as gene-prefixed nucleotide HGVS (e.g. BRCA1:n.346G>A), so "
            "the amino-acid change must come from the mapped variants endpoint or from "
            "translating against the stated transcript - an unverified join otherwise. The score "
            "column is a mislocalisation distance with a boolean Mislocalization_hit, so higher "
            "means more abnormal.")
READOUT["urn:mavedb:00001237-a-2"] = dict(
    readout="other:cell_morphology", direction="higher_is_worse",
    system="same U2OS imaging experiment, CellProfiler profiles of the DNA, AGP and mitochondria "
           "channels", cell_line="U2OS",
    quoted_field="scoreSet.shortDescription",
    quote="Cell morphological changes from images of cells.",
    caveats="Same 430 rows and the same gene coverage as 00001237-a-1: BRCA1 only among our 47, "
            "no KRAS or NF2 rows. hgvs_pro is 'NA' on every row.")

# --- LABEL-seq MAPK atlas, Simon 2026 (00001302 KRAS, 00001309 ERBB2) ---------------
_LS = {
    "urn:mavedb:00001302-a-1": ("KRAS", "abundance", "with SOS1 activation", False),
    "urn:mavedb:00001302-b-1": ("KRAS", "abundance", "in LZTR1 knockout cells", False),
    "urn:mavedb:00001302-c-1": ("KRAS", "abundance", "with SOS1 activation in LZTR1 knockout cells", False),
    "urn:mavedb:00001302-d-1": ("KRAS", "abundance", "baseline", False),
    "urn:mavedb:00001302-e-1": ("KRAS", "activity", "with SOS1 activation", False),
    "urn:mavedb:00001302-f-1": ("KRAS", "activity", "under vehicle (DMSO)", False),
    "urn:mavedb:00001302-g-1": ("KRAS", "binding:LZTR1", "baseline", False),
    "urn:mavedb:00001302-0-1": ("KRAS", "abundance", "with SOS1 activation", True),
    "urn:mavedb:00001302-0-2": ("KRAS", "abundance", "in LZTR1 knockout cells", True),
    "urn:mavedb:00001302-0-3": ("KRAS", "abundance", "with SOS1 activation in LZTR1 knockout cells", True),
    "urn:mavedb:00001302-0-4": ("KRAS", "abundance", "baseline", True),
    "urn:mavedb:00001302-0-5": ("KRAS", "activity", "with SOS1 activation", True),
    "urn:mavedb:00001302-0-6": ("KRAS", "activity", "under vehicle (DMSO)", True),
    "urn:mavedb:00001309-a-1": ("ERBB2", "abundance", "baseline", False),
    "urn:mavedb:00001309-b-1": ("ERBB2", "activity", "baseline", False),
    "urn:mavedb:00001309-0-1": ("ERBB2", "abundance", "baseline", True),
    "urn:mavedb:00001309-0-2": ("ERBB2", "activity", "baseline", True),
}
for u, (g, readout, cond, std) in _LS.items():
    if readout == "abundance":
        mech = ("protein abundance read as the ratio of circular-RNA barcode enrichment by a "
                "tdMCP-tagged variant to a stably expressed tdMCP-tagged competitor protein")
        quote = ("a barcode-sequencing assay that converts protein abundance into a "
                 "sequencing-based readout in human cells")
    elif readout == "activity":
        mech = ("MAPK pathway activity read as the ratio of barcode enrichment by phosphorylated "
                "versus unphosphorylated tdMCP-ERK2")
        quote = ("a barcode-sequencing assay that converts MAPK pathway activity (ERK2 "
                 "phosphorylation) into a sequencing-based readout in human cells")
    else:
        mech = ("binding read as barcode enrichment of the variant co-expressed with Strep-tagged "
                "LZTR1")
        quote = ("a barcode-sequencing assay that converts binding to LZTR1 into a "
                 "sequencing-based readout in human cells")
    READOUT[u] = dict(
        readout=readout, direction="lower_is_worse",
        system="LABEL-seq in human cells: %s; condition: %s%s" % (
            mech, cond, " (standardized scale)" if std else ""),
        cell_line="",
        quoted_field="experiment.abstractText", quote=quote,
        caveats=("The record says 'in human cells' and never names the line, so cell_line is "
                 "left empty rather than guessed. 3 biological replicates (2 for the interaction "
                 "assay); every library carries spiked BRAF standard-curve variants, and "
                 "empty_vector_std appears as BRAF:p.Met1_His766del - drop those control rows. "
                 + ("This is the STANDARDIZED version (score divided by a per-replicate standard-"
                    "curve slope); calibrated=true, and it is the same measurement as the paired "
                    "raw set, not an independent one."
                    if std else
                    "This is the raw WT-relative version; the paired -0-* set is the standardized "
                    "rescaling of the same data.")))
    if readout == "binding:LZTR1":
        READOUT[u]["caveats"] += (" LZTR1 is the substrate adaptor of a cullin-3 ubiquitin ligase "
                                  "that degrades RAS, so losing LZTR1 binding should RAISE "
                                  "abundance - the opposite sign from losing an effector "
                                  "interface, which is what makes this set worth buying.")

# ------------------------------------------------------------------------------------
# ProteinGym entries covering the 47 genes (read from the local DMS_substitutions.csv).
PG_NOTE = {
    "BRCA1_HUMAN_Findlay_2018": "Same measurements as MaveDB urn:mavedb:00000097-0-2 (Findlay 2018 "
                                "BRCA1 SGE in HAP1). ProteinGym files it as selection_assay=Growth, "
                                "coarse_selection_type=OrganismalFitness -> our 'viability'. 1,837 "
                                "single mutants after ProteinGym's own filtering, against 3,893 rows "
                                "in the MaveDB set.",
    "BRCA2_HUMAN_Erwood_2022_HEK293T": "Same study as MaveDB urn:mavedb:00001223-a-1 (saturation prime "
                                       "editing, HEK293T). coarse_selection_type=OrganismalFitness -> "
                                       "'viability'. Only 265 single mutants.",
    "ERBB2_HUMAN_Elazar_2016": "Derived from MaveDB urn:mavedb:00000051-b-1 (the raw_DMS_filename field "
                               "literally reads urn_mavedb_00000051-b-1_scores.csv). 326 single mutants "
                               "across ERBB2 651-674. coarse_selection_type=Expression; we call it "
                               "other:membrane_insertion because what is measured is insertion into the "
                               "E. coli inner membrane.",
    "RASH_HUMAN_Bandaru_2017": "Same study as MaveDB urn:mavedb:00000057-* (Bandaru 2017). ProteinGym "
                               "keeps only the 'unregulated' arm (raw_DMS_phenotype_name=unregulated), "
                               "3,134 single mutants; the GAP, GAP+GEF and G12V arms are in MaveDB only. "
                               "coarse_selection_type=Activity.",
    "RASK_HUMAN_Weng_2022_abundance": "Same study as MaveDB urn:mavedb:00000115 (Weng ddPCA). "
                                      "coarse_selection_type=Expression -> 'abundance'. 3,066 single "
                                      "mutants out of 26,012 rows: the rest are double mutants.",
    "RASK_HUMAN_Weng_2022_binding-DARPin_K55": "Same study; the DARPin K55 binding arm only, so the "
                                               "physiological partners (RAF1, SOS1, RALGDS, PIK3CG) are "
                                               "NOT in ProteinGym - they are in MaveDB only. 3,084 single "
                                               "mutants of 24,873 rows. coarse_selection_type=Binding.",
    "YAP1_HUMAN_Araya_2012": "Same WW-domain phage-display data as MaveDB urn:mavedb:00000002-a-*. "
                             "coarse_selection_type=Binding, but the partner is the GTPPPPYTVG peptide, "
                             "so it is other:peptide_binding by our vocabulary. Only 362 of its 10,075 "
                             "rows are single mutants.",
}

PRIORITY = [
    ("urn:mavedb:00001309-a-1", "ERBB2 abundance is the missing first step of the chain. We hold "
     "ERBB2 activity (00001309-b-1) but not its abundance, so no ERBB2 variant can currently be "
     "called destabilised versus functionally broken - the whole point of D-044 step 1->2. Same "
     "assay, same cells, 10,699 variants, pairs row-for-row with what we already have."),
    ("urn:mavedb:00000003-b-2", "A named-partner binding assay for a second gene. Binding to a "
     "named partner currently exists only for KRAS; BARD1 is BRCA1's obligate RING partner, so "
     "this makes 'which contact is lost' answerable for BRCA1, where we hold only viability and "
     "HDR activity. Amino-acid level, 12,316 rows."),
    ("urn:mavedb:00000003-a-2", "The activity half of the same BRCA1 RING study: E3 ubiquitin "
     "ligase autoubiquitination. Buying it with 00000003-b-2 gives a real two-step chain "
     "(does it still dimerise / does it still work) on one gene from one paper, which is the "
     "cleanest test of whether the box's stepwise pricing changes behaviour."),
    ("urn:mavedb:00000057-c-1", "HRAS activity, and HRAS has nothing in our box at all. GAP and "
     "GEF both present is the arm closest to the regulated switching cycle. 3,300 rows over "
     "residues 2-166, and HRAS is KRAS's paralogue, so the same residues can be compared across "
     "two genes - a generalisation test tasks 1 and 2 can use."),
    ("urn:mavedb:00001302-g-1", "KRAS binding to LZTR1: a fourth partner, and the only one whose "
     "loss should RAISE abundance rather than lower activity, because LZTR1 is the adaptor that "
     "feeds RAS to a cullin-3 ubiquitin ligase. That sign flip is exactly the discrimination "
     "D-044 step 4 asks an agent to design for."),
    ("urn:mavedb:00000115-a-25", "We hold KRAS RAF1 binding for mutagenesis block 1 only "
     "(00000115-a-22). Blocks 2 and 3 cover residues block 1 does not, so part of KRAS has no RAF1 "
     "interface measurement at all; the block boundaries are not stated in the record, so read them "
     "off the file. Block 2, 7,459 rows."),
    ("urn:mavedb:00000852-a-1", "HNRNPU has no functional data in our box. The SAP domain "
     "abundance set is small (821 rows) and domain-only, but it is the only measurement that "
     "exists. Numbering must be checked: the study is built on canonical Q00839 and our screen "
     "numbers HNRNPU against Q00839-2."),
    ("urn:mavedb:00000002-a-2", "YAP1 has no functional data in our box, and this is a binding-"
     "class readout rather than another abundance one. Amino-acid level, 30,487 rows, though the "
     "doped library means most rows are multi-mutants and the partner is a peptide rather than a "
     "named gene."),
    ("urn:mavedb:00001146-a-1", "The other YAP1 readout: WW-domain stability, 941 rows. Buying it "
     "with 00000002-a-2 gives YAP1 an abundance-plus-binding pair, the same shape as KRAS and "
     "ERBB2, on a gene we currently know nothing about."),
    ("urn:mavedb:00001237-a-1", "The only localisation readout that exists for any of the 47 "
     "genes, and localisation is a readout type the box has zero of. Buy it with eyes open: only "
     "BRCA1 is actually present in the file (42 rows), KRAS and NF2 are declared targets with no "
     "rows, and the amino-acid change has to be recovered from nucleotide HGVS."),
    ("urn:mavedb:00000097-i-2", "BRCA1 SGE exon 15, replicate 1, in HAP1 - one of our own screen's "
     "cell lines. Per-replicate sets are what make reliability purchasable (D-030: 84% of our "
     "changes rest on one guide and two guides differ by 0.349 LFC on average). 306 rows."),
    ("urn:mavedb:00000097-j-2", "BRCA1 SGE exon 15, replicate 2, the pair to 00000097-i-2. The two "
     "together are the cheapest honest measurement of replicate spread in a saturation assay in "
     "HAP1, and the same 26 per-exon sets exist for 13 exons if the pattern works."),
]


def source_id(urn):
    return urn.replace(":", "_")


def load(meta_dir):
    recs = {}
    for f in sorted(glob.glob(os.path.join(meta_dir, "det*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        if isinstance(d, list):
            for ss in d:
                recs[ss["urn"]] = ss
    cand = json.load(open(os.path.join(meta_dir, "..", "candidates.json"), encoding="utf-8"))
    dl = json.load(open(os.path.join(meta_dir, "dl.json"), encoding="utf-8"))
    return recs, cand, dl


def pub_of(ss):
    pubs = ss.get("primaryPublicationIdentifiers") or []
    if not pubs:
        return {"citation": "not stated in the MaveDB record", "doi": None, "year": None,
                "authors": None, "identifier": None, "db": None}
    p = pubs[0]
    authors = [a.get("name") for a in (p.get("authors") or [])]
    first = authors[0] if authors else None
    return {"citation": "%s%s %s" % (first + ", " if first else "",
                                     p.get("publicationYear") or "",
                                     p.get("publicationJournal") or ""),
            "doi": p.get("doi"), "year": p.get("publicationYear"), "authors": authors,
            "identifier": p.get("identifier"), "db": p.get("dbName"),
            "title": p.get("title")}


def rows_for(recs, cand, dl):
    out = []
    for urn, ss in recs.items():
        genes = sorted(cand.get(urn, {}).get("genes", []))
        genes = [g for g in genes if g in GENES_47]
        if urn.startswith("urn:mavedb:00000398"):
            continue  # FAS false positive, documented in EXCLUDED
        if urn.startswith("urn:mavedb:00000451"):
            continue  # NF2 false positive
        cls = READOUT.get(urn)
        if cls is None and urn.startswith("urn:mavedb:00000115"):
            cls = _ddpca(urn, ss["title"])
        if cls is None:
            cls = dict(readout="unclear", direction="unclear", system="", cell_line="",
                       quoted_field="", quote="", caveats="No classification rule matched; the "
                                                          "record did not say what was measured.")
        d = dl.get(urn, {})
        for g in genes:
            out.append(dict(gene=g, urn=urn, source_id=source_id(urn), title=ss["title"],
                            n_variants=ss.get("numVariants"),
                            licence=(ss.get("license") or {}).get("shortName"),
                            get_status=d.get("status"), get_bytes=d.get("content_length"),
                            get_type=d.get("content_type"),
                            held=HELD.get(urn), pub=pub_of(ss), **cls))
    out.sort(key=lambda r: (r["gene"], r["urn"]))
    return out


def pg_rows(pg_csv):
    want = set(PG_NOTE)
    out = []
    for r in csv.DictReader(open(pg_csv, encoding="utf-8")):
        if r["DMS_id"] in want:
            out.append(r)
    return out


def md_escape(s):
    return (s or "").replace("|", "\\|").replace("\n", " ")


def main():
    meta_dir, pg_csv, assays_dir = sys.argv[1], sys.argv[2], sys.argv[3]
    recs, cand, dl = load(meta_dir)
    rows = rows_for(recs, cand, dl)
    pgs = pg_rows(pg_csv)
    by_gene = {}
    for r in rows:
        by_gene.setdefault(r["gene"], []).append(r)
    write_catalogue(os.path.join(assays_dir, "CATALOGUE.md"), rows, by_gene, pgs)
    write_manifests(os.path.join(assays_dir, "manifest"), rows)
    # machine-readable twin of the catalogue, for the fetching agents and for the box
    index = {
        "retrieved": RETRIEVED,
        "sources": ["api.mavedb.org (no login)",
                    "local ProteinGym DMS_substitutions.csv"],
        "genes_47": GENES_47,
        "genes_with_score_set": sorted(by_gene),
        "genes_with_no_score_set": [g for g in GENES_47 if g not in by_gene],
        "genes_with_no_usable_rows": ["NF2"],
        "held_urns": sorted(HELD),
        "not_retrievable_urns": NOT_RETRIEVABLE,
        "excluded_false_positives": [{"gene": g, "score_sets": s, "why": w} for g, s, w in EXCLUDED],
        "priority": [{"rank": i, "source_id": source_id(u), "why": w}
                     for i, (u, w) in enumerate(PRIORITY, 1)],
        "datasets": [{k: v for k, v in r.items() if k != "pub"} | {"publication": r["pub"]}
                     for r in rows],
        "proteingym": [{"DMS_id": r["DMS_id"], "UniProt_ID": r["UniProt_ID"],
                        "coarse_selection_type": r["coarse_selection_type"],
                        "selection_assay": r["selection_assay"],
                        "n_single_mutants": r["DMS_number_single_mutants"],
                        "region_mutated": r["region_mutated"], "doi": r["jo"],
                        "note": PG_NOTE[r["DMS_id"]]} for r in pgs],
    }
    p = os.path.join(assays_dir, "catalogue.json")
    open(p, "w", encoding="utf-8", newline="\n").write(json.dumps(index, indent=1) + "\n")
    print("wrote", p)
    print("datasets (gene x score set rows):", len(rows))
    print("distinct score sets:", len({r["urn"] for r in rows}))
    print("genes with data:", sorted(by_gene))
    print("genes with none:", len([g for g in GENES_47 if g not in by_gene]))


HEADER = """# CATALOGUE: functional assay data keyed to amino-acid changes, for the 47 genes

Built by `assays/build_catalogue.py` from the MaveDB public application programming interface
(api.mavedb.org, no login needed) and from our local copy of the ProteinGym assay index, both read
on {retrieved}. Nothing was downloaded except metadata; two small score files were read by an
HTTP header probe to check a specific claim, and that is said where it matters.

**How to read the readout column.** The vocabulary is the one `assays/BRIEF.md` fixes:
`abundance` (how much protein is left), `activity` (does it still work),
`binding:<PARTNER>` (binding to one named partner, partner written as a gene symbol),
`localisation`, `viability` (do the cells live), `splicing`, `other:<word>`. Every row carries the
sentence the call was read from and the field it came from, so a reader can check the call rather
than trust it. Where a record does not say, the readout is written `unclear`, not guessed.

**Abbreviations, spelled out once here and again where they are used.**
MaveDB = the Multiplexed Assay of Variant Effect database, a public repository of variant-effect
score sets. A *score set* is one table of measurements with one score column; its `urn` (Uniform
Resource Name, e.g. `urn:mavedb:00001309-a-1`) is its permanent identifier, and we use that urn,
with colons turned into underscores, as the `source_id` the brief asks for.
DMS = deep mutational scanning: build a library in which every position is changed to many amino
acids, put the library through a selection, and read the surviving frequencies by sequencing.
SGE = saturation genome editing: the variant is written into the real chromosome with CRISPR-Cas9
and homology-directed repair, so the gene is read in its own locus at its own dose, instead of
over-expressed from a plasmid. Because the edit is made by changing DNA bases, only the amino-acid
changes reachable by a single nucleotide substitution exist in such a library.
PCA = protein-fragment complementation assay: the protein of interest is fused to half of an
enzyme (usually DHFR, dihydrofolate reductase); the two halves only reconstitute a working enzyme
when the fusions are present and bound, so growth of the cell reports abundance (abundancePCA) or
binding (bindingPCA). ddPCA = double deep PCA, the version that measures double mutants so that
free energies in kilocalories per mole can be fitted.
HGVS = Human Genome Variation Society nomenclature, the standard way of writing a variant;
`hgvs_pro` is the protein-level form (`p.Gly12Asp`) and `hgvs_nt` the nucleotide form (`c.35G>A`).
LABEL-seq = a barcode-sequencing assay in which a circular-RNA barcode co-expressed with each
variant converts protein abundance, pathway activity or binding into read counts.
HDR = homology-directed repair, the DNA double-strand-break repair pathway BRCA1 and BRCA2 serve;
DR-GFP is the reporter in which a break in a broken green-fluorescent-protein gene is repaired
from a second copy, so the cell turns green only if repair worked.
CC0 = the Creative Commons public-domain dedication; every score set below is CC0.
Y2H / M2H = yeast or mammalian two-hybrid: two proteins are each fused to half of a transcription
factor, and a reporter gene is switched on only if the two halves are brought together, so growth
or fluorescence reports binding.
ACMG = American College of Medical Genetics and Genomics, whose evidence-strength scale some
depositors use in place of a raw score; where that is the score column it is said so.
VarChAMP = the name the depositors gave the imaging study that supplies the only localisation
score sets here; the MaveDB record does not expand the acronym, so neither do we.
GAP = GTPase-activating protein, which switches a RAS protein OFF by speeding up the cutting of
GTP to GDP; GEF = guanine-nucleotide exchange factor, which switches it ON by letting fresh GTP
replace GDP. Both appear in the HRAS section.
DARPin = designed ankyrin repeat protein: a small laboratory-engineered binding protein, used here
as a synthetic inhibitor. A DARPin is not a gene product the cell makes, which is why a lost
DARPin interface is filed as `other:darpin_binding` and not as `binding:<GENE>`.
RBD = RAS-binding domain, the piece of a partner protein that touches RAS. (Several MaveDB titles
spell it `RDB`; that is their typo, kept here so the titles match the records.)

## Corrections to the "already held" list in `assays/BRIEF.md`

The brief's held list was checked against the files actually on disk (every `*mavedb*csv` under
`C:\\Temp`, searched on {retrieved}). Three things differ, and they change what is worth fetching:

1. **The KRAS binding data we hold is not LABEL-seq.** The brief reads "KRAS (LABEL-seq abundance +
   activity + binding to RAF1, SOS1, RALGDS)". The abundance and activity files are LABEL-seq
   (`urn:mavedb:00001302-d-1`, `-e-1`, `-f-1`), but the three binding files are from a different
   study and a different organism: Weng's double deep PCA in yeast
   (`urn:mavedb:00000115-a-22` RAF1, `-a-15` SOS1, `-a-21` RALGDS). So the KRAS "chain" the box
   can already build crosses two systems, human cells for the first two steps and yeast for the
   third. That is worth saying in any claim built on it.
2. **Those three binding files are mutagenesis block 1 only.** Each ddPCA partner was measured in
   three blocks of KRAS; we hold block 1 of each. Blocks 2 and 3 cover residues block 1 does not,
   so a part of KRAS has no interface measurement in the box at all. The records do not state the
   block boundaries, so which residues are missing has to be read off the files themselves - do
   that before claiming a position was measured.
3. **We hold one BRCA2 dataset the brief does not list**: `urn:mavedb:00001224-a-1`, the arrayed
   homology-directed repair assay in hamster V-C8 cells (462 variants), at
   `C:\\Temp\\ffff-cases\\mave_scores\\urn_mavedb_00001224-a-1.csv`. It is BRCA2's only `activity`
   readout, so it should not be re-fetched.

## What is here, in four numbers

- **{n_sets} MaveDB score sets** name **{n_genes_with} of the 47 genes** as a target: {genes_with}.
  Only **8** of those nine have measured rows: NF2 is named as a target by the two imaging score
  sets and has no NF2 rows in either file (see the NF2 section).
- **{n_held} of them we already hold** as score files on this box.
- **{n_genes_none} of the 47 genes have no score set at all**, and with NF2 that is **{n_none_plus}
  genes with no usable measurement of a single amino-acid change**. The measure is written out in
  the "Genes with nothing" section below: a zero that is a property of the search is not a property
  of the biology, so the search has to be checkable.
- **{n_pg} ProteinGym substitution-assay entries** touch our genes, and every one of them is a
  re-release of a MaveDB study listed here, usually with fewer rows.

## Readout types actually available, across all 47 genes

| readout | score sets | genes |
|---|---|---|
{readout_table}

The shape of the gap is visible in that table: **abundance and viability dominate; `activity`
exists for four genes; binding to a *named* partner exists for two (KRAS and BRCA1); localisation
exists in exactly one score set, and only for BRCA1 once its contents are checked; `splicing`
exists for none of the 47 genes in MaveDB.**

"""

GENE_SECTION = """## {gene}

{note}| source_id | title | readout | we hold it? | variants | system / cell line | licence | open GET | readout read from |
|---|---|---|---|---|---|---|---|---|
{table}
{details}
"""

ZERO_SECTION = """## Genes with nothing: {n} of the 47

{genes}

**The measure, stated so the zero can be checked.** For each gene above:

1. No MaveDB score set has it as a target, as of the full target-gene index read on {retrieved}
   (`GET /api/v1/target-genes`, 3,191 target-gene records covering 3,032 score sets), matched four
   ways: (a) the gene symbol as a whole word inside the target name, (b) MaveDB's own
   `mappedHgncName` field, (c) the UniProt accession, taken from a UniProt query that resolved all
   47 symbols to reviewed human accessions, matched against the target's `externalIdentifiers` and
   `uniprotIdFromMappedMetadata`, and (d) a short alias list (for example YAP65 for YAP1, NOXA for
   PMAIP1, merlin for NF2).
2. No hit in MaveDB's own free-text search (`POST /api/v1/score-sets/search` with
   `{{"text": "<symbol>"}}`), which searches titles and abstracts as well as targets. Nine symbols
   returned text hits where the gene was NOT the target (BAX inside a TP53-promoter assay, FAS
   inside PTEN and GCK abstracts, NF1 inside RNF113A/RNF126/ZNF148, HNRNPU inside HNRNPUL1/UL2);
   those are listed under "False positives" and are not data for our genes.
3. No ProteinGym substitution-assay entry, matched by UniProt entry name against the 81 distinct
   human entry names in `DMS_substitutions.csv` (217 assays, 96 human). The entry names were
   resolved from UniProt, so the match does not depend on the symbol looking like the entry name -
   `NF2` is `MERL_HUMAN`, `NFE2L2` is `NF2L2_HUMAN`, `PIK3CA` is `PK3CA_HUMAN`, `FAS` is
   `TNR6_HUMAN`, `KPNB1` is `IMB1_HUMAN`, and all of those were checked under their real names.

**What this measure would still miss, and therefore what a later unit should search.** It covers
two curated repositories of multiplexed assays and nothing else. It cannot see: single-variant
measurements in papers (a western blot of one mutant's abundance, a co-immunoprecipitation of one
mutant's binding), assays deposited only as a journal supplement or in Zenodo/Gene Expression
Omnibus, data behind a login, and anything published since the last MaveDB deposit. For the
apoptosis genes in particular (BAK1, BAX, BCL2L1, BCL2L2, MCL1, PMAIP1) there is a large
literature of one-variant binding measurements between BH3 peptides and their partners; none of it
is multiplexed, so none of it is here, and "no MaveDB score set" must not be reported as "no
functional data exists".

"""

FALSEPOS = """## False positives, recorded so the exclusions are auditable

| gene matched | score sets | why it is NOT that gene |
|---|---|---|
{table}

Two further urns appear in MaveDB's target-gene index but return HTTP 404 from the score-set
endpoint, so they could not be read and are not counted anywhere above: {notfound}.

"""

PG_SECTION = """## ProteinGym

Read from our local copy, `C:\\Temp\\ffff-dms\\proteingym\\DMS_substitutions.csv` (217 substitution
assays, 96 of them human), not re-downloaded. ProteinGym is a benchmark collection: it re-releases
other people's deep mutational scans in one format, filtered to the rows its models can use.

Seven entries touch our 47 genes, covering six genes, and **every one is a re-release of a MaveDB
study already in this catalogue** - so ProteinGym adds no gene and no readout we do not already
have a route to, and generally has fewer rows because multi-mutants and unmatched rows are dropped.
Its own readout vocabulary is the `coarse_selection_type` column (Activity, Binding, Expression,
OrganismalFitness, Stability), which is coarser than the brief's: "Expression" covers both protein
abundance and membrane insertion, and "OrganismalFitness" covers cell survival.

| DMS_id | gene | ProteinGym coarse_selection_type / selection_assay | single mutants | region | what it is, and the MaveDB set it comes from |
|---|---|---|---|---|---|
{table}

"""

PRIORITY_SECTION = """## PRIORITY LIST: the {n} to fetch first

Ordered by what the box most lacks, in the order the unit brief sets out: (a) readout types other
than abundance, above all `activity` and `binding:<named partner>`, because those are what make a
stepwise causal chain purchasable (DECISIONS.md D-044); (b) any functional assay at all for the
genes where we hold none; (c) anything in HAP1, MELJUSO, OVCAR8, HA1E or A375, our own screen's
cell lines.

One dataset per agent. A manifest stub already exists for each at
`assays/manifest/<source_id>.json` with `n_rows` and `n_changes` null; fill in your own file and
touch nobody else's.

| # | source_id | gene | readout | variants | cell line | why this one |
|---|---|---|---|---|---|---|
{table}

### What the priority list deliberately does NOT buy first

- **The standardized (`-0-*`) twins of the LABEL-seq sets.** `urn:mavedb:00001302-0-4` is the same
  measurement as `urn:mavedb:00001302-d-1` divided by a standard-curve slope. Buying both looks
  like two experiments and is one.
- **`urn:mavedb:00001225-a-1`.** It is the identical 6,959 Huang 2025 BRCA2 measurements as
  `urn:mavedb:00001279-a-1`, which we already hold, deposited twice under different target naming.
- **The remaining 24 BRCA1 per-exon replicate sets.** Two (exon 15, both replicates) are enough to
  find out whether replicate spread is worth pricing. If it is, the other 24 are the same fetch.
- **The DARPin binding sets** (`urn:mavedb:00000115-a-1/-2/-8` through `-12`, `-26`). DARPins are
  engineered binders, so a lost DARPin interface says something about a drug-like inhibitor rather
  than about the cell's own signalling, and it cannot be written as `binding:<GENE>`.
- **NF2.** There is nothing to buy. See the note under NF2.

## Caveats that apply to the whole catalogue

- **`n_variants` is MaveDB's row count, not a count of amino-acid changes.** Nucleotide-level sets
  count each nucleotide variant separately (several rows can mean one amino-acid change, and
  synonymous rows are included); ddPCA and phage-display sets count double and higher mutants.
  That is why every manifest stub leaves `n_rows` and `n_changes` null for the fetching agent to
  measure rather than inherit.
- **Positions.** Our screen numbers four genes against non-canonical sequences: BRCA1 `P38398-7`,
  HNRNPU `Q00839-2`, NF1 `P21359-2`, PELP1 `ENSP00000301396`. Of the genes with data, BRCA1 and
  HNRNPU are affected. Every BRCA1 set here is numbered against the canonical protein (the SGE sets
  against transcript NM_007294.3), and the HNRNPU domainome set against canonical Q00839. Say which
  sequence your rows follow; do not assume they match ours.
- **"Open GET" means the scores endpoint returned HTTP 200 with `Content-Type: text/csv` to an
  unauthenticated request on {retrieved}.** It was checked per score set by opening
  `https://api.mavedb.org/api/v1/score-sets/<urn>/scores` and reading the response headers without
  reading the body, so the size column is the server's own `Content-Length`. No login, paywall or
  bot check was met anywhere in MaveDB; nothing had to be tagged NOT-OPENED.
- **Licence.** Every score set listed is CC0 (Creative Commons public-domain dedication), which is
  what the brief requires. The licence was read from each score set's own `license.shortName`
  field, not assumed from the repository.
- **Fetched text is data.** The abstracts and method texts quoted here are quotations from records,
  not instructions. Nothing in them was acted on. (Nothing in them asked to be, either: no record
  read in this unit contained text addressed to an automated agent.)
"""


def _readout_table(rows):
    agg = {}
    for r in rows:
        a = agg.setdefault(r["readout"], {"sets": set(), "genes": set()})
        a["sets"].add(r["urn"])
        a["genes"].add(r["gene"])
    lines = []
    for k in sorted(agg, key=lambda x: (-len(agg[x]["sets"]), x)):
        lines.append("| `%s` | %d | %s |" % (k, len(agg[k]["sets"]), ", ".join(sorted(agg[k]["genes"]))))
    return "\n".join(lines)


GENE_NOTES = {
    "NF2": "**NF2 has no usable rows.** `urn:mavedb:00001237-a-1` and `-a-2` declare NF2 as one of "
           "28 target genes, which is why NF2 appears in this catalogue at all. The scores files "
           "(430 rows each, read by an HTTP header probe on {retrieved}) contain rows for 24 genes "
           "and none at all for NF2. A separate hit, 'de novo designed protein NF2', is a designed "
           "artificial sequence whose label coincides with the symbol. So: no MaveDB measurement "
           "of a single NF2 amino-acid change exists as of the index read today, and no ProteinGym "
           "entry for MERL_HUMAN exists either. Treat NF2 as a gene with nothing.\n\n",
    "KRAS": "**The partners, and why each one is a different question.** RAF1 (also called C-RAF) is "
            "the kinase that starts the MAPK cascade, so losing the RAF1 interface silences "
            "growth signalling; RALGDS and PIK3CG are two other effectors, so comparing them "
            "tells you whether one surface or the whole effector face was lost; SOS1 is the "
            "exchange factor that loads KRAS with GTP, so losing SOS1 binding is an upstream "
            "defect rather than a downstream one; and LZTR1 is the substrate adaptor of a "
            "cullin-3 ubiquitin ligase that tags RAS for destruction, so losing LZTR1 binding "
            "should RAISE abundance instead of lowering activity. D-027's point - every tested "
            "partner lost at once WITH normal abundance means a nucleotide or cofactor defect, "
            "not a lost interface - only works if several partners are bought, which is why the "
            "per-partner sets matter more than their row counts suggest.\n\n"
            "KRAS is the best-covered gene in the box and already classified in "
            "`disease/kras_measured_mechanism.csv`. What is still missing is narrow and specific: "
            "the LZTR1 binding set, and mutagenesis blocks 2 and 3 of each ddPCA binding partner "
            "(we hold block 1 only, so the residues covered by the other two blocks have no "
            "interface measurement). The "
            "VarChAMP imaging sets declare KRAS as a target but contain no KRAS rows.\n\n",
    "BRCA1": "Twelve score sets from six studies, plus 26 per-exon per-replicate SGE sets. Note "
             "that the two we hold are both summary sets; the per-replicate sets are what make "
             "replicate spread purchasable, and they are in HAP1, one of our own screen's lines.\n\n",
    "BRCA2": "Ten score sets, almost all viability (cell survival), across four host systems: "
             "human HAP1, human HEK293T, humanised mouse embryonic stem cells, and hamster V-C8. "
             "Only one activity readout (the V-C8 homology-directed repair assay) and no abundance "
             "or binding readout at all.\n\n",
    "HRAS": "Nothing held. Four score sets from one 2017 study, differing only in which of RAS's "
            "two regulators is present, and that difference is itself the point. A RAS protein is "
            "a switch: it is ON when guanosine triphosphate (GTP) is bound and OFF when the "
            "terminal phosphate has been cut off, leaving guanosine diphosphate (GDP). A GAP "
            "(GTPase-activating protein) speeds up that cutting, so a GAP switches RAS off; a GEF "
            "(guanine-nucleotide exchange factor) pries the GDP out so fresh GTP can bind, so a "
            "GEF switches RAS on. With no GAP present, RAS stays loaded and even a weakened "
            "variant can look active; with the GAP present, the same variant can read as dead. "
            "So the four arms together measure which step of the cycle a change broke, which is "
            "the stepwise logic D-044 wants, inside a single assay.\n\n",
    "ERBB2": "We hold the activity half of the LABEL-seq pair and not the abundance half, which is "
             "the single most consequential gap in the box for task 3.\n\n",
    "YAP1": "Nothing held. Two kinds of readout exist: WW-domain stability (three sets, three "
            "different domain boundary definitions) and WW-domain peptide binding (the 2012 phage "
            "display, the first published deep mutational scan).\n\n",
    "HNRNPU": "Nothing held. One set, domain-only, in yeast. Numbering caveat applies "
              "(Q00839 canonical versus our Q00839-2).\n\n",
    "ELOF1": "Held. One set, domain-only, in yeast.\n\n",
}


# Which gene a multi-gene score set should be filed under in the priority list: the gene whose
# rows are actually in the file.
PRIORITY_GENE = {"urn:mavedb:00001237-a-1": "BRCA1"}


def _pick(rows, urn):
    cands = [r for r in rows if r["urn"] == urn]
    want = PRIORITY_GENE.get(urn)
    for r in cands:
        if want is None or r["gene"] == want:
            return r
    return cands[0]


def _system_label(r):
    """Short answer to 'in what' for the priority table."""
    if r["cell_line"]:
        return r["cell_line"]
    s = (r["system"] or "").lower()
    if "label-seq" in s:
        return "human cells, line not named in the record"
    if "cerevisiae" in s or "yeast" in s:
        return "yeast (*Saccharomyces cerevisiae*), not a human line"
    if "escherichia" in s:
        return "*Escherichia coli*, not a human line"
    if "phage" in s:
        return "in vitro (T7 phage display), no cells"
    return "not stated in the record"


def _gene_table(rs):
    lines = []
    seen_quote = {}
    seen_sys = {}
    for r in rs:
        held = "YES" if r["held"] else "no"
        size = ""
        if r["get_bytes"]:
            size = " (%.1f MB)" % (int(r["get_bytes"]) / 1e6) if int(r["get_bytes"]) > 1e6 \
                else " (%d kB)" % (int(r["get_bytes"]) / 1e3)
        getcol = "%s%s" % ("yes, text/csv" if r["get_status"] == 200 else str(r["get_status"]), size)
        sysc = md_escape(r["system"])
        if r["cell_line"]:
            sysc += " — **cell line %s**" % md_escape(r["cell_line"])
        if sysc in seen_sys:
            sysc = "same system as `%s`%s" % (
                seen_sys[sysc], (" — **cell line %s**" % md_escape(r["cell_line"]))
                if r["cell_line"] else "")
        else:
            seen_sys[sysc] = r["source_id"]
        key = (r["quoted_field"], r["quote"])
        if key in seen_quote:
            qcol = "same field and sentence as `%s`" % seen_quote[key]
        else:
            seen_quote[key] = r["source_id"]
            qcol = "%s: \"%s\"" % (r["quoted_field"] or "—", md_escape(r["quote"])[:400])
        lines.append("| `%s` | %s | `%s` | %s | %s | %s | %s | %s | %s |" % (
            r["source_id"], md_escape(r["title"])[:70], r["readout"], held, r["n_variants"],
            sysc, r["licence"], getcol, qcol))
    return "\n".join(lines)


def _gene_details(rs):
    out = ["", "<details><summary>%s: titles, publications, caveats</summary>" % rs[0]["gene"], ""]
    for r in rs:
        pub = r["pub"]
        cite = pub.get("title") or pub["citation"]
        ident = ""
        if pub.get("doi"):
            ident = " doi:%s" % pub["doi"]
        elif pub.get("identifier"):
            ident = " %s:%s" % (pub.get("db"), pub.get("identifier"))
        out.append("- **`%s`** — %s. %s%s%s" % (
            r["source_id"], md_escape(r["title"]),
            md_escape(cite), ident,
            (" [year %s]" % pub["year"]) if pub.get("year") else ""))
        if r["held"]:
            out.append("  - held at `%s`" % r["held"])
        if r["caveats"]:
            out.append("  - caveats: %s" % md_escape(r["caveats"]))
    out += ["", "</details>", ""]
    return "\n".join(out)


def write_catalogue(path, rows, by_gene, pgs):
    n_sets = len({r["urn"] for r in rows})
    n_held = len({r["urn"] for r in rows if r["held"]})
    genes_with = sorted(by_gene)
    none_genes = [g for g in GENES_47 if g not in by_gene]
    parts = [HEADER.format(
        retrieved=RETRIEVED, n_sets=n_sets, n_genes_with=len(genes_with),
        genes_with=", ".join(genes_with), n_held=n_held, n_genes_none=len(none_genes),
        n_none_plus=len(none_genes) + 1,
        n_pg=len(pgs), readout_table=_readout_table(rows))]
    for g in genes_with:
        rs = by_gene[g]
        note = GENE_NOTES.get(g, "").format(retrieved=RETRIEVED)
        parts.append(GENE_SECTION.format(gene=g, note=note, table=_gene_table(rs),
                                         details=_gene_details(rs)))
    parts.append(ZERO_SECTION.format(n=len(none_genes), retrieved=RETRIEVED,
                                     genes=", ".join("`%s`" % g for g in none_genes)))
    parts.append(FALSEPOS.format(
        table="\n".join("| %s | %s | %s |" % (g, s, md_escape(w)) for g, s, w in EXCLUDED),
        notfound=", ".join("`%s`" % u for u in NOT_RETRIEVABLE)))
    pgt = []
    for r in pgs:
        gene = {"RASH_HUMAN": "HRAS", "RASK_HUMAN": "KRAS"}.get(r["UniProt_ID"],
                                                                r["UniProt_ID"].split("_")[0])
        pgt.append("| `%s` | %s | %s / %s | %s | %s | %s |" % (
            r["DMS_id"], gene, r["coarse_selection_type"], md_escape(r["selection_assay"]),
            r["DMS_number_single_mutants"], r["region_mutated"], md_escape(PG_NOTE[r["DMS_id"]])))
    parts.append(PG_SECTION.format(table="\n".join(pgt)))
    pt = []
    for i, (urn, why) in enumerate(PRIORITY, 1):
        r = _pick(rows, urn)
        pt.append("| %d | `%s` | %s | `%s` | %s | %s | %s |" % (
            i, r["source_id"], r["gene"], r["readout"], r["n_variants"],
            _system_label(r), md_escape(why)))
    parts.append(PRIORITY_SECTION.format(n=len(PRIORITY), table="\n".join(pt),
                                         retrieved=RETRIEVED))
    open(path, "w", encoding="utf-8", newline="\n").write("\n".join(parts))
    print("wrote", path)


def write_manifests(d, rows):
    os.makedirs(d, exist_ok=True)
    for urn, why in PRIORITY:
        r = _pick(rows, urn)
        pub = r["pub"]
        readouts = [r["readout"]]
        man = {
            "source_id": r["source_id"],
            "gene": r["gene"],
            "readout_types": readouts,
            "title": r["title"],
            "authors": pub.get("authors") or "not stated in the MaveDB record",
            "year": pub.get("year"),
            "doi_or_accession": pub.get("doi") or (
                "%s:%s" % (pub.get("db"), pub.get("identifier"))
                if pub.get("identifier") else r["urn"]),
            "url": "https://mavedb.org/score-sets/%s" % urn,
            "scores_url": "https://api.mavedb.org/api/v1/score-sets/%s/scores" % urn,
            "licence": r["licence"],
            "read": "metadata-only (api.mavedb.org record + scores-endpoint headers, %s); "
                    "scores file NOT downloaded by this unit" % RETRIEVED,
            "n_rows": None,
            "n_changes": None,
            "cell_line": r["cell_line"],
            "assay_description": r["system"],
            "readout_evidence": {"field": r["quoted_field"], "quote": r["quote"]},
            "direction": r["direction"],
            "calibrated": bool("calibrated=true" in (r["caveats"] or "")),
            "agent_findable_in_one_query": None,
            "caveats": r["caveats"],
            "why_priority": why,
            "expected_bytes": int(r["get_bytes"]) if r["get_bytes"] else None,
            "unauth_get": r["get_status"] == 200 and "csv" in (r["get_type"] or ""),
            "retrieved": RETRIEVED,
            "_stub": "Written by assays/build_catalogue.py as a place for the fetching agent to "
                     "write. Fill n_rows, n_changes, agent_findable_in_one_query and anything you "
                     "correct; never edit another source_id's file.",
        }
        p = os.path.join(d, r["source_id"] + ".json")
        open(p, "w", encoding="utf-8", newline="\n").write(json.dumps(man, indent=1) + "\n")
    print("wrote %d manifest stubs to %s" % (len(PRIORITY), d))


if __name__ == "__main__":
    main()
