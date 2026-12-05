"""T3-Q3 route bank builder. Track 3, Queen 3: the real molecular routes from a damaged
protein to a cell that disappears from a pooled screen, and the look-alikes that are not death.

Run:  python -P T3-Q3-build_route_bank.py <outdir>
      (outdir defaults to the directory this file sits in)

Emits, all under <outdir>:
  T3-Q3-routes/T3-Q3-<id>-<slug>.json   one file per route, against T3-Q3-SCHEMA.md
  T3-Q3-lookalike-audit.csv             per route: does the bank name an observable that
                                        separates it from slower division, and can the box buy it
  T3-Q3-nccd2018-vocabulary.csv         the independent controlled vocabulary + our coverage
  T3-Q3-panel-node-coverage.csv         which route nodes are measured in our own 47-gene panel
  T3-Q3-sources.csv                     every source, with PMID, DOI and how it was read

NOTHING in this file is tuned on, or read from, the test box ffff-proto5's private/.
Every number this script prints is a count over the literals below, i.e. a property of this
curation, not of biology.
"""

import csv
import json
import os
import sys

# --------------------------------------------------------------------------------------
# How sources were read. These tags are the project's standing vocabulary (HIERARCHY.md).
#   FULL          the whole record was read
#   PART          named sections were read verbatim
#   ABSTRACT      the PubMed record's title + abstract were read; the full text was NOT opened
#   NOT-OPENED    only the existence and citation of the record is known
#   OWN-REASONING not a literature claim at all: this project's own arithmetic, labelled as such
# Every PMID/DOI below was retrieved from PubMed on 2026-12-02 and the returned title checked
# against the claim. Three identifiers recalled from memory during this unit turned out to point
# at unrelated papers and were discarded; only verified records appear here.
# --------------------------------------------------------------------------------------

SOURCES = {
    "nccd2018": {
        "citation": "Galluzzi L, Vitale I, Aaronson SA, et al. Molecular mechanisms of cell death: "
                    "recommendations of the Nomenclature Committee on Cell Death 2018. "
                    "Cell Death Differ. 2018;25(3):486-541.",
        "pmid": "29362479", "doi": "10.1038/s41418-017-0012-4", "pmcid": "PMC5864239",
        "type": "consensus_nomenclature",
        "read_method": "PART",
        "read_note": "PubMed Central full text retrieved; 'Box 1 Operational definitions' read in "
                     "full and quoted verbatim, plus the opening of the 'Intrinsic apoptosis' "
                     "section and the 'Parthanatos' and 'Entotic cell death' sections located by "
                     "string search. The other ~130 kB of the article was not read.",
    },
    "wei2001": {
        "citation": "Wei MC, Zong WX, Cheng EH, et al. Proapoptotic BAX and BAK: a requisite "
                    "gateway to mitochondrial dysfunction and death. Science. 2001;292:727-730.",
        "pmid": "11326099", "doi": "10.1126/science.1059108", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "ABSTRACT only. FULL TEXT NOT-OPENED 2026-12-05 (D-264): the PMC deposit "
                     "PMC3049805 exists but returns an empty body - 'PMC sent no full text... Some "
                     "publishers do not let PMC give out their full text as XML' - so nothing "
                     "beyond the abstract has been read, and the method stays ABSTRACT. TWO "
                     "THINGS THE ABSTRACT SETTLES. (1) It DOES state the activation mechanism, "
                     "not merely necessity: 'tBID, the caspase-activated form of a BH3-domain-"
                     "only BCL-2 family member, TRIGGERS THE HOMOOLIGOMERIZATION of multidomain "
                     "conserved proapoptotic family members BAK or BAX, resulting in the release "
                     "of cytochrome c'. So R01.S1's relation is supported AT ABSTRACT LEVEL, and "
                     "the older note calling this 'necessity, not activation' UNDERSTATED the "
                     "record. (2) Its tested stimuli are exactly: 'staurosporine, ultraviolet "
                     "radiation, growth factor deprivation, etoposide, and the endoplasmic "
                     "reticulum stress stimuli thapsigargin and tunicamycin'. NO ROS AGENT "
                     "APPEARS IN THAT LIST, which is why R01.S1's from_molecule no longer claims "
                     "ROS on this source. "
                     "Original note follows. PubMed abstract. States cells lacking both Bax and Bak are completely "
                     "resistant to tBID-induced cytochrome c release and apoptosis. Mouse cells.",
    },
    "yang1997": {
        "citation": "Yang J, Liu X, Bhalla K, et al. Prevention of apoptosis by Bcl-2: release of "
                    "cytochrome c from mitochondria blocked. Science. 1997;275:1129-1132.",
        "pmid": "9027314", "doi": "10.1126/science.275.5303.1129", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Cytosolic cytochrome c rises and mitochondrial falls during "
                     "apoptosis; Bcl-2 overexpression blocks the efflux. HL-60 and HeLa cells.",
    },
    "zou1997": {
        "citation": "Zou H, Henzel WJ, Liu X, Lutschg A, Wang X. Apaf-1, a human protein homologous "
                    "to C. elegans CED-4, participates in cytochrome c-dependent activation of "
                    "caspase-3. Cell. 1997;90:405-413.",
        "pmid": "9267021", "doi": "10.1016/s0092-8674(00)80501-2", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Cytochrome c binds Apaf-1. HeLa cytosol.",
    },
    "li1997": {
        "citation": "Li P, Nijhawan D, Budihardjo I, et al. Cytochrome c and dATP-dependent "
                    "formation of Apaf-1/caspase-9 complex initiates an apoptotic protease "
                    "cascade. Cell. 1997;91:479-489.",
        "pmid": "9390557", "doi": "10.1016/s0092-8674(00)80434-1", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Caspase-9 and Apaf-1 bind via their CARD domains in the "
                     "presence of cytochrome c and dATP; activated caspase-9 cleaves caspase-3.",
    },
    "slee1999": {
        "citation": "Slee EA, Harte MT, Kluck RM, et al. Ordering the cytochrome c-initiated "
                    "caspase cascade: hierarchical activation of caspases-2, -3, -6, -7, -8 and "
                    "-10 in a caspase-9-dependent manner. J Cell Biol. 1999;144:281-292.",
        "pmid": "9922454", "doi": "10.1083/jcb.144.2.281", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-267): full text via the PMC deposit PMC2132895 - one of "
                     "only 4 of this route pair's 13 sources that HAS a PMC deposit; 47,868 "
                     "characters, targeted extraction of the ordering and feedback passages. "
                     "SUPPORTS THE DIRECTION: caspase-9 'is indispensable for cytochrome "
                     "c-initiated triggering of the death program and occupies an APICAL POINT in "
                     "the caspase cascade'. TWO QUALIFICATIONS THE ABSTRACT DID NOT CARRY. (1) "
                     "DIRECTNESS IS HEDGED IN THE PAPER'S OWN WORDS: caspase-9 is 'necessary for "
                     "the activation (EITHER DIRECTLY OR INDIRECTLY) of caspases-2, -6, -8, and "
                     "-10', and the phrase 'directly cleav' appears 0 times in the full text. (2) "
                     "THERE IS FEEDBACK, which a linear arrow cannot represent: 'although "
                     "caspase-3 was activated downstream of caspase-9 in response to cytochrome c "
                     "as expected, PARTIAL INHIBITION OF CASPASE-9 PROCESSING was observed in "
                     "CASPASE-3-DEPLETED, but not in mock-depleted, extracts', and "
                     "'reintroduced 35S-labeled caspase-3 was processed less efficiently in "
                     "caspase-3-depleted extracts'. So caspase-3 acts BACK on caspase-9 "
                     "processing. Cell-free extracts, Jurkat. "
                     "Original ABSTRACT note follows. Caspase-9 depletion abrogates cytochrome "
                     "c-inducible activation of caspases-2,-3,-6,-7,-8,-10; caspase-3 is required "
                     "for four of them.",
    },
    "enari1998": {
        "citation": "Enari M, Sakahira H, Yokoyama H, Okawa K, Iwamatsu A, Nagata S. A "
                    "caspase-activated DNase that degrades DNA during apoptosis, and its "
                    "inhibitor ICAD. Nature. 1998;391:43-50.",
        "pmid": "9422506", "doi": "10.1038/34112", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Caspase-3 cleaves ICAD, releasing CAD, which enters the "
                     "nucleus and degrades chromosomal DNA. Mouse lymphoma, COS cells.",
    },
    "certo2006": {
        "citation": "Certo M, Del Gaizo Moore V, Nishino M, et al. Mitochondria primed by death "
                    "signals determine cellular addiction to antiapoptotic BCL-2 family members. "
                    "Cancer Cell. 2006;9:351-365.",
        "pmid": "16697956", "doi": "10.1016/j.ccr.2006.03.027", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Defines BH3 profiling and the state 'primed for death', "
                     "which correlates with dependence on an antiapoptotic family member.",
    },
    "kischkel1995": {
        "citation": "Kischkel FC, Hellbardt S, Behrmann I, et al. Cytotoxicity-dependent APO-1 "
                    "(Fas/CD95)-associated proteins form a death-inducing signaling complex (DISC) "
                    "with the receptor. EMBO J. 1995;14:5579-5588.",
        "pmid": "8521815", "doi": "10.1002/j.1460-2075.1995.tb00245.x", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. CAP1-4 associate only with aggregated APO-1/Fas; CAP1/2 are "
                     "phosphorylated MORT1/FADD. Human leukaemic T (HUT78) and B (SKW6.4) lines.",
    },
    "chinnaiyan1995": {
        "citation": "Chinnaiyan AM, O'Rourke K, Tewari M, Dixit VM. FADD, a novel death "
                    "domain-containing protein, interacts with the death domain of Fas and "
                    "initiates apoptosis. Cell. 1995;81:505-512.",
        "pmid": "7538907", "doi": "10.1016/0092-8674(95)90071-3", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. FADD binds the Fas death domain; a point mutation "
                     "analogous to lpr abolishes binding. MCF7 and BJAB cells.",
    },
    "boldin1996": {
        "citation": "Boldin MP, Goncharov TM, Goltsev YV, Wallach D. Involvement of MACH, a novel "
                    "MORT1/FADD-interacting protease, in Fas/APO-1- and TNF receptor-induced cell "
                    "death. Cell. 1996;85:803-815.",
        "pmid": "8681376", "doi": "10.1016/s0092-8674(00)81265-9", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. MACH (caspase-8) binds MORT1/FADD and is the most upstream "
                     "enzymatic component of Fas- and p55-TNFR-induced death.",
    },
    "wiley1995": {
        "citation": "Wiley SR, Schooley K, Smolak PJ, et al. Identification and characterization "
                    "of a new member of the TNF family that induces apoptosis. Immunity. "
                    "1995;3:673-682.",
        "pmid": "8777713", "doi": "10.1016/1074-7613(95)90057-8", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Identifies TRAIL (gene TNFSF10); picomolar soluble TRAIL "
                     "rapidly induces apoptosis in many transformed lines. Receptor not named here.",
    },
    "li1998": {
        "citation": "Li H, Zhu H, Xu CJ, Yuan J. Cleavage of BID by caspase 8 mediates the "
                    "mitochondrial damage in the Fas pathway of apoptosis. Cell. 1998;94:491-501.",
        "pmid": "9727492", "doi": "10.1016/s0092-8674(00)81590-1", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Truncated BID translocates to mitochondria and releases "
                     "cytochrome c; BCL-xL coexpression blocks it. This is the arrow that joins "
                     "the extrinsic route to the intrinsic one.",
    },
    "canman1998": {
        "citation": "Canman CE, Lim DS, Cimprich KA, et al. Activation of the ATM kinase by "
                    "ionizing radiation and phosphorylation of p53. Science. 1998;281:1677-1679.",
        "pmid": "9733515", "doi": "10.1126/science.281.5383.1677", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Immunoprecipitated ATM phosphorylates p53 on serine-15; "
                     "ionizing radiation enhances this activity.",
    },
    "nakano2001": {
        "citation": "Nakano K, Vousden KH. PUMA, a novel proapoptotic gene, is induced by p53. "
                    "Mol Cell. 2001;7:683-694.",
        "pmid": "11463392", "doi": "10.1016/s1097-2765(01)00214-3", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. PUMA is a p53 target encoding BH3-domain proteins that bind "
                     "Bcl-2, localise to mitochondria and induce cytochrome c release.",
    },
    "oda2000": {
        "citation": "Oda E, Ohki R, Murasawa H, et al. Noxa, a BH3-only member of the Bcl-2 family "
                    "and candidate mediator of p53-induced apoptosis. Science. 2000;288:1053-1058.",
        "pmid": "10807576", "doi": "10.1126/science.288.5468.1053", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Noxa (gene PMAIP1) induction after X-rays is p53-dependent; "
                     "it localises to mitochondria, binds antiapoptotic Bcl-2 members and "
                     "activates caspase-9. Mouse primary cells.",
    },
    "eldeiry1993": {
        "citation": "el-Deiry WS, Tokino T, Velculescu VE, et al. WAF1, a potential mediator of "
                    "p53 tumor suppression. Cell. 1993;75:817-825.",
        "pmid": "8242752", "doi": "10.1016/0092-8674(93)90500-p", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. WAF1 (CDKN1A, p21) is directly induced by p53 through a "
                     "p53-binding site 2.4 kb upstream; its introduction suppresses tumour cell "
                     "growth in culture.",
    },
    "thompson2010": {
        "citation": "Thompson SL, Compton DA. Proliferation of aneuploid human cells is limited by "
                    "a p53-dependent mechanism. J Cell Biol. 2010;188:369-381.",
        "pmid": "20123995", "doi": "10.1083/jcb.200905057", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-274): full text via the PMC deposit PMC2819684, 47,535 characters. CONFIRMED WITH A STRONG INTERNAL CONTROL the abstract note did not carry: missegregation was induced by monastrol washout, then 'Staining intensities for both p53 and p21 were LOW in HCT116 cells that segregated the marked chromosome NORMALLY but were ELEVATED in cells that MISSEGREGATED the marked chromosome' - a within-population comparison, so the effect is not a drug artefact. THE TITLE CONFIRMS THIS IS ARREST AND NOT DEATH: 'Proliferation of aneuploid human cells is LIMITED by a p53-dependent mechanism'. A control also rules out a washout artefact: 'the initial drug washout step does not impair subsequent colony growth'. CELL LINE: HCT116, not our panel." 
                     "Original ABSTRACT note follows. PubMed abstract. Chromosome missegregation in diploid human cells causes a "
                     "cell-cycle delay with nuclear p53 and p21; deleting TP53 permits aneuploid "
                     "cells to accumulate. Note this is ARREST, not death.",
    },
    "holler2000": {
        "citation": "Holler N, Zaru R, Micheau O, et al. Fas triggers an alternative, "
                    "caspase-8-independent cell death pathway using the kinase RIP as effector "
                    "molecule. Nat Immunol. 2000;1:489-495.",
        "pmid": "11101870", "doi": "10.1038/82732", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. With caspases inhibited, Fas kills primary T cells with "
                     "necrotic morphology and no cytochrome c release; the death needs FADD and "
                     "RIP, and RIP's own kinase activity.",
    },
    "cho2009": {
        "citation": "Cho YS, Challa S, Moquin D, et al. Phosphorylation-driven assembly of the "
                    "RIP1-RIP3 complex regulates programmed necrosis and virus-induced "
                    "inflammation. Cell. 2009;137:1112-1123.",
        "pmid": "19524513", "doi": "10.1016/j.cell.2009.05.037", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-272): full text via the PMC deposit PMC2727676, 32,630 "
                     "characters, targeted extraction of the kinase-direction and complex "
                     "passages. OUR ARROW'S DIRECTION IS CORRECT AND THE PAPER IS EXPLICIT: 'RIP3 "
                     "acts upstream to phosphorylate RIP1, which in turn mediates downstream RIP3 "
                     "phosphorylation. Both RIP3 and the kinase activity of RIP1 are essential "
                     "for stable formation of the RIP1-RIP3 pro-necrotic complex'. THE IN VITRO "
                     "ASSAY SETTLES DIRECTIONALITY: 'WT-RIP3 phosphorylated KDRIP1 to a level "
                     "comparable to that achieved via RIP1 autophosphorylation. In contrast, "
                     "although WT-RIP1 could undergo autophosphorylation, IT DID NOT "
                     "PHOSPHORYLATE KD-RIP3'. THREE THINGS THE ABSTRACT DID NOT CARRY. (1) It is "
                     "MUTUAL, not linear - RIP3 phosphorylates RIP1 'which in turn mediates "
                     "downstream RIP3 phosphorylation', a second feedback loop this chain-shaped "
                     "bank cannot express (see D-267). (2) The paper hedges its own strength: "
                     "'the level of RIP3-mediated RIP1 phosphorylation was weak, suggesting that "
                     "other kinases might be involved'. (3) SCOPE: the in vivo arm is vaccinia "
                     "virus infection - the complex 'was specifically induced in the liver upon "
                     "vaccinia virus (VV) infection' and 'RIP3-/- mice failed to initiate "
                     "virus-induced tissue necrosis' - so the organism-level evidence is viral, "
                     "not general. "
                     "Original ABSTRACT note follows. RIP3 is required for TNF-induced programmed "
                     "necrosis and regulates necrosis-specific RIP1 phosphorylation.",
    },
    "sun2012": {
        "citation": "Sun L, Wang H, Wang Z, et al. Mixed lineage kinase domain-like protein "
                    "mediates necrosis signaling downstream of RIP3 kinase. Cell. 2012;148:213-227.",
        "pmid": "22265413", "doi": "10.1016/j.cell.2011.11.031", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. MLKL is phosphorylated by RIP3 at Thr357/Ser358 and these "
                     "events are critical for necrosis; necrosulfonamide blocks it.",
    },
    "koo2015": {
        "citation": "Koo GB, Morgan MJ, Lee DG, et al. Methylation-dependent loss of RIP3 "
                    "expression in cancer represses programmed necrosis in response to "
                    "chemotherapeutics. Cell Res. 2015;25:707-725.",
        "pmid": "25952668", "doi": "10.1038/cr.2015.56", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. RIP3 expression is often silenced in cancer cells by "
                     "genomic methylation near its transcriptional start site, so RIP3-dependent "
                     "MLKL activation is largely repressed. The abstract does NOT name our lines.",
    },
    "martinon2002": {
        "citation": "Martinon F, Burns K, Tschopp J. The inflammasome: a molecular platform "
                    "triggering activation of inflammatory caspases and processing of proIL-beta. "
                    "Mol Cell. 2002;10:417-426.",
        "pmid": "12191486", "doi": "10.1016/s1097-2765(02)00599-3", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Identifies the inflammasome: caspase-1, caspase-5, "
                     "Pycard/ASC and NALP1. THP-1 (myeloid) cells.",
    },
    "shi2015": {
        "citation": "Shi J, Zhao Y, Wang K, et al. Cleavage of GSDMD by inflammatory caspases "
                    "determines pyroptotic cell death. Nature. 2015;526:660-665.",
        "pmid": "26375003", "doi": "10.1038/nature15514", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Caspase-1 and caspase-4/5/11 cleave the linker between "
                     "GSDMD's gasdermin-N and gasdermin-C domains; the released N domain has "
                     "intrinsic pyroptosis-inducing activity. Mouse bone-marrow macrophages.",
    },
    "ding2016": {
        "citation": "Ding J, Wang K, Liu W, et al. Pore-forming activity and structural "
                    "autoinhibition of the gasdermin family. Nature. 2016;535:111-116.",
        "pmid": "27281216", "doi": "10.1038/nature18590", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Gasdermin-N binds phosphoinositides and cardiolipin and "
                     "forms pores of 10-14 nm inner diameter with 16 protomers; pore formation is "
                     "required for pyroptosis.",
    },
    "dixon2012": {
        "citation": "Dixon SJ, Lemberg KM, Lamprecht MR, et al. Ferroptosis: an iron-dependent "
                    "form of nonapoptotic cell death. Cell. 2012;149:1060-1072.",
        "pmid": "22632970", "doi": "10.1016/j.cell.2012.03.042", "type": "primary_research",
        "read_method": "FULL",
        "read_note": "FULL TEXT read 2026-12-05 via the PMC deposit PMC3367386 (the Elsevier site "
                     "bars text and data mining, so the publisher's own copy was not fetched). "
                     "Establishes: system xc- is a disulfide-linked SLC7A11/SLC3A2 heterodimer; "
                     "erastin abolished Na+-independent [14C]-cystine uptake; blocking system xc- "
                     "inhibits cysteine-dependent glutathione synthesis; iron but NOT Cu2+, Mn2+, "
                     "Ni2+ or Co2+ potentiated the death, and DFO suppressed both ROS and death. "
                     "TWO THINGS THE ABSTRACT DID NOT SHOW. (1) Erastin's affinity target is "
                     "SLC7A5, and it 'interferes with cystine uptake by the SLC3A2/SLC7A11 "
                     "complex in trans' - the inhibition is INDIRECT. (2) The paper does NOT "
                     "establish how iron acts: 'The specific role of iron in ferroptosis remains "
                     "unclear', and ferroptosis 'cannot be explained by a simple increase in "
                     "H2O2-dependent, iron-catalyzed ROS production (i.e. Fenton chemistry)'. It "
                     "claims only 'the overwhelming, iron-dependent accumulation of lethal lipid "
                     "ROS' and 'one or more iron-dependent enzymes'. See D-259.",
    },
    "yang2014": {
        "citation": "Yang WS, SriRamaratnam R, Welsch ME, et al. Regulation of ferroptotic cancer "
                    "cell death by GPX4. Cell. 2014;156:317-331.",
        "pmid": "24439385", "doi": "10.1016/j.cell.2013.12.010", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-263): full text via the PMC deposit PMC4076414 (Elsevier "
                     "bars text and data mining, so the publisher's copy was not fetched); 48,987 "
                     "characters, targeted extraction of the mechanism and specificity passages, "
                     "hence PART not FULL. IT IS STRONGER THAN THE ABSTRACT SHOWED. (1) GPX4 "
                     "among its siblings: 'There are eight isoforms of GPXs in humans... In BJeLR "
                     "cells, six GPX isoforms are expressed (GPX1, GPX2, GPX3, GPX4, GPX7, and "
                     "GPX8)... Knockdown of each isoform affected cell viability to varying "
                     "levels; however, GPX4 knockdown was the most lethal' - so the alternative "
                     "was TESTED, not assumed. (2) A GPX4-exclusive enzymatic assay: "
                     "'7alpha-cholesterol-OOH is a specific substrate for GPX4; no other GPX "
                     "enzyme can catalyze the reduction of 7alpha-cholesterol-OOH'. (3) The "
                     "abstract's 'directly inhibited' is COVALENT: '(1S, 3R)-RSL3 covalently "
                     "binds to one or more proteins', targeting 'an enzyme with a nucleophilic "
                     "active site, such as serine, threonine, cysteine, or selenocysteine' - and "
                     "GPX4's active site is a selenocysteine. The phrase 'directly inhibit' "
                     "appears 0 times in the full text. "
                     "Original ABSTRACT note follows. PubMed abstract. GPX4 over- and under-expression modulates the lethality of "
                     "12 ferroptosis inducers but not 11 other lethal compounds; sensitivity was "
                     "profiled across 177 cancer cell lines.",
    },
    "kagan2017": {
        "citation": "Kagan VE, Mao G, Qu F, et al. (Doll S, co-author). Oxidized arachidonic and "
                    "adrenic PEs navigate cells to ferroptosis. Nat Chem Biol. 2017;13:81-90.",
        "pmid": "27842066", "doi": "10.1038/nchembio.2238", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-262): full text obtained via the PMC deposit PMC5506843 "
                     "(nature.com redirects automated clients, so the publisher's copy was not "
                     "fetched); 65,195 characters, read by targeted extraction of the passages on "
                     "mechanism rather than end to end - hence PART, not FULL. WHAT IT "
                     "ESTABLISHES: 'lipoxygenases (LOX), among other iron-containing sources of "
                     "oxidation, can directly oxidize AA- and adrenoyl(AdA)-phosphatidyl"
                     "ethanolamines (PE) into ferroptotic signals facilitated by ACSL4-driven "
                     "esterification'; 'A highly organized oxygenation center in the "
                     "ER-associated compartment'; 'inhibitors of LOX but not COX or CYP450 were "
                     "effective'. WHAT IT DOES NOT SAY, checked by search over the full text: "
                     "ZERO instances of 'propagat', 'chain reaction', 'Fenton' or "
                     "'non-enzymatic'. It explicitly contrasts regio-specific enzymatic products "
                     "with 'random hydroperoxides as side reaction products', noting radical "
                     "scavengers act better on the random ones. So the death signal here is "
                     "ENZYMATIC and species-specific, not a propagating radical chain. "
                     "Original ABSTRACT note follows. PubMed abstract. Oxidation in ferroptosis occurs on phosphatidylethanolamines "
                     "carrying arachidonoyl or adrenoyl chains; blocking ACSL4 rescues. Note the "
                     "first author is Kagan, not Doll: the paper often cited as 'Doll 2017' in "
                     "this field is a different Nat Chem Biol record (PMID 27842070).",
    },
    "ohgami2005": {
        "citation": "Ohgami RS, Campagna DR, Greer EL, et al. Identification of a ferrireductase "
                    "required for efficient transferrin-dependent iron uptake in erythroid cells. "
                    "Nat Genet. 2005;37:1264-1269.",
        "pmid": "16227996", "doi": "10.1038/ng1658", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Steap3 is an endosomal ferrireductase that colocalises with "
                     "the transferrin cycle endosome and is required for efficient "
                     "transferrin-dependent iron uptake. Mouse erythroid cells.",
    },
    "zhang2020": {
        "citation": "Zhang Z, Guo M, Shen M, et al. The BRD7-P53-SLC25A28 axis regulates "
                    "ferroptosis in hepatic stellate cells. Redox Biol. 2020;36:101619.",
        "pmid": "32863216", "doi": "10.1016/j.redox.2020.101619", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-274): full text via the PMC deposit PMC7330619, 73,242 characters. CONFIRMED, WITH TWO THINGS THE ABSTRACT NOTE DID NOT CARRY. (1) THE PAPER HEDGES ITSELF: its own summary figure legend reads 'The BRD7-P53-SLC25A28 axis MAY regulate ferroptosis in hepatic stellate cells' - 'may', in the authors' own framing of their model. (2) OUR ARROW OMITS AN UPSTREAM STEP: the cascade is 'Xc- inhibition-, GPX4 inhibition-, and GSH depletion-mediated BRD7 UPREGULATION triggers p53 mitochondrial translocation via direct binding with N-terminal transactivation domain' - so BRD7 sits upstream of the mitochondrial p53 our step starts from, and the trigger is the same xc-/GPX4/GSH axis as R07.S1 and R07.S2, which makes this a branch of that route rather than an independent entry. IN VIVO SYSTEM: bile-duct-ligation mouse liver fibrosis with vitamin-A-liposome shRNA delivery - a specific disease model, and still hepatic stellate cells, not our lines." 
                     "Original ABSTRACT note follows. PubMed abstract. Mitochondrial p53 binds SLC25A28 and raises its activity, "
                     "accumulating redox-active iron and driving ferroptosis. Hepatic stellate "
                     "cells, NOT any of our five lines.",
    },
    "sun2016": {
        "citation": "Sun X, Niu X, Chen R, et al. Metallothionein-1G facilitates sorafenib "
                    "resistance through inhibition of ferroptosis. Hepatology. 2016;64:488-500.",
        "pmid": "27015352", "doi": "10.1002/hep.28574", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-273): full text via the PMC deposit PMC4956496, 30,583 "
                     "characters. CONFIRMED and sharpened on two points. (1) SPECIFICITY AMONG "
                     "THE FAMILY: 'upregulation of MT-1G (BUT NOT OTHER MTs) contributes to "
                     "sorafenib resistance through inhibition of ferroptosis' - so the effect is "
                     "MT-1G-specific among metallothioneins, which the abstract-level note did "
                     "not carry. (2) THE DIRECTION IS THERAPEUTIC, not merely mechanistic: "
                     "'inhibition of MT-1G expression and activity in vitro and in vivo ENHANCES "
                     "THE ANTICANCER ACTIVITY OF SORAFENIB'. The entire record is framed as a "
                     "drug-resistance mechanism in hepatocellular carcinoma under sorafenib, a "
                     "Raf and receptor-tyrosine-kinase inhibitor - so the context is a specific "
                     "drug in a specific tumour type, and remains NOT our lines. "
                     "Original ABSTRACT note follows. NFE2L2 (NRF2) activation is essential for "
                     "MT-1G induction, and MT-1G knockdown increases lipid peroxidation and "
                     "ferroptosis. Hepatocellular carcinoma cells, NOT our lines.",
    },
    "kobayashi2004": {
        "citation": "Kobayashi A, Kang MI, Okawa H, et al. Oxidative stress sensor Keap1 functions "
                    "as an adaptor for Cul3-based E3 ligase to regulate proteasomal degradation of "
                    "Nrf2. Mol Cell Biol. 2004;24:7130-7139.",
        "pmid": "15282312", "doi": None, "type": "primary_research",
        "read_method": "NOT-OPENED",
        "read_note": "Found by PubMed search on the stated title; the record's metadata was NOT "
                     "retrieved and the abstract was NOT read in this unit. The CUL3-KEAP1-NFE2L2 "
                     "arrow therefore rests on a citation only and must be re-read before use.",
    },
    "liu2013": {
        "citation": "Liu Y, Shoji-Kawata S, Sumpter RM, et al. Autosis is a Na+,K+-ATPase-regulated "
                    "form of cell death triggered by autophagy-inducing peptides, starvation, and "
                    "hypoxia-ischemia. Proc Natl Acad Sci U S A. 2013;110:20364-20371.",
        "pmid": "24277826", "doi": "10.1073/pnas.1319661110", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "ABSTRACT and title. Tat-Beclin 1 causes death blocked by autophagy "
                     "inhibition but not by apoptosis or necroptosis inhibition; cardiac "
                     "glycosides and knockdown of the Na+,K+-ATPase alpha-1 subunit block it. "
                     "HeLa, rat neurons. ADDED 2026-12-05 (D-266): this note used to stop there, "
                     "and so recorded only ONE of the three triggers R08.S1 claims - though the "
                     "citation field beside it carries the title, which names all three, so the "
                     "support was always in the step record. Making it explicit: the abstract "
                     "gives 'a subpopulation of nutrient-STARVED cells in vitro' and 'hippocampal "
                     "neurons of neonatal rats subjected to cerebral HYPOXIA-ISCHEMIA in vivo'. "
                     "SCOPE LIMIT FOR R08.S3, which the old note did omit outright: knockdown of "
                     "the alpha-1 subunit 'blocks PEPTIDE AND STARVATION-INDUCED autosis in "
                     "vitro' - two of the three triggers, not all three - while the cardiac "
                     "glycosides are the ones shown to act 'in vitro and in vivo'. No full text "
                     "opened; read method stays ABSTRACT.",
    },
    "yu2002": {
        "citation": "Yu SW, Wang H, Poitras MF, et al. Mediation of poly(ADP-ribose) "
                    "polymerase-1-dependent cell death by apoptosis-inducing factor. Science. "
                    "2002;297:259-263.",
        "pmid": "12114629", "doi": "10.1126/science.1072221", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. PARP-1 activation is required for AIF translocation from "
                     "mitochondria to nucleus and the death is caspase-independent. Mouse neurons.",
    },
    "baines2005": {
        "citation": "Baines CP, Kaiser RA, Purcell NH, et al. Loss of cyclophilin D reveals a "
                    "critical role for mitochondrial permeability transition in cell death. "
                    "Nature. 2005;434:658-662.",
        "pmid": "15800627", "doi": "10.1038/nature03434", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Ppif (cyclophilin D) null cells resist Ca2+-overload and "
                     "oxidative-stress death but NOT staurosporine or TNF-alpha death, so the MPT "
                     "route is separable from the BCL2-family route. Mouse.",
    },
    "overholtzer2007": {
        "citation": "Overholtzer M, Mailleux AA, Mouneimne G, et al. A nonapoptotic cell death "
                    "process, entosis, that occurs by cell-in-cell invasion. Cell. 2007;131:966-979.",
        "pmid": "18045538", "doi": "10.1016/j.cell.2007.10.040", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Matrix-detached epithelial cells invade neighbours; the "
                     "internalised live cell is then degraded by lysosomal enzymes or released. "
                     "Driven by adherens-junction compaction force without integrin engagement.",
    },
    "frisch1994": {
        "citation": "Frisch SM, Francis H. Disruption of epithelial cell-matrix interactions "
                    "induces apoptosis. J Cell Biol. 1994;124:619-626.",
        "pmid": "8106557", "doi": "10.1083/jcb.124.4.619", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-273): full text via the PMC deposit PMC2119917, 41,846 "
                     "characters. The abstract-level note below is CONFIRMED VERBATIM and its "
                     "consequence for this box is severe. The record: 'Cellular sensitivity to "
                     "anoikis was apparently regulated: (a) anoikis DID NOT OCCUR IN NORMAL "
                     "FIBROBLASTS; (b) IT WAS ABROGATED IN EPITHELIAL CELLS BY TRANSFORMATION "
                     "WITH v-Ha-ras, v-src, or treatment with phorbol ester; (c) sensitivity to "
                     "anoikis was CONFERRED upon HT1080 cells or v-Ha-ras-transformed MDCK cells "
                     "by REVERSE-TRANSFORMATION with adenovirus E1a; (d) anoikis in MDCK cells "
                     "was alleviated by the motility factor, scatter factor'. "
                     "WHY THIS MATTERS HERE: every line in our panel (HAP1, OVCAR8, MELJUSO, "
                     "A375, HA1E) is transformed or immortalised, and this record says "
                     "transformation ABROGATES anoikis. So R13 may be inapplicable to our entire "
                     "panel, and the record says so directly rather than by inference. The E1a "
                     "arm is the positive control that makes this a statement about "
                     "TRANSFORMATION STATE rather than about cell identity. "
                     "ALSO, and our step does not say it: 'Overexpression of bcl-2 protected "
                     "cells against anoikis' - which couples this route to R01's BCL2-family "
                     "machinery. "
                     "Original ABSTRACT note follows. Names anoikis; bcl-2 overexpression "
                     "protects; normal fibroblasts do not undergo it and ras/src transformation "
                     "abrogates it.",
    },
    "hanna2021": {
        "citation": "Hanna RE, Hegde M, Fagre CR, et al. Massively parallel assessment of human "
                    "variants with base editor screens. Cell. 2021;184:1064-1080.e20.",
        "pmid": "33606977", "doi": "10.1016/j.cell.2021.01.012", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. The source of our own log fold change table. It describes "
                     "'CRISPR-Cas9 cytosine base editors in pooled screens', benchmarked in "
                     "'positive and negative selection screens'. The abstract names NO cell-death "
                     "readout of any kind: the measurement is sgRNA abundance under selection.",
    },
    "hart2015": {
        "citation": "Hart T, Chandrashekhar M, Aregger M, et al. High-resolution CRISPR screens "
                    "reveal fitness genes and genotype-specific cancer liabilities. Cell. "
                    "2015;163:1515-1526.",
        "pmid": "26627737", "doi": "10.1016/j.cell.2015.11.015", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. The quantity a pooled dropout screen reports is called a "
                     "FITNESS effect throughout ('core fitness genes', 'context-dependent fitness "
                     "genes'). The abstract names no death-route readout.",
    },
    "forcina2017": {
        "citation": "Forcina GC, Conlon M, Wells A, Cao JY, Dixon SJ. Systematic quantification of "
                    "population cell death kinetics in mammalian cells. Cell Syst. 2017;4:600-610.e6.",
        "pmid": "28601558", "doi": "10.1016/j.cels.2017.05.002", "type": "primary_research",
        "read_method": "PART",
        "read_note": "PART, 2026-12-05 (D-274): full text via the PMC deposit PMC5509363, 67,545 characters. OUR CLAIM IS NEAR-VERBATIM FROM THE RECORD: the method STACK 'uses live and dead cell markers, high-throughput time-lapse imaging and mathematical modeling to capture the kinetics of cell death'. AND THE PAPER'S MOTIVATION IS EXACTLY L03's PREMISE, which the abstract note did not carry: 'cell death is not examined directly, but rather using bulk biochemical measures of overall population metabolic activity or DNA content. These methods are fast and inexpensive, but SUBJECT TO TECHNICAL CONFOUNDS that can interfere with the analysis of cell death'. A pooled barcode count is such a bulk measure, so this record supports L03 by construction rather than by analogy. Two human cancer lines, 1,800+ compounds." 
                     "Original ABSTRACT note follows. PubMed abstract. To measure cell DEATH as distinct from growth the authors "
                     "needed live and dead cell markers, high-throughput time-lapse imaging and a "
                     "mathematical model (STACK). This is the cost of the observable our box "
                     "does not sell.",
    },
    "dimri1995": {
        "citation": "Dimri GP, Lee X, Basile G, et al. A biomarker that identifies senescent human "
                    "cells in culture and in aging skin in vivo. Proc Natl Acad Sci U S A. "
                    "1995;92:9363-9367.",
        "pmid": "7568133", "doi": "10.1073/pnas.92.20.9363", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. A beta-galactosidase detectable at pH 6 marks senescent but "
                     "not presenescent, not quiescent and not terminally differentiated cells. "
                     "This single record gives an observable that separates senescence from both "
                     "quiescence and differentiation.",
    },
    "lane1979": {
        "citation": "Lane DP, Crawford LV. T antigen is bound to a host protein in SV40-transformed "
                    "cells. Nature. 1979;278:261-263.",
        "pmid": "218111", "doi": None, "type": "primary_research",
        "read_method": "NOT-OPENED",
        "read_note": "Located by PubMed search on the stated title; the metadata was NOT retrieved "
                     "and neither abstract nor full text was read in this unit. Cited only as the "
                     "origin of the large-T/p53 association claim, which must be re-read before "
                     "any conclusion rests on it.",
    },
    "mietz1992": {
        "citation": "Mietz JA, Unger T, Huibregtse JM, Howley PM. The transcriptional "
                    "transactivation function of wild-type p53 is inhibited by SV40 large T "
                    "antigen and by HPV-16 E6 oncoprotein. EMBO J. 1992;11:5013-5020.",
        "pmid": "1464323", "doi": None, "type": "primary_research",
        "read_method": "NOT-OPENED",
        "read_note": "Located by PubMed search; metadata NOT retrieved, title as rendered here is "
                     "from the search query and must be confirmed against the record before use. "
                     "This is the functional claim behind the HA1E p53 veto and it is the weakest "
                     "link in that veto.",
    },
    "cellosaurus_ha1e": {
        "citation": "Cellosaurus entry HA1E, accession CVCL_VU89 (SIB Swiss Institute of "
                    "Bioinformatics). Read 2026-12-02.",
        "url": "https://www.cellosaurus.org/CVCL_VU89", "type": "database_record",
        "read_method": "FULL",
        "read_note": "Page read in full. Parent CVCL_C9AK (HA1); tissue kidney; age at sampling "
                     "fetal; category 'Transformed cell line'; integrated genes by transfection: "
                     "human TERT, SV40 large T antigen (UniProt P03070), hph, neo. The page has NO "
                     "TP53 field and makes no p53 statement.",
    },
    "cellosaurus_hap1": {
        "citation": "Cellosaurus entry HAP1, accession CVCL_Y019. Read 2026-12-02.",
        "url": "https://www.cellosaurus.org/CVCL_Y019", "type": "database_record",
        "read_method": "PART",
        "read_note": "First 100,000 of 339,087 characters read. Parent CVCL_A426 (KBM-7); disease "
                     "chronic myelogenous leukaemia, BCR-ABL1 positive; bone marrow; haploid "
                     "karyotype group. TP53 variation listed: p.Ser215Gly (c.643A>G), "
                     "ClinVar VCV000265337, zygosity hemizygous, inherited from KBM-7.",
    },
    "cellosaurus_a375": {
        "citation": "Cellosaurus entry A-375, accession CVCL_0132. Read 2026-12-02.",
        "url": "https://www.cellosaurus.org/CVCL_0132", "type": "database_record",
        "read_method": "FULL",
        "read_note": "Amelanotic melanoma, leg skin. Variations listed: BRAF p.Val600Glu "
                     "homozygous, two CDKN2A nonsense alleles homozygous, TERT promoter C250T. "
                     "NO TP53 variation and NO p53 status is listed: the record is SILENT on p53, "
                     "which is not evidence that p53 is intact.",
    },
    "cellosaurus_ovcar8": {
        "citation": "Cellosaurus entry OVCAR-8, accession CVCL_1629. Read 2026-12-02.",
        "url": "https://www.cellosaurus.org/CVCL_1629", "type": "database_record",
        "read_method": "FULL",
        "read_note": "High-grade ovarian serous adenocarcinoma. TP53 variation listed: "
                     "c.376-1G>A (p.Tyr126_Lys132del, c.376_396del21), zygosity HOMOZYGOUS, "
                     "note 'Splice acceptor mutation'.",
    },
    "cellosaurus_meljuso": {
        "citation": "Cellosaurus entry Mel JuSo, accession CVCL_1403. Read 2026-12-02.",
        "url": "https://www.cellosaurus.org/CVCL_1403", "type": "database_record",
        "read_method": "FULL",
        "read_note": "Cutaneous melanoma, skin. The page has NO TP53 variation or status field: "
                     "silent on p53.",
    },
    "d018": {
        "citation": "This project's own DECISIONS.md D-018 (2026-12-01): a base-editing screen "
                    "measures barcode depletion, which can arise from apoptosis, another death "
                    "route, slower division, arrest, senescence or differentiation, so the LFC "
                    "table contains no information about which death route was taken.",
        "type": "project_reasoning",
        "read_method": "OWN-REASONING",
        "read_note": "Our own record, read FULL. It is reasoning about the assay, not a cited "
                     "claim, and it is cited here as such. Per the project's standing rule our own "
                     "documents are not sources for facts about the world; they are sources for "
                     "what this project decided.",
    },
    "proto5_menu": {
        "citation": "ffff-proto5 public evidence menu, as implemented in "
                    "starter/sandboxes/ffff-proto5/public.py (PRICES dict and the cost() "
                    "docstring). Read 2026-12-02.",
        "type": "project_artifact",
        "read_method": "PART",
        "read_note": "The PRICES/BASE_EDITING/WHOLE_POSITION block and the cost() docstring were "
                     "read by grep, not the whole file. 13 purchasable items: be_screen; "
                     "be_screen:{A375,HA1E,HAP1,MELJUSO,OVCAR8}; be_guide; assay:abundance; "
                     "assay:activity; assay:binding:BARD1; dms_region:{abundance,activity,"
                     "binding:BARD1}. NOTE: PROTO5-SPEC.md section 2 lists an `edit_efficiency` "
                     "item; the string 'efficien' does not occur in public.py, so that item is "
                     "NOT implemented.",
    },
}

# --------------------------------------------------------------------------------------
# The five cell lines, and what a PRIMARY RECORD actually says about each. This is the
# cell-line switch every route carries. Queen 2 owns the full version (normalised against our
# own screen); this is the citation half only, and it is deliberately thin where the records
# are thin. A record with no field for p53 is SILENT on p53, which is not evidence that p53
# works. Four of the five rows below are such silences or inferences, and the fifth is a
# mutation whose functional consequence we have NOT measured.
# --------------------------------------------------------------------------------------

CELL_LINES = {
    "HAP1": {
        "cellosaurus": "CVCL_Y019",
        "origin": "near-haploid derivative of KBM-7, chronic myelogenous leukaemia (BCR-ABL1 "
                  "positive), bone marrow",
        "tp53_record": "TP53 p.Ser215Gly (c.643A>G), hemizygous, inherited from KBM-7",
        "tp53_source": "cellosaurus_hap1",
        "tp53_functional": "UNKNOWN. Ser215 sits in the DNA-binding core, but the presence of a "
                           "missense allele is not a measurement of lost function, and nothing in "
                           "our data measures p53 activity in HAP1.",
        "p53_routes_verdict": "uncertain",
    },
    "OVCAR8": {
        "cellosaurus": "CVCL_1629",
        "origin": "high-grade ovarian serous adenocarcinoma",
        "tp53_record": "TP53 c.376-1G>A (p.Tyr126_Lys132del), HOMOZYGOUS, splice acceptor mutation",
        "tp53_source": "cellosaurus_ovcar8",
        "tp53_functional": "A homozygous splice-acceptor mutation deleting seven residues of the "
                           "DNA-binding domain is the strongest p53 evidence we have for any line, "
                           "but it is still a genotype, not an assay of p53 output.",
        "p53_routes_verdict": "probably_vetoed",
    },
    "A375": {
        "cellosaurus": "CVCL_0132",
        "origin": "amelanotic melanoma, leg skin; BRAF p.Val600Glu homozygous; CDKN2A nonsense "
                  "homozygous; TERT promoter C250T",
        "tp53_record": "NOT STATED. The Cellosaurus record lists no TP53 variation and no p53 "
                       "status.",
        "tp53_source": "cellosaurus_a375",
        "tp53_functional": "UNKNOWN from the records read here. Widely described in the field as "
                           "TP53 wild type; this unit did not open a record that states it, so the "
                           "claim is NOT made.",
        "p53_routes_verdict": "unknown",
    },
    "MELJUSO": {
        "cellosaurus": "CVCL_1403",
        "origin": "cutaneous melanoma, skin",
        "tp53_record": "NOT STATED. No TP53 field on the record.",
        "tp53_source": "cellosaurus_meljuso",
        "tp53_functional": "UNKNOWN from the records read here.",
        "p53_routes_verdict": "unknown",
    },
    "HA1E": {
        "cellosaurus": "CVCL_VU89",
        "origin": "transformed human fetal kidney epithelium; parent HA1 (CVCL_C9AK); integrated "
                  "by transfection: human TERT and SV40 LARGE T ANTIGEN (UniProt P03070), plus "
                  "hph and neo resistance markers",
        "tp53_record": "NOT STATED as such. The record states SV40 large T antigen is integrated "
                       "and says nothing about p53.",
        "tp53_source": "cellosaurus_ha1e",
        "tp53_functional": "INFERRED, NOT MEASURED: SV40 large T antigen binds p53 (lane1979) and "
                           "inhibits wild-type p53 transactivation (mietz1992). Both of those "
                           "records are tagged NOT-OPENED in this unit, so the inference is a "
                           "two-step chain in which neither step was read. Treat as a hypothesis.",
        "p53_routes_verdict": "probably_vetoed_by_inference",
    },
}

# A correction this unit owes the track. aiscientist/track3-network/KING-PLAN.md, Q2 item 2,
# gives HA1E the accession CVCL_WS52. CVCL_WS52 is a MOUSE embryonic stem line, R1-Oct4-EGFP
# (read FULL, 2026-12-02). HA1E is CVCL_VU89. Any Q2 work keyed to CVCL_WS52 is keyed to the
# wrong organism.
KNOWN_CORRECTIONS = [
    {
        "where": "aiscientist/track3-network/KING-PLAN.md, Q2 'What to curate' item 2",
        "claim": "HA1E CVCL_WS52",
        "finding": "CVCL_WS52 is the mouse embryonic stem cell line R1-Oct4-EGFP. HA1E is "
                   "CVCL_VU89.",
        "how_found": "Cellosaurus pages for both accessions read 2026-12-02 (FULL).",
    },
    {
        "where": "PROTO5-SPEC.md section 2 'The evidence menu'",
        "claim": "an `edit_efficiency` item is on the menu",
        "finding": "The string 'efficien' does not occur in "
                   "starter/sandboxes/ffff-proto5/public.py. The implemented menu has 13 items "
                   "and edit_efficiency is not one of them.",
        "how_found": "grep over public.py, 2026-12-02.",
    },
]

# The box's menu, verbatim keys from public.py. Used to decide `purchasable_in_box` mechanically
# rather than by opinion.
BOX_MENU = [
    "be_screen", "be_screen:A375", "be_screen:HA1E", "be_screen:HAP1", "be_screen:MELJUSO",
    "be_screen:OVCAR8", "be_guide", "assay:abundance", "assay:activity",
    "assay:binding:BARD1", "dms_region:abundance", "dms_region:activity",
    "dms_region:binding:BARD1",
]

# Our own 47-gene panel, from C:\Temp\ffff\curated\per_gene_summary.csv (gene column, read FULL
# by script, 47 rows). Kept here so the node-coverage count is reproducible without that file.
PANEL_47 = [
    "ARNT", "BAK1", "BAX", "BCL2L1", "BCL2L2", "BRCA1", "BRCA2", "CD33", "CD81", "CUL3",
    "EEF2", "ELOF1", "ERBB2", "FAS", "FBXO42", "FOXA2", "HNRNPU", "HPRT1", "HRAS", "ICAM1",
    "KPNB1", "KRAS", "MCL1", "MED12", "NF1", "NF2", "NFE2L2", "NRAS", "NUDT5", "PAX8",
    "PELP1", "PEX10", "PEX6", "PIK3CA", "PMAIP1", "POLR1C", "PSMA6", "RNH1", "RPS20",
    "SF3B1", "SLC25A28", "SNRPD1", "SOX10", "STEAP3", "TFRC", "TNFSF10", "YAP1",
]

SOURCES["deveraux1998"] = {
    "citation": "Deveraux QL, Roy N, Stennicke HR, et al. IAPs block apoptotic events induced by "
                "caspase-8 and cytochrome c by direct inhibition of distinct caspases. "
                "EMBO J. 1998;17:2215-2223.",
    "pmid": "9545235", "doi": "10.1093/emboj/17.8.2215", "type": "primary_research",
    "read_method": "ABSTRACT",
    "read_note": "ABSTRACT. FULL TEXT NOT-OPENED 2026-12-05 (D-270): the PMC deposit PMC1170566 "
                 "exists but returns an empty body - 'PMC sent no full text... Some publishers do "
                 "not let PMC give out their full text as XML'. States that IAPs 'did not prevent "
                 "caspase-8-induced proteolytic activation of pro-caspase-3', i.e. the record "
                 "asserts caspase-8 INDUCES that activation; it does not show the cleavage is "
                 "direct, and the 'directly' in the same sentence belongs to IAP inhibition of "
                 "active caspase-3. The claim is the CONTRAST ARM of an IAP experiment, not this "
                 "paper's subject. Cytosolic extracts.",
}
SOURCES["kingplan_f3"] = {
    "citation": "aiscientist/track3-network/KING-PLAN.md, fact F3: unweighted mean guide-level LFC "
                "over rows with category != 'No Mutation', BE3 screens only, from "
                "C:\\Temp\\ffff\\curated\\guide_lfc.csv.",
    "type": "project_measurement",
    "read_method": "PART",
    "read_note": "Our own computation, read FULL as a table. MEASURE: a per-gene mean that POOLS "
                 "silent, missense, stop-gain, intron, splice and UTR guides, so it is a "
                 "gene-level depletion summary and not a mechanism; per-line screen sensitivity "
                 "is not normalised (EEF2 runs -0.331 in HAP1 to -0.078 in A375). Quoted here "
                 "only as a measured per-line contrast awaiting Queen 2's normalisation.",
}
SOURCES["walczak1997"] = {
    "citation": "Walczak H, et al. TRAIL-R2: a novel apoptosis-mediating receptor for TRAIL. "
                "EMBO J 1997;16(17):5386-97.",
    "pmid": "9311998", "doi": "10.1093/emboj/16.17.5386", "type": "primary_research",
    "read_method": "ABSTRACT",
    "read_note": "ABSTRACT via the PubMed API on 2026-12-05; full text not opened. The abstract "
                 "states that TRAIL binds recombinant cell-surface TRAIL-R2 and that "
                 "TRAIL-induced apoptosis is blocked by a TRAIL-R2 construct, so the arrow is "
                 "supported at the level claimed. It does NOT establish receptor-level "
                 "stoichiometry or which receptor dominates in any of our lines. "
                 "RESTORED TO THE BUILDER 2026-12-05 (D-260): this source existed only in the "
                 "generated JSON, so a rebuild silently reverted the step to unsourced.",
}

SOURCES["quarato2016"] = {
    "citation": "Quarato G, et al. Sequential engagement of distinct MLKL phosphatidylinositol-"
                "binding sites executes necroptosis. Mol Cell 2016;61(4):589-601.",
    "pmid": "26853145", "doi": "10.1016/j.molcel.2016.01.011", "type": "primary_research",
    "read_method": "PART",
    "read_note": "PART, 2026-12-05 (D-272): full text via the PMC deposit PMC4769881, 47,490 "
                 "characters, targeted extraction of the mechanism passages. CORRECTS OUR OWN "
                 "EARLIER NOTE, WHICH MIS-READ A PROBLEM STATEMENT AS A LIMITATION. The abstract "
                 "does say 'How MLKL executes plasma membrane rupture upon phosphorylation by "
                 "RIPK3 remains controversial' - we quoted that correctly - but the NEXT SENTENCE "
                 "is 'Here, we characterize the hierarchical transduction of structural changes "
                 "in MLKL that culminate in necroptosis'. 'Remains controversial' is the problem "
                 "this paper SOLVES, not a hedge on its own result, so the old note understated "
                 "the record. THE MECHANISM IT GIVES: brace-mediated oligomerization facilitates "
                 "plasma membrane targeting through LOW-AFFINITY binding of the N-terminal helix "
                 "bundle to phosphorylated inositol head groups of phosphatidylinositol phosphate "
                 "(PIP) phospholipids; at the membrane the bundle undergoes a 'rolling over' "
                 "mechanism exposing HIGHER-AFFINITY PIP sites, giving robust membrane "
                 "association and displacing the inhibitory brace; PI(4,5)P2 is the preferred "
                 "PIP. Membrane recruitment 'PRECEDES plasma membrane rupture' - a temporal "
                 "claim, carried as such - and the induced changes include 'plasma membrane "
                 "rupture with extravasation of cytosol and organelles'. "
                 "This source existed only in the generated JSON until D-260 restored it to the "
                 "builder; a rebuild had silently reverted the step to unsourced.",
}

SOURCES["none_opened"] = {
    "citation": "NO SOURCE. This arrow is in the bank because the route is incomplete without it, "
                "and no primary record for it was opened in this unit.",
    "type": "absent",
    "read_method": "NOT-OPENED",
    "read_note": "An unsourced arrow. Counted in ROUTES.md as such. Do not quote it as curated.",
}

ALL_LINES = ["HAP1", "OVCAR8", "MELJUSO", "A375", "HA1E"]


def step(sid, frm, to, rel, src, obs, lines=None, menu=None, note=None):
    """One arrow. `src` is a key of SOURCES; read method is inherited from the source so a
    citation can never appear without how it was read."""
    s = SOURCES[src]
    return {
        "step_id": sid,
        "from_molecule": frm,
        "to_molecule": to,
        "relation": rel,
        "source": s["citation"],
        "source_key": src,
        "source_type": s["type"],
        "source_pmid": s.get("pmid"),
        "source_doi": s.get("doi"),
        "source_url": s.get("url"),
        "read_method": s["read_method"],
        "read_note": s["read_note"],
        "cell_lines_capable": lines if lines is not None else "see route.cell_line_switch",
        "distinguishing_observable": obs,
        "purchasable_in_box": menu is not None,
        "box_menu_item": menu,
        "note": note,
    }


ROUTES = []

ROUTES.append({
    "route_id": "R01",
    "route_name": "Intrinsic apoptosis",
    "nccd2018_term": "Intrinsic apoptosis",
    "nccd2018_definition_verbatim":
        "Intrinsic apoptosis. Type of RCD initiated by perturbations of the extracellular or "
        "intracellular microenvironment, demarcated by MOMP, and precipitated by executioner "
        "caspases, mainly CASP3.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "A damaged protein raises an internal stress; BH3-only proteins activate BAX and BAK; the "
        "two of them punch holes through the outer membrane of the mitochondrion; cytochrome c "
        "falls out into the cytosol, where it is a signal rather than an electron carrier; it "
        "binds APAF1, which assembles the apoptosome and activates caspase-9; caspase-9 cuts "
        "caspase-3; caspase-3 cuts hundreds of substrates, among them the inhibitor that holds a "
        "DNase shut, and the cell dismantles itself.",
    "steps": [
        step("R01.S1", "intracellular stress (misfolding, DNA damage, ER stress)",
             "BAX / BAK1 (BAK)", "activates via BH3-only proteins such as tBID", "wei2001",
             "none at this step: stress itself is not observable in a barcode count",
             note="CORRECTED 2026-12-05 (D-264), in two directions. (a) ROS REMOVED from the "
                  "stress list: wei2001's tested stimuli are exactly staurosporine, UV, growth "
                  "factor deprivation, etoposide, thapsigargin and tunicamycin - no ROS agent "
                  "among them. ROS-driven apoptosis may well be real; THIS record does not "
                  "establish it, and a list is only as sourced as its weakest member. (b) The "
                  "older note below said this is 'necessity, not activation'. That UNDERSTATED "
                  "the abstract, which says tBID 'triggers the homooligomerization of... BAK or "
                  "BAX'. The relation as written is supported at abstract level. Full text "
                  "NOT-OPENED: the PMC deposit returns an empty body. "
                  "Superseded note follows. The record is mouse cells lacking Bax and Bak, which are COMPLETELY resistant "
                  "to tBID-induced death. That is a gateway claim, i.e. necessity, not a claim "
                  "about any particular protein's damage."),
        step("R01.S2", "BAX / BAK1 monomers", "homo-oligomeric pore in the outer mitochondrial "
             "membrane (MOMP)", "oligomerises into a pore", "nccd2018",
             "mitochondrial outer-membrane permeabilisation, by cytochrome c "
             "immunofluorescence or by a mitochondrial-release reporter",
             note="Taken from the NCCD consensus definition, which names MOMP as the critical "
                  "step; the structural pore claim is consensus, not a single experiment."),
        step("R01.S3", "MOMP", "cytochrome c in the cytosol", "releases", "yang1997",
             "cytosolic cytochrome c, by fractionation or imaging"),
        step("R01.S4", "cytochrome c", "APAF1", "binds", "zou1997",
             "co-immunoprecipitation of cytochrome c with APAF1"),
        step("R01.S5", "APAF1 + cytochrome c + dATP", "CASP9 (caspase-9), activated",
             "assembles the apoptosome and activates", "li1997",
             "caspase-9 activity (LEHD cleavage) in single cells"),
        step("R01.S6", "caspase-9", "CASP3 (caspase-3), activated", "cleaves and activates",
             "slee1999",
             "caspase-3/7 activity (DEVD cleavage), the standard single-cell apoptosis readout",
             note="THE DIRECTION HOLDS, THE TOPOLOGY IS INCOMPLETE (D-267, from the full text). "
                  "caspase-9 'occupies an apical point in the caspase cascade', so the arrow's "
                  "direction is right. But (a) the paper hedges DIRECTNESS in its own words - "
                  "caspase-9 is necessary for activating the other caspases 'either directly or "
                  "indirectly' - so 'cleaves' is the stronger of two readings the record permits; "
                  "and (b) THERE IS FEEDBACK this arrow cannot show: caspase-9 processing is "
                  "PARTIALLY INHIBITED in caspase-3-depleted extracts. caspase-3 acts back on "
                  "caspase-9. A route bank drawn as a chain will always miss this; the limitation "
                  "is in the representation, not in the citation, and it is recorded rather than "
                  "silently flattened."),
        step("R01.S7", "caspase-3", "ICAD cleaved, releasing CAD/DFF40 nuclease",
             "cleaves the inhibitor, freeing the nuclease", "enari1998",
             "internucleosomal DNA fragmentation (TUNEL, DNA ladder)"),
        step("R01.S8", "BCL2L1 (BCL-xL) / MCL1 / BCL2L2 (BCL-w)",
             "activator BH3-only proteins sequestered", "sequesters, holding BAX/BAK shut",
             "certo2006",
             "BH3 profiling: the pattern of mitochondrial sensitivity to a panel of BH3 peptides, "
             "which reports which brake the cell depends on",
             note="This is the step that makes the route cell-line-specific. 'Primed for death' "
                  "is an experimentally defined state, not a figure of speech."),
    ],
    "cell_line_switch": {
        "HAP1": {"verdict": "capable", "basis": "Has mitochondria and both pore formers are "
                 "present in the panel's measurement space. Our own screen shows BCL2L1 damage "
                 "depletes HAP1 at mean LFC -0.260, consistent with dependence on the BCL-xL "
                 "brake, i.e. with priming.", "source_key": "kingplan_f3"},
        "OVCAR8": {"verdict": "capable", "basis": "BCL2L1 damage depletes OVCAR8 at mean LFC "
                   "-0.302, the largest of the five.", "source_key": "kingplan_f3"},
        "MELJUSO": {"verdict": "capable", "basis": "BCL2L1 damage depletes MELJUSO at -0.104, "
                    "weaker.", "source_key": "kingplan_f3"},
        "A375": {"verdict": "capable_but_unprimed_hypothesis", "basis": "BCL2L1 damage gives "
                 "+0.013 in A375, i.e. no measurable dependence on the BCL-xL brake. The "
                 "HYPOTHESIS is that A375 is not primed, so routes that kill by releasing BAX and "
                 "BAK should be weaker there. Not established: A375 is the only line with a BE4 "
                 "screen, and the quoted figure is its BE3 column for that reason.",
                 "source_key": "kingplan_f3"},
        "HA1E": {"verdict": "capable", "basis": "BCL2L1 damage gives -0.108.",
                 "source_key": "kingplan_f3"},
    },
    "distinguishing_observable_from_lookalikes":
        "NEITHER HALF OF THIS DISCRIMINATES R01 FROM R02, and this bank holds the arrows that "
        "say so (D-276). Caspase-3/7 activity: R02.S5 has caspase-8 inducing pro-caspase-3 "
        "processing, so R02 produces the same signal. Cytosolic cytochrome c: R02.S6 has "
        "caspase-8 cleaving BID to tBID at the mitochondrion, which releases cytochrome c, so R02 "
        "produces that too. WHAT DOES DISCRIMINATE is upstream and exclusionary: caspase-8 "
        "activity or rescue by FADD loss marks R02 (its own discriminator), so R01 is the case "
        "with caspase-3/7 activity and cytosolic cytochrome c but WITHOUT caspase-8 activity or "
        "FADD-dependence. Original text, still correct about the INSTRUMENT: caspase-3/7 activity "
        "or cytosolic cytochrome c in SINGLE cells, paired with a live/dead marker and time-lapse "
        "imaging so that the fraction dying is separated from the rate of division (the "
        "instrument class of forcina2017). A population endpoint cannot do it.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box":
        "be_screen:<CELL LINE> on BCL2L1, MCL1, BCL2L2, BAX and BAK1 changes buys the per-line "
        "brake-dependence contrast, which tests whether a line COULD run the route. It never "
        "reports whether a given change DID run it.",
    "panel_nodes": ["BAX", "BAK1", "BCL2L1", "BCL2L2", "MCL1", "PMAIP1"],
    "cannot_say": [
        "Nothing in this route is observable in a barcode count. Every step's observable is a "
        "single-cell or biochemical measurement the box does not sell.",
        "The route's own executioners are NOT in our 47-gene panel: APAF1, CASP9, CASP3, CASP8 "
        "and BID are all absent (0 of 47). What the panel measures is the REGULATORS (the BCL2 "
        "family) and not the machine they regulate.",
        "wei2001, yang1997, enari1998 and oda2000 are mouse or non-human-line systems in whole or "
        "part. No step of this route was verified in HAP1, MELJUSO, OVCAR8, HA1E or A375.",
        "The per-line BCL2L1 contrast quoted above pools silent, missense, stop-gain, intron, "
        "splice and UTR guides and is not normalised for per-line screen sensitivity. Until "
        "Queen 2 normalises it, the contrast could be screen depth.",
    ],
})

ROUTES.append({
    "route_id": "R02",
    "route_name": "Extrinsic apoptosis",
    "nccd2018_term": "Extrinsic apoptosis",
    "nccd2018_definition_verbatim":
        "Extrinsic apoptosis. Specific variant of RCD initiated by perturbations of the "
        "extracellular microenvironment detected by plasma membrane receptors, propagated by "
        "CASP8 and precipitated by executioner caspases, mainly CASP3.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "A death ligand outside the cell (TRAIL, the product of TNFSF10, or FASLG) clamps three "
        "receptor molecules together; the receptors' intracellular death domains then have a "
        "shape that FADD's own death domain can bind; FADD brings caspase-8; caspase-8 either "
        "cuts caspase-3 directly or cuts BID, and truncated BID goes to the mitochondrion and "
        "turns on the intrinsic route (R01) as an amplifier.",
    "steps": [
        step("R02.S1", "TNFSF10 (TRAIL protein)", "apoptosis in transformed cells",
             "induces at picomolar concentration", "wiley1995",
             "none at this step",
             note="wiley1995 identifies the ligand and its potency. It does NOT name the "
                  "receptor: that is the next arrow, and it is unsourced in this bank."),
        step("R02.S1b", "TRAIL", "TNFRSF10A / TNFRSF10B (TRAIL-R1 / TRAIL-R2, also DR4 / DR5)",
             "binds", "walczak1997",
             "receptor-level binding or receptor knockout rescue",
             note="SOURCED at ABSTRACT level. The abstract states TRAIL binds cell-surface "
                  "TRAIL-R2 directly, so the arrow is supported as claimed; it does NOT settle "
                  "receptor stoichiometry or which receptor dominates in our lines. This source "
                  "was added to the generated JSON at an earlier tick and never to this builder, "
                  "so the rebuild at tick 199 reverted it to unsourced - restored here (D-260)."),
        step("R02.S2", "aggregated FAS (APO-1/CD95)", "FADD (MORT1)",
             "binds death domain to death domain", "chinnaiyan1995",
             "FADD recruitment to the receptor, by co-immunoprecipitation",
             note="The lpr-analogous point mutation abolishing binding is the control that makes "
                  "this a death-domain interaction and not a coincidence of association."),
        step("R02.S3", "aggregated FAS + FADD + CAP3/CAP4",
             "death-inducing signalling complex (DISC)", "assembles only on the oligomerised "
             "receptor", "kischkel1995",
             "DISC immunoprecipitation after receptor crosslinking",
             note="The decisive detail: CAP1-4 associate with AGGREGATED and not monomeric "
                  "APO-1, and not at all in an anti-APO-1-resistant line. Receptor clustering, "
                  "not receptor presence, is the switch."),
        step("R02.S4", "DISC", "CASP8 (caspase-8 / MACH / FLICE), activated",
             "recruits and activates", "boldin1996",
             "caspase-8 activity or cleavage of procaspase-8"),
        step("R02.S5", "caspase-8", "pro-caspase-3 processed", "induces the proteolytic "
             "activation of", "deveraux1998",
             "caspase-3/7 activity (DEVD cleavage)",
             note="\"DIRECTLY\" REMOVED 2026-12-05 (D-270). The relation read \"cleaves and "
                  "activates directly\". The abstract says 'caspase-8-induced proteolytic "
                  "activation of pro-caspase-3' - induced, not shown to be direct. The word "
                  "'directly' DOES appear in that sentence, but attached to a different "
                  "relationship: IAPs 'subsequently inhibited active caspase-3 directly'. The "
                  "title likewise reserves 'direct' for IAP inhibition. So our arrow had "
                  "borrowed a qualifier from an adjacent clause about something else. Note also "
                  "that this claim is BACKGROUND in a paper about IAPs: the activation appears "
                  "as the contrast arm of an IAP experiment, not as a demonstrated mechanism. "
                  "FULL TEXT NOT-OPENED: the PMC deposit PMC1170566 returns an empty body."),
        step("R02.S6", "caspase-8", "truncated BID (tBID) at the mitochondrion",
             "cleaves BID, which then translocates and releases cytochrome c", "li1998",
             "cytosolic cytochrome c appearing AFTER caspase-8 activity, and BCL-xL rescue",
             note="This arrow is the junction between R02 and R01, and it is why a route label of "
                  "'apoptosis' alone is not a mechanism: the same end state is reached from two "
                  "different beginnings."),
    ],
    "cell_line_switch": {
        ln: {"verdict": "unknown", "basis": "Capability needs death-receptor and caspase-8 "
             "expression in this line, which no record read in this unit reports. FAS and TNFSF10 "
             "ARE in our panel, but membership of a gene list is not expression of a functional "
             "receptor pathway.", "source_key": "none_opened"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Caspase-8 activity, measured per cell with a live/dead marker. CAUTION ADDED 2026-12-05 "
        "(D-277): this field also offered 'rescue by FADD loss', and FADD LOSS DOES NOT "
        "DISCRIMINATE - R05.S1 in this same bank produces 'FADD + RIPK1 kinase-dependent necrotic "
        "death', so FADD loss would rescue necroptosis too. The caspase-8 half DOES discriminate, "
        "and for a reason worth keeping: R05.S1's trigger is a death receptor WITH CASPASES "
        "INHIBITED, and R05's own discriminator notes that a pan-caspase inhibitor makes "
        "necroptosis WORSE. So caspase-8 activity marks R02 and its absence-under-inhibition "
        "marks R05. Same structural flaw as R01's (D-276): a disjunction one of whose branches "
        "names a signal a sibling route also produces.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box":
        "be_screen:<CELL LINE> on FAS and TNFSF10 changes. Note what our own screen already says, "
        "and that it points the WRONG WAY for this route: damaging FAS depletes cells (mean LFC "
        "-0.152 to -0.258 across the five lines) and damaging TNFSF10 depletes them more (-0.251 "
        "to -0.339), whereas losing a death receptor or a death ligand should, if anything, "
        "PROTECT a cell in a proliferation screen. So those depletions are evidence of something "
        "other than death-receptor signalling (a second role for the gene, a bystander edit, or "
        "guide toxicity), and they are a warning against reading a gene's depletion as its "
        "pathway running.",
    "panel_nodes": ["FAS", "TNFSF10"],
    "cannot_say": [
        "R02.S1b (TRAIL to its receptor) is sourced at ABSTRACT level only (walczak1997); the receptor identity is supported but no full text was read for it.",
        "No record read here reports death-receptor or caspase-8 expression in any of our five "
        "lines, so the switch is 'unknown' five times over, not 'capable'.",
        "The extrinsic route needs a LIGAND from outside. A pooled screen of edited cells in "
        "culture supplies no exogenous TRAIL or FASLG, so unless the cells make their own, this "
        "route has no trigger in our instrument at all. Nothing in our data tests that.",
    ],
})

ROUTES.append({
    "route_id": "R03",
    "route_name": "p53-dependent apoptosis, and the p53-dependent arrest that is not death",
    "nccd2018_term": "(not a separate NCCD modality; p53 is an initiator of intrinsic apoptosis "
                     "and of arrest)",
    "nccd2018_definition_verbatim": None,
    "is_death": "both",
    "definition_only": False,
    "summary":
        "Damage-sensing kinases phosphorylate p53, which stops p53 being destroyed and lets it "
        "act as a transcription factor. p53 then has two exits. One raises PUMA and NOXA, two "
        "small BH3-only proteins that occupy the groove on BCL-xL and MCL1 where those brakes "
        "hold the activators, so BAX and BAK come free and the cell takes route R01. The other "
        "raises p21, which blocks the cyclin-dependent kinases and the cell simply STOPS. The two "
        "exits are indistinguishable in a barcode count: both lose barcode share.",
    "steps": [
        step("R03.S1", "ionizing radiation / DNA damage", "ATM kinase, then p53 phosphorylated on "
             "serine-15", "activates, then phosphorylates", "canman1998",
             "phospho-Ser15 p53 by immunoblot or immunofluorescence"),
        step("R03.S2", "p53", "PUMA (BBC3)", "transcriptionally induces", "nakano2001",
             "PUMA messenger RNA or protein induction"),
        step("R03.S3", "p53", "NOXA (PMAIP1)", "transcriptionally induces", "oda2000",
             "NOXA induction, p53-dependent after X-rays"),
        step("R03.S4", "PUMA / NOXA", "BCL2L1, MCL1 and other antiapoptotic BCL2 members occupied",
             "binds through its BH3 helix, freeing BAX and BAK", "certo2006",
             "BH3 profiling, which reads exactly this occupancy as a sensitivity pattern",
             note="nakano2001 and oda2000 each report binding to antiapoptotic BCL2 members and "
                  "mitochondrial localisation; certo2006 is what turns that into a per-cell-line "
                  "dependency measurement. Note these are not independent witnesses of the "
                  "SAME fact: they are three records of one mechanism, built the same way."),
        step("R03.S5", "p53", "CDKN1A (p21/WAF1)", "transcriptionally induces through a "
             "p53-binding site 2.4 kb upstream", "eldeiry1993",
             "p21 induction plus a DNA-content cell-cycle profile showing G1 arrest",
             note="THIS ARROW IS THE LOOK-ALIKE INSIDE THE ROUTE. el-Deiry's own result is that "
                  "introducing WAF1 SUPPRESSES GROWTH of tumour cells in culture. Growth "
                  "suppression and death are the same barcode loss."),
    ],
    "cell_line_switch": {
        "HAP1": {"verdict": "uncertain", "basis": "TP53 p.Ser215Gly, hemizygous, from parent "
                 "KBM-7. A missense allele in the DNA-binding core is a reason to doubt p53 "
                 "output, not a measurement of it.", "source_key": "cellosaurus_hap1"},
        "OVCAR8": {"verdict": "probably_vetoed", "basis": "TP53 c.376-1G>A, HOMOZYGOUS splice "
                   "acceptor mutation deleting p.Tyr126_Lys132. The strongest p53 evidence we "
                   "have for any line.", "source_key": "cellosaurus_ovcar8"},
        "MELJUSO": {"verdict": "unknown", "basis": "The Cellosaurus record has NO TP53 field. "
                    "Silence is not evidence of an intact gene.",
                    "source_key": "cellosaurus_meljuso"},
        "A375": {"verdict": "unknown", "basis": "The Cellosaurus record lists BRAF, CDKN2A and "
                 "TERT variations and NO TP53 variation. A record that lists other genes' "
                 "variants and not this one is weak evidence of absence, and this unit did not "
                 "open a record that states A375's p53 status.",
                 "source_key": "cellosaurus_a375"},
        "HA1E": {"verdict": "probably_vetoed_by_inference", "basis": "SV40 large T antigen is an "
                 "integrated gene in HA1E (Cellosaurus, FULL). Large T binds p53 (lane1979) and "
                 "inhibits its transactivation (mietz1992) - but BOTH of those records are "
                 "NOT-OPENED here, so this veto is an inference over two unread papers.",
                 "source_key": "cellosaurus_ha1e"},
    },
    "distinguishing_observable_from_lookalikes":
        "A DNA-content cell-cycle profile (or a cycle reporter) taken at the same time as a "
        "live/dead marker. Arrest shows an accumulation at one phase with cells still alive; "
        "apoptosis shows caspase-3/7 activity and sub-G1 DNA. Without the cycle readout, the p53 "
        "arrest exit and the p53 death exit are the same number.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box":
        "be_screen:<CELL LINE> comparing OVCAR8 (homozygous TP53 splice mutant) against lines with "
        "no reported TP53 lesion is the only p53 test the box affords, and it is confounded by "
        "everything else that differs between those lines.",
    "panel_nodes": ["PMAIP1"],
    "cannot_say": [
        "TP53 itself is NOT in the 47-gene panel, and neither is CDKN1A, BBC3, ATM or CHEK2. The "
        "only node of this route our instrument measures is PMAIP1 (NOXA): 1 of 47.",
        "STEAP3 is in the panel and the track's KING-PLAN describes it as 'a p53-induced gene'. "
        "NO record read in this unit states that. ohgami2005 characterises Steap3 as an endosomal "
        "ferrireductase and says nothing about p53. Treat STEAP3's p53 link as UNSOURCED until "
        "somebody opens a record for it.",
        "Three of the five lines have NO p53 statement in the record read. Two of those three "
        "silences come from a record that does carry a variations field and used it for other "
        "genes, which is suggestive and still not a statement.",
        "Whether the arrest exit or the death exit is taken is decided downstream of everything "
        "measured here, and the barcode count cannot see which.",
    ],
})

ROUTES.append({
    "route_id": "R04",
    "route_name": "Mitotic catastrophe, and the mitotic death it sometimes becomes",
    "nccd2018_term": "Mitotic catastrophe / Mitotic death",
    "nccd2018_definition_verbatim":
        "Mitotic catastrophe. Oncosuppressive mechanism for the control of mitosis-incompetent "
        "cells by RCD or cellular senescence. Per se, mitotic catastrophe does not constitute a "
        "form or RCD. [verbatim, including the typographical error 'or RCD' for 'of RCD'] "
        "Mitotic death. Specific variant of RCD (most often, intrinsic apoptosis) driven by "
        "mitotic catastrophe.",
    "is_death": "both",
    "definition_only": False,
    "summary":
        "A cell that enters mitosis with unrepaired damage, or with a spindle checkpoint that no "
        "longer holds, divides its chromosomes wrongly. The consensus is explicit that what "
        "follows is EITHER regulated death (usually route R01) OR senescence (look-alike L01) - "
        "the catastrophe itself is not a death mode. In otherwise diploid human cells the "
        "immediate consequence of missegregation is a p53- and p21-dependent cell-cycle DELAY.",
    "steps": [
        step("R04.S1", "unrepaired DNA damage or a defective spindle assembly checkpoint",
             "chromosome missegregation", "permits", "nccd2018",
             "micronuclei and lagging chromosomes by imaging"),
        step("R04.S2", "chromosome missegregation", "nuclear p53 and p21 accumulation, cell-cycle "
             "delay", "triggers", "thompson2010",
             "nuclear p53/p21 with a cycle profile; deleting TP53 permits aneuploid cells to "
             "accumulate instead",
             note="This is an ARREST result, not a death result, and the authors' own framing is "
                  "that p53 LIMITS PROLIFERATION of aneuploid cells. In a pooled screen that is "
                  "indistinguishable from killing them."),
        step("R04.S3", "mitosis-incompetent cell", "regulated cell death (usually intrinsic "
             "apoptosis) OR cellular senescence", "resolves into one or the other", "nccd2018",
             "the two outcomes need DIFFERENT observables: caspase activity for the first, "
             "senescence-associated beta-galactosidase for the second"),
    ],
    "cell_line_switch": {
        ln: {"verdict": "depends_on_p53_status_see_R03",
             "basis": "The arrest arm is p53-dependent (thompson2010). The death arm routes "
                      "through R01. So this route's switch is R03's switch, with the same three "
                      "unknowns.", "source_key": "thompson2010"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Micronuclei or multinucleation by imaging, plus a cycle profile, plus a live/dead marker. "
        "Three observables, because the route has three possible endings (death, senescence, "
        "surviving aneuploid growth).",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None. No spindle-checkpoint or mitotic gene is in the panel.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are spindle-assembly-checkpoint or mitotic machinery (no MAD2L1, "
        "BUB1B, TTK, AURKA/B, PLK1). The route has no measured node in our instrument at all.",
        "The consensus itself says mitotic catastrophe is NOT a death mode. An agent that answers "
        "'mitotic catastrophe' to 'how did this change kill the cell' has named a mechanism that "
        "the controlled vocabulary says does not kill by itself.",
        "thompson2010 works in otherwise DIPLOID human cells. HAP1 is near-haploid. Whether the "
        "same p53 limit on aneuploid proliferation operates in a haploid line is not addressed by "
        "that record.",
    ],
})

ROUTES.append({
    "route_id": "R05",
    "route_name": "Necroptosis",
    "nccd2018_term": "Necroptosis",
    "nccd2018_definition_verbatim":
        "Necroptosis. A modality of RCD triggered by perturbations of extracellular or "
        "intracellular homeostasis that critically depends on MLKL, RIPK3, and (at least in some "
        "settings) on the kinase activity of RIPK1.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "When a death receptor fires but caspase-8 cannot act, the signal does not stop; it "
        "switches tracks. RIPK1's kinase activity and RIPK3 build a phosphorylated complex, RIPK3 "
        "phosphorylates MLKL on threonine 357 and serine 358, and MLKL ruptures the plasma "
        "membrane. The cell spills instead of packaging itself. Crucially, the route needs "
        "caspase-8 BLOCKED, and RIPK3 is silenced in many cancer lines, so it is the route most "
        "likely to be unavailable in our instrument.",
    "steps": [
        step("R05.S1", "FAS / TRAIL / TNF receptor with caspases inhibited",
             "FADD + RIPK1 (RIP) kinase-dependent necrotic death", "redirects into", "holler2000",
             "necrotic morphology WITHOUT cytochrome c release, plus rescue by a RIPK1 kinase "
             "inhibitor",
             note="The clean discriminator in the record: this death shows late mitochondrial "
                  "damage and NO cytochrome c release, which is the opposite of R01."),
        step("R05.S2", "RIPK1", "RIPK1-RIPK3 complex, phosphorylated", "assembles with and is "
             "phosphorylated by", "cho2009",
             "RIPK1/RIPK3 phosphorylation and complex formation"),
        step("R05.S3", "RIPK3", "MLKL phosphorylated at Thr357 / Ser358",
             "phosphorylates", "sun2012",
             "phospho-MLKL, and rescue by necrosulfonamide"),
        step("R05.S4", "phospho-MLKL", "plasma membrane rupture", "executes", "quarato2016",
             "plasma-membrane rupture with an intact nucleus (the morphology that defines "
             "regulated necrosis)",
             note="SOURCED at ABSTRACT level, CARRYING THE PAPER'S OWN HEDGE: its abstract says "
                  "how MLKL executes rupture 'remains controversial'. So the arrow stands and the "
                  "rupture mechanism is not settled by this record. sun2012 separately shows MLKL "
                  "is required and that blocking it arrests necrosis at a RIP3-punctae stage. "
                  "This source was added to the generated JSON at an earlier tick and never to "
                  "this builder, so the rebuild at tick 199 reverted it - restored here "
                  "(D-260)."),
    ],
    "cell_line_switch": {
        ln: {"verdict": "unknown_prior_low",
             "basis": "RIPK3 expression is often silenced in cancer cells by methylation near its "
                      "transcriptional start site, which largely represses RIPK3-dependent MLKL "
                      "activation (koo2015). That abstract does NOT name HAP1, MELJUSO, OVCAR8, "
                      "HA1E or A375, so for our lines this is a prior, not a measurement.",
             "source_key": "koo2015"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Phospho-MLKL, or rescue by necrosulfonamide or RIPK1 kinase inhibition, together with a "
        "membrane-integrity dye. Also diagnostic: death that a pan-caspase inhibitor makes WORSE "
        "rather than better.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None. RIPK1, RIPK3 and MLKL are all absent from the 47-gene panel.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are necroptosis machinery.",
        "The route requires caspase-8 to be blocked. Nothing in a plain proliferation screen "
        "blocks caspase-8, so the trigger condition is absent unless a line has lost caspase-8 or "
        "cFLIP balance - which no record read here reports for our lines.",
        "RIPK3 silencing is a statement about cancer cell lines in general. Applying it to our "
        "five lines is an inference from a population to its members, and the one line that is "
        "NOT a cancer line (HA1E, transformed fetal kidney epithelium) is not covered by it at all.",
    ],
})

ROUTES.append({
    "route_id": "R06",
    "route_name": "Pyroptosis",
    "nccd2018_term": "Pyroptosis",
    "nccd2018_definition_verbatim":
        "Pyroptosis. A type of RCD that critically depends on the formation of plasma membrane "
        "pores by members of the gasdermin protein family, often (but not always) as a "
        "consequence of inflammatory caspase activation.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "A sensor protein assembles a platform called the inflammasome, which activates "
        "caspase-1. Caspase-1 (or caspase-4/5/11 reading bacterial lipopolysaccharide directly) "
        "cuts gasdermin D once, in the linker between its two halves. That cut releases the "
        "N-terminal half from its own inhibition; the freed N domain binds acidic membrane lipids "
        "and sixteen copies of it assemble a pore 10 to 14 nanometres wide. The cell bursts.",
    "steps": [
        step("R06.S1", "NALP1 + PYCARD (ASC) + caspase-1 + caspase-5",
             "inflammasome, with inflammatory caspases activated", "assembles into", "martinon2002",
             "caspase-1 activity and interleukin-1-beta maturation",
             note="Characterised in THP-1, a myeloid line. Whether our lines express the "
                  "components is not addressed."),
        step("R06.S2", "caspase-1 (or caspase-4/-5/-11)",
             "GSDMD cleaved between gasdermin-N and gasdermin-C", "cleaves the linker",
             "shi2015",
             "the GSDMD cleavage fragment on an immunoblot, or GSDMD knockout rescue",
             note="Found by a genome-wide CRISPR screen in MOUSE bone-marrow macrophages. The "
                  "released gasdermin-N domain has intrinsic pyroptosis-inducing activity, so "
                  "the cut IS the decision."),
        step("R06.S3", "gasdermin-N domain",
             "pore in the plasma membrane, 10-14 nm inner diameter, 16 protomers",
             "binds phosphoinositides and cardiolipin and oligomerises", "ding2016",
             "membrane permeability to a size-defined dye, or lactate dehydrogenase release"),
    ],
    "cell_line_switch": {
        # WAS `unknown_derivation_permits`, A COINAGE OUTSIDE THE VOCABULARY (D-221). The validator
        # and route_bank.md both recorded it as a real finding with an open decision - "either the
        # schema's list or the builder needs the word added" - and the builder is the right side to
        # change, because `not_excluded_by_derivation_but_unknown` is already in T3-Q3-SCHEMA.md's
        # list, already used by R14, and means exactly what this basis says: derivation removes an
        # objection without showing the components are there. A controlled vocabulary with two words
        # for one concept is worse than one with one word, so the synonym goes rather than being
        # blessed. Fixed HERE and not only in the route file, so a rebuild cannot bring it back.
        "HAP1": {"verdict": "not_excluded_by_derivation_but_unknown",
                 "basis": "HAP1 is of haematopoietic derivation (KBM-7, chronic myelogenous "
                          "leukaemia, bone marrow), the lineage in which the inflammasome is "
                          "characterised. That removes one objection; it does not show the "
                          "components are expressed.", "source_key": "cellosaurus_hap1"},
        "OVCAR8": {"verdict": "unknown", "basis": "Non-myeloid. No record read reports CASP1 or "
                   "GSDMD expression.", "source_key": "none_opened"},
        "MELJUSO": {"verdict": "unknown", "basis": "Non-myeloid; no expression record read.",
                    "source_key": "none_opened"},
        "A375": {"verdict": "unknown", "basis": "Non-myeloid; no expression record read.",
                 "source_key": "none_opened"},
        "HA1E": {"verdict": "unknown", "basis": "Non-myeloid; no expression record read.",
                 "source_key": "none_opened"},
    },
    "distinguishing_observable_from_lookalikes":
        "GSDMD cleavage on an immunoblot, plus lactate dehydrogenase release, plus rescue by GSDMD "
        "loss. The lytic morphology alone is not enough, because necroptosis looks the same.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None. No inflammasome, caspase-1 or gasdermin gene is in the panel.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are pyroptosis machinery (no NLRP3, NLRP1, PYCARD, CASP1, CASP4, "
        "CASP5, GSDMD, GSDME).",
        "Both execution records are mouse (bone-marrow macrophages) or myeloid human (THP-1). "
        "Nothing here is measured in our lines.",
        "Pyroptosis is mostly triggered by pathogen or danger signals. A pooled screen of edited "
        "human cells in medium supplies no lipopolysaccharide, so the canonical trigger is absent.",
    ],
})

ROUTES.append({
    "route_id": "R07",
    "route_name": "Ferroptosis",
    "nccd2018_term": "Ferroptosis",
    "nccd2018_definition_verbatim":
        "Ferroptosis. A form of RCD initiated by oxidative perturbations of the intracellular "
        "microenvironment that is under constitutive control by GPX4 and can be inhibited by iron "
        "chelators and lipophilic antioxidants.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "The cell's defence against oxidised membrane fat runs on one enzyme, GPX4, and GPX4 runs "
        "on glutathione, and glutathione needs cysteine, which comes in through an antiporter "
        "that trades glutamate for cystine. Block the antiporter and the whole chain fails; "
        "oxidised phospholipids accumulate, and with iron present they propagate. The oxidation "
        "is strikingly specific: phosphatidylethanolamines carrying arachidonoyl or adrenoyl "
        "chains, put there by ACSL4. This is the only route in the bank with a clean "
        "pharmacological signature AND five measured nodes in our own panel.",
    "steps": [
        step("R07.S1", "erastin (or cystine starvation)",
             "system xc- (SLC7A11/SLC3A2) inhibited, glutathione depleted", "inhibits cystine "
             "uptake, voiding the antioxidant defence", "dixon2012",
             "glutathione depletion, and rescue by ferrostatin-1",
             note="THE INHIBITION IS INDIRECT, which only the full text shows (D-259). Erastin's "
                  "affinity target is SLC7A5 (system L), not SLC7A11; it 'interferes with cystine "
                  "uptake by the SLC3A2/SLC7A11 complex in trans'. This arrow is therefore "
                  "coarser than its evidence - correct in outcome, indirect in mechanism. Also "
                  "measured there: inhibiting system L with excess D-phenylalanine did NOT "
                  "sensitise to erastin, so system L blockade is not itself the lethal step."),
        step("R07.S1c", "RSL3-class inducer (covalent electrophile)", "GPX4 inactivated",
             "inactivates DIRECTLY, bypassing glutathione and system xc- entirely", "yang2014",
             "ferroptosis that proceeds WITHOUT glutathione depletion - the observable that "
             "separates this entry path from R07.S1",
             note="ADDED 2026-12-05 (D-263) after reading yang2014. The route had only ONE entry "
                  "path (glutathione depletion) and the record establishes TWO: 'depletion of "
                  "glutathione causes inactivation of glutathione peroxidases (GPXs) in response "
                  "to one class of compounds' AND 'GPX4 is directly inhibited by a second class'. "
                  "The second class does not need system xc- at all - 'RSL3-induced ferroptosis "
                  "is not dependent on these factors'. This was a MISSING arrow, not a wrong one: "
                  "a reader of the old route would have expected glutathione depletion as a "
                  "necessary sign of ferroptosis, and for RSL3-class triggers it is not one."),
        step("R07.S2", "glutathione depletion", "GPX4 inactivated", "inactivates", "yang2014",
             "GPX4 activity, or the shift in lethality when GPX4 is over- or under-expressed",
             note="The discriminating design in the record: GPX4 level modulated the lethality of "
                  "12 ferroptosis inducers and NOT of 11 compounds with other lethal mechanisms."),
        step("R07.S3", "ACSL4", "arachidonoyl- and adrenoyl-phosphatidylethanolamine, then their "
             "oxidised forms", "esterifies those two fatty acyls into PE, which lipoxygenase then "
             "oxygenates", "kagan2017",
             "redox lipidomics for oxidised arachidonoyl/adrenoyl PE species; or ACSL4 loss as a "
             "specific rescue"),
        step("R07.S4", "intracellular iron",
             "iron-dependent accumulation of lethal lipid ROS", "is required: the "
             "death depends on iron and on no other metal, and iron chelators block it",
             "dixon2012",
             "rescue by an iron chelator, which is the single most route-specific "
             "pharmacological test in this bank",
             note="CORRECTED 2026-12-05 (D-259). This arrow's endpoint read 'propagating lipid "
                  "peroxidation', which dixon2012 does NOT establish: that paper says 'The "
                  "specific role of iron in ferroptosis remains unclear' and explicitly rules out "
                  "Fenton chemistry, claiming only 'the overwhelming, iron-dependent accumulation "
                  "of lethal lipid ROS' - which is the wording now used - and 'one or more "
                  "iron-dependent enzymes'. CORRECTED AGAIN 2026-12-05 (D-262): D-260 said "
                  "propagating peroxidation 'is kagan2017's result'. IT IS NOT. kagan2017's full "
                  "text contains ZERO instances of 'propagat', 'chain reaction' or 'Fenton'; its "
                  "mechanism is ENZYMATIC and regio-specific - 'lipoxygenases (LOX), among other "
                  "iron-containing sources of oxidation, can directly oxidize' AA/AdA-PE, at 'a "
                  "highly organized oxygenation center' - and it explicitly separates those "
                  "regio-specific products from 'random hydroperoxides as side reaction "
                  "products'. So propagating peroxidation is in NEITHER paper; it is the folk "
                  "version of both. What the two records actually do is converge: dixon2012 "
                  "predicted 'one or more iron-dependent enzymes', and kagan2017 identified one, "
                  "LOX being iron-containing. The citation was always correct and the sentence "
                  "resting on it was not; an identifier check, a DOI check and the abstract all "
                  "passed it, and only the discussion caught it."),
        step("R07.S5", "TFRC (transferrin receptor) + STEAP3",
             "ferrous iron delivered into the cell from transferrin", "takes up and reduces: "
             "STEAP3 is the endosomal ferrireductase of the transferrin cycle", "ohgami2005",
             "transferrin-dependent iron uptake",
             lines=ALL_LINES,
             note="ohgami2005 is ERYTHROID mouse cells. It establishes STEAP3's biochemistry, NOT "
                  "a role for TFRC or STEAP3 in ferroptosis, and NOT anything about our lines. "
                  "Both genes ARE in our 47-gene panel, which is why the arrow is here."),
        step("R07.S6", "SLC25A28 (mitoferrin-2), bound by mitochondrial p53",
             "redox-active iron accumulation in mitochondria, then ferroptosis",
             "has its activity raised, accumulating iron", "zhang2020",
             "mitochondrial iron and the rescue when SLC25A28 is knocked down",
             note="HEPATIC STELLATE CELLS. The arrow also makes this route p53-dependent in that "
                  "system, which would couple it to R03's switch - an interesting coupling that "
                  "is NOT established in any of our lines."),
        step("R07.S7", "NFE2L2 (NRF2)", "metallothionein-1G, and ferroptosis resistance",
             "induces, which inhibits ferroptosis", "sun2016",
             "lipid peroxidation rising when MT-1G is knocked down",
             note="Hepatocellular carcinoma cells. Direction matters: NRF2 activity PROTECTS "
                  "against ferroptosis, so damaging NFE2L2 should SENSITISE, and damaging CUL3 "
                  "(which degrades NRF2) should PROTECT. That is a falsifiable prediction about "
                  "two panel genes and it is NOT yet tested."),
        step("R07.S8", "CUL3 (with KEAP1)", "NFE2L2 degraded by the proteasome",
             "is the E3 ligase scaffold that ubiquitinates NRF2", "kobayashi2004",
             "NRF2 protein level after CUL3 loss",
             note="SOURCE NOT OPENED in this unit: found by title search only. This arrow must be "
                  "re-read before any conclusion rests on it."),
    ],
    "cell_line_switch": {
        ln: {"verdict": "capable_in_principle_unmeasured",
             "basis": "Every cell has iron, membrane phospholipid and GPX4; yang2014 profiled "
                      "ferroptosis sensitivity across 177 cancer cell lines and found it varies "
                      "by lineage (diffuse large B-cell lymphoma and renal cell carcinoma "
                      "particularly susceptible). The values for OUR five lines were not read "
                      "here, so capability is generic and sensitivity is unknown.",
             "source_key": "yang2014"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Lipid peroxidation (a C11-BODIPY oxidation ratio or malondialdehyde) PLUS rescue by "
        "ferrostatin-1 or an iron chelator. The rescue is what makes it specific: no look-alike "
        "and no other route in this bank is reversed by an iron chelator.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box":
        "be_screen:<CELL LINE> on SLC25A28, STEAP3, TFRC, NFE2L2 and CUL3 changes gives five "
        "measured nodes with a DIRECTIONAL prediction (damaging NFE2L2 sensitises; damaging CUL3 "
        "protects; damaging TFRC or SLC25A28 reduces iron supply and so should protect). That "
        "directional pattern is the nearest thing in this box to a testable route signature - and "
        "it still tests the ROUTE'S AVAILABILITY, not which route any one change took.",
    "panel_nodes": ["SLC25A28", "STEAP3", "TFRC", "NFE2L2", "CUL3"],
    "cannot_say": [
        "The route's three central nodes - GPX4, SLC7A11 and ACSL4 - are NOT in the 47-gene "
        "panel. What the panel holds is iron supply and oxidative-stress control, which are "
        "upstream modifiers.",
        "No record read here connects TFRC or STEAP3 to ferroptosis. ohgami2005 is about "
        "transferrin-dependent iron uptake in erythroid cells. The KING-PLAN's framing of these "
        "five genes as ferroptosis nodes is MY OWN grouping by biochemical role, and should be "
        "read as a hypothesis about which route they could modify.",
        "zhang2020 is hepatic stellate cells and sun2016 is hepatocellular carcinoma. Neither is "
        "one of our lines, and both are liver systems with unusual iron biology.",
        "One arrow (CUL3-KEAP1-NRF2) rests on a record that was NOT opened.",
    ],
})

ROUTES.append({
    "route_id": "R08",
    "route_name": "Autophagy-dependent cell death (autosis)",
    "nccd2018_term": "Autophagy-dependent cell death / Autosis",
    "nccd2018_definition_verbatim":
        "Autophagy-dependent cell death. A form of RCD that mechanistically depends on the "
        "autophagic machinery (or components thereof). Autosis. A specific instance of "
        "autophagy-dependent cell death that critically relies on the plasma membrane "
        "Na^+^/K^+^-ATPase.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "Autophagy is normally how a cell survives starvation: it eats its own components for "
        "parts. Pushed hard enough it kills instead, and the killing form called autosis has its "
        "own fingerprint - swelling of the space around the nucleus - and its own dependency, the "
        "sodium-potassium pump in the plasma membrane. Cardiac glycosides, which block that pump, "
        "block the death.",
    "steps": [
        step("R08.S1", "Tat-Beclin 1 peptide, starvation or hypoxia-ischaemia",
             "excess autophagy: autophagosomes and autolysosomes accumulate", "induces",
             "liu2013", "autophagosome and autolysosome counts by electron microscopy"),
        step("R08.S2", "excess autophagy", "cell death not blocked by apoptosis or necroptosis "
             "inhibition", "causes, dose-dependently", "liu2013",
             "the inhibitor profile itself: blocked by autophagy inhibition, NOT by apoptosis or "
             "necroptosis inhibition",
             note="This exclusion pattern is what makes autosis a distinct route rather than "
                  "apoptosis with extra vesicles."),
        step("R08.S3", "plasma membrane Na+,K+-ATPase alpha-1 subunit",
             "autotic death, blocked by cardiac glycosides or by knockdown",
             "is required for", "liu2013",
             "rescue by a cardiac glycoside, plus focal perinuclear-space swelling morphology"),
    ],
    "cell_line_switch": {
        ln: {"verdict": "capable_in_principle_unmeasured",
             "basis": "The autophagic machinery and the sodium-potassium pump are present in all "
                      "mammalian cells; liu2013 worked in HeLa and rat neurons. No record read "
                      "here addresses our lines.", "source_key": "liu2013"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Electron microscopy for the perinuclear-space swelling, plus the pharmacological "
        "exclusion profile (autophagy inhibitor rescues, caspase inhibitor does not, cardiac "
        "glycoside rescues).",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None. No autophagy gene is in the panel.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are autophagy machinery (no BECN1, ATG5, ATG7, MAP1LC3B, ATP1A1).",
        "Autosis was defined with a peptide agonist and with starvation. A single amino-acid "
        "change in one of our 47 proteins is not known to induce it, and no record read here "
        "links any missense change to autosis.",
    ],
})

ROUTES.append({
    "route_id": "R09",
    "route_name": "Parthanatos",
    "nccd2018_term": "Parthanatos",
    "nccd2018_definition_verbatim":
        "Parthanatos. A modality of RCD initiated by PARP1 hyperactivation and precipitated by "
        "the consequent bioenergetic catastrophe coupled to AIF-dependent and MIF-dependent DNA "
        "degradation.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "PARP1's job is to mark DNA damage by building chains of ADP-ribose. Overwhelming damage "
        "makes it build so many chains that it drains the cell's NAD+ and therefore its ATP, and "
        "the chains themselves act as a signal: they reach the mitochondrion and send "
        "apoptosis-inducing factor to the nucleus, where DNA is degraded without any caspase "
        "involved. The relevance here is that this is the death route of DNA-damage overload, and "
        "our panel is full of DNA-repair genes.",
    "steps": [
        step("R09.S1", "severe alkylating DNA damage, oxidative stress, hypoxia or hypoglycaemia",
             "PARP1 hyperactivation", "triggers", "nccd2018",
             "poly(ADP-ribose) accumulation"),
        step("R09.S2", "PARP1 activation",
             "AIFM1 (AIF) translocated from mitochondria to the nucleus",
             "is required for the translocation of", "yu2002",
             "nuclear AIF by immunofluorescence, and rescue by a PARP inhibitor or PARP1 knockout",
             note="The record's own control: the death is prevented by PARP inhibitors or PARP1 "
                  "knockout and is CASPASE-INDEPENDENT, which separates it from R01."),
        step("R09.S3", "nuclear AIF (with MIF)",
             "large-scale DNA degradation and bioenergetic collapse", "precipitates", "nccd2018",
             "caspase-independent DNA fragmentation with NAD+/ATP depletion"),
    ],
    "cell_line_switch": {
        ln: {"verdict": "capable_in_principle_unmeasured",
             "basis": "PARP1 and AIFM1 are ubiquitous; yu2002 is mouse neurons. No record read "
                      "here addresses our lines.", "source_key": "yu2002"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Nuclear AIF plus rescue by a PARP inhibitor, with caspase inhibition failing to rescue.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box":
        "None directly. But note BRCA1 and BRCA2 are in the panel and PARP inhibition is their "
        "synthetic-lethal partner; hanna2021 itself screened against PARP inhibitors. That is a "
        "DRUG-SENSITIVITY relationship, not evidence that parthanatos is the route by which a "
        "BRCA1 change kills an unperturbed cell, and it must not be reported as such.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are parthanatos machinery (no PARP1, AIFM1, MIF).",
        "The temptation this route creates is specific and worth naming: our panel's DNA-repair "
        "genes make 'DNA damage overload' a plausible-sounding story for almost any change, and "
        "nothing in our instrument can distinguish it from any other route. A plausible story "
        "that no measurement can separate from its rivals is exactly what this project keeps "
        "retracting.",
    ],
})

ROUTES.append({
    "route_id": "R10",
    "route_name": "Mitochondrial permeability transition-driven necrosis",
    "nccd2018_term": "Mitochondrial permeability transition (MPT)-driven necrosis",
    "nccd2018_definition_verbatim":
        "Mitochondrial permeability transition (MPT)-driven necrosis. Specific form of RCD "
        "triggered by perturbations of the intracellular microenvironment and relying on CYPD.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "A different way for a mitochondrion to fail: not a BAX/BAK pore in the outer membrane "
        "but a sudden loss of the INNER membrane's selectivity, so solutes rush in, the organelle "
        "swells and the outer membrane tears. It depends on cyclophilin D, the product of PPIF, "
        "and the knockout experiment shows this route is genuinely separable from R01.",
    "steps": [
        step("R10.S1", "calcium overload or oxidative damage",
             "cyclophilin D (PPIF)-dependent permeability transition, mitochondrial swelling, "
             "outer-membrane rupture", "opens", "baines2005",
             "mitochondrial swelling and loss of membrane potential, with rescue by cyclosporin A "
             "or PPIF loss"),
        step("R10.S2", "PPIF loss", "protection from calcium- and oxidative-damage death but NOT "
             "from staurosporine or TNF-alpha death", "separates this route from the BCL2-family "
             "route", "baines2005",
             "the SELECTIVITY of the rescue, which is the discriminating observable",
             note="This is the cleanest 'two routes are not one route' experiment in the bank: "
                  "the same cells, one genetic change, opposite answers for two kinds of insult."),
    ],
    "cell_line_switch": {
        ln: {"verdict": "capable_in_principle_unmeasured",
             "basis": "Cyclophilin D is ubiquitous; baines2005 is mouse heart, liver, brain and "
                      "fibroblasts. No record read here addresses our lines.",
             "source_key": "baines2005"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Rescue by cyclosporin A (or PPIF loss) that does NOT rescue staurosporine-type death, "
        "plus mitochondrial swelling by imaging.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None. PPIF is not in the panel.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are MPT machinery (no PPIF, SLC25A4/5/6, VDAC).",
        "baines2005 is entirely mouse and entirely about ischaemia-reperfusion and calcium "
        "overload, neither of which a pooled culture screen imposes.",
    ],
})

ROUTES.append({
    "route_id": "R11",
    "route_name": "Lysosome-dependent cell death",
    "nccd2018_term": "Lysosome-dependent cell death (LDCD)",
    "nccd2018_definition_verbatim":
        "Lysosome-dependent cell death. A type of RCD demarcated by primary LMP and precipitated "
        "by cathepsins, with optional involvement of MOMP and caspases.",
    "is_death": True,
    "definition_only": True,
    "summary":
        "The lysosome holds protein-cutting enzymes at acid pH. If its membrane leaks first - "
        "before anything happens at the mitochondrion - those cathepsins get into the cytosol "
        "and digest the cell from inside. Included for completeness against the controlled "
        "vocabulary. NO arrow-level primary record was opened for this route in this unit, so it "
        "is a REGISTERED route, not a curated one.",
    "steps": [
        step("R11.S1", "primary lysosomal membrane permeabilisation",
             "cathepsins in the cytosol, then death", "precipitates, with MOMP and caspases "
             "optional", "nccd2018",
             "lysosomal membrane permeabilisation by a cathepsin-release assay, plus rescue by a "
             "cathepsin inhibitor",
             note="DEFINITION ONLY. This single arrow is the consensus definition restated; it is "
                  "not a curated mechanism and no experiment behind it was read."),
    ],
    "cell_line_switch": {
        ln: {"verdict": "unknown", "basis": "No record read.", "source_key": "none_opened"}
        for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Cathepsin release into the cytosol plus rescue by a cathepsin inhibitor, and the ORDER: "
        "lysosomal permeabilisation BEFORE mitochondrial.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None.",
    "panel_nodes": [],
    "cannot_say": [
        "This route is registered from a controlled vocabulary and nothing more. Its single arrow "
        "is a definition, not a curated claim.",
        "0 of 47 panel genes are lysosomal or cathepsin genes.",
    ],
})

ROUTES.append({
    "route_id": "R12",
    "route_name": "Entotic cell death",
    "nccd2018_term": "Entotic cell death",
    "nccd2018_definition_verbatim":
        "Entotic cell death. A type of RCD that originates from actomyosin-dependent "
        "cell-in-cell internalization (entosis) and is executed by lysosomes.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "A cell crawls inside its neighbour. The engulfed cell is alive when it goes in, and is "
        "then either digested by the host's lysosomes or let out again. It matters here for one "
        "reason the other routes do not share: entosis removes a cell from the counted population "
        "without any death programme running inside that cell, and the loss is driven by "
        "mechanics - adherens-junction compaction without integrin engagement - not by signalling.",
    "steps": [
        step("R12.S1", "matrix detachment with adherens-junction compaction force, no integrin "
             "engagement", "cell-in-cell internalisation (entosis)", "drives", "overholtzer2007",
             "cell-in-cell figures by imaging, and ROCK-inhibitor abrogation"),
        step("R12.S2", "internalised live cell", "degraded by host lysosomal enzymes, or released",
             "is executed by, or escapes", "overholtzer2007",
             "the fate of the internalised cell by time-lapse imaging - the ONLY way to tell "
             "digestion from release",
             note="The record states internalised cells can survive, escape and even proliferate, "
                  "so entosis does not always end in death. That makes it, in part, a look-alike "
                  "as well as a route."),
    ],
    "cell_line_switch": {
        ln: {"verdict": "unknown", "basis": "overholtzer2007 is human breast epithelial and "
             "carcinoma cells. Four of our lines are adherent and one (HAP1) is commonly grown "
             "adherent; none was tested. Entosis needs cell-cell contact at some density, which "
             "is a CULTURE CONDITION, not a property of the line.",
             "source_key": "overholtzer2007"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Time-lapse imaging of cell-in-cell structures. There is no biochemical marker: the "
        "observable is a picture of one cell inside another over time.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are entosis machinery (no ROCK1/2, CDH1, MYH9).",
        "Whether entosis happens at all in our screens is a function of plating density and "
        "culture format, which the data we hold does not record.",
    ],
})

ROUTES.append({
    "route_id": "R13",
    "route_name": "Anoikis",
    "nccd2018_term": "Anoikis",
    "nccd2018_definition_verbatim":
        "Anoikis. Specific variant of intrinsic apoptosis initiated by the loss of "
        "integrin-dependent anchorage.",
    "is_death": True,
    "definition_only": False,
    "summary":
        "An epithelial cell that loses its grip on the extracellular matrix kills itself. The "
        "signal is the absence of an integrin signal. It is a variant of R01 - BCL-2 "
        "overexpression protects - and it is listed separately because its TRIGGER is a "
        "mechanical and adhesive state rather than an internal defect.",
    "steps": [
        step("R13.S1", "disruption of epithelial cell-matrix interaction",
             "apoptosis (anoikis)", "induces", "frisch1994",
             "anchorage-dependence: death in suspension that does not occur on matrix",
             note="The record's controls are the interesting part: normal fibroblasts do NOT do "
                  "it, and v-Ha-ras or v-src transformation ABOLISHES it. So a transformed line "
                  "may well be anoikis-resistant by construction."),
        step("R13.S2", "anoikis signal", "BAX/BAK-dependent intrinsic apoptosis (route R01)",
             "is a variant of", "nccd2018",
             "see R01's observables; bcl-2 overexpression protects (frisch1994)"),
    ],
    "cell_line_switch": {
        ln: {"verdict": "probably_vetoed_in_an_attached_screen",
             "basis": "Anoikis is triggered by LOSS OF ANCHORAGE. Cells in an attached pooled "
                      "screen have anchorage, and frisch1994 reports that ras/src transformation "
                      "abolishes anoikis in any case. MY OWN JUDGEMENT, not a measurement: this "
                      "route is not expected to be the one a missense change takes in our "
                      "instrument.", "source_key": "frisch1994"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "Compare the same change in attached culture and in suspension. If death needs detachment, "
        "it is anoikis.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are ECM-integrin adhesion genes. ICAM1 is in the panel and IS an "
        "adhesion molecule, but it is an immunoglobulin-family cell-cell adhesion receptor, not "
        "an integrin binding extracellular matrix. Counting ICAM1 as an anoikis node would be a "
        "word-match, not a mechanism. (My own call, stated so it can be contested.)",
        "No record read here tests anoikis in any of our five lines.",
    ],
})

ROUTES.append({
    "route_id": "R14",
    "route_name": "NETotic cell death",
    "nccd2018_term": "NETotic cell death",
    "nccd2018_definition_verbatim":
        "NETotic cell death. A ROS-dependent modality of RCD restricted to cells of hematopoietic "
        "derivation and associated with NET extrusion.",
    "is_death": True,
    "definition_only": True,
    "summary":
        "A neutrophil can die by throwing its own chromatin out as a sticky net to trap bacteria. "
        "Registered for completeness. The vocabulary restricts it to cells of haematopoietic "
        "derivation, which is a real discriminator for our panel of lines - and it does NOT "
        "exclude HAP1, which is bone-marrow-derived.",
    "steps": [
        step("R14.S1", "reactive oxygen species in a cell of haematopoietic derivation",
             "extrusion of neutrophil extracellular traps, and death", "drives", "nccd2018",
             "extracellular DNA nets by imaging",
             note="DEFINITION ONLY; no experimental record for this route was opened."),
    ],
    "cell_line_switch": {
        "HAP1": {"verdict": "not_excluded_by_derivation_but_unknown",
                 "basis": "HAP1 is derived from KBM-7, a chronic myelogenous leukaemia of bone "
                          "marrow origin, so the vocabulary's restriction to haematopoietic "
                          "derivation does NOT exclude it. Whether a near-haploid CML-derived "
                          "line can extrude NETs is not addressed by any record read here, and "
                          "NET extrusion is a differentiated-neutrophil behaviour.",
                 "source_key": "cellosaurus_hap1"},
        "OVCAR8": {"verdict": "vetoed", "basis": "Ovarian adenocarcinoma: not of haematopoietic "
                   "derivation.", "source_key": "cellosaurus_ovcar8"},
        "MELJUSO": {"verdict": "vetoed", "basis": "Cutaneous melanoma: not haematopoietic.",
                    "source_key": "cellosaurus_meljuso"},
        "A375": {"verdict": "vetoed", "basis": "Amelanotic melanoma: not haematopoietic.",
                 "source_key": "cellosaurus_a375"},
        "HA1E": {"verdict": "vetoed", "basis": "Transformed fetal kidney epithelium: not "
                 "haematopoietic.", "source_key": "cellosaurus_ha1e"},
    },
    "distinguishing_observable_from_lookalikes":
        "Extracellular chromatin nets by imaging or extracellular DNA quantification.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None.",
    "panel_nodes": [],
    "cannot_say": [
        "Registered from the vocabulary only; no experimental record opened.",
        "The veto for four of five lines is a veto by DERIVATION taken from the consensus "
        "definition. It is the only route in this bank that the cell-line switch excludes "
        "outright, and even that leaves HAP1 unresolved rather than capable.",
    ],
})

ROUTES.append({
    "route_id": "R15",
    "route_name": "Immunogenic cell death",
    "nccd2018_term": "Immunogenic cell death (ICD)",
    "nccd2018_definition_verbatim":
        "Immunogenic cell death. A form of RCD that is sufficient to activate an adaptive immune "
        "response in immunocompetent hosts.",
    "is_death": True,
    "definition_only": True,
    "summary":
        "A category defined by its CONSEQUENCE in an organism, not by its machinery in a cell. "
        "Registered because the controlled vocabulary lists it, and vetoed for a reason that is "
        "unusually clean: the definition requires an immunocompetent host, and a dish of edited "
        "human cells has no adaptive immune system. This is the one route the instrument rules "
        "out by construction rather than by missing a measurement.",
    "steps": [
        step("R15.S1", "a dying cell", "an adaptive immune response in an immunocompetent host",
             "is sufficient to activate", "nccd2018",
             "an immune response in a host animal: an in vivo experiment, by definition",
             note="DEFINITION ONLY."),
    ],
    "cell_line_switch": {
        ln: {"verdict": "vetoed_by_definition",
             "basis": "The definition requires an immunocompetent host. A pooled in vitro screen "
                      "has none, for any of the five lines.", "source_key": "nccd2018"}
        for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "An in vivo immunisation experiment. Not applicable to a culture screen.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None, and none is possible in this instrument.",
    "panel_nodes": [],
    "cannot_say": [
        "Nothing about this route can be addressed by our data, and that is a property of the "
        "definition, not a gap in our curation.",
    ],
})

# --------------------------------------------------------------------------------------
# THE LOOK-ALIKES. This group is the point of the exercise. A pooled screen counts barcodes; a
# cell dividing at 90% of the control rate loses the same barcode share as a cell that dies.
# --------------------------------------------------------------------------------------

ROUTES.append({
    "route_id": "L01",
    "route_name": "Cellular senescence (LOOK-ALIKE: not death)",
    "nccd2018_term": "Cellular senescence",
    "nccd2018_definition_verbatim":
        "Cellular senescence. Irreversible loss of proliferative potential associated with "
        "specific morphological and biochemical features, including the senescence-associated "
        "secretory phenotype (SASP). Cellular senescence does not constitute a form of RCD.",
    "is_death": False,
    "definition_only": False,
    "summary":
        "The cell is alive, metabolically active, often larger and flatter than its neighbours, "
        "and it will never divide again. The controlled vocabulary states in its own words that "
        "this is NOT a form of regulated cell death. In a barcode count it is indistinguishable "
        "from death, because what the count measures is descendants.",
    "steps": [
        step("L01.S1", "damage, oncogenic stress or replicative exhaustion",
             "irreversible loss of proliferative potential, with SASP", "causes", "nccd2018",
             "the vocabulary's own criteria: irreversible arrest plus the secretory phenotype"),
        step("L01.S2", "senescent human cell",
             "beta-galactosidase activity detectable histochemically at pH 6", "expresses",
             "dimri1995",
             "senescence-associated beta-galactosidase at pH 6, which is ABSENT from presenescent "
             "cells, from QUIESCENT cells and from TERMINALLY DIFFERENTIATED cells",
             note="This one record supplies the discriminator against both other look-alikes: it "
                  "separates senescence from quiescence (merely not dividing now) and from "
                  "differentiation. It is the single most useful observable in the look-alike "
                  "group."),
        step("L01.S3", "a senescent cell in a pooled screen",
             "its barcode's share of the library falls, exactly as a dead cell's would",
             "produces no descendants, so", "d018",
             "NONE. This is the arrow the instrument cannot see, and it is why task 3 cannot be "
             "graded from log fold change.",
             note="OUR OWN REASONING about the assay, labelled as such, not a literature claim."),
    ],
    "cell_line_switch": {
        "HAP1": {"verdict": "unknown", "basis": "Senescence programmes are usually p53/p21 or "
                 "p16-dependent; HAP1 carries a TP53 missense allele of unmeasured consequence "
                 "and its CDKN2A status was not read.", "source_key": "cellosaurus_hap1"},
        "OVCAR8": {"verdict": "unknown", "basis": "Homozygous TP53 splice mutation argues against "
                   "a p53-driven senescence programme; other programmes were not assessed.",
                   "source_key": "cellosaurus_ovcar8"},
        "MELJUSO": {"verdict": "unknown", "basis": "No relevant record read.",
                    "source_key": "none_opened"},
        "A375": {"verdict": "unknown_cdkn2a_null", "basis": "A375 carries TWO homozygous CDKN2A "
                 "nonsense alleles (p.Glu61Ter and p.Glu69Ter), so the p16 arm of senescence is "
                 "compromised. That is a record-based statement about the GENE, not a "
                 "measurement of the programme.", "source_key": "cellosaurus_a375"},
        "HA1E": {"verdict": "unknown_immortalised", "basis": "HA1E carries integrated hTERT and "
                 "SV40 large T antigen, i.e. it was constructed to bypass the two commonest "
                 "senescence barriers. Replicative senescence is therefore not expected; "
                 "stress-induced senescence was not assessed.",
                 "source_key": "cellosaurus_ha1e"},
    },
    "distinguishing_observable_from_lookalikes":
        "Senescence-associated beta-galactosidase at pH 6 (dimri1995), ideally with a "
        "proliferation marker and a live/dead marker so that 'alive and not dividing' is "
        "distinguished from 'dead'.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None. The box sells no cell-state readout of any kind.",
    "panel_nodes": [],
    "cannot_say": [
        "0 of 47 panel genes are senescence effectors (no CDKN1A, CDKN2A, TP53, RB1).",
        "A375's CDKN2A nonsense alleles and HA1E's hTERT/large-T construction are facts about the "
        "LINES, not measurements of whether senescence runs. They narrow the hypothesis space; "
        "they do not close it.",
        "In our data this look-alike is INDISTINGUISHABLE from every route above. That is not a "
        "limitation of this bank, it is the finding.",
    ],
})

ROUTES.append({
    "route_id": "L02",
    "route_name": "Differentiation (LOOK-ALIKE: not death)",
    "nccd2018_term": "(not in the NCCD vocabulary: not a death mode)",
    "nccd2018_definition_verbatim": None,
    "is_death": False,
    "definition_only": False,
    "summary":
        "A cell that commits to a mature identity usually stops dividing. It is alive, it is "
        "working, and its barcode still disappears from the library. Our panel contains "
        "lineage transcription factors - SOX10 in melanoma, PAX8 in ovarian, FOXA2, ARNT - whose "
        "damage could plausibly change identity rather than viability, and the readout cannot "
        "tell the difference.",
    "steps": [
        step("L02.S1", "a terminally differentiated human cell",
             "NO senescence-associated beta-galactosidase at pH 6", "lacks the marker that "
             "senescent cells carry", "dimri1995",
             "the pH 6 beta-galactosidase stain, which is negative in terminally differentiated "
             "keratinocytes and positive in senescent ones",
             note="This is the arrow that makes differentiation distinguishable from senescence. "
                  "The record states the marker 'was absent from quiescent fibroblasts and "
                  "terminally differentiated keratinocytes'."),
        step("L02.S2", "differentiated, non-dividing cell",
             "its barcode's share of the library falls", "produces no descendants, so", "d018",
             "NONE in this instrument. Lineage-marker expression or a morphology readout would be "
             "needed, and neither is purchasable.",
             note="OUR OWN REASONING, labelled as such."),
    ],
    "cell_line_switch": {
        "HAP1": {"verdict": "plausible_unmeasured", "basis": "A chronic myelogenous leukaemia "
                 "derivative; myeloid differentiation is the classic example of screen depletion "
                 "without death. No record read here measures it in HAP1.",
                 "source_key": "none_opened"},
        "MELJUSO": {"verdict": "plausible_unmeasured", "basis": "Melanoma; SOX10 is in the panel "
                    "and is a melanocyte lineage factor. No record read.",
                    "source_key": "none_opened"},
        "A375": {"verdict": "plausible_unmeasured", "basis": "Melanoma; same SOX10 argument.",
                 "source_key": "none_opened"},
        "OVCAR8": {"verdict": "plausible_unmeasured", "basis": "Ovarian; PAX8 is in the panel and "
                   "is an ovarian/thyroid lineage factor. No record read.",
                   "source_key": "none_opened"},
        "HA1E": {"verdict": "plausible_unmeasured", "basis": "Kidney epithelium; FOXA2 and ARNT "
                 "are in the panel. No record read.", "source_key": "none_opened"},
    },
    "distinguishing_observable_from_lookalikes":
        "Lineage-marker expression (flow cytometry or imaging) with a live/dead marker, plus a "
        "NEGATIVE pH 6 beta-galactosidase stain to rule out senescence.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box": "None.",
    "panel_nodes": ["SOX10", "PAX8", "FOXA2", "ARNT"],
    "cannot_say": [
        "The panel-node list here is MY OWN assignment of four genes to 'lineage transcription "
        "factor', by their known roles. It is NOT a measurement that damaging them causes "
        "differentiation in our lines, and no record read here shows that.",
        "The barcode arrow is this project's own arithmetic (D-018), not a literature claim. No "
        "record opened in this unit demonstrates differentiation-driven depletion in a pooled "
        "base-editing screen.",
    ],
})

ROUTES.append({
    "route_id": "L03",
    "route_name": "Simply dividing more slowly (LOOK-ALIKE: not death)",
    "nccd2018_term": "(not in the NCCD vocabulary: not a death mode)",
    "nccd2018_definition_verbatim": None,
    "is_death": False,
    "definition_only": False,
    "summary":
        "The look-alike with no biology in it at all, and the one that matters most. A pooled "
        "screen reports how a barcode's SHARE of the library changed between two time points. "
        "Share is set by relative growth rate. A cell that divides at 90% of the control rate, "
        "forever alive, loses share at a rate indistinguishable from a cell that dies. The "
        "primary literature is explicit that the quantity a pooled screen measures is FITNESS, "
        "and that measuring death instead needs a different instrument.",
    "steps": [
        step("L03.S1", "a pooled cytosine-base-editor screen",
             "sgRNA abundance under positive or negative selection", "reports", "hanna2021",
             "NONE. The paper that produced our log fold change table describes no cell-death "
             "readout of any kind.",
             note="This is the source of our own data. Its abstract names 'pooled screens', "
                  "'positive and negative selection screens' and sgRNA libraries, and no "
                  "death assay. Read method ABSTRACT: the full text was not opened in this unit, "
                  "so the stronger claim 'the paper contains no death readout anywhere' is NOT "
                  "made here."),
        step("L03.S2", "a pooled CRISPR dropout screen",
             "a FITNESS effect per gene", "measures", "hart2015",
             "none: the quantity is explicitly a fitness measure ('core fitness genes', "
             "'context-dependent fitness genes')",
             note="An independent record, different authors, different technology (knockout not "
                  "base editing), agreeing on what the readout IS. Note this is not "
                  "corroboration of a biological claim; it is two descriptions of the same class "
                  "of instrument."),
        step("L03.S3", "measuring cell death as distinct from growth",
             "live and dead markers + high-throughput time-lapse imaging + a mathematical model",
             "requires", "forcina2017",
             "THE observable, and its price: STACK-class measurement. This is what the box would "
             "have to sell for task 3 to be gradeable.",
             note="Two human cancer lines, 1,800+ compounds. The relevance is methodological: "
                  "these authors needed a purpose-built kinetic assay to separate death from "
                  "growth, which is direct evidence that an endpoint population measure cannot."),
        step("L03.S4", "a cell dividing at 90% of the control rate",
             "the same barcode-share loss as a cell that died", "produces", "d018",
             "NONE in this instrument, by construction.",
             note="OUR OWN REASONING. The arithmetic: share is the ratio of this clone's doublings "
                  "to the population's, so any growth-rate deficit compounds over the screen's "
                  "duration exactly as a survival deficit does."),
    ],
    "cell_line_switch": {
        ln: {"verdict": "always_available",
             "basis": "Every line can divide more slowly. This look-alike has no switch: it is "
                      "available in all five lines, at all times, for every change.",
             "source_key": "d018"} for ln in ALL_LINES
    },
    "distinguishing_observable_from_lookalikes":
        "A division-rate measurement per clone, or any live/dead-resolved kinetic assay. The "
        "minimum is a death-specific marker measured over time (forcina2017's class of "
        "instrument); a single endpoint abundance cannot do it however precisely it is measured.",
    "observable_purchasable_in_box": False,
    "box_menu_item": None,
    "indirect_test_in_box":
        "be_guide and be_screen:<CELL LINE> buy RELIABILITY and BREADTH for the same quantity. "
        "They make the log fold change better measured. They do not make it a different "
        "quantity, and no amount of them separates slow growth from death.",
    "panel_nodes": [],
    "cannot_say": [
        "Nothing in the box distinguishes this from any of R01 to R15. This single row is the "
        "reason the honest look-alike audit count below is what it is.",
        "hanna2021 was read at ABSTRACT level. The claim made here is about what the abstract "
        "describes, not a verified claim that the paper contains no death readout anywhere.",
    ],
})

# --------------------------------------------------------------------------------------
# PRESPECIFIED TEST (a): completeness against an INDEPENDENT controlled vocabulary.
# Every row below is an entry of Box 1 'Operational definitions' in Galluzzi L et al.,
# Cell Death Differ 2018 (PMID 29362479), read PART (that box in full, verbatim). The vocabulary
# was compiled by the Nomenclature Committee on Cell Death, which is independent of this project.
# `kind` is the vocabulary's OWN classification, not ours.
# --------------------------------------------------------------------------------------

NCCD2018_BOX1 = [
    ("Accidental cell death (ACD)", "not_regulated", None,
     "Uncontrollable physical disassembly of the plasma membrane. In a pooled screen this acts "
     "on all cells alike and is not variant-specific, so it is registered, not curated."),
    ("Anoikis", "rcd_variant", "R13", None),
    ("Autophagy-dependent cell death", "rcd", "R08", None),
    ("Autosis", "rcd_instance", "R08", "Curated as a step inside R08."),
    ("Cell death", "definition", None, "A definition, not a modality."),
    ("Cellular senescence", "explicitly_not_rcd", "L01",
     "The vocabulary states in its own words that senescence does not constitute a form of RCD. "
     "We curate it as a LOOK-ALIKE."),
    ("Efferocytosis", "not_a_death_mode", None,
     "Clearance of already-dead cells by phagocytes. No phagocytes in our screen."),
    ("Entotic cell death", "rcd", "R12", None),
    ("Extrinsic apoptosis", "rcd", "R02", None),
    ("Ferroptosis", "rcd", "R07", None),
    ("Immunogenic cell death", "rcd", "R15", "Vetoed in vitro by its own definition."),
    ("Intrinsic apoptosis", "rcd", "R01", None),
    ("Lysosome-dependent cell death", "rcd", "R11", "DEFINITION ONLY in our bank."),
    ("Mitochondrial permeability transition (MPT)-driven necrosis", "rcd", "R10", None),
    ("Mitotic catastrophe", "explicitly_not_rcd_per_se", "R04",
     "The vocabulary says mitotic catastrophe is not per se a form of RCD."),
    ("Mitotic death", "rcd_variant", "R04", "Curated as a step inside R04."),
    ("Necroptosis", "rcd", "R05", None),
    ("NETotic cell death", "rcd", "R14", "DEFINITION ONLY in our bank."),
    ("Parthanatos", "rcd", "R09", None),
    ("Programmed cell death (PCD)", "definition", None, "A definition, not a modality."),
    ("Pyroptosis", "rcd", "R06", None),
    ("Regulated cell death (RCD)", "definition", None, "A definition, not a modality."),
]

# Routes in our bank with NO entry in the independent vocabulary. This is the half of the
# completeness test that matters most, and it runs the other way: the controlled vocabulary of
# CELL DEATH has no field for two of the three things our instrument most likely measures.
NOT_IN_NCCD = [
    ("L02", "Differentiation",
     "Not a death mode, so the cell-death vocabulary has no entry for it. A source with no field "
     "for a fact is silent on it: the absence of 'differentiation' from Box 1 is NOT evidence "
     "that differentiation does not cause barcode loss."),
    ("L03", "Simply dividing more slowly",
     "Not a death mode, and not a cell state at all - a rate. The cell-death vocabulary cannot "
     "name it, and it is the single most likely explanation for a small negative log fold change "
     "in a pooled screen."),
    ("R03", "p53-dependent apoptosis / p53-dependent arrest",
     "p53 is an INITIATOR in the vocabulary's scheme, not a modality; its death exit is intrinsic "
     "apoptosis and its arrest exit is not death at all. Curated separately because the brief "
     "names it and because its two exits are the clearest case of one trigger, two outcomes, one "
     "number."),
]


# --------------------------------------------------------------------------------------
# Emitters
# --------------------------------------------------------------------------------------

def slug(name):
    out = []
    for ch in name.lower():
        if ch.isalnum():
            out.append(ch)
        elif out and out[-1] != "-":
            out.append("-")
    return "".join(out).strip("-")[:48]


def write_routes(outdir):
    rdir = os.path.join(outdir, "T3-Q3-routes")
    os.makedirs(rdir, exist_ok=True)
    paths = []
    for r in ROUTES:
        doc = dict(r)
        doc["schema"] = "T3-Q3-SCHEMA.md v1"
        doc["curated_by"] = "Track 3 Queen 3 (route bank), 2026-12-02"
        doc["box_menu_at_curation"] = BOX_MENU
        doc["n_steps"] = len(r["steps"])
        doc["n_steps_unsourced"] = sum(
            1 for s in r["steps"] if s["source_key"] == "none_opened")
        doc["n_steps_read_full_or_part"] = sum(
            1 for s in r["steps"] if s["read_method"] in ("FULL", "PART"))
        p = os.path.join(rdir, "T3-Q3-%s-%s.json" % (r["route_id"], slug(r["route_name"])))
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(doc, fh, indent=2, ensure_ascii=True)
            fh.write("\n")
        paths.append(p)
    return paths


def write_lookalike_audit(outdir):
    """PRESPECIFIED TEST (b): for each route, does the bank name an observable that separates it
    from slower division, and can that observable be bought from the box's menu?"""
    p = os.path.join(outdir, "T3-Q3-lookalike-audit.csv")
    cols = ["route_id", "route_name", "is_death", "definition_only", "n_steps",
            "n_steps_unsourced", "names_distinguishing_observable",
            "observable_purchasable_in_box", "box_menu_item", "indirect_test_in_box_exists",
            "panel_nodes_measured", "n_panel_nodes"]
    with open(p, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in ROUTES:
            obs = r["distinguishing_observable_from_lookalikes"]
            names_obs = bool(obs) and not obs.strip().lower().startswith("none")
            indirect = r["indirect_test_in_box"]
            w.writerow([
                r["route_id"], r["route_name"], r["is_death"], r["definition_only"],
                len(r["steps"]),
                sum(1 for s in r["steps"] if s["source_key"] == "none_opened"),
                names_obs, r["observable_purchasable_in_box"], r["box_menu_item"] or "",
                not indirect.strip().lower().startswith("none"),
                ";".join(r["panel_nodes"]), len(r["panel_nodes"]),
            ])
    return p


def write_vocabulary(outdir):
    p = os.path.join(outdir, "T3-Q3-nccd2018-vocabulary.csv")
    with open(p, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["nccd2018_term", "nccd_classification", "our_route_id", "coverage", "note",
                    "source", "read_method"])
        s = SOURCES["nccd2018"]
        for term, kind, rid, note in NCCD2018_BOX1:
            if rid:
                cov = "definition_only" if any(
                    r["route_id"] == rid and r["definition_only"] for r in ROUTES) else "curated"
            else:
                cov = "registered_not_a_modality"
            w.writerow([term, kind, rid or "", cov, note or "", s["citation"], s["read_method"]])
        for rid, name, note in NOT_IN_NCCD:
            w.writerow(["(no entry in Box 1)", "absent_from_vocabulary", rid,
                        "ours_only", "%s - %s" % (name, note), s["citation"], s["read_method"]])
    return p


def write_panel_coverage(outdir):
    p = os.path.join(outdir, "T3-Q3-panel-node-coverage.csv")
    with open(p, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["route_id", "route_name", "panel_nodes", "n_panel_nodes", "n_panel_total",
                    "frac_of_panel", "measure"])
        for r in ROUTES:
            n = len(r["panel_nodes"])
            w.writerow([
                r["route_id"], r["route_name"], ";".join(r["panel_nodes"]), n, len(PANEL_47),
                round(n / float(len(PANEL_47)), 4),
                "count of gene symbols assigned to this route by this curation, over the 47 gene "
                "symbols in C:\\Temp\\ffff\\curated\\per_gene_summary.csv. The ASSIGNMENT is "
                "ours; the gene list is the instrument's.",
            ])
    return p


def write_sources(outdir):
    p = os.path.join(outdir, "T3-Q3-sources.csv")
    used = {}
    for r in ROUTES:
        for s in r["steps"]:
            used.setdefault(s["source_key"], set()).add(r["route_id"])
        for ln, sw in r["cell_line_switch"].items():
            if isinstance(sw, dict) and sw.get("source_key"):
                used.setdefault(sw["source_key"], set()).add(r["route_id"])
    with open(p, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source_key", "type", "read_method", "pmid", "doi", "url", "citation",
                    "read_note", "used_by_routes"])
        for k in sorted(used):
            s = SOURCES[k]
            w.writerow([k, s["type"], s["read_method"], s.get("pmid") or "",
                        s.get("doi") or "", s.get("url") or "", s["citation"], s["read_note"],
                        ";".join(sorted(used[k]))])
    return p


def summary():
    rcd_terms = [t for t in NCCD2018_BOX1
                 if t[1] in ("rcd", "rcd_variant", "rcd_instance")]
    rcd_covered = [t for t in rcd_terms if t[2]]
    def_only = sorted({r["route_id"] for r in ROUTES if r["definition_only"]})
    unsourced = [(r["route_id"], s["step_id"]) for r in ROUTES for s in r["steps"]
                 if s["source_key"] == "none_opened"]
    return {
        "n_route_files": len(ROUTES),
        "n_steps_total": sum(len(r["steps"]) for r in ROUTES),
        "n_steps_unsourced": len(unsourced),
        "unsourced_steps": unsourced,
        "nccd_rcd_terms": len(rcd_terms),
        "nccd_rcd_terms_with_a_file": len(rcd_covered),
        "routes_definition_only": def_only,
        "routes_in_brief_required_set": 9,
        "routes_added_beyond_the_brief": [
            r["route_id"] for r in ROUTES
            if r["route_id"] in ("R09", "R10", "R11", "R12", "R13", "R14", "R15")],
        "n_routes_naming_a_distinguishing_observable": sum(
            1 for r in ROUTES if r["distinguishing_observable_from_lookalikes"]
            and not r["distinguishing_observable_from_lookalikes"].strip().lower()
            .startswith("none")),
        "n_routes_whose_observable_is_purchasable_in_box": sum(
            1 for r in ROUTES if r["observable_purchasable_in_box"]),
        "n_routes_with_an_indirect_test_in_box": sum(
            1 for r in ROUTES if not r["indirect_test_in_box"].strip().lower()
            .startswith("none")),
        "box_menu_items": len(BOX_MENU),
        "panel_size": len(PANEL_47),
        "panel_nodes_by_route": {r["route_id"]: len(r["panel_nodes"]) for r in ROUTES},
    }


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(outdir, exist_ok=True)
    paths = write_routes(outdir)
    paths.append(write_lookalike_audit(outdir))
    paths.append(write_vocabulary(outdir))
    paths.append(write_panel_coverage(outdir))
    paths.append(write_sources(outdir))
    s = summary()
    with open(os.path.join(outdir, "T3-Q3-summary.json"), "w", encoding="utf-8",
              newline="\n") as fh:
        json.dump(s, fh, indent=2)
        fh.write("\n")
    for p in paths:
        print("wrote", p)
    print(json.dumps(s, indent=2))


if __name__ == "__main__":
    main()
