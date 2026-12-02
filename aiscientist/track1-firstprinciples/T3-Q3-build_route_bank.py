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
        "read_note": "PubMed abstract. States cells lacking both Bax and Bak are completely "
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
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Caspase-9 depletion abrogates cytochrome c-inducible "
                     "activation of caspases-2,-3,-6,-7,-8,-10; caspase-3 is required for four of "
                     "them. Cell-free extracts, Jurkat.",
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
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Chromosome missegregation in diploid human cells causes a "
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
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. RIP3 is required for TNF-induced programmed necrosis and "
                     "regulates necrosis-specific RIP1 phosphorylation.",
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
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Erastin inhibits cystine uptake by system xc-, voiding the "
                     "cell's antioxidant defences and causing iron-dependent oxidative death; "
                     "ferrostatin-1 blocks it; the death needs iron and no other metal.",
    },
    "yang2014": {
        "citation": "Yang WS, SriRamaratnam R, Welsch ME, et al. Regulation of ferroptotic cancer "
                    "cell death by GPX4. Cell. 2014;156:317-331.",
        "pmid": "24439385", "doi": "10.1016/j.cell.2013.12.010", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. GPX4 over- and under-expression modulates the lethality of "
                     "12 ferroptosis inducers but not 11 other lethal compounds; sensitivity was "
                     "profiled across 177 cancer cell lines.",
    },
    "kagan2017": {
        "citation": "Kagan VE, Mao G, Qu F, et al. (Doll S, co-author). Oxidized arachidonic and "
                    "adrenic PEs navigate cells to ferroptosis. Nat Chem Biol. 2017;13:81-90.",
        "pmid": "27842066", "doi": "10.1038/nchembio.2238", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Oxidation in ferroptosis occurs on phosphatidylethanolamines "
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
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Mitochondrial p53 binds SLC25A28 and raises its activity, "
                     "accumulating redox-active iron and driving ferroptosis. Hepatic stellate "
                     "cells, NOT any of our five lines.",
    },
    "sun2016": {
        "citation": "Sun X, Niu X, Chen R, et al. Metallothionein-1G facilitates sorafenib "
                    "resistance through inhibition of ferroptosis. Hepatology. 2016;64:488-500.",
        "pmid": "27015352", "doi": "10.1002/hep.28574", "type": "primary_research",
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. NFE2L2 (NRF2) activation is essential for MT-1G induction, "
                     "and MT-1G knockdown increases lipid peroxidation and ferroptosis. "
                     "Hepatocellular carcinoma cells, NOT our lines.",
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
        "read_note": "PubMed abstract. Tat-Beclin 1 causes death blocked by autophagy inhibition "
                     "but not by apoptosis or necroptosis inhibition; cardiac glycosides and "
                     "knockdown of the Na+,K+-ATPase alpha-1 subunit block it. HeLa, rat neurons.",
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
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. Names anoikis; bcl-2 overexpression protects; normal "
                     "fibroblasts do not undergo it and ras/src transformation abrogates it.",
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
        "read_method": "ABSTRACT",
        "read_note": "PubMed abstract. To measure cell DEATH as distinct from growth the authors "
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
