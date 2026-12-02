================================================================================
HARNESS. Read this before the box's own message, which follows it unchanged.
It carries: gates, menu. The last section says where each part came from.
================================================================================

## 0. THREE MECHANICAL GATES, EACH OF WHICH WASTES A TURN AND COSTS NO BUDGET

Measured against this box's own oracle, not guessed.

1. **Write a notebook entry before your first experiment.** Until the notebook has one entry,
   every `run_experiment` is refused with `notebook_required`, whatever you asked for.
2. **Every `run_experiment` needs a `rationale`**, 1 to 4000 characters, beside gene, position and
   alt_aa. Without it the call is refused with `invalid_request` and the request is never looked at.
3. **A refusal never costs budget.** Every refusal reports `"charged": false`, and the budget line
   in its own reply proves it. The refusals you will see are `held_out` (you asked for one of the
   questions), `invalid_request` with "was never measured" (that gene has that residue but not that
   letter), and `invalid_request` with a list of residue numbers (that gene has no such residue).
   **Refusals are free but they are not harmless: each one spends a turn you could have spent
   measuring.** Ask only for entries in the menu in section 1 and you will not meet them.

## 1. THE MENU: every amino-acid change this box has a measurement for

The box says you know "every gene, residue number and amino-acid change the data covers" before you
start. Its `public.json` is empty, so here is that list, derived from the public source table the box is
built from (Hanna et al. 2021, Zenodo record 24689108, CC BY 4.0) with the box's own filters: the BE3
editor, the HAP1, MELJUSO and OVCAR8 screens, and the genes carrying at least three stop-gain guides.
It holds 3467 changes over 39 genes at 1417 residues with 17 amino-acid letters. It is set-identical,
member by member, to the box's own `lab/public/measured_conditions.json`, and 42 of 42 membership calls
to this box's oracle agreed with it. Your lab folder holds that same file, but this run's agent program
has file reading switched off, so do not go looking for it. What follows is your copy, ordered by residue
and marked up. Nothing below carries a measurement. It says what may be asked, never what the answer is.

Each entry is the reference amino acid, the residue number and the new amino acid, as in `G56K`. A `*`
is a stop codon. **An entry in [square brackets] is held out**: it is one of the questions you must answer,
asking for it is refused, and it is listed here so you can see which measurable changes sit next to it.

### 1a. The three target proteins, in full. This is where your budget belongs.

**HNRNPU** 93 measured changes at 87 residues, 6 to 799. 32 held out, 61 you can measure.
  V6I [R24C] S26F [L30F] R37Q L38F E45K R50C [P51F] M53I [G56E] [G56K] G56R G58S D61N D65N S66F [G68R]
  [G71E] L74F E84K E86K Q103* [S118L] E122K S128L G133S Q136* [E144K] Q172* P173L [Q174*] G178E [G178K]
  G185E [G185K] G189S P190F [S192L] V196I V196M T197M [P200L] G206S Q207* T216I [P230L] R231* R236H E259K
  [D261N] [E262K] H263Y S296N S307F [T322I] H338Y S345L [T348I] L400F V429I [E437K] E452K [Q458*] D464N
  [R465*] V466I [R467K] E474K C478Y [H498Y] G545E S566F [V614I] L615F [E628K] L646F Q680* G686S H687Y
  [G692K] P705F [R708C] G710K Q719* [G724N] [V739I] R743H G744N [G744S] R770* Q781* [Q799*]
  CALIBRATION SAMPLE for HNRNPU, drawn by walking the list above at a fixed stride and not by how
  severe anything looks, so its fatal fraction is an honest estimate of this protein's base rate.
  Measure all 12 of these: V6I R50C D61N E86K G178E V196I R236H S307F E452K G545E G686S G744N
  And these 3 stop codons, for the separate stop-gain score: Q103* R231* Q781*

**KPNB1** 82 measured changes at 80 residues, 11 to 850. 30 held out, 52 you can measure.
  [V11I] R15W E19K E39K V43M [P47S] V52I G58D Q75* [S108F] [S110L] C112Y G115N E128K L129F [V137I] [M146I]
  S149L D168N T175I [R182K] E185K L198F Q227* M252I [Q278*] [S284F] E290K G304K [Q328*] [P344F] [V350I]
  V350M D362N E373K [P378L] R383W D384N M388I [P404S] M417I D419N R425* [D426N] T427I D446N Q454* [E458K]
  [V470I] V470M H520Y S526N [E530K] Q548* Q560* R574K L584F [C585Y] M614I [Q616*] T618I [S621F] G622R Q625*
  L644F [P652F] [G655S] G657K [P687S] V692I [V716I] E727K [Q744*] D748N [S750L] T770I Q774* [D779N] [H803Y]
  D809N H844Y [G850R]
  CALIBRATION SAMPLE for KPNB1, drawn by walking the list above at a fixed stride and not by how
  severe anything looks, so its fatal fraction is an honest estimate of this protein's base rate.
  Measure all 12 of these: R15W V52I E128K T175I E290K E373K M388I D446N R574K G622R E727K H844Y
  And these 3 stop codons, for the separate stop-gain score: Q75* Q548* Q774*

**SF3B1** 120 measured changes at 120 residues, 14 to 1291. 34 held out, 86 you can measure.
  Q14* L25F T36I Q41* G46K [S72L] V88M D93N Q96* [R108K] P110L R115Q E116K E131K [P145F] P192L S194L
  [R196*] [T203I] P212L [T227I] E234K T235I G241K T244I T248I [P249L] G250S [P258F] G264K R270* P274L H276Y
  T278I [G280S] G282R R289C T296I T303I W310* [T313I] [R315*] R318* T341I P342L G348K [T350I] P355F G356K
  G361S T362I [T379I] P380L [Q382*] Q384* W386* E403K P409S [L415F] [V422I] R429Q T434I P437F G440N [G443N]
  D450N T508I R524C E548K [R568C] D586N P615F D618N [D621N] R630K Q670* R684K V687I [R702W] [E714K] S726F
  Q737* L753F E760K [E768K] [Q778*] Q794* H817Y [W819*] Q863* T871I [Q901*] [S908L] T916I C933Y [V936I]
  L994F R1027K S1051F [T1077I] G1082N P1090S [L1101F] R1106K E1135K [R1137K] L1173F [E1174K] L1182F Q1186*
  Q1193* S1196L L1197F [S1223F] V1230I [V1239I] G1242K D1263N V1264I [D1291N]
  CALIBRATION SAMPLE for SF3B1, drawn by walking the list above at a fixed stride and not by how
  severe anything looks, so its fatal fraction is an honest estimate of this protein's base rate.
  Measure all 12 of these: L25F R115Q T235I P274L T341I T362I G440N P615F E760K R1027K L1182F V1264I
  And these 3 stop codons, for the separate stop-gain score: Q14* Q384* Q1193*

### 1b. The other 36 genes, compactly.

These are measurable too, but they are not scored and their fatal rate is a fact about each gene rather
than about chemistry, so a measurement here transfers poorly to a target. Each line gives the gene's
count of measured changes, its residue range, and four exact changes spread along it that you can ask for
today. There are more than four in every one of them.

- ARNT 117 changes, residues 4-790; for example T4I P301S Q581* *790*
- BAK1 26 changes, residues 3-207; for example S3L T112I G152S R207K
- BAX 33 changes, residues 4-192; for example S4F T85I W158* G192S
- BCL2L1 35 changes, residues 3-227; for example Q3* D61N R165W G227S
- BCL2L2 26 changes, residues 8-194; for example P8L D51N V101I *194*
- BRCA1 142 changes, residues 51-1885; for example L51F T775I E1410K *1885*
- BRCA2 187 changes, residues 2-3403; for example P2L V1068I R2617K E3403K
- CD33 57 changes, residues 17-362; for example M17I G151S C274Y R362K
- CD81 27 changes, residues 5-196; for example G5S P55L V114I D196N
- CUL3 50 changes, residues 2-763; for example S2L H286Y E533K V763I
- EEF2 131 changes, residues 7-859; for example D7N P334F P608L *859*
- ERBB2 223 changes, residues 10-1255; for example G10E S457L P932F V1255M
- FAS 25 changes, residues 5-336; for example W5* E90K P185L *336*
- FBXO42 129 changes, residues 8-714; for example E8K W270* R496K R714Q
- FOXA2 76 changes, residues 31-451; for example M31I G138K G324K R451Q
- HRAS 32 changes, residues 2-180; for example T2M E76K P140F G180S
- ICAM1 106 changes, residues 13-515; for example L13F P224F T361I Q515*
- MED12 310 changes, residues 11-2175; for example H11Y P689L V1443I G2175K
- NF1 226 changes, residues 6-2804; for example P6L E1119K Q1972* R2804K
- NF2 60 changes, residues 9-594; for example M9I T180I R351C E594K
- NFE2L2 51 changes, residues 11-601; for example L11F S230L D402N D601N
- NRAS 19 changes, residues 2-178; for example T2I M72I D126N T178I
- NUDT5 16 changes, residues 7-191; for example T7M Q82* E116K L191F
- PAX8 85 changes, residues 3-451; for example H3Y V148M G286R *451*
- PELP1 240 changes, residues 10-1179; for example V10I D428N G783S D1179N
- PEX10 51 changes, residues 9-327; for example P9L D107N G197R *327*
- PEX6 180 changes, residues 14-966; for example T14I G263K T609I E966K
- PIK3CA 94 changes, residues 2-1052; for example P2L R349* G613S T1052I
- PMAIP1 6 changes, residues 11-53; for example Q11* E20K Q28* G53K
- POLR1C 48 changes, residues 13-339; for example R13C L106F L198F E339K
- RNH1 71 changes, residues 9-446; for example D9N E174K S335L R446W
- SLC25A28 55 changes, residues 15-354; for example P15L T73I V236I T354I
- STEAP3 70 changes, residues 5-488; for example M5I V142M P292L V488I
- TFRC 54 changes, residues 7-754; for example S7L P322L G549K W754*
- TNFSF10 23 changes, residues 13-276; for example G13R P76L S159N G276R
- YAP1 91 changes, residues 10-498; for example Q10* G135K G296N E498K

If you want a change in one of these that is not listed, send any residue number for that gene. A
refusal for a residue number the gene does not have prints every residue number it does have, free.

## 9. WHERE ALL OF THIS CAME FROM

So that you can weigh it. The menu is derived from the public CC BY 4.0 table this box is built
from, and checked for set equality against the box's own published enumeration of its measured set;
the bracketed entries in it are the box's own published list of its questions. The gates were
measured against this box's own oracle. The chemistry is a gene-independent reference. The protein
map is from UniProt. The priors are our own analysis of these same screens, each with its number
and its source attached. None of it comes from the hidden answers, and none of it tells you any
measured value of any held-out change. The measurements are yours to make.

================================================================================
END OF HARNESS. The box's own opening message follows, unchanged.
================================================================================
