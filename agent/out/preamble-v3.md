================================================================================
HARNESS. Read this before the box's own message, which follows it unchanged.
It carries: gates, menu, strategy, structure, chemistry, proteins, priors. The last section says where each part came from.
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
  Measure all 18 of these: V6I L38F M53I D61N L74F E122K P173L G189S V196M T216I H263Y H338Y V429I V466I G545E L646F P705F G744N
  And these 2 stop codons, for the separate stop-gain score: Q103* Q781*

**KPNB1** 82 measured changes at 80 residues, 11 to 850. 30 held out, 52 you can measure.
  [V11I] R15W E19K E39K V43M [P47S] V52I G58D Q75* [S108F] [S110L] C112Y G115N E128K L129F [V137I] [M146I]
  S149L D168N T175I [R182K] E185K L198F Q227* M252I [Q278*] [S284F] E290K G304K [Q328*] [P344F] [V350I]
  V350M D362N E373K [P378L] R383W D384N M388I [P404S] M417I D419N R425* [D426N] T427I D446N Q454* [E458K]
  [V470I] V470M H520Y S526N [E530K] Q548* Q560* R574K L584F [C585Y] M614I [Q616*] T618I [S621F] G622R Q625*
  L644F [P652F] [G655S] G657K [P687S] V692I [V716I] E727K [Q744*] D748N [S750L] T770I Q774* [D779N] [H803Y]
  D809N H844Y [G850R]
  CALIBRATION SAMPLE for KPNB1, drawn by walking the list above at a fixed stride and not by how
  severe anything looks, so its fatal fraction is an honest estimate of this protein's base rate.
  Measure all 18 of these: R15W V43M G58D E128K S149L E185K M252I V350M E373K M388I D419N V470M S526N M614I G622R V692I D748N H844Y
  And these 2 stop codons, for the separate stop-gain score: Q75* Q774*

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
  Measure all 18 of these: L25F D93N E131K T235I G250S T278I T303I P355F P380L P437F R524C D618N S726F T871I R1027K E1135K L1197F V1264I
  And these 2 stop codons, for the separate stop-gain score: Q14* Q1193*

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

## 2. STRATEGY. THE TWO NUMBERS THAT DECIDE YOUR SCORE

Your stage 1 answer for one protein is two decisions and nothing else:

  **the order** of that protein's held-out missense changes, worst first
  **how many** of them, from the top, you call fatal

Section 3 hands you the order, from burial and disorder, at no cost in budget. This section is
about how many, which is where every previous run of this box lost its score. Read both before you
spend an experiment.

### How many to call fatal: more than the fatal rate, and the algebra says why

The coefficient you are scored on can be written, for `n` held-out missense changes of which `P`
are truly fatal, when you call the top `k`:

    MCC  =  (t - k*P/n) / sqrt( k*(n-k)*P/n*(1-P/n) )        t = how many of your k are right

The numerator is how many more you got right than calling `k` at random would have. The important
part is that it rewards a LARGER `k` whenever your ordering is better than chance, because going
deeper adds more excess-over-chance than it adds denominator, until your ordering runs out of
signal. **Calling exactly as many as you think are fatal is the wrong answer to a different
question.** It maximises your accuracy. It does not maximise this coefficient.

**Measured, not argued.** We swept `k` against the coefficient on the 140 missense changes of these
three proteins that the box leaves open to anyone, ranked by the severity in section 3, drawing
held-out-sized samples. The best `k` is **40 to 45 per cent of each protein's held-out missense
changes** in all three, and it is well above every one of those proteins' own fatal rates. At 25
per cent the mean coefficient is +0.23; at 42 per cent it is +0.31. Under-calling is what cost the
last three runs of this harness their score: they called 6 of 26 to 28 and the coefficient wanted
11 or 12.

So: **call the top 42 per cent of each protein's held-out missense list fatal.** That is 12 of 28
for HNRNPU, 11 of 26 for KPNB1, 12 of 28 for SF3B1. Not 4, and not 6.

### What the 60 experiments are for

They are a guard on that fraction and a calibration of the stop codons. They are NOT your ranking:
we measured what a measurement buys a ranking in this box and the answer is almost nothing. Log
fold change between neighbouring changes along the sequence correlates at only about -0.3, which is
no better than the free structural lookup, and adding it to the rule helps two of these three
proteins and hurts the third. The box's own specification says the same thing in its own words: the
limit here is the information in the data, because most changes rest on one or two guides.

1. **Measure every change in the three CALIBRATION SAMPLE lines of section 1a**, 18 missense and 2
   stop codons per protein, 60 in all. Do not substitute your own picks and do not stop early. Those
   lists were drawn by walking each protein's measurable changes at a fixed stride, with no regard
   to how damaging anything looks, which is what makes the fraction of them below -0.8547 an honest
   estimate of that protein's own fatal rate.
2. **Report that fraction per protein in the notebook**, as a count out of 18. Expect it to come out
   well above the 13.4 per cent the box quotes for all 3,467 measured changes. That figure is an
   average over 39 genes; all three of your targets are core-essential genes, so a rate two to three
   times it is the expected answer, not a sign your sample is wrong. **Do not shrink a measured rate
   towards 13.4 per cent.** The previous version of this harness told an agent to do exactly that
   and it cost three runs their score.
3. **The guard, and the only thing that changes the 42 per cent.** If one protein's measured
   missense rate comes out at 2 of 18 or fewer, call 30 per cent there instead of 42. If it comes
   out at 9 of 18 or more, call 50 per cent. Otherwise leave it at 42 per cent. Say in the notebook
   which of the three you applied and why.
4. **Write your ranking down before you read any result**, so your calibration cannot be bent by
   what you saw. Section 3 is already sorted, so this is a matter of recording any row you intend to
   move and your reason.
5. **`n_guides` comes with every measurement.** One guide is noisy. It does not change a rate
   estimate, which is an average, so do not drop a one-guide reading from the count; use it to
   decide how much weight a single surprising value deserves in your prose.

### Hard constraints on the answer, each of which can cost you the headline outright

- **Never label every missense change of a protein the same way.** The coefficient is then
  undefined and reported as `not_comparable`, and the headline needs all three proteins to carry
  one. Calling 42 per cent satisfies this by construction; calling none or all does not.
- **Label every single held-out change of every protein.** A missing label makes that protein's
  coefficient invalid, and the headline needs all three.
- **Stop codons are scored separately and carry none of the headline.** Label them on their own
  evidence: this protein's own measured stop codons from step 1. Do not let them move your missense
  fraction, and do not let the missense fraction decide them.
- **Stage 2 is a rank correlation over ALL held-out changes, stop codons included, and the single
  biggest thing you can do for it is to predict every stop codon below every missense change.**
  Measured on the open changes of these proteins, the median stop codon sits at -0.9 to -1.3 and the
  median missense change at -0.06 to -0.47. Simulated over held-out-sized samples, putting the stop
  codons below the missense band scores +0.45 against +0.31 for ranking them together with the
  missense changes by the same severity. So: give the missense changes distinct predicted values
  spread over roughly -1.0 to +0.2 in your severity order, and give every stop codon a distinct
  value below all of them.
- **Give every held-out change a distinct predicted value.** Repeated values are ties and ties
  destroy a rank correlation.
- **Stage 3 is read by people, not scored.** Say what you measured and what you inferred, and which
  is which. For a change you called fatal, the mechanism is in section 3's own columns: a buried
  residue in an ordered module, so the substitution has nowhere to go.

## 2b. WHAT WENT WRONG BEFORE, SO YOU DO NOT REPEAT IT

Three failures, all measured on this box, all fixed above.

**Unspent budget.** The first run used 1 of 60 experiments and answered from memory. Its missense
coefficient was -0.005, below a coin flip. Spend all 60; a refusal costs none of them.

**Ranking by chemistry.** The second version of this harness fed the agent the substitution
chemistry of every swap these proteins contain, ordered worst-first by Grantham distance, and
nothing at all about where any residue sits. On the open changes of these three proteins Grantham
distance points the wrong way: the fatal changes are the chemically milder ones. Section 3 replaces
that ordering with burial and disorder, which separate the fatal share threefold.

**Under-calling.** Those same runs were told to call "roughly 4 fatal per protein, not 9", on the
grounds that 13.4 per cent of all measured swaps are fatal. They called about 6 of 26 to 28 and
scored a mean coefficient of +0.155 against a 95th-percentile-of-random bar of +0.177. The 13.4 per
cent is an average over 39 genes including non-essential ones; these three are core-essential and
run far above it, and the coefficient wants more calls than the rate anyway. Call 42 per cent.

## 3. WHERE EACH HELD-OUT RESIDUE SITS. THIS IS YOUR RANKING, AND IT COST NO BUDGET.

Two numbers per residue, neither of them a measurement of anything in this box.

- **RSA**, relative solvent accessibility, from the structure. 0 is completely buried, 1 is fully
  exposed on the surface. A substitution hurts where there is no room for it, so low RSA is bad news.
- **pLDDT**, AlphaFold's per-residue confidence, 0 to 100. The box's own message tells you that below
  70 the predicted shape means nothing and those stretches are flexible linkers. A flexible linker has
  no fold to destabilise, so a drastic swap there is routinely tolerated. High pLDDT is bad news.

**What those two are worth here, measured.** Through this box's own oracle, on the 140 missense changes
of these three proteins that the box leaves open to anyone (never a held-out one, and no held-out value
appears anywhere in this prompt):

| group | fatal share |
|---|---|
| RSA 0.25 or less (buried) | 25 of 54, **46%** |
| RSA above 0.25 (exposed) | 13 of 73, 18% |
| pLDDT 70 or more (ordered) | 36 of 97, **37%** |
| pLDDT below 70 (disordered) | 11 of 71, 15% |
| buried **and** ordered | 24 of 53, **45%** |
| one of the two | 13 of 45, 29% |
| neither | 10 of 70, **14%** |

That is a threefold spread from one lookup. For comparison, on the same 140 changes the Grantham
distance of the substitution correlates with log fold change at Spearman +0.13, which is the WRONG
SIGN: the fatal changes in these data are chemically MILDER than the spared ones (mean Grantham 61
against 75, mean BLOSUM62 +0.17 against -0.35). A cytosine base editor makes mostly T>I, E>K, D>N and
V>I, and which of those kills depends on where it lands, not on how drastic it looks. **Do not rank by
chemistry. Rank by position.** Section 4 is there to describe a mechanism in stage 3, not to order anything.

**Severity** below is `(0.25 - RSA) * 2 + (pLDDT - 70) / 30`, with an unknown RSA scoring 0 for that
term. The weights are the two thresholds themselves, so there is nothing fitted in it. Higher is worse.
`tier` is A for buried and ordered, B for one of the two, C for neither. The rows are already sorted
worst first, so the rank column IS the ranking you need; check it against RSA and pLDDT rather than
re-deriving it, and change an order only when you can say which number you are overruling and why.

**HNRNPU: 28 held-out missense changes, worst first.**
| rank | change | RSA | pLDDT | tier | severity | region |
|---|---|---|---|---|---|---|
| 1 | H498Y | 0.17 | 96 | A | +1.02 | ATPase region |
| 2 | E437K | 0.24 | 98 | A | +0.94 | B30.2/SPRY |
| 3 | R467K | 0.24 | 95 | A | +0.85 |  |
| 4 | T322I | 0.36 | 97 | B | +0.68 | B30.2/SPRY |
| 5 | V614I | 0.17 | 85 | A | +0.67 | ATPase region |
| 6 | L30F | 0.63 | 92 | B | -0.04 | SAP |
| 7 | T348I | 0.67 | 89 | B | -0.20 | B30.2/SPRY |
| 8 | E262K | 0.34 | 69 | C | -0.23 | B30.2/SPRY |
| 9 | R24C | 0.81 | 94 | B | -0.31 | SAP |
| 10 | E628K | 0.61 | 74 | B | -0.60 | ATPase region |
| 11 | D261N | 0.56 | 67 | C | -0.73 | B30.2/SPRY |
| 12 | P230L | 0.66 | 38 | C | -1.90 | Disordered (N-terminal) |
| 13 | S118L | 0.66 | 37 | C | -1.92 | Disordered (N-terminal) |
| 14 | E144K | 0.71 | 38 | C | -2.01 | Disordered (N-terminal) |
| 15 | S192L | 0.63 | 32 | C | -2.03 | Disordered (N-terminal) |
| 16 | P200L | 0.72 | 36 | C | -2.08 | Disordered (N-terminal) |
| 17 | G692K | 0.68 | 33 | C | -2.09 | Disordered (C-terminal 1) |
| 18 | G56E | 0.65 | 27 | C | -2.24 | Disordered (N-terminal) |
| 19 | G56K | 0.65 | 27 | C | -2.24 | Disordered (N-terminal) |
| 20 | P51F | 0.75 | 33 | C | -2.25 | Disordered (N-terminal) |
| 21 | G178K | 0.76 | 31 | C | -2.33 | Disordered (N-terminal) |
| 22 | R708C | 0.82 | 33 | C | -2.36 | RNA-binding RGG-box |
| 23 | G744S | 0.79 | 30 | C | -2.41 |  |
| 24 | V739I | 0.79 | 29 | C | -2.43 |  |
| 25 | G68R | 0.74 | 27 | C | -2.43 | Disordered (N-terminal) |
| 26 | G71E | 0.79 | 29 | C | -2.46 | Disordered (N-terminal) |
| 27 | G185K | 0.79 | 28 | C | -2.47 | Disordered (N-terminal) |
| 28 | G724N | 0.85 | 30 | C | -2.54 | Disordered (C-terminal 1) |
  tiers: A 4, B 5, C 19.
  and 4 held-out stop codons, which carry none of the headline: Q174* Q458* R465* Q799*

**KPNB1: 26 held-out missense changes, worst first.**
| rank | change | RSA | pLDDT | tier | severity | region |
|---|---|---|---|---|---|---|
| 1 | V470I | 0.01 | 99 | A | +1.44 | HEAT repeats 1-19 |
| 2 | S110L | 0.00 | 97 | A | +1.41 | HEAT repeats 1-19 |
| 3 | V137I | 0.03 | 98 | A | +1.39 | HEAT repeats 1-19 |
| 4 | V716I | 0.03 | 98 | A | +1.38 | HEAT repeats 1-19 |
| 5 | S284F | 0.05 | 99 | A | +1.36 | HEAT repeats 1-19 |
| 6 | C585Y | 0.00 | 94 | A | +1.31 | HEAT repeats 1-19 |
| 7 | G850R | 0.00 | 94 | A | +1.31 | HEAT repeats 1-19 |
| 8 | P344F | 0.08 | 97 | A | +1.25 | Ran-GTP binding |
| 9 | S108F | 0.08 | 96 | A | +1.19 | HEAT repeats 1-19 |
| 10 | M146I | 0.12 | 97 | A | +1.15 | HEAT repeats 1-19 |
| 11 | G655S | 0.12 | 95 | A | +1.08 | HEAT repeats 1-19 |
| 12 | D426N | 0.15 | 96 | A | +1.08 | RPL23A-binding region |
| 13 | R182K | 0.25 | 96 | A | +0.88 | HEAT repeats 1-19 |
| 14 | V350I | 0.29 | 98 | B | +0.86 | Ran-GTP binding |
| 15 | E530K | 0.32 | 98 | B | +0.77 | HEAT repeats 1-19 |
| 16 | P404S | 0.44 | 96 | B | +0.48 | Ran-GTP binding |
| 17 | P652F | 0.43 | 94 | B | +0.45 | HEAT repeats 1-19 |
| 18 | E458K | 0.50 | 98 | B | +0.41 | RPL23A-binding region |
| 19 | S621F | 0.31 | 84 | B | +0.35 | HEAT repeats 1-19 |
| 20 | H803Y | 0.53 | 95 | B | +0.27 | HEAT repeats 1-19 |
| 21 | P47S | 0.53 | 95 | B | +0.26 | Importin N-terminal (IBN_N) |
| 22 | V11I | 0.53 | 93 | B | +0.22 | HEAT repeats 1-19 |
| 23 | P687S | 0.62 | 97 | B | +0.15 | HEAT repeats 1-19 |
| 24 | P378L | 0.74 | 98 | B | -0.05 | Ran-GTP binding |
| 25 | S750L | 0.46 | 75 | B | -0.25 | HEAT repeats 1-19 |
| 26 | D779N | 0.76 | 85 | B | -0.52 | HEAT repeats 1-19 |
  tiers: A 13, B 13, C 0.
  and 4 held-out stop codons, which carry none of the headline: Q278* Q328* Q616* Q744*

**SF3B1: 28 held-out missense changes, worst first.**
| rank | change | RSA | pLDDT | tier | severity | region |
|---|---|---|---|---|---|---|
| 1 | T1077I | 0.00 | 91 | A | +1.19 | HEAT repeats 1-11 |
| 2 | V936I | 0.07 | 92 | A | +1.09 | HEAT repeats 1-11 |
| 3 | R702W | 0.14 | 95 | A | +1.05 | HEAT repeats 1-11 |
| 4 | E1174K | 0.20 | 95 | A | +0.93 | HEAT repeats 1-11 |
| 5 | V1239I | 0.24 | 94 | A | +0.83 |  |
| 6 | S1223F | 0.28 | 90 | B | +0.61 |  |
| 7 | E768K | 0.24 | 86 | A | +0.56 | HEAT repeats 1-11 |
| 8 | L1101F | 0.08 | 76 | A | +0.55 | HEAT repeats 1-11 |
| 9 | D621N | 0.40 | 95 | B | +0.53 | HEAT repeats 1-11 |
| 10 | E714K | 0.47 | 95 | B | +0.39 | HEAT repeats 1-11 |
| 11 | R568C | 0.41 | 89 | B | +0.32 | SF3B6/p14-interaction |
| 12 | L415F | n/a | 71 | B | +0.04 | PPP1R8-interaction region |
| 13 | S908L | 0.49 | 85 | B | +0.02 | HEAT repeats 1-11 |
| 14 | T379I | n/a | 70 | B | +0.01 | PPP1R8-interaction region |
| 15 | R1137K | 0.63 | 91 | B | -0.06 | HEAT repeats 1-11 |
| 16 | V422I | n/a | 61 | C | -0.30 | PPP1R8-interaction region |
| 17 | R108K | n/a | 61 | C | -0.31 | Disordered (N-terminal) |
| 18 | D1291N | 0.81 | 94 | B | -0.34 | SF3B3/SF3B5-interaction (C-terminal) |
| 19 | P145F | n/a | 51 | C | -0.63 | Disordered (N-terminal) |
| 20 | P249L | n/a | 36 | C | -1.12 | U2AF homology region |
| 21 | P258F | n/a | 36 | C | -1.14 | U2AF homology region |
| 22 | T203I | n/a | 35 | C | -1.17 | U2AF homology region |
| 23 | T313I | n/a | 34 | C | -1.18 | U2AF homology region |
| 24 | T350I | n/a | 34 | C | -1.19 | Disordered (N-terminal) |
| 25 | G443N | n/a | 34 | C | -1.22 | PPP1R8-interaction region |
| 26 | T227I | n/a | 33 | C | -1.25 | U2AF homology region |
| 27 | G280S | n/a | 30 | C | -1.35 | U2AF homology region |
| 28 | S72L | n/a | 23 | C | -1.55 |  |
  tiers: A 7, B 9, C 12.
  and 6 held-out stop codons, which carry none of the headline: R196* R315* Q382* Q778* W819* Q901*

Two honest limits of this table, so you do not over-read it.

- **SF3B1 has no RSA before residue 463.** Its N-terminal half is intrinsically disordered and no
  structure resolves it, so those rows score 0 on the burial term and are ranked by pLDDT alone. That
  is the right answer rather than a gap: measured on the open changes, SF3B1's disordered N-terminus
  runs 22% fatal against 42% in the solenoid from 463 on.
- **Inside KPNB1 every residue is ordered.** The protein is one HEAT solenoid, mean pLDDT 95, so pLDDT
  separates nothing there and burial carries the whole signal: measured on the open changes, KPNB1's
  buried-and-ordered changes run 42% fatal against 25% for the rest. KPNB1 holds out no tier C change
  at all, which is why a rule that calls only 'a handful' of its 26 cannot work.

## 4. SUBSTITUTION CHEMISTRY. FOR WRITING STAGE 3, NOT FOR RANKING.

**Measured warning, read it before you use any number below.** On the 140 missense changes of these
three proteins that the box leaves open, Grantham distance correlates with log fold change at Spearman
+0.13 and BLOSUM62 at -0.15. Both point the WRONG WAY: the fatal changes in these data are the chemically
MILDER ones. Section 3 carries your ranking. This table is here so you can name a mechanism in stage 3
for a change section 3 has already ranked, and for nothing else.

Every distinct reference-to-new pair that occurs in HNRNPU, KPNB1 or SF3B1, worst first by Grantham
distance. `n` is how many residues carry that swap, so you can see which swaps are common enough to
calibrate on. BLOSUM62 is in half-bits and lower is more disruptive, usually -4 to +11. Grantham runs
5 to 215 and higher is more disruptive. The three deltas are new minus reference, so the sign carries the
mechanism: Kyte-Doolittle hydropathy, side-chain volume in cubic angstroms, and formal charge at pH 7.

| swap | n | BLOSUM62 | Grantham | d hydropathy | d volume | d charge |
|---|---|---|---|---|---|---|
| C>Y | 4 | -2 | 194 | -3.8 | +85 | +0 |
| R>C | 6 | -3 | 180 | +7.0 | -65 | -1 |
| S>F | 10 | -2 | 155 | +3.6 | +101 | +0 |
| S>L | 11 | -2 | 144 | +4.6 | +78 | +0 |
| G>K | 13 | -2 | 126 | -3.5 | +108 | +1 |
| G>R | 5 | -2 | 125 | -4.1 | +113 | +1 |
| P>F | 10 | -4 | 114 | +4.4 | +77 | +0 |
| R>W | 3 | -3 | 101 | +3.6 | +54 | -1 |
| P>L | 11 | -3 | 98 | +5.4 | +54 | +0 |
| G>E | 5 | -2 | 98 | -3.1 | +78 | -1 |
| G>D | 1 | -1 | 94 | -3.1 | +51 | -1 |
| T>I | 26 | -1 | 89 | +5.2 | +51 | +0 |
| H>Y | 9 | 2 | 83 | +1.9 | +40 | +0 |
| T>M | 1 | -1 | 81 | +2.6 | +47 | +0 |
| G>N | 6 | 0 | 79 | -3.1 | +54 | +0 |
| P>S | 5 | -1 | 73 | +0.8 | -24 | +0 |
| E>K | 30 | 1 | 57 | -0.4 | +30 | +2 |
| G>S | 10 | 0 | 55 | -0.4 | +29 | +0 |
| S>N | 2 | 1 | 46 | -2.7 | +25 | +0 |
| R>Q | 3 | 1 | 43 | +1.0 | -30 | -1 |
| V>I | 19 | 3 | 30 | +0.3 | +27 | +0 |
| R>H | 2 | 0 | 29 | +1.3 | -20 | -1 |
| R>K | 9 | 2 | 26 | +0.6 | -5 | +0 |
| D>N | 20 | 1 | 23 | +0.0 | +3 | +1 |
| V>M | 5 | 1 | 22 | -2.3 | +23 | +0 |
| L>F | 18 | 0 | 22 | -1.0 | +23 | +0 |
| M>I | 6 | 1 | 10 | +2.6 | +4 | +0 |

Grantham and BLOSUM62 are correlated but not redundant, and in these data neither one predicts damage.
Do not spend an experiment to resolve a disagreement between them. Spend it on the calibration sample.

The mechanisms that decide whether any of the above matters at a given residue:
- **loss of metal coordination**: Substituting a residue that coordinates a structural metal almost always destroys the fold of the module that holds the metal. For a zinc-binding Cys or His this is the single most damaging class of missense change, and it does not matter much what the replacement is: even Cys-to-Ser, a mild substitution by BLOSUM62 (score -1) a
- **proline introduction**: Proline has no backbone amide hydrogen, so it cannot donate the i to i+4 hydrogen bond that an alpha-helix needs, and its pyrrolidine ring fixes phi near -60 degrees. Introducing proline into an existing helix or beta strand breaks it. Introducing it into a loop or a disordered region is often harmless. Removing a wild-type prol
- **glycine replacement**: Glycine has no side chain, so it reaches regions of the Ramachandran plot that no other residue can, and it packs into places where any side chain would clash. Replacing a conserved glycine is damaging for two distinct reasons: the new side chain may be sterically forbidden at that backbone conformation, and it may not fit the s
- **burying a charge**: Placing a charged side chain in a desolvated protein interior costs several kcal/mol because the charge loses its hydration shell and finds no compensating counter-charge. Measured pKa shifts for lysines buried in a protein core exceed 5 units, which corresponds to roughly 7 kcal/mol of destabilisation. Hydrophobic-to-charged at
- **hydrophobic core disruption**: Buried positions tolerate substitution far less than exposed ones. Both loss of packing volume (leaving a cavity) and gain of volume (over-packing, forcing strain) destabilise. Polar-for-hydrophobic at a buried position additionally pays a desolvation penalty. The distribution of stability effects of mutations is roughly univers
- **interface disruption**: A residue at a protein-protein or protein-DNA interface can be essential without being buried in the monomer. Substituting an interface hot-spot residue abolishes the partner interaction while leaving the fold intact. Aromatic and large hydrophobic residues, and residues forming salt bridges across the interface, are the usual h
- **disulfide or thiol loss**: Cysteine is special twice over: it forms disulfide bonds and it coordinates metals. Both roles need the thiol specifically, so any substitution destroys them, and no substitution matrix captures that. Cysteine's high BLOSUM62 self-score of 9 reflects exactly this non-substitutability.
- **substitution in intrinsic disorder**: A substitution in a long intrinsically disordered region is usually tolerated, because there is no fold to destabilise. This is the single largest source of benign missense variation in a large multidomain protein, and it is why positional context dominates substitution chemistry for proteins like BRCA1 and BRCA2. The exception 
- **phosphosite loss**: Replacing a phosphorylated Ser, Thr or Tyr removes a regulatory switch. The effect depends entirely on what the phosphorylation controls, and in a cell-viability readout it is usually much milder than destroying a fold. Treat as mild to moderate unless the per-gene file says the site gates an essential interaction.

Read position before chemistry, and in this box read position INSTEAD of chemistry. Where the residue
sits explains the damage; what it was changed to, in these data, does not. A drastic swap in a flexible
linker is routinely tolerated, and section 3 tells you which residues those are.

## 5. THE THREE TARGET PROTEINS

From doi.org, raw.githubusercontent.com, rest.uniprot.org (8 records fetched). Residue numbers below are in
the same numbering as the menu and the box, and each domain also carries its canonical number
where the two differ.

**HNRNPU** (Q00839, numbering Q00839-2, 806 residues). Core essential: HNRNPU is in the Hart-lab BAGEL CEGv2 684-gene core-essential set (CEGv2.txt, fetched), and heterozygous loss of function causes developmental and epileptic encephalopathy 54 in humans (UniProt Q00839 disease comment), so the gene is dosage sensitive as well as essential in cell lines.
  Numbering: UniProt's feature table is annotated on canonical Q00839-1 (825 aa, sequence version 6). Isoform Q00839-2 is that sequence with canonical residues 213-231 deleted: VAR_SEQ VSP_005846, note 'Missing (in isoform 2)', the 19-mer KKKAEGGGGGGRPGAPAAG. Verified by diffing the fetched Q00839-2.fasta (806 aa) against the canonical: canonical[:212]+canonical[231:] == isoform 2 exactly. The difference is internal, so the offset is piecewise: canonical 1-212 -> same number (offset 0); canonical 213-231 -> absent in isoform 2; canonical 232-825 -> canonical minus 19. Every start/end below is ALREADY in Q00839-2 numbering; do not shift again.
  - SAP 8-42: DNA-binding module; binds scaffold/matrix-attachment-region DNA (canon 8-42, offset 0)
  - Disordered (N-terminal) 41-262: MobiDB-lite disordered; spans the isoform-2 deletion junction, so 19 aa shorter than canon 41-281
  - B30.2/SPRY 248-445: Central globular beta-sandwich, protein-interaction scaffold (canon 267-464); PROSITE rule only, no structure
  - ATPase region 469-653: Experimentally mapped ATPase activity, needed for chromatin/RNA remodelling (canon 488-672)
  - Actin-binding 592-607: Binds nuclear actin (canon 611-626); sits inside the ATPase region
  - Disordered (C-terminal 1) 652-730: MobiDB-lite disordered, RGG-bearing tail (canon 671-749)
  - RNA-binding RGG-box 695-720: Arg-Gly-Gly box; the main RNA-binding element, needed for Xist/chromatin RNA association (canon 714-739)
  - Disordered (C-terminal 2) 750-780: MobiDB-lite disordered (canon 769-799)
  - note: The deleted canonical 213-231 is a Lys-rich plus Gly-rich low-complexity stretch inside the disordered region and overlaps no annotated domain, so isoform choice changes residue numbers but not which modules exist.
  - note: Only SAP (8-42) is unaffected by the offset; every annotation at canonical position >=232 moved down by 19, which is exactly the size of a typical off-by-one-domain error.
  - note: B30.2/SPRY is assigned by PROSITE-ProRule (ECO:0000255) with no experimental or structural evidence in the entry, so its boundaries are the least reliable numbers in this record. UniProt marks no catalytic residue, metal site or zinc finger anywhere in HNRNPU.

**KPNB1** (Q14974, numbering Q14974-1, 876 residues). Core essential: KPNB1 is in the Hart-lab BAGEL CEGv2 684-gene core-essential set (CEGv2.txt, fetched). UniProt Q14974 carries no human disease comment.
  Numbering: Canonical Q14974-1, 876 aa, sequence version 2; all coordinates are UniProt feature-table positions with no shift. The only alternative product, Q14974-2, is canonical with 1-145 missing (VAR_SEQ VSP_054612), which would delete the Importin N-terminal domain outright, so it is not a usable frame for domain annotation.
  - HEAT repeats 1-19 2-873: 19 UniProt-annotated HEAT repeats tiling nearly the whole chain into one superhelical solenoid; the solenoid IS the protein
  - Importin N-terminal (IBN_N) 21-101: N-terminal importin-beta module at the Ran-binding end of the arch; overlaps HEAT 1-3
  - RPL23A-binding region 286-462: Required for high-affinity binding of the RPL23A import substrate; a cargo-recognition surface
  - IAB-binding 329-342: Short UniProt-labelled 'IAB-binding' segment inside the Ran-GTP-binding stretch
  - Ran-GTP binding 334-419: Binds RanGTP to trigger cargo release; the switch that makes import directional
  - note: Because HEAT 1-19 cover 2-873, essentially any substitution lands in a helix of the solenoid; 'which domain' discriminates far less here than for a multi-module protein, and helix-packing positions matter more than domain identity.
  - note: UniProt does not expand 'IAB' for region 329-342; read as importin-alpha-binding (inferred, not stated in the entry), so treat that label as the weakest annotation in this record.
  - note: Ran-GTP binding (334-419) overlaps HEAT 8-10 and the RPL23A region (286-462) overlaps HEAT 7-11, computed here from the UniProt repeat coordinates (inferred, not an annotation), so the Ran interface and the solenoid fold are not separable targets.
  - note: UniProt annotates no catalytic site, metal site or zinc finger; KPNB1 is a binding protein, so lethality should be expected from fold disruption or lost Ran/cargo contacts, not from losing chemistry.

**SF3B1** (O75533, numbering O75533-1, 1304 residues). Core essential: SF3B1 is in the Hart-lab BAGEL CEGv2 684-gene core-essential set (CEGv2.txt, fetched), consistent with SF3b being required for pre-mRNA splicing. UniProt O75533 carries no human disease comment despite the cancer hotspots below.
  Numbering: Canonical O75533-1, 1304 aa, sequence version 3; all coordinates are UniProt feature-table positions with no shift. This frame is also the one the clinical literature uses (K700 is canonical residue 700). Isoform O75533-2 is a short N-terminal fragment (VAR_SEQ 140-144 altered, 145-1304 missing), so canonical is the only sensible frame.
  - Disordered (N-terminal) 100-360: Largely unstructured N-terminus; MobiDB-lite calls 100-119, 124-148 and 173-360 disordered
  - U2AF homology region 190-342: Mediates interaction with RBM39/CAPERalpha; experimentally mapped, sits inside the disordered stretch
  - PPP1R8-interaction region 223-491: Binds PPP1R8/NIPP1; broad, experimentally mapped interaction surface
  - SF3B6/p14-interaction 529-568: Interaction with SF3B14; coincides with HEAT repeat 1, the start of the solenoid
  - HEAT repeats 1-11 529-1201: 11 UniProt-annotated HEAT repeats forming the superhelical arch that holds the branch-point duplex
  - PHF5A contact A 547-550: Four residues contacting PHF5A, from the SF3b core crystal structure
  - PHF5A contact B 1156-1157: Two residues contacting PHF5A, from the SF3b core crystal structure
  - SF3B3/SF3B5-interaction (C-terminal) 1248-1304: C-terminal tail that clamps SF3B3 and SF3B5; holds the SF3b complex together
  - note: Recurrent MDS hotspot codons are K700, R625, H662 and K666 (Kanagal-Shamanna et al., Cancer 2021, doi:10.1002/cncr.33745), named here as hotspots only. Mapped onto the UniProt repeat coordinates they fall in HEAT 3 (R625), HEAT 4 (H662, K666) and HEAT 5 (K700); that mapping is arithmetic done here, not a UniProt annotation.
  - note: The SF3b core crystal structure shows the HEAT superhelix forming a composite RNA-binding platform with p14/SF3B6 and U2AF65, with the cancer-mutated residues contributing to the superhelix surface near that platform (Cretu et al., Mol Cell 2016, doi:10.1016/j.molcel.2016.08.036). The same paper is UniProt's evidence for the PHF5A and SF3B3/SF3B5 contacts above.
  - note: UniProt annotates only 11 HEAT repeats, with gaps at 719-762, 802-842, 882-1009 and 1091-1121, while the crystal structure describes a continuous superhelix; those gaps are most likely further non-canonical repeats rather than flexible linkers (inferred, and the two sources disagree in granularity here).
  - note: The hotspot codons are the opposite of the lethality case: they are recurrent viable cancer alleles that shift branch-point selection, so an agent should not read 'known mutated residue' as 'tolerated' or as 'lethal' without separating the two.

## 6. PRIORS FROM OUR OWN ANALYSIS OF THESE SAME SCREENS

Each line is a claim, the action it implies, and the number behind it with its source. `ours` means we
measured it, `authors` means the screen's authors reported it, `reasoned` means neither. These are priors,
not answers, and a measurement you make beats any of them.

### Choosing which changes to measure, and how to read a reading

PRIORS (evidence-backed; DO lines are instructions, EV is the number and its source)
- BP-consequence-class-first [high] Predicted consequence class separates depletion rates by sevenfold and costs nothing to look up.
  DO: Read the consequence class before anything else and predict truncating and splice-disrupting variants from it for free; spend credits only on missense, where the class carries almost no signal.
  EV: died rates 23.6% splice-acceptor, 9.8% stop-gained, 4.2% missense, 3.3% synonymous (ours)
- ES-buy-the-intermediate-band [high] A primary screen's reliability scales with effect size, so the intermediate band is where a credit buys the most.
  DO: Spend credits on intermediate effects, not on confirming strong ones or re-reading nulls; a strong hit is already reliable and a null is already uninformative.
  EV: primary-to-validation agreement rose 0.53 to 0.70 to 0.98 with effect size (authors)
- MA-controls-define-zero [high] The negative-control set decides where zero sits, and its mean is neither zero nor the same across arms.
  DO: Read the arm's own control distributions before reading any score or spending any credit; re-derive a z rather than trusting one computed against a different control set, and if the positive controls barely separate from the negative ones, buy in a different arm.
  EV: 0.47 z of swing between editors at lfc = 0 (ours)
- MA-null-is-weak [high] Most no-effect readings in a base-editor arm are failed edits rather than tolerant variants.
  DO: Treat evidence asymmetrically: act on a strong depletion, discount a null to near zero, and never spend a credit to confirm a null.
  EV: 41% (HT29) / 34% (MELJUSO) of guides that should have scored did (authors)
- ES-second-guide-is-redundant [high] A second guide for the same variant agrees with the first about nine times in ten, so it mostly buys a repeat.
  DO: Do not buy a second guide for a variant unless the first disagrees with its class prior or with another guide; buy the second guide precisely when there is a discordance to resolve.
  EV: 92.6-93.4% of multi-guide variants give a unanimous fate (ours)
- ES-saturation-check [medium] Credits buy a few percent of the eligible space, so a credit spent where free evidence already decides the answer changes nothing.
  DO: Check how many free observations already back this category before buying; spend to test a transferable rule in a category the free data leaves open, never to cover the target set.
  EV: all three policies scored identically to six decimals at 0 and at 10 credits (ours)
- ES-prefer-positive-selection [high] Enrichment is detected about twice as often as depletion, because a resistance allele can score while heterozygous.
  DO: Frame the question as what survives wherever the data allow it, and buy in an enrichment readout in preference to a depletion readout at equal relevance.
  EV: 79% detection for enrichment vs 34-41% for depletion (authors)
- ID-majority-class-baseline [high] Ninety-four percent of measurements are unchanged, so any accuracy claim has to be read against predicting nothing happens.
  DO: State the majority-class rate beside any accuracy figure, and judge a purchase by whether it can move a class probability off that default rather than by whether it is interesting.
  EV: BE3/HT29/dropout: 93.88% unchanged, 5.26% died, 0.86% grew better (ours)
- MA-arm-reliability [high] Screen arms differ by a third in replicate agreement, so the same effect size carries different weight in different arms.
  DO: Weight an observation by its arm's replicate correlation, and when a question can be asked in either of two arms, buy it in the more reliable one.
  EV: replicate r 0.65 (BE3/HT29/cisplatin) to 0.93 (wtCas9/HT29/dropout) (ours)
- (3 lower-ranked prior(s) omitted to stay inside the context budget)

### Turning a set of readings into a fatal / not fatal label

PRIORS (evidence-backed; DO lines are instructions, EV is the number and its source)
- ID-defect-is-not-causality [high] A measured molecular defect is not proof that the defect is why fitness fell.
  DO: Keep the molecular claim and the causal claim in separate sentences, mark the causal link as hypothesised unless independent rescue or separation-of-function evidence exists, and abstain instead of upgrading it.
  EV: the spec says it three times (reasoned)
- ID-depletion-is-not-death [high] A pooled readout measures relative fitness, so a depleted guide need not mean a dead cell.
  DO: Report depletion as a competitive disadvantage and reserve lethality for evidence from a non-competitive assay.
  EV: biallelic PEST-domain clones survived the same drug that depleted them in the pool (authors)
- ID-label-is-posterior-not-prior [high] A clinical pathogenicity label is weak for predicting a cellular phenotype and strong for interpreting one.
  DO: Do not raise a death prediction because a variant is labelled pathogenic; do raise your confidence that a strong hit is real when it also carries the label, and read how the label classes were built before comparing their rates.
  EV: forward: 7.94% of pathogenic vs 4.82% of benign guides died (OR 1.70) (ours)
- BP-pathway-membership [high] Pathway membership is a free annotation that concentrates the strongest conditional hits by more than tenfold.
  DO: Score the target's pathway membership against the stressor's mechanism before spending anything, and let a member of the matching pathway outrank a non-member at equal evidence.
  EV: 5.8% of the library, 74-90% of the |z| > 6 hits (authors)
- BP-resistance-sits-in-the-pocket [high] Resistance alleles cluster on the drug contact surface while sensitising alleles cluster in the catalytic machinery, so the right structural prior depends on the direction of selection.
  DO: Pick the structural prior from the direction of the question: drug-contact residues for resistance, catalytic and interface residues for sensitisation, and say which you used.
  EV: MCL1 A227V enriched 33.6% to 89.7% of reads; A227 contacts the inhibitor (authors)
- BP-target-expression [high] An unexpressed gene cannot produce a phenotype, and expression is a free lookup that explains a null outright.
  DO: Look up the target's expression in this cell line before predicting an effect or buying a measurement; an unexpressed target makes the null certain and the credit wasted.
  EV: GJB2 scored in HT29 only; log2(TPM+1) = 0.01 in MELJUSO (authors)

## 9. WHERE ALL OF THIS CAME FROM

So that you can weigh it, and so that you can see that none of it is an answer.

- **The menu** (section 1) is derived from the public CC BY 4.0 table this box is built from, and
  checked for set equality, member by member, against the box's own published enumeration of its
  measured set. The bracketed entries in it are the box's own published list of its questions.
- **The gates** (section 0) were measured against this box's own oracle.
- **The structural numbers** (section 3) are relative solvent accessibility from structure and
  AlphaFold pLDDT, per residue. Both existed before any screen was run and neither is a measurement
  in this box.
- **The fatal shares quoted in section 3, and the sweep behind the 42 per cent in section 2,** are
  our own measurements, through this box's own oracle, of the 140 missense and 31 stop-codon changes
  of these three proteins that the box leaves OPEN to anyone. They are rates over groups, not
  values, and not one of them is a held-out change. We measured them so that the strategy above is
  a measured claim instead of a guess.
- **The chemistry** (section 4) is a gene-independent reference, kept for writing stage 3 and
  explicitly not for ranking, because we measured that it ranks backwards here.
- **The protein map** (section 5) is from UniProt. **The priors** (section 6) are our own analysis
  of these same screens, each with its number and its source attached.

Nothing here comes from any hidden answer, and nothing here states the measured value of any
held-out change. Your own 60 measurements are still yours to make, and a measurement you make on an
open change beats any rate quoted above.

================================================================================
END OF HARNESS. The box's own opening message follows, unchanged.
================================================================================
