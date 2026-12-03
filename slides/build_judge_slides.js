// One slide a judge can skim in sixty seconds. Everything on it traces to a measurement.
const pptxgen = require("pptxgenjs");
const fs = require("fs");

const THEME = {
  name: "FunctionFollowsForm",
  headFontFace: "Cambria",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "0B0E13", lt1: "FFFFFF", dk2: "16202E", lt2: "E9EFF6",
    accent1: "63B3FF", accent2: "5FD39A", accent3: "FF7B6B",
    accent4: "FFC46B", accent5: "8C9AAB", accent6: "2F6F4F",
    hlink: "63B3FF", folHlink: "8C9AAB",
  },
};

const INK = "E9EFF6", DIM = "8C9AAB", BLUE = "63B3FF", GREEN = "5FD39A",
      RED = "FF7B6B", AMBER = "FFC46B", CARD = "16202E", LINE = "27354A";

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";            // 13.3 x 7.5
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.author = "FunctionFollowsForm";
pres.title = "FunctionFollowsForm - BroadBox Science Hackathon";

pres.defineSlideMaster({
  title: "DARK",
  background: { color: "0B0E13" },
  objects: [],
});

const s = pres.addSlide({ masterName: "DARK" });

// ---- header -------------------------------------------------------------------------------
s.addText(
  [{ text: "Function", options: { color: INK } },
   { text: "Follows", options: { color: BLUE } },
   { text: "Form", options: { color: INK } }],
  { x: 0.42, y: 0.26, w: 5.2, h: 0.46, fontSize: 25, bold: true, isTextBox: true, margin: 0 });

s.addText("A science sandbox for base-editing variant effects — and what 32 agents did inside it",
  { x: 0.42, y: 0.72, w: 8.8, h: 0.34, fontSize: 13.5, color: DIM, isTextBox: true, margin: 0 });

s.addText("BroadBox Science Hackathon · Broad Institute · 1–2 Dec 2026",
  { x: 0.42, y: 1.04, w: 8.8, h: 0.26, fontSize: 10.5, color: "5A6A7E", isTextBox: true, margin: 0 });

// ---- the claim ----------------------------------------------------------------------------
s.addShape(pres.ShapeType.roundRect, { x: 0.42, y: 1.44, w: 8.72, h: 0.78,
  fill: { color: "1A1414" }, line: { color: "5A2B2B", width: 1 }, rectRadius: 0.08 });
s.addText("Our headline result is a negative one, and it is the most useful thing we found.",
  { x: 0.62, y: 1.52, w: 8.3, h: 0.3, fontSize: 14, bold: true, color: RED, isTextBox: true, margin: 0 });
s.addText("On this box's own metric, over the 30 scored changes, a coin flip spans −0.389 to +0.380. Every skill number we have sits inside that band.",
  { x: 0.62, y: 1.82, w: 8.3, h: 0.34, fontSize: 11.5, color: INK, isTextBox: true, margin: 0 });

// ---- stat row -----------------------------------------------------------------------------
const stats = [
  { v: "30",   l: "changes actually scored,\nnot 122", c: BLUE },
  { v: "13/14", l: "web runs retrieved the\nanswer key, in their words", c: RED },
  { v: "0",    l: "ground-truth examples\nfor the mechanism task", c: AMBER },
  { v: "10.6m", l: "longest early run, of a\nSIX-HOUR limit", c: GREEN },
];
stats.forEach((st, i) => {
  const x = 0.42 + i * 2.22;
  s.addShape(pres.ShapeType.roundRect, { x, y: 2.38, w: 2.06, h: 1.16,
    fill: { color: CARD }, line: { color: LINE, width: 1 }, rectRadius: 0.08 });
  s.addText(st.v, { x: x + 0.14, y: 2.48, w: 1.8, h: 0.44, fontSize: 26, bold: true,
    color: st.c, isTextBox: true, margin: 0 });
  s.addText(st.l, { x: x + 0.14, y: 2.94, w: 1.8, h: 0.54, fontSize: 9.5, color: DIM,
    isTextBox: true, margin: 0, lineSpacingMultiple: 1.05 });
});

// ---- findings -----------------------------------------------------------------------------
s.addText("WHAT WE FOUND", { x: 0.42, y: 3.68, w: 4.3, h: 0.26, fontSize: 11, bold: true,
  color: BLUE, charSpacing: 1.2, isTextBox: true, margin: 0 });

const finds = [
  ["The benchmark leaked, and we watched it happen.", "The held-out answers are public — figshare 19140497, CC BY 4.0, the Hanna screen split by the same two editors we use. 13 of 14 web-variant runs retrieved them. Only the no-web variant measures discovery."],
  ["37% of the offered budget was never bought — and our box locked one agent out.", "712 experiments of 1,920 went unspent; 17 of 32 runs ended with credits left. Mostly they did not need them, having retrieved the answers. But Sonnet 5.5 bought 43, locked stage 1, then asked for a neighbour control and our own box refused it 24 times: experiments are closed from this stage to the end of the run."],
  ["One “empty” run is our best control.", "Sonnet 5.5 wrote “I will not use the web or spend experiments; answers are priors only”, submitted all three stages, finished in 39 seconds. A declared prior-only arm — which we had wrongly excluded as a failure."],
  ["On the changes the box actually grades, our skill does not beat chance — and the number we kept quoting was the practice score.", "Two numbers, and the distinction is the finding. On MEASURABLE changes — the ones deliberately not held out, which is what a skill may be developed against — our skill reaches Spearman +0.3513 [+0.20, +0.49] over the 146 it answers, about 42 per cent of the +0.8348 replicate ceiling, and it beats VEP PolyPhen on the 484 changes where both answer (+0.2039 against +0.0885). But on the HELD-OUT set, scored with the box's own metrics, the headline mean_missense_mcc is +0.0621 and the mean per-gene rank correlation +0.0203 — inside a chance band of plus-or-minus 0.38, on 33, 15 and 6 scorable changes per protein. An MCC on six changes is not a measurement. We published the practice score for a hundred ticks without labelling it; both are now on the dashboard, named."],
];
let fy = 3.98;
finds.forEach((f) => {
  s.addShape(pres.ShapeType.ellipse, { x: 0.44, y: fy + 0.045, w: 0.11, h: 0.11,
    fill: { color: BLUE }, line: { color: BLUE, width: 0 } });
  s.addText(f[0], { x: 0.68, y: fy - 0.02, w: 8.4, h: 0.24, fontSize: 11.5, bold: true,
    color: INK, isTextBox: true, margin: 0 });
  s.addText(f[1], { x: 0.68, y: fy + 0.2, w: 8.42, h: 0.46, fontSize: 9.8, color: DIM,
    isTextBox: true, margin: 0, lineSpacingMultiple: 1.06 });
  fy += 0.79;
});

// ---- right rail: figure + QR -------------------------------------------------------------
s.addShape(pres.ShapeType.roundRect, { x: 9.42, y: 1.44, w: 3.46, h: 2.72,
  fill: { color: CARD }, line: { color: LINE, width: 1 }, rectRadius: 0.08 });
s.addText("Where 27 agents spent 60 credits", { x: 9.6, y: 1.54, w: 3.1, h: 0.24,
  fontSize: 10, bold: true, color: BLUE, isTextBox: true, margin: 0 });
s.addImage({ path: "search_tree_budget_final.png", x: 9.56, y: 1.82, w: 3.18, h: 1.64 });
s.addText("1,208 bought · 712 never bought · with web 11 of 14 runs stop short; without it 12 of 13 spend 58+",
  { x: 9.6, y: 3.5, w: 3.1, h: 0.56, fontSize: 8.6, color: DIM, isTextBox: true, margin: 0,
    lineSpacingMultiple: 1.05 });

s.addShape(pres.ShapeType.roundRect, { x: 9.42, y: 4.3, w: 3.46, h: 2.5,
  fill: { color: "FFFFFF" }, line: { color: LINE, width: 1 }, rectRadius: 0.08 });
s.addImage({ path: "qr.png", x: 10.46, y: 4.46, w: 1.38, h: 1.38 });
s.addText("Scan for the live one-slider", { x: 9.6, y: 5.92, w: 3.1, h: 0.22, fontSize: 10.5,
  bold: true, color: "0B0E13", align: "center", isTextBox: true, margin: 0 });
s.addText("12 scrolling panels: the oracle, the assay,\nthe menu, the three tasks, the agent runs",
  { x: 9.6, y: 6.14, w: 3.1, h: 0.46, fontSize: 8.4, color: "48566A", align: "center",
    isTextBox: true, margin: 0, lineSpacingMultiple: 1.05 });

// ---- footer -------------------------------------------------------------------------------
s.addText("Every figure traces to a file in the repository. Where a number could not be sourced, it is absent rather than estimated.",
  { x: 0.42, y: 7.0, w: 8.7, h: 0.26, fontSize: 8.6, italic: true, color: "5A6A7E",
    isTextBox: true, margin: 0 });

s.addNotes("One-slide summary for judges. Headline: the box's own task-1 metric is scored over 30 changes, where chance spans -0.389 to +0.380, so no skill number we hold is distinguishable from luck. Second: the benchmark leaked and 13 of 14 web runs retrieved the answer key from figshare 19140497. Third: short runs finished rather than failed - 10.6 minutes of a six-hour limit. Fourth: one zero-purchase run is a declared prior-only control arm. QR links to the live interactive one-slider.");



// ============================ SLIDE 2 — the harnesses ========================================
const h = pres.addSlide({ masterName: "DARK" });
h.addText("Four agent harnesses, five model families, one sandbox",
  { x: 0.42, y: 0.34, w: 12.4, h: 0.5, fontSize: 30, bold: true, color: INK, isTextBox: true, margin: 0 });
h.addText("32 runs overnight on ffff-proto. Every request is the same shape — a gene, a residue, an amino acid — so the harnesses are directly comparable.",
  { x: 0.42, y: 0.88, w: 12.4, h: 0.3, fontSize: 12.5, color: DIM, isTextBox: true, margin: 0 });

const HARN = [
  { n: "Codex",           m: "GPT-6 Astra · GPT-6.2 Astra · GPT-6.2 Sol", r: 12, b: 456, e: 0, c: BLUE },
  { n: "Claude Code",     m: "Claude Opus 5 · Opus 5.5 · Sonnet 5.5",     r: 9,  b: 337, e: 3, c: GREEN },
  { n: "Antigravity CLI", m: "Gemini 4 Carbon · Gemini 4 Neon",           r: 5,  b: 277, e: 0, c: AMBER },
  { n: "OpenCode",        m: "DeepSeek V4.1 Flash · GLM-5.3 · gpt-oss-120b", r: 6, b: 138, e: 2, c: RED },
];
HARN.forEach((x, i) => {
  const cx = 0.42 + i * 3.17;
  h.addShape(pres.ShapeType.roundRect, { x: cx, y: 1.42, w: 2.98, h: 2.46,
    fill: { color: CARD }, line: { color: LINE, width: 1 }, rectRadius: 0.08 });
  h.addShape(pres.ShapeType.ellipse, { x: cx + 0.2, y: 1.64, w: 0.26, h: 0.26,
    fill: { color: x.c }, line: { color: x.c, width: 0 } });
  h.addText(x.n, { x: cx + 0.56, y: 1.6, w: 2.3, h: 0.32, fontSize: 15, bold: true,
    color: INK, isTextBox: true, margin: 0 });
  h.addText(String(x.b), { x: cx + 0.2, y: 2.04, w: 2.6, h: 0.56, fontSize: 34, bold: true,
    color: x.c, isTextBox: true, margin: 0 });
  h.addText("experiments bought", { x: cx + 0.2, y: 2.6, w: 2.6, h: 0.22, fontSize: 9.5,
    color: DIM, isTextBox: true, margin: 0 });
  h.addText(`${x.r} runs · ${x.e} bought nothing`, { x: cx + 0.2, y: 2.86, w: 2.6, h: 0.22,
    fontSize: 9.5, color: INK, isTextBox: true, margin: 0 });
  h.addText(x.m, { x: cx + 0.2, y: 3.12, w: 2.6, h: 0.62, fontSize: 8.8, color: DIM,
    isTextBox: true, margin: 0, lineSpacingMultiple: 1.08 });
});

h.addText("WHAT THE COMPARISON ACTUALLY SHOWS", { x: 0.42, y: 4.1, w: 6, h: 0.26, fontSize: 11,
  bold: true, color: BLUE, charSpacing: 1.2, isTextBox: true, margin: 0 });
const HNOTE = [
  ["The harness is not what decided behaviour — the sandbox variant was.", "Every harness ran both variants. With web access, 13 of 14 runs retrieved the published answer key; without it, 1 of 13. That split cuts across all four harnesses."],
  ["Spending is a choice, and it is not the clock.", "One Gemini run bought 37 experiments in 7.2 minutes; a GLM run bought 8 in 10.1. No run came within 3% of the six-hour limit."],
  ["Two of the 32 runs hit a wall our own box never warned them about.", "We set stages 2 and 3 to a zero budget, which closes experiments permanently at the first lock — and the agent-visible prompt, all 32,660 characters of it, never says so. Sonnet 5.5 lost 17 experiments it wanted; gpt-oss-120b was refused 7 times. Fixed in the instructions, found by reading the transcripts."],
];
let hy = 4.42;
HNOTE.forEach((f) => {
  h.addShape(pres.ShapeType.ellipse, { x: 0.44, y: hy + 0.045, w: 0.11, h: 0.11,
    fill: { color: BLUE }, line: { color: BLUE, width: 0 } });
  h.addText(f[0], { x: 0.68, y: hy - 0.02, w: 12.1, h: 0.24, fontSize: 12, bold: true,
    color: INK, isTextBox: true, margin: 0 });
  h.addText(f[1], { x: 0.68, y: hy + 0.22, w: 12.12, h: 0.42, fontSize: 10, color: DIM,
    isTextBox: true, margin: 0, lineSpacingMultiple: 1.06 });
  hy += 0.8;
});
h.addText("Source: 32 experiments.jsonl files and six unpacked transcript archives · harness/overnight_inventory.py",
  { x: 0.42, y: 6.98, w: 12.4, h: 0.24, fontSize: 8.6, italic: true, color: "5A6A7E",
    isTextBox: true, margin: 0 });
h.addNotes("Four harnesses: Codex 12 runs/456 buys, Claude Code 9/337, Antigravity CLI 5/277, OpenCode 6/138. The key point is that harness did not determine behaviour - the sandbox variant did. Web access split retrieval 13/14 versus 1/13 across all four harnesses.");

// ============================ SLIDE 3 — thank you ============================================
const t = pres.addSlide({ masterName: "DARK" });
t.addText("Thank you", { x: 0.42, y: 0.5, w: 8, h: 0.62, fontSize: 38, bold: true,
  color: INK, isTextBox: true, margin: 0 });
t.addText("This work ran entirely on tooling and credits provided by the hackathon's sponsors and organizers.",
  { x: 0.42, y: 1.14, w: 9.4, h: 0.3, fontSize: 13, color: DIM, isTextBox: true, margin: 0 });

t.addShape(pres.ShapeType.roundRect, { x: 0.42, y: 1.72, w: 6.1, h: 1.5,
  fill: { color: CARD }, line: { color: "3B5A86", width: 1 }, rectRadius: 0.08 });
t.addText("Phylo", { x: 0.68, y: 1.9, w: 5.6, h: 0.38, fontSize: 22, bold: true, color: BLUE,
  isTextBox: true, margin: 0 });
t.addText("Biomni Lab — an Integrated Biology Environment for agentic biomedical research. Our mechanism stage has no ground truth, so an independent agent is the only external check available to it.",
  { x: 0.68, y: 2.3, w: 5.6, h: 0.76, fontSize: 10.5, color: DIM, isTextBox: true, margin: 0,
    lineSpacingMultiple: 1.08 });

t.addShape(pres.ShapeType.roundRect, { x: 6.74, y: 1.72, w: 6.1, h: 1.5,
  fill: { color: CARD }, line: { color: LINE, width: 1 }, rectRadius: 0.08 });
t.addText("Broad Institute — BroadBox", { x: 7.0, y: 1.9, w: 5.6, h: 0.38, fontSize: 19, bold: true,
  color: GREEN, isTextBox: true, margin: 0 });
t.addText("The sandbox framework, the hackathon, and the overnight agent runs across four harnesses that made every comparison on these slides possible.",
  { x: 7.0, y: 2.3, w: 5.6, h: 0.76, fontSize: 10.5, color: DIM, isTextBox: true, margin: 0,
    lineSpacingMultiple: 1.08 });

t.addShape(pres.ShapeType.roundRect, { x: 0.42, y: 3.4, w: 12.42, h: 1.0,
  fill: { color: "2A2416" }, line: { color: "5A4A2B", width: 1 }, rectRadius: 0.08 });
t.addText("Remaining sponsors — to be filled from the organizers' acknowledgement slide before presenting",
  { x: 0.68, y: 3.54, w: 11.9, h: 0.28, fontSize: 12, bold: true, color: AMBER,
    isTextBox: true, margin: 0 });
t.addText("Three organizer documents — the hackathon page, the flyer, and the sponsorship one-pager — name no sponsors; the one-pager is a solicitation. We would rather leave this slot visibly open for sixty seconds than print a name we could not verify.",
  { x: 0.68, y: 3.84, w: 11.9, h: 0.46, fontSize: 10, color: INK, isTextBox: true, margin: 0,
    lineSpacingMultiple: 1.06 });

t.addText("AND THE TOOLS THE WORK ACTUALLY RESTED ON", { x: 0.42, y: 4.64, w: 7, h: 0.26,
  fontSize: 11, bold: true, color: BLUE, charSpacing: 1.2, isTextBox: true, margin: 0 });
const TOOLS = [
  ["Ensembl", "Compara orthologues, REST, VEP"],
  ["figshare + Zenodo", "the Hanna 2021 screen, CC BY 4.0"],
  ["MaveDB", "ERBB2 abundance, 9,457 changes"],
  ["UniProt", "canonical sequences and isoforms"],
  ["PubMed + bioRxiv", "every sourced fact, read method recorded"],
  ["Cloudflare Workers", "the live one-slider"],
];
TOOLS.forEach((x, i) => {
  const col = i % 3, row = Math.floor(i / 3);
  const cx = 0.42 + col * 4.16, cy = 4.96 + row * 0.74;
  t.addShape(pres.ShapeType.roundRect, { x: cx, y: cy, w: 3.96, h: 0.62,
    fill: { color: CARD }, line: { color: LINE, width: 1 }, rectRadius: 0.06 });
  t.addText(x[0], { x: cx + 0.18, y: cy + 0.07, w: 3.6, h: 0.24, fontSize: 11.5, bold: true,
    color: INK, isTextBox: true, margin: 0 });
  t.addText(x[1], { x: cx + 0.18, y: cy + 0.31, w: 3.6, h: 0.24, fontSize: 9.2, color: DIM,
    isTextBox: true, margin: 0 });
});

t.addText("We did not use a Phylo key during the hackathon — the integration is built and waiting on one. Saying so is the point: a sponsor slide is the worst place to claim a use we cannot evidence.",
  { x: 0.42, y: 6.56, w: 12.4, h: 0.42, fontSize: 9.6, italic: true, color: "5A6A7E",
    isTextBox: true, margin: 0, lineSpacingMultiple: 1.06 });
t.addNotes("Thank-you slide. Phylo named on the team's confirmation. The remaining sponsor slot is deliberately left open because three organizer documents name none - fill from the acknowledgement slide before presenting. Tool list is everything evidenced in the repository.");

pres.writeFile({ fileName: "FunctionFollowsForm-one-slide.pptx" }).then(() => console.log("written"));
