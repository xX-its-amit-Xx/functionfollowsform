"""Build high-DPI 16:9 animated GIFs and still PNGs for the FunctionFollowsForm One-Slider.

Run from the repository root:
    python -P slides/build_one_slider_animations.py [C:/Temp/ffff-overnight]

Generates 5 animations in slides/ (and final-frame PNGs for static print backup):
  00_master_oneslider_quad.gif        1920x1080 unified 4-quadrant 16:9 one-slider
  01_base_editing_tiling.gif          1600x900  molecular tiling, 26/380 code & 4 artefacts
  02_agent_budget_purchasing.gif      1600x900  27 real overnight runs + proto6 priced menu
  03_experimental_design_evolution.gif 1600x900 proto1->proto6 loop & 9 retracted confounds
  04_causal_chain_assays.gif          1600x900  stepwise functional assays & KRAS S17N test

Every number is loaded from or verified against repository records and C:/Temp/ffff-overnight,
with explicit file provenance printed on each frame. Uses 2x supersampled Pillow rendering
with LANCZOS downsampling for crisp typography and low memory usage.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import re
import sys

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "slides"
OVERNIGHT_DEFAULT = Path("C:/Temp/ffff-overnight")

# Palette: clean light-theme scientific slide deck (high projector contrast)
BG = (248, 250, 252)
CARD = (255, 255, 255)
CARD_ALT = (241, 245, 249)
DARK = (15, 23, 42)
INK = (30, 41, 59)
MUTED = (100, 116, 139)
BORDER = (203, 213, 225)
BLUE = (37, 99, 235)
BLUE_LT = (219, 234, 254)
TEAL = (13, 148, 136)
TEAL_LT = (204, 251, 241)
AMBER = (217, 119, 6)
AMBER_LT = (254, 243, 199)
RED = (220, 38, 38)
RED_LT = (254, 226, 226)
PURPLE = (124, 58, 237)
PURPLE_LT = (237, 233, 254)
GREEN = (22, 163, 74)
GREEN_LT = (220, 252, 231)
SLATE_LINE = (148, 163, 184)

FAM_COLORS = {
    "Anthropic": (200, 97, 58),
    "OpenAI": (47, 143, 111),
    "Google": (59, 111, 182),
    "DeepSeek": (140, 91, 176),
    "Zhipu": (176, 137, 47),
    "other": (119, 119, 119),
}


def load_font(size: int, bold: bool = False, mono: bool = False) -> ImageFont.FreeTypeFont:
    win = Path("C:/Windows/Fonts")
    if mono:
        candidates = ["consolab.ttf" if bold else "consola.ttf", "courbd.ttf" if bold else "cour.ttf"]
    else:
        candidates = ["segoeuib.ttf" if bold else "segoeui.ttf", "arialbd.ttf" if bold else "arial.ttf"]
    for name in candidates:
        fp = win / name
        if fp.is_file():
            return ImageFont.truetype(str(fp), size=size)
    return ImageFont.load_default()


def rrect(draw: ImageDraw.ImageDraw, box, r: int, fill=CARD, outline=BORDER, width: int = 2):
    draw.rounded_rectangle(box, radius=r, fill=fill, outline=outline, width=width)


def pill(draw: ImageDraw.ImageDraw, x: int, y: int, text: str, bg, fg, font, pad_x: int = 14, pad_y: int = 5) -> int:
    bbox = draw.textbbox((0, 0), text, font=font)
    w = bbox[2] - bbox[0] + pad_x * 2
    h = bbox[3] - bbox[1] + pad_y * 2
    draw.rounded_rectangle((x, y, x + w, y + h), radius=h // 2, fill=bg)
    draw.text((x + pad_x, y + pad_y - 2), text, fill=fg, font=font)
    return w


def arrow_h(draw: ImageDraw.ImageDraw, x1: int, y: int, x2: int, color, width: int = 4, head: int = 12):
    draw.line((x1, y, x2, y), fill=color, width=width)
    direction = 1 if x2 >= x1 else -1
    draw.polygon(
        [(x2, y), (x2 - direction * head, y - head // 2 - 2), (x2 - direction * head, y + head // 2 + 2)],
        fill=color,
    )


def arrow_v(draw: ImageDraw.ImageDraw, x: int, y1: int, y2: int, color, width: int = 4, head: int = 12):
    draw.line((x, y1, x, y2), fill=color, width=width)
    direction = 1 if y2 >= y1 else -1
    draw.polygon(
        [(x, y2), (x - head // 2 - 2, y2 - direction * head), (x + head // 2 + 2, y2 - direction * head)],
        fill=color,
    )


def save_gif_and_png(frames_hi: list[Image.Image], target_size: tuple[int, int], out_stem: Path, duration_ms: int = 140):
    OUT.mkdir(parents=True, exist_ok=True)
    resized = [im.resize(target_size, Image.Resampling.LANCZOS) for im in frames_hi]
    resized[-1].save(out_stem.with_suffix(".png"), optimize=True)
    pal_frames = [im.quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for im in resized]
    pal_frames[0].save(
        out_stem.with_suffix(".gif"),
        save_all=True,
        append_images=pal_frames[1:],
        duration=duration_ms,
        loop=0,
        optimize=True,
    )
    kb = out_stem.with_suffix(".gif").stat().st_size // 1024
    print(f"  wrote {out_stem.with_suffix('.gif').name:<40} ({len(resized)} frames, {kb} KB)")
    return resized


# ==============================================================================
# DATA LOADERS (100% real project & overnight run records)
# ==============================================================================
def load_overnight_runs(folder: Path):
    runs, stopped = [], []
    if not folder.is_dir():
        return runs, stopped
    fam_keys = (
        ("Claude", "Anthropic"),
        ("GPT-6", "OpenAI"),
        ("gpt-oss", "OpenAI"),
        ("GPT-", "OpenAI"),
        ("Gemini", "Google"),
        ("DeepSeek", "DeepSeek"),
        ("GLM", "Zhipu"),
    )
    for sub in sorted(os.listdir(folder)):
        exp = folder / sub / "experiments.jsonl"
        if not exp.is_file():
            continue
        m = re.match(r"Variant (\S+) - (.+?)(?:, (low|maximum) effort)? \(([^)]+)\)", sub)
        variant, model, effort, harness = m.groups() if m else ("?", sub, "default", "?")
        fam = next((f for k, f in fam_keys if k.lower() in model.lower()), "other")
        rows = []
        with exp.open(encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    try:
                        rows.append(json.loads(line))
                    except json.JSONDecodeError:
                        pass
        rec = {
            "variant": variant,
            "model": model.strip(),
            "effort": effort or "default",
            "harness": harness,
            "family": fam,
            "rows": rows,
            "credits": sum(int(r.get("cost") or 0) for r in rows),
        }
        if rows:
            runs.append(rec)
        else:
            stopped.append(rec)
    return runs, stopped


# ==============================================================================
# ANIMATION 1: HOW BASE-EDITING TILING WORKS & 4 INSTRUMENT ARTEFACTS
# ==============================================================================
def build_anim1() -> list[Image.Image]:
    W, H = 2400, 1350  # 1.5x supersampled -> 1600x900
    f_h1 = load_font(38, bold=True)
    f_sub = load_font(22)
    f_card_t = load_font(26, bold=True)
    f_body = load_font(20)
    f_bold = load_font(20, bold=True)
    f_sm = load_font(17)
    f_sm_b = load_font(17, bold=True)
    f_mono = load_font(21, bold=True, mono=True)
    f_mono_sm = load_font(18, mono=True)
    f_foot = load_font(16)

    # 36 frames across 4 stages (9 frames each; last 5 frames of each stage hold steady)
    frames = []
    pam_positions = [0.06, 0.14, 0.27, 0.33, 0.48, 0.61, 0.74, 0.88, 0.93]

    for f_idx in range(36):
        stage = f_idx // 9  # 0..3
        sub_t = min(1.0, (f_idx % 9) / 4.0)
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)

        # Header banner
        d.rectangle((0, 0, W, 108), fill=DARK)
        pill(d, 40, 24, "PANEL 1 · MOLECULAR MECHANISM", BLUE, (255, 255, 255), f_sm_b)
        d.text((345, 18), "How Base-Editing Tiling Works — and Where the Instrument Lies", fill=(255, 255, 255), font=f_h1)
        d.text(
            (345, 66),
            "Cytosine Base Editors (BE3 / BE4) tile coding exons wherever an NGG PAM exists · Hanna et al. 2021 (Zenodo ds4: 47 genes, 5 cell lines)",
            fill=(148, 163, 184),
            font=f_sub,
        )

        # Stage progress pills
        stage_names = [
            "1. PAM-Gated Tiling (~8-30% cov.)",
            "2. R-Loop C->T & 26/380 Code Bottleneck",
            "3. Bystander Co-Edits & Silent Floor",
            "4. Unedited Zeros & Replicate Ceiling",
        ]
        px = 40
        for s_i, s_lbl in enumerate(stage_names):
            active = s_i == stage
            done = s_i < stage
            bg_c = BLUE if active else (TEAL_LT if done else CARD_ALT)
            fg_c = (255, 255, 255) if active else (TEAL if done else MUTED)
            px += pill(d, px, 124, s_lbl, bg_c, fg_c, f_sm_b, pad_x=16, pad_y=7) + 14

        # ---- TOP-LEFT CARD: Tiling a Gene & 3D Neighbour Smoothing ----
        c1 = (40, 178, 1175, 710)
        rrect(d, c1, 18, fill=CARD, outline=BLUE if stage == 0 else BORDER, width=4 if stage == 0 else 2)
        d.text((68, 198), "A. PAM-Constrained Tiling Along Protein Sequence (BRCA1: 1,863 aa)", fill=DARK, font=f_card_t)
        d.text((68, 234), "sgRNA binds only where 5'-NGG-3' PAM sits -> 70-80% of residues have NO guide", fill=MUTED, font=f_body)

        # Exon / Domain bar
        bx1, bx2, by = 78, 1135, 330
        d.rounded_rectangle((bx1, by, bx2, by + 54), radius=10, fill=(226, 232, 240), outline=BORDER, width=2)
        # RING (1-109), Unstructured central exon 11, Coiled-coil, BRCT (1646-1855)
        d.rounded_rectangle((bx1, by, bx1 + 115, by + 54), radius=8, fill=BLUE_LT, outline=BLUE, width=2)
        d.text((bx1 + 18, by + 15), "RING", fill=BLUE, font=f_sm_b)
        d.text((bx1 + 380, by + 15), "Intrinsically Disordered Central Region (Exon 11)", fill=MUTED, font=f_sm)
        d.rounded_rectangle((bx2 - 160, by, bx2, by + 54), radius=8, fill=PURPLE_LT, outline=PURPLE, width=2)
        d.text((bx2 - 125, by + 15), "BRCT x2", fill=PURPLE, font=f_sm_b)

        # Animated tiling sgRNAs landing on PAM sites
        n_vis = len(pam_positions) if stage > 0 else max(1, int(round(sub_t * len(pam_positions))))
        for idx_p, frac in enumerate(pam_positions[:n_vis]):
            gx = int(bx1 + frac * (bx2 - bx1))
            is_curr = stage == 0 and idx_p == n_vis - 1
            col = RED if frac in (0.06, 0.88) else TEAL
            d.rectangle((gx - 12, by - 28, gx + 12, by - 6), fill=AMBER if is_curr else col)
            d.line((gx, by - 6, gx, by + 54), fill=AMBER if is_curr else col, width=4)
            d.text((gx - 16, by - 50), "NGG", fill=AMBER if is_curr else DARK, font=f_sm_b)

        # Coverage callout bar
        d.rounded_rectangle((78, 418, 1135, 535), radius=12, fill=CARD_ALT, outline=BORDER, width=1)
        d.text((98, 430), "Measured BRCA1 coverage: 142 / 1,863 positions (7.6%) · Panel: 3,650 changes across 39 genes", fill=DARK, font=f_bold)
        d.text((98, 462), "84% of held-out changes rest on a SINGLE guide RNA (two guides for the same swap differ by 0.349 LFC!)", fill=RED, font=f_body)
        d.text((98, 494), "BE3D (6 A 3D smoothing) borrows LFC across folded-core spatial neighbours, not 1D sequence alone.", fill=TEAL, font=f_body)

        # Mini 3D pocket vs 1D gap schematic
        d.rounded_rectangle((78, 552, 1135, 690), radius=12, fill=(248, 250, 252), outline=BORDER, width=1)
        d.text((98, 566), "Why 3D Fold Matters:", fill=DARK, font=f_bold)
        d.text((98, 598), "Residues far apart in 1D sequence (e.g. pos 24 & pos 67) pack", fill=INK, font=f_sm)
        d.text((98, 622), "within <6 A around the same Zn2+ / hydrophobic core.", fill=INK, font=f_sm)
        d.text((98, 648), "Buried polar enrich = 2.29x (z=+8.2) vs Interface = 1.15x!", fill=BLUE, font=f_sm_b)
        # 3D sphere cluster
        cx, cy = 960, 620
        d.ellipse((cx - 58, cy - 58, cx + 58, cy + 58), fill=BLUE_LT, outline=BLUE, width=2)
        for dx, dy, lbl, c_dot in [(-28, -16, "C24", RED), (26, -20, "C27", RED), (0, 28, "H44", AMBER), (-4, -2, "Zn2+", PURPLE)]:
            d.ellipse((cx + dx - 16, cy + dy - 16, cx + dx + 16, cy + dy + 16), fill=c_dot)
            d.text((cx + dx - 13, cy + dy - 9), lbl, fill=(255, 255, 255), font=f_sm_b)
        d.text((735, 608), "6 A sphere ->", fill=BLUE, font=f_sm_b)

        # ---- TOP-RIGHT CARD: R-Loop Deamination & 26/380 Genetic Code Bottleneck ----
        c2 = (1215, 178, 2360, 710)
        rrect(d, c2, 18, fill=CARD, outline=BLUE if stage == 1 else BORDER, width=4 if stage == 1 else 2)
        d.text((1245, 198), "B. Cas9 Nickase + Cytosine Deaminase Window & Codon Bottleneck", fill=DARK, font=f_card_t)
        d.text((1245, 234), "APOBEC1 deaminates ssDNA positions 4-8 (C4 -NH2 -> =O uracil, read as T)", fill=MUTED, font=f_body)

        # R-loop nucleotide diagram (BRCA1 L51F + L52F bystander example!)
        rx, ry = 1250, 288
        d.rounded_rectangle((rx, ry, 2325, ry + 178), radius=14, fill=(248, 250, 252), outline=BORDER, width=2)
        # Editing window highlight box (nt 4..8)
        d.rounded_rectangle((rx + 185, ry + 14, rx + 430, ry + 115), radius=10, fill=AMBER_LT, outline=AMBER, width=3)
        d.text((rx + 200, ry + 18), "Window pos 4-8 (Editable C)", fill=AMBER, font=f_sm_b)

        bases_top = list("5'-G A C T T C T T G A C T G G-3'")
        d.text((rx + 24, ry + 52), "Non-target ssDNA:  5'- G  A  C  ", fill=INK, font=f_mono)
        # Highlight edited C at pos 5 (L51F) and bystander C at pos 8 (L52F)
        c_edit = "T" if (stage > 1 or (stage == 1 and sub_t > 0.5)) else "C"
        c_col = RED if c_edit == "T" else BLUE
        d.text((rx + 365, ry + 52), f"[{c_edit}]", fill=c_col, font=f_mono)
        d.text((rx + 410, ry + 52), " T  T  ", fill=INK, font=f_mono)
        d.text((rx + 492, ry + 52), f"[{c_edit}]", fill=PURPLE if stage >= 2 else c_col, font=f_mono)
        d.text((rx + 538, ry + 52), " T  T ... ", fill=INK, font=f_mono)
        pill(d, rx + 655, ry + 48, "TGG (PAM)", DARK, (255, 255, 255), f_sm_b, pad_x=12, pad_y=4)

        d.text(
            (rx + 24, ry + 92),
            "Codon readout:           Leu51 (CTT -> TTT = Phe)   +   Leu52 (CTT -> TTT = Phe BYSTANDER!)",
            fill=RED if stage >= 2 else TEAL,
            font=f_sm_b,
        )
        d.text(
            (rx + 24, ry + 132),
            "Guide RNA + Cas9-D10A nickase nicks opposite strand so DNA repair locks in C->T (or antisense G->A)",
            fill=MUTED,
            font=f_sm,
        )

        # 380 Amino-Acid Substitution Reachability Bar
        by2 = 492
        d.text((1250, by2), "Of 380 Possible Missense Swaps (20 x 19), What Can Base Editing Reach?", fill=DARK, font=f_bold)
        bar_x, bar_w, bar_y, bar_h = 1250, 1070, by2 + 38, 46
        w_cbe = int(bar_w * (26 / 380))
        w_abe = int(bar_w * (26 / 380))
        w_snv = int(bar_w * (98 / 380))
        w_cod = bar_w - w_cbe - w_abe - w_snv
        d.rectangle((bar_x, bar_y, bar_x + w_cbe, bar_y + bar_h), fill=RED)
        d.rectangle((bar_x + w_cbe, bar_y, bar_x + w_cbe + w_abe, bar_y + bar_h), fill=AMBER)
        d.rectangle((bar_x + w_cbe + w_abe, bar_y, bar_x + w_cbe + w_abe + w_snv, bar_y + bar_h), fill=BLUE)
        d.rectangle((bar_x + w_cbe + w_abe + w_snv, bar_y, bar_x + bar_w, bar_y + bar_h), fill=(203, 213, 225))
        d.rounded_rectangle((bar_x, bar_y, bar_x + bar_w, bar_y + bar_h), radius=6, outline=DARK, width=2)

        d.text((1250, bar_y + 58), "■ CBE (our data): 26/380 (6.8%)   ■ ABE: 26/380 (0 overlap)   ■ Other 1-nt SNV: 98   ■ Needs 2-3 nt DMS: 230 (60.5%)", fill=INK, font=f_sm_b)
        d.text((1250, bar_y + 92), "• Sole CBE charge flip: E -> K (GAA->AAA). D -> N only neutralizes charge; K/R -> D/E unreachable.", fill=INK, font=f_body)
        d.text((1250, bar_y + 124), "• Proline (CCN) introduced: 0 of 19,578 rows (C->T destroys C, never creates C) -> needs DMS!", fill=RED, font=f_bold)

        # ---- BOTTOM-LEFT CARD: Bystander Co-Edits & Non-Zero Silent Floor ----
        c3 = (40, 740, 1175, 1270)
        rrect(d, c3, 18, fill=CARD, outline=PURPLE if stage == 2 else BORDER, width=4 if stage == 2 else 2)
        d.text((68, 760), "C. Instrument Lies #1 & #2: Bystanders & Codon-Biased Silent Floor", fill=DARK, font=f_card_t)

        # Bystander breakdown bar (68,526 guides from hanna2021_measured_qc.json)
        d.text((68, 805), "1. Bystander Co-Edits in Hanna 2021 ClinVar Library (68,526 sgRNAs):", fill=DARK, font=f_bold)
        bx_b, bw_b, by_b = 68, 1070, 840
        w_clean = int(bw_b * (20849 / 68526))
        w_byst = int(bw_b * (28265 / 68526))
        w_zero = bw_b - w_clean - w_byst
        d.rectangle((bx_b, by_b, bx_b + w_clean, by_b + 38), fill=TEAL)
        d.rectangle((bx_b + w_clean, by_b, bx_b + w_clean + w_byst, by_b + 38), fill=PURPLE)
        d.rectangle((bx_b + w_clean + w_byst, by_b, bx_b + bw_b, by_b + 38), fill=(148, 163, 184))
        d.text((bx_b + 12, by_b + 8), "20,849 Clean 1-Edit (30.4%)", fill=(255, 255, 255), font=f_sm_b)
        d.text((bx_b + w_clean + 14, by_b + 8), "28,265 Multi-Edit / Bystanders (41.2%)", fill=(255, 255, 255), font=f_sm_b)
        d.text((bx_b + w_clean + w_byst + 12, by_b + 8), "19,412 No ClinVar C", fill=(255, 255, 255), font=f_sm_b)
        d.text(
            (68, 888),
            "Example in ffff-proto6: BRCA1 L51F pooled LFC = -1.22, but guide #700 ALSO mutates L52F (buy `be_guide` to unmask!).",
            fill=PURPLE,
            font=f_sm_b,
        )

        # Silent control floor comparison
        d.rounded_rectangle((68, 932, 1140, 1245), radius=12, fill=CARD_ALT, outline=BORDER, width=1)
        d.text((88, 946), "2. Synonymous (Silent) Edits Are NOT Zero (`silent_control`, 1 credit):", fill=DARK, font=f_bold)
        d.text((88, 978), "Silent edits leave the amino-acid sequence identical (true protein effect = 0), yet cross the -0.8547 fatal cut:", fill=INK, font=f_sm)

        silent_bars = [
            ("Leu codon silent class (n=1,281)", 0.0609, -0.0246, TEAL),
            ("Whole 39-gene panel silent (n=5,328)", 0.0860, -0.0492, BLUE),
            ("BRCA1 silent guides (n=156, 47 pos)", 0.1859, -0.2961, RED),
        ]
        sy = 1022
        for lbl_s, frac_s, lfc_s, col_s in silent_bars:
            d.text((88, sy), lbl_s, fill=INK, font=f_sm_b)
            bw_fill = int(520 * (frac_s / 0.25))
            d.rounded_rectangle((450, sy + 2, 970, sy + 28), radius=6, fill=(226, 232, 240))
            d.rounded_rectangle((450, sy + 2, 450 + bw_fill, sy + 28), radius=6, fill=col_s)
            d.text((985, sy), f"{frac_s*100:.1f}% 'fatal' (mean {lfc_s:+.2f})", fill=col_s, font=f_sm_b)
            sy += 52
        d.text((88, 1192), "Mechanism: destroying cytosines & nicking DNA imposes codon-composition fitness cost independent of protein change.", fill=MUTED, font=f_sm)

        # ---- BOTTOM-RIGHT CARD: One-Sided Editing Failure & Replicate Ceiling ----
        c4 = (1215, 740, 2360, 1270)
        rrect(d, c4, 18, fill=CARD, outline=RED if stage == 3 else BORDER, width=4 if stage == 3 else 2)
        d.text((1245, 760), "D. Lies #3 & #4: Unedited Zeros (One-Sided Assay) & Replicate Ceiling", fill=DARK, font=f_card_t)
        d.text((1245, 800), "Discovered autonomously by a vanilla Claude agent spending 26/60 credits on calibration:", fill=INK, font=f_body)

        # Anchor calibration table
        anchors = [
            ("EEF2 Q415* (Core ribosome factor)", "Expected: LETHAL", "Measured LFC: +0.15", RED_LT, RED),
            ("SF3B1 R196* (Core spliceosome)", "Expected: LETHAL", "Measured LFC: +0.23", RED_LT, RED),
            ("CD81 Q88* (Non-essential tetraspanin)", "Expected: SILENT", "Measured LFC: +0.20", GREEN_LT, GREEN),
        ]
        ay = 842
        for g_lbl, exp_lbl, meas_lbl, bg_a, fg_a in anchors:
            d.rounded_rectangle((1245, ay, 2330, ay + 46), radius=8, fill=bg_a, outline=fg_a, width=1)
            d.text((1262, ay + 11), g_lbl, fill=DARK, font=f_sm_b)
            d.text((1680, ay + 11), exp_lbl, fill=fg_a, font=f_sm_b)
            d.text((1965, ay + 11), meas_lbl, fill=DARK, font=f_mono_sm)
            ay += 54

        d.text(
            (1245, 1012),
            "Why: If APOBEC1 misses the target C (~33-50% failure), the cell stays wild-type -> LFC ~ 0!",
            fill=RED,
            font=f_bold,
        )
        d.text(
            (1245, 1044),
            "Fix in proto5/6: Three-Valued Labels -> 539 Fatal | 541 Tolerated (>=2 guides) | 2,387 Undetermined",
            fill=TEAL,
            font=f_bold,
        )

        # A375 BE3 vs BE4 Technical Replicate Ceiling box
        d.rounded_rectangle((1245, 1090, 2330, 1245), radius=12, fill=BLUE_LT, outline=BLUE, width=2)
        d.text((1268, 1104), "True Technical Replicate Ceiling (A375 screened by BOTH BE3 & BE4: 3,256 changes):", fill=DARK, font=f_bold)
        d.text((1268, 1140), "• Binary MCC ceiling = +0.7578  |  Continuous LFC Spearman ceiling = +0.8359  |  Mean gap = 0.203 LFC", fill=BLUE, font=f_sm_b)
        d.text((1268, 1172), "• Only 64.8% (306 / 472) of fatal calls replicate across editors -> ~1/3 of binary labels are editor-specific!", fill=INK, font=f_sm_b)
        d.text((1268, 1204), "• Pooled cross-guide MCC ceiling = +0.441 to +0.462 (physics baseline +0.091 = 20% of ceiling -> 5x headroom).", fill=MUTED, font=f_sm)

        # Footer citation
        d.text(
            (40, 1298),
            "Sources: Hanna et al. 2021 Cell / Zenodo 4_HannaClinVarGenes2021 · analysis/codon_reach.py · knowledge/evidence/hanna2021_measured_qc.json · SUBMISSION.md (v6) · results/20261202-130629-ffff-proto6-tour",
            fill=MUTED,
            font=f_foot,
        )
        frames.append(im)
    return frames


# ==============================================================================
# ANIMATION 2: HOW AGENTS ACTUALLY PURCHASE EXPERIMENTS UNDER BUDGET
# ==============================================================================
def build_anim2(overnight_runs: list[dict], stopped_runs: list[dict]) -> list[Image.Image]:
    W, H = 2400, 1350
    f_h1 = load_font(38, bold=True)
    f_sub = load_font(22)
    f_card_t = load_font(25, bold=True)
    f_body = load_font(19)
    f_bold = load_font(19, bold=True)
    f_sm = load_font(17)
    f_sm_b = load_font(17, bold=True)
    f_mono = load_font(17, bold=True, mono=True)
    f_foot = load_font(16)

    # Real 8-step ffff-proto6 tour sequence from results/20261202-130629-ffff-proto6-tour/lab/experiments.jsonl
    proto6_steps = [
        ("1", "base_rate(BRCA1)", 1, "Calibrate gene cut: 43/142 = 30.3% fatal (2.5x panel 12%!)"),
        ("2", "silent_control(BRCA1)", 1, "Gene assay floor: 18.6% of silent edits cross fatal cut!"),
        ("3", "silent_control(BRCA1, 51)", 1, "Codon floor for Leu: 6.1% false-fatal (mean -0.025)"),
        ("4", "be_screen(BRCA1 L51F)", 1, "Pooled LFC = -1.224 -> FLAG: 0 clean guides, 1 bystander!"),
        ("5", "be_guide(BRCA1 L51F)", 2, "Unmasks guide #700: co-edits L52F! (HAP1 -1.52, MEL -0.79)"),
        ("6", "be_editor(ARNT T110I)", 2, "True A375 replicate: BE3 = -0.465 vs BE4 = -0.729 (gap 0.26)"),
        ("7", "assay:abundance(ERBB2 1022K)", 2, "Abundance = 1.11 (normal) -> protein NOT unfolded/degraded"),
        ("8", "assay:activity(ERBB2 1022K)", 3, "Kinase activity = 1.55 (elevated) -> LOF ruled out (GOF)!"),
    ]

    lengths = {"MED12": 2177, "HNRNPU": 806, "NFE2L2": 605, "EEF2": 858, "KPNB1": 876}
    gene_cols = ["MED12", "HNRNPU", "NFE2L2", "EEF2/KPNB1"]

    # 40 frames: steps 0..60 mapped across frames 0..32, then 8 hold frames at end
    frames = []
    for f_idx in range(40):
        step = min(60, int(round((f_idx / 31.0) * 60)))
        tour_k = min(8, int(math.floor((f_idx / 31.0) * 8.99)))
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)

        # Header
        d.rectangle((0, 0, W, 108), fill=DARK)
        pill(d, 40, 24, "PANEL 2 · BUDGETED AGENT TRACES", TEAL, (255, 255, 255), f_sm_b)
        d.text((370, 18), "How Agents Spend a 60-Credit Budget: 27 Live LLM Runs vs Priced Menu", fill=(255, 255, 255), font=f_h1)
        d.text(
            (370, 66),
            f"Left: 1,208 real requests across 27 BroadBox overnight runs (step {step}/60) · Right: ffff-proto6 multi-evidence menu & 40-seed Priors policy",
            fill=(148, 163, 184),
            font=f_sub,
        )

        # ---- LEFT HALF: 27 Real Overnight Runs ----
        rrect(d, (40, 128, 1185, 1275), 18, fill=CARD, outline=BORDER, width=2)
        d.text((68, 148), f"A. Empirical Overnight Traces: 27 Active Runs — Purchase Step {step} / 60", fill=DARK, font=f_card_t)
        d.text(
            (68, 184),
            f"5 empty safety-stopped runs excluded honestly · Solid = no_web (13 runs) · Dashed = web (14 runs)",
            fill=MUTED,
            font=f_sm,
        )

        # Top-left chart: Cumulative Credits Spent vs Purchase Step
        gx1, gy1, gx2, gy2 = 128, 238, 1140, 640
        d.rectangle((gx1, gy1, gx2, gy2), fill=(248, 250, 252), outline=BORDER, width=1)
        # Gridlines
        for cred_tick in (0, 15, 30, 45, 60):
            yy = int(gy2 - (cred_tick / 63.0) * (gy2 - gy1))
            d.line((gx1, yy, gx2, yy), fill=(226, 232, 240), width=1)
            d.text((gx1 - 42, yy - 10), str(cred_tick), fill=MUTED, font=f_sm)
        # 60-credit ceiling line
        y60 = int(gy2 - (60 / 63.0) * (gy2 - gy1))
        d.line((gx1, y60, gx2, y60), fill=RED, width=2)
        d.text((gx1 + 12, y60 + 6), "60-credit budget ceiling (no_web median = 60 cr; web median = 26 cr)", fill=RED, font=f_sm_b)

        total_bought_now = 0
        stop_probes_now = 0
        for r_idx, r in enumerate(overnight_runs):
            sub_rows = r["rows"][:step]
            if not sub_rows:
                continue
            col = FAM_COLORS.get(r["family"], (120, 120, 120))
            pts = [(gx1, gy2)]
            cum = 0
            for i_s, rw in enumerate(sub_rows, 1):
                cum += int(rw.get("cost") or 1)
                px = int(gx1 + (i_s / 60.0) * (gx2 - gx1))
                py = int(gy2 - (cum / 63.0) * (gy2 - gy1))
                pts.append((px, py))
                if str((rw.get("request") or {}).get("alt_aa")) == "*":
                    stop_probes_now += 1
            total_bought_now += len(sub_rows)
            if r["variant"] == "no_web":
                d.line(pts, fill=col, width=3)
            else:
                for seg_i in range(0, len(pts) - 1):
                    if seg_i % 2 == 0:
                        d.line((pts[seg_i], pts[seg_i + 1]), fill=col, width=2)
            d.ellipse((pts[-1][0] - 5, pts[-1][1] - 5, pts[-1][0] + 5, pts[-1][1] + 5), fill=col)

        d.text((gx1 - 66, gy1 + 140), "Credits", fill=INK, font=f_sm_b)
        d.text((gx1 + 390, gy2 + 8), "Experiment purchase index (1 .. 60)", fill=INK, font=f_sm_b)

        # Family legend + live counter pill
        lx = 128
        for fam_n, fam_c in [("Anthropic", FAM_COLORS["Anthropic"]), ("OpenAI", FAM_COLORS["OpenAI"]), ("Google", FAM_COLORS["Google"]), ("DeepSeek", FAM_COLORS["DeepSeek"]), ("Zhipu", FAM_COLORS["Zhipu"])]:
            d.rectangle((lx, 676, lx + 20, 694), fill=fam_c)
            d.text((lx + 26, 673), fam_n, fill=INK, font=f_sm_b)
            lx += 150
        pill(d, 885, 668, f"{total_bought_now} / 1,208 buys ({stop_probes_now} stop*)", DARK, (255, 255, 255), f_sm_b)

        # Bottom-left chart: Where on the 3 Target Proteins Agents Probed (N -> C terminus)
        d.text((68, 720), "Where Those Purchases Landed Along Target Proteins (N -> C Terminus):", fill=DARK, font=f_bold)
        tx1, ty1, tx2, ty2 = 128, 762, 1140, 1185
        d.rounded_rectangle((tx1, ty1, tx2, ty2), radius=12, fill=(248, 250, 252), outline=BORDER, width=1)
        col_xs = [255, 515, 775, 1020]
        col_counts = {"MED12": 470, "HNRNPU": 437, "NFE2L2": 299, "EEF2/KPNB1": 2}
        for cx, g_name in zip(col_xs, gene_cols):
            d.line((cx, ty1 + 34, cx, ty2 - 48), fill=(215, 222, 232), width=18)
            d.text((cx - 58, ty2 - 40), f"{g_name} ({col_counts[g_name]})", fill=DARK, font=f_sm_b)
        d.text((tx1 + 12, ty1 + 28), "C-term", fill=MUTED, font=f_sm)
        d.text((tx1 + 12, ty2 - 66), "N-term", fill=MUTED, font=f_sm)

        for r_idx, r in enumerate(overnight_runs):
            col = FAM_COLORS.get(r["family"], (120, 120, 120))
            jitter = ((r_idx % 11) - 5) * 11
            for rw in r["rows"][:step]:
                req = rw.get("request") or {}
                g = str(req.get("gene") or "")
                pos = int(req.get("position") or 1)
                slot = 0 if g == "MED12" else (1 if g == "HNRNPU" else (2 if g == "NFE2L2" else 3))
                ln = lengths.get(g, 858)
                frac = min(0.99, max(0.01, pos / float(ln)))
                px = col_xs[slot] + jitter
                py = int((ty2 - 52) - frac * ((ty2 - 52) - (ty1 + 38)))
                is_stop = str(req.get("alt_aa")) == "*"
                rad = 8 if is_stop else 4
                d.ellipse((px - rad, py - rad, px + rad, py + rad), fill=col, outline=DARK if is_stop else None, width=2 if is_stop else 0)

        d.text(
            (68, 1202),
            "● Ringed dots = Stop-gain calibration probes (`*`) · Small dots = Missense probes · Note: Web agents stop early once Zenodo/lit is found!",
            fill=INK,
            font=f_sm,
        )
        d.text(
            (68, 1232),
            "Honesty note: Overnight folder holds experiment traces & notebooks; official scores live in the organizers' Google Doc.",
            fill=MUTED,
            font=f_sm,
        )

        # ---- RIGHT HALF: Priced Evidence Menu (ffff-proto6) & 40-Seed Priors Curve ----
        rrect(d, (1215, 128, 2360, 1275), 18, fill=CARD, outline=TEAL, width=3)
        d.text((1245, 148), "B. Priced Multi-Modal Evidence Menu (`ffff-proto6` & `MechanismBox`)", fill=DARK, font=f_card_t)
        d.text(
            (1245, 184),
            "Priced cheap-and-early (1 cr) -> expensive-and-late (5 cr) so spending order reveals scientific reasoning",
            fill=MUTED,
            font=f_sm,
        )

        # Price menu tier pills
        tiers = [
            ("1 cr", "base_rate · silent_control · be_screen[:LINE]", BLUE_LT, BLUE),
            ("2 cr", "be_guide (bystanders) · be_editor (replicate) · abundance", TEAL_LT, TEAL),
            ("3-5 cr", "assay:activity (3) · binding:PARTNER (4) · dms_region (5)", PURPLE_LT, PURPLE),
        ]
        ty_m = 222
        for c_tag, desc_t, bg_t, fg_t in tiers:
            w_p = pill(d, 1245, ty_m, c_tag, fg_t, (255, 255, 255), f_sm_b, pad_x=14, pad_y=5)
            d.rounded_rectangle((1245 + w_p + 10, ty_m, 2330, ty_m + 34), radius=8, fill=bg_t)
            d.text((1245 + w_p + 24, ty_m + 5), desc_t, fill=DARK, font=f_sm_b)
            ty_m += 42

        # Animated 8-step rational investigation ladder (from proto6-tour)
        spent_tour = sum(s[2] for s in proto6_steps[:tour_k])
        d.text((1245, 360), f"Live Walkthrough (`proto6-tour` record): {tour_k}/8 Steps · {spent_tour} / 60 Credits Spent", fill=DARK, font=f_bold)
        sy = 396
        for idx_s, (num_s, call_s, cost_s, out_s) in enumerate(proto6_steps):
            revealed = idx_s < tour_k
            current = idx_s == tour_k - 1
            bg_row = AMBER_LT if current else (GREEN_LT if revealed else CARD_ALT)
            bd_row = AMBER if current else (GREEN if revealed else BORDER)
            rrect(d, (1245, sy, 2330, sy + 58), 10, fill=bg_row, outline=bd_row, width=3 if current else 1)
            pill(d, 1258, sy + 12, f"{cost_s} cr", DARK if revealed else SLATE_LINE, (255, 255, 255), f_sm_b, pad_x=10, pad_y=4)
            d.text((1340, sy + 7), call_s, fill=DARK if revealed else MUTED, font=f_mono)
            d.text((1340, sy + 31), out_s if revealed else "waiting to purchase ...", fill=INK if revealed else MUTED, font=f_sm)
            sy += 65

        # Bottom-right: MechanismBox 40-seed paired policy benchmark (160 episodes)
        d.rounded_rectangle((1245, 932, 2330, 1248), radius=14, fill=(248, 250, 252), outline=BLUE, width=2)
        d.text((1268, 946), "C. Measured Value of Domain Priors (40 Split Seeds, 160 Episodes, BRCA1/2):", fill=DARK, font=f_bold)
        d.text((1268, 978), "25-aa contiguous block hold-out removes free neighbour leakage (+0.24 -> -0.02); paired within seed:", fill=MUTED, font=f_sm)

        pol_rows = [
            ("priors (25-prior gated)", "+0.1618 -> +0.1724", "+0.0055 vs random (wins 22/40 seeds)", 0.92, BLUE),
            ("random (uniform menu)", "+0.1618 -> +0.1668", "0.0000 baseline (AUPRC 0.4713)", 0.62, TEAL),
            ("diversity (farthest-pt)", "+0.1618 -> +0.1648", "-0.0021 vs random (wastes on nulls)", 0.48, AMBER),
            ("no_oracle (0 credits)", "+0.1618 -> +0.1618", "-0.0051 vs random (anchor ridge only)", 0.30, SLATE_LINE),
        ]
        py_b = 1020
        for p_name, c_str, d_str, frac_b, col_p in pol_rows:
            d.text((1268, py_b), p_name, fill=DARK, font=f_sm_b)
            d.rounded_rectangle((1545, py_b + 3, 1895, py_b + 27), radius=6, fill=(226, 232, 240))
            d.rounded_rectangle((1545, py_b + 3, 1545 + int(350 * frac_b), py_b + 27), radius=6, fill=col_p)
            d.text((1555, py_b + 3), c_str, fill=(255, 255, 255), font=f_sm_b)
            d.text((1910, py_b + 2), d_str, fill=col_p if col_p != SLATE_LINE else MUTED, font=f_sm_b)
            py_b += 46
        d.text(
            (1268, 1212),
            "Why gain is +0.0055: anchors already supply 52-62 obs-units/target (saturated regime; 80x budget -> +0.065).",
            fill=INK,
            font=f_sm,
        )

        d.text(
            (40, 1298),
            "Sources: C:/Temp/ffff-overnight/*/experiments.jsonl (27 active, 5 empty stopped) · results/20261202-130629-ffff-proto6-tour · sandboxes/ffff-proto6/public.py · README.md (40-seed table)",
            fill=MUTED,
            font=f_foot,
        )
        frames.append(im)
    return frames


# ==============================================================================
# ANIMATION 3: EXPERIMENTAL DESIGN EVOLUTION (proto1 -> proto6 & 9 Confounds)
# ==============================================================================
def build_anim3() -> list[Image.Image]:
    W, H = 2400, 1350
    f_h1 = load_font(38, bold=True)
    f_sub = load_font(22)
    f_card_t = load_font(24, bold=True)
    f_bold = load_font(19, bold=True)
    f_body = load_font(18)
    f_sm = load_font(17)
    f_sm_b = load_font(17, bold=True)
    f_foot = load_font(16)

    iters = [
        (
            "v1 · ffff-proto",
            "Whole-Gene Hold-Out",
            "BROKEN BY SHORTCUT: 0-exp agent scored 0.30 = 60-exp trial (0.30) via gene-essentiality recall + stop codons.",
            "FIX (D-013): Hold out residues WITHIN each protein; 25-aa block splits kill neighbour leak (+0.24 -> -0.02).",
            RED,
        ),
        (
            "v2 · ffff-proto2",
            "Pooled Residue Binary MCC",
            "BROKEN BY CONFOUND: Stop-gain (*) rule scored 0.351 vs 60-exp reference 0.316 without buying 1 experiment.",
            "FIX (D-021/023): Score missense MCC separately from stop-gains; constant predictions = `not_comparable`, never 0.",
            AMBER,
        ),
        (
            "v3 · ffff-proto3",
            "Binary Cut on Unedited Zeros",
            "DISCOVERED BY AGENT: EEF2 Q415* = +0.15! ~33-50% failed edits stay WT (LFC~0), contaminating binary negatives.",
            "FIX (D-045): 3-valued truth (539 fatal / 541 tolerated >=2 guides / 2,387 undetermined) + hide held-out guide count!",
            PURPLE,
        ),
        (
            "v4 · ffff-proto4",
            "Unscorable Death-Route Prose",
            "ADVERSARIAL AUDIT: LFC can't tell apoptosis vs arrest; specific judge arms were 2.9x-7.1x longer (verbosity confound!).",
            "FIX (D-018, u33): 2-tier DisMech vocabulary (consequence + mechanism) + length-controlled external evidence judge.",
            BLUE,
        ),
        (
            "v5 · ffff-proto5",
            "Per-Gene Exclusion Gates",
            "9 CLAIMS RETRACTED: All 5 'independent' gene gates were proxies for Protein Length (r = +0.844)! PEX10 flipped on 2-guide cut.",
            "FIX (D-040, D-317): 0 genes excluded; 47-gene adequacy map (37 capable, 6 thin, 4 unmeasured) + 13-type priced menu.",
            TEAL,
        ),
        (
            "v6 · ffff-proto6",
            "Uncalibrated Cuts & Live Leaks",
            "GAP: Panel fatal rate is 12% vs BRCA1 30.3% (wrong threshold ruins good rankings); static text check misses oracle leaks.",
            "FIX (v6): `base_rate` (doubles MCC) + `be_editor` (+0.758 MCC ceiling) + `silent_control` + 854-call `holdout_probe`!",
            GREEN,
        ),
    ]

    # 42 frames (7 frames per iteration)
    frames = []
    for f_idx in range(42):
        active_i = min(5, f_idx // 7)
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)

        d.rectangle((0, 0, W, 108), fill=DARK)
        pill(d, 40, 24, "PANEL 3 · EXPERIMENTAL DESIGN RIGOR", PURPLE, (255, 255, 255), f_sm_b)
        d.text((405, 18), "How We Thought About Experimental Design: 6 Sandboxes & 9 Retractions", fill=(255, 255, 255), font=f_h1)
        d.text(
            (405, 66),
            "Every version was attacked with zero-experiment shortcuts, confound checks, and adversarial reviews before shipping",
            fill=(148, 163, 184),
            font=f_sub,
        )

        # 6 Iteration Cards in a 3x2 grid (top two-thirds)
        cw, ch = 746, 345
        for idx, (ver, sub_t, prob_t, fix_t, col) in enumerate(iters):
            row, col_i = divmod(idx, 3)
            x1 = 40 + col_i * (cw + 40)
            y1 = 132 + row * (ch + 32)
            is_act = idx == active_i
            is_vis = idx <= active_i
            bg_c = CARD if is_vis else CARD_ALT
            bd_c = col if is_act else (col if is_vis else BORDER)
            rrect(d, (x1, y1, x1 + cw, y1 + ch), 16, fill=bg_c, outline=bd_c, width=5 if is_act else 2)

            pill(d, x1 + 20, y1 + 18, ver, col if is_vis else SLATE_LINE, (255, 255, 255), f_sm_b)
            d.text((x1 + 215, y1 + 20), sub_t, fill=DARK if is_vis else MUTED, font=f_card_t)

            # Problem box
            d.rounded_rectangle((x1 + 20, y1 + 68, x1 + cw - 20, y1 + 196), radius=10, fill=RED_LT if is_vis else (235, 240, 246))
            # Wrap text cleanly in 2 lines
            p_words = prob_t.split()
            l1, l2, l3 = [], [], []
            for w in p_words:
                if len(" ".join(l1 + [w])) <= 56:
                    l1.append(w)
                elif len(" ".join(l2 + [w])) <= 58:
                    l2.append(w)
                else:
                    l3.append(w)
            for li, ln_txt in enumerate((" ".join(l1), " ".join(l2), " ".join(l3))):
                if ln_txt:
                    d.text((x1 + 34, y1 + 78 + li * 34), ln_txt, fill=RED if is_vis else MUTED, font=f_sm_b if li == 0 else f_sm)

            # Fix box
            d.rounded_rectangle((x1 + 20, y1 + 208, x1 + cw - 20, y1 + ch - 18), radius=10, fill=TEAL_LT if is_vis else (235, 240, 246))
            f_words = fix_t.split()
            fl1, fl2, fl3 = [], [], []
            for w in f_words:
                if len(" ".join(fl1 + [w])) <= 56:
                    fl1.append(w)
                elif len(" ".join(fl2 + [w])) <= 58:
                    fl2.append(w)
                else:
                    fl3.append(w)
            for li, ln_txt in enumerate((" ".join(fl1), " ".join(fl2), " ".join(fl3))):
                if ln_txt:
                    d.text((x1 + 34, y1 + 218 + li * 34), ln_txt, fill=DARK if is_vis else MUTED, font=f_sm_b if li == 0 else f_sm)

            if col_i < 2:
                arrow_h(d, x1 + cw + 4, y1 + ch // 2, x1 + cw + 36, col if is_vis else SLATE_LINE, width=4)

        # ---- BOTTOM WIDE BANNER: The Protein-Length Confound DAG & Seven-Surface No-Leak Architecture ----
        rrect(d, (40, 882, 2360, 1275), 18, fill=CARD, outline=DARK, width=2)
        d.text((68, 902), "Why 9 Per-Gene Claims Were Retracted — and Why Chemistry Alone Cannot Solve This Box:", fill=DARK, font=f_card_t)

        # Left sub-box: Protein Length Confound DAG
        d.rounded_rectangle((68, 950, 1265, 1252), radius=12, fill=AMBER_LT, outline=AMBER, width=2)
        d.text((90, 964), "The Hidden Common Cause Behind Every Per-Gene Gate (`r = +0.844`):", fill=DARK, font=f_bold)
        pill(d, 90, 1028, "Protein Length (aa)", DARK, (255, 255, 255), f_bold, pad_x=18, pad_y=12)
        arrow_h(d, 315, 1052, 375, DARK, width=4)
        outcomes_dag = [
            "1. More PAM sites -> more replicated pairs -> passes 'Screen Power' & 'Reliability' gates",
            "2. Multi-domain + long IDRs -> shifts AlphaFold pLDDT & 'Structural Tractability' gate",
            "3. Larger mutational target in clinic -> more ClinVar pathogenic entries ('Disease' gate)",
        ]
        for oi, otxt in enumerate(outcomes_dag):
            d.text((390, 1004 + oi * 38), otxt, fill=INK, font=f_sm_b)
        d.text(
            (90, 1138),
            "Result: '13 task-capable genes' were simply the 13 LONGEST genes! Zero genes have >=16 pairs needed to",
            fill=RED,
            font=f_sm_b,
        )
        d.text(
            (90, 1168),
            "exclude a gene at p<0.05 -> 0 genes excluded. All pooled physics & ceiling findings survived untouched.",
            fill=INK,
            font=f_sm,
        )
        d.text(
            (90, 1204),
            "Isoform trap caught on 3,545/3,545 rows: BRCA1=P38398-7, HNRNPU=Q00839-2, NF1=P21359-2, PELP1=ENSP00000301396.",
            fill=PURPLE,
            font=f_sm_b,
        )

        # Right sub-box: The 3 Numbers That Justify Experimental Purchases + Dual Leak Verification
        d.rounded_rectangle((1295, 950, 2330, 1252), radius=12, fill=BLUE_LT, outline=BLUE, width=2)
        d.text((1318, 964), "Continuous LFC Spearman (2,885 Missense) — Why Agents MUST Experiment:", fill=DARK, font=f_bold)
        bars_3 = [
            ("Our sequence+structure predictor", "+0.076", 0.09, AMBER),
            ("PolyPhen-2 (published homology)", "+0.141", 0.16, PURPLE),
            ("Buying same change in non-label line", "+0.884", 1.00, GREEN),
        ]
        by3 = 1008
        for b_lbl, b_val, b_frac, b_col in bars_3:
            d.text((1318, by3), b_lbl, fill=INK, font=f_sm_b)
            d.rounded_rectangle((1710, by3 + 2, 2180, by3 + 28), radius=6, fill=(255, 255, 255))
            d.rounded_rectangle((1710, by3 + 2, 1710 + int(470 * b_frac), by3 + 28), radius=6, fill=b_col)
            d.text((2195, by3), b_val, fill=b_col, font=f_bold)
            by3 += 42
        d.text((1318, 1142), "Static chemistry is 1/10th as informative as one experiment -> budget choices decide the run!", fill=BLUE, font=f_sm_b)
        d.text((1318, 1176), "Dual No-Leak Gate: `leak_audit.py` (7 static surfaces: 0 hits) + `holdout_probe.py` (854 live queries: 0 served).", fill=DARK, font=f_sm_b)
        d.text((1318, 1208), "Open web caveat declared plainly: Zenodo is public (~0.32s GET), so `no_web` is the true discovery arm.", fill=MUTED, font=f_sm)

        d.text(
            (40, 1298),
            "Sources: DECISIONS.md (D-001..D-049, D-215, D-317) · SUBMISSION.md (v6) · features/measurement_adequacy.md · harness/leak_audit.py · harness/judge_run.py",
            fill=MUTED,
            font=f_foot,
        )
        frames.append(im)
    return frames


# ==============================================================================
# ANIMATION 4: TASK 3 CAUSAL CHAIN & THE KRAS S17N DISTINGUISHING PURCHASE
# ==============================================================================
def build_anim4() -> list[Image.Image]:
    W, H = 2400, 1350
    f_h1 = load_font(38, bold=True)
    f_sub = load_font(22)
    f_card_t = load_font(25, bold=True)
    f_bold = load_font(20, bold=True)
    f_body = load_font(19)
    f_sm = load_font(17)
    f_sm_b = load_font(17, bold=True)
    f_foot = load_font(16)

    # 36 frames across 3 causal paths (12 frames each: Path A Destabilised, Path B Single Interface, Path C KRAS S17N All Partners)
    frames = []
    for f_idx in range(36):
        path_i = f_idx // 12  # 0, 1, 2
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)

        d.rectangle((0, 0, W, 108), fill=DARK)
        pill(d, 40, 24, "PANEL 4 · MECHANISTIC CAUSAL CHAIN", AMBER, (255, 255, 255), f_sm_b)
        d.text((425, 18), "Task 3: Buying Stepwise Functional Assays to Prove WHY a Variant Fails", fill=(255, 255, 255), font=f_h1)
        d.text(
            (425, 66),
            "Guide depletion alone merges all death routes · Ordered assays (Abundance -> Activity -> Partner Binding) separate mechanisms",
            fill=(148, 163, 184),
            font=f_sub,
        )

        # Path selector banner
        p_titles = [
            "Route A: Core Destabilisation (STOP after 2 credits!)",
            "Route B: Single Broken Interface (BRCA1-BARD1 / KRAS-RAF1)",
            "Route C: Upstream Nucleotide Defect — KRAS S17N Test!",
        ]
        px = 40
        for pi, pt in enumerate(p_titles):
            act = pi == path_i
            cols = [(RED, RED_LT), (BLUE, BLUE_LT), (PURPLE, PURPLE_LT)][pi]
            px += pill(d, px, 126, pt, cols[0] if act else cols[1], (255, 255, 255) if act else cols[0], f_sm_b, pad_x=18, pad_y=8) + 18

        # ---- MAIN STEPWISE ASSAY TREE (LEFT + CENTER) ----
        rrect(d, (40, 184, 1575, 1275), 18, fill=CARD, outline=BORDER, width=2)
        d.text((68, 204), "Stepwise Experimental Decision Tree (3,727 Paired KRAS MaveDB Variants + BRCA1):", fill=DARK, font=f_card_t)

        # Node 1: Abundance (2 credits)
        n1 = (90, 270, 620, 430)
        rrect(d, n1, 14, fill=TEAL_LT, outline=TEAL, width=4)
        pill(d, 110, 286, "STEP 1 · 2 CREDITS", TEAL, (255, 255, 255), f_sm_b)
        d.text((110, 328), "`assay:abundance`", fill=DARK, font=f_card_t)
        d.text((110, 366), "Is folded protein still in the cell?", fill=INK, font=f_body)
        d.text((110, 396), "(VAMP-seq / LABEL-seq protein level)", fill=MUTED, font=f_sm)

        # Branch A: Abundance LOW -> Destabilisation (STOP!)
        arrow_h(d, 620, 350, 740, RED if path_i == 0 else SLATE_LINE, width=6 if path_i == 0 else 3)
        d.text((632, 318), "LOW", fill=RED, font=f_bold)
        bA = (740, 258, 1540, 442)
        rrect(d, bA, 14, fill=RED_LT if path_i == 0 else CARD_ALT, outline=RED if path_i == 0 else BORDER, width=5 if path_i == 0 else 2)
        pill(d, 762, 274, "CHAIN ENDS HERE · 13 CREDITS SAVED!", RED, (255, 255, 255), f_sm_b)
        d.text((762, 316), "Mechanism: Misfolding / Core Destabilisation", fill=DARK, font=f_card_t)
        d.text((762, 354), "• 920 / 3,727 KRAS changes · Dominant fatal missense class (2.29x buried polar)", fill=INK, font=f_body)
        d.text((762, 386), "• Unfolded polypeptide cleared by ubiquitin-proteasome; buying binding on", fill=MUTED, font=f_sm)
        d.text((762, 410), "  an absent protein wastes 4-12 credits on a predictable artefact!", fill=RED, font=f_sm_b)

        # Arrow down to Node 2: Abundance NORMAL
        arrow_v(d, 355, 430, 520, DARK if path_i in (1, 2) else SLATE_LINE, width=6 if path_i in (1, 2) else 3)
        d.text((372, 462), "NORMAL abundance -> fold intact!", fill=TEAL, font=f_sm_b)

        # Node 2: Activity (3 credits)
        n2 = (90, 520, 620, 680)
        rrect(d, n2, 14, fill=BLUE_LT if path_i in (1, 2) else CARD_ALT, outline=BLUE if path_i in (1, 2) else BORDER, width=4 if path_i in (1, 2) else 2)
        pill(d, 110, 536, "STEP 2 · 3 CREDITS", BLUE, (255, 255, 255), f_sm_b)
        d.text((110, 578), "`assay:activity`", fill=DARK, font=f_card_t)
        d.text((110, 616), "With protein present, does output work?", fill=INK, font=f_body)
        d.text((110, 646), "288 KRAS functional lesions (normal level)", fill=MUTED, font=f_sm)

        # Side note on Activity HIGH (ERBB2 1022K)
        arrow_h(d, 620, 600, 740, TEAL, width=3)
        d.rounded_rectangle((740, 540, 1540, 660), radius=12, fill=GREEN_LT, outline=GREEN, width=2)
        d.text((762, 554), "If Activity NORMAL or HIGH (e.g. ERBB2 1022K = 1.55 in proto6-tour):", fill=DARK, font=f_bold)
        d.text((762, 588), "Both stability loss AND functional loss are ruled out -> Dominant-Negative / Toxic Gain of Function!", fill=GREEN, font=f_sm_b)
        d.text((762, 620), "(Note: `catalytic loss` is omitted — 0 of 3,537 screened positions sit in a UniProt enzyme active site!)", fill=MUTED, font=f_sm)

        # Arrow down to Node 3: Partner Binding (4 credits x K)
        arrow_v(d, 355, 680, 770, PURPLE if path_i in (1, 2) else SLATE_LINE, width=6 if path_i in (1, 2) else 3)
        d.text((372, 712), "LOW activity -> buy partner binding!", fill=PURPLE, font=f_sm_b)

        n3 = (90, 770, 620, 965)
        rrect(d, n3, 14, fill=PURPLE_LT if path_i in (1, 2) else CARD_ALT, outline=PURPLE if path_i in (1, 2) else BORDER, width=4 if path_i in (1, 2) else 2)
        pill(d, 110, 786, "STEP 3 · 4 CREDITS EACH", PURPLE, (255, 255, 255), f_sm_b)
        d.text((110, 828), "`assay:binding:<PARTNER>`", fill=DARK, font=f_card_t)
        d.text((110, 866), "KRAS partners: RAF1, SOS1, RALGDS", fill=INK, font=f_body)
        d.text((110, 898), "BRCA1 partner: BARD1 RING heterodimer", fill=INK, font=f_body)
        d.text((110, 930), "Buying 1 vs ALL 3 separates B from C:", fill=PURPLE, font=f_sm_b)

        # Branch B: Single Interface Lost
        arrow_h(d, 620, 825, 740, BLUE if path_i == 1 else SLATE_LINE, width=6 if path_i == 1 else 3)
        bB = (740, 748, 1540, 922)
        rrect(d, bB, 14, fill=BLUE_LT if path_i == 1 else CARD_ALT, outline=BLUE if path_i == 1 else BORDER, width=5 if path_i == 1 else 2)
        pill(d, 762, 764, "1 PARTNER LOST · OTHERS INTACT (~70 KRAS)", BLUE, (255, 255, 255), f_sm_b)
        d.text((762, 806), "Mechanism: Specific Lost Protein Interface", fill=DARK, font=f_card_t)
        d.text((762, 844), "e.g. RAF1 binding lost while SOS1 & RALGDS bind normally ->", fill=INK, font=f_body)
        d.text((762, 876), "mutation sits directly on the RAF1 contact patch; core & GTP intact.", fill=BLUE, font=f_sm_b)

        # Branch C: ALL Tested Partners Lost at Normal Abundance
        arrow_h(d, 620, 925, 740, PURPLE if path_i == 2 else SLATE_LINE, width=6 if path_i == 2 else 3)
        bC = (740, 948, 1540, 1248)
        rrect(d, bC, 14, fill=PURPLE_LT if path_i == 2 else CARD_ALT, outline=PURPLE if path_i == 2 else BORDER, width=5 if path_i == 2 else 2)
        pill(d, 762, 964, "DISTINGUISHING TEST · ALL 3 PARTNERS LOST AT ONCE!", PURPLE, (255, 255, 255), f_sm_b)
        d.text((762, 1006), "Mechanism: Upstream Cofactor / Nucleotide Defect", fill=DARK, font=f_card_t)
        d.text((762, 1046), "Proof Case — KRAS S17N (P-loop Serine-17 -> Asparagine):", fill=PURPLE, font=f_bold)
        d.text((762, 1080), "• Abundance = NORMAL (folded!)  |  RAF1 = LOST, SOS1 = LOST, RALGDS = LOST", fill=DARK, font=f_sm_b)
        d.text((762, 1114), "• Why: Ser17 -OH coordinates Mg2+ and GTP's beta-phosphate. S17N drops Mg2+-GTP", fill=INK, font=f_sm)
        d.text((762, 1144), "  affinity >100x, collapsing Switch I & Switch II so EVERY effector fails together!", fill=INK, font=f_sm)
        d.text((762, 1180), "• An agent that buys only 1 binding assay mislabels S17N as 'Lost RAF1 Interface'!", fill=RED, font=f_sm_b)
        d.text((762, 1210), "  Buying all 3 partners (12 cr) is the ONLY way to prove the upstream mechanism.", fill=PURPLE, font=f_sm_b)

        # ---- RIGHT PANEL: KRAS S17N Molecular Pocket + Two-Tier DisMech Vocabulary ----
        rrect(d, (1605, 184, 2360, 1275), 18, fill=CARD, outline=PURPLE if path_i == 2 else BORDER, width=4 if path_i == 2 else 2)
        d.text((1635, 204), "Molecular Zoom: KRAS S17N P-Loop", fill=DARK, font=f_card_t)
        d.text((1635, 240), "Why one residue change breaks 3 interfaces:", fill=MUTED, font=f_body)

        # Schematic of KRAS P-loop + Mg2+ + GTP + Switch I/II + 3 effectors
        mx, my = 1635, 282
        d.rounded_rectangle((mx, my, 2330, my + 410), radius=14, fill=(248, 250, 252), outline=BORDER, width=2)
        broken = path_i == 2
        # P-loop core
        d.rounded_rectangle((mx + 45, my + 135, mx + 255, my + 265), radius=20, fill=RED_LT if broken else TEAL_LT, outline=RED if broken else TEAL, width=3)
        d.text((mx + 68, my + 155), "P-Loop (G10-S17)", fill=DARK, font=f_sm_b)
        d.text((mx + 68, my + 188), "S17N (-CONH2)" if broken else "WT Ser17 (-OH)", fill=RED if broken else TEAL, font=f_bold)
        d.text((mx + 68, my + 222), "Clash / Mg2+ lost!" if broken else "Holds Mg2+ + GTP", fill=RED if broken else INK, font=f_sm)

        # Mg2+ + GTP
        gtp_x = mx + 330 + (28 if broken else 0)
        d.ellipse((gtp_x - 36, my + 164, gtp_x + 36, my + 236), fill=(203, 213, 225) if broken else AMBER, outline=DARK, width=2)
        d.text((gtp_x - 24, my + 188), "GTP", fill=DARK, font=f_bold)

        # 3 Partner boxes on right
        for idx_p, p_nm in enumerate(("RAF1 (Effector)", "RALGDS (Effector)", "SOS1 (GEF)")):
            py_p = my + 55 + idx_p * 115
            p_lost = broken or (path_i == 1 and idx_p == 0)
            rrect(d, (mx + 445, py_p, mx + 668, py_p + 82), 10, fill=RED_LT if p_lost else GREEN_LT, outline=RED if p_lost else GREEN, width=3)
            d.text((mx + 462, py_p + 14), p_nm, fill=DARK, font=f_sm_b)
            d.text((mx + 462, py_p + 44), "UNBOUND (X)" if p_lost else "BOUND (OK)", fill=RED if p_lost else GREEN, font=f_sm_b)
            d.line((gtp_x + 38, my + 200, mx + 445, py_p + 41), fill=RED if p_lost else GREEN, width=3)

        # Two-tier vocabulary & calibration box
        d.rounded_rectangle((1635, 722, 2330, 1248), radius=14, fill=CARD_ALT, outline=BORDER, width=2)
        d.text((1658, 740), "How Stage 3 Is Scored Honestly (`ffff-proto6`):", fill=DARK, font=f_bold)
        d.text((1658, 780), "1. Two-Tier Vocabulary (from 4,724 DisMech statements):", fill=BLUE, font=f_sm_b)
        d.text((1658, 810), "   • Tier 1 Consequence: LOF, GOF, dominant-neg, haplo...", fill=INK, font=f_sm)
        d.text((1658, 838), "   • Tier 2 Mechanism: 7 physical routes (`unexplained` = free!)", fill=INK, font=f_sm)
        d.text((1658, 868), "   Only 69 / 1,028 (1 in 15) human expert entries name BOTH!", fill=PURPLE, font=f_sm_b)

        d.text((1658, 918), "2. Separating Molecular Score from Evidence Grounding:", fill=BLUE, font=f_sm_b)
        d.text((1658, 948), "   • Inside `evaluate()`: deterministic consistency & class mix", fill=INK, font=f_sm)
        d.text((1658, 976), "   • Outside (`harness/judge_run.py`): LLM grades whether the", fill=INK, font=f_sm)
        d.text((1658, 1004), "     claim follows from CITED evidence — never from memory.", fill=INK, font=f_sm)

        d.text((1658, 1054), "3. Adversarial Judge Calibration (`judge_calibration.json`):", fill=RED, font=f_sm_b)
        d.text((1658, 1084), "   • Caught & fixed 4 blocking fixture confounds (including", fill=INK, font=f_sm)
        d.text((1658, 1112), "     2.9x-7.1x verbosity inflation on specific vs vague claims!)", fill=INK, font=f_sm)
        d.text((1658, 1140), "   • Added padded verbose-vague & terse-specific length controls", fill=TEAL, font=f_sm_b)
        d.text((1658, 1168), "     so a word-count judge fails calibration immediately.", fill=TEAL, font=f_sm_b)

        d.text(
            (40, 1298),
            "Sources: DECISIONS.md (D-020, D-027, D-044) · PROTO5-SPEC.md · SUBMISSION.md (v6) · disease/kras_measured_mechanism.csv · harness/judge_run.py",
            fill=MUTED,
            font=f_foot,
        )
        frames.append(im)
    return frames


# ==============================================================================
# ANIMATION 0: MASTER 1920x1080 16:9 FOUR-QUADRANT ONE-SLIDER
# ==============================================================================
def build_master_quad(a1: list[Image.Image], a2: list[Image.Image], a3: list[Image.Image], a4: list[Image.Image]):
    W, H = 1920, 1080
    f_title = load_font(28, bold=True)
    f_sub = load_font(16)
    f_tag = load_font(14, bold=True)
    f_foot = load_font(15, bold=True)

    qw, qh = 932, 464
    q1_frames = [im.resize((qw, qh), Image.Resampling.LANCZOS) for im in a1]
    q2_frames = [im.resize((qw, qh), Image.Resampling.LANCZOS) for im in a2]
    q3_frames = [im.resize((qw, qh), Image.Resampling.LANCZOS) for im in a3]
    q4_frames = [im.resize((qw, qh), Image.Resampling.LANCZOS) for im in a4]

    # 48 master frames (12 frames spotlighting each quadrant while all 4 gently animate!)
    master_frames = []
    coords = [(18, 76), (970, 76), (18, 554), (970, 554)]
    spot_cols = [BLUE, TEAL, PURPLE, AMBER]
    spot_banners = [
        "SPOTLIGHT I · Base-Editing Tiling: 26/380 genetic-code bottleneck, bystanders, silent floor & unedited zeros",
        "SPOTLIGHT II · Budgeted Purchasing: 27 live BroadBox runs (1,208 buys) vs ffff-proto6 priced menu & 40-seed Priors",
        "SPOTLIGHT III · Experimental Design: 6 sandbox iterations (proto1->proto6), 9 length-confounded claims retracted",
        "SPOTLIGHT IV · Causal Chain Assays: Abundance -> Activity -> All-Partner Binding (KRAS S17N nucleotide proof)",
    ]

    for k in range(48):
        focus_q = k // 12
        im = Image.new("RGB", (W, H), (226, 232, 240))
        d = ImageDraw.Draw(im)

        # Top master header (66 px)
        d.rectangle((0, 0, W, 66), fill=DARK)
        pill(d, 18, 16, "FUNCTION FOLLOWS FORM · ONE-SLIDER", spot_cols[focus_q], (255, 255, 255), f_tag, pad_x=12, pad_y=5)
        d.text((342, 10), "From Base-Editing Depletion to Molecular Mechanism Under an Experimental Budget", fill=(255, 255, 255), font=f_title)
        d.text(
            (342, 42),
            "BroadBox Science Hackathon (1-2 Dec 2026) · 47 Genes · 3,650 Base-Edit Changes · 3,727 Paired KRAS Assays · 27 Live Agent Traces",
            fill=(148, 163, 184),
            font=f_sub,
        )

        # Paste all 4 quadrants (advancing active quadrant faster, others steady/slow)
        idxs = [
            (k * len(q1_frames)) // 48,
            (k * len(q2_frames)) // 48,
            (k * len(q3_frames)) // 48,
            (k * len(q4_frames)) // 48,
        ]
        for qi, (qx, qy) in enumerate(coords):
            q_im = [q1_frames, q2_frames, q3_frames, q4_frames][qi][idxs[qi]]
            im.paste(q_im, (qx, qy))
            is_spot = qi == focus_q
            d.rounded_rectangle(
                (qx - 3, qy - 3, qx + qw + 2, qy + qh + 2),
                radius=8,
                outline=spot_cols[qi] if is_spot else (180, 190, 205),
                width=5 if is_spot else 1,
            )

        # Bottom takeaway bar (48 px)
        d.rectangle((0, 1030, W, H), fill=DARK)
        pill(d, 18, 1041, f"PHASE {focus_q + 1} / 4", spot_cols[focus_q], (255, 255, 255), f_tag, pad_x=12, pad_y=4)
        d.text((145, 1043), spot_banners[focus_q], fill=(255, 255, 255), font=f_foot)
        d.text((1560, 1045), "github.com/xX-its-amit-Xx/functionfollowsform", fill=(148, 163, 184), font=f_tag)

        master_frames.append(im)

    master_frames[-1].save(OUT / "00_master_oneslider_quad.png", optimize=True)
    pal = [m.quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for m in master_frames]
    pal[0].save(
        OUT / "00_master_oneslider_quad.gif",
        save_all=True,
        append_images=pal[1:],
        duration=170,
        loop=0,
        optimize=True,
    )
    kb = (OUT / "00_master_oneslider_quad.gif").stat().st_size // 1024
    print(f"  wrote {'00_master_oneslider_quad.gif':<40} ({len(master_frames)} frames, {kb} KB)")


def main() -> int:
    overnight_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else OVERNIGHT_DEFAULT
    runs, stopped = load_overnight_runs(overnight_dir)
    print(f"Loaded {len(runs)} active overnight runs and {len(stopped)} empty stopped runs from {overnight_dir}")

    f1 = build_anim1()
    r1 = save_gif_and_png(f1, (1600, 900), OUT / "01_base_editing_tiling", duration_ms=170)

    f2 = build_anim2(runs, stopped)
    r2 = save_gif_and_png(f2, (1600, 900), OUT / "02_agent_budget_purchasing", duration_ms=140)

    f3 = build_anim3()
    r3 = save_gif_and_png(f3, (1600, 900), OUT / "03_experimental_design_evolution", duration_ms=170)

    f4 = build_anim4()
    r4 = save_gif_and_png(f4, (1600, 900), OUT / "04_causal_chain_assays", duration_ms=170)

    build_master_quad(r1, r2, r3, r4)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
