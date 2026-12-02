"""Build Dark-Ground Minimalist Podium Animations following presentation-maker.md (David JP Phillips rules).

Rules enforced on every frame:
  - Throughline (<15 words, present tense): "Chemistry guesses a tenth of one experiment — so what agents buy IS reasoning."
  - Dark background (#090D16) so attention stays on the speaker and ONE bright focal element
  - <= 6 objects on screen at once; inactive objects dimmed (#1E293B / #475569), active object glowing (#38BDF8 / #F59E0B)
  - Zero full sentences on screen; giant numberssteer the eye by size & contrast

Outputs in slides/:
  podium_00_oneslider_dark.gif     1920x1080 4-beat dark one-slider (<=5 objects, spotlighting 1 quadrant at a time)
  podium_01_tiling_dark.gif        1600x900  PAM tiling, R-loop C->T, 26/380 swaps, unedited zeros
  podium_02_budget_dark.gif        1600x900  27 runs (no_web 60cr vs web 26cr) & 1->5cr menu ladder
  podium_03_design_dark.gif        1600x900  v1->v6 shortcuts closed & +0.076 vs +0.884 contrast
  podium_04_chain_s17n_dark.gif    1600x900  Abundance -> Activity -> KRAS S17N 3-partner proof
"""
from __future__ import annotations

from pathlib import Path
import sys
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "slides"

BG = (9, 13, 22)
PANEL = (17, 24, 39)
DIM_PANEL = (13, 19, 31)
DIM_BORDER = (30, 41, 59)
DIM_TEXT = (71, 85, 105)
MUTED = (148, 163, 184)
WHITE = (248, 250, 252)
ACCENT = (56, 189, 248)      # Electric sky cyan (single primary accent)
ACCENT_GLOW = (14, 116, 144)
WARM = (251, 191, 36)        # Amber highlight for warnings / focal contrast
CORAL = (248, 113, 113)


def font(size: int, bold: bool = False, mono: bool = False):
    win = Path("C:/Windows/Fonts")
    names = (
        ["consolab.ttf" if bold else "consola.ttf"]
        if mono
        else ["segoeuib.ttf" if bold else "segoeui.ttf", "arialbd.ttf" if bold else "arial.ttf"]
    )
    for n in names:
        if (win / n).is_file():
            return ImageFont.truetype(str(win / n), size=size)
    return ImageFont.load_default()


def save_dark_gif(frames: list[Image.Image], name: str, duration_ms: int = 220):
    OUT.mkdir(parents=True, exist_ok=True)
    frames[-1].save(OUT / f"{name}.png", optimize=True)
    pal_ref = frames[-1].quantize(colors=192, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    pals = [f.quantize(palette=pal_ref, dither=Image.Dither.NONE) for f in frames]
    pals[0].save(OUT / f"{name}.gif", save_all=True, append_images=pals[1:], duration=duration_ms, loop=0, optimize=True)
    print(f"  wrote {name + '.gif':<36} ({len(frames)} frames, {(OUT / f'{name}.gif').stat().st_size // 1024} KB)")


def card(d: ImageDraw.ImageDraw, box, active: bool, accent=ACCENT):
    d.rounded_rectangle(
        box,
        radius=22,
        fill=PANEL if active else DIM_PANEL,
        outline=accent if active else DIM_BORDER,
        width=4 if active else 2,
    )


# 1. PODIUM 01: Base-Editing Tiling (4 focal objects, 1 lit per beat)
def build_podium_01() -> list[Image.Image]:
    W, H = 1600, 900
    f_giant = font(84, bold=True)
    f_big = font(42, bold=True)
    f_lbl = font(24, bold=True)
    f_sub = font(20)
    f_mono = font(26, bold=True, mono=True)
    frames = []
    boxes = [(60, 140, 775, 485), (825, 140, 1540, 485), (60, 520, 775, 845), (825, 520, 1540, 845)]

    for k in range(32):
        beat = k // 8
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        d.text((60, 44), "BASE-EDITING TILING · FOUR LIMITS", fill=ACCENT, font=f_lbl)
        d.text((530, 44), "Hanna 2021 · 47 Genes · CBE (C -> T)", fill=DIM_TEXT, font=f_sub)

        # Obj 1: PAM Tiling Sparsity
        a = beat == 0
        card(d, boxes[0], a)
        d.text((100, 175), "7.6%", fill=ACCENT if a else DIM_TEXT, font=f_giant)
        d.text((340, 205), "BRCA1 RESIDUES\nREACHED BY PAM", fill=WHITE if a else DIM_TEXT, font=f_lbl)
        for i, xp in enumerate([110, 195, 310, 465, 590, 700]):
            d.rectangle((xp, 355, xp + 14, 425), fill=ACCENT if a else DIM_BORDER)
        d.line((100, 390, 725, 390), fill=WHITE if a else DIM_BORDER, width=4)
        d.text((100, 440), "142 / 1,863 aa · 84% single-guide", fill=MUTED if a else DIM_TEXT, font=f_sub)

        # Obj 2: 26 / 380 Codon Bottleneck
        a = beat == 1
        card(d, boxes[1], a)
        d.text((865, 175), "26 / 380", fill=ACCENT if a else DIM_TEXT, font=f_giant)
        d.text((1235, 205), "MISSENSE SWAPS\nREACHABLE", fill=WHITE if a else DIM_TEXT, font=f_lbl)
        d.rounded_rectangle((865, 345, 1500, 395), radius=10, fill=DIM_BORDER)
        d.rounded_rectangle((865, 345, 865 + int(635 * (26 / 380)), 395), radius=10, fill=ACCENT if a else DIM_TEXT)
        d.text((865, 425), "E -> K sole charge flip · 0 Prolines", fill=WARM if a else DIM_TEXT, font=f_mono)

        # Obj 3: Bystanders & Silent Floor
        a = beat == 2
        card(d, boxes[2], a, WARM)
        d.text((100, 555), "41.2%", fill=WARM if a else DIM_TEXT, font=f_giant)
        d.text((375, 585), "GUIDES CARRY\nBYSTANDERS", fill=WHITE if a else DIM_TEXT, font=f_lbl)
        d.text((100, 710), "5'- G A C [T] T T [T] · TGG", fill=WARM if a else DIM_TEXT, font=f_mono)
        d.text((100, 768), "L51F co-edits L52F · 18.6% BRCA1 silent < cut", fill=MUTED if a else DIM_TEXT, font=f_sub)

        # Obj 4: Unedited Zeros -> 3-Valued Label
        a = beat == 3
        card(d, boxes[3], a, CORAL)
        d.text((865, 555), "LFC ~ 0", fill=CORAL if a else DIM_TEXT, font=f_giant)
        d.text((1215, 585), "TOLERATED OR\nNEVER EDITED", fill=WHITE if a else DIM_TEXT, font=f_lbl)
        d.text((865, 715), "EEF2 Q415* = +0.15   |   CD81 Q88* = +0.20", fill=WHITE if a else DIM_TEXT, font=f_mono)
        d.text((865, 768), "3-Valued Fix · Replicate Ceiling MCC +0.758", fill=ACCENT if a else DIM_TEXT, font=f_sub)

        frames.append(im)
    save_dark_gif(frames, "podium_01_tiling_dark")
    return frames


# 2. PODIUM 02: Budgeted Purchasing (27 Overnight Runs vs Priced Menu)
def build_podium_02() -> list[Image.Image]:
    W, H = 1600, 900
    f_giant = font(78, bold=True)
    f_big = font(34, bold=True)
    f_lbl = font(24, bold=True)
    f_sub = font(20)
    f_mono = font(21, bold=True, mono=True)

    ladder = [
        ("1 cr", "base_rate · silent_control", "Calibrate cut (30.3% vs 12%)", ACCENT),
        ("1 cr", "be_screen[:CELL_LINE]", "Line-specific depletion", ACCENT),
        ("2 cr", "be_guide · be_editor", "Unmask L52F bystander & replicate", WARM),
        ("2-3 cr", "assay:abundance -> activity", "Fold intact? Output intact?", ACCENT),
        ("4-5 cr", "binding:PARTNER · dms_region", "Which interface? Full 19-aa DMS", CORAL),
    ]
    frames = []
    for k in range(35):
        step = min(60, int(round((k / 27.0) * 60)))
        active_tier = min(4, int((k / 28.0) * 5))
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        d.text((60, 44), "60-CREDIT EXPERIMENTAL BUDGET", fill=ACCENT, font=f_lbl)
        d.text((535, 44), f"27 Live Overnight Runs · Step {step} / 60", fill=MUTED, font=f_sub)

        # Left Object: no_web (60 cr) vs web (26 cr)
        card(d, (60, 130, 750, 845), step < 45)
        d.text((100, 168), "1,208", fill=ACCENT, font=f_giant)
        d.text((355, 192), "REAL PURCHASES\nACROSS 27 RUNS", fill=WHITE, font=f_lbl)

        # Two giant contrasting progress bars (<= 6 objects!)
        nw_cur = min(60, step)
        wb_cur = min(26, step)
        d.text((100, 355), f"no_web (13 runs) · median {nw_cur} / 60 cr", fill=WHITE, font=f_lbl)
        d.rounded_rectangle((100, 398, 705, 446), radius=12, fill=DIM_BORDER)
        if nw_cur > 0:
            d.rounded_rectangle((100, 398, 100 + int(605 * (nw_cur / 60.0)), 446), radius=12, fill=ACCENT)

        d.text((100, 505), f"web (14 runs) · median {wb_cur} / 60 cr", fill=WARM, font=f_lbl)
        d.rounded_rectangle((100, 548, 705, 596), radius=12, fill=DIM_BORDER)
        if wb_cur > 0:
            d.rounded_rectangle((100, 548, 100 + int(605 * (wb_cur / 60.0)), 596), radius=12, fill=WARM)

        d.text((100, 665), "MED12: 470  ·  HNRNPU: 437  ·  NFE2L2: 299", fill=MUTED, font=f_mono)
        d.text((100, 715), "219 stop-gain (*) calibration probes", fill=ACCENT, font=f_sub)
        d.text((100, 765), "40-Seed Priors: +0.1724 vs Random +0.1668", fill=MUTED, font=f_sub)

        # Right Object: 5-Tier Priced Evidence Menu (ffff-proto6)
        card(d, (790, 130, 1540, 845), step >= 45, WARM)
        d.text((830, 168), "PRICED EVIDENCE LADDER (v6)", fill=WHITE, font=f_big)
        y = 250
        for idx_t, (cr_t, nm_t, why_t, col_t) in enumerate(ladder):
            lit = idx_t == active_tier
            done = idx_t < active_tier
            d.rounded_rectangle(
                (830, y, 1500, y + 98),
                radius=14,
                fill=(26, 38, 58) if lit else DIM_PANEL,
                outline=col_t if lit else (ACCENT_GLOW if done else DIM_BORDER),
                width=3 if lit else 1,
            )
            d.text((854, y + 16), cr_t, fill=col_t if (lit or done) else DIM_TEXT, font=f_lbl)
            d.text((965, y + 16), nm_t, fill=WHITE if (lit or done) else DIM_TEXT, font=f_mono)
            d.text((965, y + 54), why_t, fill=MUTED if (lit or done) else DIM_TEXT, font=f_sub)
            y += 114

        frames.append(im)
    save_dark_gif(frames, "podium_02_budget_dark", duration_ms=170)
    return frames


# 3. PODIUM 03: Experimental Design Contrast (+0.076 Chemistry vs +0.884 Experiment & v1->v6)
def build_podium_03() -> list[Image.Image]:
    W, H = 1600, 900
    f_giant = font(86, bold=True)
    f_big = font(36, bold=True)
    f_lbl = font(24, bold=True)
    f_sub = font(20)
    f_mono = font(22, bold=True, mono=True)

    steps_v = [
        ("v1", "Whole-gene holdout", "0-exp = 0.30 -> Residue split"),
        ("v2", "Stop-gain confound", "0.351 free -> Missense-only MCC"),
        ("v3", "Unedited WT zeros", "EEF2* +0.15 -> 3-valued truth"),
        ("v4", "Judge verbosity 7x", "Length-matched judge controls"),
        ("v5", "Length gate r=+0.84", "9 claims retracted -> 0 excluded"),
        ("v6", "Threshold & leaks", "base_rate + 854 holdout probes"),
    ]
    frames = []
    for k in range(36):
        vi = k // 6
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        d.text((60, 44), "EXPERIMENTAL DESIGN · SIX ITERATIONS", fill=ACCENT, font=f_lbl)
        d.text((590, 44), "9 Per-Gene Confounds Retracted · 0 Leaks", fill=MUTED, font=f_sub)

        # Top Contrast Object: Why Chemistry Cannot Shortcut This Box (+0.076 vs +0.884)
        card(d, (60, 125, 1540, 415), vi >= 4)
        d.text((100, 155), "+0.076", fill=CORAL, font=f_giant)
        d.text((100, 265), "STATIC CHEMISTRY\nPREDICTOR (SPEARMAN)", fill=MUTED, font=f_lbl)

        d.text((620, 195), "vs", fill=DIM_TEXT, font=f_big)

        d.text((760, 155), "+0.884", fill=ACCENT, font=f_giant)
        d.text((1130, 175), "ONE EXPERIMENT\nIN ANOTHER LINE", fill=WHITE, font=f_big)
        d.text((760, 295), "10x gap -> Agents MUST buy experiments · Length r = +0.844 explained all 5 gene gates", fill=WARM, font=f_sub)

        # Bottom 6 compact pills (1 lit at a time)
        cw = 472
        for idx, (tag, prob, fix) in enumerate(steps_v):
            r_i, c_i = divmod(idx, 3)
            x1 = 60 + c_i * (cw + 32)
            y1 = 455 + r_i * 195
            lit = idx == vi
            card(d, (x1, y1, x1 + cw, y1 + 172), lit, WARM if lit else ACCENT)
            d.text((x1 + 24, y1 + 20), f"{tag} · {prob}", fill=WARM if lit else (WHITE if idx < vi else DIM_TEXT), font=f_lbl)
            d.text((x1 + 24, y1 + 78), fix, fill=ACCENT if lit else (MUTED if idx < vi else DIM_TEXT), font=f_mono)

        frames.append(im)
    save_dark_gif(frames, "podium_03_design_dark")
    return frames


# 4. PODIUM 04: Causal Chain & KRAS S17N 3-Partner Proof
def build_podium_04() -> list[Image.Image]:
    W, H = 1600, 900
    f_giant = font(74, bold=True)
    f_big = font(34, bold=True)
    f_lbl = font(24, bold=True)
    f_sub = font(20)
    f_mono = font(23, bold=True, mono=True)

    frames = []
    for k in range(36):
        mode = k // 12  # 0: Destabilised (2cr), 1: Single Interface (9cr), 2: KRAS S17N (17cr)
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        d.text((60, 44), "TASK 3 · BUYING THE CAUSAL CHAIN", fill=ACCENT, font=f_lbl)
        titles = ["ROUTE 1: UNFOLDED CORE (STOP AT 2 CR)", "ROUTE 2: SINGLE LOST INTERFACE", "ROUTE 3: KRAS S17N NUCLEOTIDE LOSS"]
        d.text((545, 44), titles[mode], fill=WARM, font=f_lbl)

        # 3 Sequential Nodes Across Middle (<= 5 objects total!)
        # Node 1: Abundance (2 cr)
        card(d, (60, 150, 500, 560), mode == 0, CORAL if mode == 0 else ACCENT)
        d.text((95, 185), "1 · ABUNDANCE", fill=MUTED, font=f_lbl)
        d.text((95, 240), "LOW" if mode == 0 else "NORMAL", fill=CORAL if mode == 0 else ACCENT, font=f_giant)
        d.text((95, 365), "2 CREDITS", fill=WHITE, font=f_mono)
        d.text((95, 425), "920 KRAS destabilised\nSTOP & save 15 cr!" if mode == 0 else "Fold intact ->\nproceed to Step 2", fill=WARM if mode == 0 else MUTED, font=f_sub)

        # Node 2: Activity (3 cr)
        card(d, (560, 150, 1000, 560), mode in (1, 2), ACCENT)
        d.text((595, 185), "2 · ACTIVITY", fill=MUTED if mode > 0 else DIM_TEXT, font=f_lbl)
        d.text((595, 240), "—" if mode == 0 else "LOST", fill=DIM_TEXT if mode == 0 else CORAL, font=f_giant)
        d.text((595, 365), "3 CREDITS", fill=WHITE if mode > 0 else DIM_TEXT, font=f_mono)
        d.text((595, 425), "Skipped (protein gone)" if mode == 0 else "288 KRAS lesions ->\nbuy partner binding", fill=MUTED if mode > 0 else DIM_TEXT, font=f_sub)

        # Node 3: 3-Partner Binding (4 cr x 3)
        card(d, (1060, 150, 1540, 560), mode in (1, 2), WARM if mode == 2 else ACCENT)
        d.text((1095, 185), "3 · PARTNERS (4 CR)", fill=MUTED if mode > 0 else DIM_TEXT, font=f_lbl)
        p_states = [
            ("RAF1", "—" if mode == 0 else "LOST", CORAL if mode > 0 else DIM_TEXT),
            ("SOS1", "—" if mode == 0 else ("OK" if mode == 1 else "LOST"), ACCENT if mode == 1 else (CORAL if mode == 2 else DIM_TEXT)),
            ("RALGDS", "—" if mode == 0 else ("OK" if mode == 1 else "LOST"), ACCENT if mode == 1 else (CORAL if mode == 2 else DIM_TEXT)),
        ]
        py = 255
        for pn, pv, pc in p_states:
            d.text((1095, py), f"{pn:<8}", fill=WHITE if mode > 0 else DIM_TEXT, font=f_mono)
            d.text((1310, py), pv, fill=pc, font=f_big)
            py += 82

        # Bottom Verdict Bar (1 object)
        card(d, (60, 610, 1540, 845), True, WARM if mode == 2 else ACCENT)
        if mode == 0:
            d.text((100, 650), "VERDICT: MISFOLDING / CORE DESTABILISATION (2.29x ENRICHED)", fill=CORAL, font=f_big)
            d.text((100, 725), "2 credits spent · Buying binding on a degraded protein wastes budget", fill=WHITE, font=f_sub)
        elif mode == 1:
            d.text((100, 650), "VERDICT: SINGLE LOST INTERFACE (~70 KRAS · BRCA1-BARD1)", fill=ACCENT, font=f_big)
            d.text((100, 725), "RAF1 lost while SOS1 & RALGDS bind -> contact residue mutated, Mg2+-GTP intact", fill=WHITE, font=f_sub)
        else:
            d.text((100, 650), "KRAS S17N PROOF: ALL 3 PARTNERS LOST AT NORMAL ABUNDANCE", fill=WARM, font=f_big)
            d.text((100, 725), "Ser17 -OH coordinates Mg2+ + GTP beta-phosphate -> buying 1 partner mislabels as RAF1!", fill=WHITE, font=f_sub)
            d.text((100, 770), "2-Tier DisMech: only 69 / 1,028 expert records name consequence + mechanism", fill=MUTED, font=f_sub)

        frames.append(im)
    save_dark_gif(frames, "podium_04_chain_s17n_dark")
    return frames


# 0. PODIUM 00: Master 1920x1080 Dark One-Slider (Spotlights 1 quadrant at 100%, dims other 3 to 35%!)
def build_podium_master(p1, p2, p3, p4):
    W, H = 1920, 1080
    f_h1 = font(30, bold=True)
    f_tag = font(18, bold=True)
    qw, qh = 924, 468
    qs = [[im.resize((qw, qh), Image.Resampling.LANCZOS) for im in seq] for seq in (p1, p2, p3, p4)]
    coords = [(24, 84), (972, 84), (24, 568), (972, 568)]
    throughline = "THROUGHLINE: Chemistry guesses a tenth of one experiment (+0.076 vs +0.884) — so what agents buy IS reasoning."

    frames = []
    for k in range(48):
        spot = k // 12
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        d.text((28, 26), "FUNCTION FOLLOWS FORM", fill=ACCENT, font=f_h1)
        d.text((465, 31), throughline, fill=WHITE, font=f_tag)

        for qi, (qx, qy) in enumerate(coords):
            seq = qs[qi]
            frame_q = seq[(k * len(seq)) // 48]
            if qi != spot:
                # Dim inactive quadrants to steer eye to the ONE lit quadrant (Phillips rule!)
                frame_q = Image.blend(frame_q, Image.new("RGB", (qw, qh), BG), alpha=0.58)
            im.paste(frame_q, (qx, qy))
            d.rounded_rectangle(
                (qx - 2, qy - 2, qx + qw + 2, qy + qh + 2),
                radius=14,
                outline=ACCENT if qi == spot else DIM_BORDER,
                width=4 if qi == spot else 1,
            )

        d.text((28, 1046), f"BEAT {spot + 1} / 4  ·  BroadBox Science Hackathon (1-2 Dec 2026)  ·  github.com/xX-its-amit-Xx/functionfollowsform", fill=MUTED, font=f_tag)
        frames.append(im)

    save_dark_gif(frames, "podium_00_oneslider_dark", duration_ms=200)


def main() -> int:
    p1 = build_podium_01()
    p2 = build_podium_02()
    p3 = build_podium_03()
    p4 = build_podium_04()
    build_podium_master(p1, p2, p3, p4)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

