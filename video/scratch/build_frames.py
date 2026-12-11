#!/usr/bin/env python3
"""Build the BrakeCheck demo beat images (1920x1080) with PIL.

One image per narration sentence: the beat's visual stays constant,
the caption band shows that sentence only. All terminal text is
verbatim from the live demo run in scratch/demo-writeback.txt
(exit 0, 2026-12-10). No invented numbers.
"""
import json, textwrap
from PIL import Image, ImageDraw, ImageFont

W, H = 1920, 1080
BG = (11, 18, 32)
PANEL = (16, 26, 46)
BORDER = (42, 59, 92)
WHITE = (255, 255, 255)
MUTED = (148, 163, 184)
GREEN = (74, 222, 128)
RED = (248, 113, 113)
TEAL = (45, 212, 191)
AMBER = (251, 191, 36)

F_SANS = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
F_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
F_MONO = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"

def font(path, size):
    return ImageFont.truetype(path, size)

def wrap(draw, text, fnt, max_w):
    words = text.split()
    lines, cur = [], ""
    for w in words:
        trial = (cur + " " + w).strip()
        if draw.textlength(trial, font=fnt) <= max_w:
            cur = trial
        else:
            if cur:
                lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return lines

def base(beat_label, heading):
    img = Image.new("RGB", (W, H), BG)
    d = ImageDraw.Draw(img)
    d.text((80, 48), beat_label, font=font(F_BOLD, 34), fill=MUTED)
    d.text((80, 100), heading, font=font(F_BOLD, 64), fill=WHITE)
    d.line([(80, 190), (1840, 190)], fill=BORDER, width=2)
    return img, d

def caption(img, d, text):
    # Bottom band: thin rule, then the sentence, up to 2 lines.
    d.line([(80, 872), (1840, 872)], fill=BORDER, width=2)
    fnt = font(F_SANS, 40)
    lines = wrap(d, text, fnt, 1760)
    assert len(lines) <= 2, f"caption too long ({len(lines)} lines): {text!r}"
    y = 900
    for ln in lines:
        d.text((80, y), ln, font=fnt, fill=WHITE)
        y += 56

def panel(d, x0=80, y0=230, x1=1840, y1=840):
    d.rounded_rectangle([x0, y0, x1, y1], radius=18, fill=PANEL, outline=BORDER, width=2)

def mono_lines(d, lines, x=120, y=270, size=32, gap=48):
    """lines: list of (text, color). Returns nothing."""
    fnt = font(F_MONO, size)
    for text, color in lines:
        # wrap long mono lines at a char count that fits the panel
        max_chars = int((1840 - 120 - 40) / (size * 0.60))
        parts = textwrap.wrap(text, width=max_chars) if len(text) > max_chars else [text]
        for part in parts:
            d.text((x, y), part, font=fnt, fill=color)
            y += gap
    return y

def big_center(d, text, y, size, color):
    fnt = font(F_BOLD, size)
    w = d.textlength(text, font=fnt)
    d.text(((W - w) / 2, y), text, font=fnt, fill=color)

SENT = json.load(open("scratch/sentences.json"))  # list of [beat, text]

def build(idx, beat, text):
    label = {
        "b1": "BRAKECHECK  |  1 OF 10",
        "bi": "BRAKECHECK  |  2 OF 10  INSTALL",
        "bh": "BRAKECHECK  |  3 OF 10  THE COMMANDS",
        "b2": "BRAKECHECK  |  4 OF 10  LOAD",
        "b3": "BRAKECHECK  |  5 OF 10  THE PATH",
        "b4": "BRAKECHECK  |  6 OF 10  THE PUSHBACK",
        "b5": "BRAKECHECK  |  7 OF 10  THE CLAIM CHECK",
        "b6": "BRAKECHECK  |  8 OF 10  THE LADDER",
        "b7": "BRAKECHECK  |  9 OF 10  THE LIMIT",
        "b8": "BRAKECHECK  |  10 OF 10",
    }[beat]
    heading = {
        "b1": "BrakeCheck",
        "bi": "Install",
        "bh": "Four commands",
        "b2": "70,389 edges, one paper each",
        "b3": "The path: two hops",
        "b4": "The pushback",
        "b5": "The claim check",
        "b6": "The ladder",
        "b7": "One honest limit",
        "b8": "Try it yourself",
    }[beat]
    img, d = base(label, heading)
    if beat == "bi":
        panel(d)
        mono_lines(d, [
            ("$ git clone https://github.com/bionicles/brakecheck", WHITE),
            ("$ cd brakecheck", WHITE),
            ("$ cargo install --path crates/brakecheck-cli", WHITE),
            ("", WHITE),
            ("brakecheck-cli is now on your path.", GREEN),
        ], size=33, gap=62)
    elif beat == "bh":
        # Verbatim top-level help, captured from the shipped binary
        # into scratch/help.txt (brakecheck-cli --help). Not retyped.
        panel(d)
        help_lines = open("scratch/help.txt").read().splitlines()
        colored = []
        for ln in help_lines:
            if ln.startswith("BrakeCheck:"):
                colored.append((ln, TEAL))
            elif ln in ("Commands:", "Options:"):
                colored.append((ln, TEAL))
            else:
                colored.append((ln, WHITE))
        mono_lines(d, colored, y=252, size=24, gap=34)
    elif beat == "b1":
        big_center(d, "What connects,", 320, 110, WHITE)
        big_center(d, "and what fights back.", 450, 110, TEAL)
        big_center(d, "A drug story, checked against the wiring.", 640, 44, MUTED)
    elif beat == "b2":
        big_center(d, "70,389  signed gene connections", 300, 84, GREEN)
        big_center(d, "7,093  genes", 420, 84, WHITE)
        big_center(d, "Each edge backed by a published paper.", 560, 44, MUTED)
        big_center(d, "Loaded into Relate, the embedded database from Neo4j.", 640, 44, MUTED)
    elif beat == "b3":
        panel(d)
        mono_lines(d, [
            ("$ ./target/release/brakecheck-cli check --drug DUPILUMAB --readout STAT6", MUTED),
            ("", WHITE),
            ("Q1 THE PATH", TEAL),
            ("IL4R -ACTIVATES[PMID:8609418]-> JAK2 -ACTIVATES[PMID:10776786]-> STAT6", WHITE),
            ("(2 hops, paper on every hop)", GREEN),
            ("", WHITE),
            ("IL4R  ->  JAK2  ->  STAT6", GREEN),
        ], size=33, gap=62)
    elif beat == "b4":
        panel(d)
        mono_lines(d, [
            ("Q2 THE PUSHBACK", TEAL),
            ("23 INHIBITS edges touch the path nodes;", WHITE),
            ("14 land directly on a path node:", WHITE),
            ("", WHITE),
            ("CBL -INHIBITS[PMID:28676638]-> JAK2", RED),
            ("PTPN1 -INHIBITS[PMID:22156494]-> STAT6", RED),
            ("MAPK1 -INHIBITS[PMID:16705159]-> JAK2", RED),
            ("PTPRJ -INHIBITS[PMID:28912580]-> JAK2", RED),
        ], size=33, gap=58)
    elif beat == "b5":
        panel(d)
        mono_lines(d, [
            ("Q3 THE CLAIM CHECK", TEAL),
            ("claim: 'DUPILUMAB works through JAK2 to reach STAT6' -> supported (already recorded in the graph; direct 2 hops, through JAK2 2 hops)", GREEN),
            ("", WHITE),
            ("claim: 'DUPILUMAB works through GATA3 to reach STAT6' -> contradicted (already recorded in the graph; direct 2 hops, through GATA3 7 hops)", RED),
        ], size=31, gap=56)
    elif beat == "b6":
        panel(d)
        mono_lines(d, [
            ("LADDER  (Pearl's rungs 2 and 3)", TEAL),
            ("Rung 2 (doing): block IL4R -> STAT6 goes DOWN", WHITE),
            ("  via IL4R -> JAK2 -> STAT6 (sign -1)", GREEN),
            ("", WHITE),
            ("Rung 3 (imagining): delete JAK2 -> STAT6 and the call is UNCHANGED", WHITE),
            ("  a backup route carries it: IL4R -> IRS1 -> PTPN1 -> STAT6", GREEN),
        ], size=31, gap=58)
    elif beat == "b7":
        panel(d)
        mono_lines(d, [
            ("Honest caveat: look one hop further out and it turns", WHITE),
            ("AMBIGUOUS -- a longer detour pushes the other way.", AMBER),
            ("The prediction holds only where the paths agree.", WHITE),
            ("", WHITE),
            ("At 3 hops: STAT6 goes DOWN.  One hop further: unclear.", MUTED),
            ("The demo says so instead of picking a side.", MUTED),
        ], size=33, gap=58)
    elif beat == "b8":
        panel(d)
        mono_lines(d, [
            ("github.com/bionicles/brakecheck", TEAL),
            ("", WHITE),
            ("$ git clone https://github.com/bionicles/brakecheck", WHITE),
            ("$ cargo build --release", WHITE),
            ("$ ./target/release/brakecheck-cli check --drug DUPILUMAB --readout STAT6", WHITE),
            ("", WHITE),
            ("Demo runs in under five minutes.", GREEN),
        ], size=31, gap=56)
    caption(img, d, text)
    img.save(f"frames/img_s{idx:02d}.png")

def build_query_frame():
    """Beat 3 insert: the shipped Q1 Cypher with the demo's values
    filled in (queries.rs q1_path: $drug -> 'DUPILUMAB',
    $readout -> 'STAT6'), shown before the result panel. Silent
    segment; caption carries the sentence that follows it."""
    img, d = base("BRAKECHECK  |  5 OF 10  THE PATH", "The path: two hops")
    panel(d)
    mono_lines(d, [
        ("THE QUERY", TEAL),
        ("", WHITE),
        ("MATCH (d:Drug {name: 'DUPILUMAB'})-[:TARGETS]->(t:Gene),", WHITE),
        ("      p = shortestPath((t)-[*]->(r:Gene {symbol: 'STAT6'}))", WHITE),
        ("RETURN [n IN nodes(p) | n.symbol],", WHITE),
        ("       [rel IN relationships(p) | type(rel)],", WHITE),
        ("       [rel IN relationships(p) | rel.paper]", WHITE),
    ], size=30, gap=54)
    caption(img, d, "One, the path.")
    img.save("frames/img_query.png")

import os
os.makedirs("frames", exist_ok=True)
for i, (beat, text) in enumerate(SENT):
    build(i, beat, text)
build_query_frame()
print(f"built {len(SENT)} frames + query frame")
